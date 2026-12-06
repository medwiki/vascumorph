"""CSP-compatible Chromium integration. Full test requires installed Pyodide.
--native-render-only checks genuine WebGL using a native-generated phantom mesh;
it does not verify WASM execution, DICOM decoding in browser, or worker isolation.
"""
import argparse,base64,collections,os,struct,sys,threading,time,re
from pathlib import Path
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from server import Server,Handler,assets
requests=collections.Counter()
class ObservedHandler(Handler):
 def serve_asset(self,head):requests[(self.command,self.path)]+=1;return super().serve_asset(head)

def wait(page,fn,timeout=120):
 # Avoid wait_for_function's string-eval path under the production CSP.
 deadline=time.monotonic()+timeout
 while time.monotonic()<deadline:
  if page.evaluate(fn):return
  page.wait_for_timeout(100)
 raise AssertionError('Timeout: '+fn+'; '+page.locator('#status').inner_text())

def element(g,t,vr,v):
 if isinstance(v,int):v=struct.pack('<H',v)
 if isinstance(v,str):
  v=v.encode('ascii');v+= (b'\0' if vr==b'UI' else b' ') if len(v)%2 else b''
 h=struct.pack('<HH2s',g,t,vr);return h+(b'\0\0'+struct.pack('<I',len(v)) if vr in (b'OB',b'OW') else struct.pack('<H',len(v)))+v

def files():
 e=element;pix=struct.pack('<4096H',*[1624 if (y-32)**2+(x-32)**2<=100 else 1074 for y in range(64) for x in range(64)])
 pre=b'\0'*128+b'DICM'+e(2,16,b'UI','1.2.840.10008.1.2.1')+e(8,96,b'CS','CT')+e(32,14,b'UI','1.2.3.4.5')
 suf=e(32,55,b'DS','1\\0\\0\\0\\1\\0')+e(40,2,b'US',1)+e(40,16,b'US',64)+e(40,17,b'US',64)+e(40,48,b'DS','1\\1')+e(40,256,b'US',16)+e(40,257,b'US',16)+e(40,258,b'US',15)+e(40,259,b'US',0)+e(40,4178,b'DS','-1024')+e(40,4179,b'DS','1')+e(32736,16,b'OW',pix)
 return [{'name':f'phantom-{z:03}.dcm','mimeType':'application/dicom','buffer':pre+e(32,50,b'DS',f'0\\0\\{z}')+suf} for z in range(60)]

def rendered(page):
 out=page.evaluate('''() => {
  function check(v,c,inside){v.draw(c,inside);let g=v.gl,w=g.drawingBufferWidth,h=g.drawingBufferHeight,p=new Uint8Array(w*h*4);g.readPixels(0,0,w,h,g.RGBA,g.UNSIGNED_BYTE,p);let bg=colorToken('--view').map(v=>Math.round(v*255)),n=0;for(let i=0;i<p.length;i+=16)if(bg.some((v,k)=>Math.abs(v-p[i+k])>5))n++;return {changed:n,error:g.getError(),triangles:v.count/3};}
  return [check(overview,overviewCam(),false),check(scope,scopeCam(),true)];
 }''')
 assert all(x['changed']>10 and x['error']==0 and x['triangles']>0 for x in out),out
 print('PASS genuine WebGL shader/buffer/draw/readPixels',out,flush=True)

def main():
 a=argparse.ArgumentParser();a.add_argument('--native-render-only',action='store_true');opt=a.parse_args()
 s=Server(('127.0.0.1',0),ObservedHandler,files=assets(require_runtime=not opt.native_render_only));th=threading.Thread(target=s.serve_forever,daemon=True);th.start()
 try:
  with sync_playwright() as p:
   kwargs={};path=os.environ.get('CHROMIUM');
   if path:kwargs['executable_path']=path
   b=p.chromium.launch(headless=True,args=['--use-angle=swiftshader','--enable-unsafe-swiftshader'],**kwargs);ctx=b.new_context(viewport={'width':1600,'height':1000});page=ctx.new_page();errs=[];page.on('pageerror',lambda e:errs.append(str(e)))
   if opt.native_render_only:
    html=re.sub(r'<script[^>]*></script>|<link[^>]*>','',(ROOT/'static/index.html').read_text());page.set_content(html);page.add_style_tag(content=(ROOT/'static/style.css').read_text());page.evaluate("() => {window.Worker=class {postMessage(m){queueMicrotask(()=>this.onmessage({data:{id:m.id,result:true}}))}terminate(){}}}");page.add_script_tag(content=(ROOT/'static/client.js').read_text());page.add_script_tag(content=(ROOT/'static/app.js').read_text())
   else:page.goto(f'http://127.0.0.1:{s.server_port}/')
   assert page.evaluate('() => Boolean(overview?.gl && scope?.gl)')
   if opt.native_render_only:
    import numpy as np
    sys.path.insert(0,str(ROOT/'static/py'));from engine import Engine
    e=Engine();z,y,x=np.ogrid[:60,:64,:64];e.v=np.where(np.broadcast_to((y-32)**2+(x-32)**2<=100,(60,64,64)),600,50).astype(np.int16);e.sp=np.ones(3);info=e.segment([30,32,32],method='branch');r=e.route([[10,32,32],[50,32,32]])
    page.evaluate('''({info,bytes,route})=>{const b=Uint8Array.from(atob(bytes),c=>c.charCodeAt(0)).buffer,h=new Uint32Array(b,0,2),vertices=new Float32Array(b,8,h[0]*3),faces=new Uint32Array(b,8+h[0]*12,h[1]*3);mesh={vertices,faces,normals:normals(vertices,faces),bounds:info.bounds,openings:[]};overview.upload(mesh);scope.upload(mesh);path=route.points;lengths=route.lengths;index=Math.floor(path.length/2);fit();updateTravel()}''',{'info':info,'bytes':base64.b64encode(e.mesh()).decode(),'route':r});rendered(page);print('Native mesh injected via test harness; no WASM claim.')
   else:
    wait(page,'() => !$("load").disabled',240)
    before=requests.copy();outgoing=[];ctx.on('request',lambda req:outgoing.append((req.method,req.url)))
    page.locator('#singleFiles').set_input_files(files());page.click('#load');wait(page,"() => meta?.shape?.join(',')==='60,64,64' && !busy && axialLoadedZ>=0")
    assert page.evaluate('() => $("singleFiles").files.length===60 && selectedFiles.length===60')
    page.click('#seedMode');page.evaluate('() => addAxialPoint([30,32,32])');page.select_option('#method','branch');page.click('#segment');wait(page,'() => !busy && mesh?.faces?.length>0',240)
    page.check('#aortaOnly');assert page.locator('#segment').is_disabled();page.evaluate('() => {addAxialPoint([10,32,32]);addAxialPoint([50,32,32])}');page.click('#segment');wait(page,'() => !busy && mesh?.faces?.length>0 && aorticLandmarks.length===2',240)
    assert page.evaluate('() => $("singleFiles").files.length===60 && routeSeeds.length===0');page.click('#routeMode');page.evaluate('() => {addAxialPoint([10,32,32]);addAxialPoint([50,32,32])}');page.click('#route');wait(page,'() => !busy && path.length>10');assert abs(page.evaluate('() => lengths.at(-1)')-40)<.001
    page.evaluate('() => {index=Math.floor(path.length/2);updateTravel()}');rendered(page)
    data=page.evaluate('''async ()=>{let b=await client.call('export',{format:'stl'}),n=new DataView(b).getUint32(80,true),m=await client.call('export',{format:'npz'});return [b.byteLength,n,mesh.faces.length/3,new Uint8Array(m).slice(0,2).join(',')]}''');assert data[0]==84+50*data[1] and data[1]==data[2] and data[3]=='80,75',data
    assert not outgoing,outgoing;assert requests==before,(requests-before);print('PASS actual browser DICOM/WASM reconstruction, route, WebGL, export and no observed requests during this synthetic workflow')
   assert not errs,errs;b.close()
 finally:s.shutdown();s.server_close();th.join()
if __name__=='__main__':main()
