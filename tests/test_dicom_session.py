"""Browser FileList and landmark workflow regression; mock worker, real Chromium UI."""
from pathlib import Path
import os,re,tempfile
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]
with sync_playwright() as p:
    b=p.chromium.launch(executable_path=os.environ.get('CHROMIUM', '/usr/bin/chromium' if Path('/usr/bin/chromium').is_file() else p.chromium.executable_path),headless=True,args=['--no-sandbox'])
    page=b.new_page(viewport={'width':1600,'height':1000});page.set_default_timeout(8000)
    errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
    page.set_content(re.sub(r'<script[^>]*></script>|<link[^>]*>','',(ROOT/'static/index.html').read_text()))
    page.add_style_tag(content=(ROOT/'static/style.css').read_text())
    page.evaluate('''()=>{window.ops=[];window.Worker=class {postMessage(m){let d=m.data||{},r=true,error;ops.push({op:m.op,data:d,files:m.files?.map(f=>f.name)});if(m.op==='open'){if(m.files?.[0]?.name==='bad.dcm')error='Synthetic read error';else if(m.files?.[0]?.name==='multi0.dcm')r={series:[{id:'one',slices:10},{id:'two',slices:12}]};else r={shape:[d.series==='two'?12:10,32,32],spacing:[1,1,1],rejected:0,series:d.series||'single'};}if(m.op==='slice-raw'){r=new ArrayBuffer(32*32*3);new Int16Array(r,0,32*32).fill(600)}if(m.op==='segment')r={method:d.method,faces:1,spacing:[1,1,1],smooth_mm:.55,iterations:8,bounds:[[0,0,0],[1,1,1]],aorta_only:d.aorta_only};if(m.op==='mesh'){r=new ArrayBuffer(8+36+12);new Uint32Array(r,0,2).set([3,1]);new Float32Array(r,8,9).set([0,0,0,1,0,0,0,1,0]);new Uint32Array(r,44,3).set([0,1,2]);}setTimeout(()=>this.onmessage({data:{id:m.id,result:r,error}}),15)}terminate(){}}}''')
    for f in ['client.js','app.js']:page.add_script_tag(content=(ROOT/'static'/f).read_text())
    page.evaluate('''()=>{overview={canvas:$('overview'),upload(){},draw(c){this.cam={...c,aspect:1}}};scope={canvas:$('scope'),upload(){},draw(c){this.cam=c?{...c,aspect:1}:null}}}''')
    page.wait_for_function("!$('load').disabled")
    def files(prefix):return [{'name':f'{prefix}{i}.dcm','mimeType':'application/dicom','buffer':b'x'*132} for i in range(3)]
    def loaded(n):page.wait_for_function(f'!busy && meta?.shape[0]==={n} && axialLoadedZ>=0')
    def pick(z):
        page.evaluate(f'refreshSlice({z})');page.wait_for_function(f'axialLoadedZ==={z}')
        page.locator('#axialWrap').scroll_into_view_if_needed();r=page.locator('#axial').bounding_box();page.mouse.click(r['x']+r['width']/2,r['y']+r['height']/2)
    page.locator('#singleFiles').set_input_files(files('single'));page.click('#load');loaded(10)
    assert page.evaluate("$('singleFiles').files.length===3 && selectedFiles.length===3")
    page.check('#aortaOnly');assert page.locator('#segment').is_disabled();assert page.evaluate("mode==='seed'")
    pick(5);assert page.evaluate("seed[0]===5 && mode==='landmark' && aorticLandmarks.length===0")
    pick(1);assert page.locator('#segment').is_disabled();pick(8);assert page.evaluate("aorticLandmarks.map(p=>p[0]).join(',')==='1,8' && routeSeeds.length===0 && !$('segment').disabled")
    page.locator('#branchControls summary').click()
    page.click('#keepBranchMode');pick(3);page.click('#excludeBranchMode');pick(7)
    assert page.evaluate("branchPoints.map(x=>x.type).join(',')==='keep,exclude' && aorticLandmarks.length===2 && routeSeeds.length===0")
    page.click('#undoBranch');assert page.evaluate('branchPoints.length===1');page.click('#excludeBranchMode');pick(7)
    # Sidebar remains within its column at typical desktop and narrow/mobile widths.
    for width in (1920,1600,1280,1024,850,700,650,480,360,320):
        page.set_viewport_size({'width':width,'height':1000})
        page.wait_for_timeout(50)
        overflow=page.evaluate('''()=>{let a=document.querySelector('aside'),r=a.getBoundingClientRect();return [...a.querySelectorAll('button,select,input,.fields,.flex,.readout,.hint,details')].filter(e=>e.getClientRects().length&&((e.getBoundingClientRect().right>r.right+1)||(e.getBoundingClientRect().left<r.left-1))).map(e=>e.id||e.className||e.tagName)}''')
        assert not overflow,(width,overflow)
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth+1"),(width,page.evaluate('document.documentElement.scrollWidth'))
    page.set_viewport_size({'width':1600,'height':1000})
    page.click('#segment');page.wait_for_function('!busy && mesh?.faces?.length===3 && axialLoadedZ>=0')
    assert page.evaluate("ops.filter(o=>o.op==='segment').at(-1).data.branch_keep_points[0][0]===3 && ops.filter(o=>o.op==='segment').at(-1).data.branch_exclude_points[0][0]===7")
    assert page.evaluate('branchPoints.length===2')
    assert page.evaluate("ops.filter(o=>o.op==='segment').at(-1).data.aortic_landmarks.map(p=>p[0]).join(',')==='1,8'")
    assert page.evaluate("$('singleFiles').files.length===3 && meta.shape[0]===10 && aorticLandmarks.length===2")
    page.click('#segment');page.wait_for_function("!busy && ops.filter(o=>o.op==='segment').length===2 && axialLoadedZ>=0")
    page.click('#routeMode');pick(2);pick(7);assert page.evaluate('routeSeeds.length===2 && aorticLandmarks.length===2');page.click('#clearRoute');assert page.evaluate('routeSeeds.length===0 && aorticLandmarks.length===2');page.click('#undoLandmark');assert page.locator('#segment').is_disabled()
    page.click('#load');loaded(10);assert page.evaluate("$('singleFiles').files.length===3 && seed===null && aorticLandmarks.length===0 && branchPoints.length===0")
    page.locator('#singleFiles').set_input_files(files('multi'));assert page.evaluate('meta.shape[0]===10 && sourcePending');page.click('#load');page.wait_for_function("!busy && !meta && !$('series').hidden")
    page.select_option('#series','one');loaded(10);assert page.evaluate("$('singleFiles').files.length===3 && !$('series').hidden")
    page.select_option('#series','two');loaded(12);assert page.evaluate("$('singleFiles').files.length===3 && ops.filter(o=>o.op==='open').at(-1).data.series==='two' && !ops.filter(o=>o.op==='open').at(-1).files")
    page.locator('#singleFiles').set_input_files([{'name':'bad.dcm','mimeType':'application/dicom','buffer':b'x'}]);page.click('#load');page.wait_for_function("!busy && $('status').textContent.includes('Synthetic read error')");assert page.evaluate("!meta && !mesh && $('segment').disabled && $('singleFiles').files.length===1")
    page.locator('#singleFiles').set_input_files(files('single'));page.click('#load');loaded(10)
    with tempfile.TemporaryDirectory() as d:
        for i in range(3):Path(d,f'folder{i}.dcm').write_bytes(b'x'*132)
        page.locator('#dicomFiles').set_input_files(d);assert page.evaluate("$('dicomFiles').files.length===3 && $('singleFiles').files.length===0 && meta.shape[0]===10");page.click('#load');loaded(10);assert page.evaluate("$('dicomFiles').files.length===3 && selectedFiles.length===3")
    assert page.locator('#paletteEditor,#theme option[value=custom]').count()==0
    assert not errors,errors
    print('PASS DICOM selection/reload, multiple-series switch, load error/retry, folder selection, actual axial clicks, independent landmarks/navigation and repeated reconstruction (mock worker)')
    b.close()
