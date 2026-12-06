"""Real browser smoke test: no patient data and no mocked worker or WebGL.

Install runtime assets first, then run with Playwright Chromium installed.
The browser and server share only static code; the test synthesizes CT slices.
"""
import collections
import math
import os
from pathlib import Path
import struct
import sys
import threading

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from server import Server, Handler, assets

requests = collections.Counter()

class ObservedHandler(Handler):
    def serve_asset(self, head):
        requests[(self.command, self.path)] += 1
        return super().serve_asset(head)

def element(group, tag, vr, value):
    if isinstance(value, int):
        value = struct.pack('<H', value)
    elif isinstance(value, str):
        value = value.encode('ascii')
        if len(value) % 2:
            value += b'\0' if vr == b'UI' else b' '
    header = struct.pack('<HH2s', group, tag, vr)
    if vr in (b'OB', b'OW'):
        return header + b'\0\0' + struct.pack('<I', len(value)) + value
    return header + struct.pack('<H', len(value)) + value

def synthetic_files():
    e = element
    pixels = struct.pack('<4096H', *[
        1324 if (y-32)**2+(x-32)**2 <= 100 else 1024
        for y in range(64) for x in range(64)
    ])
    prefix = b'\0'*128 + b'DICM' + e(2, 16, b'UI', '1.2.840.10008.1.2.1')
    prefix += e(8, 96, b'CS', 'CT') + e(32, 14, b'UI', '1.2.3.4.5')
    suffix = e(32,55,b'DS','1\\0\\0\\0\\1\\0')+e(40,2,b'US',1)
    suffix += e(40,16,b'US',64)+e(40,17,b'US',64)+e(40,48,b'DS','1\\1')
    suffix += e(40,256,b'US',16)+e(40,257,b'US',16)+e(40,258,b'US',15)+e(40,259,b'US',0)
    suffix += e(40,4178,b'DS','-1024')+e(40,4179,b'DS','1')+e(32736,16,b'OW',pixels)
    return [
        {'name':f'phantom-{z:03d}.dcm','mimeType':'application/dicom',
         'buffer':prefix+e(32,50,b'DS',f'0\\0\\{z}')+suffix}
        for z in range(60)
    ]

def main():
    server = Server(('127.0.0.1',0), ObservedHandler, files=assets())
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    url = f'http://127.0.0.1:{server.server_port}/'
    try:
        with sync_playwright() as p:
            kwargs = {}
            if os.environ.get('CHROMIUM'):
                kwargs['executable_path'] = os.environ['CHROMIUM']
            browser = p.chromium.launch(headless=True, args=[
                '--use-angle=swiftshader', '--enable-unsafe-swiftshader',
            ], **kwargs)
            context = browser.new_context(viewport={'width':1600,'height':1000})
            page = context.new_page()
            page.set_default_timeout(120000)
            errors = []
            page.on('pageerror', lambda error: errors.append(str(error)))
            page.goto(url, wait_until='domcontentloaded')
            page.wait_for_function("!document.getElementById('load').disabled", timeout=240000)
            assert page.evaluate("Boolean(overview?.gl && scope?.gl)")
            assert page.evaluate("navigator.serviceWorker.controller !== null")
            before = requests.copy()
            outgoing = []
            context.on('request', lambda request: outgoing.append((request.method,request.url)))
            page.locator('#singleFiles').set_input_files(synthetic_files())
            page.click('#load')
            page.wait_for_function("meta?.shape?.join(',')==='60,64,64' && !busy && axialLoadedZ===30")
            page.evaluate("addAxialPoint([30,32,32])")
            page.check('#smoothVascular')
            page.click('#segment')
            page.wait_for_function("!busy && mesh?.faces?.length>0")
            assert page.evaluate("overview.count===mesh.faces.length && scope.count===mesh.faces.length")
            page.evaluate("addAxialPoint([10,32,32]);addAxialPoint([50,32,32])")
            page.click('#route')
            page.wait_for_function("!busy && path.length>10")
            assert 38 <= page.evaluate("lengths.at(-1)") <= 42
            page.evaluate("index=Math.floor(path.length/2);updateTravel()")
            page.click('#section')
            page.wait_for_function("!busy && measurements.length===1")
            area = page.evaluate("measurements[0].section.area")
            assert abs(area-math.pi*100)<55, area
            page.locator('#scope').focus()
            page.keyboard.down('w')
            page.wait_for_function("freePos!==null")
            page.keyboard.up('w')
            page.click('#returnRoute')
            # Verify rendered pixels, not just WebGL context construction.
            changed = page.evaluate("""() => {
                function colored(view, camera, inside) {
                    view.draw(camera,inside);
                    const g=view.gl,w=g.drawingBufferWidth,h=g.drawingBufferHeight;
                    const pixels=new Uint8Array(w*h*4);
                    g.readPixels(0,0,w,h,g.RGBA,g.UNSIGNED_BYTE,pixels);
                    const bg=colorToken('--view').map(v=>Math.round(v*255));
                    let n=0;
                    for(let i=0;i<pixels.length;i+=16)
                        if(bg.some((v,k)=>Math.abs(v-pixels[i+k])>5))n++;
                    if(g.getError()!==g.NO_ERROR)throw Error('WebGL draw error');
                    return n;
                }
                return [colored(overview,overviewCam(),false),colored(scope,scopeCam(),true)];
            }""")
            assert min(changed)>10, changed
            stl = page.evaluate("""async () => {
                const data=await client.call('export',{format:'stl'});
                return [data.byteLength,new DataView(data).getUint32(80,true),mesh.faces.length/3];
            }""")
            assert stl[0] == 84+50*stl[1] and stl[1] == stl[2]
            for fmt, prefix in [('ply','ply'),('obj','#')]:
                data = page.evaluate("""async (fmt) => {
                    const data=await client.call('export',{format:fmt});
                    return new TextDecoder().decode(new Uint8Array(data,0,3));
                }""",fmt)
                assert data.startswith(prefix), (fmt,data)
            assert page.locator('#singleFiles').evaluate('(input)=>input.files.length') == 0
            assert not outgoing, outgoing
            assert requests == before, requests-before
            assert not errors, errors
            print('PASS: genuine WASM CT decoding, smoothing, navigation, section, WebGL rendering, exports and no network during data operations',flush=True)
            caches_before = page.evaluate("""async () => {
                const cache=await caches.open('virtual-angioscopy-runtime-v1');
                return (await cache.keys()).map(req=>new URL(req.url).pathname);
            }""")
            assert caches_before and all(path.startswith('/runtime/') and len(path.split('/')[2])==64 for path in caches_before)
            page.click('#clearSession')
            page.wait_for_function("!document.getElementById('load').disabled", timeout=240000)
            assert page.evaluate("meta===null && mesh===null && measurements.length===0")
            assert not errors, errors
            print('PASS: clear session and runtime-only persistent cache',flush=True)
            browser.close()
    finally:
        server.shutdown()
        server.server_close()
        thread.join()

if __name__=='__main__':
    main()
