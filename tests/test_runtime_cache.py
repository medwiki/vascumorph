"""HTTP tests using small fake runtime assets, no patient data."""
import hashlib, http.client, json, tempfile, threading, unittest, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from server import Server, Handler, BASE_ASSETS, PY_ASSETS, assets

class CacheTest(unittest.TestCase):
    def test_cache_and_security(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for file in set(BASE_ASSETS.values())|set(PY_ASSETS.values()):
                p=root/file;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('test static file')
            runtime=root/'runtime';runtime.mkdir(); data=b'fake wasm bytes';(runtime/'test.wasm').write_bytes(data)
            m={'version':'0.29.4','files':{'test.wasm':hashlib.sha256(data).hexdigest()}}
            raw=json.dumps(m).encode();(runtime/'manifest.json').write_bytes(raw);generation=hashlib.sha256(raw).hexdigest()
            for public in (False,True):
                s=Server(('127.0.0.1',0),Handler,public=public,host='example.test',files=assets(root));t=threading.Thread(target=s.serve_forever,daemon=True);t.start()
                host='example.test' if public else f'127.0.0.1:{s.server_port}'
                def req(path,method='GET',headers=None,body=None):
                    with_conn=http.client.HTTPConnection('127.0.0.1',s.server_port,timeout=5)
                    try:
                        with_conn.request(method,path,body,{'Host':host,**(headers or {})});r=with_conn.getresponse();return r.status,dict(r.getheaders()),r.read()
                    finally:with_conn.close()
                try:
                    code,h,b=req('/runtime/manifest.json');self.assertEqual((code,b),(200,raw));self.assertEqual(h['X-Angio-Runtime'],generation);self.assertIn('no-store',h['Cache-Control'])
                    url=f'/runtime/{generation}/test.wasm';code,h,b=req(url);self.assertEqual((code,b),(200,data));self.assertEqual(h['X-Angio-Runtime'],generation);self.assertEqual(h['Cache-Control'],'private, max-age=31536000, immutable');self.assertEqual(h['Content-Type'],'application/wasm')
                    self.assertEqual(req(url,'HEAD')[2],b'')
                    for p in ['/','/app.js','/worker.js','/client.js','/runtime-cache.js','/py/dicomio.py','/runtime/test.wasm']:
                        code,h,b=req(p);self.assertEqual(code,200);self.assertIn('no-store',h['Cache-Control']);self.assertNotIn('WWW-Authenticate',h)
                    self.assertIn("connect-src 'self'",req('/runtime-cache.js')[1]['Content-Security-Policy'])
                    self.assertIn("connect-src 'none'",req('/')[1]['Content-Security-Policy'])
                    for p in [url+'?patient=1',f'/runtime/{"0"*64}/test.wasm',f'/runtime/{generation}/../server.py','/api/upload','/config.toml']:
                        code,h,b=req(p);self.assertEqual(code,404);self.assertIn('no-store',h['Cache-Control'])
                    self.assertEqual(req(url,'POST',body=b'patient')[0],405)
                    self.assertEqual(req(url,headers={'Host':'bad.test'})[0],403)
                    self.assertEqual(req(url,headers={'Sec-Fetch-Site':'cross-site'})[0],403)
                    # Refuse to cache replacement bytes under the old generation.
                    (runtime/'test.wasm').write_bytes(b'changed runtime bytes')
                    code,h,b=req(url);self.assertEqual(code,503);self.assertIn('no-store',h['Cache-Control'])
                    with self.assertRaises(RuntimeError):assets(root)
                    (runtime/'test.wasm').write_bytes(data)
                finally:s.shutdown();s.server_close();t.join()
            (runtime/'manifest.json').write_bytes(raw+b'\n');new=hashlib.sha256(raw+b'\n').hexdigest();updated=assets(root)
            self.assertIn(f'/runtime/{new}/test.wasm',updated);self.assertNotIn(f'/runtime/{generation}/test.wasm',updated)
if __name__=='__main__':unittest.main()
