import http.client, sys, threading, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from server import Server,Handler,assets
class StaticOnly(unittest.TestCase):
 def test_modes(self):
  for public in (False,True):
   s=Server(('127.0.0.1',0),Handler,public=public,host='example.test',files=assets(require_runtime=False));t=threading.Thread(target=s.serve_forever,daemon=True);t.start()
   host='example.test' if public else f'127.0.0.1:{s.server_port}'
   def get(path='/',method='GET',headers=None,body=None):
    c=http.client.HTTPConnection('127.0.0.1',s.server_port,timeout=4);h={'Host':host};h.update(headers or {});c.request(method,path,body,h);r=c.getresponse();b=r.read();out=(r.status,dict(r.getheaders()),b);c.close();return out
   try:
    a,h,b=get();self.assertEqual(a,200);self.assertIn(b'CLIENT COMPUTE',b);self.assertIn("connect-src 'none'",h['Content-Security-Policy']);self.assertEqual(h['Cache-Control'],'no-store, max-age=0');self.assertEqual(get('/worker.js')[0],200);self.assertIn("'wasm-unsafe-eval'",get('/worker.js')[1]['Content-Security-Policy']);self.assertEqual(get('/py/engine.py')[0],200)
    for p in ('/api/open','/api/token','/api/upload','/api/mesh','/api/slice-raw?z=0','/../config.toml','/server.py','/?x=data','/runtime/../../server.py'):
     self.assertEqual(get(p)[0],404)
    for meth in ('POST','PUT','PATCH','DELETE','OPTIONS'):
     self.assertEqual(get('/api/upload',meth,body=b'test patient data')[0],405)
    self.assertEqual(get(headers={'Host':'attacker.test'})[0],403);self.assertEqual(get(headers={'Sec-Fetch-Site':'cross-site'})[0],403)
    if public:
     self.assertEqual(get(headers={'Authorization':'bad'})[0],200)
     self.assertNotIn('WWW-Authenticate',h)
     self.assertIn('Strict-Transport-Security',h)
     self.assertEqual(get(headers={'Origin':'https://attacker.test'})[0],403)
     self.assertEqual(get(headers={'Origin':'https://example.test'})[0],200)
    self.assertEqual(get(method='GET',body=b'unexpected')[0],400)
   finally:s.shutdown();s.server_close();t.join()
if __name__=='__main__':unittest.main()
