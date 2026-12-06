"""Static-only server. No scientific dependencies, upload endpoint, session data or DICOM access."""
import sys
sys.dont_write_bytecode=True
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
import hashlib, json, mimetypes, re, socket, threading, webbrowser
from server_config import Settings, read_settings

ROOT=Path(__file__).resolve().parent/'static'
VERSION='0.29.4'
BASE_ASSETS={'/':'index.html','/app.js':'app.js','/client.js':'client.js','/worker.js':'worker.js','/style.css':'style.css','/runtime-cache.js':'runtime-cache.js','/favicon.svg':'favicon.svg'}
PY_ASSETS={'/py/'+n+'.py':'py/'+n+'.py' for n in ('engine','regularize','branches','dicomio','browser_bridge')}
SAFE=re.compile(r'[A-Za-z0-9_.+-]+\Z')
SHA256=re.compile(r'[0-9a-f]{64}\Z')

class AssetIndex(dict):
    # Immutable runtime URLs must not serve files replaced after startup.
    def __init__(self):
        super().__init__(); self.runtime_stamps={}; self.generation=None

def file_stamp(st):
    return (st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns)

def checked_stamp(path,expected):
    import os
    with path.open('rb') as f:
        before=file_stamp(os.fstat(f.fileno())); h=hashlib.sha256()
        while chunk:=f.read(128*1024):h.update(chunk)
        after=file_stamp(os.fstat(f.fileno()))
    if before!=after or h.hexdigest()!=expected:raise ValueError('Runtime asset integrity check failed: '+path.name)
    return after

def assets(root=ROOT,require_runtime=True):
    out={**BASE_ASSETS,**PY_ASSETS}; result=AssetIndex()
    if require_runtime:
        try:
            raw=(root/'runtime/manifest.json').read_bytes()
            m=json.loads(raw)
            generation=hashlib.sha256(raw).hexdigest()
            if m['version']!=VERSION or not isinstance(m['files'],dict):raise ValueError('Invalid runtime manifest')
            result.generation=generation
            runtime_root=(root/'runtime').resolve()
            if not runtime_root.is_relative_to(root.resolve()):raise ValueError('Invalid runtime directory')
            for name,expected in m['files'].items():
                if not SAFE.fullmatch(name) or name in ('.','..','manifest.json') or not isinstance(expected,str) or not SHA256.fullmatch(expected):raise ValueError('Invalid runtime manifest entry')
                path=(runtime_root/name).resolve()
                if not path.is_relative_to(runtime_root) or not path.is_file():raise ValueError('Invalid runtime path')
                result.runtime_stamps[path]=checked_stamp(path,expected)
                out['/runtime/'+name]='runtime/'+name
                out['/runtime/'+generation+'/'+name]='runtime/'+name
            out['/runtime/manifest.json']='runtime/manifest.json'
            result.runtime_stamps[(runtime_root/'manifest.json').resolve()]=checked_stamp(runtime_root/'manifest.json',generation)
        except (OSError,ValueError,KeyError,TypeError) as e:
            raise RuntimeError('Runtime not installed. Run python install-runtime.py first.') from e
    for url,rel in out.items():
        p=(root/rel).resolve()
        if not p.is_relative_to(root.resolve()) or not p.is_file():raise RuntimeError('Missing or invalid static asset: '+rel)
        result[url]=p
    return result

class Server(ThreadingHTTPServer):
    daemon_threads=True;request_queue_size=32
    def __init__(self,address,handler,*,public=False,host='',files=None):
        self.public=public;self.public_host=host
        self.files=files if files is not None else assets()
        self.slots=threading.BoundedSemaphore(12)
        if ':' in address[0]:self.address_family=socket.AF_INET6
        super().__init__(address,handler)
    def get_request(self):
        sock,addr=super().get_request();sock.settimeout(15);return sock,addr
    def process_request(self,request,address):
        if not self.slots.acquire(False):
            try:request.sendall(b'HTTP/1.0 503 Service Unavailable\r\nContent-Length: 0\r\nConnection: close\r\n\r\n')
            except OSError:pass
            self.shutdown_request(request);return
        try:super().process_request(request,address)
        except BaseException:self.slots.release();raise
    def process_request_thread(self,*args):
        try:super().process_request_thread(*args)
        finally:self.slots.release()
    def handle_error(self,*args):pass # no request data logging

class Handler(BaseHTTPRequestHandler):
    server_version='VascuMorph';sys_version=''
    def log_message(self,*args):pass
    def send_error(self,code,message=None,explain=None):self.empty(code)
    def headers_for(self,code,typ,size,worker=False,runtime_id=None,manifest_id=None):
        self.send_response(code);self.send_header('Content-Type',typ);self.send_header('Content-Length',str(size));self.send_header('Connection','close')
        if runtime_id and code==200:
            self.send_header('Cache-Control','private, max-age=31536000, immutable')
            self.send_header('X-Angio-Runtime',runtime_id)
        else:
            self.send_header('Cache-Control','no-store, max-age=0');self.send_header('Pragma','no-cache')
            if manifest_id:self.send_header('X-Angio-Runtime',manifest_id)
        self.send_header('X-Content-Type-Options','nosniff');self.send_header('X-Frame-Options','DENY');self.send_header('Referrer-Policy','no-referrer');self.send_header('Cross-Origin-Resource-Policy','same-origin')
        self.send_header('Permissions-Policy','camera=(), microphone=(), geolocation=()')
        # The page itself has no network API permission. Worker fetches only
        # same-origin static code/runtime before receiving any DICOM file handles.
        csp=("default-src 'none'; script-src 'self' 'wasm-unsafe-eval'; connect-src 'self'; worker-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'; object-src 'none'" if worker else "default-src 'none'; script-src 'self'; style-src 'self'; img-src data: blob: 'self'; worker-src 'self'; connect-src 'none'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'; object-src 'none'")
        self.send_header('Content-Security-Policy',csp)
        if self.server.public:self.send_header('Strict-Transport-Security','max-age=31536000')
        self.end_headers();self.close_connection=True
    def empty(self,code):self.headers_for(code,'text/plain; charset=utf-8',0)
    def check(self):
        host=self.headers.get('Host','').lower();port=self.server.server_port
        allowed={f'127.0.0.1:{port}',f'localhost:{port}'}
        if port==80:allowed.update(('127.0.0.1','localhost'))
        if self.server.public:allowed={self.server.public_host}
        if len(self.headers.get_all('Host',[]))!=1 or host not in allowed:return 403
        if self.headers.get('Sec-Fetch-Site') not in (None,'same-origin','none'):return 403
        origin=self.headers.get('Origin')
        if origin is not None and origin!=('https://' if self.server.public else 'http://')+host:return 403
        return 200
    def do_GET(self):self.serve_asset(False)
    def do_HEAD(self):self.serve_asset(True)
    def do_POST(self):self.empty(405)
    do_PUT=do_PATCH=do_DELETE=do_OPTIONS=do_CONNECT=do_TRACE=do_POST
    def serve_asset(self,head):
        try:
            code=self.check()
            if code!=200:return self.empty(code)
            if self.headers.get('Transfer-Encoding') is not None or self.headers.get('Content-Length','0')!='0':return self.empty(400)
            # Exact URL whitelist, no query parameters or directory traversal.
            p=self.server.files.get(self.path)
            if p is None:return self.empty(404)
            typ={'.wasm':'application/wasm','.js':'text/javascript','.mjs':'text/javascript','.py':'text/plain','.whl':'application/octet-stream','.zip':'application/zip'}.get(p.suffix,mimetypes.guess_type(p.name)[0] or 'application/octet-stream')
            with p.open('rb') as f:
                import os
                stamp=getattr(self.server.files,'runtime_stamps',{}).get(p)
                if stamp is not None and file_stamp(os.fstat(f.fileno()))!=stamp:return self.empty(503)
                runtime_match=re.fullmatch(r'/runtime/([0-9a-f]{64})/[A-Za-z0-9_.+-]+',self.path)
                manifest_id=None
                if self.path=='/runtime/manifest.json':
                    manifest_id=getattr(self.server.files,'generation',None)
                self.headers_for(200,typ,os.fstat(f.fileno()).st_size,worker=self.path in ('/worker.js','/runtime-cache.js'),runtime_id=runtime_match.group(1) if runtime_match else None,manifest_id=manifest_id)
                if not head:
                    while chunk:=f.read(128*1024):self.wfile.write(chunk)
        except (BrokenPipeError,ConnectionResetError,TimeoutError,OSError):self.close_connection=True

if __name__=='__main__':
    cfg=read_settings()
    if not isinstance(cfg, Settings):
        sys.exit("Invalid configuration reader result. Replace server.py and server_config.py with matching release files.")
    try:s=Server((cfg.bind,cfg.port),Handler,public=cfg.public,host=cfg.authority)
    except (OSError,RuntimeError) as e:print(str(e),file=sys.stderr);sys.exit(1)
    print(f'VascuMorph v0.9.0 (research preview) | {cfg.mode} mode | browser-only computation',flush=True)
    print('Browser address:',cfg.url,flush=True)
    if cfg.public:print('HTTPS proxy required; restrict this listener to the proxy.',flush=True)
    if cfg.open_browser:threading.Timer(.5,lambda:webbrowser.open(cfg.url)).start()
    try:s.serve_forever()
    except KeyboardInterrupt:pass
    finally:s.server_close()
