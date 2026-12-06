#!/usr/bin/env python3
"""One-time deployment: download only executable runtime assets, no patient data.
Pinned Pyodide release; validate wheel digests from release lock, pydicom from PyPI.
Run as an unprivileged deployment user, then serve the directory read-only.
"""
import hashlib, json, os, re, sys, tempfile
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.parse import urlparse
VERSION='0.29.4'
BASE=f'https://cdn.jsdelivr.net/pyodide/v{VERSION}/full/'
ROOT=Path(__file__).resolve().parent/'static'/'runtime'
CORE=['pyodide.js','pyodide.asm.js','pyodide.asm.wasm','python_stdlib.zip','pyodide-lock.json']
TARGETS=['numpy','scipy','scikit-image','pillow']
PYDICOM='3.0.1'
SAFE=re.compile(r'[A-Za-z0-9_.+-]+\Z')

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()

def download(url,name,expected=None):
    if not SAFE.fullmatch(name) or name in ('.','..'): raise ValueError('Unsafe asset name')
    target=ROOT/name
    if expected and target.is_file() and digest(target)==expected:
        print('Verified cached',name,flush=True);return target
    print('Downloading',name,flush=True)
    with tempfile.NamedTemporaryFile(dir=ROOT,delete=False) as out:
        tmp=Path(out.name)
        try:
            with urlopen(Request(url,headers={'User-Agent':'VirtualAngioscopy-runtime-installer/0.7'}),timeout=90) as response:
                if urlparse(response.geturl()).scheme!='https': raise ValueError('HTTPS required')
                h=hashlib.sha256();size=0
                for chunk in iter(lambda:response.read(1024*1024),b''):
                    size+=len(chunk)
                    if size>512*1024*1024: raise ValueError('Runtime asset too large')
                    h.update(chunk);out.write(chunk)
                if expected and h.hexdigest()!=expected: raise ValueError('Runtime asset hash mismatch: '+name)
            out.close();os.replace(tmp,target)
        finally:
            if tmp.exists():tmp.unlink()
    return target

def main():
    ROOT.mkdir(parents=True,exist_ok=True)
    manifest=ROOT/'manifest.json'
    if manifest.exists():
        try:
            m=json.loads(manifest.read_text())
            if m.get('version')==VERSION and m.get('pydicom_version')==PYDICOM and isinstance(m.get('files'),dict) and set(CORE)<=set(m['files']) and m.get('pydicom') in m['files'] and all(SAFE.fullmatch(k) and k not in ('.','..') and (ROOT/k).is_file() and (ROOT/k).resolve().is_relative_to(ROOT.resolve()) and digest(ROOT/k)==v for k,v in m['files'].items()):
                print('Browser runtime already installed and verified.');return
        except (OSError,KeyError,ValueError,TypeError): pass
        manifest.unlink()
    paths={n:download(BASE+n,n) for n in CORE}
    lock=json.loads(paths['pyodide-lock.json'].read_text())
    packages=lock['packages']; seen=set()
    def visit(name):
        key=name.lower().replace('_','-')
        if key in seen:return
        seen.add(key);p=packages[key]
        for dep in p.get('depends',[]):visit(dep)
        f=p['file_name'];sha=p['sha256']
        if not re.fullmatch(r'[0-9a-f]{64}',sha):raise ValueError('Invalid package digest')
        paths[f]=download(BASE+f,f,sha)
    for p in TARGETS:visit(p)
    with urlopen(f'https://pypi.org/pypi/pydicom/{PYDICOM}/json',timeout=60) as response:meta=json.load(response)
    wheel=next(x for x in meta['urls'] if x['filename'].endswith('py3-none-any.whl'))
    name=wheel['filename'];url=wheel['url']
    if urlparse(url).hostname!='files.pythonhosted.org':raise ValueError('Unexpected PyPI wheel host')
    paths[name]=download(url,name,wheel['digests']['sha256'])
    manifest.write_text(json.dumps({'version':VERSION,'pydicom_version':PYDICOM,'pydicom':name,'files':{n:digest(p) for n,p in paths.items()}},indent=2)+'\n')
    print(f'Installed {len(paths)} runtime assets, {sum(p.stat().st_size for p in paths.values())/2**20:.1f} MiB.')

if __name__=='__main__':
    try: main()
    except Exception as e: print('Runtime setup failed:',e,file=sys.stderr);sys.exit(1)
