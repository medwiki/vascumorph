"""Native repeated-series lifecycle with real synthetic DICOM bytes."""
import sys, struct
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
import numpy as np
from browser_bridge import BrowserEngine

def el(g,t,vr,v):
    if isinstance(v,int):v=struct.pack('<H',v)
    if isinstance(v,str):
        v=v.encode('ascii');v+=(b'\0' if vr==b'UI' else b' ') if len(v)%2 else b''
    return struct.pack('<HH2s',g,t,vr)+(b'\0\0'+struct.pack('<I',len(v)) if vr==b'OW' else struct.pack('<H',len(v)))+v

def series(uid,n,hu,duplicate=False):
    pre=b'\0'*128+b'DICM'+el(2,16,b'UI','1.2.840.10008.1.2.1')+el(8,96,b'CS','CT')+el(32,14,b'UI',uid)
    pix=np.full((16,16),hu+1024,dtype='<u2').tobytes()
    suf=el(32,55,b'DS','1\\0\\0\\0\\1\\0')+el(40,2,b'US',1)+el(40,16,b'US',16)+el(40,17,b'US',16)+el(40,48,b'DS','1\\1')+el(40,256,b'US',16)+el(40,257,b'US',16)+el(40,258,b'US',15)+el(40,259,b'US',0)+el(40,4178,b'DS','-1024')+el(40,4179,b'DS','1')+el(32736,16,b'OW',pix)
    return [pre+el(32,50,b'DS',f'0\\0\\{0 if duplicate else z}')+suf for z in range(n)]
files=series('1.2.3.1',4,300)+series('1.2.3.2',6,600)+series('1.2.3.3',3,450,True)
bridge=BrowserEngine(lambda i:files[i],lambda *_:None)
r=bridge.open(count=len(files));assert len(r['series'])==3
r=bridge.open(series='1.2.3.1');assert r['shape']==[4,16,16] and np.all(bridge.e.v==300)
bridge.e.mask=np.ones((4,16,16),dtype=bool)
r=bridge.open(series='1.2.3.2');assert r['shape']==[6,16,16] and np.all(bridge.e.v==600) and bridge.e.mask is None and len(bridge.groups)==3
try:bridge.open(series='1.2.3.3')
except ValueError as exc:assert 'Nonuniform' in str(exc)
else:raise AssertionError('invalid series accepted')
assert bridge.e.v is None and len(bridge.groups)==3
r=bridge.open(series='1.2.3.1');assert r['shape']==[4,16,16] and np.all(bridge.e.v==300)
files=series('1.2.3.4',5,700);r=bridge.open(count=len(files));assert r['shape']==[5,16,16] and np.all(bridge.e.v==700) and list(bridge.groups)==['1.2.3.4']
r=bridge.open(series='1.2.3.4');assert np.all(bridge.e.v==700)
print('PASS native DICOM scan index retention, multiple series switches, rejected series recovery and replacement dataset')
