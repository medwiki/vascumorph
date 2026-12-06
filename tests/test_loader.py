"""Native test of browser file-handle reader, including a >200M voxel series.
Run from patched application root with NumPy/SciPy/scikit-image/Pillow installed.
Optionally pass a DICOM directory as argv[1]. No test DICOM files are written.
"""
import sys, struct, gc
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
import numpy as np
from browser_bridge import BrowserEngine

def element(g,e,vr,data):
    if isinstance(data,str):
        data=data.encode(); data+=b' '*(len(data)%2)
    if isinstance(data,int): data=struct.pack('<H',data)
    return struct.pack('<HH2s',g,e,vr)+(b'\0\0'+struct.pack('<I',len(data)) if vr in (b'OW',b'OB') else struct.pack('<H',len(data)))+data

def synthetic(n,rows,cols):
    pix=np.full((rows,cols),1000,dtype='<u2').tobytes()
    prefix=b'\0'*128+b'DICM'+element(2,16,b'UI',b'1.2.840.10008.1.2.1\0')+element(8,96,b'CS','CT')+element(32,14,b'UI',b'1.2.3.4\0')
    suffix=element(32,55,b'DS','1\\0\\0\\0\\1\\0')+element(40,2,b'US',1)+element(40,16,b'US',rows)+element(40,17,b'US',cols)+element(40,48,b'DS','0.5\\0.5')+element(40,256,b'US',16)+element(40,257,b'US',16)+element(40,258,b'US',15)+element(40,259,b'US',0)+element(40,4178,b'DS','-1024')+element(40,4179,b'DS','1')+element(32736,16,b'OW',pix)
    def read(i): return prefix+element(32,50,b'DS',f'0\\0\\{n-1-i}')+suffix
    bridge=BrowserEngine(read,lambda *_:None)
    result=bridge.open(count=n)
    assert result['shape']==[n,rows,cols]
    assert bridge.e.v.dtype==np.int16 and np.all(bridge.e.v[0]==-24) and np.all(bridge.e.v[-1]==-24)
    assert len(bridge.e.slice_raw(n-1))==rows*cols*3
    print(f'PASS synthetic {result["shape"]}, {n*rows*cols:,} voxels, {bridge.e.v.nbytes/1048576:.1f} MiB',flush=True)
    del bridge; gc.collect()

synthetic(800,512,512)
synthetic(3,1025,8)
synthetic(8200,4,4)
if len(sys.argv)>1:
    files=[p for p in Path(sys.argv[1]).rglob('*') if p.is_file()]
    bridge=BrowserEngine(lambda i:files[i].read_bytes(),lambda *_:None)
    r=bridge.open(count=len(files))
    if isinstance(r['series'],list):r=bridge.open(series=max(r['series'],key=lambda x:x['slices'])['id'])
    print('PASS actual CTA',r['shape'],r['spacing'],flush=True)
    assert len(bridge.e.slice_raw(0))==3*r['shape'][1]*r['shape'][2]
