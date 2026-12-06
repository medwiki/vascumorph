"""v0.4/v0.6.3 local CT reader adapted to browser RAM file handles. No upload or fixed volume-size quota."""
from pathlib import Path
import struct, math, numpy as np
from io import BytesIO
LONG={b'OB',b'OW',b'SQ',b'UN',b'UT',b'OF',b'OD',b'OL',b'OV',b'UC',b'UR',b'SV',b'UV'}
TAGS={'syntax':(2,16),'modality':(8,96),'series':(32,14),'position':(32,50),'orientation':(32,55),'rows':(40,16),'cols':(40,17),'spacing':(40,48),'bits':(40,256),'stored':(40,257),'high':(40,258),'signed':(40,259),'samples':(40,2),'intercept':(40,4178),'slope':(40,4179),'frames':(40,8),'pixel':(32736,16)}
REV={v:k for k,v in TAGS.items()}
def native(path, pixels=False):
    with (BytesIO(path) if isinstance(path,bytes) else open(path,'rb')) as f:
        f.seek(0,2); size=f.tell(); f.seek(0)
        f.seek(128)
        if f.read(4)!=b'DICM': raise ValueError('Not Part 10 DICOM')
        d={}
        while (h:=f.read(8)) and len(h)==8:
            g,e,vr=struct.unpack('<HH2s',h[:6]); l=struct.unpack('<I',f.read(4))[0] if vr in LONG else struct.unpack('<H',h[6:])[0]
            if g!=2 and d.get('syntax')!='1.2.840.10008.1.2.1': raise ValueError('Native reader needs Explicit VR Little Endian')
            if l==0xffffffff: raise ValueError('Undefined-length element; install pydicom')
            if l>size-f.tell(): raise ValueError('Truncated DICOM element')
            k=REV.get((g,e))
            if k=='pixel':
                if pixels: d[k]=f.read(l)
                break
            if k:
                raw=f.read(l)
                d[k]=struct.unpack('<H',raw)[0] if vr==b'US' and l==2 else raw.decode('ascii',errors='replace').strip(' \x00')
            else: f.seek(l,1)
    return d

def read(path,pixels=False,strict=False):
    if hasattr(path,'read'): path=path.read()
    try:
        d=native(path,pixels)
        if pixels:
            if int(d.get('bits',0))!=16 or int(d.get('samples',1))!=1 or int(d.get('frames',1))!=1: raise ValueError('Only single-frame 16-bit CT supported natively')
            rows,cols=int(d['rows']),int(d['cols'])
            if rows<1 or cols<1 or len(d['pixel'])!=2*rows*cols: raise ValueError('Invalid pixel dimensions')
            stored=int(d.get('stored',16)); high=int(d.get('high',stored-1))
            if not 1<=stored<=16 or not stored-1<=high<=15: raise ValueError('Invalid stored bits')
            a=np.frombuffer(d['pixel'],dtype='<u2').astype(np.int32); a=(a >> (high-stored+1)) & ((1<<stored)-1)
            if int(d.get('signed',0)): a=(a ^ (1<<(stored-1)))-(1<<(stored-1))
            d['array']=a.reshape(int(d['rows']),int(d['cols'])).astype(np.float32)*float(d.get('slope',1))+float(d.get('intercept',0))
        return d
    except MemoryError: raise
    except Exception as err:
        if strict: raise
        try: import pydicom
        except ImportError: raise err
        ds=pydicom.dcmread(BytesIO(path) if isinstance(path,bytes) else path,stop_before_pixels=not pixels); d={}
        names={'modality':'Modality','series':'SeriesInstanceUID','position':'ImagePositionPatient','orientation':'ImageOrientationPatient','rows':'Rows','cols':'Columns','spacing':'PixelSpacing','frames':'NumberOfFrames'}
        for k,v in names.items():
            if hasattr(ds,v):
                x=getattr(ds,v); d[k]='\\'.join(map(str,x)) if k in ('position','orientation','spacing') else x
        if pixels:
            if int(d.get('frames',1))!=1: raise ValueError('Enhanced multi-frame CT not supported')
            d['array']=ds.pixel_array.astype(np.float32)*float(ds.get('RescaleSlope',1))+float(ds.get('RescaleIntercept',0))
        return d

def vec(d,key): return np.array(str(d[key]).split('\\'),float)
def scan(folder,progress=lambda *a:None):
    groups={}; rejected=0
    files=folder if isinstance(folder,list) else [f for f in Path(folder).rglob('*') if f.is_file()]
    for i,f in enumerate(files):
        if i%8==0: progress(5+25*i/max(1,len(files)),"Scanning local DICOM headers")
        try:
            d=read(f)
            if d.get('modality')!='CT' or int(d.get('frames',1))!=1: continue
            for k in ('position','orientation','spacing','series','rows','cols'): assert k in d
            groups.setdefault(str(d['series']),[]).append((f,d))
        except MemoryError: raise
        except Exception: rejected+=1
    return groups,rejected

def load(items,progress=lambda *a:None):
    if len(items)<3: raise ValueError('CT series requires at least 3 slices')
    d=items[0][1]; ori=vec(d,'orientation'); x,y=ori[:3],ori[3:]; z=np.cross(x,y); sy,sx=vec(d,'spacing'); items=sorted(items,key=lambda a: np.dot(vec(a[1],'position'),z)); positions=np.array([vec(a[1],'position') for a in items]); loc=positions@z; dz=np.median(np.diff(loc));
    if len(items)<3 or dz<=0 or np.max(abs(np.diff(loc)-dz))>max(.05,dz*.05): raise ValueError('Nonuniform or duplicate slice positions')
    if np.max(np.linalg.norm(positions-positions[0]-(loc-loc[0])[:,None]*z,axis=1))>.1: raise ValueError('Gantry tilt / in-plane drift not supported')
    for _,a in items:
        if not np.allclose(vec(a,'orientation'),ori,atol=1e-4) or not np.allclose(vec(a,'spacing'),[sy,sx]) or (int(a['rows']),int(a['cols']))!=(int(d['rows']),int(d['cols'])): raise ValueError('Inconsistent series geometry')
    if not np.isfinite([*ori,*z,sy,sx,dz]).all() or min(sy,sx,dz)<=0 or abs(np.linalg.norm(x)-1)>.001 or abs(np.linalg.norm(y)-1)>.001 or abs(np.dot(x,y))>.001: raise ValueError('Invalid DICOM geometry')
    shape=(len(items),int(d['rows']),int(d['cols']))
    if min(shape)<1: raise ValueError('Invalid CT dimensions')
    # Use Python integers: np.prod can overflow on wasm32. Only enforce the
    # actual NumPy addressable array limit, not the previous server quota.
    nbytes=math.prod(shape)*np.dtype(np.int16).itemsize
    if nbytes>np.iinfo(np.intp).max: raise ValueError('CTA exceeds this browser runtime’s maximum addressable array size; select a smaller series')
    try: v=np.empty(shape,np.int16)
    except MemoryError as e: raise MemoryError(f'Insufficient client memory for CTA ({nbytes/1048576:.0f} MiB decoded); close other tabs or select a smaller series') from e
    for i,(f,_) in enumerate(items):
        if i%4==0: progress(30+65*i/len(items),f'Decoding slice {i+1}/{len(items)}')
        arr=read(f,True)['array']
        if arr.shape!=shape[1:] or not np.isfinite(arr).all(): raise ValueError('Invalid CT pixel data')
        v[i]=np.clip(np.rint(arr),-32768,32767).astype(np.int16)
    progress(99,'Finalizing CTA volume')
    return v,np.array([dz,sy,sx]),positions[0],np.array([z,y,x]).T
