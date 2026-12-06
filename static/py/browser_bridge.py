"""Browser worker adapter. File handles are read individually, never written to MEMFS.
All engine operations return JSON or bytes to the same browser tab.
"""
import json
import gc
import numpy as np
import dicomio
from engine import Engine

class FileIndex:
    def __init__(self, i, reader):
        self.i, self.reader = i, reader
    def read(self):
        return self.reader(self.i)

class BrowserEngine:
    def __init__(self, reader, progress):
        self.reader=reader
        self.progress=progress
        self.e=Engine()
        self.e.progress=progress
        self.groups={}
        self.rejected=0
    def open(self, count=None, series=None):
        if series is None:
            if not isinstance(count,int) or count<3:
                raise ValueError('Choose a folder containing at least 3 files')
            self.groups={}; self.rejected=0
            # Release previous volume before starting a new dataset.
            self.e=Engine(); self.e.progress=self.progress; gc.collect()
            self.groups,self.rejected=dicomio.scan([FileIndex(i,self.reader) for i in range(count)],self.progress)
            if not self.groups: raise ValueError('No supported CT series found; select native single-frame CT DICOM files')
            if len(self.groups)>1:
                return {'series':[{'id':k,'slices':len(v)} for k,v in self.groups.items()]}
            series=next(iter(self.groups))
        if series not in self.groups: raise ValueError('Select an available CT series')
        # Drop the old decoded volume before switching series, retaining only the
        # scan index and local FileIndex references for future series selection.
        self.e=Engine(); self.e.progress=self.progress; gc.collect()
        v,sp,origin,direction=dicomio.load(self.groups[series],self.progress)
        self.e.v,self.e.sp,self.e.origin,self.e.direction=v,sp,origin,direction
        return {'shape':list(v.shape),'spacing':sp.tolist(),'rejected':self.rejected,'series':series,'origin_lps':origin.tolist(),'direction_zyx_lps':direction.tolist()}
    def dispatch(self, op, data):
        if op=='open': return self.open(**data)
        if op=='segment': return self.e.segment(**data)
        if op=='route': return self.e.route(data['seeds'])
        if op=='section': return self.e.section(**data)
        if op=='navigate': return self.e.navigate(**data)
        if op=='slice-raw': return self.e.slice_raw(data['z'])
        if op=='mesh': return self.e.mesh()
        if op=='export': return self.e.export_mesh(data['format'])
        raise ValueError('Unknown browser operation')
    def run(self, op, payload):
        out=self.dispatch(op,json.loads(payload))
        return out if isinstance(out,bytes) else json.dumps(out,allow_nan=False,separators=(',',':'))
