"""A connected high-face-count phantom tests removal of the mesh quota."""
import sys,struct,time
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
from engine import Engine

def run():
 e=Engine();e.sp=np.array([1.25]*3)
 # Parallel thin plates connected by one transverse strip. This is a mesh
 # stress fixture, not a vessel model or a segmentation-quality experiment.
 e.v=np.full((112,120,128),50,np.int16);e.v[:,:,::2]=300;e.v[:,0,:]=300
 start=time.monotonic();info=e.segment([56,0,64],method='native',opening=0,smooth=0,iterations=0)
 assert info['faces']>3_000_000,info['faces'];assert e.faces.shape==(info['faces'],3);assert int(e.faces.max())<len(e.verts)
 out=e.export_mesh('stl');assert struct.unpack_from('<I',out,80)[0]==info['faces'];assert len(out)==84+50*info['faces']
 print(f'PASS {info["faces"]:,} triangles; {info["vertices"]:,} vertices; STL {len(out):,} bytes; {time.monotonic()-start:.2f} s',flush=True)
if __name__=='__main__':run()
