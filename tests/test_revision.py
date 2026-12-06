"""Synthetic regression tests for branch recovery, route anchors and mask export."""
import io,sys,unittest
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
from engine import Engine
class RevisionTests(unittest.TestCase):
 def test_branch_bone_and_mask_roundtrip(self):
  e=Engine();e.sp=np.full(3,.6);z,y,x=np.ogrid[:64,:104,:124];z=z*.6;y=y*.6;x=x*.6;shape=(64,104,124)
  vessel=np.broadcast_to((x-18)**2+(y-31.2)**2<=64,shape);bone=np.broadcast_to((x-51)**2+(y-31.2)**2<=100,shape);bridge=np.broadcast_to((abs(y-31.2)<=.6)&(x>=18)&(x<=51),shape)
  b=np.broadcast_to(((x-18)**2+(z-19.2)**2<=4)&(y>=9.6)&(y<=31.2),shape);distal=b&np.broadcast_to(y<=18,shape)
  im=np.full(shape,50,np.float32);im[bone]=650;im[bridge&~bone]=380;im[b]=490;im[vessel]=600;ndi.gaussian_filter(im,.45/e.sp,output=im);e.v=np.rint(im).astype(np.int16)
  def pred():
   m=np.zeros(shape,bool);m[tuple(slice(a,a+n) for a,n in zip(e.offset,e.mask.shape))]=e.mask;return m
  e.segment([32,52,30],method='auto');before=pred();e.segment([32,52,30],method='branch');after=pred();self.assertGreater((after&distal).sum(),(before&distal).sum());self.assertGreater((after&distal).sum()/distal.sum(),.9);self.assertEqual((after&bone).sum(),0)
  with np.load(io.BytesIO(e.export_mesh('npz')),allow_pickle=False) as m:
   np.testing.assert_array_equal(m['mask'],e.mask);np.testing.assert_array_equal(m['offset_zyx'],e.offset);np.testing.assert_array_equal(m['step_zyx'],e.step)
  with self.assertRaises(ValueError):e.segment([32,52,30],method='branch',res=2)
 def test_route_waypoints(self):
  e=Engine();e.sp=np.array([1.,.6,.6]);z,y,x=np.ogrid[:64,:64,:64];e.v=np.where(np.broadcast_to((y-32)**2+(x-32)**2<=14**2,(64,64,64)),600,50).astype(np.int16);e.segment([32,32,32],method='auto')
  seeds=[[10,32,32],[27,32,32],[50,32,32]];r=e.route(seeds);np.testing.assert_allclose(r['lengths'][-1],40,atol=1e-8);pts=np.asarray(r['points']);expected=np.array(seeds)*e.sp
  for pt in expected[:,::-1]:self.assertTrue(np.any(np.all(np.isclose(pts,pt),axis=1)))
if __name__=='__main__':unittest.main()
