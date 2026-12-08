"""Synthetic nonclinical checks for heterogeneous HU, spatial leakage, and UI input."""
import sys,unittest,struct
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
from engine import Engine
class SpatialTests(unittest.TestCase):
 def setup_case(self):
  e=Engine();e.sp=np.full(3,.8);shape=(104,112,112);z,y,x=np.ogrid[:104,:112,:112];z=z*.8;y=y*.8;x=x*.8
  trunk=np.broadcast_to((y-36)**2+(x-36)**2<=9**2,shape)
  bone=np.broadcast_to((y-36)**2+(x-61)**2<=9**2,shape)
  bridge=np.broadcast_to((abs(y-36)<=2)&(x>=36)&(x<=61),shape)
  branch=np.broadcast_to(((z-44)**2+(x-36)**2<=2.5**2)&(y>=12)&(y<=36),shape)
  # Longitudinal enhancement 285–655 HU, crossing any one seed's core band.
  hu=np.broadcast_to(285+370*z/(83.2),shape)
  e.v=np.full(shape,40,np.int16);e.v[bone]=525;e.v[bridge]=hu[bridge];e.v[trunk]=hu[trunk];e.v[branch&~trunk]=420
  pts=[[5,45,45],[30,45,45],[63,45,45],[98,45,45]]
  return e,trunk,bone,branch,pts
 def pred(self,e):
  m=np.zeros(e.v.shape,bool);m[tuple(slice(int(a),int(a+n)) for a,n in zip(e.offset,e.mask.shape))]=e.mask;return m
 def test_variable_hu_and_bone(self):
  e,trunk,bone,branch,pts=self.setup_case();target=trunk.copy();target[:5]=False;target[99:]=False
  results=[]
  for seed in ([12,45,45],[80,45,45]):
   e.segment(seed,method='highhu',opening=0,iterations=0,smooth=0);old=self.pred(e)
   r=e.segment(seed,method='spatial',aortic_landmarks=pts,opening=0,iterations=0,smooth=0);m=self.pred(e)
   rec=(m&target).sum()/target.sum();print('seed',seed,'old recall',float((old&target).sum()/target.sum()),'new recall',rec,'bone voxels',int((m&bone).sum()),'local HU',r['spatial_profile']['center_hu'])
   self.assertGreater(rec,.95);self.assertEqual(int((m&bone).sum()),0);self.assertGreater(r['spatial_profile']['center_hu'][1]-r['spatial_profile']['center_hu'][0],250)
   self.assertEqual(struct.unpack_from('<I',e.export_mesh('stl'),80)[0],r['faces']);results.append(m)
  np.testing.assert_array_equal(*results)
 def test_branch_recovery(self):
  e,trunk,bone,branch,pts=self.setup_case();r=e.segment([60,45,45],method='spatial',aorta_only=True,aortic_landmarks=pts,opening=0,iterations=0,smooth=0);m=self.pred(e);distal=branch&~trunk;rec=(m&distal).sum()/distal.sum();print('branch recall',rec,'bone voxels',int((m&bone).sum()),'recovered voxels',r['recovered_voxels']);self.assertGreater(rec,.85);self.assertGreater(r['recovered_voxels'],0)
 def test_terminal_escape(self):
  # A distal continuation attaches only to the first endpoint and runs
  # outside the selected territory; a separate mid-trunk branch must survive.
  sp=np.ones(3);shape=(80,48,48);core=np.zeros(shape,bool);core[20:61,20:29,20:29]=1
  extra=np.zeros(shape,bool);extra[4:21,23:26,23:26]=1;extra[38:43,26:44,23:26]=1;extra&=~core
  line=np.array([[z,24,24] for z in range(20,61)],float);tangent=np.tile([1.,0,0],(len(line),1));r=np.full(len(line),4.)
  old,n=Engine.prune_aortic_extensions(extra.copy(),core,sp);new,n=Engine.prune_aortic_extensions(extra.copy(),core,sp,terminal_track=(line,tangent,r))
  self.assertTrue(old[8,24,24]);self.assertFalse(new[8,24,24]);self.assertTrue(new[40,40,24]);self.assertGreater(n,0)
 def test_landmarks_required(self):
  e,*_=self.setup_case()
  with self.assertRaisesRegex(ValueError,'2–32'):e.segment([12,45,45],method='spatial',opening=0)
if __name__=='__main__':unittest.main()
