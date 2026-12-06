"""Synthetic, nonclinical tests for guided positive selection and large components."""
import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
from engine import Engine
class GuidedTests(unittest.TestCase):
 def test_vertebra_chamber_pulmonary(self):
  e=Engine();e.sp=np.ones(3)*.8
  shape=(96,104,104);z,y,x=np.ogrid[:96,:104,:104];z=z*.8;y=y*.8;x=x*.8
  trunk=np.broadcast_to(((x-31.2)**2+(y-40)**2<=9**2),shape)
  bone=np.broadcast_to(((x-56)**2+(y-40)**2<=10**2),shape)
  bridge=np.broadcast_to((abs(y-40)<=3.2)&(x>=31.2)&(x<=56),shape)
  chamber=np.broadcast_to(((z-8)**2+(y-40)**2+(x-31.2)**2<=19**2),shape)
  pulmonary=np.broadcast_to(((z-44)**2+(x-31.2)**2<=4**2)&(y>=40)&(y<=73),shape)
  e.v=np.full(shape,40,np.int16)
  for k in (bone,bridge,chamber,pulmonary,trunk):e.v[k]=600
  seed=[55,50,39];landmarks=[[38,50,39],[60,50,39],[90,50,39]]
  def pred():
   out=np.zeros(shape,bool);out[tuple(slice(a,a+n) for a,n in zip(e.offset,e.mask.shape))]=e.mask;return out
  e.segment(seed,method='highhu',opening=1,smooth=0,iterations=0);base=pred()
  r=e.segment(seed,method='highhu',opening=1,smooth=0,iterations=0,aorta_only=True,aortic_landmarks=landmarks);out=pred()
  target=trunk&(z>=38*.8)&(z<=90*.8);other=(bone|chamber|pulmonary)&~trunk
  rec=(out&target).sum()/target.sum();leak=(out&other).sum();old=(base&other).sum()
  print('guided phantom: target recall',round(rec,4),'off-target voxels',int(old),'->',int(leak),'bone voxels',int((out&bone).sum()),'pulmonary voxels',int((out&pulmonary&~trunk).sum()))
  self.assertGreater(rec,.93);self.assertLess(leak,old*.05);self.assertEqual((out&bone).sum(),0);self.assertTrue(r['aorta_only'])
  # A directly fused pulmonary-like tube is indistinguishable from a branch.
  # Explicit off-trunk selection removes it without touching the trunk.
  self.assertGreater((out&pulmonary&~trunk).sum(),0)
  r=e.segment(seed,method='highhu',opening=1,smooth=0,iterations=0,aorta_only=True,aortic_landmarks=landmarks,branch_exclude_points=[[55,85,39]])
  out=pred();self.assertLess((out&pulmonary&~trunk).sum(),400);self.assertGreater(r['excluded_branch_voxels'],0);self.assertGreater((out&target).sum()/target.sum(),.93)
  with self.assertRaisesRegex(ValueError,'2–32'):e.segment(seed,method='highhu',aorta_only=True,aortic_landmarks=[])
 def test_guided_branch_recovery(self):
  e=Engine();e.sp=np.ones(3)*.8
  shape=(96,104,104);z,y,x=np.ogrid[:96,:104,:104];z=z*.8;y=y*.8;x=x*.8
  trunk=np.broadcast_to(((x-31.2)**2+(y-40)**2<=9**2),shape);bone=np.broadcast_to(((x-56)**2+(y-40)**2<=10**2),shape)
  bridge=np.broadcast_to((abs(y-40)<=3.2)&(x>=31.2)&(x<=56),shape)
  branch=np.broadcast_to(((z-44)**2+(x-31.2)**2<=2**2)&(y>=12)&(y<=40),shape);distal=branch&~trunk
  e.v=np.full(shape,40,np.int16)
  for k in (bone,bridge,trunk,branch):e.v[k]=600
  def pred():
   m=np.zeros(shape,bool);m[tuple(slice(a,a+n) for a,n in zip(e.offset,e.mask.shape))]=e.mask;return m
  e.segment([55,50,39],method='branch',opening=1,smooth=0,iterations=0);base=pred()
  e.segment([55,50,39],method='branch',opening=1,smooth=0,iterations=0,aortic_guided=True,aortic_landmarks=[[5,50,39],[40,50,39],[90,50,39]]);out=pred()
  self.assertGreater((base&bone).sum(),0);self.assertEqual((out&bone).sum(),0);self.assertGreater((out&distal).sum()/distal.sum(),.95)
  print('guided branch phantom: bone voxels',int((base&bone).sum()),'->',int((out&bone).sum()),'distal recall',float((out&distal).sum()/distal.sum()))
 def test_aortic_tree_systemic_branch_preservation(self):
  e=Engine();e.sp=np.full(3,.8);shape=(112,128,128);z,y,x=np.ogrid[:112,:128,:128];z=z*.8;y=y*.8;x=x*.8
  trunk=np.broadcast_to(((x-48)**2+(y-48)**2<=9**2),shape)
  chamber=np.broadcast_to(((z-8)**2+(y-48)**2+(x-48)**2<=19**2),shape)
  pulmonary=np.broadcast_to(((z-8)**2+(y-48)**2<=5**2)&(x>=48)&(x<=91),shape)
  bone=np.broadcast_to(((x-74)**2+(y-48)**2<=9**2),shape)
  # Three disjoint systemic branches of differing size and direction.
  branches=[np.broadcast_to(((z-39.2)**2+(x-48)**2<=1.6**2)&(y>=15)&(y<=48),shape),np.broadcast_to(((z-57.6)**2+(x-48)**2<=3.2**2)&(y>=48)&(y<=84),shape),np.broadcast_to(((z-73.6)**2+(y-48)**2<=5.6**2)&(x>=14)&(x<=48),shape)]
  e.v=np.full(shape,40,np.int16);e.v[bone]=650;e.v[chamber|pulmonary]=600;e.v[trunk]=600
  for b in branches:e.v[b&~trunk]=490
  seed=[60,60,60];pts=[[42,60,60],[70,60,60],[106,60,60]]
  def pred():
   m=np.zeros(shape,bool);m[tuple(slice(a,a+n) for a,n in zip(e.offset,e.mask.shape))]=e.mask;return m
  r=e.segment(seed,method='auto',aorta_only=True,aortic_landmarks=pts,opening=1,smooth=0,iterations=0);out=pred()
  recalls=[float((out&b&~trunk).sum()/(b&~trunk).sum()) for b in branches]
  print('aortic tree: branch recalls',recalls,'cardiac/pulmonary overlap',int((out&(chamber|pulmonary)&~trunk).sum()),'bone',int((out&bone).sum()))
  self.assertGreater(min(recalls),.85);self.assertEqual((out&(chamber|pulmonary)&~trunk).sum(),0);self.assertEqual((out&bone).sum(),0)
  # A target outside the terminal plane is recoverable only by explicit positive guidance.
  extra=np.broadcast_to(((z-83.2)**2+(x-48)**2<=3.2**2)&(y>=48)&(y<=84),shape)
  e.v[extra&~trunk]=490
  pts2=[[42,60,60],[70,60,60],[100,60,60]]
  target=[104,94,60]
  e.segment(seed,method='auto',aorta_only=True,aortic_landmarks=pts2,opening=1,smooth=0,iterations=0);self.assertFalse(pred()[tuple(target)])
  r=e.segment(seed,method='auto',aorta_only=True,aortic_landmarks=pts2,branch_keep_points=[target],opening=1,smooth=0,iterations=0);out=pred()
  self.assertTrue(out[tuple(target)])
  with self.assertRaisesRegex(ValueError,'protected aortic trunk'):e.segment(seed,method='auto',aorta_only=True,aortic_landmarks=pts,branch_exclude_points=[seed],opening=1,smooth=0,iterations=0)
 def test_oversized_extension_rejection(self):
  sp=np.ones(3);core=np.zeros((64,64,64),bool);core[:,29:35,29:35]=True
  extra=np.zeros_like(core);extra[20:24,32:54,30:34]=True;extra[40:44,32:54,30:34]=True
  extra[34:57,52:64,20:50]=True;extra&=~core
  out,removed=Engine.prune_aortic_extensions(extra,core,sp,max_volume_mm3=2000.)
  self.assertTrue(out[21,52,32]);self.assertFalse(out[45,59,30]);self.assertGreater(removed,2000)
  print('oversized-extension test:',removed,'voxels rejected; separate branch retained')
 def test_large_branch_pipeline(self):
  shape=(440,440,420);e=Engine();e.sp=np.ones(3)*.6;e.v=np.full(shape,50,np.int16)
  Y,X=np.ogrid[:440,:420];e.v[:,(Y-20)**2+(X-20)**2<=9**2]=600
  Z,X=np.ogrid[:440,:420];e.v.transpose(1,0,2)[:,(Z-420)**2+(X-20)**2<=9**2]=600
  Z,Y=np.ogrid[:440,:440];e.v.transpose(2,0,1)[:,(Z-420)**2+(Y-420)**2<=9**2]=600
  original=e.tiled_component;calls=[]
  def checked(m,p,sp):
   calls.append(m.size);return original(m,p,sp)
  e.tiled_component=checked;r=e.segment([210,20,20],method='branch',opening=1,smooth=0,iterations=0)
  self.assertTrue(calls and all(n>80_000_000 for n in calls));self.assertGreater(r['faces'],0)
  print('full branch pipeline:',shape,'ROI',calls,'triangles',r['faces'])
 def test_tiled_component_above_80million(self):
  m=np.zeros((440,440,420),bool);m[20:421,200:204,200:204]=1;m[200:204,200:421,200:204]=1;m[200:204,420:424,200:204]=1;m[10:30,10:30,10:30]=1
  out,p=Engine.tiled_component(m,np.array([50,201,201]),np.ones(3));self.assertEqual(int(out.sum()),int(m.sum()-8000));self.assertFalse(out[20,20,20]);print('tiled propagation:',m.size,'voxels, exact foreground count',int(out.sum()))
 def test_tiled_equivalence(self):
  rng=np.random.default_rng(11);m=rng.random((37,42,51))>.45;m[18,21,25]=1;p=np.array([18,21,25]);sp=np.array([.6,.7,1.]);a,_=Engine.seeded_component(m,p,sp);b,_=Engine.tiled_component(m,p,sp,tile_size=9);np.testing.assert_array_equal(a,b)
if __name__=='__main__':unittest.main()
