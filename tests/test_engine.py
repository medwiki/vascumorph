import sys,unittest, numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"static"/"py"))
from engine import Engine
class TestEngine(unittest.TestCase):
 def setUp(self):
  self.e=Engine(); z,y,x=np.ogrid[:100,:65,:65]; self.e.v=np.where(np.broadcast_to((y-32)**2+(x-32)**2<=100,(100,65,65)),300,0).astype(np.int16); self.e.sp=np.ones(3)
 def test_cylinder(self):
  e=self.e; m=e.segment([50,32,32],res=1,opening=0); self.assertGreater(m['faces'],0); self.assertEqual(len(e.mesh()),8+12*m['vertices']+12*m['faces']); r=e.route([[10,32,32],[90,32,32]]); self.assertAlmostEqual(r['lengths'][-1],80,delta=2); s=e.section([32,32,50],[0,0,1]); self.assertAlmostEqual(s['area'],np.pi*100,delta=20); self.assertAlmostEqual(s['equivalent'],20,delta=1); self.assertAlmostEqual(s['max'],20,delta=1.5); self.assertAlmostEqual(s['min'],20,delta=1.5); self.assertFalse(s['clipped'])
 def test_exports_and_navigation(self):
  import struct
  e=self.e;m=e.segment([50,32,32],res=0,opening=0); b=e.export_mesh('stl');self.assertEqual(len(b),84+50*m['faces']);self.assertEqual(struct.unpack_from('<I',b,80)[0],m['faces']); self.assertGreater(m['mesh_volume_mm3'],0); self.assertLessEqual(m['max_mesh_displacement_mm'],.601)
  self.assertTrue(e.export_mesh('ply').startswith(b'ply\n')); self.assertEqual(e.export_mesh('obj').count(b'\nf '),m['faces'])
  r=e.navigate([32,32,50],[32,32,55]); self.assertFalse(r['blocked']);self.assertEqual(r['position'],[32,32,55]);r=e.navigate([32,32,50],[47,32,50]);self.assertTrue(r['blocked']);self.assertLess(r['position'][0],43)
  s=e.section([32,32,50],[0,0,1]); self.assertGreater(len(s['contour']),10)
 def test_guarded_bone_bridge(self):
  # Same-HU adjacent structure, linked by a narrow sheet that native v0.2 opening retains.
  e=self.e;e.sp=np.array([1.25,.645,.645]);z,y,x=np.ogrid[:80,:90,:100];vessel=(y-40)**2+(x-25)**2<=12**2;bone=(y-40)**2+(x-75)**2<=15**2;bridge=(abs(y-40)<=1)&(x>=25)&(x<=75)
  e.v=np.where(np.broadcast_to(vessel|bone|bridge,(80,90,100)),300,0).astype(np.int16)
  # Three native rows become one coarse row; coarse opening removes the bridge.
  native=e.segment([40,40,25],method='native',opening=1,iterations=0);guarded=e.segment([40,40,25],method='guarded',opening=1,iterations=0)
  self.assertLess(guarded['volume_mm3'],native['volume_mm3']);self.assertLess(guarded['bounds'][1][0],60*.645)
 def test_raw_slice(self):
  e=self.e;z=50;n=e.v.shape[1]*e.v.shape[2];b=e.slice_raw(z);self.assertEqual(len(b),n*3);np.testing.assert_array_equal(np.frombuffer(b,dtype='<i2',count=n).reshape(e.v.shape[1:]),e.v[z]);self.assertFalse(any(b[2*n:]));e.segment([50,32,32],opening=0);b=e.slice_raw(z);m=np.frombuffer(b,dtype=np.uint8,offset=2*n).reshape(e.v.shape[1:]);self.assertEqual(m[32,32],1);self.assertEqual(m[0,0],0)
  with self.assertRaises(ValueError):e.slice_raw(-1)
 def test_smooth_vascular_regularizes_wall(self):
  # Known cylinder with a 3 mm outward bump, an inward pit, an enclosed cavity,
  # and an attached 6 mm branch. Use anisotropic physical voxel dimensions.
  e=self.e; e.sp=np.array([1.,.5,.5]); z,y,x=np.ogrid[:100,:100,:100]; Z=z*1.;Y=(y-50)*.5;X=(x-50)*.5
  m=np.broadcast_to(Y**2+X**2<=100,(100,100,100)).copy()
  m|=((Z-40)**2+Y**2+(X-10)**2<=3**2)
  m&=~((Z-60)**2+Y**2+(X-10)**2<=3**2)
  m&=~((Z-50)**2+Y**2+X**2<=2**2)
  m|=((Z-75)**2+Y**2<=3**2)&(X>=0)&(X<=20)
  e.v=np.where(m,300,0).astype(np.int16)
  standard=e.segment([20,50,50],opening=0,method='native'); v=e.verts.copy()
  def extreme(v,z):
   k=(abs(v[:,2]-z)<1)&(abs(v[:,1]-25)<1)&(v[:,0]>25)
   return v[k,0].max() if z==40 else v[k,0].min()
  bump=extreme(v,40); pit=extreme(v,60)
  new=e.segment([20,50,50],opening=0,method='native',smooth_vascular=True); v=e.verts
  self.assertLess(abs(extreme(v,40)-35),abs(bump-35)); self.assertLess(abs(extreme(v,60)-35),abs(pit-35))
  self.assertTrue(e.mask[tuple(np.rint((np.array([50,50,50])-e.offset)/e.step).astype(int))]); self.assertGreater(new['bounds'][1][0],41)
  r=e.route([[20,50,50],[75,50,85]]); self.assertGreater(r['lengths'][-1],50)
  # All mesh edges occur exactly twice (closed manifold edge test).
  f=e.faces; ed=np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1); self.assertTrue(np.all(np.unique(ed,axis=0,return_counts=True)[1]==2))
 def test_invalid_seed(self):
  with self.assertRaises(ValueError):self.e.segment([-1,0,0])
if __name__=='__main__':unittest.main()
