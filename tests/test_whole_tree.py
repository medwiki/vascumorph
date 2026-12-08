"""Whole scan coverage and explicit branch recovery (synthetic fixtures)."""
from pathlib import Path
import sys,unittest,numpy as np,struct
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
import test_spatial_adaptive as spatial
from engine import Engine
class WholeTreeTests(unittest.TestCase):
 def test_full_length_from_interior_seed(self):
  e,trunk,bone,branch,_=spatial.SpatialTests().setup_case();q=[50,45,45];out=e.segment(q,method='whole',lumen_seeds=[q],opening=0,smooth=0,iterations=0);m=spatial.SpatialTests().pred(e)
  # Include regions outside user seed extrema. Opening may trim acquired ends.
  print('single seed full trunk',float((m&trunk).sum()/trunk.sum()),'bone',int((m&bone).sum()),out['spatial_profile'],flush=True)
  self.assertTrue(m[5,45,45] and m[98,45,45]);self.assertGreater((m&trunk).sum()/trunk.sum(),.94);self.assertEqual(int((m&bone).sum()),0);self.assertTrue(out['spatial_profile']['full_roi']);self.assertEqual(struct.unpack_from('<I',e.export_mesh('stl'),80)[0],out['faces'])
 def test_add_seed_preserve_main_and_branch(self):
  e,trunk,bone,branch,_=spatial.SpatialTests().setup_case();q=[50,45,45];b=[55,17,45];e.segment(q,method='whole',lumen_seeds=[q],opening=0,smooth=0,iterations=0);base=spatial.SpatialTests().pred(e);r=e.segment(q,method='whole',lumen_seeds=[q,b],opening=0,smooth=0,iterations=0);out=spatial.SpatialTests().pred(e);target=branch&~trunk
  print('explicit branch recall',float((out&target).sum()/target.sum()),'base',float((base&target).sum()/target.sum()),'bone',int((out&bone).sum()),r['spatial_profile'],flush=True)
  self.assertTrue(np.all(out[base]));self.assertTrue(out[tuple(b)]);self.assertGreater((out&target).sum()/target.sum(),.85);self.assertGreater((out&target).sum(),(base&target).sum());self.assertEqual(int((out&bone).sum()),0)
 def test_primary_seed_perturbation(self):
  e,*_=spatial.SpatialTests().setup_case();base=None
  for q in ([15,45,45],[50,45,45],[85,45,45],[50,47,45],[50,45,43]):
   e.segment(q,method='whole',lumen_seeds=[q],opening=0,smooth=0,iterations=0);m=spatial.SpatialTests().pred(e)
   if base is None:base=m.copy()
   else:np.testing.assert_array_equal(base,m)
 def test_far_seed_outside_crop(self):
  e,*_=spatial.SpatialTests().setup_case();q=[50,45,45];b=[55,17,45]
  with self.assertRaisesRegex(ValueError,'crop'):e.segment(q,method='whole',lumen_seeds=[q,b],roi=[[0,30,30],[104,80,80]],opening=0,smooth=0,iterations=0)
if __name__=='__main__':unittest.main()
