"""Regression tests for formerly limited volumes and branch marker geometry."""
import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"static"/"py"))
from regularize import regularize_lumen
from branches import branch_openings

class TestNew(unittest.TestCase):
    def test_tiles(self):
        z,y,x=np.ogrid[:180,:80,:80]
        m=(y-40)**2+(x-40-2*np.sin(z/13))**2<10**2
        m|=((z-95)**2+(y-40)**2<3**2)&(x>40)&(x<68)
        sp=[1.25,.9,.9]
        a=regularize_lumen(m,sp,lambda *a:None,tile_budget=20_000_000)
        b=regularize_lumen(m,sp,lambda *a:None,tile_budget=1_000_000)
        # Near the actual zero-isosurface there must be no tile seams.
        k=abs(a)<2
        np.testing.assert_allclose(a[k],b[k],atol=1e-5)
        np.testing.assert_array_equal(a>0,b>0)
    def test_long_short_branch(self):
        z,y,x=np.ogrid[:100,:90,:90]
        m=((y-45)**2+(x-45)**2<8**2)&(z>=5)&(z<95)
        m|=((z-50)**2+(y-45)**2<3**2)&(x>=45)&(x<75)
        m|=((z-25)**2+(y-45)**2<2**2)&(x>=45)&(x<55)
        a=branch_openings(m,[1,1,1],[10,20,30])
        self.assertEqual(len(a),1); self.assertGreater(a[0]['length_mm'],5)
        self.assertEqual(a[0]['center'][2],60); self.assertGreater(a[0]['normal'][0],.9)
    def test_large(self):
        # 56 million voxels, beyond the old 55 million ceiling. Sparse but
        # nonempty full-length tube crosses multiple tile boundaries.
        m=np.zeros((350,400,400),bool); y,x=np.ogrid[:400,:400]
        m[:]=((y-200)**2+(x-200)**2<=10**2)
        stages=[]; f=regularize_lumen(m,[1.25,1,1],lambda p,s:stages.append((p,s)))
        self.assertEqual(f.shape,(352,402,402)); self.assertTrue(np.all(f[8:-8,201,201]>0))
        self.assertTrue(np.all(f[:,0,:]<0)); self.assertTrue(np.all(f[:,201,225]<0))
        self.assertGreater(len(stages),2)
        print('PASS 56 million voxel smoothing; tiles:',len(stages)-1,flush=True)
if __name__=='__main__': unittest.main()
