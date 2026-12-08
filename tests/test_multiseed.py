"""Unordered seeds, automatic branch recovery, and graph terminal protection."""
from pathlib import Path
import sys,unittest,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'static/py'))
from test_spatial_adaptive import SpatialTests
from engine import Engine
class MultiSeedTests(unittest.TestCase):
 def test_unordered_and_automatic_branch(self):
  helper=SpatialTests();e,trunk,bone,branch,pts=helper.setup_case();seeds=[pts[0],pts[-1]];results=[];target=trunk.copy();target[:5]=False;target[99:]=False
  for q in (seeds,seeds[::-1]):
   r=e.segment(q[0],method='multiseed',lumen_seeds=q,opening=0,iterations=0,smooth=0);m=helper.pred(e);results.append(m)
   print('2 seeds',r['spatial_profile'],'trunk',float((m&target).sum()/target.sum()),'branch',float((m&(branch&~trunk)).sum()/(branch&~trunk).sum()),'bone',int((m&bone).sum()),flush=True)
   self.assertGreater((m&target).sum()/target.sum(),.95);self.assertGreater((m&(branch&~trunk)).sum()/(branch&~trunk).sum(),.85);self.assertEqual(r['spatial_profile']['seed_count'],2)
  np.testing.assert_array_equal(*results)
 def test_seed_on_branch(self):
  helper=SpatialTests();e,trunk,bone,branch,pts=helper.setup_case();seeds=[pts[0],pts[2],pts[-1],[55,17,45]]
  r=e.segment(seeds[0],method='multiseed',lumen_seeds=seeds,opening=0,iterations=0,smooth=0);m=helper.pred(e);self.assertTrue(all(m[tuple(q)] for q in seeds));self.assertGreater((m&(branch&~trunk)).sum()/(branch&~trunk).sum(),.85);print('branch seed retained',r['spatial_profile'],flush=True)
 def test_thin_explicit_branch(self):
  sp=.6;shape=(90,100,100);z,y,x=np.ogrid[:90,:100,:100];z=z*sp;y=y*sp;x=x*sp
  trunk=np.broadcast_to((y-30)**2+(x-30)**2<=8**2,shape);branch=np.broadcast_to(((z-27)**2+(x-30)**2<=1.4**2)&(y>=10)&(y<=30),shape)
  e=Engine();e.sp=np.full(3,sp);e.v=np.full(shape,40,np.int16);e.v[trunk|branch]=450;pts=[[8,50,50],[78,50,50],[45,20,50]]
  r=e.segment(pts[0],method='multiseed',lumen_seeds=pts,opening=1,iterations=0,smooth=0);m=SpatialTests().pred(e)
  self.assertGreater(r['spatial_profile']['unopened_retry_links'],0);self.assertTrue(all(m[tuple(q)] for q in pts));self.assertGreater((m&branch&~trunk).sum()/(branch&~trunk).sum(),.95)
 def test_validate(self):
  e,*_=SpatialTests().setup_case()
  with self.assertRaisesRegex(ValueError,'at least two'):e.segment([5,45,45],method='multiseed',lumen_seeds=[[5,45,45]],opening=0)
 def test_graph_terminal(self):
  sp=np.ones(3);shape=(80,48,48);core=np.zeros(shape,bool);core[20:61,20:29,20:29]=1
  extra=np.zeros(shape,bool);extra[4:21,23:26,23:26]=1;extra[38:43,26:44,23:26]=1;extra&=~core
  line=np.array([[z,24,24] for z in range(20,61)],float);tags=np.full(len(line),-1);tags[:9]=0;tags[-9:]=1
  term=(line,tags,np.array([line[0],line[-1]]),np.array([[-1.,0,0],[1.,0,0]]));out,n=Engine.prune_aortic_extensions(extra,core,sp,graph_terminal=term);self.assertFalse(out[8,24,24]);self.assertTrue(out[40,40,24]);self.assertGreater(n,0)
if __name__=='__main__':unittest.main()
