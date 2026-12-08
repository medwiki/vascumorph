"""Deterministic synthetic study; full acquired trunk and two branches. No patient data."""
import argparse,csv,itertools,time,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import ndimage as ndi

def phantom(sp,gradient,curve,interference):
 sp=np.array(sp);shape=tuple(np.ceil(np.array([84.,90.,90.])/sp).astype(int));z,y,x=np.ogrid[:shape[0],:shape[1],:shape[2]];z=z*sp[0];y=y*sp[1];x=x*sp[2]
 cx=lambda zz:36+curve*3*np.sin(zz*np.pi/84)
 trunk=np.broadcast_to((y-36)**2+(x-cx(z))**2<=9**2,shape).copy()
 def tube(a,b,r):
  a=np.asarray(a);b=np.asarray(b);d=b-a;t=np.clip(((z-a[0])*d[0]+(y-a[1])*d[1]+(x-a[2])*d[2])/(d@d),0,1);return (z-a[0]-t*d[0])**2+(y-a[1]-t*d[1])**2+(x-a[2]-t*d[2])**2<=r*r
 b1=tube([43,36,cx(43)],[43,12,cx(43)],2.5);b2=tube([61,36,cx(61)],[61,66,cx(61)],2.)
 truth=trunk|b1|b2;bone=np.broadcast_to((y-36)**2+(x-62)**2<=8**2,shape).copy()&~truth
 bridge=np.broadcast_to((abs(y-36)<=(1.4 if interference==0 else 2.5))&(x>=cx(z))&(x<=62),shape)&~truth&~bone
 nuisance=np.zeros(shape,bool)
 if interference==2:nuisance=tube([26,36,cx(26)],[26,65,cx(26)],4.5)&~truth
 hu=np.broadcast_to((480+z*0) if gradient==0 else (285+370*z/84),shape);im=np.full(shape,40.,np.float32);im[bone]=550;im[bridge]=hu[bridge];im[nuisance]=480;im[trunk]=hu[trunk];im[b1&~trunk]=420;im[b2&~trunk]=420
 rng=np.random.default_rng(63000+gradient*1000+curve*100+interference*10+int(sp[0]*10));ndi.gaussian_filter(im,.25/sp,output=im,mode='nearest');im+=rng.normal(0,12 if interference==0 else 20,shape).astype(np.float32)
 point=lambda zz,yy,xx:np.rint(np.array([zz,yy,xx])/sp).astype(int).tolist()
 seeds=[point(k,36,cx(k)) for k in (14,42,70)];p=seeds[1];dy=int(round(2/sp[1]));dx=int(round(2/sp[2]));shift=[[p[0],p[1]+dy,p[2]],[p[0],p[1],p[2]-dx]]
 b=[point(43,14,cx(43)),point(61,64,cx(61))];bs=[point(43,16,cx(43)),point(61,62,cx(61))]
 return np.rint(im).astype(np.int16),truth,trunk,bone,nuisance,[b1&~trunk,b2&~trunk],seeds,shift,b,bs

def run(task):
 source,sp,g,c,i=task;sys.path.insert(0,str(Path(source)/'static/py'));from engine import Engine
 im,truth,trunk,bone,nuisance,br,seeds,shift,b,bs=phantom(sp,g,c,i);sp=np.array(sp);v=sp.prod()/1000
 modes=[(method,tag,p,[]) for method in ('highhu','whole') for tag,p in zip(('low','mid','high','shift_y','shift_x'),seeds+shift)]+[('whole','branches',seeds[1],b),('whole','branch_shift',seeds[1],bs)]
 rows=[];masks={}
 for method,tag,p,extra in modes:
  e=Engine();e.v=im;e.sp=sp;t=time.perf_counter();err='';pred=np.zeros(im.shape,bool);faces=0
  try:
   kw={'lumen_seeds':[p]+extra} if method=='whole' else {};info=e.segment(p,method=method,opening=0,smooth=0,iterations=0,**kw);faces=info['faces'];pred[tuple(slice(int(a),int(a+n)) for a,n in zip(e.offset,e.mask.shape))]=e.mask
  except ValueError as ex:err=str(ex)
  n=pred.sum();tp=(pred&truth).sum();rows.append(dict(spacing='x'.join(map(str,sp)),gradient=g,curvature=c,interference=i,method=method,condition=tag,success=int(not err),error=err,seconds=time.perf_counter()-t,faces=faces,dice=2*tp/(n+truth.sum()),trunk_recall=(pred&trunk).sum()/trunk.sum(),axial_coverage=np.mean((pred&trunk).sum(axis=(1,2))>=.5*trunk.sum(axis=(1,2))),branch5_recall=(pred&br[0]).sum()/br[0].sum(),branch4_recall=(pred&br[1]).sum()/br[1].sum(),bone_ml=(pred&bone).sum()*v,nontarget_vessel_ml=(pred&nuisance).sum()*v,fp_ml=(pred&~truth).sum()*v,all_seeds_retained=int(all(pred[tuple(q)] for q in [p]+extra))))
  masks[method,tag]=pred
 for r in rows:
  method,tag=r['method'],r['condition'];pred=masks[method,tag];ref=masks[method,'mid'];r['agreement_mid']=2*(pred&ref).sum()/max(1,pred.sum()+ref.sum());r['core_retained']=(pred&ref).sum()/max(1,ref.sum());r['dice_change_mid']=r['dice']-next(x['dice'] for x in rows if x['method']==method and x['condition']=='mid')
  if tag=='branch_shift':a=masks[method,'branches'];r['branch_seed_agreement']=2*(pred&a).sum()/max(1,pred.sum()+a.sum())
  else:r['branch_seed_agreement']=''
 return rows
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--out',required=True);p.add_argument('--jobs',type=int,default=3);a=p.parse_args();tasks=[(a.source,s,g,c,i) for s,g,c,i in itertools.product([(.8,.8,.8),(1.2,.7,.7)],range(2),range(2),range(3))]
 with open(a.out,'w',newline='') as f,ProcessPoolExecutor(a.jobs) as ex:
  w=None
  for k,rows in enumerate(ex.map(run,tasks)):
   if w is None:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
   w.writerows(rows);f.flush();print(k+1,'/24',flush=True)
