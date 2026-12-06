import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
import struct
from scipy.spatial import ConvexHull, distance
from skimage.measure import marching_cubes, find_contours
from skimage.graph import MCP_Geometric
from PIL import Image
from io import BytesIO
import dicomio
from regularize import regularize_lumen, LARGE_SIGMA_MM
from branches import branch_openings
class Engine:
    def __init__(self): self.v=None; self.mask=None; self.path=None; self.progress=lambda *a:None
    def open(self,folder,series=None):
        # Native convenience entry point; browser uses the file-handle adapter.
        reader=dicomio
        groups,rejected=reader.scan(folder,self.progress)
        if not groups: raise ValueError('No supported CT series found')
        if series is None and len(groups)>1: return {'series':[{'id':k,'slices':len(v)} for k,v in groups.items()]}
        k=series or next(iter(groups)); self.v,self.sp,self.origin,self.direction=reader.load(groups[k],self.progress); self.mask=self.path=None
        for key in ('verts','faces'): self.__dict__.pop(key,None)
        return {'shape':list(self.v.shape),'spacing':self.sp.tolist(),'rejected':rejected,'series':k,'origin_lps':self.origin.tolist(),'direction_zyx_lps':self.direction.tolist()}
    def slice_mask(self,z):
        m=np.zeros(self.v.shape[1:],dtype=np.uint8)
        if self.mask is not None:
            iz=round((z-self.offset[0])/self.step[0])
            if 0<=iz<len(self.mask):
                yy=np.rint((np.arange(m.shape[0])-self.offset[1])/self.step[1]).astype(int); xx=np.rint((np.arange(m.shape[1])-self.offset[2])/self.step[2]).astype(int)
                valid=(yy[:,None]>=0)&(yy[:,None]<self.mask.shape[1])&(xx[None,:]>=0)&(xx[None,:]<self.mask.shape[2])
                m[:]=self.mask[iz][np.clip(yy,0,self.mask.shape[1]-1)[:,None],np.clip(xx,0,self.mask.shape[2]-1)[None,:]]&valid
        return m
    def slice_raw(self,z):
        # Little-endian signed 16-bit HU followed by one mask byte per voxel.
        if self.v is None: raise ValueError('Load CTA first')
        if not 0<=z<len(self.v): raise ValueError('Slice index out of range')
        return self.v[z].astype('<i2',copy=False).tobytes()+self.slice_mask(z).tobytes()
    @staticmethod
    def seeded_component(m, p, sp):
        p=np.clip(p,0,np.array(m.shape)-1)
        if not m[tuple(p)]:
            radius=np.ceil(4/sp).astype(int); a=np.maximum(0,p-radius); b=np.minimum(m.shape,p+radius+1)
            q=np.argwhere(m[tuple(slice(i,j) for i,j in zip(a,b))])+a
            if not len(q): raise ValueError('Seed outside lumen; choose a new seed inside contrast-enhanced blood')
            d=np.linalg.norm((q-p)*sp,axis=1); j=int(d.argmin())
            if d[j]>4: raise ValueError('No lumen within 4 mm of seed; choose a new seed')
            p=q[j]
        lab,n=ndi.label(m,structure=ndi.generate_binary_structure(3,1)); selected=lab==lab[tuple(p)]; del lab
        return selected,p
    @staticmethod
    def footprint(radius,sp):
        r=np.floor(radius/sp).astype(int); zz,yy,xx=np.ogrid[-r[0]:r[0]+1,-r[1]:r[1]+1,-r[2]:r[2]+1]
        return (zz*sp[0])**2+(yy*sp[1])**2+(xx*sp[2])**2<=radius**2+1e-6
    def segment(self,seed,low=180,high=550,res=0,opening=1,roi=None,smooth=0.55,iterations=8,method='guarded',guard_mm=0.8,smooth_vascular=False):
        if self.v is None: raise ValueError('Load CTA first')
        if type(smooth_vascular) is not bool: raise ValueError('Invalid smoothing flag')
        
        self.progress(5,'Preparing reconstruction')
        if method not in ('auto','highhu','guarded','legacy','native') or not 0<=guard_mm<=3 or not 0<=res<=4 or not low<high or not 0<=opening<=3 or int(opening)!=opening or not 0<=smooth<=2 or not 0<=iterations<=30 or int(iterations)!=iterations: raise ValueError('Invalid segmentation parameters')
        seed=np.array(seed,float)
        if seed.shape!=(3,) or not np.isfinite(seed).all(): raise ValueError('Invalid seed coordinate')
        lo=np.zeros(3,int); hi=np.array(self.v.shape)
        if roi is not None:
            box=np.asarray(roi,float)
            if box.shape!=(2,3) or not np.isfinite(box).all() or np.any(box!=np.floor(box)): raise ValueError("Invalid crop box")
            lo=np.maximum(lo,box[0].astype(int)); hi=np.minimum(hi,box[1].astype(int))
        if np.any(hi-lo<3) or np.any(seed<lo) or np.any(seed>=hi): raise ValueError('Seed outside ROI')
        # Estimate contrast from a small physical neighbourhood at the seed.
        # Use a robust centre estimate, not the highest HU in the neighbourhood.
        requested_method=method; seed_hu=None; effective_band=None; core_band=None
        if method in ('auto','highhu'):
            q=np.clip(np.rint(seed).astype(int),lo,hi-1)
            radius=np.maximum(1,np.ceil(1.5/self.sp).astype(int))
            aa=np.maximum(lo,q-radius); bb=np.minimum(hi,q+radius+1)
            patch=self.v[tuple(slice(i,j) for i,j in zip(aa,bb))]
            zz,yy,xx=np.ogrid[aa[0]-q[0]:bb[0]-q[0],aa[1]-q[1]:bb[1]-q[1],aa[2]-q[2]:bb[2]-q[2]]
            ball=(zz*self.sp[0])**2+(yy*self.sp[1])**2+(xx*self.sp[2])**2<=1.5**2
            values=patch[ball].astype(float)
            seed_hu=float(np.median(values)); sigma=float(1.4826*np.median(abs(values-seed_hu)))
            if method=='auto':method='highhu' if seed_hu>=450 else 'guarded'
            if method=='highhu':
                if seed_hu<250:raise ValueError('High-HU mode requires a seed well inside enhanced blood; use Guarded native for lower enhancement')
                # Narrow high-confidence core; allow partial-volume wall voxels only
                # near that core. A high upper HU limit alone includes cortical bone.
                # These heuristics cannot distinguish every equally enhanced structure.
                core_low=max(180.,seed_hu-max(140.,min(220.,4*sigma)))
                high=seed_hu+max(160.,min(260.,5*sigma))
                low=max(120.,seed_hu-max(240.,min(300.,6*sigma)))
                core_band=[float(core_low),float(high)];effective_band=[float(low),float(high)]
        st=ndi.generate_binary_structure(3,1); coarse_volume=None
        if method in ('guarded','legacy','highhu'):
            # Restore v0.1 coarse grid and six-neighbour opening as an arterial prior.
            cs=np.maximum(1,np.rint(1.25/self.sp).astype(int)); csp=self.sp*cs
            cv=self.v[tuple(slice(a,b,c) for a,b,c in zip(lo,hi,cs))]
            if cv.size>65_000_000: raise ValueError('Coarse ROI too large; crop before reconstruction')
            self.progress(12,"Thresholding coarse arterial prior")
            cm=(cv>=(core_band[0] if core_band else low))&(cv<=high)
            if method=='highhu' and opening:
                # Physical-radius opening cuts thin vessel-to-bone bridges and
                # cortical shells; zero remains available for very small branches.
                cm=ndi.binary_opening(cm,structure=self.footprint(2.0+.5*(opening-1),csp))
            elif opening: cm=ndi.binary_opening(cm,structure=st,iterations=int(opening))
            self.progress(23,"Selecting connected lumen")
            cm,cp=self.seeded_component(cm,np.rint((seed-lo)/cs).astype(int),csp)
            coarse_volume=float(cm.sum()*np.prod(csp))
            if method=='legacy':
                step=cs; sp=csp; m=cm; p=cp
            else:
                bounds=ndi.find_objects(cm.view(np.uint8),max_label=1)[0]
                step=np.maximum(1,np.rint(res/self.sp).astype(int)); sp=self.sp*step
                margin=np.ceil((guard_mm+3*csp)/self.sp).astype(int)
                start=np.maximum(0,np.array([x.start for x in bounds])*cs-margin)
                end=np.minimum(hi-lo,np.array([x.stop for x in bounds])*cs+margin)
                start=(start//step)*step; shape=(end-start+step-1)//step
                if np.prod(shape)>220_000_000: raise ValueError('ROI too large; crop or increase grid spacing')
                axes=[np.clip(np.floor((start[i]+np.arange(shape[i])*step[i])/cs[i]+.5).astype(int),0,cm.shape[i]-1) for i in range(3)]
                self.progress(35,"Refining native-resolution lumen")
                prior=cm[np.ix_(*axes)]; del cm
                if guard_mm: prior=ndi.binary_dilation(prior,structure=self.footprint(guard_mm,sp))
                lo=lo+start
                sub=self.v[tuple(slice(a,a+n*c,c) for a,n,c in zip(lo,shape,step))]
                m=(sub>=low)&(sub<=high)&prior; del prior
                m,p=self.seeded_component(m,np.rint((seed-lo)/step).astype(int),sp)
        else:
            step=np.maximum(1,np.rint(res/self.sp).astype(int)); sp=self.sp*step; sub=self.v[tuple(slice(a,b,c) for a,b,c in zip(lo,hi,step))]
            if sub.size>220_000_000: raise ValueError('ROI too large; crop or increase grid spacing')
            m=(sub>=low)&(sub<=high)
            if opening: m=ndi.binary_opening(m,structure=self.footprint(max(1.25,float(max(sp))),sp),iterations=int(opening))
            m,p=self.seeded_component(m,np.rint((seed-lo)/step).astype(int),sp)
        self.progress(53,"Extracting lumen bounding region")
        sl=ndi.find_objects(m.view(np.uint8),max_label=1)[0]; pad=max(3,int(np.ceil(3*(LARGE_SIGMA_MM if smooth_vascular else smooth)/min(sp)))+2)
        a=np.maximum(0,[s.start-pad for s in sl]); b=np.minimum(m.shape,[s.stop+pad for s in sl]); mask=m[tuple(slice(i,j) for i,j in zip(a,b))].copy(); del m
        offset=lo+a*step
        if mask.sum()<30: raise ValueError('Selected region too small')
        # Physical smoothing of the sampled occupancy, followed by Taubin
        # alternating Laplacian passes (low shrinkage, bounded displacement).
        self.progress(56,"Smoothing vascular boundary")
        if smooth_vascular:
            # Strong smoothing of the actual implicit lumen boundary. Small
            # branches receive a gentler filter than the main arterial wall.
            field=regularize_lumen(mask,sp,self.progress)
            inner=field[1:-1,1:-1,1:-1]; refined=inner>0
            refined,_=self.seeded_component(refined,p-a,sp)
            inner[(~refined)&(inner>0)]=-0.001
            mask=refined
            del inner
            iso=0.0
            iterations=max(iterations,24)
        else:
            field=np.pad(mask.astype(np.float32),1)
            if smooth: ndi.gaussian_filter(field,smooth/sp,output=field)
            iso=.5
        self.progress(76,"Extracting vascular surface")
        verts,faces,_,_=marching_cubes(field,iso,spacing=sp,allow_degenerate=False)
        del field
        verts=(verts-sp+offset*self.sp)[:,::-1].astype('<f4'); faces=faces[:,::-1].astype('<u4')
        if len(faces)>3_000_000: raise ValueError("Mesh too large; crop or increase grid spacing")
        original=verts.copy()
        if iterations:
            f=faces.astype(np.int32,copy=False); edges=np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]); i,j=edges.T
            adj=sparse.coo_matrix((np.ones(len(i)*2,np.float32),(np.r_[i,j],np.r_[j,i])),shape=(len(verts),len(verts))).tocsr(); adj.data[:]=1
            degree=np.asarray(adj.sum(axis=1)).ravel(); adj=sparse.diags(1/np.maximum(degree,1))@adj
            for i in range(int(iterations)):
                self.progress(79+15*i/max(1,iterations),f"Surface smoothing {i+1}/{iterations}")
                for factor in (.5,-.53): verts+=factor*(adj@verts-verts)
                delta=verts-original; d=np.linalg.norm(delta,axis=1); verts=original+delta*np.minimum(1,(.45 if smooth_vascular else .6)/np.maximum(d,1e-9))[:,None]
        # Enforce outward winding for printable/exported closed surfaces.
        self.progress(96,"Finalizing mesh")
        volume=0.
        for k in range(0,len(faces),100000):
            tri=verts[faces[k:k+100000]].astype(np.float64)-verts[0]; volume+=np.einsum('ij,ij->',tri[:,0],np.cross(tri[:,1],tri[:,2]))/6
        if volume<0: faces=faces[:,::-1].copy(); volume=-volume
        self.progress(97,"Detecting branch openings")
        openings=branch_openings(mask,sp,offset*self.sp)
        self.offset=offset; self.step=step; self.ms=sp; self.mask=mask; self.path=None
        self.verts=np.ascontiguousarray(verts,dtype='<f4'); self.faces=np.ascontiguousarray(faces,dtype='<u4')
        return {'branch_openings':openings,'vertices':len(verts),'faces':len(faces),'volume_mm3':float(mask.sum()*np.prod(sp)),'mesh_volume_mm3':float(volume),'spacing':sp.tolist(),'bounds':[verts.min(0).tolist(),verts.max(0).tolist()],'seed':(p*step+lo).tolist(),'method':method,'requested_method':requested_method,'seed_hu':seed_hu,'effective_hu':effective_band,'core_hu':core_band,'guard_mm':guard_mm,'coarse_volume_mm3':coarse_volume,'smooth_vascular':smooth_vascular,'smooth_mm':LARGE_SIGMA_MM if smooth_vascular else smooth,'smooth_profile':'adaptive implicit' if smooth_vascular else 'standard','iterations':iterations,'max_mesh_displacement_mm':float(np.linalg.norm(verts-original,axis=1).max())}
    def mesh(self):
        if self.mask is None: raise ValueError('Reconstruct lumen first')
        return struct.pack('<II',len(self.verts),len(self.faces))+self.verts.tobytes()+self.faces.tobytes()
    def export_mesh(self,fmt):
        if self.mask is None: raise ValueError('Reconstruct lumen first')
        v,f=self.verts,self.faces
        if fmt=='stl':
            # Binary STL, millimetres by convention, local physical XYZ.
            out=BytesIO(); out.write(b'VascuMorph - lumen, local XYZ mm'.ljust(80,b' ')); out.write(struct.pack('<I',len(f)))
            dt=np.dtype([('normal','<f4',(3,)),('vertices','<f4',(3,3)),('attribute','<u2')]); assert dt.itemsize==50
            for k in range(0,len(f),100000):
                t=v[f[k:k+100000]]; n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]); n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-12); a=np.zeros(len(t),dt); a['normal']=n; a['vertices']=t; out.write(a.tobytes())
            return out.getvalue()
        if fmt=='ply':
            header=f'ply\nformat binary_little_endian 1.0\ncomment local XYZ millimetres\nelement vertex {len(v)}\nproperty float x\nproperty float y\nproperty float z\nelement face {len(f)}\nproperty list uchar int vertex_indices\nend_header\n'.encode(); a=np.empty(len(f),dtype=[('count','u1'),('indices','<i4',(3,))]); a['count']=3; a['indices']=f; return header+v.tobytes()+a.tobytes()
        if fmt=='obj':
            out=BytesIO(); out.write(b'# VascuMorph, local XYZ millimetres\n'); np.savetxt(out,v,fmt='v %.6f %.6f %.6f'); np.savetxt(out,f+1,fmt='f %d %d %d'); return out.getvalue()
        raise ValueError('Choose STL, PLY or OBJ')
    def navigate(self,center,target,clearance=.4):
        # Test intermediate points so free movement cannot jump through a wall.
        if self.mask is None: raise ValueError('No segmentation')
        c=np.array(center,float); t=np.array(target,float)
        if c.shape!=(3,) or t.shape!=(3,) or not np.isfinite([c,t]).all() or np.linalg.norm(t-c)>15 or not 0<=clearance<=2: raise ValueError('Invalid motion')
        delta=t-c; dist=np.linalg.norm(delta); samples=c+np.linspace(0,1,max(2,int(np.ceil(dist/.2))+1))[:,None]*delta
        xyz=((samples[:,::-1]-self.offset*self.sp)/self.ms).T
        # clearance tested along axes; no full-volume EDT needed for each request.
        valid=np.ones(len(samples),bool)
        for shift in np.vstack([np.zeros(3),np.eye(3)*clearance,-np.eye(3)*clearance]):
            ix=np.rint(xyz+shift[:,None]/self.ms[:,None]).astype(int); inside=((ix>=0)&(ix<np.array(self.mask.shape)[:,None])).all(axis=0); valid&=inside & self.mask[tuple(np.clip(ix,0,np.array(self.mask.shape)[:,None]-1))]
        bad=np.flatnonzero(~valid); last=len(samples)-1 if not len(bad) else max(0,int(bad[0])-1)
        return {'position':samples[last].tolist(),'blocked':bool(len(bad))}
    def snap(self,seed):
        q0=np.asarray(seed,float)
        if q0.shape!=(3,) or not np.isfinite(q0).all() or np.any(q0<0) or np.any(q0>=self.v.shape): raise ValueError("Invalid route point")
        p=(q0-self.offset)/self.step; a=np.maximum(0,np.floor(p-8).astype(int)); b=np.minimum(self.mask.shape,np.ceil(p+9).astype(int));
        if np.any(a>=b): raise ValueError('Point outside reconstructed lumen')
        q=np.argwhere(self.mask[tuple(slice(i,j) for i,j in zip(a,b))])+a
        if not len(q): raise ValueError('No lumen near point')
        dist=np.linalg.norm((q-p)*self.ms,axis=1); k=np.argmin(dist)
        if dist[k]>10: raise ValueError('Point more than 10 mm from lumen')
        return q[k]
    def route(self,seeds):
        if self.mask is None or not 2<=len(seeds)<=16: raise ValueError('Reconstruct and choose at least two route points')
        pts=[self.snap(p) for p in seeds]; out=[]
        for p,q in zip(pts,pts[1:]):
            pad=np.ceil(45/self.ms).astype(int); a=np.maximum(0,np.minimum(p,q)-pad); b=np.minimum(self.mask.shape,np.maximum(p,q)+pad+1); sl=tuple(slice(i,j) for i,j in zip(a,b)); m=self.mask[sl];
            if m.size>38_000_000: raise ValueError('Route too large; add intermediate waypoints')
            edt=ndi.distance_transform_edt(m,sampling=self.ms); cost=np.where(m,1/(.5+edt)**2,np.inf); g=MCP_Geometric(cost,sampling=tuple(self.ms)); costs,_=g.find_costs([tuple(p-a)],[tuple(q-a)],find_all_ends=False)
            if not np.isfinite(costs[tuple(q-a)]): raise ValueError('No connected route within search region; add intermediate waypoints')
            r=np.array(g.traceback(tuple(q-a)))+a; out.extend(r if not out else r[1:])
        p=np.array(out,float); xyz=(p*self.ms+self.offset*self.sp)[:,::-1]; length=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))];
        if length[-1]<1: raise ValueError('Route points too close')
        # linear interpolation stays on voxel path; light smoothing only if inside mask
        t=np.linspace(0,length[-1],max(2,int(length[-1])+1)); xyz=np.column_stack([np.interp(t,length,xyz[:,i]) for i in range(3)]); smooth=ndi.gaussian_filter1d(xyz,2,axis=0,mode='nearest'); ix=np.rint((smooth[:,::-1]-self.offset*self.sp)/self.ms).astype(int); ix=np.clip(ix,0,np.array(self.mask.shape)-1); valid=self.mask[tuple(ix.T)]; xyz[valid]=smooth[valid]; self.path=xyz; l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))]; return {'points':xyz.tolist(),'lengths':l.tolist()}
    def section(self,center,normal,radius=45):
        if self.mask is None: raise ValueError('No segmentation')
        c=np.array(center,float); n=np.array(normal,float);
        if c.shape!=(3,) or n.shape!=(3,) or not np.isfinite(c).all() or not np.isfinite(n).all() or np.linalg.norm(n)<1e-8 or not 1<=radius<=100: raise ValueError('Invalid cross-section plane')
        n/=np.linalg.norm(n); axis=np.eye(3)[np.argmin(abs(n))]; u=np.cross(n,axis); u/=np.linalg.norm(u); w=np.cross(n,u); delta=min(.35,float(min(self.ms))/2); k=int(radius/delta); t=np.arange(-k,k+1)*delta; xx,yy=np.meshgrid(t,t); xyz=c+xx[...,None]*u+yy[...,None]*w; coords=((xyz[...,::-1]-self.offset*self.sp)/self.ms).transpose(2,0,1); m=ndi.map_coordinates(self.mask,coords,order=0,mode='constant')>0; lab,_=ndi.label(m); idx=lab[k,k]
        if not idx: raise ValueError('Section center outside lumen')
        m=lab==idx; area=m.sum()*delta**2; edge=m&~ndi.binary_erosion(m); pts=np.argwhere(edge)*delta;
        if len(pts)<4 or np.linalg.matrix_rank(pts-pts.mean(0))<2: raise ValueError('Section too small for reliable diameter calculation')
        hull=ConvexHull(pts); hp=pts[hull.vertices]; maxd=distance.pdist(hp).max()+delta; e=np.roll(hp,-1,axis=0)-hp; norm=np.column_stack([-e[:,1],e[:,0]]); norm/=np.linalg.norm(norm,axis=1)[:,None]; mind=np.ptp(hp@norm.T,axis=0).min()+delta; rgb=np.zeros((*m.shape,3),np.uint8); rgb[m]=[20,135,125]; rgb[edge]=[87,245,216]; rgb[k-1:k+2,k-1:k+2]=255; b=BytesIO(); Image.fromarray(rgb).save(b,format='PNG'); import base64
        contours=find_contours(np.pad(m,1).astype(np.uint8),.5); contour=[]
        if contours:
            xy=max(contours,key=len)-1; xy=xy[::max(1,len(xy)//200)]; contour=(c+(xy[:,1]-k)[:,None]*delta*u+(xy[:,0]-k)[:,None]*delta*w).tolist()
            if contour: contour.append(contour[0])
        return {'contour':contour,'area':float(area),'equivalent':float(np.sqrt(4*area/np.pi)),'max':float(maxd),'min':float(mind),'clipped':bool(m[0].any() or m[-1].any() or m[:,0].any() or m[:,-1].any()),'image':'data:image/png;base64,'+base64.b64encode(b.getvalue()).decode()}
