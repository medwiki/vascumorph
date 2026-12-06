import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
import struct
import itertools
from collections import deque
import math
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
    def seed_position(m, p, sp):
        p=np.clip(p,0,np.array(m.shape)-1)
        if not m[tuple(p)]:
            radius=np.ceil(4/sp).astype(int); a=np.maximum(0,p-radius); b=np.minimum(m.shape,p+radius+1)
            q=np.argwhere(m[tuple(slice(i,j) for i,j in zip(a,b))])+a
            if not len(q): raise ValueError('Seed outside lumen; choose a new seed inside contrast-enhanced blood')
            d=np.linalg.norm((q-p)*sp,axis=1); j=int(d.argmin())
            if d[j]>4: raise ValueError('No lumen within 4 mm of seed; choose a new seed')
            p=q[j]
        return p
    @staticmethod
    def seeded_component(m,p,sp):
        p=Engine.seed_position(m,p,sp)
        lab,n=ndi.label(m,structure=ndi.generate_binary_structure(3,1)); selected=lab==lab[tuple(p)]; del lab
        return selected,p
    @staticmethod
    def tiled_component(m,p,sp,tile_size=96):
        """Exact six-connected propagation, with only tile-local work arrays.

        Revisit a tile when a neighbouring face acquires new reachable voxels.
        Avoid the full-volume int32 label array in the large branch ROI.
        """
        p=Engine.seed_position(m,p,sp)
        selected=np.zeros(m.shape,bool)
        dims=tuple((n+tile_size-1)//tile_size for n in m.shape)
        first=tuple(int(x)//tile_size for x in p);queue=deque([first]);pending={first}
        st=ndi.generate_binary_structure(3,1)
        while queue:
            t=queue.popleft();pending.remove(t)
            a=[x*tile_size for x in t];b=[min(x+tile_size,n) for x,n in zip(a,m.shape)]
            region=tuple(slice(x,y) for x,y in zip(a,b));dest=selected[region]; seeds=dest.copy(); neighbours=[]
            for axis in range(3):
                for side in (-1,1):
                    k=list(t);k[axis]+=side
                    if not 0<=k[axis]<dims[axis]:continue
                    adj=list(region);edge=[slice(None)]*3
                    adj[axis]=a[axis]-1 if side==-1 else b[axis];edge[axis]=0 if side==-1 else -1
                    edge=tuple(edge);seeds[edge]|=selected[tuple(adj)];neighbours.append((tuple(k),edge))
            if t==first:seeds[tuple(p-np.array(a))]=True
            local=m[region];seeds &= local
            grown=ndi.binary_propagation(seeds,structure=st,mask=local)
            if np.array_equal(grown,dest):continue
            for k,edge in neighbours:
                if k not in pending and np.any(grown[edge]&~dest[edge]):queue.append(k);pending.add(k)
            dest[:]=grown
        return selected,p
    @staticmethod
    def footprint(radius,sp):
        r=np.floor(radius/sp).astype(int); zz,yy,xx=np.ogrid[-r[0]:r[0]+1,-r[1]:r[1]+1,-r[2]:r[2]+1]
        return (zz*sp[0])**2+(yy*sp[1])**2+(xx*sp[2])**2<=radius**2+1e-6
    @staticmethod
    def tubular_support(sub, sp, core, lower, upper, progress, scales=(0.65,1.0,1.6,2.4), wall_mm=1.2, search_track=None, search_extra_mm=32.):
        """Scale-normalized Hessian ridge support on bounded haloed tiles.

        Candidate centers require two negative transverse curvatures and small
        longitudinal curvature. No anatomical classifier or learned weights.
        """
        shape=np.array(sub.shape); support=np.zeros(sub.shape,bool)
        tile=np.array([48,48,48]); starts=list(itertools.product(*(range(0,int(n),int(t)) for n,t in zip(shape,tile))))
        sl=lambda a,b:tuple(slice(int(x),int(y)) for x,y in zip(a,b))
        if search_track is not None:
            from scipy.spatial import cKDTree
            search_line,search_tangent,search_radii=search_track;search_tree=cKDTree(search_line)
        for k,start in enumerate(starts):
            a=np.array(start); b=np.minimum(shape,a+tile); region=sl(a,b)
            candidate=(sub[region]>=lower)&(sub[region]<=upper)&~core[region]
            if not candidate.any(): continue
            if search_track is not None:
                pts=np.argwhere(candidate);xyz=(pts+a)*sp;dist,idx=search_tree.query(xyz)
                allowed=dist<=1.20*search_radii[idx]+1.+search_extra_mm
                allowed&=~((idx<=1)&(((xyz-search_line[0])@search_tangent[0])<-.5))
                allowed&=~((idx>=len(search_line)-2)&(((xyz-search_line[-1])@search_tangent[-1])>.5))
                candidate[tuple(pts[~allowed].T)]=False
                if not candidate.any():continue
            found=np.zeros(candidate.sum(),bool)
            for scale in scales:
                if found.all():break
                # Each Gaussian uses its own complete physical halo. Smaller
                # scales avoid computing on the largest-scale padded block.
                halo=np.ceil(4*scale/sp).astype(int)+2
                lo=np.maximum(0,a-halo);hi=np.minimum(shape,b+halo)
                inner=sl(a-lo,b-lo);f=sub[sl(lo,hi)].astype(np.float32)
                h=np.empty((candidate.sum(),3,3),np.float32)
                for i in range(3):
                    for j in range(i,3):
                        order=[0,0,0];order[i]+=1;order[j]+=1
                        v=ndi.gaussian_filter(f,scale/sp,order=order,mode='nearest')[inner][candidate]*(scale**2/(sp[i]*sp[j]))
                        h[:,i,j]=h[:,j,i]=v
                ev=np.linalg.eigvalsh(h); ev=np.take_along_axis(ev,np.argsort(np.abs(ev),axis=1),axis=1)
                l1,l2,l3=ev.T; a2=np.abs(l2);a3=np.abs(l3)
                # Distinguish line-like ridges from plates and blobs; reject weak noise ridges.
                found|=(l2<0)&(l3<0)&(a2>=18)&(a2>=.55*a3)&(np.abs(l1)<=.55*a2)
            target=support[region];target[candidate]=found
            if k%8==0:progress(38+12*(k+1)/len(starts),'Recovering tubular branch candidates')
        # Limited reconstruction of wall voxels around tubular centers, not unrestricted growing.
        out=np.zeros(sub.shape,bool); radius=np.ceil(wall_mm/sp).astype(int);foot=Engine.footprint(wall_mm,sp)
        for start in starts:
            a=np.array(start);b=np.minimum(shape,a+tile);lo=np.maximum(0,a-radius);hi=np.minimum(shape,b+radius)
            region=sl(a,b);block=support[sl(lo,hi)]
            if not block.any():continue
            out[region]=ndi.binary_dilation(block,structure=foot)[sl(a-lo,b-lo)]&(sub[region]>=lower)&(sub[region]<=upper)
        return out

    @staticmethod
    def aortic_track(m, sp, points, progress):
        """Landmark-guided medial paths and robust cross-sectional radius.

        All coordinates are physical z,y,x in the working array. No bone,
        heart or lung label map is constructed. Each link is solved separately
        to keep graph work bounded and avoid an entire-volume distance map.
        """
        sp=np.asarray(sp,float); shape=np.array(m.shape); points=np.asarray(points,float)
        stride=np.maximum(1,np.rint(1.25/sp).astype(int)); csp=sp*stride
        paths=[]
        for k,(u,v) in enumerate(zip(points,points[1:])):
            length=np.linalg.norm((v-u)*sp)
            if length<3:raise ValueError('Aortic landmarks must be at least 3 mm apart')
            # A wide local search allows curvature, while intermediate landmarks
            # disambiguate the arch and adjacent enhancing structures.
            pad=np.ceil(35/sp).astype(int)
            lo=np.maximum(0,np.floor(np.minimum(u,v)).astype(int)-pad)
            hi=np.minimum(shape,np.ceil(np.maximum(u,v)).astype(int)+pad+1)
            region=tuple(slice(int(a),int(b),int(s)) for a,b,s in zip(lo,hi,stride))
            q=m[region].copy()
            p=Engine.seed_position(q,np.rint((u-lo)/stride).astype(int),csp)
            t=Engine.seed_position(q,np.rint((v-lo)/stride).astype(int),csp)
            if np.array_equal(p,t):raise ValueError('Aortic landmarks map to the same coarse voxel')
            dt=ndi.distance_transform_edt(np.pad(q,1),sampling=csp)[1:-1,1:-1,1:-1]
            # Penalize leaving the landmark chord and discount large cavities:
            # medial reward saturates above 12 mm, rather than favoring the heart.
            chord=(t-p)*csp; denom=float(chord@chord)
            yy,xx=np.ogrid[:q.shape[1],:q.shape[2]]; y=(yy-p[1])*csp[1];x=(xx-p[2])*csp[2]
            cost=np.empty(q.shape,np.float32)
            for z in range(q.shape[0]):
                dz=(z-p[0])*csp[0];alpha=np.clip((dz*chord[0]+y*chord[1]+x*chord[2])/denom,0,1)
                d2=(dz-alpha*chord[0])**2+(y-alpha*chord[1])**2+(x-alpha*chord[2])**2
                cost[z]=np.where(q[z],(1+d2/100)/(1+np.minimum(dt[z],12))**2,np.inf)
            del dt,q
            graph=MCP_Geometric(cost,sampling=tuple(csp)); costs,_=graph.find_costs([tuple(p)],[tuple(t)],find_all_ends=False)
            if not np.isfinite(costs[tuple(t)]):raise ValueError('No connected aortic path between landmarks; check seed, HU range or add landmarks')
            xyz=(np.asarray(graph.traceback(tuple(t)),float)*stride+lo)*sp
            del graph,costs,cost
            # Exact user landmarks anchor the path, not a shifted endpoint.
            xyz[0]=u*sp;xyz[-1]=v*sp
            paths.append(xyz if not paths else xyz[1:]);progress(36,'Tracing aortic landmarks')
        pts=np.concatenate(paths); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(pts,axis=0),axis=1))]
        keep=np.r_[True,np.diff(d)>1e-6];pts=pts[keep];d=d[keep]
        if d[-1]<3:raise ValueError('Aortic path is too short')
        s=np.linspace(0,d[-1],max(3,int(np.ceil(d[-1]/.9))+1)); line=np.column_stack([np.interp(s,d,pts[:,j]) for j in range(3)])
        # Smooth only where the path remains in the existing connected lumen.
        sm=ndi.gaussian_filter1d(line,1.2,axis=0,mode='nearest');sm[0]=line[0];sm[-1]=line[-1]
        ok=ndi.map_coordinates(m, (sm/sp).T,order=0,mode='constant',cval=0)>0;line[ok]=sm[ok]
        tangent=np.gradient(line,axis=0);tangent/=np.maximum(np.linalg.norm(tangent,axis=1)[:,None],1e-9)
        # Estimate each local radius from the FIRST exit along 32 in-plane
        # rays. A few rays passing through a bridge do not dominate the median.
        radii=np.empty(len(line)); rr=np.arange(.5,45.5,.5);angles=np.arange(32)*2*np.pi/32
        for k,(p,t) in enumerate(zip(line,tangent)):
            axis=np.eye(3)[np.argmin(abs(t))];a=np.cross(t,axis);a/=max(np.linalg.norm(a),1e-9);b=np.cross(t,a)
            dirs=np.cos(angles)[:,None]*a+np.sin(angles)[:,None]*b
            rays=p+dirs[:,None,:]*rr[None,:,None]
            inside=ndi.map_coordinates(m,(rays/sp).reshape(-1,3).T,order=0,mode='constant',cval=0).reshape(32,-1)>0
            # If the plane extends beyond the acquisition, avoid treating those
            # directions as a long unbounded lumen.
            first=np.argmax(~inside,axis=1); distances=np.where(inside.all(axis=1),rr[-1],rr[first])
            radii[k]=np.quantile(distances,.65)
        # Median filtering limits isolated radius inflation at junctions. The
        # cap is a safeguard, not an anatomical diameter standard.
        radii=ndi.median_filter(radii,size=min(11,2*(len(line)//2)+1),mode='nearest')
        central=radii[(s>=min(4,d[-1]/4))&(s<=d[-1]-min(4,d[-1]/4))]
        ref=float(np.median(central if len(central) else radii)); radii=np.clip(radii,2,max(5,min(45,2.2*ref)))
        return line,tangent,radii

    @staticmethod
    def aortic_corridor_filter(mask, sp, track, extra_mm=0.):
        """In-place positive selection by nearest path radius and endpoint caps.

        Only foreground coordinates of one tile are materialized. The path is
        a geometric constraint, not an independently segmented exclusion mask.
        """
        from scipy.spatial import cKDTree
        line,tangent,radii=track;tree=cKDTree(line);shape=np.array(mask.shape);tile=64
        for start in itertools.product(*(range(0,int(n),tile) for n in shape)):
            a=np.array(start);b=np.minimum(shape,a+tile);region=tuple(slice(int(x),int(y)) for x,y in zip(a,b));block=mask[region]
            if not block.any():continue
            pts=np.argwhere(block); xyz=(pts+a)*sp;dist,k=tree.query(xyz)
            keep=np.ones(len(pts),bool) if extra_mm is None else dist<=1.20*radii[k]+1.0+extra_mm
            # Clip only near the respective path endpoint, so a curved arch
            # returning across a terminal plane is not cut elsewhere.
            near_start=k<=1;near_end=k>=len(line)-2
            keep&=~(near_start&(((xyz-line[0])@tangent[0])<-.5))
            keep&=~(near_end&(((xyz-line[-1])@tangent[-1])>.5))
            rejected=pts[~keep];block[tuple(rejected.T)]=False
        return mask

    @staticmethod
    def prune_aortic_extensions(extra,core,sp,max_volume_mm3=15000.):
        """Split the peritrunk collar from distal extension components.

        Keep only components attached to the collar and below a conservative
        volume budget. The budget is a leakage safeguard, not a diagnosis;
        user-guided branches can bypass it. No organ labels are generated.
        """
        collar=ndi.binary_dilation(core,structure=Engine.footprint(1.6,sp))
        collar&=extra
        far=extra&~collar
        attached=ndi.binary_dilation(core|collar,structure=ndi.generate_binary_structure(3,1))&far
        limit=max_volume_mm3/np.prod(sp);pruned=0
        if not attached.any():return collar,pruned
        # Crop the label calculation to the recovered extension bounding box.
        bounds=[np.flatnonzero(np.any(far,axis=tuple(j for j in range(3) if j!=i))) for i in range(3)]
        sl=tuple(slice(int(v[0]),int(v[-1])+1) for v in bounds)
        f=far[sl];a=attached[sl];dest=collar[sl]
        if f.size<=80_000_000:
            lab,n=ndi.label(f,structure=ndi.generate_binary_structure(3,1))
            ids=np.unique(lab[a]);ids=ids[ids!=0]
            counts=np.zeros(n+1,np.int64)
            for z in range(0,len(lab),16):counts+=np.bincount(lab[z:z+16].ravel(),minlength=n+1)
            retain=np.zeros(n+1,bool);retain[ids[counts[ids]<=limit]]=True
            pruned=int(np.sum(counts[ids[counts[ids]>limit]]))
            dest|=retain[lab]
        else:
            # Large native ROI: retain the previous exact tiled component
            # strategy, rather than reintroducing a fixed rejection threshold.
            for q in np.argwhere(a):
                if not f[tuple(q)]:continue
                component,_=Engine.tiled_component(f,q,sp);count=int(component.sum())
                if count<=limit:dest|=component
                else:pruned+=count
                f&=~component
        return collar,pruned

    @staticmethod
    def aortic_tree_recovery(sub,sp,core,p,track,lower,upper,keep_points,exclude_points,progress):
        """Positive aortic-tree reconstruction, not anatomical organ classification.

        Recover native tubular support in a bounded local neighborhood of the
        trunk, with terminal cuts and component volume safeguards. Optional positive
        branch endpoints trace an additional local corridor from the trunk.
        Negative points discard only a connected off-trunk candidate component.
        The guided trunk itself is never removed by a negative point.
        """
        from scipy.spatial import cKDTree
        select=Engine.tiled_component if core.size>80_000_000 else Engine.seeded_component
        extra=Engine.tubular_support(sub,sp,core,lower,upper,progress,
                                     scales=(.65,1.,1.6,2.4,3.5),wall_mm=1.6,search_track=track)
        Engine.aortic_corridor_filter(extra,sp,track,extra_mm=32.)
        extra&=~core
        extra,automatic_pruned=Engine.prune_aortic_extensions(extra,core,sp)
        # Only explicit positive landmarks may extend a branch beyond the
        # automatic terminal gates. Solve in a local, bounded working region.
        line=track[0];tree=cKDTree(line);shape=np.array(core.shape)
        if len(keep_points):
            connected,_=select(core|extra,p,sp)
            extra&=connected;del connected
        for q in keep_points:
            q=np.rint(q).astype(int)
            if core[tuple(q)]:continue
            if extra[tuple(q)]:continue
            _,k=tree.query(q*sp);a=line[k]/sp
            pad=np.ceil(25/sp).astype(int)
            lo=np.maximum(0,np.floor(np.minimum(a,q)).astype(int)-pad)
            hi=np.minimum(shape,np.ceil(np.maximum(a,q)).astype(int)+pad+1)
            sl=tuple(slice(int(i),int(j)) for i,j in zip(lo,hi))
            f=(sub[sl]>=lower)&(sub[sl]<=upper);f|=core[sl]
            a0=Engine.seed_position(core[sl],np.rint(a-lo).astype(int),sp)
            q0=Engine.seed_position(f,q-lo,sp)
            if np.linalg.norm((q0-a0)*sp)<3:continue
            bt=Engine.aortic_track(f,sp,np.array([a0,q0]),progress)
            Engine.aortic_corridor_filter(f,sp,bt)
            f,_=Engine.seeded_component(f,a0,sp)
            extra[sl]|=f&~core[sl]
        # Prune only components that contain an explicit unwanted point. A
        # directly fused vessel cannot be classified from attenuation alone.
        excluded=0;unmatched=0
        for q in exclude_points:
            q=np.rint(q).astype(int)
            if core[tuple(q)]:raise ValueError('Exclusion point is inside the protected aortic trunk; move it into the unwanted vessel')
            if not extra[tuple(q)]:unmatched+=1;continue
            bad,_=select(extra,q,sp);excluded+=int(bad.sum());extra&=~bad;del bad
        before=int(core.sum());core|=extra;del extra
        progress(51,'Selecting connected aortic branches')
        out,p=select(core,p,sp)
        for q in keep_points:
            if not out[tuple(np.rint(q).astype(int))]:raise ValueError('A requested branch point was not retained; check its lumen HU, connectivity, and exclusion points')
        return out,p,int(out.sum())-before,excluded,unmatched,automatic_pruned

    def segment(self,seed,low=180,high=550,res=0,opening=1,roi=None,smooth=0.55,iterations=8,method='guarded',guard_mm=0.8,smooth_vascular=False, ablation=None, aortic_guided=False, aorta_only=False, aortic_landmarks=None, branch_keep_points=None, branch_exclude_points=None):
        if self.v is None: raise ValueError('Load CTA first')
        if any(type(x) is not bool for x in (smooth_vascular,aortic_guided,aorta_only)): raise ValueError('Invalid reconstruction flag')
        guided=aortic_guided or aorta_only
        if guided and smooth_vascular: raise ValueError('Disable strong vascular smoothing for guided aortic reconstruction')
        if guided and (res!=0 or method=='legacy'): raise ValueError('Guided aortic reconstruction requires native grid spacing and a non-legacy method')
        if guided and ablation is not None: raise ValueError('Guided reconstruction cannot be combined with experimental ablations')
        
        self.progress(5,'Preparing reconstruction')
        if method not in ('auto','highhu','branch','guarded','legacy','native') or not 0<=guard_mm<=3 or not 0<=res<=4 or not low<high or not 0<=opening<=3 or int(opening)!=opening or not 0<=smooth<=2 or not 0<=iterations<=30 or int(iterations)!=iterations: raise ValueError('Invalid segmentation parameters')
        seed=np.array(seed,float)
        if seed.shape!=(3,) or not np.isfinite(seed).all(): raise ValueError('Invalid seed coordinate')
        lo=np.zeros(3,int); hi=np.array(self.v.shape)
        if roi is not None:
            box=np.asarray(roi,float)
            if box.shape!=(2,3) or not np.isfinite(box).all() or np.any(box!=np.floor(box)): raise ValueError("Invalid crop box")
            lo=np.maximum(lo,box[0].astype(int)); hi=np.minimum(hi,box[1].astype(int))
        if np.any(hi-lo<3) or np.any(seed<lo) or np.any(seed>=hi): raise ValueError('Seed outside ROI')
        landmarks=None;excluded_branch_voxels=0;unmatched_exclusion_points=0;automatic_pruned=0
        if guided:
            landmarks=np.asarray(aortic_landmarks,float)
            if landmarks.ndim!=2 or landmarks.shape[1]!=3 or not 2<=len(landmarks)<=32 or not np.isfinite(landmarks).all() or np.any(landmarks<lo) or np.any(landmarks>=hi):
                raise ValueError("Guided aortic reconstruction needs 2–32 ordered aortic landmarks inside the ROI")
        def validate_branch_points(points):
            if points is None or len(points)==0:return np.empty((0,3),float)
            q=np.asarray(points,float)
            if q.ndim!=2 or q.shape[1]!=3 or len(q)>32 or not np.isfinite(q).all() or np.any(q!=np.floor(q)) or np.any(q<lo) or np.any(q>=hi):raise ValueError('Branch points must be 0–32 valid voxel coordinates within the ROI')
            return q
        keep_points=validate_branch_points(branch_keep_points);exclude_points=validate_branch_points(branch_exclude_points)
        if (len(keep_points) or len(exclude_points)) and not aorta_only:raise ValueError('Branch retention/exclusion points require aortic-tree mode')
        # Estimate contrast from a small physical neighbourhood at the seed.
        # Use a robust centre estimate, not the highest HU in the neighbourhood.
        requested_method=method; seed_hu=None; effective_band=None; core_band=None; recovered_voxels=0
        if ablation not in (None,'fixed_physical','adaptive_no_guard','fixed_no_open','adaptive_core_only','branch_no_shape'): raise ValueError('Unknown experimental ablation')
        if method=='branch' and res!=0:raise ValueError('Branch recovery requires native grid spacing (0)')
        if ablation=='branch_no_shape' and method!='branch':raise ValueError('Branch ablation requires branch mode')
        if method in ('auto','highhu','branch'):
            q=np.clip(np.rint(seed).astype(int),lo,hi-1)
            radius=np.maximum(1,np.ceil(1.5/self.sp).astype(int))
            aa=np.maximum(lo,q-radius); bb=np.minimum(hi,q+radius+1)
            patch=self.v[tuple(slice(i,j) for i,j in zip(aa,bb))]
            zz,yy,xx=np.ogrid[aa[0]-q[0]:bb[0]-q[0],aa[1]-q[1]:bb[1]-q[1],aa[2]-q[2]:bb[2]-q[2]]
            ball=(zz*self.sp[0])**2+(yy*self.sp[1])**2+(xx*self.sp[2])**2<=1.5**2
            values=patch[ball].astype(float)
            seed_hu=float(np.median(values)); sigma=float(1.4826*np.median(abs(values-seed_hu)))
            if method=='auto':method='highhu' if seed_hu>=450 else 'guarded'
            if method in ('highhu','branch'):
                if seed_hu<250:raise ValueError('High-HU mode requires a seed well inside enhanced blood; use Guarded native for lower enhancement')
                # Narrow high-confidence core; allow partial-volume wall voxels only
                # near that core. A high upper HU limit alone includes cortical bone.
                # These heuristics cannot distinguish every equally enhanced structure.
                core_low=max(180.,seed_hu-max(140.,min(220.,4*sigma)))
                high=seed_hu+max(160.,min(260.,5*sigma))
                low=max(120.,seed_hu-max(240.,min(300.,6*sigma)))
                core_band=[float(core_low),float(high)];effective_band=[float(low),float(high)]
        if ablation in ('fixed_physical','fixed_no_open'):
            if method!='guarded':raise ValueError('Fixed-threshold ablation requires guarded mode')
            core_band=None;effective_band=None
        if ablation=='adaptive_core_only':
            if core_band is None:raise ValueError('Core-only ablation requires high-HU adaptive mode')
            low=core_band[0]
        st=ndi.generate_binary_structure(3,1); coarse_volume=None
        if method in ('guarded','legacy','highhu','branch'):
            # Restore v0.1 coarse grid and six-neighbour opening as an arterial prior.
            cs=np.maximum(1,np.rint(1.25/self.sp).astype(int)); csp=self.sp*cs
            cv=self.v[tuple(slice(a,b,c) for a,b,c in zip(lo,hi,cs))]
            self.progress(12,"Thresholding coarse arterial prior")
            cm=(cv>=(core_band[0] if core_band else low))&(cv<=high)
            if (method in ('highhu','branch') or ablation=='fixed_physical') and opening and ablation!='fixed_no_open':
                # Physical-radius opening cuts thin vessel-to-bone bridges and
                # cortical shells; zero remains available for very small branches.
                cm=ndi.binary_opening(cm,structure=self.footprint(2.0+.5*(opening-1),csp))
            elif opening and ablation!='fixed_no_open': cm=ndi.binary_opening(cm,structure=st,iterations=int(opening))
            self.progress(23,"Selecting connected lumen")
            cm,cp=self.seeded_component(cm,np.rint((seed-lo)/cs).astype(int),csp)
            coarse_volume=float(cm.sum()*np.prod(csp))
            if method=='legacy':
                step=cs; sp=csp; m=cm; p=cp
            else:
                bounds=ndi.find_objects(cm.view(np.uint8),max_label=1)[0]
                step=np.maximum(1,np.rint(res/self.sp).astype(int)); sp=self.sp*step
                margin=np.ceil((guard_mm+3*csp+(45 if aorta_only else 30 if method=='branch' else 0))/self.sp).astype(int)
                if ablation=='adaptive_no_guard':margin=hi-lo
                start=np.maximum(0,np.array([x.start for x in bounds])*cs-margin)
                end=np.minimum(hi-lo,np.array([x.stop for x in bounds])*cs+margin)
                if aorta_only and len(keep_points):
                    # Expand working region for explicit branch endpoints.
                    start=np.minimum(start,np.maximum(0,keep_points.min(0).astype(int)-lo-np.ceil(25/self.sp).astype(int)))
                    end=np.maximum(end,np.minimum(hi-lo,keep_points.max(0).astype(int)-lo+np.ceil(25/self.sp).astype(int)+1))
                start=(start//step)*step; shape=(end-start+step-1)//step
                axes=[np.clip(np.floor((start[i]+np.arange(shape[i])*step[i])/cs[i]+.5).astype(int),0,cm.shape[i]-1) for i in range(3)]
                self.progress(35,"Refining native-resolution lumen")
                prior=cm[np.ix_(*axes)]; del cm
                if guard_mm: prior=ndi.binary_dilation(prior,structure=self.footprint(guard_mm,sp))
                lo=lo+start
                sub=self.v[tuple(slice(a,a+n*c,c) for a,n,c in zip(lo,shape,step))]
                m=(sub>=low)&(sub<=high)
                if ablation!='adaptive_no_guard':m&=prior
                del prior
                select=self.tiled_component if (method=='branch' or guided) and m.size>80_000_000 else self.seeded_component
                m,p=select(m,np.rint((seed-lo)/step).astype(int),sp)
                track=None
                if guided:
                    local=(landmarks-lo)/step
                    if np.any(local<0) or np.any(local>=m.shape):raise ValueError('Aortic landmark outside initial connected lumen region; check threshold and seed')
                    # Reject landmarks on background rather than silently jumping into another organ.
                    local=np.array([self.seed_position(m,np.rint(x).astype(int),sp) for x in local],float)
                    track=self.aortic_track(m,sp,local,self.progress)
                    self.aortic_corridor_filter(m,sp,track)
                    if not m[tuple(p)]:raise ValueError('Seed is outside the guided aortic corridor; choose a seed between the route endpoints')
                    m,p=select(m,p,sp)
                if aorta_only:
                    # Recover branches independently of the initial method.
                    # For conventional HU mode honor the operator's lower bound.
                    branch_low=max(140.,seed_hu-360.) if core_band is not None else low
                    kp=(keep_points-lo)/step;ep=(exclude_points-lo)/step
                    valid=np.all((ep>=0)&(ep<np.array(m.shape)),axis=1)
                    unmatched_exclusion_points=int((~valid).sum())
                    m,p,recovered_voxels,excluded_branch_voxels,unmatched,automatic_pruned=self.aortic_tree_recovery(sub,sp,m,p,track,branch_low,high,kp,ep[valid],self.progress)
                    unmatched_exclusion_points+=unmatched
                elif method=='branch':
                    branch_low=max(140.,seed_hu-360.)
                    if ablation=='branch_no_shape':extra=(sub>=branch_low)&(sub<=high)
                    else:extra=self.tubular_support(sub,sp,m,branch_low,high,self.progress)
                    if guided:self.aortic_corridor_filter(extra,sp,track,extra_mm=25.)
                    before=int(m.sum());m|=extra;del extra
                    self.progress(51,"Selecting connected recovered branches")
                    m,p=select(m,p,sp);recovered_voxels=int(m.sum())-before

        else:
            step=np.maximum(1,np.rint(res/self.sp).astype(int)); sp=self.sp*step; sub=self.v[tuple(slice(a,b,c) for a,b,c in zip(lo,hi,step))]
            m=(sub>=low)&(sub<=high)
            if opening: m=ndi.binary_opening(m,structure=self.footprint(max(1.25,float(max(sp))),sp),iterations=int(opening))
            m,p=self.seeded_component(m,np.rint((seed-lo)/step).astype(int),sp)
        if guided and method=='native':
            local=(landmarks-lo)/step
            local=np.array([self.seed_position(m,np.rint(x).astype(int),sp) for x in local],float)
            track=self.aortic_track(m,sp,local,self.progress);self.aortic_corridor_filter(m,sp,track)
            if not m[tuple(p)]:raise ValueError('Seed is outside the guided aortic corridor')
            select=self.tiled_component if m.size>80_000_000 else self.seeded_component
            m,p=select(m,p,sp)
            if aorta_only:
                m,p,recovered_voxels,excluded_branch_voxels,unmatched_exclusion_points,automatic_pruned=self.aortic_tree_recovery(sub,sp,m,p,track,low,high,(keep_points-lo)/step,(exclude_points-lo)/step,self.progress)
        self.progress(53,"Extracting lumen bounding region")
        sl=tuple(slice(int(idx[0]),int(idx[-1])+1) for axis in range(3) for idx in [np.flatnonzero(np.any(m,axis=tuple(j for j in range(3) if j!=axis)))]) if m.any() else None
        if sl is None:raise ValueError("No connected lumen")
        pad=max(3,int(np.ceil(3*(LARGE_SIGMA_MM if smooth_vascular else smooth)/min(sp)))+2)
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
        return {'aortic_guided':guided,'aorta_only':aorta_only,'excluded_branch_voxels':excluded_branch_voxels,'automatic_pruned_voxels':automatic_pruned,'unmatched_exclusion_points':unmatched_exclusion_points,'recovered_voxels':recovered_voxels,'branch_openings':openings,'vertices':len(verts),'faces':len(faces),'volume_mm3':float(mask.sum()*np.prod(sp)),'mesh_volume_mm3':float(volume),'spacing':sp.tolist(),'bounds':[verts.min(0).tolist(),verts.max(0).tolist()],'seed':(p*step+lo).tolist(),'method':method,'requested_method':requested_method,'seed_hu':seed_hu,'effective_hu':effective_band,'core_hu':core_band,'guard_mm':guard_mm,'coarse_volume_mm3':coarse_volume,'smooth_vascular':smooth_vascular,'smooth_mm':LARGE_SIGMA_MM if smooth_vascular else smooth,'smooth_profile':'adaptive implicit' if smooth_vascular else 'standard','iterations':iterations,'max_mesh_displacement_mm':float(np.linalg.norm(verts-original,axis=1).max())}
    def mesh(self):
        if self.mask is None: raise ValueError('Reconstruct lumen first')
        return struct.pack('<II',len(self.verts),len(self.faces))+self.verts.tobytes()+self.faces.tobytes()
    def export_mesh(self,fmt):
        if self.mask is None: raise ValueError('Reconstruct lumen first')
        v,f=self.verts,self.faces
        if fmt=='npz':
            out=BytesIO();np.savez_compressed(out,mask=self.mask.astype(np.uint8),offset_zyx=self.offset,step_zyx=self.step,spacing_zyx=self.sp,volume_shape_zyx=self.v.shape,origin_lps=getattr(self,'origin',np.zeros(3)),direction_zyx_lps=getattr(self,'direction',np.eye(3)));return out.getvalue()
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
        raise ValueError('Choose STL, PLY, OBJ or NPZ')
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
            pad=np.ceil(45/self.ms).astype(int); a=np.maximum(0,np.minimum(p,q)-pad); b=np.minimum(self.mask.shape,np.maximum(p,q)+pad+1); sl=tuple(slice(i,j) for i,j in zip(a,b)); m=self.mask[sl]
            if m.size>38_000_000: raise ValueError('Route too large; add intermediate waypoints')
            edt=ndi.distance_transform_edt(m,sampling=self.ms); cost=np.where(m,1/(.5+edt)**2,np.inf); g=MCP_Geometric(cost,sampling=tuple(self.ms)); costs,_=g.find_costs([tuple(p-a)],[tuple(q-a)],find_all_ends=False)
            if not np.isfinite(costs[tuple(q-a)]): raise ValueError('No connected route within search region; add intermediate waypoints')
            r=np.array(g.traceback(tuple(q-a)))+a
            xyz=(r*self.ms+self.offset*self.sp)[:,::-1]; length=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))]
            if length[-1]<1e-9:continue
            t=np.linspace(0,length[-1],max(2,int(np.ceil(length[-1]))+1)); base=np.column_stack([np.interp(t,length,xyz[:,i]) for i in range(3)])
            smooth=ndi.gaussian_filter1d(base,2,axis=0,mode='nearest');smooth[0]=base[0];smooth[-1]=base[-1]
            # Reject smoothing if any point or intervening segment leaves mask.
            def inside(line):
                for v,w in zip(line,line[1:]):
                    samples=v+np.linspace(0,1,max(2,int(np.ceil(np.linalg.norm(w-v)/(min(self.ms)/3)))+1))[:,None]*(w-v)
                    ix=np.rint((samples[:,::-1]-self.offset*self.sp)/self.ms).astype(int)
                    if np.any(ix<0) or np.any(ix>=self.mask.shape) or not self.mask[tuple(ix.T)].all():return False
                return True
            chosen=smooth if inside(smooth) else base if inside(base) else xyz
            if not inside(chosen):raise ValueError('Route crosses the segmented boundary; add lumen waypoints')
            out.extend(chosen if not out else chosen[1:])
        xyz=np.asarray(out,float)
        if len(xyz)<2:raise ValueError('Route points too close')
        l=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))]
        if l[-1]<1:raise ValueError('Route points too close')
        self.path=xyz;return {'points':xyz.tolist(),'lengths':l.tolist()}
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
