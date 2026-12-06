"""Approximate branch-opening candidates from a segmented lumen skeleton.

Coordinates are local physical XYZ mm. These are topology hints, not
anatomically named or clinically validated ostia.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.morphology import skeletonize

MIN_LENGTH_MM = 5.0


def branch_openings(mask, spacing, origin):
    sp0=np.asarray(spacing,float); origin=np.asarray(origin,float)
    # Coarse physical grid avoids expensive full-resolution skeletonization.
    # Retain native resolution for fine slices, with a bounded coarse volume.
    step=np.maximum(1,np.rint(1.25/sp0).astype(int))
    while np.prod((np.array(mask.shape)+step-1)//step)>25_000_000:
        axis=int(np.argmax(np.array(mask.shape)/step)); step[axis]+=1
    sp=sp0*step
    m=np.ascontiguousarray(mask[::step[0],::step[1],::step[2]],dtype=bool)
    sk=skeletonize(m,method='lee').astype(bool,copy=False)
    pts=np.argwhere(sk); del sk
    if len(pts)<3: return []
    # Bound graph cost for pathological noisy/nonvascular segmentations.
    if len(pts)>150_000: return []
    pairs=cKDTree(pts).query_pairs(1,p=np.inf,output_type='ndarray')
    adj=[[] for _ in pts]
    for a,b in pairs:
        adj[a].append(int(b)); adj[b].append(int(a))
    junction={i for i,v in enumerate(adj) if len(v)>2}
    groups=[]; todo=set(junction)
    while todo:
        group={todo.pop()}; stack=list(group)
        while stack:
            for n in adj[stack.pop()]:
                if n in todo: todo.remove(n); group.add(n); stack.append(n)
        groups.append(group)
    results=[]
    for group in groups:
        arms=[]; seen=set()
        for a in sorted(group):
            for b in adj[a]:
                if b in group or b in seen: continue
                seen.add(b); chain=[a,b]; prev,cur=a,b
                while len(adj[cur])==2:
                    nxt=next(x for x in adj[cur] if x!=prev)
                    if nxt in group or nxt in chain: break
                    chain.append(nxt); prev,cur=cur,nxt
                if cur in group or any(x in group for x in adj[cur] if x!=prev): continue
                p=pts[chain]; arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0)*sp,axis=1))]
                if arc[-1]<=MIN_LENGTH_MM: continue
                arms.append((p,arc))
        # A junction needs at least three genuinely extended arms. Ignore
        # short skeleton spurs and duplicate graph edges.
        if len(arms)<3: continue
        sample=[p[arc<=18+max(sp)] for p,arc in arms]
        allp=np.concatenate(sample); pad=np.ceil(20/sp).astype(int)
        lo=np.maximum(0,allp.min(0)-pad); hi=np.minimum(m.shape,allp.max(0)+pad+1)
        cut=m[tuple(slice(int(a),int(b)) for a,b in zip(lo,hi))]
        dt=ndi.distance_transform_edt(np.pad(cut,1),sampling=sp)
        candidates=[]
        for (p,arc),q in zip(arms,sample):
            radii=dt[tuple((q-lo+1).T)]; a=arc[:len(q)]
            tail=(a>=min(7,arc[-1]*.65))&(a<=15)
            typical=float(np.median(radii[tail])) if tail.any() else float(radii[-1])
            # First point beyond junction core where branch calibre settles.
            suitable=np.flatnonzero((a>=min(2.5,arc[-1]*.3))&(radii<=typical*1.2+.5))
            k=int(suitable[0]) if len(suitable) else int(np.argmin(abs(a-min(6,arc[-1]*.5))))
            k=min(max(1,k),len(q)-1)
            d=(p[min(len(p)-1,k+2)]-p[max(0,k-1)])*sp
            norm=np.linalg.norm(d)
            if norm<1e-6: continue
            center=(p[k]*sp+origin)[::-1]
            # Verify that the marker centre is inside the original mask.
            ijk=p[k]*step
            if not mask[tuple(ijk)]: continue
            radius=float(np.clip(radii[k]*.65,.5,5.0))
            remaining=float(arc[-1]-arc[k])
            if remaining<=MIN_LENGTH_MM: continue
            candidates.append((typical,dict(center=center.tolist(),normal=(d/norm)[::-1].tolist(),radius=radius,length_mm=remaining)))
        del dt
        if len(candidates)<3: continue
        candidates.sort(key=lambda x:-x[0])
        # For an aorta with a small side branch, omit the two dominant trunk
        # directions. At a comparable-calibre bifurcation mark all arms, as
        # there is no reliable parent direction without anatomical labeling.
        selected=candidates[2:] if candidates[2][0]<.75*candidates[1][0] else candidates
        for _,item in selected:
            if all(np.linalg.norm(np.asarray(item['center'])-r['center'])>2 for r in results): results.append(item)
        if len(results)>=512: break
    return results[:512]
