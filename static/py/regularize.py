"""Model-oriented physical implicit regularization; RAM only, tiled scratch."""
import itertools
import numpy as np
from scipy import ndimage as ndi

LARGE_SIGMA_MM = 3.5
SMALL_SIGMA_MM = 0.9
DISTANCE_CAP_MM = 10.0


def _block(m, sp):
    # The halo in regularize_lumen includes the distance cap and all filter
    # supports. Artificial tile edges cannot affect the returned core.
    if not m.any():
        return np.full(m.shape, -DISTANCE_CAP_MM, np.float32)
    if m.all():
        return np.full(m.shape, DISTANCE_CAP_MM, np.float32)
    radius = np.minimum(ndi.distance_transform_edt(m, sampling=sp), DISTANCE_CAP_MM).astype(np.float32)
    signed = radius.copy()
    dt = ndi.distance_transform_edt(~m, sampling=sp)
    signed -= np.minimum(dt, DISTANCE_CAP_MM).astype(np.float32)
    del dt
    size = 2*np.ceil(7.0/sp).astype(int)+1
    ndi.maximum_filter(radius, size=tuple(size), output=radius, mode='constant', cval=0)
    radius -= 2.5
    radius /= 4.0
    np.clip(radius, 0, 1, out=radius)
    ndi.gaussian_filter(radius, 1.2/sp, output=radius, mode='nearest')
    strong = ndi.gaussian_filter(signed, LARGE_SIGMA_MM/sp, mode='nearest')
    ndi.gaussian_filter(signed, SMALL_SIGMA_MM/sp, output=signed, mode='nearest')
    strong += .50
    signed += .10
    strong -= signed
    strong *= radius
    signed += strong
    return signed


def regularize_lumen(mask, spacing, progress, *, tile_budget=5_000_000):
    """Return the regularized field, with a one-voxel exterior border.

    No smoothing-specific volume ceiling. A single float32 output field and
    a global boolean cavity mask remain in RAM. Distance transforms and
    filters run on haloed tiles with a bounded target scratch size. General
    reconstruction limits and available physical memory still apply.
    """
    sp = np.asarray(spacing, dtype=float)
    m = np.pad(mask, 1, constant_values=False)
    progress(58, 'Removing enclosed surface cavities')
    ndi.binary_fill_holes(m, output=m)
    halo = np.ceil(DISTANCE_CAP_MM/sp).astype(int) + np.maximum(
        np.ceil(7/sp).astype(int)+np.ceil(4*1.2/sp).astype(int),
        np.ceil(4*LARGE_SIGMA_MM/sp).astype(int)) + 2
    shape = np.array(m.shape)
    core = shape.copy()
    # Split longest effective physical axis until the padded tile fits.
    while np.prod(np.minimum(shape, core+2*halo), dtype=np.int64)>tile_budget:
        choices=np.flatnonzero(core>1)
        if not len(choices): break # very fine spacing: irreducible halo
        k=choices[np.argmax(core[choices]/np.maximum(halo[choices],1))]
        core[k]=(core[k]+1)//2
    starts=[range(0,int(n),int(c)) for n,c in zip(shape,core)]
    total=int(np.prod([len(x) for x in starts])); field=np.empty(m.shape,np.float32)
    for i, start in enumerate(itertools.product(*starts)):
        a=np.asarray(start); b=np.minimum(shape,a+core); lo=np.maximum(0,a-halo); hi=np.minimum(shape,b+halo)
        sl=lambda u,v: tuple(slice(int(x),int(y)) for x,y in zip(u,v))
        tile=_block(m[sl(lo,hi)],sp)
        field[sl(a,b)]=tile[sl(a-lo,b-lo)]
        del tile
        progress(59+15*(i+1)/total,f'Regularizing vessel wall: tile {i+1}/{total}')
    field[0] = field[-1] = -1
    field[:,0] = field[:,-1] = -1
    field[:,:,0] = field[:,:,-1] = -1
    return field
