"""Seed astrometry by triangle matching in the Gaia tangent plane."""
from itertools import combinations
import numpy as np
from scipy.spatial import cKDTree
from astropy.wcs import WCS

def triangles(points, neighbors, min_size, max_size):
    indices=cKDTree(points).query(points,k=neighbors+1)[1][:,1:]
    tri=np.array(sorted({tuple(sorted((i,j,k))) for i,near in enumerate(indices) for j,k in combinations(near,2)}))
    verts=points[tri]
    sides=np.sqrt(((verts-np.roll(verts,-1,axis=1))**2).sum(axis=2))
    opposite=np.roll(sides,-1,axis=1)
    order=np.argsort(opposite,axis=1)
    lengths=np.take_along_axis(opposite,order,axis=1)
    good=(lengths[:,2]>min_size)&(lengths[:,2]<max_size)&(lengths[:,0]>.23*lengths[:,2])
    lengths=lengths[good]
    return lengths[:,:2]/lengths[:,2,None], np.take_along_axis(tri[good],order[good],axis=1),lengths[:,2]

def initial_wcs(x,y,catalog,mag):
    w=WCS(naxis=2)
    w.wcs.ctype=['RA---TAN','DEC--TAN']
    w.wcs.crval=[.4479167,53.3885278]
    w.wcs.crpix=[1,1]
    w.wcs.cdelt=[1/3600,1/3600]
    p=np.column_stack(w.world_to_pixel(catalog))
    bright=p[np.argsort(mag)[:450]]
    xy=np.column_stack([x,y])
    image=xy[:100]
    features, trips, size=triangles(image,8,75,950)
    g_features,g_trips,g_size=triangles(bright,12,19,420)
    descriptors=cKDTree(g_features)
    all_sky=cKDTree(p)
    best=0
    for d,trip,span in zip(features,trips,size):
        candidate=np.asarray(descriptors.query_ball_point(d,.006),dtype=int)
        if candidate.size==0:
            continue
        ratio=g_size[candidate]/span
        candidate=candidate[(ratio>.28)&(ratio<.52)]
        if not candidate.size:
            continue
        vertices=image[trip]
        design=np.column_stack([vertices,np.ones(3)])
        if abs(np.linalg.det(design))<.075*span**2:
            continue
        mats=np.linalg.inv(design)@bright[g_trips[candidate]]
        singular=np.linalg.svd(mats[:,:2,:],compute_uv=False)
        good=singular[:,0]<1.035*singular[:,1]
        mats=mats[good]
        if not len(mats):
            continue
        proj=np.column_stack([image,np.ones(len(image))])@mats
        distance,ind=all_sky.query(proj)
        counts=(distance<1.2).sum(axis=1)
        i=int(np.argmax(counts))
        if counts[i]>best:
            best=int(counts[i])
            winner=mats[i]
        if best>=45:
            break
    if best < 25:
        raise RuntimeError(f'Insufficient robust Gaia triangle seed: {best} bright matches')
    # Compose affine tangent-plane transform with the known tangent point.
    w.wcs.cd=winner[:2].T/3600
    w.wcs.crpix=1-np.linalg.solve(winner[:2].T,winner[2])
    print(f'Gaia triangle seed: {best} bright matches')
    return w
