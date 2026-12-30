"""Cloud and shadow mask of each scene, from the images only -> clouds_<scene>.tif (1: removed).

Cloud: clearly brighter than the same place on another date. Shadow: clearly darker and close to a cloud.
The nadir and backward images are searched separately and the masks are joined. Where no other date exists, nothing is removed."""
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject
from scipy.ndimage import binary_opening, distance_transform_edt, label

import grid as K

warnings.simplefilter("ignore")
BRIGHT, RATIO = 1.45, 1.45              # brightness relative to the scene median, and to the other date
CORE_BRIGHT, CORE_RATIO = 2.2, 1.8      # certain cloud core
CORE_DISTANCE = 3000                    # m, candidates farther from a core are dropped (fields, roofs)
DARK, SHADOW_DISTANCE = .62, 8000       # shadow ratio, and largest distance to a cloud (m)
MARGIN, MIN_CELLS = 300, 12             # safety margin (m), smallest object (cells)


def image(a):
    band, scene = a
    z = np.full((K.NY, K.NX), np.nan, "float32")
    with rasterio.open(K.path("coarse", scene, f"m-{band}.tif")) as f:
        reproject(rasterio.band(f, 1), z, dst_transform=K.TRANSFORM, dst_crs=f"EPSG:{K.EPSG}", dst_nodata=np.nan, resampling=Resampling.average)
    z[z < 5] = np.nan                   # black margin
    return z / np.nanmedian(z)


def large(m):
    e, _ = label(m, np.ones((3, 3)))
    s = np.bincount(e.ravel())
    s[0] = 0
    return (s >= MIN_CELLS)[e]


if __name__ == "__main__":
    A = [(b, s) for b in "NB" for s in K.SCENES]
    with ThreadPoolExecutor(6) as p:
        R = dict(zip(A, p.map(image, A)))
    for s in K.SCENES:
        T = np.zeros((K.NY, K.NX), bool)
        for b in "NB":
            z = R[b, s]
            low = np.nanmin(np.stack([R[b, q] for q in K.SCENES if q != s]), 0)
            known = np.isfinite(low)
            cloud = large(binary_opening((z > BRIGHT) & known & (z > RATIO*low)))
            core = large((z > CORE_BRIGHT) & known & (z > CORE_RATIO*low))
            near = distance_transform_edt(~core)*K.H if core.any() else np.full(z.shape, 1e9)
            T |= cloud & (near < CORE_DISTANCE)
            T |= large(known & (z < DARK*low) & (near < SHADOW_DISTANCE))
        if T.any():
            T = distance_transform_edt(~T)*K.H <= MARGIN
        K.write(K.path(f"clouds_{s}.tif"), T.astype(float))
        n = np.isfinite(R["N", s])
        print(s, f"removed {T.sum()*9e-4:.1f} km2, {100*(T & n).sum()/n.sum():.2f}% of the scene")
