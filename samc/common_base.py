"""Stage 1c: common base surface Z0 = median of the surfaces of the three dates.

The first surface of each date (dsm/first_<scene>.tif) is brought to a common position, the median is taken in each cell,
and the result is moved back to the camera position of each scene (base/base_<scene>.tif). Gaps are filled with the coarse surface."""
import os
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates, median_filter

import grid as K

warnings.simplefilter("ignore")
SMOOTH = 1      # Gaussian smoothing of the base surface (cells)


def fill(out, coarse, name):
    """Remove outliers, fill gaps with the coarse surface and smooth."""
    with rasterio.open(coarse) as f:
        a, b, crs, t = f.read(1, masked=True).astype("float32").filled(np.nan), f.bounds, f.crs, f.transform
    x0, y1 = np.floor(b.left/30)*30, np.ceil(b.top/30)*30
    nx, ny = int((b.right-x0)//30), int((y1-b.bottom)//30)
    T = rasterio.transform.from_origin(x0, y1, 30, 30)

    def warp(z, t, c, method):
        s = np.full((ny, nx), np.nan, "float32")
        reproject(z, s, src_transform=t, src_crs=c, src_nodata=np.nan, dst_transform=T, dst_crs=crs, dst_nodata=np.nan, resampling=method)
        return s

    C = warp(a, t, crs, Resampling.cubic)
    with rasterio.open(name) as f:
        z = warp(f.read(1, masked=True).astype("float32").filled(np.nan), f.transform, f.crs, Resampling.bilinear)
    m = np.isfinite(z)
    r = np.where(m, z, np.where(np.isfinite(C), C, 0))
    r = r - median_filter(r, 7)
    z[abs(r) > max(3*1.4826*np.median(abs(r[m])), 30)] = np.nan
    m = np.isfinite(z)
    # gap: coarse surface plus the difference at the nearest filled cell, fading with distance
    u, (i, j) = distance_transform_edt(~m, return_indices=True)
    diff = gaussian_filter(np.nan_to_num(np.where(m, z - C, 0)), 2) / np.maximum(gaussian_filter(m.astype("float32"), 2), 1e-3)
    d = np.where(m, z, C + diff[i, j]*np.exp(-u/10))
    g = np.isfinite(d)
    d = np.where(g, gaussian_filter(np.where(g, d, 0), SMOOTH) / np.maximum(gaussian_filter(g.astype("float32"), SMOOTH), 1e-3), -9999)
    with rasterio.open(out, "w", driver="GTiff", width=nx, height=ny, count=1, dtype="float32", crs=crs, transform=T, nodata=-9999, compress="deflate") as f:
        f.write(d.astype("float32"), 1)
    return m.sum() / g.sum()


def position(a):
    scene, G = a
    z, e = K.align(K.path("dsm", f"first_{scene}.tif"), G)
    return z.astype("float32"), e


def back(scene, Z0, e):
    """Move the common surface to the position of one scene and fill it."""
    J, I = np.meshgrid(np.arange(K.NX, dtype=float), np.arange(K.NY, dtype=float))
    z = map_coordinates(Z0, [I + e[1]/K.H, J - e[0]/K.H], order=1, cval=np.nan, prefilter=False) + e[2]
    tmp = K.path("base", f"tmp_{scene}.tif")
    K.write(tmp, z)
    share = fill(K.path("base", f"base_{scene}.tif"), K.path("coarse", scene, "coarse-DEM.tif"), tmp)
    os.remove(tmp)
    return f"{scene}: shift east {e[0]:.0f} m, north {e[1]:.0f} m, height {e[2]:.1f} m; {100*share:.0f}% of the base from matching"


if __name__ == "__main__":
    G = K.glo30()
    with ProcessPoolExecutor(3) as p:
        R = list(p.map(position, [(s, G) for s in K.SCENES]))
        Z0 = np.nanmedian(np.stack([z for z, _ in R]), 0)
        for line in p.map(back, K.SCENES, [Z0]*len(R), [e for _, e in R]):
            print(line)
