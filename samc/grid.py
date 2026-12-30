"""Common 30 m grid, GLO-30 on that grid, and the three-number position correction."""
import json
import os
import urllib.request

import numpy as np
import rasterio
from pyproj import Transformer
from rasterio.windows import Window
from scipy.ndimage import map_coordinates

WORK = os.environ["WORK"]
SCENES = os.environ["SCENES"].split()
EPSG = int(os.environ["EPSG"])
X0, Y1, NX, NY = (int(v) for v in os.environ["GRID"].split())
H = 30
TRANSFORM = rasterio.transform.from_origin(X0, Y1, H, H)
GEOID = "https://cdn.proj.org/us_nga_egm08_25.tif"
COP30 = "https://elevationeuwest.blob.core.windows.net/copernicus-dem/COP30_hh/Copernicus_DSM_COG_10_{ns}{lat:02d}_00_{ew}{lon:03d}_00_DEM.tif"
TOKEN = "https://planetarycomputer.microsoft.com/api/sas/v1/token/cop-dem-glo-30"


def nmad(d):
    return 1.4826 * np.median(np.abs(d - np.median(d)))


def path(*parts):
    return os.path.join(WORK, *parts)


def write(name, z):
    with rasterio.open(name, "w", driver="GTiff", width=NX, height=NY, count=1, dtype="float32", crs=f"EPSG:{EPSG}",
                       nodata=-9999, compress="deflate", transform=TRANSFORM) as f:
        f.write(np.where(np.isfinite(z), z, -9999).astype("float32"), 1)


def read(name):
    with rasterio.open(name) as f:
        return f.read(1, masked=True).astype(float).filled(np.nan)


def sample(name, x, y, crs):
    """Bilinear reading between pixel centres; cells outside the file are empty."""
    with rasterio.open(name) as f:
        X, Y = Transformer.from_crs(crs, f.crs or 4326, always_xy=True).transform(x, y)
        if f.bounds.left >= 0 and X.max() < 0:
            X = X + 360
        c, r = ~f.transform * (X, Y)
        c, r = c - .5, r - .5
        c0, r0 = int(c.min()) - 1, int(r.min()) - 1
        w, h = int(c.max()) - c0 + 3, int(r.max()) - r0 + 3
        a = np.full((h, w), np.nan)
        c1, r1, c2, r2 = max(c0, 0), max(r0, 0), min(c0 + w, f.width), min(r0 + h, f.height)
        if c2 > c1 and r2 > r1:
            a[r1-r0:r2-r0, c1-c0:c2-c0] = f.read(1, window=Window(c1, r1, c2-c1, r2-r1), masked=True).astype(float).filled(np.nan)
        c, r = c - c0, r - r0
        i, j = np.floor(r).astype(int), np.floor(c).astype(int)
        p, q = r - i, c - j
        return a[i, j]*(1-p)*(1-q) + a[i, j+1]*(1-p)*q + a[i+1, j]*p*(1-q) + a[i+1, j+1]*p*q


def glo30():
    """GLO-30 with ellipsoidal heights on the grid. Read once from the Planetary Computer and stored as glo30.tif.
    It is used only to position each surface (three numbers), never as terrain shape."""
    name = path("glo30.tif")
    if not os.path.exists(name):
        x, y = np.meshgrid(X0 + H*(np.arange(NX)+.5), Y1 - H*(np.arange(NY)+.5))
        lon, lat = Transformer.from_crs(EPSG, 4326, always_xy=True).transform(x, y)
        token = json.loads(urllib.request.urlopen(TOKEN, timeout=40).read())["token"]
        z = np.full(x.shape, np.nan)
        for n in np.unique(np.floor(lat)).astype(int):
            for e in np.unique(np.floor(lon)).astype(int):
                m = (np.floor(lat) == n) & (np.floor(lon) == e)
                if m.any():
                    u = COP30.format(ns="N" if n >= 0 else "S", lat=abs(n), ew="E" if e >= 0 else "W", lon=abs(e))
                    z[m] = sample(u + "?" + token, lon[m], lat[m], 4326)
        write(name, z + sample(GEOID, lon, lat, 4326))
    return read(name)


def align(name, G):
    """Shift a surface in east, north and height so that it fits GLO-30 best.
    Returns the corrected surface and (east, north, height): corrected(x) = surface(x + shift) - height."""
    J, I = np.meshgrid(np.arange(NX, dtype=float), np.arange(NY, dtype=float))
    z = sample(name, X0 + H*(J+.5), Y1 - H*(I+.5), EPSG)
    s = np.s_[::9, ::9]

    def shifted(e, q=np.s_[:, :]):
        return map_coordinates(z, [I[q] - e[1]/H, J[q] + e[0]/H], order=1, cval=np.nan, prefilter=False)

    e = (0., 0.)
    for step, n in ((60, 4), (15, 4), (3, 5)):      # coarse-to-fine search, final step 3 m
        trials = []
        for i in range(-n, n+1):
            for j in range(-n, n+1):
                q = e[0] + i*step, e[1] + j*step
                d = shifted(q, s) - G[s]
                trials.append((nmad(d[np.isfinite(d)]), q))
        e = min(trials)[1]
    z = shifted(e)
    dz = np.nanmedian(z - G)
    return z - dz, (e[0], e[1], dz)
