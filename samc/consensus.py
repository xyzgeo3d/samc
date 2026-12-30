"""Stage 3: consensus. Median over the dates, then within each family, then over the families. No parameter to tune.

Input dsm/<method>_<scene>.tif and clouds_<scene>.tif; output samc_dsm.tif (30 m, ellipsoidal heights) and median_<method>.tif.
All ten methods and all scenes are required; --allow-missing uses those that exist."""
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import grid as K

warnings.simplefilter("ignore")
FAMILY = {"bm": "local", "msmw": "local",
          "sgm": "semi-global", "mgm": "semi-global", "sgbm": "semi-global",
          "dis": "optical flow",
          "raft": "learned", "loopmap": "learned", "pi4": "learned", "vggt": "learned"}


def median(x):
    """Median of the filled values in each cell (same as np.nanmedian, faster)."""
    s = np.sort(np.stack(x), 0)
    n = np.isfinite(s).sum(0)

    def take(i):
        return np.take_along_axis(s, i[None], 0)[0]

    return np.where(n > 0, (take(np.maximum(n-1, 0)//2) + take(n//2 - (n//2 == len(s))))/2, np.nan).astype(s.dtype)


def consensus(Z, family=FAMILY):
    """Z: {(method, date): surface}. Returns the final surface and the surface of each method."""
    M = {m: median([z for (k, _), z in Z.items() if k == m]) for m in dict.fromkeys(k for k, _ in Z)}
    F = [median([M[m] for m in M if family[m] == f]) for f in dict.fromkeys(family[m] for m in M)]
    return median(F), M


def load(a):
    method, scene, G = a
    z, e = K.align(K.path("dsm", f"{method}_{scene}.tif"), G)
    z[K.read(K.path(f"clouds_{scene}.tif")) == 1] = np.nan
    return (method, scene), z.astype("float32"), e


if __name__ == "__main__":
    J = [(m, s) for m in FAMILY for s in K.SCENES]
    missing = [j for j in J if not os.path.exists(K.path("dsm", "%s_%s.tif" % j))]
    if missing:
        print("missing surfaces:", ", ".join("%s_%s" % j for j in missing))
        if "--allow-missing" not in sys.argv or len(missing) == len(J):
            sys.exit(1)
    G = K.glo30()
    Z = {}
    with ProcessPoolExecutor(int(os.environ.get("PROCESSES", 4))) as p:
        for k, z, e in p.map(load, [(*j, G) for j in J if j not in missing]):
            Z[k] = z
            print(*k, f"shift east {e[0]:.0f} m, north {e[1]:.0f} m, height {e[2]:.1f} m", flush=True)
    S, M = consensus(Z)
    for m, z in M.items():
        K.write(K.path(f"median_{m}.tif"), z)
    K.write(K.path("samc_dsm.tif"), S)
    print("written", K.path("samc_dsm.tif"), f"{100*np.isfinite(S).mean():.0f}% of the grid filled")
