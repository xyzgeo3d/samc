"""SGBM, MSMW, DIS and RAFT on a projected ASTER pair. Called by scripts/04_match.sh.

python match_flow.py <sgbm|msmw|dis|raft> <prefix> <width> <height> <dx> <dy>
Input <prefix>-L.raw, -R.raw, -M.raw (float32); output <prefix>-RD.raw with three bands: shift x, shift y, valid.
dx, dy: corner offset of the right image (pixels), added back to the shifts.

The images are resampled to 7.5 m. SGBM and MSMW search along one line only, so the images are first rotated to make the
epipolar direction, estimated from the DIS flow, horizontal; the shifts are rotated back afterwards."""
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import cv2
import numpy as np

SCALE = 2                       # 15 m -> 7.5 m
TILE, PAD = 1400, 80            # MSMW tiles
THREADS = int(os.environ.get("MSMW_THREADS", 16))


def normalise(a, m):
    """8 bit image after removing the local mean and spread (differences of illumination)."""
    a, k = np.where(m, a, 0).astype(np.float32), (51, 51)
    w = np.maximum(cv2.blur(m.astype(np.float32), k), 1e-3)
    mean = cv2.blur(a, k)/w
    std = np.sqrt(np.maximum(cv2.blur(a*a, k)/w - mean*mean, 1e-10))
    t = max(float(np.median(std[m])), 1e-6)
    return np.where(m, np.clip((a-mean)/(std + .3*t)*42 + 128, 0, 255), 128).astype(np.uint8)


def dis(a, b):
    """DIS optical flow (Kroeger et al., 2016) in overlapping tiles."""
    H, W = a.shape
    F = np.zeros((H, W, 2), np.float32)
    n, p = 2400, 256
    for r in range(0, H, n):
        for c in range(0, W, n):
            r0, c0 = max(r-p, 0), max(c-p, 0)
            f = cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM)
            f.setFinestScale(0)
            s = np.s_[r0:r+n+p, c0:c+n+p]
            F[r:r+n, c:c+n] = f.calc(np.ascontiguousarray(a[s]), np.ascontiguousarray(b[s]), None)[r-r0:r-r0+n, c-c0:c-c0+n]
    return F


NET = None


def raft(a, b, n=1024, p=128):
    """RAFT (Teed and Deng, 2020), torchvision raft_large with C_T_SKHT_V2 weights, not retrained, 32 updates."""
    global NET
    import torch
    from torchvision.models.optical_flow import raft_large
    if NET is None:
        NET = raft_large()
        NET.load_state_dict(torch.load(os.environ["RAFT_WEIGHTS"], weights_only=True))
        NET.eval().cuda()

    def tensor(x):
        x = np.pad(x, ((0, -x.shape[0] % 8), (0, -x.shape[1] % 8)), constant_values=128)
        return torch.from_numpy(x.astype(np.float32)/127.5 - 1).cuda()[None, None].repeat(1, 3, 1, 1)

    H, W = a.shape
    F = np.zeros((H, W, 2), np.float32)
    with torch.inference_mode():
        for r in range(0, H, n):
            for c in range(0, W, n):
                r0, c0 = max(min(r-p, H-n-2*p), 0), max(min(c-p, W-n-2*p), 0)
                s = np.s_[r0:r0+n+2*p, c0:c0+n+2*p]
                if (a[s] != 128).mean() < .02 or (b[s] != 128).mean() < .02:
                    F[r:r+n, c:c+n] = 999       # empty tile, removed by the consistency check
                    continue
                f = NET(tensor(a[s]), tensor(b[s]), num_flow_updates=32)[-1][0].float().cpu().numpy()
                h, w = F[r:r+n, c:c+n].shape[:2]
                F[r:r+n, c:c+n] = f[:, r-r0:r-r0+h, c-c0:c-c0+w].transpose(1, 2, 0)
    return F


def sgbm(l, r, big):
    """Semi-global block matching of OpenCV, in strips."""
    s = cv2.StereoSGBM_create(-big, 2*big, 5, P1=8*25, P2=32*25, disp12MaxDiff=1, uniquenessRatio=5, speckleWindowSize=100, speckleRange=2, mode=cv2.STEREO_SGBM_MODE_SGBM_3WAY)
    n = 3000
    D = np.concatenate([s.compute(l[max(q-PAD, 0):q+n+PAD], r[max(q-PAD, 0):q+n+PAD])[min(q, PAD):][:n] for q in range(0, len(l), n)]).astype(np.float32)/16
    D[D <= -big] = np.nan
    return -D


def msmw(L, R, big):
    """MSMW (Buades and Facciolo, 2015): the program shipped with the Ames Stereo Pipeline, in tiles."""
    H, W = L.shape
    D = np.full((H, W), np.nan, np.float32)
    plugin = os.path.join(os.environ["ASP"], "plugins/stereo/msmw")
    env = dict(os.environ, LD_LIBRARY_PATH=plugin + "/lib", OMP_NUM_THREADS="1")
    options = "-i 1 -n 4 -p 4 -W 5 -x 9 -y 9 -r 1 -d 1 -t -1 -s 0 -b 0 -o 0.25 -f 0 -P 32".split()

    def tile(q):
        r, c = q
        r0, c0 = max(r-PAD, 0), max(c-PAD, 0)
        s = np.s_[r0:min(r+TILE+PAD, H), c0:min(c+TILE+PAD, W)]
        if (L[s] != 128).mean() < .05:
            return
        n = f"{g}/{r}_{c}"
        cv2.imwrite(n + "l.tif", L[s].astype(np.float32))
        cv2.imwrite(n + "r.tif", R[s].astype(np.float32))
        y = subprocess.run([plugin + "/bin/msmw", *options, "-m", str(-big), "-M", str(big), n+"l.tif", n+"r.tif", n+"d.tif", n+"m.tif"], env=env, capture_output=True, text=True)
        d = cv2.imread(n + "d.tif", cv2.IMREAD_UNCHANGED)
        if d is None:
            raise RuntimeError(f"msmw failed in tile {q}: {(y.stderr or y.stdout)[-300:]}")
        d = d.astype(np.float32)
        d = d if d.ndim == 2 else d[..., 0]
        d[~np.isfinite(d) | (abs(d) > big)] = np.nan
        m = cv2.imread(n + "m.tif", cv2.IMREAD_UNCHANGED)
        d[(m if m.ndim == 2 else m[..., 0]) == 0] = np.nan
        D[r:r+TILE, c:c+TILE] = d[r-r0:r-r0+TILE, c-c0:c-c0+TILE]
        for x in "lrdm":
            os.remove(f"{n}{x}.tif")

    with tempfile.TemporaryDirectory() as g, ThreadPoolExecutor(THREADS) as p:
        list(p.map(tile, [(r, c) for r in range(0, H, TILE) for c in range(0, W, TILE)]))
    return D


def main(method, prefix, W, H, dx, dy):
    t = time.perf_counter()
    L, R, M = (np.nan_to_num(np.fromfile(f"{prefix}-{b}.raw", np.float32).reshape(H, W), nan=0, posinf=0, neginf=0) for b in "LRM")
    M, MR = M > 0, (R != 0) & (abs(R) < 1e6)
    l, r = (cv2.resize(normalise(a, m), None, fx=SCALE, fy=SCALE, interpolation=cv2.INTER_CUBIC) for a, m in ((L, M), (R, MR)))
    del L, R, MR
    flow = raft if method == "raft" else dis
    f, back = flow(l, r), flow(r, l)
    h, w = l.shape
    ok, J = np.zeros((h, w), bool), np.arange(w, dtype=np.float32)[None]
    for q in range(0, h, 1000):         # forward-backward consistency: 1 pixel
        k = f[q:q+1000]
        I = np.arange(q, q+len(k), dtype=np.float32)[:, None]
        g = cv2.remap(back, J + k[..., 0], I + k[..., 1], cv2.INTER_LINEAR, borderValue=(999, 999))
        ok[q:q+1000] = np.hypot(k[..., 0]+g[..., 0], k[..., 1]+g[..., 1]) < 1
    del back
    mask = cv2.resize(M.astype(np.uint8), None, fx=SCALE, fy=SCALE, interpolation=cv2.INTER_NEAREST) > 0
    ok &= mask
    if method in ("dis", "raft"):
        F, G = f, ok
    else:
        # epipolar direction: main axis of the consistent shifts around their median
        v = f[ok][::97]
        md = np.median(v, 0)
        e = v - md
        e = e[np.hypot(*e.T) < 30]
        a = .5*np.arctan2((2*e[:, 0]*e[:, 1]).sum(), (e[:, 0]**2 - e[:, 1]**2).sum())
        ca, sa = np.cos(a), np.sin(a)
        k = np.array([[0, 0], [w, 0], [0, h], [w, h]]) @ np.array([[ca, -sa], [sa, ca]])
        o = k.min(0)
        size = tuple(int(x)//8*8 + 8 for x in k.max(0) - o)
        A = np.array([[ca, sa, -o[0]], [-sa, ca, -o[1]]])       # rotated = A * original
        AR = A.copy()
        AR[:, 2] -= A[:, :2] @ md
        lr, rr = (cv2.warpAffine(x, B, size, flags=cv2.INTER_CUBIC, borderValue=128) for x, B in ((l, A), (r, AR)))
        big = int(np.clip(np.ceil(max(abs(np.percentile((v-md) @ np.array([ca, sa]), (.5, 99.5))))*1.5)//8*8 + 8, 16, 64))
        D = (sgbm if method == "sgbm" else msmw)(lr, rr, big)
        # sign convention of the matcher, checked against the flow
        fr = cv2.warpAffine((f[..., 0]-np.float32(md[0]))*np.float32(ca) + (f[..., 1]-np.float32(md[1]))*np.float32(sa), A, size, borderValue=np.nan)
        x, y = D[::5, ::5], fr[::5, ::5]
        q = np.isfinite(x) & np.isfinite(y)
        c = np.corrcoef(np.clip(x[q], -big, big), np.clip(y[q], -big, big))[0, 1]
        D = D if c > 0 else -D
        print(f"epipolar direction {np.degrees(a):.1f} deg, search +-{big} px, correlation with DIS {c:.2f}")
        m = np.isfinite(D).astype(np.float32)
        inv = cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP
        T = cv2.warpAffine(np.where(m > 0, D, 0), A, (w, h), flags=inv)
        G = (cv2.warpAffine(m, A, (w, h), flags=inv) > .999) & mask
        F = np.stack([T*np.float32(ca) + np.float32(md[0]), T*np.float32(sa) + np.float32(md[1])], -1)
    # back to 15 m: mean of the valid shifts, at least half of the cell must be valid
    g = cv2.resize(G.astype(np.float32), (W, H), interpolation=cv2.INTER_AREA)
    F[~G] = 0
    s = cv2.resize(F, (W, H), interpolation=cv2.INTER_AREA)
    valid = (g >= .5) & M
    O = np.zeros((3, H, W), np.float32)
    O[0] = np.where(valid, s[..., 0]/np.maximum(g, .01)/SCALE + dx, 0)
    O[1] = np.where(valid, s[..., 1]/np.maximum(g, .01)/SCALE + dy, 0)
    O[2] = valid
    O.tofile(prefix + "-RD.raw")
    print(prefix, method, f"{100*valid.sum()/M.sum():.0f}% filled, {time.perf_counter()-t:.0f} s")


if __name__ == "__main__":
    cv2.setNumThreads(THREADS if sys.argv[1] == "msmw" else 6)
    main(sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]))
