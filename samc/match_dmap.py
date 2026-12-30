"""DMap matching of a projected ASTER pair with LoopMap, Pi4 or VGGT-Omega features. Called by scripts/04_match.sh.

python match_dmap.py <loopmap|pi4|vggt> <prefix> <width> <height> <dx> <dy>
Input <prefix>-L.raw, -R.raw, -M.raw (float32); output <prefix>-RD.raw with three bands: shift x, shift y, valid.

Only the dense matches of DMap are used. Its own bundle adjustment is skipped: heights are computed later with the ASTER cameras.
The networks were not retrained. Tiles of 512 pixels with a step of 384 are used; where tiles overlap, the more certain match is kept."""
import os
import shutil
import sys
import tempfile
import time

import numpy as np
import torch
from dmap import reconstruct
from PIL import Image

RC = sys.modules["dmap.pipeline.reconstruct"]
RC.MIN_SUPPORT = 0.             # weak tiles are not dropped as a whole; the decision is made per pixel
N, STEP, CERTAINTY = 512, 384, .05
MODEL = {"loopmap": "loopmap", "pi4": "pi4", "vggt": "vggt-omega"}
found = {}


class Done(Exception):
    pass


def as_numpy(x):
    return x.detach().cpu().numpy() if torch.is_tensor(x) else np.asarray(x)


def capture(d, *a, **k):
    """Replaces the registration step of DMap: keep the matches and stop."""
    found.update(uv=as_numpy(d.match_uv).astype(np.float32), certainty=as_numpy(d.certainty).astype(np.float32), rc=as_numpy(d.pixel_rc),
                 host=as_numpy(d.host_of_pixel), size=d.grid_hw, names=[str(x) for x in d.names])
    raise Done


RC.register = capture


def to_8bit(a, m):
    p, s = np.percentile(a[m], (.5, 99.5)) if m.sum() > 99 else (0, 1)
    return np.where(m, np.clip((a-p)/max(s-p, 1e-6)*255, 0, 255), 0).astype(np.uint8)


def starts(n):
    return sorted(set(list(range(0, n - N, STEP)) + [n - N]))


def main(method, prefix, W, H, dx, dy):
    t = time.perf_counter()
    L, R, M = (np.nan_to_num(np.fromfile(f"{prefix}-{b}.raw", np.float32).reshape(H, W), nan=0, posinf=0, neginf=0) for b in "LRM")
    M, MR = M > 0, (R != 0) & (abs(R) < 1e6)
    T = np.zeros((3, H, W), np.float32)
    x = np.minimum(np.arange(N) + .5, N - np.arange(N) - .5)/N
    edge = np.minimum(1, x/.125)
    edge = np.outer(edge, edge) + 1e-3          # lower weight near tile edges
    count = dict(done=0, empty=0, no_match=0)
    with tempfile.TemporaryDirectory() as g:
        for r in starts(H):
            for c in starts(W):
                s = np.s_[r:r+N, c:c+N]
                if M[s].mean() < .1:
                    count["empty"] += 1
                    continue
                pair = g + "/pair"
                shutil.rmtree(pair, ignore_errors=True)
                shutil.rmtree(g + "/out", ignore_errors=True)
                os.makedirs(pair)
                found.clear()
                for name, a, m in (("L", L, M), ("R", R, MR)):
                    Image.fromarray(to_8bit(a[s], m[s])).convert("RGB").save(f"{pair}/{name}.png")
                try:
                    reconstruct(pair, out=g + "/out", weights=os.environ["DMAP_WEIGHTS"], config={"model": MODEL[method]}, cameras="single",
                                overrides={"matching.ba_stride": 1}, progress=lambda *a: None)
                except Done:
                    pass
                except (ValueError, RuntimeError) as e:
                    if "No overlap" not in str(e):
                        raise
                if not found:
                    count["no_match"] += 1
                    continue
                assert tuple(found["size"]) == (N, N)
                left = found["host"] == [os.path.basename(a) for a in found["names"]].index("L.png")
                q, uv, w = found["rc"][left], found["uv"].reshape(-1, 2)[left], found["certainty"].reshape(-1)[left]
                w = np.where(w > CERTAINTY, w, 0) * edge[q[:, 0], q[:, 1]]
                ok = np.isfinite(uv).all(1)
                q, uv, w = q[ok], uv[ok], w[ok]
                i, j = r + q[:, 0], c + q[:, 1]
                k = w > T[2, i, j]
                T[0, i[k], j[k]] = uv[k, 0] - q[k, 1] - .5
                T[1, i[k], j[k]] = uv[k, 1] - q[k, 0] - .5
                T[2, i[k], j[k]] = w[k]
                count["done"] += 1
    T[2] = (T[2] > 0) & M
    T[0] += dx
    T[1] += dy
    T[:2] *= T[2]
    T.tofile(prefix + "-RD.raw")
    print(prefix, method, count, f"{100*T[2].sum()/M.sum():.0f}% filled, {time.perf_counter()-t:.0f} s")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]))
