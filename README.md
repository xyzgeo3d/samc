# SAMC: Self-Anchored Multi-matcher Consensus

SAMC makes a 30 m digital surface model (DSM) from three ASTER stereo pairs of the same place taken on different dates. It runs ten existing matchers under identical conditions and merges their results.

![Animated SAMC workflow](docs/workflow.gif)

For a version that can be rotated, download [docs/workflow.html](docs/workflow.html) and open it in a browser (no internet connection needed).

1. **Common base surface.** A coarse surface is made from each date, refined with block matching, and the median of the three dates is taken. The images are projected onto this surface before matching, so no external elevation model is needed for the terrain shape.
2. **Ten matchers.** Each pair is matched with four families of methods:

   | Family | Methods |
   |---|---|
   | Local | BM, MSMW |
   | Semi-global | SGM, MGM, SGBM |
   | Optical flow | DIS |
   | Learned | RAFT, DMap with LoopMap, Pi4 and VGGT-Omega features |

3. **Consensus.** In each cell the median is taken over the three dates, then within each family, then over the four families. This step has no parameter to tune.

GLO-30 is used only to position each surface (three numbers per surface: east, north, height).

## What to expect

| | Sierra Nevada, 210 lidar plots (NMAD) | Kayseri (RMSE) |
|---|---|---|
| Standard ASTER chain | 8.6 m | 5.9 m |
| **SAMC** | **5.6 m** | **2.9 m** |
| GLO-30 | 3.9 m | 0.9 m |

The two columns use different measures and should not be compared with each other. Much of the error of the standard chain in Kayseri comes from a single place; without it, the values are 3.8 m for the standard chain and 3.0 m for SAMC.

GLO-30 is more accurate. SAMC is meant for dates that GLO-30 does not cover. Most of the gain comes from the common base surface; the gain over the best single matchers is only 0.13–0.16 m. If time is short, DIS alone on the common base surface is a fast alternative.

## Requirements

- Linux (tested on Ubuntu 24.04 under WSL 2), 32 GB of memory, an NVIDIA graphics card with 16 GB, about 100 GB of free disk space.
- [Ames Stereo Pipeline](https://github.com/NeoGeographyToolkit/StereoPipeline) 3.8.0 (includes the MSMW plugin).
- A Python environment with `requirements.txt`, and one with `requirements-gpu.txt` and DMap 0.1.0. They can be the same environment.
- Network weights, downloaded from their own sources under their own licences. They are **not** included here:
  - RAFT: torchvision `raft_large`, weights `C_T_SKHT_V2`;
  - DMap: one folder with `dmap_loopmap.pt`, `dmap_pi4.pt`, `dmap_vggt_omega.pt`, `romaomega.pth`, `loopmap.safetensors`, `model.safetensors` (Pi4) and `vggt_omega_1b_512.pt`.
- Three ASTER L1A scenes (`.hdf`) from the NASA LP DAAC.

## Use

```bash
cp config/example.env config/my_area.env     # edit scenes, UTM zone, grid and paths
bash run_all.sh config/my_area.env
```

The result is `$WORK/samc_dsm.tif` (30 m, heights above the WGS 84 ellipsoid). The steps can also be run one by one:

| Script | Output |
|---|---|
| `scripts/01_prepare.sh` | images, cameras and first surface of each date |
| `scripts/02_coarse.sh` | 200 m coarse surface of each date (`STANDARD=1` also writes the standard chain) |
| `scripts/03_base.sh` | common base surface, `base/base_<scene>.tif` |
| `scripts/04_match.sh` | thirty surfaces, `dsm/<method>_<scene>.tif`; a subset can be given: `04_match.sh my_area.env "dis bm"` |
| `scripts/05_consensus.sh` | cloud masks, one surface per method, and `samc_dsm.tif` |

Matching takes about 37 minutes per scene on an Intel Core Ultra 9 285K with an NVIDIA RTX 5080. `consensus.py --allow-missing` merges the surfaces that exist, for example when no graphics card is available; this is not the configuration tested in the paper.

ASTER scenes of the paper: Sierra Nevada `00410012024175650`, `00408282024180734`, `00409072023182213`; Kayseri `00407242026065253`, `00408182025072516`, `00407242024074241`.

## Limits

- Tested in two mountain regions only. Lakes are not treated separately and contain large errors.
- The evaluation scripts are not included; this repository contains the production method.

## Credits

The block matching settings follow [ASTER_DEM_from_L1A](https://github.com/FannyBrun/ASTER_DEM_from_L1A) (Brun et al., 2017). Please also cite the matchers you use: SGM (Hirschmüller, 2008), MGM (Facciolo et al., 2015), MSMW (Buades and Facciolo, 2015), DIS (Kroeger et al., 2016), RAFT (Teed and Deng, 2020), DMap (Jiang et al., 2026), and the Ames Stereo Pipeline (Beyer et al., 2018).

`docs/workflow.html` includes [three.js](https://github.com/mrdoob/three.js) (MIT licence). ASTER images: NASA/METI/AIST/Japan Space Systems and the U.S./Japan ASTER Science Team.

Claude (Anthropic) was used to develop this software.

## Licence

MIT, see `LICENSE`. This covers the code in this repository only, not the external programs, networks and weights.
