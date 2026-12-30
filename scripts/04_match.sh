#!/usr/bin/env bash
# Stage 2. The three pairs are projected onto the common base surface and matched with ten methods -> dsm/<method>_<scene>.tif
# A subset can be given:  bash scripts/04_match.sh config.env "dis bm"
source "$(dirname "$0")/common.sh"; cd "$MATCH"
METHODS=${2:-"bm sgm mgm sgbm msmw dis raft loopmap pi4 vggt"}
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4

info() { asp gdalinfo -json "$1" 2>/dev/null | python3 -c "import json,sys; d=json.load(sys.stdin); g=d['geoTransform']; print(*d['size'],g[0],g[3],g[1])"; }

prepare() { local s=$1; link_scene "$s"; cp "$BASE/base_$s.tif" "$s/base.tif" || die "$s: run 03_base.sh first"
  project "$s" "$s/base.tif" 15 m; rm -rf "$s/pp"; mkdir -p "$s/pp"
  asp stereo_pprc -t aster --alignment-method none --bundle-adjust-prefix "$s/ba/r" --threads 4 "$s/m-N.tif" "$s/m-B.tif" "$s/s-Band3N.xml" "$s/s-Band3B.xml" "$s/pp/r" "$s/base.tif" > "$s/pprc.log" 2>&1 || die "$s stereo_pprc" "$s/pprc.log"; }

# SGM and MGM of the Ames Stereo Pipeline
semiglobal() { local s=$1 y=$2 d=$1/$2; rm -rf "$d"; mkdir -p "$d"; match_pair "$s" m "$s/base.tif" "$d/r" --stereo-algorithm "asp_$y" --subpixel-mode 9; grid30 "$d/r" "$DSM/${y}_$s.tif"; rm -rf "$d"; }

# Matchers outside ASP: the pair is written as raw files, the Python program returns the shifts, and ASP filters them and computes heights
external() { local s=$1 y=$2 d=$1/$2 w h x y0 p w2 h2 x2 y2 p2 dx dy prog S; rm -rf "$d"; mkdir -p "$d"
  read -r w h x y0 p < <(info "$s/pp/r-L.tif"); read -r w2 h2 x2 y2 p2 < <(info "$s/pp/r-R.tif")
  read -r dx dy < <(python3 -c "print(round(($x-$x2)/$p), round(($y2-$y0)/$p))")      # corner offset of the two images
  asp gdal_translate -q -ot Float32 -of ENVI "$s/pp/r-L.tif" "$d/x-L.raw" 2>/dev/null
  asp gdal_translate -q -ot Float32 -of ENVI "$s/pp/r-lMask.tif" "$d/x-M.raw" 2>/dev/null
  asp gdal_translate -q -ot Float32 -of ENVI -a_nodata none -srcwin "$dx" "$dy" "$w" "$h" "$s/pp/r-R.tif" "$d/x-R.raw" 2>/dev/null
  case $y in loopmap|pi4|vggt) prog=match_dmap.py;; *) prog=match_flow.py;; esac
  "$PY_GPU" "$HERE/samc/$prog" "$y" "$d/x" "$w" "$h" "$dx" "$dy" > "$d.log" 2>&1 || die "$s $y" "$d.log"
  printf 'ENVI\nsamples = %s\nlines = %s\nbands = 3\nheader offset = 0\nfile type = ENVI Standard\ndata type = 4\ninterleave = bsq\nbyte order = 0\n' "$w" "$h" > "$d/x-RD.hdr"
  for f in L R lMask rMask L_sub R_sub D_sub lMask_sub rMask_sub; do [ -f "$s/pp/r-$f.tif" ] && cp "$s/pp/r-$f.tif" "$d/"; done
  cp "$s"/pp/*.txt "$s"/pp/*.exr "$s"/pp/r-*stats.tif "$d/" 2>/dev/null; rm -f "$d/r-stereo-status.txt" "$d"/r-log*
  asp gdal_translate -q -co TILED=YES -co INTERLEAVE=PIXEL "$d/x-RD.raw" "$d/r-RD.tif"
  S="-t aster --alignment-method none --bundle-adjust-prefix $s/ba/r --threads 4"; local T="$s/m-N.tif $s/m-B.tif $s/s-Band3N.xml $s/s-Band3B.xml $d/r $s/base.tif"
  asp stereo_fltr $S --stereo-algorithm asp_mgm --subpixel-mode 9 $T > "$d/fltr.log" 2>&1 || die "$s $y filter" "$d/fltr.log"
  asp stereo_tri $S $T > "$d/tri.log" 2>&1 || die "$s $y triangulation" "$d/tri.log"
  grid30 "$d/r" "$DSM/${y}_$s.tif"; rm -rf "$d"; }

for s in $SCENES; do prepare "$s"
  for y in $METHODS; do t0=$(date +%s)
    case $y in
      bm) block_match "$s" "$s/base.tif" "$DSM/bm_$s.tif";;
      sgm|mgm) semiglobal "$s" "$y";;
      sgbm|msmw|dis|raft|loopmap|pi4|vggt) external "$s" "$y";;
      *) die "unknown method $y";;
    esac; echo "$s $y done in $(( $(date +%s)-t0 )) s"
  done
done
