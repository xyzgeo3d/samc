# Shared settings and helpers. Sourced by the numbered scripts.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ -f "${1:-}" ] || { echo "usage: bash $0 <config.env>"; exit 1; }
set -a; source "$1"; set +a
PREP=$WORK/prep; COARSE=$WORK/coarse; MATCH=$WORK/match; DSM=$WORK/dsm; BASE=$WORK/base
mkdir -p "$PREP" "$COARSE" "$MATCH" "$DSM" "$BASE"
export PYTHONPATH=$HERE/samc

die() { echo "ERROR: $1"; [ -n "${2:-}" ] && tail -5 "$2"; exit 1; }
# run a program of the Ames Stereo Pipeline environment
asp() { ( export PATH=$ASP/bin:$PATH ISISROOT=$ASP GDAL_DATA=$ASP/share/gdal PROJ_DATA=$ASP/share/proj; "$@" ); }

# link the camera files of a scene into the current folder:  link_scene <scene>
link_scene() { mkdir -p "$1"; for f in s-Band3N.tif s-Band3B.tif s-Band3N.xml s-Band3B.xml ba; do ln -sfn "$PREP/$1/$f" "$1/$f"; done; }

# project the image pair onto a surface:  project <scene> <surface.tif> <pixel m> <output prefix>
project() { local b p=(); for b in N B; do
  asp mapproject -t aster --tr "$3" --bundle-adjust-prefix "$1/ba/r" --processes 4 --threads 2 "$2" "$1/s-Band3$b.tif" "$1/s-Band3$b.xml" "$1/$4-$b.tif" > "$1/$4$b.log" 2>&1 & p+=($!); done
  for b in "${p[@]}"; do wait "$b" || die "$1 mapproject" "$1/$4N.log"; done; }

# match a projected pair:  match_pair <scene> <image prefix> <surface.tif> <output prefix> <options...>
match_pair() { local s=$1 m=$2 z=$3 o=$4; shift 4
  asp parallel_stereo -t aster --alignment-method none --bundle-adjust-prefix "$s/ba/r" --processes "$PROCESSES" --threads-multiprocess 3 --threads-singleprocess 12 "$@" \
    "$s/$m-N.tif" "$s/$m-B.tif" "$s/s-Band3N.xml" "$s/s-Band3B.xml" "$o" "$z" > "$o.log" 2>&1 || die "$s matching" "$o.log"; }

# point cloud to a 30 m grid:  grid30 <point cloud prefix> <output.tif>
grid30() { asp point2dem --t_srs "EPSG:$EPSG" --tr 30 --threads 8 "$1-PC.tif" -o "$1-g30" > "$1-g30.log" 2>&1 && cp "$1-g30-DEM.tif" "$2" || die "point2dem $1" "$1-g30.log"; }

# 200 m gap-filled grid:  grid200 <point cloud prefix> <output prefix>
grid200() { asp point2dem --t_srs "EPSG:$EPSG" --tr 200 --search-radius-factor 3 --dem-hole-fill-len 50 --threads 12 "$1-PC.tif" -o "$2" > "$2.log" 2>&1 || die "point2dem $1" "$2.log"; }

# Block matching with the settings of https://github.com/FannyBrun/ASTER_DEM_from_L1A (Brun et al., 2017)
BM="--stereo-algorithm asp_bm --cost-mode 2 --prefilter-mode 2 --prefilter-kernel-width 1.4 --corr-kernel 7 7 --corr-seed-mode 1 --corr-max-levels 3 --subpixel-mode 3 --subpixel-kernel 13 13 --filter-mode 1 --rm-half-kernel 5 5 --max-mean-diff 3 --rm-min-matches 60 --rm-threshold 3 --rm-cleanup-passes 1"
# block matching on 7.5 m images:  block_match <scene> <surface.tif> <output.tif>
block_match() { project "$1" "$2" 7.5 i; rm -rf "$1/bm"; mkdir -p "$1/bm"; match_pair "$1" i "$2" "$1/bm/r" $BM; grid30 "$1/bm/r" "$3"; rm -rf "$1/bm" "$1"/i-?.tif; }
