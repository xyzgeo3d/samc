#!/usr/bin/env bash
# Stage 1a. ASTER L1A -> images and cameras; relative orientation of the two cameras; first 200 m surface of each date.
# No external elevation data and no ground points are used.
source "$(dirname "$0")/common.sh"; cd "$PREP"
for s in $SCENES; do
  f=L1A_$s; [ -f "${!f}" ] || die "$f not found: ${!f}"; mkdir -p "$s/ba"
  I="$s/s-Band3N.tif $s/s-Band3B.tif"; C="$s/s-Band3N.xml $s/s-Band3B.xml"
  asp aster2asp "${!f}" -o "$s/s" > "$s/aster2asp.log" 2>&1 || die "$s aster2asp" "$s/aster2asp.log"
  asp parallel_stereo -t aster --stereo-algorithm asp_mgm --subpixel-mode 9 --processes "$PROCESSES" --threads-multiprocess 3 --threads-singleprocess 12 $I $C "$s/st1/r" > "$s/st1.log" 2>&1 || die "$s first matching" "$s/st1.log"
  asp bundle_adjust -t aster $I $C --camera-weight 0 --tri-weight 0.1 --ip-per-image 20000 --threads 6 -o "$s/ba/r" > "$s/ba.log" 2>&1 || die "$s bundle_adjust" "$s/ba.log"
  asp parallel_stereo -t aster --bundle-adjust-prefix "$s/ba/r" --prev-run-prefix "$s/st1/r" --processes "$PROCESSES" --threads-multiprocess 2 --threads-singleprocess 6 $I $C "$s/st1b/r" > "$s/st1b.log" 2>&1 || die "$s triangulation" "$s/st1b.log"
  grid200 "$s/st1b/r" "$s/first"
  project "$s" "$s/first-DEM.tif" 15 m
  # this run is only used for the search range it finds, which gives the corner offset of the projected pair (02_coarse.sh)
  mkdir -p "$s/st2"; match_pair "$s" m "$s/first-DEM.tif" "$s/st2/r" --stereo-algorithm asp_mgm --subpixel-mode 9
  rm -rf "$s/st1" "$s/st1b"; find "$s/st2" -name '*.tif' -delete; echo "$s prepared"
done
