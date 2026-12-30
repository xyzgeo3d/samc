#!/usr/bin/env bash
# Stage 1b. Coarse surface of each date: block matching with a 21 x 21 window and a wide search, 200 m spacing.
# STANDARD=1 also writes the "standard chain" of the paper (MGM on the coarse surface of the same date) to dsm/standard_<scene>.tif.
source "$(dirname "$0")/common.sh"; cd "$COARSE"
for s in $SCENES; do
  link_scene "$s"; P=$PREP/$s; mkdir -p "$s/bm21"
  read -r x0 y0 w h < <(grep "Search range:" "$P/st2/r.log" | tail -1 | sed 's/.*Min: (\(.*\), \(.*\)) width: \([0-9]*\) height: \([0-9]*\).*/\1 \2 \3 \4/')
  [ -n "${h:-}" ] || die "$s: search range not found in $P/st2/r.log"
  cx=$((x0+w/2)); cy=$((y0+h/2))
  # run from prep/: ASP compares the surface path with the one stored in the projected images
  ( cd "$PREP"; match_pair "$s" m "$s/first-DEM.tif" "$COARSE/$s/bm21/r" --stereo-algorithm asp_bm --corr-kernel 21 21 --subpixel-mode 1 --corr-seed-mode 0 --corr-search $((cx-14)) $((cy-34)) $((cx+14)) $((cy+34)) ) || exit 1
  grid200 "$s/bm21/r" "$s/coarse"; rm -rf "$s/bm21"
  project "$s" "$s/coarse-DEM.tif" 15 m      # also used by clouds.py
  if [ "${STANDARD:-0}" = 1 ]; then mkdir -p "$s/std"; match_pair "$s" m "$s/coarse-DEM.tif" "$s/std/r" --stereo-algorithm asp_mgm --subpixel-mode 9; grid30 "$s/std/r" "$DSM/standard_$s.tif"; rm -rf "$s/std"; fi
  echo "$s coarse surface ready"
done
