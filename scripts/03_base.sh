#!/usr/bin/env bash
# Stage 1c. Common base surface Z0: 7 x 7 block matching on the coarse surface of each date, then the median of the three dates.
source "$(dirname "$0")/common.sh"; cd "$COARSE"
for s in $SCENES; do block_match "$s" "$s/coarse-DEM.tif" "$DSM/first_$s.tif"; echo "$s first surface ready"; done
$PY "$HERE/samc/common_base.py" || die "common base"
