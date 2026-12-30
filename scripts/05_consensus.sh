#!/usr/bin/env bash
# Stage 3. Position correction, cloud mask and family-wise median -> samc_dsm.tif
source "$(dirname "$0")/common.sh"
$PY "$HERE/samc/clouds.py" || die "clouds"
$PY "$HERE/samc/consensus.py" || die "consensus"
