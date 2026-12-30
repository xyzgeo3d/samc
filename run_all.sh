#!/usr/bin/env bash
# Complete SAMC chain:  bash run_all.sh config/my_area.env
D=$(cd "$(dirname "$0")" && pwd)
for k in 01_prepare 02_coarse 03_base 04_match 05_consensus; do echo "== $k"; bash "$D/scripts/$k.sh" "$1" || exit 1; done
