#!/bin/bash
# Hindcast DHW on the HPC, for both hindcast tests: member counts, DHW skill and tuned k. Depends on the DHW forecasts only, not on the impact models.
# Usage (local): nohup bash submission_scripts/run_hindcasts.sh > hindcasts.log 2>&1 &
. "$(dirname "$0")/driver_utils.sh"
counts(){ local ids="" y; for y in $(seq 1985 $2); do ids="$ids $(job counts$y 00:15:00 2 - 3_hindcast_validation/02_dhw_member_counts.py $y fit=$1)"; done; echo $ids; }
M=$(counts main 2026); L=$(counts l5yo 2025); E=""
for f in $(seq 2015 2024); do E="$E $(counts $f 2026)"; done
A="$M $L $E $(job dhwk 00:30:00 8 "$M" 3_hindcast_validation/03_dhw_tuned_k.py)"
A="$A $(job leaveout 01:00:00 8 "$L" 3_hindcast_validation/04_dhw_skill.py leaveout) $(job pastonly 00:30:00 8 "$E" 3_hindcast_validation/04_dhw_skill.py pastonly)"
A="$A $(job extent 00:20:00 4 "$M" 3_hindcast_validation/12_global_extent_series.py)"
wait_ok "$A"
fetch "skill/dhw4/*.csv" data/skill/dhw4
fetch skill/global_extent_by_init.csv data/skill
scp -q "$HPC:$HPC_REPO/model_outputs/dhw_k_regional_allyears.csv" model_outputs/
step done
