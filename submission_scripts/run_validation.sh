#!/bin/bash
# Bleaching validation (local, ~10 min): tuned k, the two hindcast tests and the skill figures. Needs data/bleach_validation/ (run_impact_model.sh) and data/skill/ (run_hindcasts.sh).
# Usage: bash submission_scripts/run_validation.sh
. "$(dirname "$0")/driver_utils.sh"
for f in 07_bleaching_forecasts 08_bleaching_skill_leaveout 09_bleaching_skill_pastonly 10_fixed_effect_variants; do run_or_stop $PY 3_hindcast_validation/$f.py; done
for f in fig1_skill_overview si_skill_scores si_temporal_skill; do run $PY 5_figures_tables/$f.py; done
step "done ($FAILED steps failed)"
[ $FAILED -eq 0 ]
