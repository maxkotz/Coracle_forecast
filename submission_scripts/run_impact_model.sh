#!/bin/bash
# Everything that depends on the bleaching data and the impact models (after an update of either). DHW forecasts and their validation are not affected.
# Usage (local): nohup bash submission_scripts/run_impact_model.sh [update] > impact_model.log 2>&1 &
#   update: take a new version of the bleaching panel from the Coracle repository (2_impact_models/01_impact_models.R)
. "$(dirname "$0")/driver_utils.sh"
INITS=$($PY -c "import sys; sys.path.insert(0,'utils'); from config import NINO_INITS; print(' '.join(NINO_INITS))")
M=model_outputs/$SPEC

# 1 impact models (local)
run_or_stop Rscript 2_impact_models/01_impact_models.R $1
run_or_stop Rscript 2_impact_models/02_past_only_models.R
push_hpc data/benchmark_bleaching_panel_v2.csv data
push_hpc $M/params.csv $M/vcov_*.csv $M/fixed_effects.csv.gz $M/ecoregion_region.csv $M

# 2 observed and forecast DHW at the validation surveys (HPC)
V=$(job surveys 01:00:00 8 - 3_hindcast_validation/05_validation_surveys.py)
A=$V
for f in main l5yo $(seq 2015 2023); do A="$A $(job survey_$f 01:00:00 8 $V 3_hindcast_validation/06_survey_forecast_dhw.py fit=$f)"; done
wait_ok "$A"
B=bleach_validation
fetch $B/surveys_v2.csv $B/survey_forecast_dhw_v2.parquet $B/survey_dhw_allyears.npz data/$B
fetch $B/l5yo/survey_forecast_dhw_v2.parquet data/$B/l5yo
fetch "$B/expanding/survey_forecast_dhw_fit_2002-*.parquet" data/$B/expanding

# 3 tuned k and bleaching validation (local)
run_or_stop bash submission_scripts/run_validation.sh

# 4 forecast products of every initialisation, past El Ninos and observed 2026 with the new models and k (HPC)
for d in "" t30/; do push_hpc $M/${d}bleaching_agreement_k_regional_allyears.csv $M/$d; done
A=""
for i in $INITS; do A="$A $(job products$i 00:40:00 8 - 4_forecast/02_forecast_products.py $i)"; done
A="$A $(job event2015 00:30:00 8 - 3_hindcast_validation/11_past_elnino_series.py 2015) $(job event2023 00:30:00 8 - 3_hindcast_validation/11_past_elnino_series.py 2023)"
A="$A $(job obs2026 00:30:00 8 - 4_forecast/04_observed_2026_counterfactual.py) $(job season 00:30:00 8 - 4_forecast/05_observed_2026_season.py)"
wait_ok "$A"
for i in $INITS; do fetch pixel_metrics_${i}_dGMT2025_coraltemp_$SPEC.csv region_timeseries_pixels_${i}_dGMT2025_coraltemp_$SPEC.csv data; done
fetch hindcast_event_2015_$SPEC.csv hindcast_event_2023_$SPEC.csv obs_cf_2026_$SPEC.csv obs_likelihood_2026_Caribbean.csv obs_season_2026_Caribbean.csv data

# 5 figures and tables (local)
run bash submission_scripts/run_new_init.sh ${INITS##* } --local
step "done ($FAILED steps failed)"
[ $FAILED -eq 0 ]
