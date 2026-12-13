#!/bin/bash
# Add a forecast initialisation: forecast and counterfactual DHW and bleaching, observed 2026, and all figures and tables of the paper and the press material.
# Before: download the daily CoralTemp hotspots up to the latest day (NOAA STAR) into config.CORALTEMP_DAILY_DIR, set LATEST_INIT in utils/config.py, and update the code on the HPC.
# Usage (local): nohup bash submission_scripts/run_new_init.sh <init YYYY-MM> [--local] > new_init.log 2>&1 &
#   --local: only the figures and tables, from the outputs already in data/
INIT=$1
[ -z "$INIT" ] && { echo "Usage: run_new_init.sh <init YYYY-MM> [--local]"; exit 1; }
. "$(dirname "$0")/driver_utils.sh"
if [ "$2" != "--local" ]; then
	X=$(job hotspots 00:40:00 2 - 1_setup/07_recent_hotspots.py)
	F=""; O=""
	for k in 1 2 3 4 5 6 7 8; do
		F="$F $(job dhw$k 00:20:00 8 $X 4_forecast/01_forecast_dhw.py $INIT $k)"
		O="$O $(job obs$k 00:20:00 8 $X 3_hindcast_validation/01_observed_dhw.py $k)"
	done
	C=$(job counts 00:20:00 2 - 3_hindcast_validation/02_dhw_member_counts.py ${INIT:0:4})
	wait_ok "$X $F $O $C $(job products 00:40:00 8 "$F" 4_forecast/02_forecast_products.py $INIT) $(job obsdhw 00:20:00 2 "$O" 4_forecast/03_observed_2026_dhw.py) \
$(job obs2026 00:30:00 8 $X 4_forecast/04_observed_2026_counterfactual.py) $(job extent 00:20:00 4 "$C $O" 3_hindcast_validation/12_global_extent_series.py)"
	fetch pixel_metrics_${INIT}_dGMT2025_coraltemp_$SPEC.csv region_timeseries_pixels_${INIT}_dGMT2025_coraltemp_$SPEC.csv obs_dhw_2026.parquet obs_cf_2026_$SPEC.csv data
	fetch skill/global_extent_by_init.csv data/skill
fi
for f in fig2_forecast_time_series fig3_forecast_maps fig4_attribution table_forecast_exposure table_forecast_risk table_fafr; do run $PY 5_figures_tables/$f.py $INIT; done
for f in fig1_skill_overview si_past_elnino si_wio_diagnostics table_provinces table_data_sources; do run $PY 5_figures_tables/$f.py; done
run_or_stop $PY press/press_data.py $INIT
for f in plot_press_figures plot_heat_stress country_risk_table; do run $PY press/$f.py $INIT; done
step "done ($FAILED steps failed)"
[ $FAILED -eq 0 ]
