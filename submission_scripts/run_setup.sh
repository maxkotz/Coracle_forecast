#!/bin/bash
# One-off preparation on the HPC: global warming level, location table, daily hotspots 1985-2025, warming slopes, observed DHW of all reef locations, and the inputs of the Western Indian
# Ocean diagnostics (SI).
# Usage (local): bash submission_scripts/run_setup.sh
. "$(dirname "$0")/driver_utils.sh"
G=$(job gmt 12:00:00 10 - 1_setup/01_era5_global_temperature.py)
W=$(job warming 00:10:00 1 $G 1_setup/02_current_warming.py)
T=$(job table 00:30:00 8 - 1_setup/04_location_table.py)
H=""; for y in $(seq 1985 2025); do H="$H $(job hs$y 00:30:00 2 $T 1_setup/05_daily_hotspots.py $y)"; done
R=$(job recent 00:40:00 2 $T 1_setup/07_recent_hotspots.py)
A="$G $W $T $H $R"
for k in 1 2 3 4 5 6 7 8; do
	S=$(job slopes$k 02:00:00 8 "$G $H" 1_setup/06_warming_slopes.py $k)
	A="$A $S $(job obs$k 00:20:00 8 "$S $R" 3_hindcast_validation/01_observed_dhw.py $k) $(job sstvar$k 01:15:00 1 $S 4_forecast/07_hindcast_sst_variability.py $k)"
done
A="$A $(job hsmonth 00:30:00 4 "$H" 4_forecast/06_observed_monthly_hotspots.py)"
wait_ok "$A"
step done
