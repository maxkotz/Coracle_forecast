import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Daily CoralTemp hotspots at all forecast locations from the daily files downloaded from NOAA STAR (from November 2025, and months missing in the archive), one small file per day.
#They give the observed heat accumulated in the 84 days before a forecast starts and the observed DHW of 2026. Run before every new forecast; days already extracted are skipped.
#Usage (HPC): python 1_setup/07_recent_hotspots.py -> PIXEL_DIR/obs_hotspot/hs_pixels_<YYYYMMDD>.nc

P=pd.read_csv("data/pixel_map.csv")
iy,ix=ct_index(P.ct_lat.values,P.ct_lon.values)
os.makedirs(os.path.dirname(day_file(pd.Timestamp("2026-01-01"))),exist_ok=True)
for f in sorted(glob.glob(CORALTEMP_DAILY_DIR + "ct5km_hs_v3.1_*.nc")):
	out=day_file(pd.Timestamp(f[-11:-3]))
	if os.path.exists(out):
		continue
	with xr.open_dataset(f) as x:
		xr.DataArray(x.hotspot.isel(time=0).values[iy,ix].astype(np.float32),dims="Site_ID",coords={"Site_ID":P.coord_id.values},name="hotspot").to_netcdf(out)
print("Observed to",last_observed_day().date())
