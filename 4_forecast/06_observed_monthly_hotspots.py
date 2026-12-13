import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import xarray as xr
from coracle_utils import *

#Observed monthly-mean hotspots at all forecast locations, 1985-2024 (climatology, past El Ninos and year-to-year variability for 08).
#Usage (HPC, after 1_setup/05): python 4_forecast/06_observed_monthly_hotspots.py -> PIXEL_DIR/obs_hotspot_monthly_1985_2024.nc

H=[]
for y in range(1985,2025):
	with xr.open_dataset(PIXEL_DIR + "hotspot_" + str(y) + ".nc") as x:
		H.append(x.hotspot.load().groupby("time.month").mean("time").expand_dims(year=[y]))
xr.concat(H,dim="year").astype(np.float32).rename("hotspot").to_netcdf(PIXEL_DIR + "obs_hotspot_monthly_1985_2024.nc")
