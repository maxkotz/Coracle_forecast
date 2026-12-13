import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import glob
import numpy as np
import pandas as pd
import xarray as xr
from config import ERA5_DIR

#Annual global mean temperature (degC, cos(latitude) weighted) 1940-2025 from daily ERA5 near-surface air temperature.
#Usage (HPC): python 1_setup/01_era5_global_temperature.py -> data/era5_global_temperature.csv

rows=[]
for year in range(1940,2026):
	gmt=[]
	for f in sorted(glob.glob(ERA5_DIR + "tas_" + str(year) + "*.nc")):
		with xr.open_dataset(f) as x:
			tas=x.tas-273.15
			gmt.append(tas.weighted(np.cos(np.deg2rad(tas.lat))).mean(("lon","lat")).load())
	assert len(gmt)==12,"incomplete year " + str(year)
	rows.append(dict(year=year,GMT=float(xr.concat(gmt,dim="time",coords="minimal",compat="override").mean())))
	print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv("data/era5_global_temperature.csv",index=False)
