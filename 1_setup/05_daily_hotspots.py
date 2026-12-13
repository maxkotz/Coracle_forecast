import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Daily CoralTemp hotspots (SST - MMM) at all forecast locations for one year of the archive (1985 to October 2025; later days: 07).
#Usage (HPC): python 1_setup/05_daily_hotspots.py <year> -> PIXEL_DIR/hotspot_<year>.nc (time, coord_id)

year=sys.argv[1]
P=pd.read_csv("data/pixel_map.csv")
out,times=[],[]
for m in range(1,13):
	f=HOTSPOT_OBS_DIR + "hotspot_" + year + str(m).zfill(2) + ".nc"
	if not os.path.exists(f):
		print("No archive file for " + year + "-" + str(m).zfill(2) + ", skipped")
		continue
	with xr.open_dataset(f) as x:
		for k in range(x.sizes["time"]):          #whole daily fields: selecting points from the compressed files is very slow
			out.append(x.hotspot.isel(time=k).values[P.ct_iy.values,P.ct_ix.values].astype(np.float32))
			times.append(pd.Timestamp(x.time.values[k]).floor("D"))
h=xr.DataArray(np.stack(out),dims=("time","coord_id"),coords={"time":times,"coord_id":P.coord_id.values},name="hotspot")
print(year,len(times),"days; locations with any NaN:",int(h.isnull().any("time").sum()))
os.makedirs(PIXEL_DIR,exist_ok=True)
h.to_netcdf(PIXEL_DIR + "hotspot_" + year + ".nc")
