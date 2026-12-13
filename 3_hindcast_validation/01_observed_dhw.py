import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Observed CoralTemp DHW (monthly maximum of the daily DHW, complete months) since 1985 at the locations of one part, from the archive (1_setup/05) and the recent days (07).
#Usage (HPC): python 3_hindcast_validation/01_observed_dhw.py <part 1-8> -> PIXEL_DIR/obs_dhw_monthly_part<k>.nc

part=sys.argv[1]
ids=xr.open_dataarray(PIXEL_DIR + "slopes_central_part" + part + ".nc").coord_id.values
H=[xr.open_dataarray(PIXEL_DIR + "hotspot_" + str(y) + ".nc").load().sel(coord_id=ids) for y in range(1985,2026)]
for f in sorted(glob.glob(PIXEL_DIR + "obs_hotspot/hs_pixels_*.nc")):
	H.append(xr.open_dataarray(f).load().sel(Site_ID=ids).rename(Site_ID="coord_id").expand_dims(time=[pd.Timestamp(f[-11:-3])]))
H=xr.concat(H,dim="time").sortby("time")
H=H.sel(time=~H.get_index("time").duplicated())
dates=pd.date_range(H.time.values[0],H.time.values[-1],freq="D")
H=H.reindex(time=dates)
print("Part",part,":",len(ids),"locations,",len(dates),"days to",dates[-1].date(),", missing days:",int(H.isnull().all("coord_id").sum()))
months=dates.to_period("M")
umonths=complete_months(dates)
obs=monthly_dhw(np.nan_to_num(H.values.astype(np.float64)),months,umonths)
xr.Dataset({"obs":(("month","coord_id"),obs.astype(np.float32))},coords={"month":umonths.to_timestamp(),"coord_id":ids}).to_netcdf(PIXEL_DIR + "obs_dhw_monthly_part" + part + ".nc")
