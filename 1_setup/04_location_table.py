import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#CoralTemp cell and Coral Reef Watch maximum monthly mean (MMM) of every forecast location: its own 0.05 deg cell, or the nearest cell with SST where that is land.
#Usage (HPC): python 1_setup/04_location_table.py -> data/pixel_map.csv (coord_id, lat, lon, MMM, ct_lat, ct_lon, ct_iy, ct_ix, part = parquet part of the forecast files)

L=pd.read_csv("data/location_regions.csv")
M=xr.open_dataset(CORACLE_DIR + "ct5km_climatology_v3.1.nc").sst_clim_mmm[0,...].load()
V,lats,lons=M.values,M.lat.values.astype(float),M.lon.values.astype(float)
iy,ix=ct_index(L.lat,L.lon)
land=np.flatnonzero(~np.isfinite(V[iy,ix]))
print(len(land),"locations in CoralTemp land cells, using the nearest cell with SST")
for i in land:
	for r in range(1,11):          #nearest cell within a growing window
		a,b=slice(max(0,iy[i]-r),iy[i]+r+1),slice(max(0,ix[i]-r),ix[i]+r+1)
		d=np.where(np.isfinite(V[a,b]),np.hypot(lats[a][:,None]-L.lat[i],lons[b][None]-L.lon[i]),np.inf)
		if np.isfinite(d).any():
			j=np.unravel_index(np.argmin(d),d.shape)
			iy[i],ix[i]=a.start+j[0],b.start+j[1]
			break
	else:
		raise ValueError("No cell with SST near location " + str(L.coord_id[i]))
pd.DataFrame({"coord_id":L.coord_id,"lat":L.lat,"lon":L.lon,"MMM":V[iy,ix],"ct_lat":lats[iy],"ct_lon":lons[ix],"ct_iy":iy,"ct_ix":ix,
	"part":(L.coord_id-1)//10000+1}).to_csv("data/pixel_map.csv",index=False)
