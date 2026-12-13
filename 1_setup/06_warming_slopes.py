import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Local warming per degree of global warming: for every location and day of the year the regression slope of the daily hotspot on the smoothed global temperature, 1985-2024, and
#100 block-bootstrap samples of it (blocks of 2 years, hotspots and global temperature resampled together). The seed is the same for every part, so all locations use the same
#resampled years. Locations with missing hotspots are dropped (73,064 of 74,338 remain).
#Usage (HPC): python 1_setup/06_warming_slopes.py <part 1-8> -> PIXEL_DIR/slopes_central_part<k>.nc, slopes_boot_N100_seed0_part<k>.nc

part=int(sys.argv[1])
N,W=100,2
def regression_slope(x,Y):
	"""Least-squares slope of every column of Y on x."""
	return np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),Y,rcond=None)[0][1]
def resample_years(n):
	"""Years of one block-bootstrap sample."""
	return np.concatenate([np.arange(s,s+W) for s in np.random.randint(0,n-W+1,size=int(np.ceil(n/W)))])[:n]

P=pd.read_csv("data/pixel_map.csv")
ids=P.coord_id.values[P.part==part]
H=xr.concat([xr.open_dataarray(PIXEL_DIR + "hotspot_" + str(y) + ".nc").sel(coord_id=ids) for y in range(1985,2025)],dim="time")
ok=~H.isnull().any("time")
print("Part",part,":",len(ids),"locations,",int((~ok).sum()),"dropped for missing hotspots")
H=H.sel(coord_id=ok)
H=H.assign_coords(year=H.time.dt.year,dayofyear=H.time.dt.dayofyear)
H=H.groupby("year").map(lambda x:x.groupby("dayofyear").first())
H=H.sel(dayofyear=slice(1,365)).transpose("year","dayofyear","coord_id").stack(z=("dayofyear","coord_id"))          #day 366 uses the slope of day 365
G=load_GMT()
G=smooth_GMT(G[G.year<=2024])
G=G[G.year.isin(H.year)].values
Y=H.values
central=xr.DataArray(regression_slope(G,Y).astype(np.float32),dims="z",coords={"z":H.z})
np.random.seed(0)
samples=np.empty((N,Y.shape[1]),dtype=np.float32)
for n in range(N):
	i=resample_years(len(G))
	samples[n]=regression_slope(G[i],Y[i])
boot=xr.DataArray(samples,dims=("sample","z"),coords={"sample":np.arange(N),"z":H.z}).unstack("z").transpose("sample","dayofyear","coord_id").rename("slope")
central=central.unstack("z").rename("slope")
print("Median slope",float(central.median()),", median bootstrap SD",float(boot.std("sample").median()))
central.to_netcdf(PIXEL_DIR + "slopes_central_part" + str(part) + ".nc")
boot.to_netcdf(PIXEL_DIR + "slopes_boot_N100_seed0_part" + str(part) + ".nc")
