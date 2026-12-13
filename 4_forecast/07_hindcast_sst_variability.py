import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Year-to-year variability of the hindcast SST at the locations of one part: standard deviation of the monthly mean SST over the initialisations 1985-2023, per calendar month of
#initialisation, lead month and member (0-24), averaged over the members (compared with the observed standard deviation in 08).
#Usage (HPC): python 4_forecast/07_hindcast_sst_variability.py <part 1-8> -> PIXEL_DIR/hindcast_sst_var_part<k>.nc

part=sys.argv[1]
P=pd.read_csv("data/pixel_map.csv")
ids=np.sort(P.coord_id[P.part==int(part)].values)
S1,S2,N=[np.zeros((12,7,len(ids),NMEM)) for _ in range(3)]
for init in pd.period_range("1985-01","2023-12",freq="M"):
	x=forecast_monthly_sst(init,part,ids,NMEM)
	full=np.isfinite(x)
	x=np.where(full,x,0)
	i=init.month-1
	S1[i]+=x
	S2[i]+=x**2
	N[i]+=full
	print(init,flush=True)
with np.errstate(invalid="ignore",divide="ignore"):
	sd=np.sqrt((S2-N*(S1/N)**2)/(N-1))
xr.Dataset({"sd_member":(("init_month","lead_month","coord_id"),np.nanmean(sd,axis=-1).astype(np.float32))},
	coords={"init_month":np.arange(1,13),"lead_month":np.arange(1,8),"coord_id":ids}).to_netcdf(PIXEL_DIR + "hindcast_sst_var_part" + part + ".nc")
