import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
from coracle_utils import *

#Forecast DHW with and without current warming at the locations of one part. Daily hotspots = forecast SST - MMM, preceded by the observed hotspots of the 84 days before the
#initialisation; counterfactual = hotspot - slope(location, day of year) x current warming (observed and forecast days), in 1000 realisations that each pair one ensemble member with
#one bootstrap sample of the slopes. Output: monthly maximum DHW per member (DHW_fact) and realisation (DHW_cf) for the 7 complete forecast months.
#Usage (HPC): python 4_forecast/01_forecast_dhw.py <init YYYY-MM> <part 1-8> -> OUT_DIR/DHW_pixels<part>_<tag>.nc

init,part=sys.argv[1],sys.argv[2]
slopes=load_slopes(part).transpose("sample","dayofyear","Site_ID")
ids=slopes.Site_ID.values
slopes=slopes.values
dGMT=warming()
MMM=pd.read_csv("data/pixel_map.csv").set_index("coord_id").MMM.loc[ids].values

def member_array(F,third,col):
	"""Long table of the forecasts -> (member, third, location)."""
	A=np.full((len(members),len(np.unique(F[third])),len(ids)),np.nan,dtype=np.float32)
	A[np.searchsorted(members,F.member.values),np.searchsorted(np.unique(F[third]),F[third].values),np.searchsorted(ids,F.coord_id.values)]=F[col].values
	return A
def read(variable,columns):
	return ds.dataset(FORECAST_DIR + variable + "/initialization=" + init).to_table(columns=["coord_id","member"]+columns,filter=ds.field("coord_id").isin(ids)).to_pandas()
sst=read("sst",["lead","date","sst"])
members=np.sort(sst.member.unique())
fdates=pd.DatetimeIndex(np.sort(sst.date.unique()))
hotspot=member_array(sst,"lead","sst")-MMM
del sst
pdates=pd.date_range(fdates[0]-pd.Timedelta(days=84),fdates[0]-pd.Timedelta(days=1),freq="D")
hotspot=np.concatenate((np.broadcast_to(load_days(pdates,ids),(len(members),84,len(ids))),hotspot),axis=1)
dates=pdates.append(fdates)
months=dates.to_period("M")
umonths=complete_months(fdates)
doy=np.minimum(dates.dayofyear.values,365)          #day 366: slope of day 365
print(init,"part",part,":",len(members),"members,",len(fdates),"days,",len(ids),"locations; current warming",round(dGMT,3),"degC",flush=True)

fact=monthly_dhw(hotspot,months,umonths,np.float32)
member_idx,sample_idx=realisation_map(len(members),len(slopes))
cf=np.full((N_REAL,)+fact.shape[1:],np.nan,dtype=np.float32)
for s in np.unique(sample_idx):
	r=np.flatnonzero(sample_idx==s)
	cf[r]=monthly_dhw(hotspot[member_idx[r]]-slopes[s,doy-1]*dGMT,months,umonths,np.float32)

#Check against the DHW provided with the forecasts
ref=member_array(read("dhw",["lead_month","dhw"]),"lead_month","dhw")
print("Largest difference from the provided DHW per lead month:",np.nanmax(np.abs(fact-ref),axis=(0,2)).round(3))
xr.Dataset({"DHW_fact":(("member","lead_month","Site_ID"),fact),"DHW_cf":(("real","lead_month","Site_ID"),cf)},
	coords={"member":members,"member_idx":("real",member_idx),"sample_idx":("real",sample_idx),"lead_month":np.arange(1,len(umonths)+1),"Site_ID":ids,
		"month":("lead_month",umonths.to_timestamp())},attrs={"initialization":init,"dGMT":dGMT}).to_netcdf(OUT_DIR + "DHW_pixels" + part + "_" + forecast_tag(init) + ".nc")
