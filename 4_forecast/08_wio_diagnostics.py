import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Why much of the Western Indian Ocean is at risk even without current warming: counterfactual hotspot = climatological hotspot + forecast anomaly - attribution shift, per forecast
#province and lead month (unweighted means over the forecast locations).
# monthly.csv  shift (slope x current warming), clim (observed monthly hotspot 1985-2024), fc_anom (forecast minus clim, per member), event_anom (observed anomalies in the same
#              calendar months of the El Ninos 1997/98, 2009/10, 2015/16, 2023/24)
# pixels.csv   shift per location
# sd.csv       year-to-year standard deviation of monthly SST, observed and hindcast (07), and their ratio: medians over locations by month of initialisation and lead
#Usage (HPC, after 06 and 07): python 4_forecast/08_wio_diagnostics.py [init, default 2026-10 = the published figure] -> OUT_DIR/wio_diagnostics/

init=pd.Period(sys.argv[1] if len(sys.argv)>1 else "2026-10","M")
OUT=OUT_DIR + "wio_diagnostics/"
os.makedirs(OUT,exist_ok=True)
slopes=xr.concat([xr.open_dataset(PIXEL_DIR + "slopes_central_part" + str(k) + ".nc").slope for k in range(1,9)],dim="coord_id")
ids=np.sort(slopes.coord_id.values)
region=location_regions().loc[ids].values
keep=forecast_cells(ids,region)
ids,region=ids[keep],region[keep]
targets=[init+l for l in range(7)]
im=np.array([t.month-1 for t in targets])
O=xr.open_dataarray(PIXEL_DIR + "obs_hotspot_monthly_1985_2024.nc").sel(coord_id=ids).load()
clim=O.mean("year").values
doy_month=pd.date_range("2027-01-01","2027-12-31").month.values
slopes=slopes.sel(coord_id=ids).transpose("dayofyear","coord_id").values
shift=np.stack([slopes[doy_month==m].mean(0) for m in range(1,13)])*warming()
fc=np.full((7,len(ids),51),np.nan)
for part in range(1,9):
	x=forecast_monthly_sst(init,part,ids,51)
	fc=np.where(np.isfinite(x),x,fc)
MMM=pd.read_csv("data/pixel_map.csv").set_index("coord_id").MMM.loc[ids].values
anomaly=fc-MMM[None,:,None]-clim[im][:,:,None]
events={str(y) + "/" + str(y+1)[2:]:np.stack([O.sel(year=y + (init.month-1+l)//12,month=i+1).values-clim[i] for l,i in enumerate(im)]) for y in (1997,2009,2015,2023)}

provinces=sorted(np.unique(region))
rows=[]
for r in provinces:
	m=region==r
	for l,i in enumerate(im):
		base=dict(region=r,lead_month=l+1,target=str(targets[l]))
		rows+=[dict(base,quantity="shift",value=np.nanmean(shift[i][m])),dict(base,quantity="clim",value=np.nanmean(clim[i][m]))]
		rows+=[dict(base,quantity="fc_anom",member=j,value=np.nanmean(anomaly[l,m,j])) for j in range(51)]
		rows+=[dict(base,quantity="event_anom",event=e,value=np.nanmean(v[l][m])) for e,v in events.items()]
pd.DataFrame(rows).to_csv(OUT + "monthly.csv",index=False)
pd.concat([pd.DataFrame({"coord_id":ids,"region":region,"lead_month":l+1,"shift":shift[i]}) for l,i in enumerate(im)]).to_csv(OUT + "pixels.csv",index=False)

V=xr.concat([xr.open_dataset(PIXEL_DIR + "hindcast_sst_var_part" + str(k) + ".nc").sd_member for k in range(1,9)],dim="coord_id").sel(coord_id=ids)
rows=[]
for m0 in range(12):                       #month of initialisation
	for l in range(7):
		m=(m0+l)%12+1
		sd_obs=np.nanstd(O.sel(year=np.arange(1985,2024)+(m0+l)//12,month=m).values,axis=0,ddof=1)
		sd_model=V.sel(init_month=m0+1,lead_month=l+1).values
		for r in provinces:
			s=region==r
			rows.append(dict(region=r,init_month=m0+1,lead_month=l+1,target_month=m,sd_obs=np.nanmedian(sd_obs[s]),sd_model=np.nanmedian(sd_model[s]),ratio=np.nanmedian((sd_model/sd_obs)[s])))
pd.DataFrame(rows).to_csv(OUT + "sd.csv",index=False)
