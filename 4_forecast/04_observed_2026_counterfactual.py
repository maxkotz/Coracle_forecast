import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from coracle_utils import *
from impact import Impact,forecast_draws,fraction_reaching,k_of

#Observed 2026/27 El Nino so far, with and without current warming: % of reef area per month since May 2026 reaching DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30%, from the
#observed daily hotspots (fact) and from the hotspots minus slope x current warming (cf), with the rules of the forecast (02; k of lead 0 = tuned with observed DHW). 1000 realisations:
#impact-parameter draw x slope sample.
#Usage (HPC): python 4_forecast/04_observed_2026_counterfactual.py -> OUT_DIR/obs_cf_2026_v2_mixed.csv

START=pd.Timestamp("2026-05-01")
IM=Impact()
eps=forecast_draws(IM)
dGMT=warming()
regions=location_regions()
dates=pd.date_range(START-pd.Timedelta(days=84),last_observed_day(),freq="D")
months=dates.to_period("M")
umonths=pd.PeriodIndex([m for m in complete_months(dates) if m.start_time>=START])
doy=np.minimum(dates.dayofyear.values,365)
frac,ids_all=[],[]
for part in range(1,9):
	S=load_slopes(part)
	ids=S.Site_ID.values
	ids=ids[forecast_cells(ids,regions.reindex(ids).values)]
	if not len(ids):
		continue
	S=S.sel(Site_ID=ids).transpose("sample","dayofyear","Site_ID").values
	region=regions.loc[ids].values
	H=np.nan_to_num(load_days(dates,ids).astype(np.float32))
	F=monthly_dhw(H,months,umonths,np.float32)
	C=np.stack([monthly_dhw(H-s[doy-1]*dGMT,months,umonths,np.float32) for s in S])
	_,sample_idx=realisation_map(1,len(S))
	f={}
	for i,m in enumerate(umonths):
		for scen,X in [("fact",np.broadcast_to(F[i][:,None],(len(ids),N_REAL))),("cf",C[sample_idx,i].T)]:
			f.update({("DHW",t,scen,m):(X>=t).mean(1) for t in (4,8)})
			f.update({("Bleaching",t,scen,m):v for t,v in fraction_reaching(IM,X,region,eps,(10,30)).items()})
	frac.append(f)
	ids_all.append(ids)
	print("Part",part,":",len(ids),"locations",flush=True)
ids=np.concatenate(ids_all)
region,w=regions.loc[ids].values,reef_weights(ids)
rows=[]
for (var,t,scen,m) in frac[0]:
	p=np.concatenate([f[(var,t,scen,m)] for f in frac])
	for rule,k in [("p50",0.5),("k",k_of(var,t,region,0))]:
		rows+=province_shares(p>=k,var,t,region,w,rule=rule,scenario=scen,month=m.start_time)
pd.DataFrame(rows).to_csv(OUT_DIR + "obs_cf_2026_" + SPEC + ".csv",index=False)
