import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from coracle_utils import *
from impact import Impact,forecast_draws,fraction_reaching,k_of

#Past El Ninos in the hindcasts: % of reef area reaching DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30% in every initialisation of the 2015/16 or 2023/24 event (May of the first
#year to the end of the event window), with the rules of the forecast (tuned k and 50% rule, 4_forecast/02; members 0-24), and the same from observed DHW (k of lead 0).
#Usage (HPC): python 3_hindcast_validation/11_past_elnino_series.py <2015|2023> -> OUT_DIR/hindcast_event_<year>_v2_mixed.csv

year=sys.argv[1]
first,last=year + "-05",{"2015":"2016-11","2023":"2024-10"}[year]
ids=load_observed_dhw().coord_id.values
region=location_regions().reindex(ids).values
keep=forecast_cells(ids,region)
ids,region,w=ids[keep],region[keep],reef_weights(ids[keep])
IM=Impact()
eps=forecast_draws(IM)
rows=[]
def add(dhw,lead,**base):
	"""Shares of reef area for the member DHW (location, member); lead 0 = observed."""
	ok=np.isfinite(dhw).all(1)
	f={("DHW",t):(dhw>=t).mean(1) for t in (4,8)}
	f.update({("Bleaching",t):np.zeros(len(ids)) for t in (10,30)})
	for i in np.array_split(np.arange(len(ids)),10):
		for t,v in fraction_reaching(IM,np.nan_to_num(dhw[i][:,np.arange(N_REAL)%dhw.shape[1]]),region[i],eps,(10,30)).items():
			f[("Bleaching",t)][i]=v
	for (var,t),p in f.items():
		for rule,k in [("p50",0.5),("k",k_of(var,t,region,lead))]:
			rows.extend(province_shares(ok&(p>=k),var,t,region,w,lead_month=lead,rule=rule,**base))
for init in pd.period_range(first,last,freq="M"):
	A=load_forecast_dhw(str(init),ids)
	for l in range(7):
		add(A[:,l].T,l+1,kind="hindcast",init=str(init),month=str(init+l))
	print(init,flush=True)
O=load_observed_dhw().sel(month=slice(first,last),coord_id=ids)
for m in O.month.values:
	add(O.sel(month=m).values[:,None],0,kind="observed",init="",month=str(pd.Timestamp(m).to_period("M")))
pd.DataFrame(rows).to_csv(OUT_DIR + "hindcast_event_" + year + "_" + SPEC + ".csv",index=False)
