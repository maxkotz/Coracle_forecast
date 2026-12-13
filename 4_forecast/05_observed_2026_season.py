import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from coracle_utils import *
from impact import Impact,forecast_draws,tuned_k

#Severe bleaching (>= 30%) at any time in the 2026 season of the Tropical Atlantic (May-October) from the observed DHW, with and without current warming (as 04).
#Per location: P30_fact / P30_cf = fraction of the 1000 realisations reaching 30% in any month, k_fact / k_cf = tuned k met in at least one month; and the % of reef area meeting each rule.
#Usage (HPC): python 4_forecast/05_observed_2026_season.py -> OUT_DIR/obs_likelihood_2026_Caribbean.csv, obs_season_2026_Caribbean.csv

PROVINCE="Caribbean"          #= Tropical Atlantic
umonths=pd.period_range("2026-05","2026-10",freq="M")
IM=Impact()
eps=forecast_draws(IM)
k30=tuned_k(30,0)[PROVINCE]
dGMT=warming()
regions=location_regions()
dates=pd.date_range(umonths[0].start_time-pd.Timedelta(days=84),umonths[-1].end_time.normalize(),freq="D")
months=dates.to_period("M")
doy=np.minimum(dates.dayofyear.values,365)
out=[]
for part in range(1,9):
	S=load_slopes(part)
	ids=S.Site_ID.values
	r=regions.reindex(ids).values
	ids=ids[forecast_cells(ids,r)&(r==PROVINCE)]
	if not len(ids):
		continue
	S=S.sel(Site_ID=ids).transpose("sample","dayofyear","Site_ID").values
	H=np.nan_to_num(load_days(dates,ids).astype(float))
	F=monthly_dhw(H,months,umonths)
	C=np.stack([monthly_dhw(H-s[doy-1]*dGMT,months,umonths) for s in S])
	_,sample_idx=realisation_map(1,len(S))
	d=pd.DataFrame({"coord_id":ids})
	for scen in ("fact","cf"):
		hits=np.stack([IM.bleach(np.broadcast_to(F[i][:,None],(len(ids),N_REAL)) if scen=="fact" else C[sample_idx,i].T,np.full(len(ids),PROVINCE),eps=eps)>=30 for i in range(len(umonths))])
		p=hits.mean(2).max(0)          #highest monthly fraction
		d["P30_" + scen]=hits.any(0).mean(1)
		d["k_" + scen]=p>=k30
		d["p50_" + scen]=p>=0.5
	out.append(d)
	print("Part",part,":",len(ids),"locations",flush=True)
D=pd.concat(out,ignore_index=True)
w=reef_weights(D.coord_id.values)
D.drop(columns=["p50_fact","p50_cf"]).to_csv(OUT_DIR + "obs_likelihood_2026_" + PROVINCE + ".csv",index=False)
T=pd.DataFrame([dict(rule=rule,scenario=s,pct=100*w@D[rule + "_" + s]/w.sum()) for rule in ("k","p50") for s in ("fact","cf")])
T.to_csv(OUT_DIR + "obs_season_2026_" + PROVINCE + ".csv",index=False)
print(T.round(2).to_string(index=False))
