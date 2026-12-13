import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *
from impact import Impact,forecast_draws,k_of

#Forecast products of one initialisation from the DHW of 01, with (fact) and without current warming (cf), for DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30%.
#Bleaching: impact model of the province, each realisation with its own parameter draw. Fraction reaching a threshold: of the members (forecast DHW) or of the 1000 realisations
#(counterfactual DHW, bleaching). A location is called
# k    "at risk": where the fraction reaches the k tuned per threshold, province and lead month (the hindcasts then predict as many events as observed); same k without warming
# p50  where it is at least 50%
#Outputs: pixel_metrics_<tag>_v2_mixed.csv, one row per forecast location, for any time in lead months 2-7: P_* (fraction), exposed_* (tuned k met in at least one month),
#  exposed_*_50 (P >= 0.5), FAFR_* = 1 - P_cf / P_fact where P_fact >= 0.1 (fraction of attributable forecast risk); peak_DHW (maximum over leads 1-7 of the ensemble-median
#  DHW) and the heat-driven bleaching at that peak (peak_bleach).
#  region_timeseries_pixels_<tag>_v2_mixed.csv: % of reef area called per province, lead month and rule.
#Usage (HPC, after all parts of 01): python 4_forecast/02_forecast_products.py <init YYYY-MM>

tag=forecast_tag(sys.argv[1])
THRESHOLDS=[("DHW",4),("DHW",8),("Bleaching",10),("Bleaching",30)]
WINDOW=range(2,8)
L=pd.read_csv("data/location_regions.csv").set_index("coord_id")
IM=Impact()
eps=forecast_draws(IM)
metrics,fractions=[],[]
for part in range(1,9):
	D=xr.open_dataset(OUT_DIR + "DHW_pixels" + str(part) + "_" + tag + ".nc").load()
	D=D.isel(Site_ID=np.flatnonzero(forecast_cells(D.Site_ID.values,L.region.loc[D.Site_ID.values].values)))
	if not D.sizes["Site_ID"]:
		continue
	ids=D.Site_ID.values
	region=L.region.loc[ids].values
	months=pd.DatetimeIndex(D.month.values)
	fact,cf=D.DHW_fact.transpose("lead_month","Site_ID","member").values,D.DHW_cf.transpose("lead_month","Site_ID","real").values
	real=fact[...,D.member_idx.values]
	peak=np.median(fact,axis=-1).max(0)
	M=pd.DataFrame({"coord_id":ids,"region":region,"lat":L.lat.loc[ids].values,"lon":L.lon.loc[ids].values,"peak_DHW":peak,"peak_bleach":np.clip(IM.bleach(peak,region),0,100)})
	frac,reached={},{}                         #fraction per lead month; realisations reaching the threshold at any time in the window
	for l in range(1,len(months)+1):
		X={("DHW","fact"):fact[l-1],("DHW","cf"):cf[l-1],("Bleaching","fact"):np.clip(IM.bleach(real[l-1],region,eps=eps),0,100),("Bleaching","cf"):np.clip(IM.bleach(cf[l-1],region,eps=eps),0,100)}
		for var,t in THRESHOLDS:
			for s in ("fact","cf"):
				yes=X[(var,s)]>=t
				frac[(var,t,s,l)]=yes.mean(1)
				if l in WINDOW:
					reached[(var,t,s)]=reached.get((var,t,s),False)|yes
	for var,t in THRESHOLDS:
		k,ok=var + str(t),np.isin(region,provinces_for(var,t))
		p={s:np.where(ok,reached[(var,t,s)].mean(1),np.nan) for s in ("fact","cf")}
		for s in ("fact","cf"):
			M["P_" + k + "_" + s]=p[s]
			M["exposed_" + k + "_" + s]=ok&np.any([frac[(var,t,s,l)]>=k_of(var,t,region,l) for l in WINDOW],axis=0)
			M["exposed_" + k + "_" + s + "_50"]=p[s]>=0.5
		with np.errstate(divide="ignore",invalid="ignore"):
			M["FAFR_" + k]=np.where(p["fact"]>=0.1,1-p["cf"]/p["fact"],np.nan)
	metrics.append(M)
	fractions.append(frac)
	print("Part",part,"done",flush=True)
M=pd.concat(metrics,ignore_index=True)
M.to_csv(OUT_DIR + "pixel_metrics_" + tag + "_" + SPEC + ".csv",index=False)

region=M.region.values
w=reef_weights(M.coord_id.values)
rows=[]
for (var,t,s,l) in fractions[0]:
	p=np.concatenate([f[(var,t,s,l)] for f in fractions])
	for rule,k in [("p50",0.5),("k",k_of(var,t,region,l))]:
		rows+=province_shares(p>=k,var,t,region,w,scenario=s,rule=rule,lead_month=l,month=months[l-1])
pd.DataFrame(rows).to_csv(OUT_DIR + "region_timeseries_pixels_" + tag + "_" + SPEC + ".csv",index=False)
