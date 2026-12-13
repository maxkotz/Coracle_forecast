import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import json
import numpy as np
import pandas as pd
import shapely
from config import LATEST_INIT,SPEC,N_REAL
from coracle_utils import forecast_cells,reef_weights,load_forecast_series,load_forecast_metrics
from impact import Impact,forecast_draws,tuned_k
from skillplots import rlab

#Every number drawn in the press figures, as plain files in press/<init>/data/; the files are described in the README.txt written there (text at the end of this script)
#Usage: python press/press_data.py [init]

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
OUT="press/" + INIT + "/data/"
os.makedirs(OUT,exist_ok=True)
RULES={"p50":"p50","kn":"k"}             #file suffix -> rule: kn = tuned k ("at risk"), p50 = at least 50% of the realisations ("at high risk")
FOCUS=["Western_Indian_Ocean","Coral_Triangle","GBR"]
ALL=FOCUS+["Caribbean"]
EXT_CA=[-98,-58,8,31]                   #Caribbean map box: Gulf of Mexico, Florida and the Bahamas included
OBS_FROM={"Caribbean":"2026-05-01"}      #observed months shown before the forecast: from August 2026, Tropical Atlantic the whole season
res=0.25
LA=pd.read_csv("data/location_regions.csv")
def cells(D):
	D=D.copy()
	D["lat"]=np.floor(D.lat/res)*res+res/2
	D["lon"]=np.floor(D.lon/res)*res+res/2
	return D
def inbox(D,ext):
	return D[(D.lon>=ext[0])&(D.lon<=ext[1])&(D.lat>=ext[2])&(D.lat<=ext[3])]

#### Time series and headlines, one file per rule (same columns) ####
T=load_forecast_series(INIT)
T["month"]=T.month.dt.strftime("%Y-%m-%d")
T=T[(T.variable=="Bleaching")&(T.threshold==30)&T.region.isin(ALL)]
O=pd.read_csv("data/obs_cf_2026_" + SPEC + ".csv")
O=O[(O.variable=="Bleaching")&(O.threshold==30)&O.region.isin(ALL)&(O.month>=O.region.map(OBS_FROM).fillna("2026-08-01"))]
SEASON=pd.read_csv("data/obs_season_2026_Caribbean.csv").set_index(["rule","scenario"]).pct
for rule,source in RULES.items():
	f=T[T.rule==source].assign(series=lambda d:d.scenario.map({"fact":"forecast","cf":"forecast_without_warming"}))
	o=O[O.rule==source].assign(series=lambda d:d.scenario.map({"fact":"observed","cf":"observed_without_warming"}))
	assert len(f) and len(o),rule
	S=pd.concat([o,f])[["region","month","series","pct"]]
	S.insert(1,"province",S.region.map(rlab))
	S["pct_reef_area"]=S.pop("pct").round(2)
	S=S.sort_values(["region","series","month"])
	S.to_csv(OUT + "timeseries_" + rule + ".csv",index=False)
	H=f.groupby(["region","series"]).pct.max().unstack()
	H=pd.DataFrame({"province":H.index.map(rlab),"peak_forecast_pct":H.forecast.round(1),
		"peak_forecast_without_warming_pct":H.forecast_without_warming.round(1)}).loc[ALL]
	for c,scen in [("observed_may_oct_2026_pct","fact"),("observed_may_oct_2026_without_warming_pct","cf")]:
		H[c]=pd.Series({"Caribbean":round(SEASON[(source,scen)],1)})
	H.to_csv(OUT + "headline_" + rule + ".csv",index_label="region")
	print(rule,"\n",H.round(0).to_string())

#### Maps: chance of severe bleaching ####
LIK={"likelihood_pct":"fact","likelihood_without_warming_pct":"cf"}
P=cells(load_forecast_metrics(INIT).query("valid_Bleaching30 and region in @FOCUS"))
MP=P.groupby(["region","lat","lon"])[["P_Bleaching30_fact","P_Bleaching30_cf"]].median().reset_index()
for c,v in LIK.items():
	MP[c]=(100*MP.pop("P_Bleaching30_" + v)).round(1)
MP.insert(1,"province",MP.region.map(rlab))
MP.to_csv(OUT + "map_forecast_likelihood.csv",index=False)
#Tropical Atlantic: from the observed DHW of May-October 2026, without current warming from 4_forecast/05_observed_2026_season.py
X=pd.read_parquet("data/obs_dhw_2026.parquet")
X=X[(X.month>="2026-05-01")&(X.month<="2026-10-01")]
OB=LA[(LA.region=="Caribbean")&forecast_cells(LA.coord_id.values,LA.region.values)].set_index("coord_id").join(X.groupby("coord_id").dhw.max().rename("peak_dhw"),how="inner").dropna(subset=["peak_dhw"])
IM=Impact()
B=IM.bleach(np.broadcast_to(OB.peak_dhw.values[:,None],(len(OB),N_REAL)),np.full(len(OB),"Caribbean"),eps=forecast_draws(IM))
OB["likelihood_pct"]=100*(B>=30).mean(1)        #bleaching increases with DHW, so the peak month gives the likelihood at any time of the season
Q=pd.read_csv("data/obs_likelihood_2026_Caribbean.csv").set_index("coord_id").reindex(OB.index)
assert np.abs(100*Q.P30_fact-OB.likelihood_pct).max()<0.11
OB["likelihood_without_warming_pct"]=100*Q.P30_cf
w=reef_weights(OB.index.values)
assert abs(100*w@(OB.likelihood_pct>=100*tuned_k(30,0)["Caribbean"])/w.sum()-SEASON[("k","fact")])<0.05        #map and header of the time series agree
MO=inbox(cells(OB),EXT_CA).groupby(["lat","lon"])[["peak_dhw"]+list(LIK)].median().reset_index()
MO["peak_dhw"]=MO.peak_dhw.round(2)
MO[list(LIK)]=MO[list(LIK)].round(1)
MO.to_csv(OUT + "map_caribbean_likelihood_observed2026.csv",index=False)

#### Heat stress since 2015 (Figure 1a, press version) ####
G=pd.read_csv("data/skill/global_extent_by_init.csv",parse_dates=["init","target"]).query("threshold==4 and target>='2015-01-01'")
I=pd.Timestamp(INIT + "-01")
assert (G.init==I).any(),"data/skill/global_extent_by_init.csv lacks " + INIT
Ob=G.dropna(subset=["obs_pct"]).drop_duplicates("target")
Hc=G[(G.init<I)&(G.target<=Ob.target.max())]
Fc=G[G.init==I]
HS=pd.concat([Ob.assign(series="observed",init=pd.NaT,lead_month=np.nan,pct=Ob.obs_pct),Hc.assign(series="hindcast",pct=Hc.fc_pct),
	Fc.assign(series="forecast",pct=Fc.fc_pct)])
HS=pd.DataFrame({"series":HS.series,"initialisation":HS.init.dt.strftime("%Y-%m"),"lead_month":HS.lead_month.astype("Int64"),
	"month":HS.target.dt.strftime("%Y-%m-%d"),"pct_reef_area":HS.pct.round(2)})
HS=HS.sort_values(["initialisation","month"],na_position="first").sort_values("series",key=lambda s:s.map({"observed":0,"hindcast":1,"forecast":2}),kind="stable")
HS.to_csv(OUT + "heat_stress_timeseries.csv",index=False)

#### Province outlines ####
def envelope(reg,buf,close,ext=None):
	x=LA[LA.region==reg]
	if ext is not None:
		x=inbox(x,ext)
	p=np.unique(np.round(np.c_[x.lon,x.lat]*2)/2,axis=0)       #0.5 deg grid first (fast)
	return shapely.union_all(shapely.buffer(shapely.points(p),buf,quad_segs=4)).buffer(close).buffer(-close).simplify(0.05 if ext else 0.2)
ENV={reg:envelope(reg,2,6) for reg in FOCUS}
ENV["Caribbean"]=envelope("Caribbean",0.6,1.5,EXT_CA)          #tighter: the global smoothing spans the whole Gulf at this scale
#Coral Triangle minus its neighbours, so outlines meet instead of crossing (Torres Strait, Andaman Sea / Bay of Bengal)
ENV["Coral_Triangle"]=ENV["Coral_Triangle"].difference(shapely.union_all([ENV["GBR"],ENV["Western_Indian_Ocean"]]))
#Western Indian Ocean as one outline: its Myanmar reefs joined to Sri Lanka by a band across the Bay of Bengal (no reefs in it),
#corners rounded; never into the Coral Triangle (only a reef-free sliver of its outline at 91E, 15N is cut off)
ENV["Coral_Triangle"]=ENV["Coral_Triangle"].difference(shapely.box(90,14.68,91.5,16))
w=ENV["Western_Indian_Ocean"]
band=shapely.LineString([(81.5,10.5),(92.5,16.5)]).buffer(2)
ENV["Western_Indian_Ocean"]=w.union(w.union(band).buffer(2).buffer(-2).intersection(shapely.box(79,5,97,24)).difference(ENV["Coral_Triangle"])).simplify(0.2)
assert ENV["Western_Indian_Ocean"].geom_type=="Polygon"
gj={"type":"FeatureCollection","features":[{"type":"Feature","properties":{"region":r,"province":rlab[r]},
	"geometry":json.loads(shapely.to_geojson(g))} for r,g in ENV.items()]}
json.dump(gj,open(OUT + "coral_region_outlines.geojson","w"))

#### README ####
README="""Data of the press figures, initialisation """ + INIT + """ (written by press/press_data.py)

All percentages are % of coral reef area (Allen Coral Atlas Coral/Algae area). Severe bleaching = at least 30% of coral colonies bleached by heat stress. Heat stress = Degree Heating
Weeks (DHW) of at least 4 degC-weeks. "Without warming" = the same with the local sea-surface warming associated with current global warming removed. Months are the first day of each
calendar month.

Suffix of the file names:
 kn    at risk: a reef location counts when the fraction of the 1000 realisations (ensemble members x warming-slope samples x impact-model parameter draws) with severe bleaching reaches
       a threshold tuned per region and lead month so that past events are predicted as often as they were observed (the main product of the paper)
 p50   at high risk: at least 50% of the realisations reach severe bleaching
Observed series use the same rules with the observed DHW. No region of the NW Pacific is shown: there is no severe-bleaching forecast there.

timeseries_<suffix>.csv          % of reef area at risk per region and month; series = observed, observed_without_warming (August - October 2026, Tropical Atlantic May - October 2026),
                                 forecast, forecast_without_warming (lead months 1-7)
headline_<suffix>.csv            peak of the forecast with and without warming per region; Tropical Atlantic also the % of reef area at risk at any time in May - October 2026 (observed)
map_forecast_likelihood.csv      0.25 degree cells of the Western Indian Ocean, Coral Triangle and Great Barrier Reef: chance (%) of severe bleaching at any time in lead months 2-7, median
                                 over the reef locations of the cell; likelihood_pct = forecast, likelihood_without_warming_pct = without current global warming
map_caribbean_likelihood_observed2026.csv   0.25 degree cells of the Caribbean: chance (%) of severe bleaching at any time in May - October 2026 given the observed heat stress (not a
                                 forecast); peak_dhw = highest observed monthly DHW; columns as in the previous file
heat_stress_timeseries.csv       % of reef area exposed to heat stress per month since January 2015; series = observed, hindcast (every earlier initialisation, up to the last observed month)
                                 and forecast; initialisation and lead_month are empty for observed
coral_region_outlines.geojson    smoothed outlines of the regions (longitude / latitude)
"""
open(OUT + "README.txt","w").write(README)
print("Saved",OUT,sorted(os.listdir(OUT)))
