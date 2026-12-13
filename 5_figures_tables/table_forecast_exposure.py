import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from config import LATEST_INIT,SPEC,MODEL_DIR,FORECAST_PROVINCES
from coracle_utils import load_forecast_metrics,reef_weights,provinces_for
from latex_table import save_table,captioned
from skillplots import rlab

#Table: % of reef area reaching DHW >= 4 / 8 and bleaching >= 10 / 30% at any time in lead months 2-7, forecast (F) and without current warming (CF), per province and globally, with the
#tuned k and the 50% rule. "All reef locations": the same area as % of the reef area of all reef locations (those without a forecast count as not exposed).
#Usage: python 5_figures_tables/table_forecast_exposure.py [init] -> tables/forecast_exposure_<init>_v2_mixed.{tex,pdf,jpg}, model_outputs/v2_mixed/forecast_exposure_<init>.csv

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
M=load_forecast_metrics(INIT)
window=(pd.Period(INIT,"M")+1).strftime("%b %Y") + "-" + (pd.Period(INIT,"M")+6).strftime("%b %Y")
METRICS=[("DHW4","DHW $\\geq$ 4"),("DHW8","DHW $\\geq$ 8"),("Bleaching10","Bleaching $\\geq$ 10\\%"),("Bleaching30","Bleaching $\\geq$ 30\\%")]
PRODUCTS=[("k",""),("p50","_50")]
LR=pd.read_csv("data/location_regions.csv",usecols=["coord_id","region"])
LR=LR[reef_weights(LR.coord_id.values)>0]
NALL=len(LR)
W=reef_weights(M.coord_id.values)
WALL=reef_weights(LR.coord_id.values).sum()
groups=[(r,M.region==r) for r in FORECAST_PROVINCES]+[("Global",np.ones(len(M),bool))]
rows=[]
for prod,sx in PRODUCTS:
	for g,m in groups:
		d=dict(product=prod,region=g,n=int(m.sum()),area_km2=W[m].sum())
		for k,_ in METRICS:
			for s in ["fact","cf"]:
				if k=="Bleaching30" and g!="Global" and g not in provinces_for("Bleaching",30):
					d[k + "_" + s]=np.nan
					continue
				d[k + "_" + s]=100*W[m]@M.loc[m,"exposed_" + k + "_" + s + sx].astype(float).values/W[m].sum()
		rows.append(d)
	X=rows[-1]
	rows.append(dict(product=prod + "_all",region="All reef locations",n=NALL,area_km2=WALL,**{c:v*X["area_km2"]/WALL for c,v in X.items() if c.endswith(("_fact","_cf"))}))
T=pd.DataFrame(rows)
T.to_csv(MODEL_DIR + "forecast_exposure_" + INIT + ".csv",index=False)
print(T.round(1).to_string(index=False))

f=lambda v:"--" if pd.isna(v) else "$<$1" if 0<v<0.5 else format(v,".0f")
lab=lambda g:("Global" if g=="Global" else rlab.get(g,g.replace("_"," "))).replace("&","\\&")
body=[]
for prod,title in [("k","Tuned forecast rule (fraction of realisations $\\geq$ k, frequency bias 1)"),
		("p50","Conservative rule ($\\geq$ 50\\% of realisations)")]:
	body.append("\\multicolumn{9}{l}{\\textit{" + title + "}} \\\\")
	X=T[T["product"].isin([prod,prod + "_all"])]
	for _,t in X.iterrows():
		if t.region=="Global":
			body.append("\\hline")
		cells=[lab(t.region) + " (" + format(t.n,",") + ")"]+[f(t[k + "_" + s]) for k,_ in METRICS for s in ["fact","cf"]]
		body.append(" & ".join(cells) + " \\\\")
	body.append("\\hline")
caption=("Forecast and counterfactual exposure of coral reef locations to heat stress and heat-driven bleaching, " + window.replace("-","--") +
	" (forecast initialised " + pd.Period(INIT,"M").strftime("%B %Y") + "): percentage of the coral reef area (Allen Coral Atlas Coral/Algae habitat) of the forecast locations (number of locations in brackets) where the "
	"threshold is reached at any time in this period, in the forecast (F) and in the counterfactual forecast without current "
	"warming (CF). Bleaching is the modelled heat-driven bleaching (zero-DHW baseline) of the coral reef province's impact model; "
	"severe bleaching ($\\geq$ 30\\%) is not evaluated in the NW Pacific (--), whose impact model levels off below this level; its reef area counts as not severely bleached in the global values. Exposure: the fraction of the 1000 realisations (forecast "
	"member $\\times$ warming-slope sample $\\times$ impact-parameter draw; for DHW the forecast members) reaching the threshold "
	"is at least k, tuned per threshold, coral reef province and lead month to an unbiased frequency over the hindcasts (upper block), or at least 50\\% (lower block). "
	"Global: percentage of the reef area of all five forecast coral reef provinces, for every threshold; All reef locations: the same exposed area as a percentage of the reef area of all " + format(NALL,",") + " reef "
	"locations, counting the provinces without a forecast and the locations with gaps in the observed CoralTemp record as not exposed.")
save_table("tables/forecast_exposure_" + INIT + "_" + SPEC,captioned(caption,r"""\footnotesize
\begin{tabular}{lNNNNNNNN}
\hline
""" + "".join(" & \\multicolumn{2}{c}{" + l + "}" for _,l in METRICS) + r""" \\
Coral reef province (locations) & F & CF & F & CF & F & CF & F & CF \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}""","17.5cm",r"""\usepackage{array}
\newcolumntype{R}{>{\raggedright\arraybackslash}p{0.95cm}}
\newcolumntype{N}{>{\raggedleft\arraybackslash}p{0.75cm}}
"""))
