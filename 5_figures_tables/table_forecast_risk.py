import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from config import LATEST_INIT,SPEC,MODEL_DIR,FORECAST_PROVINCES
from coracle_utils import load_forecast_metrics,reef_weights,provinces_for
from latex_table import save_table
from skillplots import rlab

#Table: % of reef area reaching DHW >= 4, bleaching >= 10% and >= 30% at any time in lead months 2-7, forecast (without current warming): with more than 50% chance (fraction of the
#members / realisations) and with the tuned k. GBR, Coral Triangle, Western Indian Ocean, NW Pacific and their total; second version (_noNWP) without the NW Pacific. The csv also has
#the Tropical Atlantic, Global and chances > 33% and > 30%.
#Usage: python 5_figures_tables/table_forecast_risk.py [init] -> tables/forecast_risk_<init>_v2_mixed[_noNWP].{tex,pdf,jpg}, model_outputs/v2_mixed/forecast_risk_<init>.csv

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
TABLE_PROVINCES=["GBR","Coral_Triangle","Western_Indian_Ocean","NW_Pacific"]
VERSIONS={"Four_provinces":(TABLE_PROVINCES,""),"Three_provinces":([r for r in TABLE_PROVINCES if r!="NW_Pacific"],"_noNWP")}          #total row: (provinces, file suffix)
M=load_forecast_metrics(INIT)
W=reef_weights(M.coord_id.values)
METRICS=[("DHW4","DHW",4,"DHW $\\geq$ 4"),("Bleaching10","Bleaching",10,"Bleaching $\\geq$ 10\\%"),("Bleaching30","Bleaching",30,"Bleaching $\\geq$ 30\\%")]
LEVELS=["p50","p33","p30","k"]                       #csv
SHOWN={"p50":"$>$50\\%","k":"tuned-k\\%"}          #table
lab=lambda g:"All " + g.split("_")[0].lower() + " provinces" if g in VERSIONS else rlab[g].replace("&","\\&")
f=lambda v:"--" if pd.isna(v) else "$<$1" if 0<v<0.5 else "$>$99" if 99.5<=v<100-1e-6 else format(v,".0f")
rows=[]
for key,var,thr,_ in METRICS:
	for g in FORECAST_PROVINCES+["Four_provinces","Three_provinces","Global"]:
		m=np.ones(len(M),bool) if g=="Global" else M.region.isin(VERSIONS[g][0]).values if g in VERSIONS else (M.region==g).values
		d=dict(metric=key,region=g,n=int(m.sum()),area_km2=W[m].sum())
		ok=g=="Global" or g in VERSIONS or g in provinces_for(var,thr)
		for s in ["fact","cf"]:
			p=M["P_" + key + "_" + s].fillna(0).values[m]       #no severe bleaching forecast in the NW Pacific: not exposed in the totals
			for l,e in zip(LEVELS,[p>0.5,p>0.33,p>0.3,M["exposed_" + key + "_" + s].values[m].astype(bool)]):
				d[s + "_" + l]=100*(W[m]@e)/W[m].sum() if ok else np.nan
		rows.append(d)
T=pd.DataFrame(rows)
T.to_csv(MODEL_DIR + "forecast_risk_" + INIT + ".csv",index=False)
print(T.round(2).to_string(index=False))

cell=lambda t,l:"--" if pd.isna(t["fact_" + l]) else f(t["fact_" + l]) + " (" + f(t["cf_" + l]) + ")"
X=T.set_index(["region","metric"])
heads=" & ".join("\\multicolumn{2}{c}{\\textbf{" + m[3] + "}}" for m in METRICS)
sub=" & ".join("\\shortstack{" + SHOWN[l] + "\\\\chance}" for m in METRICS for l in SHOWN)
for total,(provs,suffix) in VERSIONS.items():
	body=[("\\hline\n" if r==total else "") + " & ".join([lab(r)]+[cell(X.loc[(r,m[0])],l) for m in METRICS for l in SHOWN]) + " \\\\" for r in provs+[total]]
	tex=(r"""\documentclass[border=6pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{booktabs}
\begin{document}
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{l@{\hspace{10pt}}cc@{\hspace{16pt}}cc@{\hspace{16pt}}cc}
\toprule
 & """ + heads + r""" \\
\cmidrule(r{12pt}){2-3}\cmidrule(r{12pt}){4-5}\cmidrule{6-7}
\shortstack[l]{\% of reef area: forecast\\(without current warming)} & """ + sub + r""" \\
\midrule
""" + "\n".join(body).replace("\\hline","\\midrule") + r"""
\bottomrule
\end{tabular}
\end{document}
""")
	save_table("tables/forecast_risk_" + INIT + "_" + SPEC + suffix,tex)
