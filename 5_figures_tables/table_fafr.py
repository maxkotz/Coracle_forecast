import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from config import LATEST_INIT,SPEC,MODEL_DIR
from coracle_utils import load_forecast_metrics,reef_weights
from latex_table import save_table
from skillplots import rlab

#Table: attributable share of the bleaching risk in the GBR, Coral Triangle, Western Indian Ocean and the three together: % of reef area at risk (P_f >= 0.1, where FAFR is defined) and
#% of that area with FAFR > 0.5 and > 0.8, bleaching >= 10% and >= 30% at any time in lead months 2-7. The csv also has the shares of all reef area (*_all) and Global.
#Usage: python 5_figures_tables/table_fafr.py [init] -> tables/forecast_fafr_<init>_v2_mixed.{tex,pdf,jpg}, model_outputs/v2_mixed/forecast_fafr_<init>.csv

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
PROVINCES=["GBR","Coral_Triangle","Western_Indian_Ocean"]
TOTAL="Three_provinces"
M=load_forecast_metrics(INIT)
W=reef_weights(M.coord_id.values)
rows=[]
for t in [10,30]:
	F=M["FAFR_Bleaching" + str(t)].values
	risk=M["P_Bleaching" + str(t) + "_fact"].values>=0.1
	assert (np.isfinite(F)==risk).all()
	for g in PROVINCES+[TOTAL,"Global"]:
		m=np.ones(len(M),bool) if g=="Global" else M.region.isin(PROVINCES if g==TOTAL else [g]).values
		d=dict(threshold=t,region=g,n=int(m.sum()),n_risk=int((m&risk).sum()),area_km2=W[m].sum(),risk=100*W[m&risk].sum()/W[m].sum())
		for c in [0.5,0.8]:
			a=W[m&(F>c)].sum()
			d["fafr" + str(c)]=100*a/W[m&risk].sum()
			d["fafr" + str(c) + "_all"]=100*a/W[m].sum()
		rows.append(d)
T=pd.DataFrame(rows)
T.to_csv(MODEL_DIR + "forecast_fafr_" + INIT + ".csv",index=False)
print(T.round(1).to_string(index=False))

f=lambda v:"$<$1" if 0<v<0.5 else "$>$99" if 99.5<=v<100-1e-6 else format(v,".0f")
X=T.set_index(["region","threshold"])
body="\n".join(("\\midrule\n" if g==TOTAL else "") + " & ".join(["All three provinces" if g==TOTAL else rlab[g]]+[f(X.loc[(g,t),c]) for t in [10,30] for c in ["risk","fafr0.5","fafr0.8"]]) + " \\\\"
	for g in PROVINCES+[TOTAL])
tex=r"""\documentclass[border=6pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{booktabs}
\begin{document}
\footnotesize
\setlength{\tabcolsep}{6pt}
\begin{tabular}{l@{\hspace{14pt}}ccc@{\hspace{20pt}}ccc}
\toprule
 & \multicolumn{3}{c}{\textbf{Bleaching $\geq$ 10\%}} & \multicolumn{3}{c}{\textbf{Bleaching $\geq$ 30\%}} \\
\cmidrule(r{14pt}){2-4}\cmidrule{5-7}
 & Reef area & \multicolumn{2}{c@{\hspace{20pt}}}{\% of area at risk with} & Reef area & \multicolumn{2}{c}{\% of area at risk with} \\
 & at risk (\%) & FAFR $>$ 0.5 & FAFR $>$ 0.8 & at risk (\%) & FAFR $>$ 0.5 & FAFR $>$ 0.8 \\
\midrule
""" + body + r"""
\bottomrule
\end{tabular}
\end{document}
"""
save_table("tables/forecast_fafr_" + INIT + "_" + SPEC,tex)
