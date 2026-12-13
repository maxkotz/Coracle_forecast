import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from impact import Impact,zero_dhw_baseline
from skilltests import survey_scores,timing_rows,k_tuned,loyo_masks
from validation import *

#Sensitivity of the severe-bleaching skill (>= 30%, leave-out test) to the treatment of the impact models' fixed effects. Three variants, each with the climatology treated alike:
# a heat-driven forecast f(DHW) - f(0) against TOTAL observed bleaching
# b heat-driven forecast against observed heat-driven bleaching (main approach; must reproduce 08)
# c heat-driven forecast + zero-DHW baseline (site + ecoregion x month + mean year fixed effect + f(0) of the fit WITHOUT the survey's year) against total observed bleaching
#Usage: python 3_hindcast_validation/10_fixed_effect_variants.py -> model_outputs/v2_mixed/l5yo/t30/fe_variants_skill.csv; needs 07, 08

T=30
OUT=result_dir(T)
IM=Impact()
eps=validation_draws(IM)
S,DHW=load_surveys(T,"l5yo/survey_forecast_dhw_v2.parquet")
n,yr,reg,el=len(S),S.Date_Year.values,S.region.values.astype(str),S.elnino.values
models=IM.model_of(S.coord_id.values)
base=zero_dhw_baseline(S,loyo=True)
assert np.isfinite(base).all()
ph,pb,s={},{},{}
for l in LEADS:
	B=IM.bleach(realisations(DHW[l]),models,years=yr,eps=eps)
	ph[l],pb[l],s[l]=(B>=T).mean(1),((B+base[:,None])>=T).mean(1),B.mean(1)
C=climatology(IM,S,eps,[T],baseline=base)
total,heat=S.Percent_Bleached.values,S.heat_driven.values
VARIANTS={"a":(total,ph,s,C["p"][T],C["s"]),"b":(heat,ph,s,C["p"][T],C["s"]),"c":(total,pb,{l:s[l]+base for l in LEADS},C["p_baseline"][T],C["s"]+base)}
folds=loyo_masks(yr)
rows=[]
for v,(obs,p,sc,pc,c) in VARIANTS.items():
	y=obs>=T
	yes=lambda q:(q>=0.5,q>=k_tuned(q,y,reg,folds))
	rows+=survey_scores(y,yr,{"All":np.ones(n,bool)},{l:(sc[l],*yes(p[l])) for l in LEADS},(c,*yes(pc)),design="leaveout",variant=v)
	rows+=[r for r in timing_rows(reg,S.season.values,S.site.values,el,obs,sc,design="leaveout",variant=v)[0] if r["stratum"]=="All"]
R=pd.DataFrame(rows)
R.to_csv(OUT + "fe_variants_skill.csv",index=False)
Q=pd.read_csv(OUT + "skill_vs_clim.csv").query("stratum=='All'").set_index(["metric","lead"]).value
b=R[R.variant=="b"].set_index(["metric","lead"]).value
assert np.nanmax(np.abs(b-Q.reindex(b.index)))<1e-9,"variant b differs from 08"
print(R[R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2"])].pivot_table(index=["metric","variant"],columns="lead",values="value").round(2).to_string())
