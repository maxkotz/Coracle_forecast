import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from impact import Impact
from skilltests import tune_k
from validation import *

#Bleaching forecasts at the validation surveys and tuned k. For every survey and lead (0 = observed DHW, 1-7 = members 0-24) the 1000 realisations (member x impact-parameter
#draw around the leave-one-year-out parameters of the survey's year) give p = fraction of realisations with heat-driven bleaching >= threshold (10 / 30%) and s = mean
#heat-driven bleaching. A yes forecast is p >= 0.5 (50% rule) or p >= k (tuned rule): k per coral reef province and lead so that the number of predicted events equals the
#number observed, from all other years (leave-one-year-out, for the validation) and from all years (used by the forecast).
#Two DHW products: the hindcasts of the operational product (model_outputs/v2_mixed/[t30/]; its all-years k is the forecast rule) and the leave-5-years-out bias adjustment
#(l5yo/[t30/]; leave-out test).
#Usage: python 3_hindcast_validation/07_bleaching_forecasts.py -> survey_prob.parquet, bleaching_agreement_k_regional[_allyears].csv

IM=Impact()
eps=validation_draws(IM)
for test,sub in TESTS.items():
	S,DHW=load_surveys(10,sub + "survey_forecast_dhw_v2.parquet")
	models,years=IM.model_of(S.coord_id.values),S.Date_Year.values
	p,s={T:{} for T in THRESHOLDS},{}
	for l in LEADS:
		B=IM.bleach(realisations(DHW[l]),models,years=years,eps=eps)
		s[l]=B.mean(1)
		for T in THRESHOLDS:
			p[T][l]=(B>=T).mean(1)
	for T in THRESHOLDS:
		m=S.region.isin(provinces_for("Bleaching",T)).values
		P=S.loc[m,["survey","Date_Year","Date_Month","region","heat_driven","Percent_Bleached","elnino"]].assign(y=S.heat_driven[m]>=T,
			**{"p_" + str(l):p[T][l][m] for l in LEADS},**{"s_" + str(l):s[l][m] for l in LEADS})
		out=result_dir(T,test)
		os.makedirs(out,exist_ok=True)
		P.to_parquet(out + "survey_prob.parquet",index=False)
		folds,full=[],[]
		for g,d in P.groupby("region"):
			for l in LEADS:
				q,y,yr=d["p_" + str(l)].values,d.y.values,d.Date_Year.values
				full.append(dict(group=g,lead=l,k=tune_k(q,y)))
				folds+=[dict(group=g,lead=l,held_out_year=Y,k=tune_k(q[yr!=Y],y[yr!=Y])) for Y in np.unique(yr)]
		pd.DataFrame(folds).sort_values(["lead","group","held_out_year"],kind="stable").to_csv(out + "bleaching_agreement_k_regional.csv",index=False)
		full=pd.DataFrame(full)
		full.to_csv(out + "bleaching_agreement_k_regional_allyears.csv",index=False)
		print(test,">=",T,"%:",len(P),"surveys,",int(P.y.sum()),"events; k from all years\n",full.pivot(index="group",columns="lead",values="k").to_string(),flush=True)
