import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from impact import Impact
from skilltests import survey_scores,timing_rows,k_tuned
from validation import *

#Bleaching hindcast skill, past-only test: every test year Y of 2016-2024 is forecast with information from earlier years only: bias adjustment fitted on 2002-(Y-1) (06), impact
#models fitted on the surveys before Y with the form chosen on those surveys (2_impact_models/02, model_outputs/pastmix_<Y>/), k tuned on the surveys before Y and the
#climatology of the years before Y. Scores and tests: skilltests.py (9 years: all 512 year swaps), only for all surveys together: too few years with events within El Nino or
#non-El Nino periods. Design "leaveout_2016-2024": the leave-out test (08) on the same years.
#Usage: python 3_hindcast_validation/09_bleaching_skill_pastonly.py -> model_outputs/past_only/t<10|30>/skill_vs_clim.csv; needs 07, 08

OUT="model_outputs/past_only/"
TEST=range(2016,2025)
S,_=load_surveys(10,"survey_forecast_dhw_v2.parquet")
n,yr,reg,el=len(S),S.Date_Year.values,S.region.values.astype(str),S.elnino.values
season,site,obs=S.season.values,S.site.values,S.heat_driven.values

#### Forecasts and climatology of every test year ####
new=lambda kind=bool:np.full(n,np.nan) if kind is float else np.zeros(n,bool)
s,s_clim={l:new(float) for l in LEADS},new(float)
yes50,yes={T:{l:new() for l in LEADS} for T in THRESHOLDS},{T:{l:new() for l in LEADS} for T in THRESHOLDS}
yes50_clim,yes_clim={T:new() for T in THRESHOLDS},{T:new() for T in THRESHOLDS}
for Y in TEST:
	te,m=yr==Y,yr<=Y          #test surveys; test and training surveys
	t=te[m]
	fold={Y:(t,~t)}
	IM=Impact("pastmix_" + str(Y))
	eps=validation_draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	G=member_dhw("expanding/survey_forecast_dhw_fit_2002-" + str(Y-1) + ".parquet").reindex(S.survey)
	assert not G.isna().any(axis=None),"surveys without forecasts, fit 2002-" + str(Y-1)
	for l in LEADS:
		B=IM.bleach(realisations(G[l].values[m] if l else S.obs_cell.values[m][:,None]),models,eps=eps)
		s[l][te]=B.mean(1)[t]
		for T in THRESHOLDS:
			q=(B>=T).mean(1)
			yes50[T][l][te]=q[t]>=0.5
			yes[T][l][te]=(q>=k_tuned(q,obs[m]>=T,reg[m],fold))[t]
	C=climatology(IM,S[m],eps,THRESHOLDS,before=Y)
	s_clim[te]=C["s"][t]
	for T in THRESHOLDS:
		q=C["p"][T]
		yes50_clim[T][te]=q[t]>=0.5
		yes_clim[T][te]=(q>=k_tuned(q,obs[m]>=T,reg[m],fold))[t]
	print(Y,int(te.sum()),"surveys; events",{T:int((obs[te]>=T).sum()) for T in THRESHOLDS},flush=True)

#### Scores ####
for T in THRESHOLDS:
	os.makedirs(OUT + "t" + str(T),exist_ok=True)
	y=obs>=T
	def scores(m,F,C,design):
		strata={"All":np.ones(m.sum(),bool),"El Nino":el[m],"non-El Nino":~el[m]}
		return survey_scores(y[m],yr[m],strata,F,C,design=design)+timing_rows(reg[m],season[m],site[m],el[m],obs[m],{l:F[l][0] for l in LEADS},design=design)[0]
	m=np.isin(yr,TEST)&np.isin(reg,provinces_for("Bleaching",T))
	rows=scores(m,{l:(s[l][m],yes50[T][l][m],yes[T][l][m]) for l in LEADS},(s_clim[m],yes50_clim[T][m],yes_clim[T][m]),"pastonly")
	#Leave-out test on the same years (surveys with leave-5-years-out forecasts at every lead)
	LO=result_dir(T)
	Q=pd.read_parquet(LO + "survey_prob.parquet").set_index("survey").reindex(S.survey)
	C=pd.read_parquet(LO + "clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
	K=pd.read_csv(LO + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
	a=m&Q.p_0.notna().values
	Q,C=Q[a],C[a]
	F={l:(Q["s_" + str(l)].values,Q["p_" + str(l)].values>=0.5,Q["p_" + str(l)].values>=K.reindex(list(zip(reg[a],np.full(a.sum(),l),yr[a]))).values) for l in LEADS}
	rows+=scores(a,F,(C.s_clim.values,C.yes50_clim.values.astype(bool),C.yes_clim.values.astype(bool)),"leaveout_2016-2024")
	R=pd.DataFrame(rows)
	R.loc[R.stratum!="All",["p_value","significant"]]=np.nan
	R.to_csv(OUT + "t" + str(T) + "/skill_vs_clim.csv",index=False)
	print(">=",T,"%:",int(m.sum()),"surveys past-only,",int(a.sum()),"leave-out")
	print(R[(R.stratum=="All")&R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2","freq_bias_P2"])].pivot_table(index=["design","metric"],columns="lead",values="value").round(2).to_string(),flush=True)
