import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from impact import Impact
from skilltests import survey_scores,timing_rows,k_tuned,loyo_masks,pvalue,yesno_metrics,ALPHA
from validation import *

#Bleaching hindcast skill, leave-out test: leave-5-years-out bias-adjusted DHW; impact models, k and climatology leave-one-year-out (07), at the validation surveys.
#Target: observed heat-driven bleaching (observed minus the zero-DHW baseline of the province's impact model).
#Climatology: observed DHW at the survey's location and calendar month in every other year through the impact model, with its own tuned k.
# 1 scores and tests (skilltests.py) for all surveys, El Nino / non-El Nino and each province -> skill_vs_clim.csv
# 2 temporal skill: SEDI within sites over seasons (the observed number of bleached seasons of each site called from the top of the predicted mean bleaching), pooled and per
#   province, against the seasons permuted (one order for all provinces) -> within_site_sedi.csv
#Usage: python 3_hindcast_validation/08_bleaching_skill_leaveout.py -> model_outputs/v2_mixed/l5yo/[t30/]; needs 07

NPERM_S=1000
IM=Impact()
eps=validation_draws(IM)

def site_sedi(D,f):
	"""Pooled within-site SEDI of scores f (rows of D sorted by site); ties at the cut share the remaining calls."""
	g=pd.factorize(D.site)[0]
	y=D.y.values
	key=g*1000.0+(100-f)
	ng=np.bincount(g)
	above=rankdata(key,method="min")-1-(np.cumsum(ng)-ng)[g]
	tied=rankdata(key,method="max")-rankdata(key,method="min")+1
	w=np.clip((np.bincount(g,weights=y)[g]-above)/tied,0,1)
	h,fa=(w*y).sum(),(w*~y).sum()
	return float(yesno_metrics(h,y.sum()-h,fa,(~y).sum()-fa)["sedi"])

for T in THRESHOLDS:
	OUT=result_dir(T)
	P=pd.read_parquet(OUT + "survey_prob.parquet")
	S=add_strata(pd.read_csv(VALIDATION + "surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey].reset_index())
	n,y,yr,reg,el=len(P),P.y.values,P.Date_Year.values,P.region.values.astype(str),P.elnino.values
	PROV=provinces_for("Bleaching",T)
	C=climatology(IM,S,eps,[T])
	pc=C["p"][T]
	k_clim=k_tuned(pc,y,reg,loyo_masks(yr))
	pd.DataFrame(dict(survey=P.survey.values,p_clim=pc,s_clim=C["s"],n_years=C["n"],yes_clim=pc>=k_clim,yes50_clim=pc>=0.5)).to_parquet(OUT + "clim_loyo_survey.parquet",index=False)

	#### 1 Scores and anomaly correlation ####
	K=pd.read_csv(OUT + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
	s={l:P["s_" + str(l)].values for l in LEADS}
	p={l:P["p_" + str(l)].values for l in LEADS}
	F={l:(s[l],p[l]>=0.5,p[l]>=K.reindex(list(zip(reg,np.full(n,l),yr))).values) for l in LEADS}
	strata={"All":np.ones(n,bool),"El Nino":el,"non-El Nino":~el,**{r:reg==r for r in PROV}}
	rows=survey_scores(y,yr,strata,F,(C["s"],pc>=0.5,pc>=k_clim),design="leaveout")
	rows+=timing_rows(reg,S.season.values,S.site.values,el,P.heat_driven.values,s,design="leaveout")[0]
	R=pd.DataFrame(rows)
	R.to_csv(OUT + "skill_vs_clim.csv",index=False)
	print(">=",T,"%:",n,"surveys")
	print(R[(R.stratum=="All")&R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2","freq_bias_P2"])].pivot_table(index="metric",columns="lead",values="value").round(2).to_string(),flush=True)

	#### 2 Temporal skill at individual sites ####
	D=pd.DataFrame({"region":reg,"season":S.season.values,"site":S.site.values,"obs":P.heat_driven.values,"clim":C["s_all"],**{"s_" + str(l):s[l] for l in LEADS}})
	D=D.groupby(["region","site","season"]).mean().reset_index().sort_values(["site","season"])
	D["y"]=D.obs>=T
	g=D.groupby("site").y
	D=D[(D.groupby("site").season.transform("nunique")>=2)&g.transform("any")&~g.transform("all")].reset_index(drop=True)
	gs,rs=pd.factorize(D.site)[0],pd.factorize(D.season)[0]
	rng=np.random.default_rng(16)
	perm=[rankdata(gs*10.0+rng.random(rs.max()+1)[rs],method="ordinal")-1 for b in range(NPERM_S)]          #seasons in a random order, the same for all sites
	rows=[]
	for r in ["All"]+PROV:
		m=np.ones(len(D),bool) if r=="All" else (D.region==r).values
		if not m.any():
			continue
		d=D[m]
		ev=d[d.y].groupby("season").size()
		for l in LEADS:
			f=D["s_" + str(l)].values
			v=site_sedi(d,f[m])
			q=pvalue(np.array([site_sedi(d,f[b][m]) for b in perm]),v,False)
			rows.append(dict(region=r,lead=l,metric="sedi_within_site",value=v,clim=site_sedi(d,d.clim.values),p_value=q,significant=bool(q<ALPHA and v>0),
				n_sites=d.site.nunique(),n_site_seasons=len(d),n_events=int(d.y.sum()),n_event_seasons=len(ev),max_season_share=ev.max()/ev.sum()))
	W=pd.DataFrame(rows)
	W.to_csv(OUT + "within_site_sedi.csv",index=False)
	print("SEDI within sites\n",W.pivot_table(index="region",columns="lead",values="value").round(2).to_string(),flush=True)
