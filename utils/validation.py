import numpy as np
import pandas as pd
from config import MODEL_DIR,N_REAL,NMEM,ELNINO_WINDOWS
from coracle_utils import provinces_for,location_regions
from impact import NO_BLEACHING,IMPACT_REGION,zero_dhw_baseline
from skillplots import leads

#Shared set-up of the bleaching hindcast validation (3_hindcast_validation/07-10): surveys, realisations and climatology
VALIDATION="data/bleach_validation/"
LEADS=[0]+list(leads)                 #0 = observed DHW
THRESHOLDS=[10,30]                    #% of colonies bleached
TESTS={"hindcast":"","leaveout":"l5yo/"}          #subfolder of the DHW product: forecast product as provided, leave-5-years-out bias adjustment
def result_dir(thr,test="leaveout"):
	return MODEL_DIR + TESTS[test] + ("" if thr==10 else "t" + str(thr) + "/")

def load_surveys(thr,dhw_file):
	"""Validation surveys of the provinces evaluated at a threshold with forecasts at every lead, and their member DHW {lead: (n, members)} (lead 0: observed)."""
	S=pd.read_csv(VALIDATION + "surveys_v2.csv",low_memory=False)
	X=pd.read_csv("data/excluded_surveys.csv")
	key=lambda d:list(zip(d.Site_ID.astype(float).astype(int),d.Date_Year.astype(int),d.Date_Month.astype(int)))
	S=S[~pd.Series(key(S),index=S.index).isin(set(key(X)))]
	S["region"]=S.coord_id.map(location_regions())
	S=S[~IMPACT_REGION.reindex(S.coord_id.values).isin(NO_BLEACHING).values&S.region.isin(provinces_for("Bleaching",thr))]
	F=member_dhw(dhw_file)
	S=S[S.survey.isin(F.dropna().index)&S.obs_cell.notna()].reset_index(drop=True)
	F=F.loc[S.survey]
	S["heat_driven"]=S.Percent_Bleached-zero_dhw_baseline(S)          #observed heat-driven bleaching, the quantity that is forecast
	return add_strata(S),{0:S.obs_cell.values[:,None],**{l:F[l].values for l in leads}}
def member_dhw(dhw_file):
	F=pd.read_parquet(VALIDATION + dhw_file)
	return F[F.member<NMEM].pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
def add_strata(S):
	"""El Nino flag, season (calendar year, southern hemisphere July - June by its second year) and site label of surveys."""
	t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
	return S.assign(elnino=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in ELNINO_WINDOWS],axis=0),
		season=S.Date_Year.values+((S.Latitude_Degrees.values<0)&(S.Date_Month.values>=7)),
		site=S.dataset.fillna("coracle").astype(str)+"_"+S.Site_ID.astype(str))

def validation_draws(IM):
	"""Parameter draws of the 1000 realisations (hindcast member x draw), the same for all validation scripts."""
	rng=np.random.default_rng(1)
	rng.standard_normal((N_REAL,2))          #discarded; keeps the random stream of the published results
	return IM.draws(N_REAL,rng)
def realisations(dhw):
	"""(n, members) or observed (n, 1) DHW -> (n, N_REAL), members cycling."""
	return dhw[:,np.arange(N_REAL)%NMEM] if dhw.shape[1]>1 else np.broadcast_to(dhw,(len(dhw),N_REAL))

_Z=None
def climatology(IM,S,eps,thresholds,before=None,baseline=None):
	"""Climatological bleaching forecast of surveys S: the observed DHW at the survey's location and calendar month in every other year of 1986-2025 (before=Y: only the years
	before Y) through the impact model (leave-one-year-out parameters; before: the parameters of IM).
	Returns p {threshold: fraction of year x draw realisations reaching it}, s (mean bleaching), s_all (the same incl. the survey's own year), n (years); with baseline (n,) also
	p_baseline, with the zero-DHW baseline added to every realisation."""
	global _Z
	if _Z is None:
		with np.load(VALIDATION + "survey_dhw_allyears.npz") as z:
			_Z=dict(years=z["years"],obs=z["obs"],index={(int(c),int(m)):i for i,(c,m) in enumerate(z["pairs"])})
	ix=np.array([_Z["index"][(int(c),int(m))] for c,m in zip(S.coord_id,S.Date_Month)])
	yr,models,n=S.Date_Year.values,IM.model_of(S.coord_id.values),len(S)
	p,pb={t:np.zeros(n) for t in thresholds},{t:np.zeros(n) for t in thresholds}
	tot,cnt,own_tot,own_cnt=[np.zeros(n) for _ in range(4)]
	for j,Y in enumerate(_Z["years"]):
		dhw=_Z["obs"][ix,j]
		i=np.flatnonzero(np.isfinite(dhw)&((yr!=Y)|(before is None)))
		if (before is not None and Y>=before) or not len(i):
			continue
		B=IM.bleach(np.broadcast_to(dhw[i][:,None],(len(i),N_REAL)),models[i],years=yr[i] if before is None else None,eps=eps)
		own=yr[i]==Y
		o,B_=i[~own],B[~own]
		for t in thresholds:
			p[t][o]+=(B_>=t).mean(1)
			if baseline is not None:
				pb[t][o]+=((B_+baseline[o,None])>=t).mean(1)
		tot[o]+=B_.mean(1)
		cnt[o]+=1
		own_tot[i[own]]+=B[own].mean(1)
		own_cnt[i[own]]+=1
	out=dict(p={t:p[t]/cnt for t in thresholds},s=tot/cnt,s_all=(tot+own_tot)/(cnt+own_cnt),n=cnt)
	if baseline is not None:
		out["p_baseline"]={t:pb[t]/cnt for t in thresholds}
	return out
