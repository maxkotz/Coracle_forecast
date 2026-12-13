import numpy as np
import pandas as pd
from config import SPEC,MODEL_DIR,N_REAL

#Heat-driven bleaching (% of colonies) from DHW with the impact models of 2_impact_models/ (model_outputs/<spec>/params.csv, vcov_<model>.csv), one model per coral reef province:
#linear f = b DHW or sigmoid f = A / (1 + exp(-(DHW - x0) / s)); heat-driven bleaching = f(DHW) - f(0).
#Leave-one-year-out: the parameters fitted without the survey's year (a year absent from a model's data: the full fit).
#Uncertainty: draws() gives perturbations from the covariance of the full fit, one per realisation, added to the central or leave-one-year-out parameters: on b (linear), on
#(logit(A / 100), x0, log s) with the delta-method covariance (sigmoid), so that 0 < A < 100 and s > 0; a central A at its bound of 100 stays 100.

#Coral reef provinces without a bleaching forecast and validation (see config.FORECAST_PROVINCES)
NO_BLEACHING={"No_model","Red_Sea","Central_Pacific"}
_loc=pd.read_csv("data/location_regions.csv").set_index("coord_id").ECOREGION
_ir=pd.read_csv("data/impact_regions.csv").set_index("ECOREGION").impact_region
IMPACT_REGION=_loc.map(_ir)

def logistic(D,A,x0,s):
	return A/(1+np.exp(-(D-x0)/s))

class Impact:
	def __init__(self,spec=SPEC):
		"""spec: model folder, v2_mixed (all data) or pastmix_<year> (surveys before that year only)."""
		d="model_outputs/" + spec + "/"
		P=pd.read_csv(d + "params.csv")
		self.form,self.full,self.loyo,self.vcov={},{},{},{}
		for m,g in P.groupby("model"):
			form=g.form.iloc[0]
			cols=["b"] if form=="linear" else ["A","x0","s"]
			self.form[m]=form
			self.full[m]=g.loc[g.held_out=="full",cols].values[0]
			self.loyo[m]={int(h):r[cols].values.astype(float) for h,r in g[g.held_out!="full"].set_index("held_out").iterrows()}
			names=["DHW"] if form=="linear" else ["A","x0","s"]
			V=pd.read_csv(d + "vcov_" + m + ".csv",index_col=0).loc[names,names].values
			if form=="sigmoid":
				A,_,sg=self.full[m]
				J=np.diag([0.0 if A>=100 else 1/(A*(1-A/100)),1.0,1/sg])
				V=J@V@J
			self.vcov[m]=V

	def model_of(self,coord_id):
		"""Model name (coral reef province) per location, "None" without a bleaching forecast."""
		r=IMPACT_REGION.reindex(np.asarray(coord_id)).values
		return np.array(["None" if m in NO_BLEACHING else m for m in r],dtype=object)

	def params(self,model,years=None):
		"""Central parameters, shape (n, k): full fit (years None) or leave-one-year-out per year."""
		if years is None:
			return self.full[model][None,:]
		return np.stack([self.loyo[model].get(int(y),self.full[model]) for y in years])

	def draws(self,n,rng):
		"""Parameter perturbations per model, shape (n, k)."""
		return {m:rng.multivariate_normal(np.zeros(len(self.full[m])),V,size=n) for m,V in self.vcov.items()}

	def _perturb(self,model,theta,e):
		if self.form[model]!="sigmoid":
			return theta+e
		A=np.clip(theta[...,0],1e-6,100)
		with np.errstate(divide="ignore"):
			A1=np.where(A>=100,100.0,100/(1+np.exp(-(np.log(A/100)-np.log1p(-np.minimum(A,100-1e-9)/100)+e[...,0]))))
		return np.stack(np.broadcast_arrays(A1,theta[...,1]+e[...,1],np.exp(np.log(np.maximum(theta[...,2],1e-6))+e[...,2])),axis=-1)

	def _f(self,model,theta,D):
		if self.form[model]=="linear":
			return theta[...,0]*D
		A=np.clip(theta[...,0],0,100)
		x0=theta[...,1]
		s=np.maximum(theta[...,2],0.1)
		return logistic(D,A,x0,s)-logistic(0,A,x0,s)

	def f0(self,model,theta):
		"""Bleaching at zero DHW of the fitted curve."""
		return 0.0 if self.form[model]=="linear" else float(logistic(0,np.clip(theta[0],0,100),theta[1],max(theta[2],0.1)))

	def bleach(self,dhw,models,years=None,eps=None):
		"""Heat-driven bleaching (not clipped; NaN for model "None"). dhw: (n,) or (n, r); models: (n,) names (model_of); years: (n,) survey years for leave-one-year-out
		parameters, None = full fit; eps: draws(), used when dhw is (n, r) with r realisations (realisation j = draw j)."""
		dhw=np.asarray(dhw,dtype=float)
		models=np.asarray(models)
		out=np.full(dhw.shape,np.nan)
		for m in np.unique(models):
			if m=="None":
				continue
			i=np.flatnonzero(models==m)
			th=self.params(m,None if years is None else np.asarray(years)[i])
			th=np.broadcast_to(th,(len(i),th.shape[1]))
			D=dhw[i]
			if D.ndim==1:
				out[i]=self._f(m,th,D)
			else:
				out[i]=self._f(m,self._perturb(m,th[:,None,:],eps[m][None,:D.shape[1],:]) if eps is not None else th[:,None,:],D)
		return out

#### Forecast products ####
def forecast_draws(IM):
	"""Parameter draws of the 1000 realisations, the same in every forecast product."""
	return IM.draws(N_REAL,np.random.default_rng(42))
def fraction_reaching(IM,dhw,models,eps,thresholds):
	"""Fraction of the realisations (columns of dhw) with heat-driven bleaching >= each threshold: {threshold: (n,)}."""
	B=np.clip(IM.bleach(dhw,models,eps=eps),0,100)
	return {t:(B>=t).mean(1) for t in thresholds}
def tuned_k_file(thr,folds=False):
	return MODEL_DIR + ("" if thr==10 else "t" + str(thr) + "/") + "bleaching_agreement_k_regional" + ("" if folds else "_allyears") + ".csv"
def tuned_k(thr,lead=None):
	"""Tuned k of the bleaching forecast at a threshold (%), Series by (province, lead) or by province at one lead (0 = observed DHW)."""
	k=pd.read_csv(tuned_k_file(thr)).set_index(["group","lead"]).k
	return k if lead is None else k.xs(lead,level="lead")

_KD=None
def k_of(var,thr,region,lead):
	"""Tuned k per location; lead 0 = observed DHW (DHW itself: 0.5, a single observed value)."""
	global _KD
	if var=="Bleaching":
		return pd.Series(region).map(tuned_k(thr,lead)).values.astype(float)
	if lead==0:
		return np.full(len(region),0.5)
	if _KD is None:
		_KD=pd.read_csv("model_outputs/dhw_k_regional_allyears.csv").set_index(["threshold","lead","group"]).k
	return pd.Series(region).map(_KD[(thr,lead)]).values.astype(float)

#### Validation surveys ####
def zero_dhw_baseline(S,loyo=False,min_years=3):
	"""Bleaching of surveys expected at zero DHW: site + ecoregion x calendar-month + mean year fixed effect + f(0) of the province's impact model. loyo=False: full fit, own site effect
	only for sites fitted on >= min_years years (an effect from one or two years absorbs those years' anomaly), otherwise the mean of its ecoregion; loyo=True: fit without the survey's
	year, own site effect wherever there is one. Fallback: province mean. The fixed effects are identified up to constants that cancel in the sum.
	S: Site_ID, Ecoregion_Name, Date_Year, Date_Month, coord_id. NaN where the province has no bleaching model."""
	IM=Impact()
	models=IM.model_of(S.coord_id.values)
	F=pd.read_csv(MODEL_DIR + "fixed_effects.csv.gz",dtype={"level":str,"held_out":str})
	site=S.Site_ID.astype("Int64").astype(str).values
	eco=S.Ecoregion_Name.astype(str).values
	ecomonth=(S.Ecoregion_Name.astype(str)+"_"+S.Date_Month.astype(int).astype(str)).values
	site_eco=pd.Series(eco,index=site).groupby(level=0).first()
	if loyo:
		own_ok=np.ones(len(S),bool)
		fits=S.Date_Year.astype(int).astype(str).values
	else:
		ny=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False,usecols=["Site_ID","Date_Year"]).groupby("Site_ID").Date_Year.nunique()
		ny.index=pd.Index(ny.index).astype("Int64").astype(str)
		own_ok=pd.Series(site).map(ny).fillna(0).values>=min_years
		fits=np.full(len(S),"full")
	out=np.full(len(S),np.nan)
	for (m,h),i in pd.Series(np.arange(len(S))).groupby([models,fits]):
		i=i.values
		f=F[(F.model==m)&(F.held_out==h)]
		if m=="None" or not len(f):
			continue
		fs=f[f.fe=="Site_ID"].set_index("level").value
		fe=f[f.fe=="Ecoregion_Name^Date_Month"].set_index("level").value
		fy=f[f.fe=="Date_Year"].value.mean()
		own=pd.Series(site[i]).map(fs).values
		em=pd.Series(eco[i]).map(fs.groupby(site_eco.reindex(fs.index).values).mean()).values
		s=np.where(own_ok[i]&np.isfinite(own),own,np.where(np.isfinite(em),em,fs.mean()))
		e=pd.Series(ecomonth[i]).map(fe).values
		e=np.where(np.isfinite(e),e,fe.mean())
		out[i]=s+e+fy+IM.f0(m,IM.full[m] if h=="full" else IM.params(m,[h])[0])
	return out
