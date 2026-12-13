import numpy as np
import pandas as pd

#Skill scores and significance tests of the hindcast validation, the same for DHW and bleaching and for both tests (past-only and leave-out).
#Scores per stratum and lead: ROC area (continuous score); SEDI, hit rate, false alarm rate, false alarm ratio and frequency bias of two yes/no rules (P1 = 50% rule, P2 = k
#tuned to a frequency bias of 1); anomaly correlation. Every cell / survey counts equally.
#Reference: the climatology with the same rule (P2: with its own tuned k). A forecast or climatology that never predicts an event cannot discriminate: SEDI 0, false alarm ratio
#1 - event frequency.
#Tests: forecast and climatology exchanged in a random half of the years, whole years together (paired permutation, DelSole & Tippett 2014); all 2^n swaps if at most NPERM,
#otherwise NPERM random ones. One-sided 5%: ROC, SEDI and hit rate higher, false alarm rate and ratio lower than the climatology. Frequency bias: two-sided different from 1
#(predicted and observed event counts exchanged), so significant = biased. Anomaly correlation: above zero, seasons / years of the forecast shuffled.
#Strata with fewer than MIN_YEARS years / seasons are not tested (significant = NaN): not even the most extreme swap would reach 5%.
NPERM=20000
ALPHA=0.05
MIN_YEARS=5

def yesno_metrics(h,m,fa,cn):
	"""Yes/no verification scores from contingency counts (scalars or arrays): hit rate H, false alarm ratio,
	false alarm rate F, frequency bias, Peirce skill score (H - F) and the Symmetric Extremal Dependence Index
	(SEDI; Ferro and Stephenson 2011), undefined where H or F is 0 or 1."""
	with np.errstate(divide="ignore",invalid="ignore"):
		H=h/(h+m)
		F=fa/(fa+cn)
		lH,lF,l1H,l1F=np.log(H),np.log(F),np.log(1-H),np.log(1-F)
		sedi=(lF-lH-l1F+l1H)/(lF+lH+l1F+l1H)
		return {"hit_rate":H,"false_alarm_ratio":fa/(h+fa),"false_alarm_rate":F,"freq_bias":(h+fa)/(h+m),
			"peirce":H-F,"sedi":np.where(np.isfinite(sedi),sedi,np.nan)}
def sedi(h,fa,npos,nneg):
	return yesno_metrics(h,npos-h,fa,nneg-fa)["sedi"]
def sedi0(h,fa,npos,nneg):
	"""SEDI with 0 (no skill) for a forecast that never predicts an event."""
	return np.where(np.asarray(h)+np.asarray(fa)==0,0.0,sedi(h,fa,npos,nneg))
def swaps(ny,seed=13):
	"""Swap indicators (permutation, year) and whether they are the complete set."""
	if 2**ny<=NPERM:
		return ((np.arange(2**ny)[:,None]>>np.arange(ny))&1).astype(float),True
	return (np.random.default_rng(seed).random((NPERM,ny))<0.5).astype(float),False
def pvalue(null,obs,exact):
	ok=np.isfinite(null)
	if not np.isfinite(obs) or not ok.any():
		return np.nan
	c=(null[ok]>=obs-1e-12).sum()
	return c/ok.sum() if exact else (c+1)/(ok.sum()+1)
def test_sedi(yf,yc,pn,flips,exact):
	"""yf, yc (year, [hits, false alarms]) of forecast and climatology, pn (year, [events, non-events]) -> SEDI, climatology SEDI, p (0 where no event is ever predicted)."""
	P,N=pn.sum(0)
	tf,tc=yf.sum(0),yc.sum(0)
	vf,vc=float(sedi0(*tf,P,N)),float(sedi0(*tc,P,N))
	d=flips@(yc-yf)
	null=sedi0(tf[0]+d[:,0],tf[1]+d[:,1],P,N)-sedi0(tc[0]-d[:,0],tc[1]-d[:,1],P,N)
	return vf,vc,pvalue(null,vf-vc,exact)
def far0(h,fa,npos,nneg):
	"""False alarm ratio with 1 - event frequency (no skill) for a forecast that never predicts an event."""
	yes=np.asarray(h)+np.asarray(fa)
	return np.where(yes==0,nneg/(npos+nneg),np.asarray(fa)/np.where(yes==0,1,yes))
RATES={"hit_rate":(1,lambda h,fa,P,N:h/P),"false_alarm_rate":(-1,lambda h,fa,P,N:fa/N),"false_alarm_ratio":(-1,far0)}     #sign: +1 higher is better
def test_rate(metric,yf,yc,pn,flips,exact):
	"""Hit rate (higher) or false alarm rate / ratio (lower than the climatology), as test_sedi."""
	sg,f=RATES[metric]
	P,N=pn.sum(0)
	tf,tc=yf.sum(0),yc.sum(0)
	vf,vc=float(f(*tf,P,N)),float(f(*tc,P,N))
	d=flips@(yc-yf)
	null=f(tf[0]+d[:,0],tf[1]+d[:,1],P,N)-f(tc[0]-d[:,0],tc[1]-d[:,1],P,N)
	return vf,vc,pvalue(sg*null,sg*(vf-vc),exact)
def test_bias(yf,pn,flips,exact):
	"""Two-sided p of frequency bias = 1: predicted and observed numbers of events exchanged in whole years."""
	d=yf.sum(1)-pn[:,0]
	return pvalue(np.abs((1-2*flips)@d),abs(d.sum()),exact)
def _roc_test(W,npairs,flips,exact):
	"""W[a][b] (year of event, year of non-event): Mann-Whitney wins of events scored by source a over non-events scored by source b."""
	S=[1-flips,flips]
	U=lambda s0,s1:sum(np.einsum("pi,ij,pj->p",A,W[a][b],B,optimize=True) for a,A in enumerate((s0,s1)) for b,B in enumerate((s0,s1)))/npairs
	vf,vc=W[0][0].sum()/npairs,W[1][1].sum()/npairs
	return float(vf),float(vc),pvalue(U(S[0],S[1])-U(S[1],S[0]),vf-vc,exact)
def test_roc(sf,sc,y,yi,ny,flips,exact):
	"""Scores of forecast and climatology, events y, year index yi -> ROC area, climatology ROC area, p."""
	W=[[np.zeros((ny,ny)) for _ in range(2)] for _ in range(2)]
	pos=np.flatnonzero(y)
	for b,sb in enumerate((sf,sc)):
		for j in range(ny):
			neg=np.sort(sb[~y&(yi==j)])
			if not len(neg):
				continue
			for a,sa in enumerate((sf,sc)):
				w=0.5*(np.searchsorted(neg,sa[pos],"left")+np.searchsorted(neg,sa[pos],"right"))
				W[a][b][:,j]=np.bincount(yi[pos],weights=w,minlength=ny)
	return _roc_test(W,float(y.sum())*float((~y).sum()),flips,exact)
def test_roc_hist(hf,hc,flips,exact):
	"""As test_roc from histograms (year, score bin, [non-event, event])."""
	H=[h.astype(float) for h in (hf,hc)]
	below=[np.cumsum(h[...,0],-1)-0.5*h[...,0] for h in H]
	W=[[H[a][...,1]@below[b].T for b in range(2)] for a in range(2)]
	return _roc_test(W,H[0][...,1].sum()*H[0][...,0].sum(),flips,exact)
def contingency(yes,y,yi,ny):
	return np.stack([np.bincount(yi[yes&y],minlength=ny),np.bincount(yi[yes&~y],minlength=ny)],1).astype(float)
def score_rows(base,yf,yc,pn,roc,flips,exact):
	"""Long-format rows (metric, value, clim, p_value, significant) from the per-year counts {"P1": 50% rule, "P2": tuned k} of forecast and climatology;
	roc = (value, clim, p)."""
	sig=lambda ok,need=MIN_YEARS:bool(ok) if len(pn)>=need else np.nan
	rows=[dict(base,metric="roc",value=roc[0],clim=roc[1],p_value=roc[2],significant=sig(roc[2]<ALPHA))]
	P=pn[:,0].sum()
	for r in ("P1","P2"):
		v,c,p=test_sedi(yf[r],yc[r],pn,flips,exact)
		rows.append(dict(base,metric="sedi_" + r,value=v,clim=c,p_value=p,significant=sig(p<ALPHA and v>0)))
		for k in RATES:
			v,c,p=test_rate(k,yf[r],yc[r],pn,flips,exact)
			rows.append(dict(base,metric=k + "_" + r,value=v,clim=c,p_value=p,significant=sig(p<ALPHA)))
		p=test_bias(yf[r],pn,flips,exact)
		rows.append(dict(base,metric="freq_bias_" + r,value=yf[r].sum()/P,clim=yc[r].sum()/P,p_value=p,significant=sig(p<ALPHA,MIN_YEARS+1)))
	return rows
def survey_scores(y,years,strata,F,C,**base):
	"""Bleaching at the validation surveys: F {lead: (score, yes 50% rule, yes tuned k)}, C (score, yes 50% rule, yes tuned k) of the climatology, strata {name: mask}."""
	rows=[]
	for st,m in strata.items():
		if not y[m].any() or y[m].all():
			continue
		uy,yi=np.unique(years[m],return_inverse=True)
		flips,exact=swaps(len(uy))
		pn=np.stack([np.bincount(yi,weights=y[m],minlength=len(uy)),np.bincount(yi,weights=~y[m],minlength=len(uy))],1)
		ct=lambda a,b:{"P1":contingency(a[m],y[m],yi,len(uy)),"P2":contingency(b[m],y[m],yi,len(uy))}
		yc=ct(C[1],C[2])
		for l,(s,y1,y2) in F.items():
			ok=np.isfinite(s[m])
			assert ok.all(),"missing forecasts at lead " + str(l)
			rows+=score_rows(dict(base,stratum=st,lead=l,n=int(m.sum()),n_events=int(y[m].sum()),n_years=len(uy),
				eff_years=pn[:,0].sum()**2/(pn[:,0]**2).sum()),ct(y1,y2),yc,pn,
				test_roc(s[m],C[0][m],y[m],yi,len(uy),flips,exact),flips,exact)
	return rows

KGRID=np.round(np.arange(0.01,1.0001,0.01),2)
def tune_k(p,y):
	"""k whose number of forecast events (p >= k) is closest to the observed number (frequency bias 1); 0.5 without events."""
	return KGRID[np.argmin(np.abs((p[:,None]>=KGRID).sum(0)/y.sum()-1))] if y.sum()>0 else 0.5
def k_tuned(p,y,group,folds):
	"""k per survey, tuned per group (coral reef province) on the training surveys of its fold; folds = {year: (test mask, training mask)}."""
	k=np.full(len(p),0.5)
	for g in np.unique(group):
		for te,tr in folds.values():
			a,b=te&(group==g),tr&(group==g)
			if a.any():
				k[a]=tune_k(p[b],y[b])
	return k
def loyo_masks(years):
	return {Y:(years==Y,years!=Y) for Y in np.unique(years)}

#### Anomaly correlation of bleaching (timing) ####
#Province-season means of observed and predicted bleaching over the same surveys: site-seasons minus each site's mean (sites with >= 2 seasons), averaged per province-season
#(>= 10 surveys), province means removed, correlation pooled over the province-seasons. El Nino stratum: province-seasons with most surveys in the El Nino windows. Null: one
#permutation of the seasons for all provinces. Independent of the yes/no rule.
def timing_rows(region,season,site,el,obs,pred,nperm=5000,**base):
	"""pred {lead: predicted bleaching}; returns rows metric anom_corr and the province-season series."""
	D=pd.DataFrame(dict(region=region,season=season,site=site,el=np.asarray(el,float),obs=obs,**{"s_" + str(l):v for l,v in pred.items()}))
	while len(D):
		keep=(D.groupby(["region","season"]).obs.transform("size")>=10)&(D.groupby("site").season.transform("nunique")>=2)
		if keep.all():
			break
		D=D[keep]
	V=["obs"]+["s_" + str(l) for l in pred]
	SS=D.groupby(["region","site","season"])[V].mean()
	SS=SS-SS.groupby(level="site").transform("mean")
	RS=SS.groupby(level=["region","season"]).mean()
	RS["el_frac"]=D.groupby(["region","season"]).el.mean().reindex(RS.index)
	RS=RS.reset_index()
	A=RS[V]-RS.groupby("region")[V].transform("mean")
	rng=np.random.default_rng(15)
	rows=[]
	for st,m in {"All":np.ones(len(RS),bool),"El Nino":(RS.el_frac>=0.5).values,"non-El Nino":(RS.el_frac<0.5).values}.items():
		if m.sum()<4:
			continue
		ur,ri=np.unique(RS.region.values[m],return_inverse=True)
		us,si=np.unique(RS.season.values[m],return_inverse=True)
		perms=np.argsort(rng.random((nperm,len(us))),1)
		def grid(v):
			g=np.full((len(ur),len(us)),np.nan)
			g[ri,si]=v
			return g
		O=grid(A.obs.values[m])
		def corr(F):
			ok=np.isfinite(F)&np.isfinite(O)
			return np.corrcoef(F[ok],O[ok])[0,1] if ok.sum()>3 else np.nan
		for l in pred:
			F=grid(A["s_" + str(l)].values[m])
			v=float(corr(F))
			p=pvalue(np.array([corr(F[:,q]) for q in perms]),v,False)
			rows.append(dict(base,stratum=st,lead=l,metric="anom_corr",value=v,clim=0.0,p_value=p,significant=bool(p<ALPHA) if len(us)>=MIN_YEARS else np.nan,
				n_seasons=int(m.sum()),n_years=len(us)))
	return rows,RS
