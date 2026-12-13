import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import glob
import numpy as np
import pandas as pd
from coracle_utils import *
from skilltests import yesno_metrics

#Tuned k of the DHW forecast: a location is forecast to reach DHW >= 4 (8) when at least a fraction k of the members does, with k (steps of 1/25) per coral reef province and lead
#month such that the hindcasts predict as many events as observed (frequency bias 1; all cell-months to HINDCAST_END, each counted equally).
#Usage (HPC): python 3_hindcast_validation/03_dhw_tuned_k.py -> model_outputs/dhw_k_regional_allyears.csv; needs 01 and 02 of all years

O=load_observed_dhw()
ids=O.coord_id.values
region=location_regions().reindex(ids).values
cells=np.flatnonzero(forecast_cells(ids,region))
PROV=sorted(FORECAST_PROVINCES)
code=np.array([PROV.index(r) for r in region[cells]],dtype=np.int64)
O=O.values[:,cells]
index={m:i for i,m in enumerate(pd.DatetimeIndex(load_observed_dhw().month.values).to_period("M"))}
rows=[]
for t in (4,8):
	H=np.zeros((7,len(PROV),NMEM+1,2),np.int64)          #lead, province, number of members reaching the threshold, observed no / yes
	for f in sorted(glob.glob(OUT_DIR + "skill/cell_counts/cell_counts" + str(t) + "_*.npz")):
		Z=np.load(f)
		assert (Z["coord_id"]==ids).all()
		for init,C in zip(Z["inits"],Z["counts"]):
			for l in range(7):
				m=pd.Period(init,"M")+l
				if m>HINDCAST_END or m not in index:
					continue
				o,c=O[index[m]],C[l][cells]
				ok=(c!=255)&np.isfinite(o)
				H[l]+=np.bincount((code[ok]*(NMEM+1)+c[ok])*2+(o[ok]>=t),minlength=H[l].size).reshape(H[l].shape)
	for l in range(7):
		for p,name in enumerate(PROV):
			no,pos=H[l,p].T
			if pos.sum()==0:
				continue
			yes=np.cumsum((no+pos)[::-1])[::-1][1:]          #events predicted with at least 1, 2, ..., 25 members
			m=np.argmin(np.abs(yes/pos.sum()-1))+1
			s=yesno_metrics(pos[m:].sum(),pos[:m].sum(),no[m:].sum(),no[:m].sum())
			rows.append(dict(group=name,threshold=t,lead=l+1,k=m/NMEM,n_events=int(pos.sum()),n_cellmonths=int((no+pos).sum()),
				**{k:float(s[k]) for k in ["freq_bias","hit_rate","false_alarm_ratio","sedi"]}))
K=pd.DataFrame(rows)
K.to_csv("model_outputs/dhw_k_regional_allyears.csv",index=False)
print(K.pivot_table(index=["threshold","group"],columns="lead",values=["k","freq_bias"]).round(2).to_string())
