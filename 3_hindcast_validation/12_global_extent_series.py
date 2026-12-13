import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import glob
import numpy as np
import pandas as pd
from coracle_utils import *

#Figure 1a: % of reef area of the forecast provinces with DHW >= 4 / 8, forecast (at least 13 of the 25 members) by every initialisation since 1985 and observed.
#Usage (HPC): python 3_hindcast_validation/12_global_extent_series.py -> OUT_DIR/skill/global_extent_by_init.csv; needs 01, 02

O=load_observed_dhw().load()
ids=O.coord_id.values
cells=forecast_cells(ids,location_regions().reindex(ids).values)
w=reef_weights(ids)
observed={pd.Timestamp(m).to_period("M"):O.sel(month=m).values for m in O.month.values}
rows=[]
for t in (4,8):
	for f in sorted(glob.glob(OUT_DIR + "skill/cell_counts/cell_counts" + str(t) + "_*.npz")):
		Z=np.load(f)
		assert (Z["coord_id"]==ids).all()
		for init,C in zip(Z["inits"],Z["counts"]):
			init=pd.Period(init,"M")
			for l in range(7):
				o=observed.get(init+l)          #None: month not yet observed
				v=cells&(C[l]!=255)&(np.isfinite(o) if o is not None else True)
				if not v.any():
					continue
				a=w[v]/w[v].sum()
				rows.append(dict(init=init.to_timestamp(),lead_month=l+1,target=(init+l).to_timestamp(),threshold=t,n=int(v.sum()),area_km2=w[v].sum(),
					fc_pct=100*a@(C[l][v]>=13),obs_pct=100*a@(o[v]>=t) if o is not None else np.nan))
pd.DataFrame(rows).to_csv(OUT_DIR + "skill/global_extent_by_init.csv",index=False)
