import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
from coracle_utils import *

#Forecast DHW at the bleaching validation surveys: for every survey and lead month 1-7 the DHW of the survey month forecast lead-1 months earlier (members 0-24).
#Usage (HPC): python 3_hindcast_validation/06_survey_forecast_dhw.py fit=main|l5yo|<end year> -> OUT_DIR/bleach_validation/ survey_forecast_dhw_v2.parquet (main: the operational
#product), l5yo/survey_forecast_dhw_v2.parquet (leave-5-years-out bias adjustment), expanding/survey_forecast_dhw_fit_2002-<end>.parquet (past-only bias adjustment); needs 05

fit=fit_arg(sys.argv[1:])
V=OUT_DIR + "bleach_validation/"
P=pd.read_csv(V + "surveys_v2.csv",low_memory=False,usecols=["survey","coord_id","Date_Year","Date_Month"])
P["target"]=pd.PeriodIndex.from_fields(year=P.Date_Year,month=P.Date_Month,freq="M")
by_target={t:g[["survey","coord_id"]] for t,g in P.groupby("target")}
rows=[]
for init in available_inits(fit):
	need={l:by_target[pd.Period(init,"M")+l-1] for l in range(1,8) if pd.Period(init,"M")+l-1 in by_target}
	if not need:
		continue
	cells=np.unique(np.concatenate([g.coord_id.values for g in need.values()]))
	F=ds.dataset(dhw_dir(fit) + "initialization=" + init).to_table(columns=["coord_id","member","lead_month","dhw"],
		filter=ds.field("coord_id").isin(cells)&(ds.field("member")<NMEM)&ds.field("lead_month").isin(list(need))).to_pandas()
	for l,g in need.items():
		rows.append(g.merge(F[F.lead_month==l].drop(columns="lead_month"),on="coord_id",how="left").assign(lead_month=l,init=init))
F=pd.concat(rows,ignore_index=True)
name="survey_forecast_dhw_v2" if fit is None else "l5yo/survey_forecast_dhw_v2" if fit=="l5yo" else "expanding/survey_forecast_dhw_fit_2002-" + str(fit)
os.makedirs(os.path.dirname(V + name),exist_ok=True)
F.to_parquet(V + name + ".parquet",index=False)
print(name,":",len(P),"surveys,",int((F.dropna(subset=["dhw"]).groupby("survey").lead_month.nunique()==7).sum()),"with forecasts at all leads")
