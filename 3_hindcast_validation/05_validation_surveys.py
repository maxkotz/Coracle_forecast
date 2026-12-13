import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from coracle_utils import *

#Bleaching validation surveys: every survey of the benchmark panel (data/benchmark_bleaching_panel_v2.csv) with the observed DHW at its forecast location in the survey month,
#and the observed DHW at all surveyed locations and calendar months in every year 1986-2025 (climatological forecast).
#Usage (HPC): python 3_hindcast_validation/05_validation_surveys.py -> OUT_DIR/bleach_validation/surveys_v2.csv, survey_dhw_allyears.npz

OUT=OUT_DIR + "bleach_validation/"
os.makedirs(OUT,exist_ok=True)
P=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False).astype({"Date_Month":int,"Date_Year":int})
P=P.drop(columns="region").rename(columns={"DHW":"DHW_panel"}).rename_axis("survey").reset_index()
O=load_observed_dhw()
months=pd.DatetimeIndex(O.month.values).to_period("M")
def observed(coord_id,year,month):
	i=months.get_indexer(pd.PeriodIndex.from_fields(year=year,month=month,freq="M"))
	j=O.get_index("coord_id").get_indexer(coord_id)
	return np.where((i>=0)&(j>=0),O.values[i,j],np.nan)
P["obs_cell"]=observed(P.coord_id,P.Date_Year.values,P.Date_Month.values)
P.to_csv(OUT + "surveys_v2.csv",index=False)
print(len(P),"surveys; correlation of the panel DHW with the DHW at the forecast location:",round(P[["DHW_panel","obs_cell"]].corr().iloc[0,1],3))
pairs=P[["coord_id","Date_Month"]].drop_duplicates().astype(int).sort_values(["coord_id","Date_Month"]).values
years=np.arange(1986,2026)
obs=np.stack([observed(pairs[:,0],np.full(len(pairs),y),pairs[:,1]) for y in years],axis=1).astype(np.float32)
np.savez_compressed(OUT + "survey_dhw_allyears.npz",pairs=pairs,years=years,obs=obs)
