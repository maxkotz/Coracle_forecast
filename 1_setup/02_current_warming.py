import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import pandas as pd
from coracle_utils import load_GMT,smooth_GMT

#Current global warming removed in the counterfactual: 9-year smoothed ERA5 global temperature at the end of the record (smoothed with data up to that year only) minus the
#1940-1969 mean. The forecasts use 2025 (config.WARMING_YEAR).
#Usage: python 1_setup/02_current_warming.py -> data/dGMT.csv

GMT=load_GMT()
reference=GMT[GMT.year<1970].mean()
out=pd.DataFrame([dict(end_year=y,GMT_raw_anom=float(GMT.sel(year=y)-reference),dGMT=float(smooth_GMT(GMT[GMT.year<=y])[-1]-reference)) for y in (2024,2025)])
out.to_csv("data/dGMT.csv",index=False)
print(out.round(3).to_string(index=False))
