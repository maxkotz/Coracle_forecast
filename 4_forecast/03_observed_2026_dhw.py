import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import pandas as pd
from coracle_utils import *

#Observed monthly maximum DHW since May 2026 at all locations (press maps and country table).
#Usage (HPC, after 3_hindcast_validation/01): python 4_forecast/03_observed_2026_dhw.py -> OUT_DIR/obs_dhw_2026.parquet (coord_id, month, dhw)

O=load_observed_dhw().sel(month=slice("2026-05-01",None)).transpose("coord_id","month")
O.to_dataframe(name="dhw").reset_index()[["coord_id","month","dhw"]].to_parquet(OUT_DIR + "obs_dhw_2026.parquet",index=False)
