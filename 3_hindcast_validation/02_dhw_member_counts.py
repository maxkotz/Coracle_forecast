import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from coracle_utils import *

#Number of hindcast members (0-24) with DHW >= 4 and >= 8 per initialisation, lead month and location (255 = missing), for all initialisations of one year.
#Usage (HPC): python 3_hindcast_validation/02_dhw_member_counts.py <year> [fit=<end year>|l5yo] -> OUT_DIR/skill/[l5yo/|expanding/fit_2002-<end>/]cell_counts/cell_counts<4|8>_<year>.npz
# fit: the hindcasts with the bias adjustment fitted without the forecast year (default: the operational product)

year,fit=sys.argv[1],fit_arg(sys.argv[2:])
ids=load_observed_dhw().coord_id.values
out=OUT_DIR + "skill/" + skill_sub(fit) + "cell_counts/"
os.makedirs(out,exist_ok=True)
done,counts=[],{4:[],8:[]}
for init in [i for i in available_inits(fit) if i[:4]==year]:
	A=load_forecast_dhw(init,ids,fit)
	missing=~np.isfinite(A).all(0)
	for t in counts:
		c=(A>=t).sum(0).astype(np.uint8)
		c[missing]=255
		counts[t].append(c)
	done.append(init)
	print(init,flush=True)
for t,c in counts.items():
	np.savez_compressed(out + "cell_counts" + str(t) + "_" + year + ".npz",inits=np.array(done),counts=np.stack(c),coord_id=ids)
