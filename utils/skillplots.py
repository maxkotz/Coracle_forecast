import numpy as np
import pandas as pd
from config import MODEL_DIR

#Lead months, names and colours of the coral reef provinces shared by the figures and tables
leads=np.arange(1,8)
regions=["GBR","Caribbean","NW_Pacific","Coral_Triangle","Western_Indian_Ocean"]          #forecast provinces, figure order
rlab={"Caribbean":"Tropical Atlantic","Western_Indian_Ocean":"Western Indian Ocean","Coral_Triangle":"Coral Triangle",
	"GBR":"Great Barrier Reef","Central_Pacific":"Central Pacific",
	"NW_Pacific":"NW Pacific","Red_Sea":"Red Sea & Arabia"}
rcol={"GBR":"#e87ba4","Caribbean":"#2a78d6","NW_Pacific":"#8c6d31","Coral_Triangle":"#eb6834",
	"Central_Pacific":"#6250d6","Western_Indian_Ocean":"#1baf7a","Red_Sea":"#d4a017"}

def load_skill(variable,test):
	"""Skill scores of 3_hindcast_validation/ (04, 08, 09) for "dhw4", "bleaching10" or "bleaching30" in the hindcast test "pastonly" or "leaveout"."""
	if variable=="dhw4":
		f="data/skill/dhw4/skill_" + test + ".csv"
	elif test=="pastonly":
		f="model_outputs/past_only/t" + variable[9:] + "/skill_vs_clim.csv"
	else:
		f=MODEL_DIR + "l5yo/" + ("" if variable=="bleaching10" else "t30/") + "skill_vs_clim.csv"
	T=pd.read_csv(f)
	return T[T.design==test]
