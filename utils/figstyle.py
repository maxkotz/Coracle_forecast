import os
import matplotlib
matplotlib.use("Agg")
from config import SPEC

#Figure style: Nature double-column width (183 mm), 7 pt text, 8 pt bold panel letters; figure folders
WIDTH=183/25.4
LETTER=8
FIG_VALIDATION="figs/hindcast_validation/" + SPEC + "/"
FIG_FORECAST="figs/Nino_forecast/" + SPEC + "/"
for _d in [FIG_VALIDATION + "skill",FIG_FORECAST]:
	os.makedirs(_d,exist_ok=True)

def apply():
	matplotlib.rcParams.update({"font.size":7,"axes.labelsize":7,"axes.titlesize":7,"xtick.labelsize":7,
		"ytick.labelsize":7,"legend.fontsize":7,"legend.title_fontsize":7})
