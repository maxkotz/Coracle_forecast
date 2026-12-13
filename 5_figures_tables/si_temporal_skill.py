import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from figstyle import WIDTH,LETTER,FIG_VALIDATION,apply as apply_figstyle
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from config import MODEL_DIR
from coracle_utils import provinces_for
from skillplots import leads,regions,rlab,rcol
apply_figstyle()

#SI: temporal skill, i.e. when rather than where: SEDI within single locations (DHW >= 4, per calendar month) or sites (bleaching, seasons), leave-out test. As many years are called
#as events were observed, from the highest forecast down. Pooled (black) and per province; filled = above zero (one-sided 5%, whole years / seasons permuted).
#Usage: python 5_figures_tables/si_temporal_skill.py -> FIG_VALIDATION/skill/temporal_skill.png

XO=-0.6
LO=MODEL_DIR + "l5yo/"
fig,axs=plt.subplots(1,3,figsize=(WIDTH,2.35),sharey=True)
for i,(ax,f,title,thr) in enumerate(zip(axs,["data/skill/dhw4/within_site_sedi.csv",LO + "within_site_sedi.csv",LO + "t30/within_site_sedi.csv"],
		["DHW ≥ 4 °C-weeks","Bleaching ≥ 10%","Bleaching ≥ 30%"],[4,10,30])):
	T=pd.read_csv(f)
	dhw=i==0
	X=leads if dhw else np.r_[0,leads]
	for g in [r for r in regions if r in provinces_for("DHW" if dhw else "Bleaching",thr)]+["All"]:
		d=T[T.region==g].set_index("lead").reindex(X)
		x=np.where(X==0,XO,X)
		c,lw=("k",1.8) if g=="All" else (rcol[g],1.0)
		ax.plot(x,d.value,color=c,lw=lw,zorder=3 if g=="All" else 2)
		ax.scatter(x,d.value,s=9,color=c,facecolors=np.where(d.significant.astype(bool),c,"white"),linewidths=0.8,zorder=5 if g=="All" else 4)
	ax.set_xticks(x)
	ax.set_xticklabels(["Obs." if v==0 else str(v) for v in X])
	ax.set_xlabel("Forecast lead month")
	ax.set_title(title,fontsize=7,pad=5)
	ax.axhline(0,color="0.6",lw=0.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.03,1.05,"abc"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
axs[0].set_ylim(min(0,axs[0].get_ylim()[0]),1.02)
axs[0].set_ylabel("SEDI within cells / sites over time")
fig.legend([Line2D([],[],color="k",lw=1.8)]+[Line2D([],[],color=rcol[r],lw=1.0) for r in regions]+[Line2D([],[],color="0.3",marker="o",ls="",ms=3,mfc=f,mew=0.8) for f in ("0.3","white")],
	["Pooled"]+[rlab[r] for r in regions]+["p < 0.05","Not significant"],
	frameon=False,loc="lower center",ncol=8,fontsize=6,handlelength=1.4,columnspacing=1.0)
fig.tight_layout(rect=(0,0.07,1,1),w_pad=1.0)
fn=FIG_VALIDATION + "skill/temporal_skill.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
