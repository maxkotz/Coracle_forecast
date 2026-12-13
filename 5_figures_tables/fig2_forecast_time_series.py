import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,FIG_FORECAST,apply as apply_figstyle
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from config import LATEST_INIT,SPEC
from coracle_utils import provinces_for,load_forecast_series
from skillplots import rlab
apply_figstyle()

#Figure 2: forecast of severe bleaching (>= 30%) for the 2026/27 El Nino, and the same figure for bleaching >= 10% (Extended Data). Global (all five forecast provinces) and per
#province, % of reef area: latest forecast (red) and observed 2026 up to the month before it (black), with the tuned k (solid) and the 50% rule (dashed); observed 2015/16 and
#2023/24 on the same calendar (tuned k). Observed = bleaching modelled from the observed DHW. Grey background: forecast period.
#Usage: python 5_figures_tables/fig2_forecast_time_series.py [init] -> FIG_FORECAST/nino_forecast_bleaching_k[_high]_paper.{png,pdf}

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
DASH=(0,(3,1.5))
FCOL="#d62828"
OCOL={2015:"#a3b8cc",2023:"#4f6d8a",2026:"#1a1a1a"}
ORDER=["Global","Caribbean","NW_Pacific","Western_Indian_Ocean","Coral_Triangle","GBR"]
LAB=dict(rlab,Global="Global")
X0=pd.Timestamp("2026-05-01")
F_all=load_forecast_series(INIT).query("scenario=='fact' and variable=='Bleaching'")
P_all=pd.concat([pd.read_csv("data/hindcast_event_" + str(y) + "_" + SPEC + ".csv").query("kind=='observed' and variable=='Bleaching' and rule=='k'").assign(year=y) for y in (2015,2023)])
P_all["month"]=[(pd.Period(m,"M")+12*(2026-y)).to_timestamp() for m,y in zip(P_all.month,P_all.year)]          #on the 2026/27 calendar
O_all=pd.read_csv("data/obs_cf_2026_" + SPEC + ".csv",parse_dates=["month"]).query("scenario=='fact' and variable=='Bleaching'")
W0,W1=F_all.month.min(),F_all.month.max()
X1=P_all.month.max()

for thr,ylabel,suffix in [(30,"Share of reef area at risk of severe bleaching (%)","_high"),(10,"Share of reef area at risk of bleaching ≥ 10% (%)","")]:
	F=F_all[F_all.threshold==thr]
	P=P_all[P_all.threshold==thr]
	O=O_all[(O_all.threshold==thr)&(O_all.month<W0)]
	regions=[r for r in ORDER if r=="Global" or r in provinces_for("Bleaching",thr)]
	fig,axs=plt.subplots(2,3,figsize=(WIDTH,4.3),sharex=True,sharey=True,gridspec_kw=dict(hspace=0.32,wspace=0.1,left=0.075,right=0.99,top=0.95,bottom=0.12))
	for i,(ax,reg) in enumerate(zip(axs.flat,regions)):
		ax.axvspan(W0-pd.Timedelta(days=15),W1+pd.Timedelta(days=15),color="#f0f0f0",lw=0,zorder=0)
		for y in (2015,2023):
			o=P[(P.region==reg)&(P.year==y)].sort_values("month")
			ax.plot(o.month,o.pct,color=OCOL[y],lw=1.1,solid_capstyle="round",zorder=2)
		for rule,sty,z in [("k",dict(lw=1.5,solid_capstyle="round"),4),("p50",dict(lw=1.3,ls=DASH),3)]:
			f,o=[d[(d.region==reg)&(d.rule==rule)].sort_values("month") for d in (F,O)]
			ax.plot(f.month,f.pct,color=FCOL,zorder=z,**sty)
			ax.plot(list(o.month)+[f.month.iloc[0]],list(o.pct)+[f.pct.iloc[0]],color=OCOL[2026],zorder=z+1.5 if rule=="p50" else 5,**sty)          #joined to the first forecast month
		ax.set_title("     " + LAB[reg],loc="left",fontsize=8,fontweight="bold",pad=4)
		ax.text(0,1.0,"abcdef"[i],transform=ax.transAxes+matplotlib.transforms.ScaledTranslation(0,4/72,fig.dpi_scale_trans),fontweight="bold",fontsize=LETTER,ha="left",va="baseline")
		ax.set_xlim(X0-pd.Timedelta(days=12),X1+pd.Timedelta(days=12))
		ax.set_xticks(pd.date_range(X0,X1,freq="3MS"))
		ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b"))
		ax.set_ylim(-2,104)
		ax.set_yticks([0,25,50,75,100])
		ax.tick_params(length=2.5,width=0.6,color="black")
		ax.spines[["top","right"]].set_visible(False)
		ax.spines[["left","bottom"]].set_color("black")
		ax.spines[["left","bottom"]].set_linewidth(0.6)
		ax.grid(axis="y",color="0.75",lw=0.5,ls=(0,(3,3)),zorder=1)
	fig.supylabel(ylabel,fontsize=7,x=0.012)
	h=[Line2D([],[],color=c,lw=w,ls=ls,label=l + r) for c,l in [(FCOL,"Forecast"),(OCOL[2026],"Observed 2026/27")] for w,ls,r in [(1.5,"-"," (tuned risk)"),(1.3,DASH," (50% risk)")]]
	h+=[Line2D([],[],color=OCOL[y],lw=1.1,label="Observed " + l + " (tuned risk)") for y,l in [(2023,"2023/24"),(2015,"2015/16")]]
	if len(regions)<axs.size:                #legend in the free slot, month labels on the panel above it
		last=axs.flat[len(regions)]
		last.axis("off")
		axs[0,-1].tick_params(labelbottom=True)
		last.legend(handles=h,loc="center left",frameon=False,handlelength=2.2,labelspacing=0.9)
	else:
		fig.legend(handles=h,loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(0.53,-0.025),handlelength=2.2,columnspacing=1.6)
	fn=FIG_FORECAST + "nino_forecast_bleaching_k" + suffix + "_paper"
	fig.savefig(fn + ".png",dpi=300,bbox_inches="tight")
	fig.savefig(fn + ".pdf",bbox_inches="tight")
	plt.close(fig)
	print("Saved",fn)
