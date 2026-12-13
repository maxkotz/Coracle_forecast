import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,FIG_VALIDATION,apply as apply_figstyle
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from config import NINO_INITS,SPEC
from coracle_utils import provinces_for,load_forecast_series
from skillplots import rlab
apply_figstyle()

#SI: past El Ninos in the hindcasts, and the 2026/27 forecasts so far. % of reef area at risk of bleaching per month in every initialisation (red, dot = initialisation month) and
#estimated from the observed DHW (black), for moderate (>= 10%, including severe) and severe bleaching (>= 30%; "_high") with the tuned k and the 50% rule (p50).
#Usage: python 5_figures_tables/si_past_elnino.py -> FIG_VALIDATION/hindcast_events_bleaching_<k|p50>[_high].png

FCOL="#d62728"
LAB=dict(rlab,Global="Global")
EVENTS=[2015,2023,2026]
H,O,XR={},{},{}          #hindcasts / forecasts, observed, first and last month of the axis
for y in (2015,2023):
	T=pd.read_csv("data/hindcast_event_" + str(y) + "_" + SPEC + ".csv").query("variable=='Bleaching'")
	T["month"]=pd.PeriodIndex(T.month,freq="M").to_timestamp()
	H[y],O[y]=T[T.kind=="hindcast"],T[T.kind=="observed"]
	XR[y]=(O[y].month.min(),O[y].month.max())
H[2026]=pd.concat([load_forecast_series(i) for i in NINO_INITS]).query("variable=='Bleaching' and scenario=='fact'")
O[2026]=pd.read_csv("data/obs_cf_2026_" + SPEC + ".csv",parse_dates=["month"]).query("variable=='Bleaching' and scenario=='fact'")
XR[2026]=(pd.Timestamp("2026-05-01"),pd.Timestamp("2027-11-01"))          #as long as 2015/16

def panel(ax,y,thr,rule,reg,fmt):
	h,o=[d[(d.threshold==thr)&(d.rule==rule)&(d.region==reg)].sort_values("month") for d in (H[y],O[y])]
	for _,x in h.groupby("init"):
		ax.plot(x.month,x.pct,color=FCOL,lw=0.9,alpha=0.75)
		x=x[x.lead_month==1]
		ax.plot(x.month,x.pct,"o",color=FCOL,ms=2,mew=0)
	ax.plot(o.month,o.pct,color="black",lw=1.4,ls=(0,(3,1.5)),zorder=4)
	x0,x1=XR[y]
	ax.set_xlim(x0-pd.Timedelta(days=15),x1+pd.Timedelta(days=20))
	ax.set_xticks(pd.date_range(x0,x1-pd.DateOffset(months=2),freq="6MS"))          #no label at the right edge
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter(fmt))
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
	return " (n=" + format(int(o.nlocations.iloc[0]),",") + ")"

for rule in ("k","p50"):
	for thr,word,suffix in [(10,"moderate",""),(30,"severe","_high")]:
		regions=provinces_for("Bleaching",thr)
		nrow=(len(regions)+1)//2
		fig=plt.figure(figsize=(WIDTH,(2.4+1.65*nrow)*0.85))
		outer=gridspec.GridSpec(1,len(EVENTS),figure=fig,wspace=0.14,left=0.08,right=0.99,top=0.97,bottom=0.1)
		axes={}
		for h,y in enumerate(EVENTS):
			inner=gridspec.GridSpecFromSubplotSpec(1+nrow,2,subplot_spec=outer[h],height_ratios=[1.5]+[1]*nrow,hspace=0.45,wspace=0.12)
			ax=fig.add_subplot(inner[0,:])
			n=panel(ax,y,thr,rule,"Global","%b\n%Y")
			ax.set_ylim(-3,103)
			if h:
				ax.tick_params(labelleft=False)
			ax.text(0.02,0.95,"Global" + n,transform=ax.transAxes,va="top")
			ax.set_title(str(y) + "/" + str(y+1)[2:] + " El Niño" + (" (forecast)" if y==2026 else ""),fontsize=7,fontweight="bold")
			axes[("Global",h)]=ax
			for k,reg in enumerate(regions):
				ax=fig.add_subplot(inner[1+k//2,k%2])
				n=panel(ax,y,thr,rule,reg,"%b\n'%y")
				ax.set_ylim(-3,140)
				ax.set_yticks([0,25,50,75,100])
				ax.text(0.03,0.97,LAB[reg] + "\n" + n[1:],transform=ax.transAxes,va="top",fontsize=5.5)
				if k%2==1 or h:
					ax.tick_params(labelleft=False)
				elif k==0:
					ax.set_ylabel("Share of reef area at risk of " + word + " bleaching (%)")
				if k+2<len(regions):
					ax.tick_params(labelbottom=False)
				axes[(reg,h)]=ax
		order=[("Global",h) for h in range(len(EVENTS))]+[(r,h) for h in range(len(EVENTS)) for r in regions]
		for key,letter in zip(order,"abcdefghijklmnopqrstuvwxyz"):
			axes[key].text(-0.02,1.03,letter,transform=axes[key].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
		fig.legend(handles=[Line2D([],[],color=FCOL,lw=1.0,marker="o",ms=2.5,label="Hindcasts / forecasts (dot = initialisation month)"),
			Line2D([],[],color="black",lw=1.4,ls=(0,(3,1.5)),label="Estimated from observed SSTs")],loc="lower center",ncol=2,frameon=False,bbox_to_anchor=(0.5,0.0),handlelength=2.4,columnspacing=1.5)
		fn=FIG_VALIDATION + "hindcast_events_bleaching_" + rule + suffix + ".png"
		fig.savefig(fn,dpi=300,bbox_inches="tight")
		plt.close(fig)
		print("Saved",fn)
