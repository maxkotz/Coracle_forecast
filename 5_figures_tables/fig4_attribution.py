import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,FIG_FORECAST,apply as apply_figstyle
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from config import LATEST_INIT,SEVERE_PROVINCES,forecast_tag
from coracle_utils import load_forecast_metrics,load_forecast_series,reef_weights
from mapstyle import proj,data_crs,base_map,nonforecast_dots,to_grid,colour_steps,NOFC_COLOR
from skillplots import rlab
apply_figstyle()

#Figure 4: attribution of the bleaching forecast to current warming.
# a-c  % of reef area at risk of severe bleaching (>= 30%) with (red) and without current warming (black), tuned k (solid) and 50% rule (dashed)
# d    fraction of attributable forecast risk, FAFR = 1 - P_cf / P_f, of severe bleaching at any time in lead months 2-7 (medians over 0.25 deg cells; grey: P_f < 0.1, not defined)
# e    % of the reef area at risk (P_f >= 0.1) with FAFR at or above each level, bleaching >= 10% and >= 30%
#Usage: python 5_figures_tables/fig4_attribution.py [init] -> FIG_FORECAST/attribution_overview_<tag>_ts.png

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
M=load_forecast_metrics(INIT)
T=load_forecast_series(INIT).query("variable=='Bleaching' and threshold==30")
DASH=(0,(3,1.5))
SCENARIOS=[("cf","black","Counterfactual forecast"),("fact","#d62828","Forecast")]
LOW=(0.75,0.75,0.75,1)
fig=plt.figure(figsize=(WIDTH,4.3))
top=gridspec.GridSpec(1,3,figure=fig,wspace=0.12,left=0.08,right=0.985,top=0.955,bottom=0.625)
bottom=gridspec.GridSpec(1,3,figure=fig,wspace=0.12,left=0.08,right=0.985,top=0.43,bottom=0.1)

#### a-c: time series ####
for k,reg in enumerate(["Western_Indian_Ocean","Coral_Triangle","GBR"]):
	ax=fig.add_subplot(top[k])
	for s,c,_ in SCENARIOS:
		for rule,sty in [("p50",dict(lw=1.1,ls=DASH)),("k",dict(lw=1.4,solid_capstyle="round"))]:
			d=T[(T.region==reg)&(T.scenario==s)&(T.rule==rule)].sort_values("month")
			ax.plot(d.month,d.pct,color=c,**sty)
	ax.set_title(rlab[reg],loc="left",fontsize=7,pad=3)
	ax.set_ylim(-2,104)
	ax.set_yticks([0,25,50,75,100])
	if k:
		ax.set_yticklabels([])
	else:
		ax.set_ylabel("Share of reef area at risk\nof severe bleaching (%)")
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b"))
	ax.set_xticks(d.month)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.text(-0.02,1.04,"abc"[k],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.legend(handles=[Line2D([],[],color=c,lw=w,ls=ls,label=l + r) for _,c,l in SCENARIOS[::-1] for w,ls,r in [(1.4,"-"," (tuned risk)"),(1.1,DASH," (50% risk)")]],ncol=2,frameon=False,
	loc="center",bbox_to_anchor=(0.53,0.53),handlelength=2.4,columnspacing=2.5)

#### d: map ####
G=to_grid(M[M.region.isin(SEVERE_PROVINCES)])
G["low"]=G.P_Bleaching30_fact<0.1
G=G.groupby(["lat","lon"]).agg(fafr=("FAFR_Bleaching30","median"),low=("low","mean")).reset_index()
low=(G.low>0.5)|G.fafr.isna()
ax=fig.add_axes([0.04,0.155,0.575,0.275],projection=proj,anchor="NW")
base_map(ax)
nonforecast_dots(ax,s=0.6,provinces=SEVERE_PROVINCES)
cmap,norm,ticks=colour_steps("Reds",[0,0.2,0.4,0.6,0.8,1.0])
ax.scatter(G.lon[low],G.lat[low],c=[LOW],s=0.6,lw=0,transform=data_crs,zorder=2)
d=G[~low].sort_values("fafr")
ax.scatter(d.lon,d.lat,c=cmap(norm(d.fafr.clip(0,1).values)),s=0.6,lw=0,transform=data_crs,zorder=3)
cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),cax=fig.add_axes([0.06,0.118,0.3,0.018]),orientation="horizontal")
cb.set_label("Fraction of attributable forecast risk,\nheat-driven bleaching ≥ 30%")
cb.set_ticks(ticks)
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=c,ms=3,label=l) for c,l in [(LOW,"P(bleaching ≥ 30%) < 0.1"),(NOFC_COLOR,"Reefs without a forecast")]],frameon=False,borderaxespad=0,
	handletextpad=0.2,loc="upper left",bbox_to_anchor=(0.4,0.14),bbox_transform=fig.transFigure,fontsize=6.5)
ax.text(0.0,1.04,"d",transform=ax.transAxes,fontweight="bold",fontsize=LETTER)

#### e: FAFR curves ####
ax=fig.add_subplot(bottom[0,2])
levels=np.round(np.arange(0,1.0001,0.01),2)
curves=[]
for t,c in [(10,"#2a78d6"),(30,"#eb6834")]:
	s=M[M["P_Bleaching" + str(t) + "_fact"]>=0.1]
	w,fafr=reef_weights(s.coord_id.values),s["FAFR_Bleaching" + str(t)].values
	curves.append(np.array([100*w@(fafr>=x)/w.sum() for x in levels]))
	ax.plot(levels,curves[-1],color=c,lw=1.5,label="Bleaching ≥ " + str(t) + "% (n=" + format(len(s),",") + ")")
	for x in (0.5,0.8):
		ax.plot(x,curves[-1][levels==x],"o",color=c,ms=3.5,mec="white",mew=0.6)
for x,c,ls in [(0.5,"0.8",":"),(0.8,"0.55","--")]:
	y=[v[levels==x][0] for v in curves]
	for v,above in zip(y,[y[0]>=y[1],y[1]>y[0]]):          #label of the higher curve above, of the lower one below the point
		ax.annotate(str(round(v)) + "%",(x,v),xytext=(4,3 if above else -8),textcoords="offset points",fontsize=6.5,color="0.2")
	ax.axvline(x,color=c,lw=0.6,ls=ls,zorder=0)
ax.set_xlim(0,1)
ax.set_ylim(0,100)
ax.set_xlabel("Fraction of attributable\nforecast risk threshold")
ax.set_ylabel("Reef area at risk\nexceeding level (%)",labelpad=1)
ax.legend(frameon=False,loc="lower left")
ax.grid(axis="y",color="0.92",lw=0.5)
ax.spines[["top","right"]].set_visible(False)
ax.text(-0.02,1.04,"e",transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fn=FIG_FORECAST + "attribution_overview_" + forecast_tag(INIT) + "_ts.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
