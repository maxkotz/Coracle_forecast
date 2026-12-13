import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
import pandas as pd
from figstyle import WIDTH,LETTER,apply as apply_figstyle
import matplotlib.pyplot as plt
from config import FORECAST_PROVINCES
from skillplots import leads,rlab as lab,rcol as col
apply_figstyle()

#SI: why much of the Western Indian Ocean is at risk even without current warming (4_forecast/08): counterfactual hotspot = climatological hotspot + forecast anomaly - attribution shift
# a  attribution shift (slope x current warming) by forecast month; b its distribution over locations (November-April mean)
# c  climatological hotspot (CoralTemp 1985-2024); dotted: Western Indian Ocean minus the shift
# d  forecast SST anomaly, ensemble median (Western Indian Ocean: 5-95% of members)
# e  November-April forecast anomaly (median, 5-95%) and observed anomalies in past El Ninos
# f  each province's three climatologically warmest forecast months: climatology (bar), + forecast anomaly (filled), - shift (open); heat stress accumulates above 1 degC
# g  year-to-year SD of monthly SST, hindcast member / CoralTemp, October starts; i all start months; h Western Indian Ocean by target month
#Usage: python 5_figures_tables/si_wio_diagnostics.py -> figs/Nino_forecast/wio_diagnostics.png

D="data/wio_diagnostics/"
M=pd.read_csv(D + "monthly.csv")
X=pd.read_csv(D + "pixels.csv")
V=pd.read_csv(D + "sd.csv")
regions=FORECAST_PROVINCES
WIO="Western_Indian_Ocean"
win=[2,3,4,5,6,7]
tl=M[M.region==WIO].drop_duplicates("lead_month").sort_values("lead_month").target.str[5:7].astype(int)
mlab=["JFMAMJJASOND"[m-1] for m in tl]

def q(r,name):
	d=M[(M.region==r)&(M.quantity==name)]
	return d.groupby("lead_month").value.mean().reindex(leads).values

def line(ax,y,r,**kw):
	ax.plot(leads,y,color=col[r],lw=2.2 if r==WIO else 0.9,zorder=3 if r==WIO else 2,label=lab[r],**kw)

def month_axis(ax):
	ax.set_xticks(leads)
	ax.set_xticklabels(mlab)
	ax.set_xlabel("Forecast month (2026/27)")

fig,axs=plt.subplots(3,3,figsize=(WIDTH,6.9))
#a
ax=axs[0,0]
for r in regions:
	line(ax,q(r,"shift"),r)
month_axis(ax)
ax.set_ylabel("Attribution shift (°C)")
#b
ax=axs[0,1]
w=X[X.lead_month.isin(win)].groupby(["coord_id","region"])["shift"].mean().reset_index()
data=[w["shift"][w.region==r].values for r in regions]
bp=ax.boxplot(data,vert=True,widths=0.6,showfliers=False,patch_artist=True,medianprops=dict(color="k",lw=0.8))
for p,r in zip(bp["boxes"],regions):
	p.set_facecolor(col[r])
	p.set_alpha(0.9 if r==WIO else 0.45)
ax.set_xticks(range(1,len(regions)+1))
ax.set_xticklabels([lab[r] for r in regions],rotation=55,ha="right",fontsize=5.5)
ax.set_ylabel("Attribution shift, Nov-Apr (°C)")
#c
ax=axs[0,2]
for r in regions:
	line(ax,q(r,"clim"),r)
ax.plot(leads,q(WIO,"clim")-q(WIO,"shift"),color=col[WIO],lw=1.2,ls=":",label="W. Indian Ocean − shift")
ax.axhline(1,color="k",lw=0.7,ls="--")
month_axis(ax)
ax.set_ylabel("Climatological hotspot (°C)")
#d
ax=axs[1,0]
for r in regions:
	d=M[(M.region==r)&(M.quantity=="fc_anom")].groupby("lead_month").value
	line(ax,d.median().reindex(leads).values,r)
	if r==WIO:
		ax.fill_between(leads,d.quantile(0.05).reindex(leads),d.quantile(0.95).reindex(leads),color=col[r],alpha=0.2,lw=0)
ax.axhline(0,color="0.6",lw=0.6)
month_axis(ax)
ax.set_ylabel("Forecast SST anomaly (°C)")
#e
ax=axs[1,1]
evs=sorted(M.event.dropna().unique())
emark=dict(zip(evs,["o","s","^","D"]))
for i,r in enumerate(regions):
	f=M[(M.region==r)&(M.quantity=="fc_anom")&M.lead_month.isin(win)].groupby("member").value.mean()
	ax.bar(i,f.median(),color=col[r],alpha=0.9 if r==WIO else 0.5,width=0.7)
	ax.errorbar(i,f.median(),yerr=[[f.median()-f.quantile(0.05)],[f.quantile(0.95)-f.median()]],color="k",lw=0.7,capsize=1.5)
	for e in evs:
		v=M[(M.region==r)&(M.quantity=="event_anom")&(M.event==e)&M.lead_month.isin(win)].value.mean()
		ax.plot(i+0.25,v,emark[e],color="k",ms=2.5,mfc="white",mew=0.6,label=e if i==0 else None)
ax.axhline(0,color="0.6",lw=0.6)
ax.set_xticks(range(len(regions)))
ax.set_xticklabels([lab[r] for r in regions],rotation=55,ha="right",fontsize=5.5)
ax.set_ylabel("SST anomaly, Nov-Apr (°C)")
ax.set_ylim(top=ax.get_ylim()[1]+0.45)
ax.set_ylim(None,ax.get_ylim()[1]+0.5)          #room for the legend
ax.legend(frameon=False,fontsize=5,loc="upper right",ncol=2,title="Observed El Niño",title_fontsize=5,handletextpad=0.2,columnspacing=0.8)
#f
ax=axs[1,2]
for i,r in enumerate(regions):
	c=q(r,"clim")
	pk=np.argsort(c[1:])[-3:]+1
	cl=c[pk].mean()
	an=np.median(M[(M.region==r)&(M.quantity=="fc_anom")].pivot_table(index="member",columns="lead_month",values="value").values[:,pk].mean(1))
	sh=q(r,"shift")[pk].mean()
	ax.bar(i,cl,color=col[r],alpha=0.9 if r==WIO else 0.5,width=0.7)
	ax.annotate("",xy=(i,cl+an),xytext=(i,cl),arrowprops=dict(arrowstyle="-",color="k",lw=0.7))
	ax.plot(i,cl+an,"o",color="k",ms=3)
	ax.annotate("",xy=(i+0.2,cl+an-sh),xytext=(i+0.2,cl+an),arrowprops=dict(arrowstyle="-",color="k",lw=0.7,ls=":"))
	ax.plot(i+0.2,cl+an-sh,"o",color="k",ms=3,mfc="white",mew=0.7)
ax.axhline(1,color="k",lw=0.7,ls="--")
ax.axhline(0,color="0.6",lw=0.6)
ax.set_xticks(range(len(regions)))
ax.set_xticklabels([lab[r] for r in regions],rotation=55,ha="right",fontsize=5.5)
ax.set_ylabel("Hotspot, 3 warmest months (°C)")
ax.plot([],[],"o",color="k",ms=3,label="Forecast")
ax.plot([],[],"o",color="k",ms=3,mfc="white",label="Counterfactual")

ax.legend(frameon=False,fontsize=5.5,loc="lower right",bbox_to_anchor=(1.0,0.02))
#g, i
for ax,sel,title in [(axs[2,0],V.init_month==10,"October starts"),(axs[2,2],np.ones(len(V),bool),"All start months")]:
	for r in regions:
		d=V[sel&(V.region==r)].groupby("lead_month").ratio.median().reindex(leads)
		line(ax,d.values,r)
	ax.axhline(1,color="0.6",lw=0.6,ls="--")
	ax.set_xticks(leads)
	ax.set_xlabel("Lead month")
	ax.set_ylabel("SD hindcast / SD CoralTemp")
	ax.set_title(title,fontsize=6.5)
#h
ax=axs[2,1]
e=V[V.region==WIO]
o=e.groupby("target_month").sd_obs.median()
ax.plot(o.index,o.values,color="k",lw=1.8,label="CoralTemp")
for l,c in [(1,"#7fd4b8"),(4,"#2fa883"),(7,"#0b5e45")]:
	m=e[e.lead_month==l].groupby("target_month").sd_model.median()
	ax.plot(m.index,m.values,color=c,lw=1,label="Lead " + str(l))
ax.set_xticks(range(1,13))
ax.set_xticklabels(list("JFMAMJJASOND"))
ax.set_xlabel("Target month")
ax.set_ylabel("Interannual SD,\nW. Indian Ocean (°C)")
ax.legend(frameon=False,fontsize=5.5)
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6.5)
	ax.yaxis.label.set_size(6.5)
	ax.text(-0.02,1.04,"abcdefghi"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h,l,loc="upper center",ncol=5,frameon=False,fontsize=6,columnspacing=0.9,handlelength=1.4)
fig.tight_layout(rect=(0,0,1,0.95),h_pad=0.6,w_pad=0.8)
fig.savefig("figs/Nino_forecast/wio_diagnostics.png",dpi=300)
print("Saved figs/Nino_forecast/wio_diagnostics.png")
