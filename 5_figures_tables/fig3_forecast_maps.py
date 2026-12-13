import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import numpy as np
from figstyle import WIDTH,LETTER,FIG_FORECAST,apply as apply_figstyle
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from config import LATEST_INIT,FORECAST_PROVINCES,SEVERE_PROVINCES,forecast_tag
from coracle_utils import load_forecast_metrics
from mapstyle import proj,data_crs,base_map,nonforecast_dots,to_grid,colour_steps,NOFC_COLOR
apply_figstyle()

#Figure 3: forecast maps (4_forecast/02, medians over 0.25 deg cells): a peak DHW of the ensemble median, b probability of DHW >= 4, c heat-driven bleaching at the peak DHW,
#d probability of heat-driven bleaching >= 30% (b, d: fraction of members / realisations reaching it at any time in lead months 2-7). Dark grey: reefs without a forecast.
#Usage: python 5_figures_tables/fig3_forecast_maps.py [init] -> FIG_FORECAST/maps_simple_pixels_<tag>.png

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
D=to_grid(load_forecast_metrics(INIT)).groupby(["lat","lon"])[["peak_DHW","peak_bleach","P_DHW4_fact","P_Bleaching30_fact"]].median().reset_index()
dhw=colour_steps("OrRd",[0,1,2,4,6,8,12,16,20],30)
bleaching=colour_steps("RdPu",[0,2,5,10,20,30,40,50],100)
prob=colour_steps("Blues",[0,0.2,0.4,0.6,0.8,1.0])
PANELS=[("peak_DHW",dhw,"Peak DHW (°C-weeks),\nensemble median",FORECAST_PROVINCES),
	("P_DHW4_fact",prob,"Probability of\nDHW ≥ 4 °C-weeks",FORECAST_PROVINCES),
	("peak_bleach",bleaching,"Peak heat-driven bleaching (%),\nensemble median",FORECAST_PROVINCES),
	("P_Bleaching30_fact",prob,"Probability of heat-driven\nbleaching ≥ 30%",SEVERE_PROVINCES)]
fig,axs=plt.subplots(4,1,figsize=(WIDTH,7.9),subplot_kw={"projection":proj},layout="constrained")
for letter,ax,(col,(cmap,norm,ticks),label,provinces) in zip("abcd",axs,PANELS):
	base_map(ax)
	nonforecast_dots(ax,s=0.9,provinces=provinces)
	ax.text(0.0,1.02,letter,transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
	d=D[np.isfinite(D[col])].sort_values(col)
	ax.scatter(d.lon,d.lat,c=cmap(norm(d[col].values)),s=0.9,lw=0,transform=data_crs,zorder=2)
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),ax=ax,orientation="vertical",fraction=0.03,pad=0.015,aspect=14,shrink=0.92)
	cb.set_label(label)
	cb.set_ticks(ticks)
fig.legend(handles=[Line2D([],[],marker="o",ls="",color=NOFC_COLOR,ms=2.5,label="Reefs without a forecast")],frameon=False,loc="upper center",bbox_to_anchor=(0.46,0.005),handletextpad=0.2)
fn=FIG_FORECAST + "maps_simple_pixels_" + forecast_tag(INIT) + ".png"
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
