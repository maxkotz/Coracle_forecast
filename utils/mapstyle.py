import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from config import FORECAST_PROVINCES
from coracle_utils import reef_weights

#Maps of the forecast and attribution figures: Equal Earth, 40S-40N, centred on 160E so that the map edge runs through the Atlantic and Africa stays whole
CENTRAL=160
RES=0.25                                #deg, cells of the plotted medians
proj=ccrs.EqualEarth(central_longitude=CENTRAL)
data_crs=ccrs.PlateCarree()
NOFC_COLOR=(0.55,0.55,0.55,1)

def base_map(ax):
	ax.set_global()
	ax.spines["geo"].set_visible(False)
	ax.add_feature(cfeature.LAND,facecolor="0.88",edgecolor="none",zorder=1)
	ax.add_feature(cfeature.COASTLINE,linewidth=0.3,zorder=1)
	ax.set_ylim(proj.transform_point(CENTRAL,-40,data_crs)[1],proj.transform_point(CENTRAL,40,data_crs)[1])
	lat=np.linspace(-40,40,200)
	lon=np.linspace(-179.999,179.999,400)
	xs=np.concatenate([lon,np.full(lat.size,179.999),lon[::-1],np.full(lat.size,-179.999)])
	ys=np.concatenate([np.full(lon.size,-40),lat,np.full(lon.size,40),lat[::-1]])
	pts=proj.transform_points(ccrs.PlateCarree(central_longitude=CENTRAL),xs,ys)
	ax.plot(pts[:,0],pts[:,1],color="k",lw=0.6,zorder=10,clip_on=False)

def to_grid(D):
	"""Locations moved to the centre of their 0.25 deg cell."""
	return D.assign(lat=np.floor(D.lat/RES)*RES+RES/2,lon=np.floor(D.lon/RES)*RES+RES/2)

def colour_steps(name,bounds,top=None):
	"""Discrete colour scale: (colormap, norm, ticks); top: upper limit of a last, open class."""
	b=bounds+([top] if top is not None else [])
	cmap=mcolors.ListedColormap(plt.get_cmap(name)(np.linspace(0.15,1,len(b)-1)))
	return cmap,mcolors.BoundaryNorm(b,cmap.N),bounds

def nonforecast_dots(ax,s=0.5,provinces=FORECAST_PROVINCES):
	"""Reefs outside the provinces of the product shown (with mapped Coral/Algae, as the forecast locations)."""
	L=pd.read_csv("data/location_regions.csv")
	N=to_grid(L[~L.region.isin(provinces)&(reef_weights(L.coord_id.values)>0)])[["lat","lon"]].drop_duplicates()
	ax.scatter(N.lon,N.lat,color=NOFC_COLOR,s=s,lw=0,transform=data_crs,zorder=2)
