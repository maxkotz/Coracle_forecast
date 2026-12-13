import os
import warnings
import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
from config import *

#Shared functions: forecast locations and reef-area weights, hindcast products, warming slopes and DHW

#### Forecast locations ####
def provinces_for(var,thr):
	"""Coral reef provinces of the forecast / validation of a variable ("DHW" or "Bleaching") and threshold."""
	return SEVERE_PROVINCES if var=="Bleaching" and thr>=30 else FORECAST_PROVINCES
_REEF_AREA=None
def reef_weights(coord_id):
	"""Reef area (km2) per location = Allen Coral Atlas Coral/Algae area in its ~5 km cell, 0 where none is mapped. Weight of every "% of reef area"."""
	global _REEF_AREA
	if _REEF_AREA is None:
		_REEF_AREA=pd.read_csv("data/reef_area_locations.csv").set_index("coord_id").reef_area_km2
	return _REEF_AREA.reindex(np.asarray(coord_id)).fillna(0).values.astype(float)
def forecast_cells(coord_id,region):
	"""Forecast locations: in a forecast province and with mapped Coral/Algae (44,022 of the 74,338 reef locations)."""
	return np.isin(np.asarray(region,dtype=object).astype(str),FORECAST_PROVINCES)&(reef_weights(coord_id)>0)
def location_regions():
	"""Coral reef province per location (Series, index coord_id)."""
	return pd.read_csv("data/location_regions.csv").set_index("coord_id").region

#### Hindcast DHW products ####
def fit_arg(argv):
	"""DHW product from an argument fit=l5yo (leave-5-years-out bias adjustment) or fit=<end year> (expanding window); None = the forecast product itself."""
	a=next((x[4:] for x in argv if x.startswith("fit=")),"main")
	return None if a=="main" else a if a=="l5yo" else int(a)
def dhw_dir(fit=None):
	"""Folder with the forecast DHW (initialization=YYYY-MM/) of a product."""
	return FORECAST_DIR + "dhw/" if fit is None else L5YO_DIR if fit=="l5yo" else EXPANDING_DIR + "fit_2002-" + str(fit) + "/"
def skill_sub(fit=None):
	"""Subfolder of OUT_DIR/skill/ for a product."""
	return "" if fit is None else "l5yo/" if fit=="l5yo" else "expanding/fit_2002-" + str(fit) + "/"

def available_inits(fit=None):
	"""Initialisations (YYYY-MM) of a product."""
	return sorted(f.split("=")[1] for f in os.listdir(dhw_dir(fit)) if f.startswith("initialization="))
def load_forecast_dhw(init,ids,fit=None):
	"""Forecast monthly maximum DHW (member 0-24, lead 1-7, location) at the sorted locations ids, NaN where missing."""
	F=ds.dataset(dhw_dir(fit) + "initialization=" + init).to_table(columns=["coord_id","member","lead_month","dhw"],filter=ds.field("member")<NMEM).to_pandas()
	j=np.searchsorted(ids,F.coord_id.values)
	ok=j<len(ids)
	ok[ok]=ids[j[ok]]==F.coord_id.values[ok]
	A=np.full((NMEM,7,len(ids)),np.nan,dtype=np.float32)
	A[F.member.values[ok],F.lead_month.values[ok]-1,j[ok]]=F.dhw.values[ok]
	return A

def forecast_monthly_sst(init,part,ids,nmem):
	"""Monthly mean forecast SST (lead month 1-7, location, member) of one part at the sorted locations ids, complete months only (NaN otherwise)."""
	init=pd.Period(init,"M")
	shape=(7,len(ids),nmem)
	s,n=np.zeros(np.prod(shape)),np.zeros(np.prod(shape),np.int64)
	files=ds.dataset(FORECAST_DIR + "sst/initialization=" + str(init) + "/part-0" + str(part) + ".parquet")
	for B in files.to_batches(columns=["coord_id","member","date","sst"],filter=ds.field("member")<nmem,batch_size=4_000_000):          #in batches: low memory
		c,member,date,sst=[B.column(k).to_numpy(zero_copy_only=False) for k in ("coord_id","member","date","sst")]
		i=np.minimum(np.searchsorted(ids,c),len(ids)-1)
		lead=date.astype("datetime64[D]").astype("datetime64[M]").astype(np.int64)-(init.year-1970)*12-(init.month-1)
		ok=(lead>=0)&(lead<7)&(ids[i]==c)
		key=(lead[ok]*len(ids)+i[ok])*nmem+member[ok]
		s+=np.bincount(key,weights=sst[ok],minlength=len(s))
		n+=np.bincount(key,minlength=len(s))
	s,n=s.reshape(shape),n.reshape(shape)
	return np.where(n==np.array([(init+l).days_in_month for l in range(7)])[:,None,None],s/np.maximum(n,1),np.nan)

#### Realisations and warming slopes ####
def realisation_map(nmember,nsample,seed=42):
	"""Member index (cycling, so each member is used equally often) and slope-sample index (each sample used equally often, randomly paired with members) of each realisation."""
	return np.arange(N_REAL)%nmember,np.random.default_rng(seed).permutation(np.resize(np.arange(nsample),N_REAL))
def warming():
	"""Current global warming (degC) removed in the counterfactual."""
	return pd.read_csv("data/dGMT.csv").set_index("end_year").loc[WARMING_YEAR,"dGMT"]
def load_slopes(part):
	"""Bootstrap samples of the hotspot-GMT regression slopes (sample, dayofyear, Site_ID) of one part of the locations."""
	return xr.open_dataarray(PIXEL_DIR + "slopes_boot_N100_seed0_part" + str(part) + ".nc").load().rename(coord_id="Site_ID")
def load_observed_dhw():
	"""Observed monthly maximum DHW (month, coord_id) at all 73,064 locations with slopes (3_hindcast_validation/01_observed_dhw.py)."""
	return xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")

#CoralTemp 0.05 deg grid (latitude descending): indices of cell centres
CT_LAT0=89.975
CT_LON0=-179.975
def ct_index(lat,lon):
	return np.rint((CT_LAT0-np.asarray(lat))/0.05).astype(int),np.rint((np.asarray(lon)-CT_LON0)/0.05).astype(int)%7200

def load_GMT():
	"""Annual global mean temperature (ERA5), 1940-2025."""
	return pd.read_csv("data/era5_global_temperature.csv",index_col="year",float_precision="round_trip").GMT.to_xarray()
def smooth_GMT(GMT):
	"""9-year rolling mean of the annual global temperature, reflecting boundary conditions."""
	return xr.concat((GMT,GMT[::-1]),dim="year").rolling(year=9,center=True).mean()[:GMT.shape[0]]

def complete_months(dates):
	"""Calendar months fully covered by the daily dates (starting on the first of a month)."""
	u=dates.to_period("M").unique()
	return u if dates[-1].is_month_end else u[:-1]
def monthly_dhw(h,months,umonths,dtype=None):
	"""Daily hotspots h (..., day, location) -> monthly maximum DHW (..., month, location): hotspots > 1 degC summed over 84 days / 7 (Coral Reef Watch); months = month of each day."""
	c=np.cumsum(np.where(h>1,h,0),axis=-2)
	c=np.concatenate((np.zeros_like(c[...,:1,:]),c),axis=-2)
	d=np.full(h.shape,np.nan,dtype=dtype or h.dtype)
	d[...,83:,:]=(c[...,84:,:]-c[...,:-84,:])/7
	with warnings.catch_warnings():
		warnings.simplefilter("ignore",RuntimeWarning)          #months before the first 84 days: NaN
		return np.stack([np.nanmax(d[...,months==m,:],axis=-2) for m in umonths],axis=-2)

#### Daily observed hotspots since 2025-11 (1_setup/07_recent_hotspots.py, one file per day) ####
def day_file(d):
	return PIXEL_DIR + "obs_hotspot/hs_pixels_" + d.strftime("%Y%m%d") + ".nc"
def last_observed_day():
	return pd.Timestamp(sorted(os.listdir(PIXEL_DIR + "obs_hotspot"))[-1][-11:-3])
def load_days(dates,ids):
	"""Observed daily hotspots (day, location) at the locations ids."""
	return np.stack([xr.open_dataarray(day_file(d)).load().sel(Site_ID=ids).values for d in dates])

#### Shares of reef area ####
def province_shares(yes,var,thr,region,w,**base):
	"""Rows with the % of reef area (weights w) where yes is true, "Global" (all five forecast provinces, also where one of them is not forecast) and per province."""
	yes=yes&np.isin(region,provinces_for(var,thr))
	rows=[]
	for r in ["Global"]+provinces_for(var,thr):
		s=np.ones(len(region),bool) if r=="Global" else region==r
		rows.append(dict(base,region=r,variable=var,threshold=thr,nlocations=int(s.sum()),area_km2=w[s].sum(),pct=100*w[s]@yes[s]/w[s].sum()))
	return rows
def load_forecast_series(init):
	"""Regional forecast time series of one initialisation (4_forecast/02_forecast_products.py)."""
	T=pd.read_csv("data/region_timeseries_pixels_" + forecast_tag(init) + "_" + SPEC + ".csv",parse_dates=["month"]).rename(columns={"median":"pct"})
	return T[T.rule.isin(["k","p50"])].assign(init=init)
def load_forecast_metrics(init):
	"""Per-location forecast metrics of one initialisation (4_forecast/02_forecast_products.py)."""
	return pd.read_csv("data/pixel_metrics_" + forecast_tag(init) + "_" + SPEC + ".csv")
