import os
import pandas as pd

#Settings and paths shared by all scripts. Scripts run from the repository root; the HPC paths can be changed here or with the environment variables.

#### Paths (HPC: everything that reads the forecast or the daily CoralTemp data) ####
def _dir(name,default):
	return os.path.join(os.path.expanduser(os.environ.get(name,default)),"")
CORACLE_DIR=_dir("CORACLE_DIR","~/Coracle")                                          #CRW climatology (ct5km_climatology_v3.1.nc)
FORECAST_DIR=_dir("FORECAST_DIR","/esarchive/Coracle/forecast_sst")                  #bias-adjusted SEAS5 forecasts: {sst,dhw}/initialization=YYYY-MM/part-0[1-8].parquet
OUT_DIR=_dir("FORECAST_OUT_DIR","/esarchive/Coracle/forecast_attr")                  #large outputs of this repository
PIXEL_DIR=OUT_DIR + "pixels/"
HOTSPOT_OBS_DIR=_dir("HOTSPOT_OBS_DIR","/esarchive/obs/noaa/coraltemp/daily/hotspot")      #daily CoralTemp hotspots, monthly files to 2025-10
CORALTEMP_DAILY_DIR=_dir("CORALTEMP_DAILY_DIR","/esarchive/Coracle/climate_data/coraltemp_hs/original")      #daily files from 2025-11 (NOAA STAR)
ERA5_DIR=_dir("ERA5_DIR","/esarchive/recon/ecmwf/era5/daily_mean/tas_f1h-r1440x721cds")
#Hindcasts with the bias adjustment fitted without the forecast year: leave-5-years-out, and expanding window (fit_2002-<end>/)
L5YO_DIR=FORECAST_DIR + "leave_5_years_out/dhw/"
EXPANDING_DIR=FORECAST_DIR + "expanding_window/dhw/"

#### Periods ####
LATEST_INIT="2026-11"                                    #latest forecast initialisation (update when a new one arrives)
NINO_INITS=[str(p) for p in pd.period_range("2026-05",LATEST_INIT,freq="M")]      #all initialisations of the 2026/27 El Nino
HINDCAST_END=pd.Period("2026-04","M")                    #hindcast validation: target months before the 2026/27 El Nino only
ELNINO_WINDOWS=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]      #ONI events extended by 6 months
WARMING_YEAR=2025                                        #current warming = smoothed GMT of this year minus the 1940-1969 mean
def forecast_tag(init):
	"""Tag in the file names of one initialisation."""
	return init + "_dGMT" + str(WARMING_YEAR) + "_coraltemp"

#### Impact models and realisations ####
SPEC="v2_mixed"                                          #folder / file suffix of the impact models (model_outputs/v2_mixed/)
MODEL_DIR="model_outputs/" + SPEC + "/"
N_REAL=1000                                              #realisations: ensemble member x warming-slope sample x impact-parameter draw
NMEM=25                                                  #hindcast members used (0-24; forecasts from 2017 have 51)

#### Coral reef provinces (groups of MEOW provinces, 1_setup/03_coral_reef_provinces.py) ####
#Forecast provinces: those with skill for DHW and bleaching. Not forecast: Red Sea & Arabia (bleaching model predicts ~0), Central Pacific (no bleaching skill beyond the
#climatology at seasonal leads) and the Tropical Eastern Pacific (too few surveys for a bleaching model)
FORECAST_PROVINCES=["Caribbean","GBR","NW_Pacific","Coral_Triangle","Western_Indian_Ocean"]
#Severe bleaching (>= 30%): not in the NW Pacific, whose impact model levels off at ~25%. "Global" percentages are always of the reef area of ALL forecast provinces
SEVERE_PROVINCES=[r for r in FORECAST_PROVINCES if r!="NW_Pacific"]
