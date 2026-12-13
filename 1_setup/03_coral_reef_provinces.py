import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import pandas as pd
import geopandas as gpd

#Coral reef provinces: each forecast location gets the MEOW ecoregion, province and realm (Spalding et al. 2007) it lies in, and whole MEOW provinces are grouped into coral
#reef provinces. A group has its own bleaching model if it has at least 40 surveys at DHW >= 4 in at least 3 years; MEOW provinces with fewer join a neighbouring group, of the
#same realm where one exists. The Tropical Eastern Pacific has too few surveys for a model.
#Input: data/forecast_locations.csv (coord_id, lon, lat of the forecasts), data/MEOW/meow_ecos.shp
#Usage: python 1_setup/03_coral_reef_provinces.py -> data/impact_regions.csv (MEOW ecoregion -> coral reef province), data/location_regions.csv (per location)

PROVINCES={
	"Caribbean":["Tropical Northwestern Atlantic","Tropical Southwestern Atlantic","North Brazil Shelf","Gulf of Guinea",
		"West African Transition","Lusitanian"],                                                          #shown as "Tropical Atlantic"
	"GBR":["Northeast Australian Shelf","East Central Australian Shelf","Lord Howe and Norfolk Islands"],
	"Coral_Triangle":["Western Coral Triangle","Eastern Coral Triangle","Sunda Shelf","Java Transitional","Andaman","Sahul Shelf",
		"Northwest Australian Shelf","West Central Australian Shelf"],
	"Western_Indian_Ocean":["Western Indian Ocean","Central Indian Ocean Islands","West and South Indian Shelf","Bay of Bengal","Agulhas"],
	"Red_Sea":["Red Sea and Gulf of Aden","Somali/Arabian"],
	"NW_Pacific":["South China Sea","South Kuroshio","Tropical Northwestern Pacific","Warm Temperate Northwest Pacific"],
	"Central_Pacific":["Tropical Southwestern Pacific","Southeast Polynesia","Central Polynesia","Marquesas","Hawaii","Marshall, Gilbert and Ellis Islands"],
	"No_model":["Tropical East Pacific","Galapagos","Warm Temperate Northeast Pacific"]}                  #Tropical Eastern Pacific
MEOW=["ECOREGION","PROVINCE","REALM"]

meow=gpd.read_file("data/MEOW/meow_ecos.shp").to_crs(4326)[MEOW + ["geometry"]]
L=pd.read_csv("data/forecast_locations.csv")
points=gpd.GeoDataFrame(L,geometry=gpd.points_from_xy(L.lon,L.lat),crs="EPSG:4326")
J=gpd.sjoin(points,meow,how="left",predicate="within")
J=J[~J.index.duplicated()]
out=J.ECOREGION.isna()                    #points outside every polygon: nearest one
near=gpd.sjoin_nearest(points[out.values].to_crs(3857),meow.to_crs(3857),how="left")
J.loc[out,MEOW]=near[~near.index.duplicated()][MEOW]
L[MEOW]=J[MEOW]
print(int(out.sum()),"locations matched to the nearest ecoregion")

group={p:g for g,ps in PROVINCES.items() for p in ps}
T=L[MEOW].drop_duplicates().sort_values("ECOREGION")
T["impact_region"]=T.PROVINCE.map(group)
assert T.impact_region.notna().all(),"MEOW provinces without a group"
T.to_csv("data/impact_regions.csv",index=False)
L["region"]=L.PROVINCE.map(group).replace("No_model","Tropical_Eastern_Pacific")
L.to_csv("data/location_regions.csv",index=False)
print(L.region.value_counts().to_string())
