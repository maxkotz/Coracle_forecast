# Data

| File | Content | Made by |
|---|---|---|
| `forecast_locations.csv` | The 74,338 coral reef locations of the forecasts (`coord_id`, longitude, latitude) | forecast product |
| `location_regions.csv`, `impact_regions.csv` | Marine ecoregion (MEOW) and coral reef province of each location; ecoregion → province | `1_setup/03` |
| `reef_area_locations.csv` | Coral and algae area (km²) around each location | Coracle, from the Allen Coral Atlas |
| `location_countries.csv` | Country and admin-1 region of each location | Coracle, from Natural Earth |
| `era5_global_temperature.csv`, `dGMT.csv` | Annual global mean temperature 1940-2025; current warming removed in the counterfactual | `1_setup/01`, `02` |

In `../model_outputs/`: `v2_mixed/` impact models (`params.csv`, `held_out` = year left out; parameter covariances `vcov_*.csv`; fixed effects) and tuned thresholds
`bleaching_agreement_k_regional*.csv` (bleaching ≥ 10%; ≥ 30% in `t30/`; leave-out test in `l5yo/`); `pastmix_<year>/` models fitted on the surveys before that year;
`dhw_k_regional_allyears.csv` tuned thresholds for DHW.

Not in the repository: outputs of the HPC steps (forecast time series, per-location metrics, hindcast skill), `bleaching_additions_surveys.csv` (original records of the added surveys, only for the
table of data sources; from Coracle) and the original data listed below.

Also not included are the survey data, which are needed to refit the impact models, to validate the bleaching hindcasts and for the tables of provinces and data sources:

| File | Content | Made by |
|---|---|---|
| `benchmark_bleaching_panel_v2.csv` | Bleaching panel, one row per site and month (23,825 surveys): position, % of corals bleached, ecoregion, observed DHW, nearest forecast location (`coord_id`), source (`dataset`), coral reef province (`region`) | [Coracle](https://github.com/maxkotz/Coracle_maxkotz) |
| `panel_dhw_lag2.csv` | DHW two months before the survey, for the impact models of the Central Pacific and the Red Sea & Arabia | `2_impact_models/01` from Coracle |
| `excluded_surveys.csv` | Surveys excluded from the panel and why (e.g. made after the peak of an event) | Coracle |

## Original sources

| Data | Source |
|---|---|
| Global Coral Bleaching Database (van Woesik & Kratochwill 2022) | [BCO-DMO 773466](https://www.bco-dmo.org/dataset/773466) |
| MERMAID | [datamermaid.org](https://datamermaid.org) |
| Great Barrier Reef aerial surveys (AIMS 1998, 2002, 2017; JCU 2016, 2017, 2020) | [AIMS 1998/2002](https://eatlas.org.au/data/uuid/2a17791d-8175-481b-8d31-c25f02e66ef6), [JCU 2016](https://doi.org/10.4225/28/5a725ee7548a7), [JCU 2017](https://doi.org/10.25903/5beb6e4173f88), [2020](https://doi.org/10.17632/tncdys47mh.3), [AIMS 2017](https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254) |
| GBRMPA Eye on the Reef and AIMS in-water surveys 2015-2017 (Cantin et al. 2021) | [eAtlas](https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254) |
| GCBE3 global bleaching database 2014-2017 (Eakin et al. 2026) | [Nature Communications](https://doi.org/10.1038/s41467-025-67506-w) |
| Hawaiʻi Coral Bleaching Collaborative | [HCBC](https://hcbc-uhm.hub.arcgis.com/pages/data) |
| Japan Ministry of the Environment, Monitoring Sites 1000 | [Biodiversity Center of Japan](https://www.biodic.go.jp/moni1000/findings/data/index_file_coralreefs.html) |
| NOAA Coral Reef Watch bleaching database, CoralTemp SST and climatology v3.1 | [Coral Reef Watch](https://coralreefwatch.noaa.gov) |
| Florida Reef Resilience Program | [coraldrm.org](https://www.coraldrm.org) |
| SEAS5 seasonal forecasts, ERA5 reanalysis | [Copernicus Climate Data Store](https://cds.climate.copernicus.eu) |
| Marine Ecoregions of the World (Spalding et al. 2007), needed in `data/MEOW/` by `1_setup/03` | [WWF](https://www.worldwildlife.org/publications/marine-ecoregions-of-the-world-a-bioregionalization-of-coastal-and-shelf-areas) |
| Coral and algae area | [Allen Coral Atlas](https://allencoralatlas.org) |
| Countries | [Natural Earth](https://www.naturalearthdata.com) |

These data keep the terms of their providers.
