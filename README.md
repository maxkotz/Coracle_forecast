# Coracle_forecast

Seasonal forecasts of coral heat stress and bleaching during the 2026/27 El Niño, and how much of the risk is due to current global warming.

Bias-adjusted SEAS5 forecasts of daily sea-surface temperature at 74,338 coral reef locations (~5 km) are turned into degree heating weeks (DHW) and, with empirical impact models, into
heat-driven coral bleaching, up to seven months ahead. The same forecasts with the local warming associated with current global warming (1.17 °C) removed show what would have been expected
without it. The forecasts are validated with hindcasts since 1985 and 23,825 bleaching surveys. The impact models and the attribution method are those of the
[Coracle](https://github.com/maxkotz/Coracle_maxkotz) attribution study (Kotz et al. 2026, bioRxiv, [doi:10.64898/2026.09.08.750055](https://doi.org/10.64898/2026.09.08.750055)).

**Only looking for the numbers or figures?** [`press/2026-11/`](press/2026-11) has the figures of the latest forecast (November 2026), the data behind them and a table of the risk per
country; [`press/README.md`](press/README.md) explains them.

## Repository structure

| Folder | Content |
|---|---|
| `1_setup/` | Global warming level, coral reef provinces, daily observed hotspots and their regression on global temperature (warming slopes) |
| `2_impact_models/` | Bleaching as a function of DHW in each coral reef province (R) |
| `3_hindcast_validation/` | Skill of the DHW and bleaching hindcasts, and the tuned exposure thresholds *k* |
| `4_forecast/` | DHW and bleaching forecasts with and without current warming |
| `5_figures_tables/` | One script per figure and table of the paper |
| `press/` | Figures, data and country table for the press |
| `utils/` | Shared code: paths and settings (`config.py`), DHW and reef-area functions, impact models, skill scores, plotting |
| `submission_scripts/` | Run all steps in order, on a local computer and a SLURM cluster |
| `data/`, `model_outputs/` | Location tables, fitted impact models and *k*; described in [`data/README.md`](data/README.md) |

Scripts are numbered in the order in which they run, start with a description of their method, inputs and outputs, and run from the repository root, e.g.
`python 5_figures_tables/fig2_forecast_time_series.py`. Figures and tables are written to `figs/` and `tables/`.

## Installation

    conda env create -f environment.yml
    conda activate coracle_forecast

Paths outside the repository (forecasts, CoralTemp, large outputs) are set in `utils/config.py` or with the environment variables named there.

## What can be reproduced with the files in this repository

- **Impact models**: the fitted models, their uncertainty and *k* are in `model_outputs/` and applied with `utils/impact.py`. Refitting them (`Rscript 2_impact_models/01_impact_models.R` and
  `02_past_only_models.R`, a few minutes) also needs the bleaching panel, which is not included here (see [`data/README.md`](data/README.md)).
- **Press figures**: `python press/plot_press_figures.py` and `python press/plot_heat_stress.py`.
- **Any other step** needs the forecasts or files derived from them. They are too large for GitHub (daily forecasts of 51 members at all locations, for every month since 1985). The bias adjustment of
  the SEAS5 forecasts is separate code and not part of this repository.

## Workflow

Steps marked HPC read the daily forecasts or observations and run on a cluster; the others run on a laptop. The drivers in `submission_scripts/` submit the HPC steps, copy back their outputs
and run the local steps.

| Driver | Runs |
|---|---|
| `run_setup.sh` | Once: `1_setup/`, observed DHW |
| `run_hindcasts.sh` | DHW hindcasts: `3_hindcast_validation/` 02-04, 12 |
| `run_impact_model.sh` | `2_impact_models/`, then everything that depends on them |
| `run_validation.sh` | Bleaching hindcasts: `3_hindcast_validation/` 07-10 and the skill figures |
| `run_new_init.sh <YYYY-MM>` | A new monthly forecast: `4_forecast/` and all figures and tables |

| Step | | |
|---|---|---|
| **1_setup** | 01 `era5_global_temperature`, 02 `current_warming` | annual global mean temperature and the warming removed in the counterfactual |
| | 03 `coral_reef_provinces`, 04 `location_table` | provinces (groups of MEOW provinces); CoralTemp cell and climatology of each location |
| | 05 `daily_hotspots`, 07 `recent_hotspots` (HPC) | observed daily hotspots (SST above the maximum monthly mean) |
| | 06 `warming_slopes` (HPC) | local change of the hotspot per °C of global warming, per location and day of year, with bootstrap samples |
| **2_impact_models** | 01 `impact_models`, 02 `past_only_models` | fixed-effects models, fitted on all years, without each year, and on past years only |
| **3_hindcast_validation** | 01-06, 11, 12 (HPC) | observed and forecast DHW, DHW skill, tuned *k* for DHW, DHW at the surveys, past El Niños |
| | 07 `bleaching_forecasts` | bleaching probability at every survey, tuned *k* for bleaching |
| | 08-10 | bleaching skill in the two hindcast tests |
| **4_forecast** | 01 `forecast_dhw`, 02 `forecast_products` (HPC) | DHW and bleaching of one initialisation with and without current warming, per location and province |
| | 03-05 (HPC) | observed heat stress and bleaching risk in 2026 |
| | 06-08 (HPC) | diagnostics of the Western Indian Ocean |

## Figures and tables of the paper

| | Script in `5_figures_tables/` |
|---|---|
| Figure 1, hindcast skill | `fig1_skill_overview.py` |
| Figure 2, forecast of the reef area at risk of severe bleaching (and its version for bleaching ≥ 10%) | `fig2_forecast_time_series.py` |
| Figure 3, forecast maps | `fig3_forecast_maps.py` |
| Figure 4, attribution to current warming | `fig4_attribution.py` |
| Supplementary figures | `si_skill_scores.py`, `si_temporal_skill.py`, `si_past_elnino.py`, `si_wio_diagnostics.py` |
| Tables | `table_forecast_exposure.py`, `table_forecast_risk.py`, `table_fafr.py`, `table_provinces.py`, `table_data_sources.py`, `si_skill_scores.py` |

## Terms

| Term | Meaning |
|---|---|
| DHW | Degree heating weeks (°C-weeks): daily hotspots above 1 °C summed over 84 days, divided by 7 (NOAA Coral Reef Watch); monthly maximum |
| Heat-driven bleaching | % of coral colonies bleached by heat stress according to the impact model: f(DHW) − f(0) |
| Severe bleaching | Heat-driven bleaching of at least 30%. Not forecast in the NW Pacific, where the impact model levels off at ~25% |
| Realisations | 1,000 combinations of an ensemble member, a warming-slope sample and a draw of the impact-model parameters |
| Tuned *k* | A location counts as exposed when the fraction of realisations above the threshold reaches *k*, chosen per province and lead month so that hindcasts predict events as often as observed |
| 50% rule (`p50`) | The same with a fraction of 50%: a conservative lower bound |
| Counterfactual (`cf`) | The forecast without the local warming associated with current global warming (2025 relative to 1940-1969) |
| FAFR | Fraction of attributable forecast risk, 1 − P_counterfactual / P_forecast, where P_forecast ≥ 0.1 |
| Leave-out / past-only | The two hindcast tests: every step fitted without the forecast year, or only on the years before it |
| % of reef area | Weighted by the coral and algae area mapped by the Allen Coral Atlas; "Global" = the five forecast provinces |

Names in the code: province `Caribbean` is the Tropical Atlantic; `v2_mixed` are the impact models; a file tag such as `2026-11_dGMT2025_coraltemp` is the initialisation month and the
warming level removed.

## Licence and citation

The code is under the [MIT licence](LICENSE). The third-party data in `data/` keep the terms of their original providers
([`data/README.md`](data/README.md)); please cite them as well when using the data. If you use this repository, please cite Kotz et al. (2026) above.
