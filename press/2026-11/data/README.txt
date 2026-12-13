Data of the press figures, initialisation 2026-11 (written by press/press_data.py)

All percentages are % of coral reef area (Allen Coral Atlas Coral/Algae area). Severe bleaching = at least 30% of coral colonies bleached by heat stress. Heat stress = Degree Heating
Weeks (DHW) of at least 4 degC-weeks. "Without warming" = the same with the local sea-surface warming associated with current global warming removed. Months are the first day of each
calendar month.

Suffix of the file names:
 kn    at risk: a reef location counts when the fraction of the 1000 realisations (ensemble members x warming-slope samples x impact-model parameter draws) with severe bleaching reaches
       a threshold tuned per region and lead month so that past events are predicted as often as they were observed (the main product of the paper)
 p50   at high risk: at least 50% of the realisations reach severe bleaching
Observed series use the same rules with the observed DHW. No region of the NW Pacific is shown: there is no severe-bleaching forecast there.

timeseries_<suffix>.csv          % of reef area at risk per region and month; series = observed, observed_without_warming (August - October 2026, Tropical Atlantic May - October 2026),
                                 forecast, forecast_without_warming (lead months 1-7)
headline_<suffix>.csv            peak of the forecast with and without warming per region; Tropical Atlantic also the % of reef area at risk at any time in May - October 2026 (observed)
map_forecast_likelihood.csv      0.25 degree cells of the Western Indian Ocean, Coral Triangle and Great Barrier Reef: chance (%) of severe bleaching at any time in lead months 2-7, median
                                 over the reef locations of the cell; likelihood_pct = forecast, likelihood_without_warming_pct = without current global warming
map_caribbean_likelihood_observed2026.csv   0.25 degree cells of the Caribbean: chance (%) of severe bleaching at any time in May - October 2026 given the observed heat stress (not a
                                 forecast); peak_dhw = highest observed monthly DHW; columns as in the previous file
heat_stress_timeseries.csv       % of reef area exposed to heat stress per month since January 2015; series = observed, hindcast (every earlier initialisation, up to the last observed month)
                                 and forecast; initialisation and lead_month are empty for observed
coral_region_outlines.geojson    smoothed outlines of the regions (longitude / latitude)
