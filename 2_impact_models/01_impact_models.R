### Bleaching impact models of the coral reef provinces, as in the Coracle attribution study (Kotz et al. 2026): % of colonies bleached on observed DHW with site, year and ecoregion x
### calendar month fixed effects, on the benchmark bleaching panel; sigmoid where it fits better than a line (GBR, Coral Triangle, Western Indian Ocean, NW Pacific), linear elsewhere.
### Central Pacific and Red Sea & Arabia use the DHW two months before the survey; both are outside the forecast. Every model is also fitted leaving out each year in turn, for the hindcasts.
### Input: data/benchmark_bleaching_panel_v2.csv, data/panel_dhw_lag2.csv
### Output (model_outputs/v2_mixed/): params.csv (linear slope b, or A, x0, s of the sigmoid; held_out = "full" or the year left out), vcov_<model>.csv, vcov_type.csv,
###   fixed_effects.csv.gz, ecoregion_region.csv
### Usage, from the repository root: Rscript 2_impact_models/01_impact_models.R [update]   (~2 min)
###   update: first copy the panel from the Coracle repository (../Coracle), and stop unless the fits equal its published ones
source("utils/impact_fits.R")
CORACLE <- "../Coracle/"
UPDATE <- "update" %in% commandArgs(trailingOnly = TRUE)
if (UPDATE) {
  file.copy(paste0(CORACLE, "data/", c("benchmark_bleaching_panel_v2.csv", "excluded_surveys.csv")), "data/", overwrite = TRUE)
  file.copy(paste0(CORACLE, "2_bleaching_surveys/additions/data/additions_surveys.csv"), "data/bleaching_additions_surveys.csv", overwrite = TRUE)
  B <- read.csv("data/benchmark_bleaching_panel_v2.csv") %>% filter(region != "No_model")
  L <- read.csv(paste0(CORACLE, "model_outputs/dhw_lag/panel_lags.csv")) %>% filter(sample == "panel")
  stopifnot(nrow(B) == nrow(L), all(B$Site_ID == L$Site_ID), all(abs(B$DHW - L$DHW) < 1e-6))
  cbind(B[c("Site_ID", "Date_Year", "Date_Month", "region")], DHW_lag2 = L$dhw_lag2) %>% filter(region %in% c("Central_Pacific", "Red_Sea")) %>%
    write.csv("data/panel_dhw_lag2.csv", row.names = FALSE)
  ref_dir <- paste0(CORACLE, "model_outputs/v2_mixed_conley150_lag2/")
  ref <- read.csv(paste0(ref_dir, "params_full.csv"))
}
specs <- c(Caribbean = "linear", Coral_Triangle = "sigmoid", Western_Indian_Ocean = "sigmoid", GBR = "sigmoid", Central_Pacific = "linear", Red_Sea = "linear", NW_Pacific = "sigmoid")
panel <- read.csv("data/benchmark_bleaching_panel_v2.csv")
lag2 <- read.csv("data/panel_dhw_lag2.csv")
out <- "model_outputs/v2_mixed/"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

P <- list(); FE <- list(); VT <- list()
for (model in names(specs)) {
  form <- specs[[model]]
  d <- filter(panel, region == model)
  lag <- if (model %in% lag2$region) 2 else 0
  if (lag) {
    l <- filter(lag2, region == model)
    stopifnot(nrow(l) == nrow(d), all(l$Site_ID == d$Site_ID), all(l$Date_Year == d$Date_Year), all(l$Date_Month == d$Date_Month))
    d <- d %>% mutate(DHW = l$DHW_lag2) %>% filter(!is.na(DHW))
  }
  fit <- function(d, start = NULL) if (form == "linear") fit_linear(d) else fit_sigmoid(d, start)
  m <- fit(d)
  V <- model_vcov(m, model)
  write.csv(V$V, paste0(out, "vcov_", model, ".csv"))
  VT[[model]] <- data.frame(model = model, vcov = V$type)
  if (UPDATE) {
    r <- ref[ref$model == model, ]
    Vr <- as.matrix(read.csv(paste0(ref_dir, "vcov_", V$type, "_", model, ".csv"), row.names = 1))
    stopifnot(r$n == nobs(m), isTRUE(all.equal(unlist(par_row(m)), unlist(r[, c("b", "A", "x0", "s")]), tolerance = 1e-6, check.attributes = FALSE)),
              max(abs(V$V[rownames(Vr), colnames(Vr)] - Vr)) < 1e-6 * max(abs(Vr)))
  }
  row <- function(m, held_out) cbind(data.frame(model = model, form = form, lag = lag, held_out = held_out, n_used = nobs(m)), par_row(m))
  P[[length(P) + 1]] <- row(m, "full")
  FE[[length(FE) + 1]] <- fe_table(m, model, "full", d)
  start <- if (form == "sigmoid") sigmoid_par(m)[c("A", "x0", "s")] else NULL
  for (y in sort(unique(d$Date_Year))) {
    dy <- filter(d, Date_Year != y)
    my <- fit(dy, start)
    P[[length(P) + 1]] <- row(my, as.character(y))
    FE[[length(FE) + 1]] <- fe_table(my, model, as.character(y), dy)
  }
  cat(sprintf("%-22s %-7s n=%5d  %s  SE (%s) %s\n", model, form, nobs(m), paste(names(coef(m)), round(coef(m), 2), collapse = " "), V$type, paste(round(sqrt(diag(V$V)), 2), collapse = " ")))
}
write.csv(bind_rows(P), paste0(out, "params.csv"), row.names = FALSE)
write.csv(bind_rows(VT), paste0(out, "vcov_type.csv"), row.names = FALSE)
write.csv(bind_rows(FE), gzfile(paste0(out, "fixed_effects.csv.gz")), row.names = FALSE)
write.csv(panel %>% distinct(Ecoregion_Name, Realm_Name, region), paste0(out, "ecoregion_region.csv"), row.names = FALSE)
