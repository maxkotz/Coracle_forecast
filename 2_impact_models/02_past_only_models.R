### Impact models for the past-only hindcast test: for every test year, the forecast provinces' models fitted on the surveys before that year only. The form is chosen on the same surveys:
### sigmoid where its BIC is lower than that of the linear model, Delta BIC = n log(RSS_sigmoid / RSS_linear) + 2 log n (1 log n with A fixed at 100), otherwise linear.
### Output: model_outputs/pastmix_<year>/{params.csv,vcov_<model>.csv,fixed_effects.csv.gz}, model_outputs/past_only/pastmix_selection.csv
### Usage, from the repository root: Rscript 2_impact_models/02_past_only_models.R   (~10 s)
source("utils/impact_fits.R")
panel <- read.csv("data/benchmark_bleaching_panel_v2.csv")
SEL <- list()
for (cutoff in 2016:2024) {
  out <- paste0("model_outputs/pastmix_", cutoff, "/")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  P <- list(); FE <- list()
  for (model in c("Caribbean", "GBR", "NW_Pacific", "Coral_Triangle", "Western_Indian_Ocean")) {
    d <- panel %>% filter(region == model, Date_Year < cutoff)
    d <- d[obs(fit_linear(d)), ]          # without the surveys dropped as singletons, so that both models have the same sample
    ml <- fit_linear(d)
    ms <- tryCatch(fit_sigmoid(d), error = function(e) NULL)
    n <- nobs(ml)
    dbic <- NA
    if (!is.null(ms) && nobs(ms) == n) dbic <- n * log(sum(resid(ms)^2) / sum(resid(ml)^2)) + (if ("A" %in% names(coef(ms))) 2 else 1) * log(n)
    m <- if (is.finite(dbic) && dbic < 0) ms else ml
    form <- if (is_sigmoid(m)) "sigmoid" else "linear"
    write.csv(model_vcov(m, model)$V, paste0(out, "vcov_", model, ".csv"))
    P[[model]] <- cbind(data.frame(model = model, form = form, held_out = "full", n_used = n), par_row(m), dBIC = dbic)
    FE[[model]] <- fe_table(m, model, "full", d)
    SEL[[length(SEL) + 1]] <- cbind(data.frame(cutoff = cutoff, model = model, n = n, years = n_distinct(d$Date_Year), dhw4 = sum(d$DHW >= 4), dhw8 = sum(d$DHW >= 8),
                                               b_lin = coef(ml)[["DHW"]]), if (is.null(ms)) data.frame(A = NA, x0 = NA, s = NA) else par_row(ms)[c("A", "x0", "s")], dBIC = dbic, form = form)
    cat(sprintf("before %d %-22s n=%5d  dBIC=%7.1f -> %s\n", cutoff, model, n, dbic, form))
  }
  write.csv(bind_rows(P), paste0(out, "params.csv"), row.names = FALSE)
  write.csv(bind_rows(FE), gzfile(paste0(out, "fixed_effects.csv.gz")), row.names = FALSE)
}
dir.create("model_outputs/past_only/", showWarnings = FALSE)
write.csv(bind_rows(SEL) %>% arrange(cutoff, model), "model_outputs/past_only/pastmix_selection.csv", row.names = FALSE)
