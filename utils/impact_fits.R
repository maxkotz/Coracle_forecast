### Fixed-effects bleaching models shared by 2_impact_models/: linear (feols) or sigmoid y = A / (1 + exp(-(DHW - x0) / s)) (feNmlm, 0 <= A <= 100, s >= 0.1), each with site, year
### and ecoregion x calendar month fixed effects.
library(dplyr)
library(fixest)
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"

### Starting values of the sigmoid: for fixed (x0, s) the model is linear in A, so A and the residual sum of squares follow from data demeaned by the fixed effects; best point of a grid
profile_start <- function(d, fe_vars = c("Site_ID", "Date_Year", "EcoMonth")) {
  d$EcoMonth <- paste(d$Ecoregion_Name, d$Date_Month)
  f <- d[, fe_vars]
  yd <- as.numeric(demean(d$Percent_Bleached, f))
  best <- c(A = NA, x0 = NA, s = NA, rss = Inf)
  for (s in c(0.1, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8)) {
    G <- sapply(seq(0.5, 16, 0.25), function(x0) 1 / (1 + exp(-(d$DHW - x0) / s)))
    Gd <- demean(G, f)
    A <- pmin(pmax(colSums(Gd * yd) / colSums(Gd^2), 0), 100)
    rss <- colSums((yd - sweep(Gd, 2, A, "*"))^2)
    k <- which.min(rss)
    if (rss[k] < best[["rss"]]) best <- c(A = A[[k]], x0 = seq(0.5, 16, 0.25)[k], s = s, rss = rss[[k]])
  }
  best
}

### Sigmoid fit from the grid start or from given starting values; A fixed at 100 where the bounded optimisation fails (A at its upper bound); NULL if neither converges
fit_sigmoid <- function(d, start = NULL) {
  if (is.null(start)) {
    grid <- profile_start(d)
    start <- c(A = min(max(grid[["A"]], 1), 99), x0 = grid[["x0"]], s = max(grid[["s"]], 0.15))
  }
  fml <- as.formula(paste("Percent_Bleached ~ 0", fe_rhs))
  m <- tryCatch(feNmlm(fml, data = d, family = "gaussian", NL.fml = ~ A / (1 + exp(-(DHW - x0) / s)),
                       NL.start = as.list(start[c("A", "x0", "s")]), lower = list(A = 0, s = 0.1), upper = list(A = 100),
                       notes = FALSE), error = function(e) NULL)
  if (is.null(m)) {
    m <- tryCatch(feNmlm(fml, data = d, family = "gaussian", NL.fml = ~ 100 / (1 + exp(-(DHW - x0) / s)),
                         NL.start = as.list(start[c("x0", "s")]), lower = list(s = 0.1), notes = FALSE), error = function(e) NULL)
    if (!is.null(m)) cat("  A fixed at 100\n")
  }
  m
}
fit_linear <- function(d) feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)

is_sigmoid <- function(m) all(c("x0", "s") %in% names(coef(m)))
sigmoid_par <- function(m) { b <- coef(m); if ("A" %in% names(b)) b else c(A = 100, b) }
par_row <- function(m) {
  if (!is_sigmoid(m)) return(data.frame(b = coef(m)[["DHW"]], A = NA, x0 = NA, s = NA))
  b <- sigmoid_par(m)
  data.frame(b = NA, A = b[["A"]], x0 = b[["x0"]], s = b[["s"]])
}

### Parameter covariance: Conley standard errors (150 km); year clusters for the NW Pacific and where the Conley matrix is not positive definite
model_vcov <- function(m, model) {
  V <- if (model == "NW_Pacific") NULL else tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 150, distance = "spherical")),
                                                     error = function(e) NULL)
  if (!is.null(V)) V <- (V + t(V)) / 2
  type <- "conley150"
  if (is.null(V) || !all(is.finite(V)) || min(eigen(V, only.values = TRUE)$values) <= 1e-8 * max(diag(V))) {
    V <- vcov(m, cluster = ~Date_Year); V <- (V + t(V)) / 2
    type <- "year"
  }
  if (is_sigmoid(m) && !("A" %in% colnames(V))) V <- rbind(cbind(A = 0, V), A = 0)[c("A", rownames(V)), c("A", colnames(V))]
  list(V = V, type = type)
}

### Fixed effects as a table; of a sigmoid fit: least-squares projection of y - f(DHW) on the fixed effects (fixef() does not work for feNmlm fits)
fe_table <- function(m, model, held_out, d) {
  if (is_sigmoid(m)) {
    b <- sigmoid_par(m)
    u <- d[obs(m), ]
    u$y_adj <- u$Percent_Bleached - b[["A"]] / (1 + exp(-(u$DHW - b[["x0"]]) / b[["s"]]))
    m <- feols(as.formula(paste("y_adj ~ 1", fe_rhs)), data = u, notes = FALSE)
  }
  f <- fixef(m, notes = FALSE)
  bind_rows(lapply(names(f), function(k) data.frame(model = model, held_out = held_out, fe = k, level = names(f[[k]]), value = as.numeric(f[[k]]))))
}
