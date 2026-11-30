# RQ1 re-analysis (v2), step 2: models, repeated spatial block CV, final fits, sensitivity scenarios, national predictions.
# Models (all: Matern-3/2 GP smooth on UTM km, survey and district random effects, Student-t likelihood, REML/empirical Bayes):
#   M0 spatial + random effects only | M1 + unit + 4 covariates | M2 + ONE common smooth of log depth (primary) |
#   M3c + unit-specific depth smooths (by-factor, unpenalised unit intercepts; replaces the aliased 'sz' specification of the first pass)
suppressPackageStartupMessages({library(mgcv); library(jsonlite); library(parallel)})
root <- Sys.getenv("RQ1_ROOT", ".")  # run from the repository root, or set RQ1_ROOT; W <- file.path(root, "rq1_v2/work")
a <- read.csv(file.path(W, "analytic_v2.csv"), stringsAsFactors = FALSE); des <- fromJSON(file.path(W, "design.json"))
a$unit <- factor(a$unit, levels = des$units); a$survey <- factor(a$survey); a$district <- factor(a$district)
LOG1500 <- log(1500); NSIM <- 500; K_GP <- 60; REPS <- 1:5

fam_par <- function(fit) {
  if (grepl("Scaled", fit$family$family)) { th <- fit$family$getTheta(TRUE); c(nu = th[1], sigma = th[2]) } else c(nu = Inf, sigma = sqrt(fit$sig2))
}
term_cols <- function(fit, pat) { cols <- integer(0); for (s in fit$smooth) if (grepl(pat, s$label, fixed = TRUE)) cols <- c(cols, s$first.para:s$last.para); cols }
draws_mu <- function(fit, nd, nsim = NSIM, zero_pat = character(0)) {
  for (v in c("unit", "survey", "district")) if (v %in% names(fit$model)) {
    lev <- levels(fit$model[[v]]); unseen <- !(nd[[v]] %in% lev); nd[[paste0(".un_", v)]] <- unseen
    x <- as.character(nd[[v]]); x[unseen] <- lev[1]; nd[[v]] <- factor(x, levels = lev) }
  X <- predict(fit, nd, type = "lpmatrix")
  for (v in c("survey", "district")) if (paste0(".un_", v) %in% names(nd)) { cc <- term_cols(fit, paste0("s(", v, ")")); if (length(cc)) X[nd[[paste0(".un_", v)]], cc] <- 0 }
  for (p in zero_pat) { cc <- term_cols(fit, p); if (length(cc)) X[, cc] <- 0 }
  V <- if (!is.null(fit$Vc)) fit$Vc else fit$Vp
  X %*% t(mgcv::rmvn(nsim, coef(fit), V))
}
crps_row <- function(x, y) { m <- length(x); xs <- sort(x); mean(abs(x - y)) - 0.5 * (2 / (m * (m - 1))) * sum((2 * seq_len(m) - m - 1) * xs) }
score <- function(mu, y, par) {
  nu <- par["nu"]; sg <- par["sigma"]; n <- length(y); m <- ncol(mu)
  ysim <- mu + (if (is.finite(nu)) sg * matrix(rt(n * m, nu), n, m) else sg * matrix(rnorm(n * m), n, m))
  dens <- if (is.finite(nu)) dt((y - mu) / sg, nu) / sg else dnorm(y, mu, sg)
  cdf <- if (is.finite(nu)) pt((y - mu) / sg, nu) else pnorm(y, mu, sg)
  pf <- if (is.finite(nu)) pt((LOG1500 - mu) / sg, nu) else pnorm(LOG1500, mu, sg)
  p <- rowMeans(pf); lo <- apply(ysim, 1, quantile, .05); hi <- apply(ysim, 1, quantile, .95)
  data.frame(mu = rowMeans(mu), p_fresh = p, pit = rowMeans(cdf), nlog_score = -log(rowMeans(dens)), crps = sapply(seq_len(n), function(i) crps_row(ysim[i, ], y[i])),
             sqerr = (rowMeans(mu) - y)^2, covered90 = as.numeric(y >= lo & y <= hi), brier = (p - as.numeric(y <= LOG1500))^2)
}
make_formula <- function(model, rho, gp = TRUE) {
  gpt <- if (gp) sprintf(" + s(x_km, y_km, bs = 'gp', k = %d, m = c(3, %g))", K_GP, rho) else ""
  re <- " + s(survey, bs = 're') + s(district, bs = 're')"; cov <- " + unit + z_elev + z_rain + z_coast + z_river"
  rhs <- switch(model, M0 = paste0("1", gpt, re), M1 = paste0("1", cov, gpt, re), M2 = paste0("1", cov, " + s(ld, k = 5)", gpt, re),
                M3c = paste0("1", cov, " + s(ld, by = unit, k = 4, fx = TRUE)", gpt, re))
  as.formula(paste("logec ~", rhs))
}
fitg <- function(model, dat, rho, fam = scat(), gp = TRUE) {
  # attempt 1: default outer Newton optimiser; attempt 2: outer BFGS. Each attempt has a 90 s limit (the Newton optimiser can step-halve almost indefinitely for the Student-t family).
  dat$survey <- droplevels(dat$survey); dat$district <- droplevels(dat$district); dat$unit <- droplevels(dat$unit)
  for (att in 1:2) {
    res <- tryCatch({ setTimeLimit(elapsed = 90, transient = FALSE)
      gam(make_formula(model, rho, gp), data = dat, family = fam, method = "REML", optimizer = if (att == 1) c("outer", "newton") else c("outer", "bfgs"), control = gam.control(maxit = 400)) }, error = function(e) NULL)
    setTimeLimit(elapsed = Inf, cpu = Inf, transient = FALSE)
    if (!is.null(res)) { res$attempt <- att; return(res) }
  }
  stop("fit failed in both attempts")
}

t0 <- Sys.time(); cl <- makeCluster(8); invisible(clusterEvalQ(cl, {library(mgcv); library(jsonlite)})); clusterSetRNGStream(cl, 20261022)
clusterExport(cl, c("a", "des", "fam_par", "term_cols", "draws_mu", "crps_row", "score", "make_formula", "fitg", "LOG1500", "NSIM", "K_GP"))
rhos <- c(25, 50, 100, 200, 400); reml <- parSapply(cl, rhos, function(r) as.numeric(fitg("M1", a, r)$gcv.ubre)); rho <- rhos[which.min(reml)]
cat("GP range candidates (km):", rhos, " REML:", round(reml, 2), " -> chosen", rho, "\n"); clusterExport(cl, "rho")

# ---------------- repeated spatial block cross-validation
jobs <- expand.grid(model = c("M0", "M1", "M2", "M3c"), rep = REPS, fold = 1:4, stringsAsFactors = FALSE); clusterExport(cl, c("jobs"))
JOBLOG <- file.path(W, "cv_job_log.csv"); if (file.exists(JOBLOG)) file.remove(JOBLOG); clusterExport(cl, "JOBLOG")
cvres <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i) {
  m <- jobs$model[i]; rp <- jobs$rep[i]; k <- jobs$fold[i]; fc <- a[[paste0("fold_rep", rp)]]; t1 <- Sys.time()
  att <- NA
  out <- tryCatch({ tr <- a[fc != k, ]; te <- a[fc == k, ]; f <- fitg(m, tr, rho); att <- f$attempt; sc <- score(draws_mu(f, te), te$logec, fam_par(f))
    cbind(Id = te$Id, model = m, rep = rp, fold = k, unit = as.character(te$unit), logec = te$logec, attempt = att, sc) }, error = function(e) NULL)
  cat(sprintf("%s,%d,%d,%.1f,%s,%s\n", m, rp, k, as.numeric(difftime(Sys.time(), t1, units = "secs")), if (is.null(out)) "FAILED" else "ok", att), file = JOBLOG, append = TRUE); out
})
failed <- sum(sapply(cvres, is.null)); cat("CV jobs failed or timed out:", failed, "of", length(cvres), "\n")
cv <- do.call(rbind, cvres); write.csv(cv, file.path(W, "cv_predictions_v2.csv"), row.names = FALSE)
cat("CV done", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
print(aggregate(cbind(crps, nlog_score, covered90, brier) ~ model, cv, mean))

# ---------------- final fits: primary (M2), M3c and 13 scenarios
ids <- function(keep) a[keep, ]
dupkey <- duplicated(a[, c("district", "depth", "ec", "Inspection_Date_ISO")])
rev_flags <- c("flag_ec_lt_100", "flag_depth_lt_15m", "flag_identical_entry_pair", "flag_outside_national_polygon", "flag_region_conflict", "flag_local_ec_outlier", "flag_far_from_district_median")
a_v1d <- a; a_v1d$district <- factor(a_v1d$district_v1)
specs <- list(
  list(name = "Primary model (harmonised districts)", dat = a, model = "M2", fam = "scat", gp = TRUE),
  list(name = "First-pass district coding (71 levels)", dat = a_v1d, model = "M2", fam = "scat", gp = TRUE),
  list(name = "Gaussian likelihood", dat = a, model = "M2", fam = "gaussian", gp = TRUE),
  list(name = "No spatial smooth", dat = a, model = "M2", fam = "scat", gp = FALSE),
  list(name = "Excluding EC < 100 or depth < 15 m", dat = ids(a$flag_ec_lt_100 == 0 & a$flag_depth_lt_15m == 0), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding one of each identical-entry pair", dat = ids(!(a$flag_identical_entry_pair == 1 & dupkey)), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding TDS > EC records", dat = ids(a$flag_tds_gt_ec == 0), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding records without a survey tag", dat = ids(a$flag_no_survey_tag == 0), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding local EC outliers", dat = ids(a$flag_local_ec_outlier == 0), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding boreholes within 5 km of a class boundary", dat = ids(a$dist_to_class_boundary_km >= 5), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding nearest-polygon class assignments", dat = ids(a$hg_assignment_method == "within_polygon"), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Excluding all review flags", dat = ids(rowSums(a[, rev_flags]) == 0), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Depth between 1st and 99th percentile", dat = ids(a$depth >= des$depth_p1 & a$depth <= des$depth_p99), model = "M2", fam = "scat", gp = TRUE),
  list(name = "Unit-specific depth smooths (M3c)", dat = a, model = "M3c", fam = "scat", gp = TRUE))
clusterExport(cl, "specs")
fits <- parLapplyLB(cl, specs, function(s) fitg(s$model, s$dat, rho, fam = if (s$fam == "scat") scat() else gaussian(), gp = s$gp)); stopCluster(cl)
cat("Final fits done", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
fit <- fits[[1]]; fit3 <- fits[[length(fits)]]; par <- fam_par(fit)
write.csv(data.frame(scenario = sapply(specs, function(s) s$name), attempt = sapply(fits, function(f) f$attempt)), file.path(W, "final_fit_attempts.csv"), row.names = FALSE)

# parameter tables for the primary model
V <- if (!is.null(fit$Vc)) fit$Vc else fit$Vp; est <- coef(fit); se <- sqrt(diag(V)); names(se) <- names(est); pn <- names(est)[!grepl("^s\\(", names(est))]
write.csv(data.frame(term = pn, estimate = est[pn], se = se[pn], lower = est[pn] - 1.96 * se[pn], upper = est[pn] + 1.96 * se[pn]), file.path(W, "m2_parametric.csv"), row.names = FALSE)
st <- summary(fit)$s.table; write.csv(data.frame(term = rownames(st), st), file.path(W, "m2_smooth_terms.csv"), row.names = FALSE)
vc <- tryCatch(gam.vcomp(fit, rescale = TRUE, conf.lev = .95), error = function(e) NULL); if (!is.null(vc)) write.csv(data.frame(term = rownames(vc$vc), vc$vc), file.path(W, "m2_varcomp.csv"), row.names = FALSE)
write(toJSON(list(nu = unname(par["nu"]), sigma = unname(par["sigma"]), rho_km = rho, n = nrow(a), edf_total = sum(fit$edf), dev_expl = summary(fit)$dev.expl), auto_unbox = TRUE), file.path(W, "m2_family.json"))
write.csv(data.frame(Id = a$Id, x_km = a$x_km, y_km = a$y_km, resid = a$logec - fitted(fit)), file.path(W, "resid_m2.csv"), row.names = FALSE)

zero_pat <- c("s(x_km,y_km)", "s(survey)", "s(district)")
nd0 <- function(f, ld, unit = NULL) data.frame(ld = ld, depth = exp(ld), unit = factor(if (is.null(unit)) levels(f$model$unit)[1] else unit, levels = levels(f$model$unit)),
  z_elev = 0, z_rain = 0, z_coast = 0, z_river = 0, x_km = a$x_km[1], y_km = a$y_km[1], survey = f$model$survey[1], district = f$model$district[1])
q <- function(M, p) apply(M, 1, quantile, p)
ratio_ci <- function(f, d1, d2, unit = NULL, nsim = 2000) { mu <- draws_mu(f, nd0(f, log(c(d1, d2)), unit), nsim, zero_pat); r <- exp(mu[2, ] - mu[1, ])
  c(ratio = median(r), lo95 = unname(quantile(r, .025)), hi95 = unname(quantile(r, .975)), lo99 = unname(quantile(r, .05 / 12)), hi99 = unname(quantile(r, 1 - .05 / 12))) }

# common depth effect (M2): ratio of median EC relative to the 25th-percentile depth
g <- exp(seq(log(des$depth_p1), log(des$depth_p99), length.out = 100)); mu <- draws_mu(fit, nd0(fit, log(c(des$ref_depth_q1, g))), 2000, zero_pat); rr <- exp(mu[-1, ] - matrix(mu[1, ], nrow(mu) - 1, ncol(mu), byrow = TRUE))
write.csv(data.frame(depth = g, ratio = q(rr, .5), lo = q(rr, .025), hi = q(rr, .975)), file.path(W, "m2_common_curve.csv"), row.names = FALSE)
# unit-specific curves and contrasts (M3c), each within the unit's own observed depth range
cur <- list(); con <- list()
for (u in des$units) {
  du <- a$depth[a$unit == u]; q1 <- unname(quantile(du, .25)); q3 <- unname(quantile(du, .75)); med <- median(du); gu <- exp(seq(log(quantile(du, .05)), log(quantile(du, .95)), length.out = 60))
  mu <- draws_mu(fit3, nd0(fit3, log(c(med, gu)), u), 2000, zero_pat); rr <- exp(mu[-1, ] - matrix(mu[1, ], nrow(mu) - 1, ncol(mu), byrow = TRUE))
  cur[[u]] <- data.frame(unit = u, depth = gu, ratio = q(rr, .5), lo = q(rr, .025), hi = q(rr, .975), ref_depth = med)
  c3 <- ratio_ci(fit3, q1, q3, u); c2 <- ratio_ci(fit, q1, q3)
  con[[u]] <- data.frame(unit = u, n = length(du), depth_q1 = q1, depth_q3 = q3, ratio_unit_specific = c3["ratio"], lo95 = c3["lo95"], hi95 = c3["hi95"], lo99 = c3["lo99"], hi99 = c3["hi99"],
                         ratio_common = c2["ratio"], lo95_common = c2["lo95"], hi95_common = c2["hi95"])
}
write.csv(do.call(rbind, cur), file.path(W, "m3c_unit_curves.csv"), row.names = FALSE); write.csv(do.call(rbind, con), file.path(W, "m3c_unit_contrasts.csv"), row.names = FALSE)
# sensitivity scenarios (common depth effect, reference depths 25th vs 75th percentile of observed depth)
sc <- list(); for (i in seq_len(length(specs) - 1)) { r <- ratio_ci(fits[[i]], des$ref_depth_q1, des$ref_depth_q3); sc[[i]] <- data.frame(scenario = specs[[i]]$name, n = nrow(specs[[i]]$dat), ratio = r["ratio"], lo95 = r["lo95"], hi95 = r["hi95"]) }
write.csv(do.call(rbind, sc), file.path(W, "sensitivity_common_effect.csv"), row.names = FALSE)

# national predictions with the primary model (inputs identical to the first pass)
gr <- read.csv(file.path(root, "gwpi_v1/gwpi_national_grid_0p05deg.csv"), stringsAsFactors = FALSE); gr <- gr[!is.na(gr$HG_Code) & !is.na(gr$Elevation_m) & !is.na(gr$Rain_mm) & !is.na(gr$Dist_River_km) & !is.na(gr$Dist_Coast_km), ]
sc_ <- des$scaling; zf <- function(v, nm) (v - sc_[[nm]][1]) / sc_[[nm]][2]
xy <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(gr, coords = c("Longitude", "Latitude"), crs = 4326), 32638)) / 1000; gr$x_km <- xy[, 1]; gr$y_km <- xy[, 2]
gr$z_elev <- zf(gr$Elevation_m, "elev"); gr$z_rain <- zf(log(gr$Rain_mm), "lograin"); gr$z_coast <- zf(gr$Dist_Coast_km, "coast"); gr$z_river <- zf(log1p(gr$Dist_River_km), "logriver")
cn0 <- table(a$GWPIin_HG_Code); big <- names(cn0[cn0 >= des$min_unit]); gr$unit <- ifelse(gr$HG_Code %in% big, gr$HG_Code, "Other units"); gr <- gr[gr$unit %in% des$units, ]; gr$unit <- factor(gr$unit, levels = des$units)
for (dn in c("q1", "q3")) {
  dep <- if (dn == "q1") des$ref_depth_q1 else des$ref_depth_q3; nd <- gr; nd$ld <- log(dep); nd$depth <- dep; nd$survey <- fit$model$survey[1]; nd$district <- fit$model$district[1]
  mu <- draws_mu(fit, nd, 300, c("s(survey)", "s(district)")); pf <- pt((LOG1500 - mu) / par["sigma"], par["nu"])
  gr[[paste0("p_", dn)]] <- rowMeans(pf); gr[[paste0("lo_", dn)]] <- apply(pf, 1, quantile, .05); gr[[paste0("hi_", dn)]] <- apply(pf, 1, quantile, .95)
}
write.csv(gr[, c("Latitude", "Longitude", "x_km", "y_km", "unit", "z_elev", "z_rain", "z_coast", "z_river", "p_q1", "lo_q1", "hi_q1", "p_q3", "lo_q3", "hi_q3")], file.path(W, "grid_predictions_v2.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(W, "R_sessionInfo_v2.txt")); cat("ALL DONE", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
