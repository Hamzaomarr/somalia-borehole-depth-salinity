# Reviewer round (journal major revision): refits of the primary additive model (M2) requested by the reviewers.
#  R1: without WSS_BA; without BHS and WSS_BA together; adjustment for static water level (subset with SWL)
#  R2: survey-balanced weights (influence of the largest surveys); common curve without U-M boreholes (Figure 2 shallow dip)
#  R1/R2: random depth slope by survey (M2r) without BHS and WSS_BA -> between-survey SD
# Same model, range (25 km), likelihood, optimiser fallback and ratio definition as 12_models_v2.R / 18_round3_models.R.
suppressPackageStartupMessages({library(mgcv); library(jsonlite); library(parallel)})
root <- Sys.getenv("RQ1_ROOT", ".")  # run from the repository root, or set RQ1_ROOT; W <- file.path(root, "rq1_v2/work"); RR <- file.path(W, "reviewer_round")
a <- read.csv(file.path(RR, "analytic_rr.csv"), stringsAsFactors = FALSE); des <- fromJSON(file.path(W, "design.json"))
a$unit <- factor(a$unit, levels = des$units); a$survey <- factor(a$survey); a$district <- factor(a$district); a$ld_c <- a$ld - mean(a$ld)
K_GP <- 60; RHO <- 25
term_cols <- function(fit, labs) { cc <- integer(0); for (s in fit$smooth) if (s$label %in% labs) cc <- c(cc, s$first.para:s$last.para); cc }
make_formula <- function(model) {
  gp <- sprintf(" + s(x_km, y_km, bs = 'gp', k = %d, m = c(3, %g)) + s(survey, bs = 're') + s(district, bs = 're')", K_GP, RHO); cov <- " + unit + z_elev + z_rain + z_coast + z_river"
  rhs <- switch(model, M2 = paste0("1", cov, " + s(ld, k = 5)", gp), M2swl = paste0("1", cov, " + s(ld, k = 5) + s(lswl, k = 5)", gp),
                M2r = paste0("1", cov, " + s(ld, k = 5) + s(survey, ld_c, bs = 're')", gp))
  as.formula(paste("logec ~", rhs))
}
fitg <- function(model, dat, w = NULL) {
  dat$survey <- droplevels(dat$survey); dat$district <- droplevels(dat$district); dat$unit <- droplevels(dat$unit); dat$w <- if (is.null(w)) 1 else w
  for (att in 1:2) {
    res <- tryCatch({ setTimeLimit(elapsed = 300, transient = FALSE); gam(make_formula(model), data = dat, weights = w, family = scat(), method = "REML", optimizer = if (att == 1) c("outer", "newton") else c("outer", "bfgs"), control = gam.control(maxit = 400)) }, error = function(e) NULL)
    setTimeLimit(elapsed = Inf, cpu = Inf, transient = FALSE); if (!is.null(res)) { res$attempt <- att; return(res) }
  }
  stop("fit failed")
}
zero <- c("s(x_km,y_km)", "s(survey)", "s(district)", "s(survey,ld_c)")
nd0 <- function(f, ld, unit = NULL) {
  nd <- data.frame(ld = ld, ld_c = 0, unit = factor(if (is.null(unit)) levels(f$model$unit)[1] else unit, levels = levels(f$model$unit)), z_elev = 0, z_rain = 0, z_coast = 0, z_river = 0,
                   x_km = a$x_km[1], y_km = a$y_km[1], survey = f$model$survey[1], district = f$model$district[1])
  if ("lswl" %in% names(f$model)) nd$lswl <- mean(f$model$lswl); nd }
draws <- function(f, nd, nsim = 2000) { X <- predict(f, nd, type = "lpmatrix"); cc <- term_cols(f, zero); if (length(cc)) X[, cc] <- 0; V <- if (!is.null(f$Vc)) f$Vc else f$Vp; X %*% t(mgcv::rmvn(nsim, coef(f), V)) }
ratio_ci <- function(f, d1 = 105, d2 = 206) { set.seed(1); mu <- draws(f, nd0(f, log(c(d1, d2)))); r <- exp(mu[2, ] - mu[1, ]); c(ratio = median(r), lo95 = unname(quantile(r, .025)), hi95 = unname(quantile(r, .975))) }

sv <- a$sv; has_swl <- !is.na(a$lswl)
nk <- table(sv); wbal <- as.numeric(length(sv) / (length(nk) * nk[sv]))   # each survey group carries equal total weight; mean weight 1
specs <- list(
  list(name = "Primary model (check)", dat = a, model = "M2", w = NULL),
  list(name = "Excluding WSS_BA", dat = a[sv != "WSS_BA", ], model = "M2", w = NULL),
  list(name = "Excluding BHS and WSS_BA", dat = a[!(sv %in% c("BHS", "WSS_BA")), ], model = "M2", w = NULL),
  list(name = "Excluding U-M boreholes", dat = a[a$unit != "U-M", ], model = "M2", w = NULL),
  list(name = "Boreholes with static water level, unadjusted", dat = a[has_swl, ], model = "M2", w = NULL),
  list(name = "Boreholes with static water level, adjusted for log static water level", dat = a[has_swl, ], model = "M2swl", w = NULL),
  list(name = "Survey-balanced weights", dat = a, model = "M2", w = wbal),
  list(name = "Random depth slope by survey, all surveys (check)", dat = a, model = "M2r", w = NULL),
  list(name = "Random depth slope by survey, excluding BHS and WSS_BA", dat = a[!(sv %in% c("BHS", "WSS_BA")), ], model = "M2r", w = NULL),
  list(name = "Random depth slope by survey, excluding WSS_BA", dat = a[sv != "WSS_BA", ], model = "M2r", w = NULL))
t0 <- Sys.time(); cl <- makeCluster(min(length(specs), 8)); invisible(clusterEvalQ(cl, library(mgcv)))
clusterExport(cl, c("a", "make_formula", "fitg", "K_GP", "RHO", "specs"))
fits <- parLapplyLB(cl, specs, function(s) tryCatch(fitg(s$model, s$dat, s$w), error = function(e) NULL)); stopCluster(cl)
cat("fits done", round(difftime(Sys.time(), t0, units = "mins"), 1), "min; failed:", sum(sapply(fits, is.null)), "\n")
out <- list()
for (i in seq_along(specs)) { f <- fits[[i]]; if (is.null(f)) next
  r <- ratio_ci(f); sd_slope <- NA; sd_lo <- NA; sd_hi <- NA
  if (specs[[i]]$model == "M2r") { vc <- tryCatch(gam.vcomp(f, rescale = TRUE, conf.lev = .95)$vc, error = function(e) NULL); if (!is.null(vc)) { k <- grep("survey.*ld_c|ld_c", rownames(vc)); if (length(k)) { sd_slope <- vc[k[1], 1]; sd_lo <- vc[k[1], 2]; sd_hi <- vc[k[1], 3] } } }
  swl_edf <- if (specs[[i]]$model == "M2swl") summary(f)$s.table["s(lswl)", c("edf", "p-value")] else c(NA, NA)
  out[[i]] <- data.frame(scenario = specs[[i]]$name, n = nrow(specs[[i]]$dat), surveys = length(unique(specs[[i]]$dat$sv)), ratio = r["ratio"], lo95 = r["lo95"], hi95 = r["hi95"],
                         slope_sd = sd_slope, slope_sd_lo = sd_lo, slope_sd_hi = sd_hi, swl_edf = swl_edf[1], swl_p = swl_edf[2], attempt = f$attempt, nu = f$family$getTheta(TRUE)[1]) }
res <- do.call(rbind, out); rownames(res) <- NULL; write.csv(res, file.path(RR, "gam_refits.csv"), row.names = FALSE); print(res, digits = 4)
# Figure 2 check: common curve with and without U-M (ratio relative to 105 m), plus the dip
g <- exp(seq(log(des$depth_p1), log(des$depth_p99), length.out = 100)); curves <- list()
for (i in c(1, 4)) { f <- fits[[i]]; set.seed(2); mu <- draws(f, nd0(f, log(c(105, g)))); rr <- exp(mu[-1, ] - matrix(mu[1, ], nrow(mu) - 1, ncol(mu), byrow = TRUE))
  curves[[length(curves) + 1]] <- data.frame(scenario = specs[[i]]$name, depth = g, ratio = apply(rr, 1, median), lo = apply(rr, 1, quantile, .025), hi = apply(rr, 1, quantile, .975)) }
cv <- do.call(rbind, curves); write.csv(cv, file.path(RR, "common_curve_with_without_UM.csv"), row.names = FALSE)
for (s in unique(cv$scenario)) { z <- cv[cv$scenario == s, ]; j <- which.min(z$ratio); cat(s, ": minimum ratio", round(z$ratio[j], 3), "at", round(z$depth[j]), "m; band", round(z$lo[j], 3), "-", round(z$hi[j], 3), "\n") }
writeLines(capture.output(sessionInfo()), file.path(RR, "R_sessionInfo_reviewer.txt")); cat("ALL DONE", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
