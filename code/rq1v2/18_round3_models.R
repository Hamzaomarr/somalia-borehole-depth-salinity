# Round 3, step 1 (R): random depth slope by survey; leave-one-survey-out CV and district-grouped CV for M1, M2, M2lin, M2r.
suppressPackageStartupMessages({library(mgcv); library(jsonlite); library(parallel)})
root <- Sys.getenv("RQ1_ROOT", ".")  # run from the repository root, or set RQ1_ROOT; W <- file.path(root, "rq1_v2/work"); R3 <- file.path(W, "round3"); dir.create(R3, showWarnings = FALSE)
a <- read.csv(file.path(W, "analytic_v2.csv"), stringsAsFactors = FALSE); des <- fromJSON(file.path(W, "design.json"))
a$unit <- factor(a$unit, levels = des$units); a$survey <- factor(a$survey); a$district <- factor(a$district); a$ld_c <- a$ld - mean(a$ld)
LOG1500 <- log(1500); NSIM <- 400; K_GP <- 60; RHO <- 25

fam_par <- function(fit) { if (grepl("Scaled", fit$family$family)) { th <- fit$family$getTheta(TRUE); c(nu = th[1], sigma = th[2]) } else c(nu = Inf, sigma = sqrt(fit$sig2)) }
cols_of <- function(fit, labs) { cc <- integer(0); for (s in fit$smooth) if (s$label %in% labs) cc <- c(cc, s$first.para:s$last.para); cc }
re_labels <- function(fit, v) { l <- sapply(fit$smooth, function(s) s$label); l[l == paste0("s(", v, ")") | startsWith(l, paste0("s(", v, ","))] }
draws_mu <- function(fit, nd, nsim = NSIM, zero_labels = character(0)) {
  unseen_rows <- list()
  for (v in c("unit", "survey", "district")) if (v %in% names(fit$model)) {
    lev <- levels(fit$model[[v]]); un <- !(nd[[v]] %in% lev); unseen_rows[[v]] <- un; x <- as.character(nd[[v]]); x[un] <- lev[1]; nd[[v]] <- factor(x, levels = lev) }
  X <- predict(fit, nd, type = "lpmatrix")
  for (v in c("survey", "district")) if (v %in% names(unseen_rows) && any(unseen_rows[[v]])) { cc <- cols_of(fit, re_labels(fit, v)); if (length(cc)) X[unseen_rows[[v]], cc] <- 0 }
  if (length(zero_labels)) { cc <- cols_of(fit, zero_labels); if (length(cc)) X[, cc] <- 0 }
  V <- if (!is.null(fit$Vc)) fit$Vc else fit$Vp; X %*% t(mgcv::rmvn(nsim, coef(fit), V))
}
crps_row <- function(x, y) { m <- length(x); xs <- sort(x); mean(abs(x - y)) - 0.5 * (2 / (m * (m - 1))) * sum((2 * seq_len(m) - m - 1) * xs) }
score <- function(mu, y, par) {
  nu <- par["nu"]; sg <- par["sigma"]; n <- length(y); m <- ncol(mu); ysim <- mu + sg * matrix(rt(n * m, nu), n, m)
  dens <- dt((y - mu) / sg, nu) / sg; cdf <- pt((y - mu) / sg, nu); pf <- pt((LOG1500 - mu) / sg, nu); p <- rowMeans(pf); lo <- apply(ysim, 1, quantile, .05); hi <- apply(ysim, 1, quantile, .95)
  data.frame(mu = rowMeans(mu), p_fresh = p, pit = rowMeans(cdf), nlog_score = -log(rowMeans(dens)), crps = sapply(seq_len(n), function(i) crps_row(ysim[i, ], y[i])), sqerr = (rowMeans(mu) - y)^2,
             covered90 = as.numeric(y >= lo & y <= hi), brier = (p - as.numeric(y <= LOG1500))^2)
}
make_formula <- function(model) {
  gp <- sprintf(" + s(x_km, y_km, bs = 'gp', k = %d, m = c(3, %g)) + s(survey, bs = 're') + s(district, bs = 're')", K_GP, RHO); cov <- " + unit + z_elev + z_rain + z_coast + z_river"
  rhs <- switch(model, M1 = paste0("1", cov, gp), M2 = paste0("1", cov, " + s(ld, k = 5)", gp), M2lin = paste0("1", cov, " + ld", gp), M2r = paste0("1", cov, " + s(ld, k = 5) + s(survey, ld_c, bs = 're')", gp))
  as.formula(paste("logec ~", rhs))
}
fitg <- function(model, dat) {
  dat$survey <- droplevels(dat$survey); dat$district <- droplevels(dat$district); dat$unit <- droplevels(dat$unit)
  for (att in 1:2) {
    res <- tryCatch({ setTimeLimit(elapsed = 120, transient = FALSE); gam(make_formula(model), data = dat, family = scat(), method = "REML", optimizer = if (att == 1) c("outer", "newton") else c("outer", "bfgs"), control = gam.control(maxit = 400)) }, error = function(e) NULL)
    setTimeLimit(elapsed = Inf, cpu = Inf, transient = FALSE); if (!is.null(res)) { res$attempt <- att; return(res) }
  }
  stop("fit failed")
}
t0 <- Sys.time(); cl <- makeCluster(8); invisible(clusterEvalQ(cl, {library(mgcv)})); clusterSetRNGStream(cl, 20261023)

# ---- fold structures: leave-one-survey-out (10 folds) and district-grouped (16 folds, seeded, size-balanced)
set.seed(11); dn <- sort(table(a$district), decreasing = TRUE); dn <- dn[sample(seq_along(dn))]; dn <- dn[order(-as.numeric(dn))]; load <- rep(0, 16); dfold <- integer(length(dn)); names(dfold) <- names(dn)
for (d in names(dn)) { k <- which.min(load); dfold[d] <- k; load[k] <- load[k] + dn[d] }
a$fold_district <- dfold[as.character(a$district)]; a$fold_survey <- as.integer(a$survey)
cat("district-fold sizes:", table(a$fold_district), "\n")
clusterExport(cl, c("a", "des", "fam_par", "cols_of", "re_labels", "draws_mu", "crps_row", "score", "make_formula", "fitg", "LOG1500", "NSIM", "K_GP", "RHO"))
models <- c("M1", "M2", "M2lin", "M2r")
jobs <- rbind(expand.grid(model = models, design = "survey", fold = 1:10, stringsAsFactors = FALSE), expand.grid(model = models, design = "district", fold = 1:16, stringsAsFactors = FALSE)); clusterExport(cl, "jobs")
JL <- file.path(R3, "cv_job_log.csv"); if (file.exists(JL)) file.remove(JL); clusterExport(cl, "JL")
res <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i) {
  m <- jobs$model[i]; dsg <- jobs$design[i]; k <- jobs$fold[i]; t1 <- Sys.time(); fc <- if (dsg == "survey") a$fold_survey else a$fold_district; att <- NA
  out <- tryCatch({ tr <- a[fc != k, ]; te <- a[fc == k, ]; f <- fitg(m, tr); att <- f$attempt; sc <- score(draws_mu(f, te), te$logec, fam_par(f))
    cbind(Id = te$Id, model = m, design = dsg, fold = k, survey = as.character(te$survey), district = as.character(te$district), unit = as.character(te$unit), logec = te$logec, attempt = att, sc) }, error = function(e) NULL)
  cat(sprintf("%s,%s,%d,%.1f,%s,%s\n", m, dsg, k, as.numeric(difftime(Sys.time(), t1, units = "secs")), if (is.null(out)) "FAILED" else "ok", att), file = JL, append = TRUE); out
})
cv <- do.call(rbind, res); write.csv(cv, file.path(R3, "cv_grouped_predictions.csv"), row.names = FALSE)
cat("grouped CV done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min; failed jobs:", sum(sapply(res, is.null)), "of", length(res), "\n")
print(aggregate(cbind(crps, nlog_score, brier) ~ model + design, cv, mean))

# ---- full-data random-slope model: population ratio, survey-specific ratios, variance components
cl2 <- cl; stopCluster(cl)
fit <- fitg("M2r", a); cat("M2r attempt:", fit$attempt, " nu,sigma:", round(fam_par(fit), 3), "\n")
nd0 <- function(ld, survey) data.frame(ld = ld, ld_c = ld - mean(a$ld), unit = factor(levels(fit$model$unit)[1], levels = levels(fit$model$unit)), z_elev = 0, z_rain = 0, z_coast = 0, z_river = 0, x_km = a$x_km[1], y_km = a$y_km[1], survey = factor(survey, levels = levels(fit$model$survey)), district = fit$model$district[1])
zero <- c("s(x_km,y_km)", "s(survey)", "s(district)")
ratio_draws <- function(survey, keep_slope) { zl <- zero; if (!keep_slope) zl <- c(zl, "s(survey,ld_c)"); mu <- draws_mu(fit, nd0(log(c(105, 206)), c(survey, survey)), 4000, zl); exp(mu[2, ] - mu[1, ]) }
pop <- ratio_draws(levels(fit$model$survey)[1], FALSE); out <- data.frame(group = "Population average (random slope averaged out)", ratio = median(pop), lo = quantile(pop, .025), hi = quantile(pop, .975))
for (s in levels(fit$model$survey)) { r <- ratio_draws(s, TRUE); out <- rbind(out, data.frame(group = s, ratio = median(r), lo = quantile(r, .025), hi = quantile(r, .975))) }
vc <- tryCatch(gam.vcomp(fit, rescale = TRUE, conf.lev = .95), error = function(e) NULL); if (!is.null(vc)) write.csv(data.frame(term = rownames(vc$vc), vc$vc), file.path(R3, "m2r_varcomp.csv"), row.names = FALSE)
write.csv(out, file.path(R3, "m2r_survey_ratios.csv"), row.names = FALSE); print(out, row.names = FALSE, digits = 3)
if (!is.null(vc)) print(vc$vc[grepl("survey", rownames(vc$vc)), ], digits = 3)
cat("ALL DONE", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
