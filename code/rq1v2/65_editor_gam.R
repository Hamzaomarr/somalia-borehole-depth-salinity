# Editor round: refit of the primary additive model on functioning boreholes only (selection into the EC sample)
# Reviewer round (journal major revision): refits of the primary additive model (M2) requested by the reviewers.
#  R1: without WSS_BA; without BHS and WSS_BA together; adjustment for static water level (subset with SWL)
#  R2: survey-balanced weights (influence of the largest surveys); common curve without U-M boreholes (Figure 2 shallow dip)
#  R1/R2: random depth slope by survey (M2r) without BHS and WSS_BA -> between-survey SD
# Same model, range (25 km), likelihood, optimiser fallback and ratio definition as 12_models_v2.R / 18_round3_models.R.
suppressPackageStartupMessages({library(mgcv); library(jsonlite); library(parallel)})
root <- Sys.getenv("RQ1_ROOT", ".")  # run from the repository root, or set RQ1_ROOT; W <- file.path(root, "rq1_v2/work"); RR <- file.path(W, "reviewer_round"); ER <- file.path(W, "editor_round")
a <- read.csv(file.path(RR, "analytic_rr2.csv"), stringsAsFactors = FALSE); des <- fromJSON(file.path(W, "design.json"))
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


sv <- a$sv; fn <- a$func
specs <- list(
  list(name = "Primary model (check)", dat = a, model = "M2"),
  list(name = "Functioning boreholes only", dat = a[fn == "yes", ], model = "M2"),
  list(name = "Excluding BHS (check)", dat = a[sv != "BHS", ], model = "M2"))
t0 <- Sys.time(); cl <- makeCluster(length(specs)); invisible(clusterEvalQ(cl, library(mgcv)))
clusterExport(cl, c("a", "make_formula", "fitg", "K_GP", "RHO", "specs"))
fits <- parLapplyLB(cl, specs, function(s) tryCatch(fitg(s$model, s$dat, NULL), error = function(e) NULL)); stopCluster(cl)
out <- list()
for (i in seq_along(specs)) { f <- fits[[i]]; if (is.null(f)) next; r <- ratio_ci(f)
  out[[i]] <- data.frame(scenario = specs[[i]]$name, n = nrow(specs[[i]]$dat), ratio = r["ratio"], lo95 = r["lo95"], hi95 = r["hi95"], attempt = f$attempt) }
res <- do.call(rbind, out); rownames(res) <- NULL; write.csv(res, file.path(ER, "gam_functioning_only.csv"), row.names = FALSE); print(res, digits = 4)
cat("ALL DONE", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min
")
