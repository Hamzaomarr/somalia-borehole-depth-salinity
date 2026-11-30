# Reconciliation: leave-one-survey-out ratios of the primary model fitted with both optimisers (newton and bfgs).
# The REML score decides which fit is reported, and intervals use 2000 draws from the posterior of the coefficients (as in Figure 3).
suppressPackageStartupMessages({library(mgcv); library(jsonlite); library(parallel); library(MASS)})
root <- Sys.getenv("RQ1_ROOT", ".")  # run from the repository root, or set RQ1_ROOT; W <- file.path(root, "rq1_v2/work")
a <- read.csv(file.path(W, "analytic_v2.csv"), stringsAsFactors = FALSE); des <- fromJSON(file.path(W, "design.json"))
a$unit <- factor(a$unit, levels = des$units); a$survey <- factor(a$survey); a$district <- factor(a$district)
f <- logec ~ 1 + unit + z_elev + z_rain + z_coast + z_river + s(ld, k = 5) + s(x_km, y_km, bs = "gp", k = 60, m = c(3, 25)) + s(survey, bs = "re") + s(district, bs = "re")
fit_one <- function(d, opt) {
  d$survey <- droplevels(d$survey); d$district <- droplevels(d$district); d$unit <- droplevels(d$unit)
  setTimeLimit(elapsed = 600, transient = FALSE)
  m <- tryCatch(gam(f, data = d, family = scat(), method = "REML", optimizer = opt, control = gam.control(maxit = 400)), error = function(e) NULL)
  if (is.null(m)) return(data.frame(opt = paste(opt, collapse = "/"), n = nrow(d), reml = NA, ratio = NA, lo = NA, hi = NA))
  nd <- data.frame(ld = log(c(105, 206)), unit = factor(levels(d$unit)[1], levels = levels(d$unit)), z_elev = 0, z_rain = 0, z_coast = 0, z_river = 0, x_km = d$x_km[1], y_km = d$y_km[1], survey = d$survey[1], district = d$district[1])
  X <- predict(m, nd, type = "lpmatrix"); for (s in m$smooth) if (s$label != "s(ld)") X[, s$first.para:s$last.para] <- 0
  L <- X[2, ] - X[1, ]; V <- if (!is.null(m$Vc)) m$Vc else m$Vp; set.seed(1); B <- mvrnorm(2000, coef(m), V); r <- exp(as.numeric(B %*% L))
  data.frame(opt = paste(opt, collapse = "/"), n = nrow(d), reml = as.numeric(m$gcv.ubre), ratio = exp(sum(L * coef(m))), lo = unname(quantile(r, .025)), hi = unname(quantile(r, .975)))
}
svs <- levels(a$survey); jobs <- expand.grid(s = c("(none)", svs), o = c("newton", "bfgs"), stringsAsFactors = FALSE)
cl <- makeCluster(8); invisible(clusterEvalQ(cl, library(mgcv))); invisible(clusterEvalQ(cl, library(MASS))); clusterExport(cl, c("a", "f", "fit_one", "jobs"))
res <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i) { s <- jobs$s[i]; d <- if (s == "(none)") a else a[a$survey != s, ]; opt <- if (jobs$o[i] == "newton") c("outer", "newton") else c("outer", "bfgs"); r <- fit_one(d, opt); r$left_out <- s; r })
stopCluster(cl); out <- do.call(rbind, res); out$left_out <- substr(out$left_out, 1, 60); write.csv(out, file.path(W, "loso_optimizer_check.csv"), row.names = FALSE); print(out[order(out$left_out, out$opt), ], row.names = FALSE, digits = 5)
