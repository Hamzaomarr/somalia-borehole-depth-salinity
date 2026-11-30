# Audit: leave-one-survey-out re-fits of the primary model (M2) and the common depth ratio (206 m vs 105 m)
suppressPackageStartupMessages({library(mgcv); library(jsonlite); library(parallel)})
root <- Sys.getenv("RQ1_ROOT", ".")  # run from the repository root, or set RQ1_ROOT; W <- file.path(root, "rq1_v2/work")
a <- read.csv(file.path(W, "analytic_v2.csv"), stringsAsFactors = FALSE); des <- fromJSON(file.path(W, "design.json"))
a$unit <- factor(a$unit, levels = des$units); a$survey <- factor(a$survey); a$district <- factor(a$district)
f <- logec ~ 1 + unit + z_elev + z_rain + z_coast + z_river + s(ld, k = 5) + s(x_km, y_km, bs = "gp", k = 60, m = c(3, 25)) + s(survey, bs = "re") + s(district, bs = "re")
fit_ratio <- function(d, label) {
  d$survey <- droplevels(d$survey); d$district <- droplevels(d$district); d$unit <- droplevels(d$unit)
  m <- gam(f, data = d, family = scat(), method = "REML", optimizer = c("outer", "bfgs"))
  nd <- data.frame(ld = log(c(105, 206)), unit = factor(levels(d$unit)[1], levels = levels(d$unit)), z_elev = 0, z_rain = 0, z_coast = 0, z_river = 0, x_km = d$x_km[1], y_km = d$y_km[1], survey = d$survey[1], district = d$district[1])
  X <- predict(m, nd, type = "lpmatrix"); for (s in m$smooth) if (s$label != "s(ld)") X[, s$first.para:s$last.para] <- 0
  L <- X[2, ] - X[1, ]; V <- if (!is.null(m$Vc)) m$Vc else m$Vp; est <- sum(L * coef(m)); se <- sqrt(as.numeric(t(L) %*% V %*% L))
  data.frame(left_out = label, n = nrow(d), ratio = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
}
svs <- levels(a$survey); cl <- makeCluster(8); invisible(clusterEvalQ(cl, library(mgcv))); clusterExport(cl, c("a", "f", "fit_ratio", "svs"))
res <- parLapplyLB(cl, c(list(NULL), as.list(svs)), function(s) tryCatch(if (is.null(s)) fit_ratio(a, "(none: all surveys)") else fit_ratio(a[a$survey != s, ], s), error = function(e) data.frame(left_out = if (is.null(s)) "all" else s, n = NA, ratio = NA, lo = NA, hi = NA)))
stopCluster(cl); out <- do.call(rbind, res); out$left_out <- substr(out$left_out, 1, 60); print(out, row.names = FALSE, digits = 3)
write.csv(out, file.path(W, "audit_loso_surveys.csv"), row.names = FALSE)
