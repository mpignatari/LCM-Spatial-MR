# =============================================================================================
# spatial_assumptions_FC4.R
# Step 02: assumption checks for the spatial GAMs of FC4 class membership (follows step 01).
#
#   A. Isotropy (Gustavo; thin-plate s(x,y) assumes spatial dependence is the same in every
#      direction):
#        A1. Directional semivariograms (gstat): N-S, NE-SW, E-W, NW-SE.
#        A2. Isotropic thin plate s(x,y) vs anisotropic tensor te(x,y), compared by AIC (ML fits).
#        A3. Formal test of isotropy: Maity & Sherman (2012) bootstrap test, package spTest
#            (MaityTest; for irregularly spaced locations). Runs only if spTest can be installed.
#   B. GAM residual checks (R2 "diagnostics"): basis dimension check (k-index), residual Moran's I
#      of the final models, concurvity table, residual plots (gam.check).
#
#   All checks use the ILR pivot balance of each class (main outcome in step 01), both
#   RAW (balance itself) and BEYOND TRAVEL TIME (residuals of gam(balance ~ s(tt))).
#
# HOW TO RUN: folder "02_assumptions" contains this script and subfolder "data" with
#   fc4_posteriors_located.rds   (copied from 01_classmemb/results)
#   1. Change the setwd() line below to the location of your "02_assumptions" folder.
#   2. Source the script. Results are written to "02_assumptions/results".
# Outputs: isotropy_variograms_FC4.csv, isotropy_summary_FC4.csv, isotropy_te_vs_s_FC4.csv,
#   isotropy_spTest_FC4.csv (if spTest available), gam_kcheck_FC4.csv, gam_residual_moran_FC4.csv,
#   gam_concurvity_FC4.csv, plots/ (variograms, gam.check), log_spatial_assumptions_FC4.txt
# Packages: gstat, sp, sf, spdep, mgcv (spTest optional; installed automatically if possible)
# =============================================================================================

setwd("C:/Users/mp1149/Documents/12-2020/Marine Project/Ecological Economics - chap3/ERE submission/Rejection_comm/Final results/02_assumptions")

suppressPackageStartupMessages({
  library(mgcv); library(spdep); library(gstat); library(sp)
})

DATA <- "data"; OUT <- "results"; PLOTS <- file.path(OUT, "plots")
NSIM <- as.integer(Sys.getenv("MRS_NSIM", "999"))      # permutations for residual Moran
NBOOT <- as.integer(Sys.getenv("MRS_NBOOT", "500"))    # bootstrap replicates for spTest
dir.create(PLOTS, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "log_spatial_assumptions_FC4.txt"), split = TRUE)
CLASS_NAMES <- c("C1 Pragmatists", "C2 Environmentalists", "C3 Status quo", "C4 Strong status quo (small)")

# ---------------------------------------------------------------------------------------------
# 0. Data from step 01
# ---------------------------------------------------------------------------------------------
s1 <- readRDS(file.path(DATA, "fc4_posteriors_located.rds"))
Zb <- s1$Zb; xy <- s1$xy; tt <- s1$tt; C <- ncol(Zb)
d  <- data.frame(x = xy[, 1], y = xy[, 2], tt = tt)       # km (EPSG 5070 / 1000), minutes
cat("Respondents:", nrow(d), " classes:", C, "\n")

# outcomes: raw balance and balance beyond travel time (same models as step 01)
res_tt <- sapply(1:C, function(k) residuals(gam(Zb[, k] ~ s(tt, k = 10), data = d, method = "REML")))
outcomes <- list(raw = Zb, beyond_tt = res_tt)

# ---------------------------------------------------------------------------------------------
# A1. Directional semivariograms. gstat angles: degrees clockwise from north
#     (0 = N-S, 45 = NE-SW, 90 = E-W, 135 = NW-SE), tolerance +-22.5 degrees.
# ---------------------------------------------------------------------------------------------
WIDTH <- 15; CUTOFF <- 150                                 # km
DIRS  <- c(`0` = "N-S", `45` = "NE-SW", `90` = "E-W", `135` = "NW-SE")
vg_all <- list()
for (o in names(outcomes)) for (k in 1:C) {
  sp_d <- data.frame(x = d$x, y = d$y, z = outcomes[[o]][, k]); coordinates(sp_d) <- ~ x + y
  v_dir  <- variogram(z ~ 1, sp_d, alpha = c(0, 45, 90, 135), tol.hor = 22.5, width = WIDTH, cutoff = CUTOFF)
  v_omni <- variogram(z ~ 1, sp_d, width = WIDTH, cutoff = CUTOFF)
  vg_all[[paste(o, k)]] <- rbind(
    data.frame(class = CLASS_NAMES[k], outcome = o, direction = DIRS[as.character(v_dir$dir.hor)],
               dist = v_dir$dist, gamma = v_dir$gamma, np = v_dir$np),
    data.frame(class = CLASS_NAMES[k], outcome = o, direction = "omnidirectional",
               dist = v_omni$dist, gamma = v_omni$gamma, np = v_omni$np))
}
vg <- do.call(rbind, vg_all); rownames(vg) <- NULL

# Summary: pair-weighted mean semivariance at short lags (< 60 km) by direction, relative to
# the omnidirectional value. Isotropy -> ratios close to 1 in all directions.
SHORT <- 60
vg_sum <- do.call(rbind, lapply(split(vg, list(vg$class, vg$outcome), drop = TRUE), function(t) {
  s <- t[t$dist < SHORT, ]
  dl <- unname(c(DIRS, "omnidirectional"))
  g  <- setNames(sapply(dl, function(dd) with(s[s$direction == dd, ], sum(gamma * np) / sum(np))), dl)
  data.frame(class = t$class[1], outcome = t$outcome[1],
             t(round(g[DIRS] / g["omnidirectional"], 3)),
             max_min_ratio = round(max(g[DIRS]) / min(g[DIRS]), 3), check.names = FALSE)
}))
rownames(vg_sum) <- NULL

png(file.path(PLOTS, "directional_variograms_FC4.png"), width = 2400, height = 1300, res = 200)
par(mfrow = c(2, C), mar = c(4, 4, 2.5, 0.5))
cols <- c(`N-S` = "#1b9e77", `NE-SW` = "#d95f02", `E-W` = "#7570b3", `NW-SE` = "#e7298a")
for (o in names(outcomes)) for (k in 1:C) {
  t <- vg[vg$class == CLASS_NAMES[k] & vg$outcome == o, ]
  plot(NA, xlim = c(0, CUTOFF), ylim = c(0, max(t$gamma) * 1.05), xlab = "distance (km)",
       ylab = "semivariance", main = paste0(CLASS_NAMES[k], "\n", o), cex.main = 0.85)
  for (dd in DIRS) with(t[t$direction == dd, ], lines(dist, gamma, type = "b", pch = 19, cex = 0.6, col = cols[dd]))
  with(t[t$direction == "omnidirectional", ], lines(dist, gamma, lwd = 2, lty = 2))
  if (k == 1 && o == "raw") legend("bottomright", c(DIRS, "omni"), col = c(cols, "black"),
                                   lty = c(1, 1, 1, 1, 2), cex = 0.6, bty = "n")
}
dev.off()

# ---------------------------------------------------------------------------------------------
# A2. Isotropic thin plate vs anisotropic tensor product (ML fits, AIC). te(x,y) lets the
#     smoothness differ along x and y; if it does not fit better, isotropy is adequate.
# ---------------------------------------------------------------------------------------------
te_tab <- do.call(rbind, lapply(1:C, function(k) {
  d$v <- Zb[, k]
  f <- list(raw_tp       = v ~ s(x, y, k = 80),
            raw_te       = v ~ te(x, y, k = c(8, 8)),
            beyond_tt_tp = v ~ s(tt, k = 10) + s(x, y, k = 80),
            beyond_tt_te = v ~ s(tt, k = 10) + te(x, y, k = c(8, 8)))
  m <- lapply(f, gam, data = d, method = "ML")
  a <- sapply(m, AIC); e <- sapply(m, function(mm) sum(mm$edf[-1]))
  data.frame(class = CLASS_NAMES[k], model = c("raw", "beyond_tt"),
             AIC_thinplate = round(a[c(1, 3)], 2), AIC_tensor = round(a[c(2, 4)], 2),
             dAIC_tensor_minus_tp = round(a[c(2, 4)] - a[c(1, 3)], 2),
             edf_thinplate = round(e[c(1, 3)], 2), edf_tensor = round(e[c(2, 4)], 2))
}))
rownames(te_tab) <- NULL

# ---------------------------------------------------------------------------------------------
# A3. Formal isotropy test: Maity & Sherman (2012), spTest::MaityTest.
#     H0: semivariogram at lag h is equal in orthogonal directions:
#         gamma(L,0) = gamma(0,L)  (E-W vs N-S)  and  gamma(L,L) = gamma(-L,L)  (diagonals).
#     Chi-square test, df = 2; variance by spatial block bootstrap.
# ---------------------------------------------------------------------------------------------
if (!requireNamespace("spTest", quietly = TRUE)) {
  try(install.packages("spTest"), silent = TRUE)
  if (!requireNamespace("spTest", quietly = TRUE))       # archived on CRAN: install from archive
    try(install.packages("https://cran.r-project.org/src/contrib/Archive/spTest/spTest_0.2.4.tar.gz",
                         repos = NULL, type = "source"), silent = TRUE)
}
sp_tab <- NULL
if (requireNamespace("spTest", quietly = TRUE)) {
  A <- rbind(c(1, -1, 0, 0), c(0, 0, 1, -1))
  set.seed(2028)
  sp_tab <- do.call(rbind, lapply(c(20, 40), function(L) {
    lagmat <- rbind(c(L, 0), c(0, L), c(L, L), c(-L, L))
    do.call(rbind, lapply(names(outcomes), function(o) do.call(rbind, lapply(1:C, function(k) {
      r <- tryCatch(spTest::MaityTest(spdata = cbind(d$x, d$y, outcomes[[o]][, k]), lagmat = lagmat,
                                      A = A, df = 2, xlims = range(d$x), ylims = range(d$y),
                                      block.dims = c(100, 100), nBoot = NBOOT),
                    error = function(e) { message("MaityTest error: ", conditionMessage(e)); NULL })
      if (!is.null(r) && L == 20 && o == "raw" && k == 1) { cat("\nMaityTest output elements:\n"); print(names(r)) }
      if (is.null(r)) return(data.frame(class = CLASS_NAMES[k], outcome = o, lag_km = L,
                                        chi2 = NA, df = 2, p_value = NA))
      pick <- function(nms) { v <- r[intersect(nms, names(r))]; if (length(v)) as.numeric(v[[1]])[1] else NA }
      data.frame(class = CLASS_NAMES[k], outcome = o, lag_km = L,
                 chi2 = round(pick(c("test.stat", "chisq.stat")), 3), df = 2,
                 p_value = round(pick(c("pvalue.finite", "p.value.finite", "pvalue.chisq", "p.value")), 4))
    }))))
  }))
  write.csv(sp_tab, file.path(OUT, "isotropy_spTest_FC4.csv"), row.names = FALSE)
} else cat("\nspTest not available: A3 skipped (A1 and A2 still answer the isotropy question).\n")

# ---------------------------------------------------------------------------------------------
# B. GAM residual checks for the step-01 models (ILR balance, Gaussian, ML)
# ---------------------------------------------------------------------------------------------
knn_W <- function(coords, k = 6) {                       # main weights as in step 01
  nb <- knn2nb(knearneigh(coords, k = k), sym = TRUE)
  while (n.comp.nb(nb)$nc > 1) { k <- k + 1; nb <- knn2nb(knearneigh(coords, k = k), sym = TRUE) }
  nb2listw(nb, style = "W")
}
lw <- suppressWarnings(knn_W(xy))

kc_tab <- mi_tab <- cc_tab <- NULL
set.seed(2029)
for (k in 1:C) {
  d$v <- Zb[, k]
  m <- list(xy        = gam(v ~ s(x, y, k = 80), data = d, method = "ML"),
            tt        = gam(v ~ s(tt, k = 10), data = d, method = "ML"),
            tt_plus_xy = gam(v ~ s(tt, k = 10) + s(x, y, k = 80), data = d, method = "ML"))
  for (nm in names(m)) {
    kk <- k.check(m[[nm]])
    kc_tab <- rbind(kc_tab, data.frame(class = CLASS_NAMES[k], model = nm, smooth = rownames(kk),
                                       k_prime = kk[, "k'"], edf = round(kk[, "edf"], 2),
                                       k_index = round(kk[, "k-index"], 3), p_value = kk[, "p-value"]))
    mt <- moran.mc(residuals(m[[nm]]), lw, nsim = NSIM)
    mi_tab <- rbind(mi_tab, data.frame(class = CLASS_NAMES[k], model = nm,
                                       moran_I_resid = round(unname(mt$statistic), 4), p_value = mt$p.value))
  }
  cv <- concurvity(m$tt_plus_xy, full = FALSE)
  cc_tab <- rbind(cc_tab, data.frame(class = CLASS_NAMES[k], measure = c("worst", "observed", "estimate"),
                                     s_xy_vs_s_tt = round(sapply(c("worst", "observed", "estimate"),
                                                                 function(z) cv[[z]]["s(x,y)", "s(tt)"]), 3)))
  png(file.path(PLOTS, sprintf("gam_check_class%d_FC4.png", k)), width = 1600, height = 1600, res = 200)
  par(mfrow = c(2, 2)); invisible(capture.output(gam.check(m$tt_plus_xy, rep = 200)))
  mtext(paste(CLASS_NAMES[k], "- ILR ~ s(tt) + s(x,y)"), outer = TRUE, line = -1.5, cex = 0.9)
  dev.off()
}

# ---------------------------------------------------------------------------------------------
# Save and print
# ---------------------------------------------------------------------------------------------
write.csv(vg,     file.path(OUT, "isotropy_variograms_FC4.csv"), row.names = FALSE)
write.csv(vg_sum, file.path(OUT, "isotropy_summary_FC4.csv"),    row.names = FALSE)
write.csv(te_tab, file.path(OUT, "isotropy_te_vs_s_FC4.csv"),    row.names = FALSE)
write.csv(kc_tab, file.path(OUT, "gam_kcheck_FC4.csv"),          row.names = FALSE)
write.csv(mi_tab, file.path(OUT, "gam_residual_moran_FC4.csv"),  row.names = FALSE)
write.csv(cc_tab, file.path(OUT, "gam_concurvity_FC4.csv"),      row.names = FALSE)
options(width = 200)
cat("\n== A1. Directional semivariance at lags <", SHORT, "km, relative to omnidirectional (1 = isotropic)\n")
print(vg_sum, row.names = FALSE)
cat("\n== A2. Thin plate (isotropic) vs tensor te(x,y) (anisotropic): dAIC > 0 -> isotropic thin plate preferred\n")
print(te_tab, row.names = FALSE)
if (!is.null(sp_tab)) { cat("\n== A3. Maity-Sherman isotropy test (spTest), H0: isotropy\n"); print(sp_tab, row.names = FALSE) }
cat("\n== B1. Basis dimension check (k-index < 1 with small p -> k may be too low)\n"); print(kc_tab, row.names = FALSE)
cat("\n== B2. Moran's I of GAM residuals (main k-NN weights)\n"); print(mi_tab, row.names = FALSE)
cat("\n== B3. Concurvity of s(x,y) with s(tt) in s(tt) + s(x,y)\n"); print(cc_tab, row.names = FALSE)
sink()
