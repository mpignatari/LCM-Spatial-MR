# =============================================================================================
# spatial_uncertainty_FC4.R
# Step 03: first-stage (LCM) uncertainty carried into the second-stage spatial analysis (R1.2).
#
# The spatial tests of step 01 treat the FC4 posteriors as known. Here the Latent GOLD parameter
# uncertainty is propagated (Krinsky & Robb 1986):
#   1. Draw parameter vectors from N(estimates, covariance) of FC4 (full Latent GOLD vcov).
#   2. For each draw: recompute priors and posteriors, ILR balances, and repeat the key tests:
#        - Moran's I (main k-NN weights), raw and beyond travel time;
#        - GAM test s(tt) vs s(tt) + s(x,y) (beyond travel time), ML, F test.
#   3. Pool across draws with Rubin's rules (Rubin 1987): Moran's I estimate + randomisation
#      variance; GAM F tests with the D2 rule for combining test statistics (Li, Meng,
#      Raghunathan & Rubin 1991). Also reported: median p and share of draws with p < .05 / .10.
#   4. Class-specific WTP (-beta / beta_cost) and class shares with 95% Krinsky-Robb intervals.
#   5. Saves the posteriors of every draw (used in step 04 for the uncertainty fading of the maps).
#
# HOW TO RUN: folder "03_uncertainty" contains this script and subfolder "data" with
#   FC4_vcov.csv                       Latent GOLD parameters + full covariance (FC4)
#   CE_rec2_factorsc_exclall3_tt.csv   choice data used in Latent GOLD
#   fc4_posteriors_located.rds         from 01_classmemb/results
#   1. Change the setwd() line below to the location of your "03_uncertainty" folder.
#   2. Source the script (500 draws: roughly 10-30 minutes). Results go to "03_uncertainty/results".
# Outputs: uncertainty_moran_FC4.csv, uncertainty_gam_FC4.csv, uncertainty_wtp_FC4.csv,
#   uncertainty_shares_FC4.csv, fc4_posterior_draws.rds, log_spatial_uncertainty_FC4.txt
# Packages: mgcv, spdep, MASS
# =============================================================================================

setwd("C:/Users/mp1149/Documents/12-2020/Marine Project/Ecological Economics - chap3/ERE submission/Rejection_comm/Final results/03_uncertainty")

suppressPackageStartupMessages({ library(mgcv); library(spdep); library(MASS) })

DATA <- "data"; OUT <- "results"
NDRAW <- as.integer(Sys.getenv("MRS_NDRAW", "500"))     # Krinsky-Robb draws
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "log_spatial_uncertainty_FC4.txt"), split = TRUE)
CLASS_NAMES <- c("C1 Pragmatists", "C2 Environmentalists", "C3 Status quo", "C4 Strong status quo (small)")

# ---------------------------------------------------------------------------------------------
# 1. FC4 parameters, covariance, data (same construction as step 01)
# ---------------------------------------------------------------------------------------------
vc  <- read.delim(file.path(DATA, "FC4_vcov.csv"), check.names = FALSE)
lab <- vc$Label; est <- vc$Parameter
V   <- as.matrix(vc[, grepl("^r\\d{4}c\\d{2}$", names(vc))]); V <- (V + t(V)) / 2
cls <- as.integer(sub(".*Class(\\d+)$", "\\1", lab)); C <- max(cls)
attrs <- c("opt3", "mr", "job", "carbon", "cost")
var   <- sub(" \\|\\|.*", "", lab)
is_attr <- grepl("\\|\\| Y \\|\\|", lab)
vname <- ifelse(grepl("^Class\\d+$", var), "Intercept", var)
mvars <- unique(vname[!is_attr]); covs <- setdiff(mvars, "Intercept")
getB <- function(th) { B <- sapply(1:C, function(c) th[is_attr & cls == c][match(attrs, var[is_attr & cls == c])]); rownames(B) <- attrs; B }
getG <- function(th) { G <- sapply(1:C, function(c) th[!is_attr & cls == c][match(mvars, vname[!is_attr & cls == c])]); rownames(G) <- mvars; G }

ce <- read.csv(file.path(DATA, "CE_rec2_factorsc_exclall3_tt.csv"))
ce <- ce[order(ce$pid, ce$gid, ce$alt), ]
ce <- ce[ce$pid %in% unique(ce$pid[complete.cases(ce[, covs])]), ]
pids  <- unique(ce$pid); pers1 <- ce[!duplicated(ce$pid), ]
X <- as.matrix(ce[, attrs]); Y <- ce$Y
key <- paste(ce$pid, ce$gid); task <- match(key, unique(key))
task_pid <- match(ce$pid, pids)[!duplicated(task)]
Z <- cbind(Intercept = 1, as.matrix(pers1[, covs]))
prior_fun <- function(G) { e <- Z %*% G; e <- e - apply(e, 1, max); exp(e) / rowSums(exp(e)) }
post_fun  <- function(B, prior) {
  eV <- exp(pmin(X %*% B, 700))
  lt <- log(pmax(rowsum(eV * Y, task), 1e-300)) - log(rowsum(eV, task))
  lc <- rowsum(lt, task_pid)
  P  <- prior * exp(lc - apply(lc, 1, max)); P / rowSums(P)
}

s1  <- readRDS(file.path(DATA, "fc4_posteriors_located.rds"))
loc <- match(s1$pids, pids)                                # located respondents, step-01 order
xy  <- s1$xy; tt <- s1$tt
P0  <- post_fun(getB(est), prior_fun(getG(est)))[loc, ]
cat("Respondents located:", length(loc), " draws:", NDRAW, "\n")
cat("Check vs step 01 posteriors (max abs diff):", signif(max(abs(P0 - s1$P)), 3), "\n")

ilr_balance <- function(P, eps = 1e-6) {
  Pc <- pmin(pmax(P, eps), 1); Pc <- Pc / rowSums(Pc); L <- log(Pc)
  sapply(1:ncol(P), function(k) sqrt((ncol(P) - 1) / ncol(P)) * (L[, k] - rowMeans(L[, -k, drop = FALSE])))
}

# ---------------------------------------------------------------------------------------------
# 2. Weights and GAM set-up (same models as step 01)
# ---------------------------------------------------------------------------------------------
nb <- knn2nb(knearneigh(xy, k = 6), sym = TRUE); kk <- 6
while (n.comp.nb(nb)$nc > 1) { kk <- kk + 1; nb <- knn2nb(knearneigh(xy, k = kk), sym = TRUE) }
lw <- nb2listw(nb, style = "W")
cat("Main weights k:", kk, "\n")

d <- data.frame(x = xy[, 1], y = xy[, 2], tt = tt)
fit <- function(f, yv, method = "ML") { d$v <- yv; gam(f, data = d, method = method) }
f_tt <- v ~ s(tt, k = 10); f_both <- v ~ s(tt, k = 10) + s(x, y, k = 80)

one_draw <- function(P) {
  Zb <- ilr_balance(P)
  t(sapply(1:C, function(k) {
    z   <- Zb[, k]
    res <- residuals(fit(f_tt, z, "REML"))                        # beyond travel time (as step 01)
    mr  <- moran.test(z,   lw, randomisation = TRUE)
    mb  <- moran.test(res, lw, randomisation = TRUE)
    m1 <- fit(f_tt, z); m2 <- fit(f_both, z)
    a  <- anova(m1, m2, test = "F")
    c(I_raw = unname(mr$estimate[1]), varI_raw = unname(mr$estimate[3]), EI = unname(mr$estimate[2]),
      I_bt = unname(mb$estimate[1]), varI_bt = unname(mb$estimate[3]),
      F = a$F[2], df1 = a$Df[2], p_gam = ifelse(is.finite(a$`Pr(>F)`[2]), a$`Pr(>F)`[2], 1))
  }))
}

# ---------------------------------------------------------------------------------------------
# 3. Krinsky-Robb draws
# ---------------------------------------------------------------------------------------------
set.seed(2030)
TH <- mvrnorm(NDRAW, mu = est, Sigma = V, tol = 1e-6)    # rows = draws (singular V: constraints kept)
post_draws <- array(NA, c(length(loc), C, NDRAW))
res_draws  <- array(NA, c(C, 8, NDRAW))
t0 <- Sys.time()
for (r in 1:NDRAW) {
  P <- post_fun(getB(TH[r, ]), prior_fun(getG(TH[r, ])))[loc, ]
  post_draws[, , r] <- P
  res_draws[, , r]  <- one_draw(P)
  if (r %% 50 == 0) cat("draw", r, "of", NDRAW, " elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
dimnames(res_draws) <- list(CLASS_NAMES, colnames(one_draw(P0)), NULL)
obs <- one_draw(P0)                                        # point estimates (no uncertainty)

# ---------------------------------------------------------------------------------------------
# 4. Pooling
# ---------------------------------------------------------------------------------------------
rubin_moran <- function(I, W, EI) {                        # Rubin's rules, one-sided test I > E[I]
  m <- length(I); Ib <- mean(I); Wb <- mean(W); Bv <- var(I); Tv <- Wb + (1 + 1 / m) * Bv
  rr <- (1 + 1 / m) * Bv / Wb; dfr <- (m - 1) * (1 + 1 / rr)^2
  c(I_pooled = Ib, se_total = sqrt(Tv), share_between = (1 + 1 / m) * Bv / Tv,
    p_pooled = unname(pt((Ib - EI) / sqrt(Tv), dfr, lower.tail = FALSE)))
}
d2_pool <- function(Fs, df1) {                             # D2 rule for chi-square statistics
  # draws where the extra s(x,y) is penalised away (df <= 0 or F missing) contribute a statistic of 0
  ok0 <- is.finite(Fs) & is.finite(df1) & df1 > 0
  dch <- ifelse(ok0, pmax(Fs * df1, 0), 0); k <- mean(df1[ok0]); m <- length(dch)
  rr <- (1 + 1 / m) * var(sqrt(dch))
  D2 <- (mean(dch) / k - (m + 1) / (m - 1) * rr) / (1 + rr)
  v  <- k^(-3 / m) * (m - 1) * (1 + 1 / rr)^2
  c(D2 = max(D2, 0), df1 = k, df2 = v, p_D2 = pf(max(D2, 0), k, v, lower.tail = FALSE))
}
moran_tab <- do.call(rbind, lapply(1:C, function(k) {
  R <- res_draws[k, , ]; EI <- obs[k, "EI"]
  rbind(data.frame(class = CLASS_NAMES[k], test = "Moran raw",
                   I_point = obs[k, "I_raw"], t(rubin_moran(R["I_raw", ], R["varI_raw", ], EI))),
        data.frame(class = CLASS_NAMES[k], test = "Moran beyond tt",
                   I_point = obs[k, "I_bt"], t(rubin_moran(R["I_bt", ], R["varI_bt", ], EI))))
}))
gam_tab <- do.call(rbind, lapply(1:C, function(k) {
  R <- res_draws[k, , ]
  data.frame(class = CLASS_NAMES[k], test = "GAM s(x,y) beyond tt (ILR)",
             p_point = obs[k, "p_gam"], t(d2_pool(R["F", ], R["df1", ])),
             p_median = median(R["p_gam", ]), share_p_lt_05 = mean(R["p_gam", ] < .05),
             share_p_lt_10 = mean(R["p_gam", ] < .10))
}))

# WTP and class shares (Krinsky-Robb percentile intervals)
wtp_draw <- function(th) { B <- getB(th); -B[c("opt3", "mr", "job", "carbon"), ] / rep(B["cost", ], each = 4) }
W0 <- wtp_draw(est); WD <- sapply(1:NDRAW, function(r) wtp_draw(TH[r, ]), simplify = "array")
wtp_tab <- do.call(rbind, lapply(1:C, function(k) data.frame(
  class = CLASS_NAMES[k], attribute = rownames(W0), WTP = W0[, k],
  median = apply(WD[, k, ], 1, median),
  lo95 = apply(WD[, k, ], 1, quantile, .025), hi95 = apply(WD[, k, ], 1, quantile, .975))))
wtp_tab$attribute <- c(opt3 = "Status quo (ASC)", mr = "Marine reserves (per unit)",
                       job = "Jobs (per unit)", carbon = "Carbon (per unit)")[wtp_tab$attribute]
sh <- sapply(1:NDRAW, function(r) colMeans(post_draws[, , r]))
share_tab <- data.frame(class = CLASS_NAMES, share = colMeans(P0),
                        lo95 = apply(sh, 1, quantile, .025), hi95 = apply(sh, 1, quantile, .975))

# Respondent-level uncertainty of class probabilities (input for map fading in step 04)
post_sd <- apply(post_draws, c(1, 2), sd)
cat("\nMean SD of respondent class probabilities across draws:", round(colMeans(post_sd), 3), "\n")

# ---------------------------------------------------------------------------------------------
# 5. Save and print
# ---------------------------------------------------------------------------------------------
rnd <- function(t) { num <- sapply(t, is.numeric); t[num] <- lapply(t[num], round, 4); rownames(t) <- NULL; t }
write.csv(rnd(moran_tab), file.path(OUT, "uncertainty_moran_FC4.csv"),  row.names = FALSE)
write.csv(rnd(gam_tab),   file.path(OUT, "uncertainty_gam_FC4.csv"),    row.names = FALSE)
write.csv(rnd(wtp_tab),   file.path(OUT, "uncertainty_wtp_FC4.csv"),    row.names = FALSE)
write.csv(rnd(share_tab), file.path(OUT, "uncertainty_shares_FC4.csv"), row.names = FALSE)
saveRDS(list(post_draws = post_draws, P = P0, post_sd = post_sd, xy = xy, tt = tt, pids = s1$pids),
        file.path(OUT, "fc4_posterior_draws.rds"))
options(width = 200)
cat("\n== Moran's I with LCM uncertainty (Rubin's rules; one-sided p, H1: positive autocorrelation)\n"); print(rnd(moran_tab), row.names = FALSE)
cat("\n== GAM test s(tt) vs s(tt)+s(x,y) with LCM uncertainty (D2 pooled p; distribution of p over draws)\n"); print(rnd(gam_tab), row.names = FALSE)
cat("\n== Class-specific WTP (USD) with 95% Krinsky-Robb intervals\n"); print(rnd(wtp_tab), row.names = FALSE)
cat("\n== Class shares (mean posterior) with 95% intervals\n"); print(rnd(share_tab), row.names = FALSE)
sink()
