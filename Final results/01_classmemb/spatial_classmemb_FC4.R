# =============================================================================================
# spatial_classmemb_FC4.R
# Spatial analysis of latent-class membership probabilities -- final model FC4
# (Latent GOLD choice model, common (fixed) cost coefficient, 4 classes, covariates: 5 attitude
#  factors + travel time to the coast).
#
# Revised version of spatial_Moran_GAM_classmemb_fin3.R. Changes requested by the reviewers:
#   * Circularity (R1.1, R2): travel time is in the class-membership function, so raw spatial
#     clustering of the posteriors is partly built in. Every test is reported twice:
#       - RAW (description): Moran's I / GAM s(x,y) on the probabilities.
#       - BEYOND TRAVEL TIME (test): Moran's I on residuals of a travel-time model, and the GAM
#         model comparison s(tt) vs s(tt) + s(x,y).
#     Plus a simulation null from the fitted LCM (does the observed clustering exceed what the
#     model itself produces?).
#   * Compositional data (R1.3, R2): main analysis on ILR pivot balances (one balance per class:
#     log of that class's probability relative to the geometric mean of the others), Gaussian
#     GAMs; quasibinomial GAMs per class as robustness. No ad hoc renormalisation.
#   * One pre-defined GAM test (R2 "diagnostics"): ML-fitted nested models compared with an
#     F test (anova), instead of reporting the smooth test and the incremental test side by side.
#   * ZIP-code concerns (R2): k = 4 / 8 / 16 nearest neighbours and a ZIP-level analysis.
#
# HOW TO RUN: the folder "01_classmemb" contains this script and a subfolder "data" with all inputs.
#   1. Change the setwd() line below to the location of your "01_classmemb" folder.
#   2. Source the script. Results are written to "01_classmemb/results".
#
# Inputs (folder "data"):
#   CE_rec2_factorsc_exclall3_tt.csv   choice data used in Latent GOLD
#   FC4_vcov.csv                       Latent GOLD parameters + covariance (FC4)
#   FC4_classpred.csv                  Latent GOLD posteriors (FC4), used to check the recomputation
#   ols_travel2_covlcm.csv             respondent ZIP codes
#   OR_zipCodes_m/OR_zipCodes_m.shp    Oregon ZIP polygons (with all shapefile parts)
# Outputs (folder "results"): moran_classes_FC4.csv, gam_classes_FC4.csv, simulation_null_FC4.csv,
#   fc4_posteriors_located.rds (used by the next steps)
# Packages: sf, spdep, mgcv, dplyr, stringr
# =============================================================================================

setwd("C:/Users/mp1149/Documents/12-2020/Marine Project/Ecological Economics - chap3/ERE submission/Rejection_comm/Final results/01_classmemb")

suppressPackageStartupMessages({
  library(sf); library(spdep); library(mgcv); library(dplyr); library(stringr)
})

DATA  <- "data"                                          # inputs
OUT   <- "results"                                       # outputs
NSIM  <- as.integer(Sys.getenv("MRS_NSIM", "999"))       # permutations / simulations
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "log_spatial_classmemb_FC4.txt"), split = TRUE)   # console output also saved
CLASS_NAMES <- c("C1 Pragmatists", "C2 Environmentalists", "C3 Status quo", "C4 Strong status quo (small)")

# ---------------------------------------------------------------------------------------------
# 1. LCM: parameters from Latent GOLD, posteriors recomputed and checked against Latent GOLD
# ---------------------------------------------------------------------------------------------
vc   <- read.delim(file.path(DATA, "FC4_vcov.csv"), check.names = FALSE)
lab  <- vc$Label; est <- vc$Parameter
cls  <- as.integer(sub(".*Class(\\d+)$", "\\1", lab)); C <- max(cls)
attrs <- c("opt3", "mr", "job", "carbon", "cost")
var   <- sub(" \\|\\|.*", "", lab)
is_attr <- grepl("\\|\\| Y \\|\\|", lab)
B <- sapply(1:C, function(c) est[is_attr & cls == c][match(attrs, var[is_attr & cls == c])])
rownames(B) <- attrs
vname <- ifelse(grepl("^Class\\d+$", var), "Intercept", var)
mvars <- unique(vname[!is_attr])
G <- sapply(1:C, function(c) est[!is_attr & cls == c][match(mvars, vname[!is_attr & cls == c])])
rownames(G) <- mvars
covs <- setdiff(mvars, "Intercept")

ce <- read.csv(file.path(DATA, "CE_rec2_factorsc_exclall3_tt.csv"))
ce <- ce[order(ce$pid, ce$gid, ce$alt), ]
ce <- ce[ce$pid %in% unique(ce$pid[complete.cases(ce[, covs])]), ]   # Latent GOLD: exclude missing
pids  <- unique(ce$pid)
pers1 <- ce[!duplicated(ce$pid), ]
X <- as.matrix(ce[, attrs]); Y <- ce$Y
key <- paste(ce$pid, ce$gid); task <- match(key, unique(key))
task_pid <- match(ce$pid, pids)[!duplicated(task)]
Z <- cbind(Intercept = 1, as.matrix(pers1[, covs]))

prior_fun <- function(G) { e <- Z %*% G; e <- e - apply(e, 1, max); exp(e) / rowSums(exp(e)) }
post_fun  <- function(B, prior, Yc = Y) {
  eV <- exp(pmin(X %*% B, 700))
  lt <- log(pmax(rowsum(eV * Yc, task), 1e-300)) - log(rowsum(eV, task))
  lc <- rowsum(lt, task_pid)
  P  <- prior * exp(lc - apply(lc, 1, max)); P / rowSums(P)
}
prior <- prior_fun(G); post <- post_fun(B, prior)

cp <- read.csv(file.path(DATA, "FC4_classpred.csv"), check.names = FALSE,
               strip.white = TRUE, na.strings = c(".", "", "NA"))
cp <- cp[!duplicated(cp$pid), ]; cp <- cp[match(pids, cp$pid), ]
lg_post <- sapply(paste0("clu#", 1:C), function(v) as.numeric(cp[[v]]))
cat("Respondents:", length(pids), " classes:", C, "\n")
cat("Max |posterior - Latent GOLD|:", signif(max(abs(post - lg_post), na.rm = TRUE), 3), "\n")
cat("Class shares:", round(colMeans(post), 3), "\n")

# ---------------------------------------------------------------------------------------------
# 2. Locations and spatial weights (same construction as the original script)
# ---------------------------------------------------------------------------------------------
std_zip <- function(z) str_pad(substr(str_extract(as.character(z), "\\d{5}"), 1, 5), 5, pad = "0")
zip_m   <- st_read(file.path(DATA, "OR_zipCodes_m/OR_zipCodes_m.shp"), quiet = TRUE) |>
  st_make_valid() |> st_transform(5070)
zcol    <- names(zip_m)[tolower(names(zip_m)) %in% c("zip5", "zip", "zip_code", "zcta5", "name")][1]
zip_m$Zip5 <- std_zip(zip_m[[zcol]])
zip_pts <- suppressWarnings(st_point_on_surface(zip_m["Zip5"]))

people <- read.csv(file.path(DATA, "ols_travel2_covlcm.csv"))
people <- people[!duplicated(people$pid), ]
people$Zip5 <- std_zip(people$Zip)
idx <- match(people$Zip5[match(pids, people$pid)], zip_pts$Zip5)
ok  <- !is.na(idx)                                        # respondents whose ZIP is in the shapefile
cat("Located respondents:", sum(ok), "of", length(pids), "\n")
set.seed(12345)
pts <- st_jitter(st_sf(pid = pids[ok], geometry = st_geometry(zip_pts)[idx[ok]]), amount = 10)
xy  <- st_coordinates(pts) / 1000                         # km
P   <- post[ok, ]; tt <- pers1$Total_TravelTime[ok]

# symmetric, row-standardised k-NN. Main weights: as in the original script (start at k = 6 and
# increase until the graph is connected). Sensitivity: k = 4 and k = 16 exactly (not forced to connect).
knn_W <- function(coords, k, connect = FALSE) {
  nb <- knn2nb(knearneigh(coords, k = k), sym = TRUE)
  while (connect && n.comp.nb(nb)$nc > 1) { k <- k + 1; nb <- knn2nb(knearneigh(coords, k = k), sym = TRUE) }
  structure(listw2mat(nb2listw(nb, style = "W", zero.policy = TRUE)), k_used = k)
}
W_main <- knn_W(xy, 6, connect = TRUE)
W_list <- setNames(list(W_main, knn_W(xy, 4), knn_W(xy, 16)),
                   c(paste0("k", attr(W_main, "k_used"), " (main)"), "k4", "k16"))
zip_of <- people$Zip5[match(pids[ok], people$pid)]
zips   <- unique(zip_of)
Azip   <- outer(zips, zip_of, "==") * 1; Azip <- Azip / rowSums(Azip)        # ZIP averaging
W_zip  <- knn_W(st_coordinates(zip_pts[match(zips, zip_pts$Zip5), ]) / 1000, 4, connect = TRUE)
cat("Unique ZIPs:", length(zips), " main k:", attr(W_main, "k_used"),
    " share of neighbour links within the same ZIP:",
    round(sum((W_main > 0) * outer(zip_of, zip_of, "==")) / sum(W_main > 0), 3), "\n")

moran_I <- function(x, W) { z <- x - mean(x); as.numeric(crossprod(z, W %*% z) / crossprod(z)) }
perm_p  <- function(x, W, nsim = NSIM) {
  I0 <- moran_I(x, W); (1 + sum(replicate(nsim, moran_I(sample(x), W)) >= I0)) / (nsim + 1)
}

# ---------------------------------------------------------------------------------------------
# 3. ILR pivot balances: one per class, class k against the geometric mean of the others
# ---------------------------------------------------------------------------------------------
ilr_balance <- function(P, eps = 1e-6) {    # eps: zero replacement before taking logs
  Pc <- pmin(pmax(P, eps), 1); Pc <- Pc / rowSums(Pc); L <- log(Pc)
  sapply(1:ncol(P), function(k) sqrt((ncol(P) - 1) / ncol(P)) * (L[, k] - rowMeans(L[, -k, drop = FALSE])))
}
Zb <- ilr_balance(P)

# ---------------------------------------------------------------------------------------------
# 4. Moran's I: raw (description) and beyond travel time (test), several weights + ZIP level
# ---------------------------------------------------------------------------------------------
set.seed(2026)
moran_tab <- do.call(rbind, lapply(1:C, function(k) {
  res_ilr <- residuals(gam(Zb[, k] ~ s(tt, k = 10), method = "REML"))
  res_qb  <- residuals(gam(P[, k] ~ s(tt, k = 10), family = quasibinomial(), method = "REML"),
                       type = "response")
  rbind(
    data.frame(class = CLASS_NAMES[k], outcome = "ILR balance", weights = names(W_list),
               I_raw = sapply(W_list, function(W) moran_I(Zb[, k], W)),
               p_raw = sapply(W_list, function(W) perm_p(Zb[, k], W)),
               I_beyond_tt = sapply(W_list, function(W) moran_I(res_ilr, W)),
               p_beyond_tt = sapply(W_list, function(W) perm_p(res_ilr, W))),
    data.frame(class = CLASS_NAMES[k], outcome = "Probability", weights = names(W_list),
               I_raw = sapply(W_list, function(W) moran_I(P[, k], W)),
               p_raw = sapply(W_list, function(W) perm_p(P[, k], W)),
               I_beyond_tt = sapply(W_list, function(W) moran_I(res_qb, W)),
               p_beyond_tt = sapply(W_list, function(W) perm_p(res_qb, W))),
    data.frame(class = CLASS_NAMES[k], outcome = "Probability", weights = "ZIP level",
               I_raw = moran_I(drop(Azip %*% P[, k]), W_zip),
               p_raw = perm_p(drop(Azip %*% P[, k]), W_zip),
               I_beyond_tt = moran_I(drop(Azip %*% res_qb), W_zip),
               p_beyond_tt = perm_p(drop(Azip %*% res_qb), W_zip)))
}))
rownames(moran_tab) <- NULL

# ---------------------------------------------------------------------------------------------
# 5. GAMs: raw surface vs flat (description); s(tt) vs s(tt) + s(x,y) (test beyond distance)
#    ILR balances: Gaussian GAMs (main). Probabilities: quasibinomial GAMs (robustness).
#    Nested models fitted by ML and compared with an F test.
# ---------------------------------------------------------------------------------------------
d <- data.frame(x = xy[, 1], y = xy[, 2], tt = tt)
gam_tests <- function(yv, fam) {
  d$v <- yv
  m_flat <- gam(v ~ 1, data = d, family = fam, method = "ML")
  m_xy   <- gam(v ~ s(x, y, k = 80), data = d, family = fam, method = "ML")
  m_tt   <- gam(v ~ s(tt, k = 10), data = d, family = fam, method = "ML")
  m_both <- gam(v ~ s(tt, k = 10) + s(x, y, k = 80), data = d, family = fam, method = "ML")
  a1 <- anova(m_flat, m_xy, test = "F"); a2 <- anova(m_tt, m_both, test = "F")
  data.frame(edf_xy_raw = sum(m_xy$edf[-1]), dev_expl_raw = summary(m_xy)$dev.expl,
             p_raw_surface = a1$`Pr(>F)`[2],
             edf_tt = sum(m_tt$edf[-1]), dev_expl_tt = summary(m_tt)$dev.expl,
             p_tt_smooth = summary(m_tt)$s.table[1, "p-value"],
             dev_expl_tt_xy = summary(m_both)$dev.expl,
             edf_xy_beyond = unname(m_both$edf[grepl("s\\(x,y\\)", names(m_both$edf))] |> sum()),
             p_beyond_tt = a2$`Pr(>F)`[2],
             concurvity_xy = unname(concurvity(m_both, full = TRUE)["estimate", "s(x,y)"]))
}
Zb3 <- ilr_balance(P, eps = 1e-3)               # sensitivity of the ILR results to zero replacement
gam_tab <- do.call(rbind, lapply(1:C, function(k) rbind(
  cbind(class = CLASS_NAMES[k], outcome = "ILR balance (Gaussian, main)", gam_tests(Zb[, k], gaussian())),
  cbind(class = CLASS_NAMES[k], outcome = "ILR balance, eps = 1e-3", gam_tests(Zb3[, k], gaussian())),
  cbind(class = CLASS_NAMES[k], outcome = "Probability (quasibinomial)", gam_tests(P[, k], quasibinomial())))))

# ---------------------------------------------------------------------------------------------
# 6. Simulation null from the fitted LCM: is the observed clustering larger than the model
#    (travel time + attitudes, no extra spatial dependence) produces by itself?
# ---------------------------------------------------------------------------------------------
simulate_Y <- function() {
  cl <- apply(prior, 1, function(p) sample.int(C, 1, prob = p))
  V  <- X %*% B
  u  <- V[cbind(seq_len(nrow(V)), cl[task_pid[task]])] - log(-log(runif(nrow(V))))
  as.numeric(ave(u, task, FUN = function(z) z == max(z)))
}
W8 <- W_main
obs_stat <- c(apply(P, 2, moran_I, W = W8), apply(Zb, 2, moran_I, W = W8))
set.seed(2027)
sims <- t(replicate(NSIM, {
  Ps <- post_fun(B, prior, simulate_Y())[ok, ]
  c(apply(Ps, 2, moran_I, W = W8), apply(ilr_balance(Ps), 2, moran_I, W = W8))
}))
sim_tab <- data.frame(class = rep(CLASS_NAMES, 2), outcome = rep(c("Probability", "ILR balance"), each = C),
                      I_obs = obs_stat, I_null_mean = colMeans(sims),
                      I_null_95 = apply(sims, 2, quantile, 0.95),
                      p_model = (1 + colSums(sweep(sims, 2, obs_stat, ">="))) / (NSIM + 1))

# ---------------------------------------------------------------------------------------------
# 7. Save and print
# ---------------------------------------------------------------------------------------------
rnd <- function(t) { num <- sapply(t, is.numeric); t[num] <- lapply(t[num], round, 4); t }
write.csv(rnd(moran_tab), file.path(OUT, "moran_classes_FC4.csv"), row.names = FALSE)
write.csv(rnd(gam_tab),   file.path(OUT, "gam_classes_FC4.csv"),   row.names = FALSE)
write.csv(rnd(sim_tab),   file.path(OUT, "simulation_null_FC4.csv"), row.names = FALSE)
saveRDS(list(P = P, Zb = Zb, xy = xy, tt = tt, pids = pids[ok], B = B, G = G),
        file.path(OUT, "fc4_posteriors_located.rds"))
options(width = 200)
cat("\n== Moran's I (permutation p, ", NSIM, " permutations)\n", sep = ""); print(rnd(moran_tab), row.names = FALSE)
cat("\n== GAM tests\n"); print(rnd(gam_tab), row.names = FALSE)
cat("\n== Simulation null from the fitted LCM (main weights)\n"); print(rnd(sim_tab), row.names = FALSE)
sink()
