# =============================================================================================
# spatial_maps_FC4.R
# Step 04: final maps of FC4 class membership, with uncertainty (follows steps 01-03).
#
#   * Map model (R1.3, R2): fractional multinomial logit (Mullahy 2015) of the 4 posterior class
#     probabilities on location, with a linear trend surface (east-west, north-south). The mapped
#     probabilities are expected class shares and sum to 1 by construction (no renormalisation).
#     A plane is used because the spatial GAMs of steps 01-02 select planes (edf ~ 2); quadratic terms
#     do not improve the fit. Robust (sandwich) covariance for the fractional response.
#     (ILR GAMs, used for the tests, are not used for the maps: back-transformed ILR means are geometric
#     means and, with posteriors near 0/1, collapse to the largest class.)
#   * Uncertainty (R1.2, R1.9, Gustavo): for every Krinsky-Robb draw of step 03 the map model is refitted
#     on that draw's posteriors and one coefficient vector is drawn from its sandwich covariance. The
#     spread over draws combines first-stage (LCM) and second-stage (map model) uncertainty.
#       - Class maps: colour = probability (point estimate); fading = standard deviation over draws.
#       - Dominant-class map: colour = dominant class; fading = share of draws that agree on it.
#       - SD maps (appendix).
#   * Extrapolation mask (R1.9, R2): cells farther than MASK_KM km from any respondent are grey.
#
# HOW TO RUN: folder "04_maps" contains this script and subfolder "data" with
#   fc4_posterior_draws.rds            from 03_uncertainty/results
#   OR_zipCodes_m/ (all shapefile parts, as in 01_classmemb/data)
#   1. Change the setwd() line below to the location of your "04_maps" folder.
#   2. Source the script (500 draws: a few minutes). Maps go to "04_maps/results".
# Outputs: map_classprob_FC4.png/.pdf, map_dominant_FC4.png/.pdf, map_classprob_sd_FC4.png,
#   map_grid_values_FC4.csv, map_model_coefficients_FC4.csv, log_spatial_maps_FC4.txt
# Packages: sf, MASS, ggplot2, tidyr
# =============================================================================================

setwd("C:/Users/mp1149/Documents/12-2020/Marine Project/Ecological Economics - chap3/ERE submission/Rejection_comm/Final results/04_maps")

suppressPackageStartupMessages({ library(sf); library(MASS); library(ggplot2); library(tidyr) })

DATA <- "data"; OUT <- "results"
MASK_KM <- as.numeric(Sys.getenv("MASK_KM", "50"))      # grey beyond this distance (0 = no mask)
CELL_KM <- 10                                            # grid cell size
NMAP    <- as.integer(Sys.getenv("MRS_NMAP", "500"))     # draws used (max = draws saved in step 03)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "log_spatial_maps_FC4.txt"), split = TRUE)
CLASS_NAMES <- c("C1 Pragmatists", "C2 Environmentalists", "C3 Status quo", "C4 Strong status quo (small)")
CLASS_COLS  <- c("#E69F00", "#009E73", "#0072B2", "#CC79A7")          # Okabe-Ito (colour-blind safe)
names(CLASS_COLS) <- CLASS_NAMES

# ---------------------------------------------------------------------------------------------
# 1. Inputs
# ---------------------------------------------------------------------------------------------
s3 <- readRDS(file.path(DATA, "fc4_posterior_draws.rds"))
P  <- s3$P; xy <- s3$xy; C <- ncol(P)                    # xy in km (EPSG 5070 / 1000)
R  <- min(NMAP, dim(s3$post_draws)[3])
cat("Respondents:", nrow(P), " classes:", C, " draws used:", R, "\n")

zip_m <- st_read(file.path(DATA, "OR_zipCodes_m/OR_zipCodes_m.shp"), quiet = TRUE) |>
  st_make_valid() |> st_transform(5070)
state <- st_union(zip_m)
grid  <- st_make_grid(state, cellsize = CELL_KM * 1000, what = "polygons") |> st_as_sf() |>
  st_intersection(state) |> suppressWarnings()
grid  <- grid[st_geometry_type(grid) %in% c("POLYGON", "MULTIPOLYGON"), ]
gc    <- st_coordinates(suppressWarnings(st_point_on_surface(grid))) / 1000
nd    <- data.frame(x = gc[, 1], y = gc[, 2])
dist_km <- apply(gc, 1, function(p) min(sqrt((xy[, 1] - p[1])^2 + (xy[, 2] - p[2])^2)))
far   <- if (MASK_KM > 0) dist_km > MASK_KM else rep(FALSE, nrow(gc))
cat("Grid cells:", nrow(gc), " masked (>", MASK_KM, "km from a respondent):", sum(far), "\n")

# ---------------------------------------------------------------------------------------------
# 2. Fractional multinomial logit on location (class 1 = reference), sandwich covariance
# ---------------------------------------------------------------------------------------------
ctr  <- colMeans(xy)
Zmat <- function(xy) cbind(1, east = (xy[, 1] - ctr[1]) / 100, north = (xy[, 2] - ctr[2]) / 100)  # per 100 km
Z    <- Zmat(xy); Zg <- Zmat(gc); q <- ncol(Z); n <- nrow(Z)
softmax <- function(E) { E <- E - apply(E, 1, max); exp(E) / rowSums(exp(E)) }
fml <- function(Pm) {
  nll <- function(b) { E <- Z %*% cbind(0, matrix(b, q)); -sum(Pm * (E - log(rowSums(exp(E))))) }
  gr  <- function(b) { Pi <- softmax(Z %*% cbind(0, matrix(b, q))); -as.vector(t(Z) %*% (Pm - Pi)[, -1]) }
  o   <- optim(rep(0, q * (C - 1)), nll, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12))
  Pi  <- softmax(Z %*% cbind(0, matrix(o$par, q)))
  H <- matrix(0, q * (C - 1), q * (C - 1)); S <- matrix(0, n, q * (C - 1))
  for (i in 1:n) {
    pi <- Pi[i, -1]
    H  <- H + kronecker(diag(pi, C - 1) - tcrossprod(pi), tcrossprod(Z[i, ]))
    S[i, ] <- kronecker(Pm[i, -1] - pi, Z[i, ])
  }
  Hi <- solve(H); list(b = o$par, V = Hi %*% crossprod(S) %*% Hi)
}
surface <- function(Pm, draw = FALSE) {                   # draw = TRUE: one draw from the sandwich covariance
  f <- fml(Pm); b <- if (draw) mvrnorm(1, f$b, f$V) else f$b
  softmax(Zg %*% cbind(0, matrix(b, q)))
}

f0 <- fml(P)
coef_tab <- data.frame(class = rep(CLASS_NAMES[-1], each = q), term = rep(c("intercept", "east", "north"), C - 1),
                       estimate = f0$b, robust_se = sqrt(diag(f0$V)))
coef_tab$z <- coef_tab$estimate / coef_tab$robust_se
cat("\nMap model (fractional multinomial logit, reference = C1 Pragmatists; east/north per 100 km):\n")
print(transform(coef_tab, estimate = round(estimate, 3), robust_se = round(robust_se, 3), z = round(z, 2)), row.names = FALSE)

pred0 <- surface(P)                                       # point estimate
set.seed(2031)
dom0  <- max.col(pred0)
sum_p <- matrix(0, nrow(nd), C); sum_p2 <- sum_p; agree <- numeric(nrow(nd))
t0 <- Sys.time()
for (r in 1:R) {
  pr <- surface(s3$post_draws[, , r], draw = TRUE)
  sum_p <- sum_p + pr; sum_p2 <- sum_p2 + pr^2
  agree <- agree + (max.col(pr) == dom0)
  if (r %% 50 == 0) cat("draw", r, "of", R, " elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
mean_p <- sum_p / R
sd_p   <- sqrt(pmax(sum_p2 / R - mean_p^2, 0))
agree  <- agree / R

cat("\nPoint-estimate surface: share of cells by dominant class (unmasked):\n")
print(round(table(factor(CLASS_NAMES[dom0[!far]], levels = CLASS_NAMES)) / sum(!far), 3))
cat("Agreement on dominant class over draws (unmasked cells): median", round(median(agree[!far]), 2),
    " share of cells with agreement >= .8:", round(mean(agree[!far] >= .8), 2), "\n")
cat("SD of mapped probabilities (unmasked cells), median by class:", round(apply(sd_p[!far, ], 2, median), 3), "\n")

# ---------------------------------------------------------------------------------------------
# 3. Maps
# ---------------------------------------------------------------------------------------------
outline <- geom_sf(data = zip_m, fill = NA, color = "grey55", linewidth = 0.08)
pts     <- geom_point(data = data.frame(x = xy[, 1] * 1000, y = xy[, 2] * 1000), aes(x, y),
                      inherit.aes = FALSE, size = 0.25, colour = "black", alpha = 0.5)
mask_l  <- if (any(far)) geom_sf(data = grid[far, ], fill = "grey85", color = NA) else NULL
cap     <- paste0(if (MASK_KM > 0) paste0("Grey: more than ", MASK_KM, " km from any respondent. ") else "",
                  "Dots: respondents' ZIP locations.")
SD_MAX  <- ceiling(quantile(sd_p[!far, ], .99) * 20) / 20     # fading scale: 0 to 99th percentile of SD

long <- function(M, name) {
  g <- grid; for (k in 1:C) g[[CLASS_NAMES[k]]] <- M[, k]
  g[!far, ] |> pivot_longer(all_of(CLASS_NAMES), names_to = "class", values_to = name)
}
cp <- long(pred0, "prob"); cp$sd <- long(sd_p, "sd")$sd
cp$class <- factor(cp$class, levels = CLASS_NAMES)
pal <- c("#FFF7BC", "#FEC44F", "#FE9929", "#EC7014", "#CC4C02", "#8C2D04")

# 3a. Class probabilities, faded by uncertainty
p1 <- ggplot() + mask_l + geom_sf(data = cp, aes(fill = prob, alpha = sd), color = NA) + outline + pts +
  scale_fill_gradientn(colours = pal, limits = c(0, 1), labels = scales::percent, name = "Probability") +
  scale_alpha_continuous(range = c(1, 0.2), limits = c(0, SD_MAX), oob = scales::squish,
                         name = "Uncertainty\n(SD over draws)") +
  guides(alpha = guide_legend(override.aes = list(fill = "#CC4C02"))) +
  facet_wrap(~ class, ncol = 2) + theme_void(base_size = 12) +
  theme(strip.text = element_text(face = "bold", margin = margin(b = 4)), legend.position = "right") +
  labs(caption = paste0(cap, "\nFaded: higher uncertainty (LCM + map model)."))
ggsave(file.path(OUT, "map_classprob_FC4.png"), p1, width = 10, height = 9, dpi = 300, bg = "white")
ggsave(file.path(OUT, "map_classprob_FC4.pdf"), p1, width = 10, height = 9, bg = "white")

# 3b. Dominant class, faded by agreement over draws
dm <- cbind(grid, class = factor(CLASS_NAMES[dom0], levels = CLASS_NAMES), agree = agree)[!far, ]
p2 <- ggplot() + mask_l + geom_sf(data = dm, aes(fill = class, alpha = agree), color = NA) + outline + pts +
  scale_fill_manual(values = CLASS_COLS, name = "Dominant class", drop = FALSE) +
  scale_alpha_continuous(range = c(0.15, 1), limits = c(1 / C, 1), oob = scales::squish,
                         labels = scales::percent, name = "Draws agreeing\non dominant class") +
  guides(alpha = guide_legend(override.aes = list(fill = "grey25"))) +
  theme_void(base_size = 12) + labs(caption = paste0(cap, "\nFaded: dominant class less certain."))
ggsave(file.path(OUT, "map_dominant_FC4.png"), p2, width = 8, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(OUT, "map_dominant_FC4.pdf"), p2, width = 8, height = 6.5, bg = "white")

# 3c. Uncertainty itself (appendix)
p3 <- ggplot() + mask_l + geom_sf(data = cp, aes(fill = sd), color = NA) + outline + pts +
  scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, SD_MAX), oob = scales::squish,
                       name = "SD of\nprobability") +
  facet_wrap(~ class, ncol = 2) + theme_void(base_size = 12) +
  theme(strip.text = element_text(face = "bold", margin = margin(b = 4))) + labs(caption = cap)
ggsave(file.path(OUT, "map_classprob_sd_FC4.png"), p3, width = 10, height = 9, dpi = 300, bg = "white")

# ---------------------------------------------------------------------------------------------
# 4. Save grid values
# ---------------------------------------------------------------------------------------------
gv <- data.frame(x_km = round(gc[, 1], 2), y_km = round(gc[, 2], 2), dist_nearest_km = round(dist_km, 1),
                 masked = far, round(pred0, 4), round(sd_p, 4),
                 dominant = CLASS_NAMES[dom0], agreement = round(agree, 3))
names(gv)[5:(4 + 2 * C)] <- c(paste0("prob_C", 1:C), paste0("sd_C", 1:C))
write.csv(gv, file.path(OUT, "map_grid_values_FC4.csv"), row.names = FALSE)
write.csv(coef_tab, file.path(OUT, "map_model_coefficients_FC4.csv"), row.names = FALSE)
cat("\nMaps written to", OUT, "\n")
sink()
