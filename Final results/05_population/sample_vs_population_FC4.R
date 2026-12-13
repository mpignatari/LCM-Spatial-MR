# =============================================================================================
# sample_vs_population_FC4.R
# Step 05: where respondents live compared with where Oregon's population lives (R1.7).
#
#   * Map A: population density by ZIP code, with respondents' ZIP locations.
#   * Map B: respondents per 10,000 residents by ZIP code (ZIPs with at least one respondent).
#   * Numbers: share of the sample vs share of the population by distance band to the coast
#     (straight-line distance from the ZIP to the Pacific shoreline, approximated by the western
#     boundary of the ZIP polygons), Spearman correlation of respondents and population by ZIP,
#     and a chi-square goodness-of-fit test of the sample's distance distribution.
#
# HOW TO RUN: folder "05_population" contains this script and subfolder "data" with
#   fc4_posteriors_located.rds         from 01_classmemb/results (defines the 366 respondents)
#   ols_travel2_covlcm.csv             respondent ZIP codes (as in 01_classmemb/data)
#   OR_zipCodes_m/ (all shapefile parts; field POPULATION = residents per ZIP)
#   1. Change the setwd() line below. 2. Source the script. Results go to "05_population/results".
# Outputs: map_sample_vs_population_FC4.png/.pdf, sample_vs_population_FC4.csv, log
# Packages: sf, ggplot2, patchwork, stringr
# =============================================================================================

setwd("C:/Users/mp1149/Documents/12-2020/Marine Project/Ecological Economics - chap3/ERE submission/Rejection_comm/Final results/05_population")

suppressPackageStartupMessages({ library(sf); library(ggplot2); library(patchwork); library(stringr) })
DATA <- "data"; OUT <- "results"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "log_sample_vs_population_FC4.txt"), split = TRUE)

# ---------------------------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------------------------
std_zip <- function(z) str_pad(substr(str_extract(as.character(z), "\\d{5}"), 1, 5), 5, pad = "0")
zip_m <- st_read(file.path(DATA, "OR_zipCodes_m/OR_zipCodes_m.shp"), quiet = TRUE) |>
  st_make_valid() |> st_transform(5070)
zip_m$Zip5 <- std_zip(zip_m$ZIP_CODE)
zip_m$POPULATION[is.na(zip_m$POPULATION)] <- 0
zip_m <- zip_m[!duplicated(zip_m$Zip5), ]

s1 <- readRDS(file.path(DATA, "fc4_posteriors_located.rds"))
people <- read.csv(file.path(DATA, "ols_travel2_covlcm.csv"))
people <- people[!duplicated(people$pid), ]
samp_zip <- std_zip(people$Zip[match(s1$pids, people$pid)])
zip_m$n_resp <- as.vector(table(factor(samp_zip, levels = zip_m$Zip5)))
cat("Respondents:", length(samp_zip), " in shapefile ZIPs:", sum(zip_m$n_resp),
    " ZIPs with respondents:", sum(zip_m$n_resp > 0), "of", nrow(zip_m), "\n")
cat("Oregon population in shapefile:", format(sum(zip_m$POPULATION), big.mark = ","), "\n")

# ---------------------------------------------------------------------------------------------
# 2. Distance to the coast: from each ZIP's representative point to the Pacific shoreline
#    (westernmost points of the state outline by latitude).
# ---------------------------------------------------------------------------------------------
state   <- st_union(zip_m)
outline <- st_cast(st_boundary(st_transform(state, 4326)), "MULTILINESTRING") |> st_cast("LINESTRING")
pts_ol  <- do.call(rbind, lapply(outline, function(l) st_coordinates(l)[, 1:2]))   # lon / lat
# shoreline = for each 0.02 degrees of latitude, the westernmost point of the state outline,
# keeping only points west of 123.7 W (the Pacific side)
yb    <- cut(pts_ol[, 2], seq(41.9, 46.4, by = 0.02))
shore <- do.call(rbind, lapply(split(as.data.frame(pts_ol), yb), function(p) if (nrow(p)) p[which.min(p$X), ]))
shore <- shore[shore$X < -123.7, ]
shore_line <- st_transform(st_sfc(st_linestring(as.matrix(shore[order(shore$Y), c("X", "Y")])), crs = 4326), 5070)
zp <- suppressWarnings(st_point_on_surface(zip_m))
zip_m$coast_km <- as.numeric(st_distance(zp, shore_line)) / 1000

bands <- c(0, 25, 50, 100, 200, Inf)
lab   <- c("0-25 km", "25-50 km", "50-100 km", "100-200 km", "> 200 km")
zip_m$band <- cut(zip_m$coast_km, bands, labels = lab, right = FALSE)
tab <- data.frame(distance_to_coast = lab,
                  population = tapply(zip_m$POPULATION, zip_m$band, sum),
                  respondents = tapply(zip_m$n_resp, zip_m$band, sum))
tab$pop_share  <- tab$population / sum(tab$population)
tab$samp_share <- tab$respondents / sum(tab$respondents)
tab$ratio      <- tab$samp_share / tab$pop_share
chi <- suppressWarnings(chisq.test(tab$respondents, p = tab$pop_share))
sp  <- suppressWarnings(cor.test(zip_m$n_resp, zip_m$POPULATION, method = "spearman"))
cat("\nSample vs population by distance to the coast:\n")
print(transform(tab, pop_share = round(pop_share, 3), samp_share = round(samp_share, 3), ratio = round(ratio, 2)),
      row.names = FALSE)
cat("\nChi-square goodness of fit (sample distribution = population distribution): X2 =",
    round(chi$statistic, 2), " df =", chi$parameter, " p =", signif(chi$p.value, 3), "\n")
cat("Spearman correlation, respondents vs population across ZIPs: rho =", round(sp$estimate, 3),
    " p =", signif(sp$p.value, 3), "\n")
cat("Mean distance to coast: population-weighted", round(weighted.mean(zip_m$coast_km, zip_m$POPULATION), 1),
    "km; sample", round(weighted.mean(zip_m$coast_km, zip_m$n_resp), 1), "km\n")

# ---------------------------------------------------------------------------------------------
# 3. Maps
# ---------------------------------------------------------------------------------------------
zip_m$density <- zip_m$POPULATION / pmax(as.numeric(st_area(zip_m)) / 1e6, 1e-6)      # per km2
zip_m$rate    <- ifelse(zip_m$n_resp > 0 & zip_m$POPULATION > 0, 1e4 * zip_m$n_resp / zip_m$POPULATION, NA)
rp <- st_jitter(zp[rep(seq_len(nrow(zp)), zip_m$n_resp), ], amount = 3000)
base <- theme_void(base_size = 12) + theme(plot.title = element_text(face = "bold", hjust = 0.5))

pA <- ggplot() +
  geom_sf(data = zip_m, aes(fill = density + 0.1), color = "grey70", linewidth = 0.05) +
  geom_sf(data = rp, size = 0.5, colour = "black", alpha = 0.6) +
  geom_sf(data = shore_line, colour = "#0072B2", linewidth = 0.6) +
  scale_fill_viridis_c(option = "mako", direction = -1, trans = "log10",
                       breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1,000"),
                       name = "Residents\nper km2") +
  labs(title = "A. Population density and respondents") + base
pB <- ggplot() +
  geom_sf(data = zip_m, fill = "grey95", color = "grey80", linewidth = 0.05) +
  geom_sf(data = zip_m[!is.na(zip_m$rate), ], aes(fill = rate), color = "grey60", linewidth = 0.05) +
  scale_fill_viridis_c(option = "rocket", direction = -1, trans = "log10",
                       breaks = c(1, 10, 100), labels = c("1", "10", "100"),
                       name = "Respondents per\n10,000 residents") +
  labs(title = "B. Sampling rate by ZIP code") + base
p <- (pA | pB) + plot_annotation(caption = paste0(
  "Dots: respondents (jittered within ZIP). Blue line: Pacific shoreline used for distance to the coast. ",
  "Grey (B): ZIPs without respondents."))
ggsave(file.path(OUT, "map_sample_vs_population_FC4.png"), p, width = 13, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(OUT, "map_sample_vs_population_FC4.pdf"), p, width = 13, height = 5.5, bg = "white")

write.csv(tab, file.path(OUT, "sample_vs_population_FC4.csv"), row.names = FALSE)
sink()
