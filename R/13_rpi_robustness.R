# 13_rpi_robustness.R  -  Robustness checks behind the RPI statements in the report, case study and manuscript
# PURPOSE
#   A "no trend" result invites questions. This script answers them and writes the numbers quoted in the write-ups:
#     (1) the current state for 2020-2022 and for the whole record, pixel by pixel;
#     (2) how uncertain the ranch-mean trend is, and whether it depends on the first or last year;
#     (3) how many pixels stay significant after a false-discovery-rate correction;
#     (4) whether a change in rainfall could be hiding a change in RPI;
#     (5) what size of trend a 23-year record is able to detect;
#     (6) how strongly current RPI follows terrain;
#     (7) the trend in each water-pan catchment;
#     (8) where Amaka sits among the TTWCA ranches and the two Tsavo National Parks.
#
# INPUTS
#   Path.RPI, Path.Ranches, Path.TsavoEast, Path.TsavoWest
#   outputs/tables/cells_rpi.csv, rpi_zonal_annual.csv (04);  cells_terrain.csv (03);  climate_context_series.csv (05)
#   outputs/rasters/pan_catchments.shp (08)
#
# OUTPUTS (outputs/tables/)
#   rpi_current_state.csv         pixel distribution of mean RPI, 2020-2022 and 2000-2022
#   rpi_trend_uncertainty.csv     Theil-Sen slope with 95% interval and Mann-Kendall p, all years and leaving an end year out
#   rpi_pixel_significance.csv    pixels with p < Cfg.Degrade.P before and after Benjamini-Hochberg
#   rpi_rainfall_adjusted.csv     year effect on ranch-mean RPI with and without rainfall in the model
#   rpi_rainfall_correlation.csv  RPI against seasonal rainfall; rainfall trend and year-to-year variability
#   rpi_detectable_trend.csv      share of simulated series in which a trend of a given size is found
#   rpi_terrain_association.csv   Spearman correlation of current RPI with wetness, position, elevation and slope
#   rpi_catchment_trends.csv      current RPI and trend for each pan catchment
#   rpi_regional_context.csv      the TTWCA ranch polygons ranked by mean RPI
#   rpi_regional_parks.csv        pixel distribution of current RPI in Tsavo East and Tsavo West
#
# RUNTIME NOTES
#   * Under a minute. Run after 03, 04, 05 and 08. It changes no earlier output.
#   * The detectable-trend figures come from a simulation with a fixed seed and assume independent years. The real series
#     alternates high and low from year to year, so treat them as indicative.

if (!exists("Setup.Loaded")) source("R/00_setup.R")


# PHASE 1: Inputs
log_phase("PHASE 1: inputs")

Cells   <- get_analysis_grid()$cells
tab     <- function(f) readr::read_csv(file.path(Dir.Out.Tables, f), show_col_types = FALSE)
C.Rpi   <- tab("cells_rpi.csv")
C.Ter   <- tab("cells_terrain.csv")
Series  <- tab("rpi_zonal_annual.csv") |> dplyr::filter(variable == "rpi") |> dplyr::arrange(year)
Rain    <- tab("climate_context_series.csv") |> dplyr::filter(dataset == "CHIRPS", variable == "rainfall_mm")
In.Ids  <- Cells$cell_id[Cells$in_aoi]
P.Rpi   <- C.Rpi[match(In.Ids, C.Rpi$cell_id), ]            # one row per AOI pixel
P.Ter   <- C.Ter[match(In.Ids, C.Ter$cell_id), ]
rain_of <- function(season, years) { r <- Rain[Rain$season == season, ]; r$value[match(years, r$year)] }


# PHASE 2: Current state, pixel by pixel
# The same summary for the last three years ("RPI now") and for the whole record, so the two are never confused.
log_phase("PHASE 2: current state")

describe <- function(x, label) tibble::tibble(period = label, n_pixels = sum(is.finite(x)), mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
                                              p10 = quantile(x, 0.1, na.rm = TRUE), median = median(x, na.rm = TRUE), p90 = quantile(x, 0.9, na.rm = TRUE),
                                              min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE), n_below_050 = sum(x < 0.5, na.rm = TRUE))
State <- dplyr::bind_rows(describe(P.Rpi$rpi_now, paste(range(Cfg.RPI.Now.Years), collapse = "-")),
                          describe(P.Rpi$rpi_mean, paste(range(Series$year), collapse = "-")))
readr::write_csv(State, file.path(Dir.Out.Tables, "rpi_current_state.csv"))


# PHASE 3: How uncertain is the ranch-mean trend?
# The point estimate alone is misleading for a short, noisy series: report the interval, and repeat without each end year.
log_phase("PHASE 3: trend uncertainty")

trend_row <- function(values, years, label) {
  s <- trend::sens.slope(values); m <- trend::mk.test(values); span <- max(years) - min(years)
  tibble::tibble(series = label, n_years = length(values), sen_slope = unname(s$estimates), slope_lo95 = s$conf.int[1], slope_hi95 = s$conf.int[2],
                 change_over_record = unname(s$estimates) * span, change_lo95 = s$conf.int[1] * span, change_hi95 = s$conf.int[2] * span,
                 mk_tau = unname(m$estimates["tau"]), mk_p = m$p.value)
}
Y <- Series$year; V <- Series$mean
Uncert <- dplyr::bind_rows(trend_row(V, Y, "all years"), trend_row(V[-1], Y[-1], "without the first year"),
                           trend_row(V[-length(V)], Y[-length(Y)], "without the last year"))
Uncert$lag1_autocorrelation <- stats::acf(V, plot = FALSE)$acf[2]
readr::write_csv(Uncert, file.path(Dir.Out.Tables, "rpi_trend_uncertainty.csv"))


# PHASE 4: Pixel significance, with and without a false-discovery-rate correction
# 222 tests at p < 0.1 would be expected to "find" trends by chance; Benjamini-Hochberg asks which survive.
log_phase("PHASE 4: pixel significance")

p <- P.Rpi$rpi_sen_p; s <- P.Rpi$rpi_sen_slope
Pix <- tibble::tibble(n_pixels = length(p), p_threshold = Cfg.Degrade.P,
                      declining = sum(p < Cfg.Degrade.P & s < 0, na.rm = TRUE), increasing = sum(p < Cfg.Degrade.P & s > 0, na.rm = TRUE),
                      share_significant_pct = 100 * mean(p < Cfg.Degrade.P, na.rm = TRUE),
                      significant_after_bh = sum(stats::p.adjust(p, "BH") < Cfg.Degrade.P, na.rm = TRUE), smallest_p = min(p, na.rm = TRUE))
readr::write_csv(Pix, file.path(Dir.Out.Tables, "rpi_pixel_significance.csv"))


# PHASE 5: Could rainfall be hiding a trend?
# "Rainfall has no significant trend" does not settle this. The direct test is the RPI trend after allowing for rainfall.
log_phase("PHASE 5: rainfall")

model_row <- function(m, label) {
  co <- summary(m)$coefficients; ci <- stats::confint(m)["year", ]
  tibble::tibble(model = label, year_effect = co["year", 1], lo95 = ci[1], hi95 = ci[2], p_year = co["year", 4], r_squared = summary(m)$r.squared,
                 rain_effect_per_mm = if ("rain" %in% rownames(co)) co["rain", 1] else NA_real_, p_rain = if ("rain" %in% rownames(co)) co["rain", 4] else NA_real_)
}
D <- tibble::tibble(year = Y, rpi = V, annual = rain_of("ANNUAL", Y), short = rain_of("SR", Y))
Adj <- dplyr::bind_rows(model_row(stats::lm(rpi ~ year, D), "RPI ~ year"),
                        model_row(stats::lm(rpi ~ rain + year, dplyr::rename(D, rain = annual)), "RPI ~ annual rainfall + year"),
                        model_row(stats::lm(rpi ~ rain + year, dplyr::rename(D, rain = short)), "RPI ~ short-rains rainfall + year"))
Res.Mk <- trend::mk.test(stats::residuals(stats::lm(rpi ~ annual, D)))
Adj$mk_p_residuals_after_annual_rain <- Res.Mk$p.value
Adj$mk_tau_residuals_after_annual_rain <- unname(Res.Mk$estimates["tau"])
readr::write_csv(Adj, file.path(Dir.Out.Tables, "rpi_rainfall_adjusted.csv"))

Rain.Sum <- dplyr::bind_rows(lapply(c("ANNUAL", "LR", "SR", "DRY"), function(season) {
  x <- rain_of(season, Y); all <- Rain[Rain$season == season, ]
  t.rpi <- trend::sens.slope(x); t.all <- trend::sens.slope(all$value)
  tibble::tibble(season = season, pearson_with_rpi = cor(V, x), p_pearson = stats::cor.test(V, x)$p.value,
                 spearman_with_rpi = cor(V, x, method = "spearman"),
                 rain_mean_mm = mean(x), rain_cv_pct = 100 * sd(x) / mean(x),
                 rain_slope_rpi_years = unname(t.rpi$estimates), rain_slope_p_rpi_years = trend::mk.test(x)$p.value,
                 rain_slope_all_years = unname(t.all$estimates), rain_slope_p_all_years = trend::mk.test(all$value)$p.value,
                 all_years = paste(range(all$year), collapse = "-"))
}))
readr::write_csv(Rain.Sum, file.path(Dir.Out.Tables, "rpi_rainfall_correlation.csv"))


# PHASE 6: What size of trend can this record detect?
# Simulate series with a known trend and the real series' noise, and count how often Mann-Kendall (p < Cfg.Degrade.P) finds it.
log_phase("PHASE 6: detectable trend (simulation)")

set.seed(42)
Noise.Sd <- sd(stats::residuals(stats::lm(V ~ Y)))
Slopes   <- c(0.002, 0.004, 0.006, 0.008, 0.010, 0.015)
N.Sim    <- 3000
Power <- tibble::tibble(slope_per_year = Slopes, change_over_record = Slopes * (length(Y) - 1),
                        change_pct_of_mean = 100 * Slopes * (length(Y) - 1) / mean(V),
                        detected_pct = 100 * vapply(Slopes, function(b) mean(replicate(N.Sim,
                          trend::mk.test(b * (seq_along(Y) - 1) + stats::rnorm(length(Y), 0, Noise.Sd))$p.value < Cfg.Degrade.P)), numeric(1)),
                        noise_sd = Noise.Sd, n_years = length(Y), n_simulations = N.Sim)
readr::write_csv(Power, file.path(Dir.Out.Tables, "rpi_detectable_trend.csv"))


# PHASE 7: Terrain
# Rank correlations between current RPI and terrain, plus the highest tenth of pixels against the rest.
log_phase("PHASE 7: terrain association")

High <- P.Ter$elev_mean >= quantile(P.Ter$elev_mean, 0.9)
Xy   <- Cells[match(In.Ids, Cells$cell_id), c("x", "y")]
Terr <- dplyr::bind_rows(lapply(c("twi_mean", "tpi_mean", "elev_mean", "slope_mean"), function(v) {
  ct <- suppressWarnings(stats::cor.test(P.Rpi$rpi_now, P.Ter[[v]], method = "spearman"))
  tibble::tibble(terrain_variable = v, spearman_rho = unname(ct$estimate), p = ct$p.value)
}))
Terr$rpi_highest_tenth   <- mean(P.Rpi$rpi_now[High]); Terr$rpi_other_pixels <- mean(P.Rpi$rpi_now[!High])
Terr$highest_tenth_north_m <- mean(Xy$y[High]) - mean(Xy$y); Terr$highest_tenth_east_m <- mean(Xy$x[High]) - mean(Xy$x)
readr::write_csv(Terr, file.path(Dir.Out.Tables, "rpi_terrain_association.csv"))


# PHASE 8: Pan catchments
# Area-weighted annual RPI over each catchment polygon (08), then the same trend test as for the ranch.
log_phase("PHASE 8: pan catchment trends")

Rpi      <- terra::rast(Path.RPI)
Catch    <- sf::st_read(file.path(Dir.Out.Rasters, "pan_catchments.shp"), quiet = TRUE)
Years    <- layer_year(Rpi)
Now.Lyr  <- Years %in% Cfg.RPI.Now.Years
Catch.Tr <- dplyr::bind_rows(lapply(seq_len(nrow(Catch)), function(i) {
  ser <- unlist(exactextractr::exact_extract(Rpi, sf::st_transform(Catch[i, ], terra::crs(Rpi)), fun = "mean", progress = FALSE)[1, ])
  dplyr::bind_cols(tibble::tibble(pan_id = Catch$pan_id[i], rpi_now = mean(ser[Now.Lyr]), rpi_all_years = mean(ser)), trend_row(ser, Years, "catchment"))
}))
readr::write_csv(Catch.Tr, file.path(Dir.Out.Tables, "rpi_catchment_trends.csv"))


# PHASE 9: Regional context
# Amaka against the other polygons of the TTWCA ranch layer and against the pixels of the two Tsavo parks.
log_phase("PHASE 9: regional context")

Rpi.Now <- terra::mean(Rpi[[Now.Lyr]]); Rpi.All <- terra::mean(Rpi)
Ranches <- sf::st_transform(read_tsavo_layer(Path.Ranches), terra::crs(Rpi))
Name    <- toupper(trimws(Ranches[[Cfg.Amaka.Field]]))
Region  <- tibble::tibble(ranch = Name,
                          rpi_now = exactextractr::exact_extract(Rpi.Now, Ranches, fun = "mean", progress = FALSE),
                          rpi_all_years = exactextractr::exact_extract(Rpi.All, Ranches, fun = "mean", progress = FALSE))
Region$rank_now <- rank(-Region$rpi_now); Region$rank_all_years <- rank(-Region$rpi_all_years)
Region$is_amaka <- Region$ranch %in% Cfg.Amaka.Names
readr::write_csv(dplyr::arrange(Region, rank_now), file.path(Dir.Out.Tables, "rpi_regional_context.csv"))

Amaka.Now <- Region$rpi_now[Region$is_amaka][1]
Parks <- dplyr::bind_rows(lapply(c(`Tsavo East` = "Path.TsavoEast", `Tsavo West` = "Path.TsavoWest"), function(path) {
  park <- sf::st_union(sf::st_geometry(sf::st_read(get(path), quiet = TRUE)))
  park <- terra::vect(sf::st_transform(park, terra::crs(Rpi)))
  x <- terra::values(terra::mask(terra::crop(Rpi.Now, park), park))[, 1]; x <- x[is.finite(x)]
  tibble::tibble(n_pixels = length(x), mean = mean(x), p10 = quantile(x, 0.1), median = median(x), p90 = quantile(x, 0.9),
                 share_at_or_above_080_pct = 100 * mean(x >= 0.8), share_below_amaka_pct = 100 * mean(x < Amaka.Now), amaka_rpi_now = Amaka.Now)
}), .id = "park")
readr::write_csv(Parks, file.path(Dir.Out.Tables, "rpi_regional_parks.csv"))


# Summary for the console
message(sprintf("  current state: RPI now %.3f (sd %.3f), %d of %d pixels below 0.50", State$mean[1], State$sd[1], State$n_below_050[1], State$n_pixels[1]))
message(sprintf("  trend: %+.4f per year [%+.4f, %+.4f], p = %.2f", Uncert$sen_slope[1], Uncert$slope_lo95[1], Uncert$slope_hi95[1], Uncert$mk_p[1]))
message(sprintf("  pixels: %d declining, %d increasing, %d after BH", Pix$declining, Pix$increasing, Pix$significant_after_bh))
message(sprintf("  after annual rainfall: year effect %+.4f, p = %.2f", Adj$year_effect[2], Adj$p_year[2]))
message(sprintf("  detected: %s", paste(sprintf("%.3f/yr %.0f%%", Power$slope_per_year, Power$detected_pct), collapse = " | ")))
message(sprintf("  region: Amaka ranks %.0f of %d (now) and %.0f of %d (all years)", Region$rank_now[Region$is_amaka][1], nrow(Region),
                Region$rank_all_years[Region$is_amaka][1], nrow(Region)))
log_phase("DONE")
