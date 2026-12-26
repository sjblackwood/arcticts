# =============================================================================
# Additional analyses
#
#   - Table S1  station locations, depths, years and dates sampled
#   - Table S2  observed, imputed and missing values
#   - Table S3  cluster algorithm, size and membership (AR and DTW), with
#               cluster-wise Jaccard stability under leave-one-year-out resampling
#   - Table S4  station-level linear trends (with residual autocorrelation summary)
#   - Table S5  cluster stability (leave-one-year-out; DTW warping window width)
#   - Table 1   pooled trends with stations nested in DBO regions, AR clusters,
#               or DTW clusters (slope, 95% CI, p, MDT, simulated power)
#   - Values quoted in the text (sediment chl a by year, temperature by region
#     and year, biomass station means)
#   - Figures 2 and 3 (redrawn), Figures A1 and A2 (DBSCAN, same layout),
#     Figure S1 (dendrograms), Figure S2 (DTW window illustration), Figure S3
#     (correlation matrix), Figure S4 (fitted trends at the highest-power stations)
#
# Data preparation and imputation reproduce arcticts.qmd.
#
# Outputs are written to output/revision/ (override with the OUTDIR environment
# variable).
# =============================================================================

rm(list = ls())
t_start <- Sys.time()

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(imputeTS)
  library(fpc)
  library(cluster)
  library(zoo)
  library(dtw)
  library(lme4)
  library(lmerTest)
  library(simr)
  library(pwr)
  library(mclust)   # adjustedRandIndex
  library(lmtest)   # dwtest
  library(sf)
  library(rnaturalearth)
})
theme_set(theme_light())

source("code/fun_clucomp.R")

outdir <- Sys.getenv("OUTDIR", "output/revision")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Number of simulations for the simr power analyses
NSIM <- as.integer(Sys.getenv("NSIM", 1000))
set.seed(6374)

alpha <- 0.05
n_thr <- 5
summer <- 6:8
cl_methods <- c("complete", "PAM", "single", "ward.D2")
cl_criteria <- c("avg.silwidth", "ch", "wb.ratio")
var_order <- c("Temp", "Salinity", "SedChla", "BiomGC", "PhiGTE5")
pal_cl <- c("1" = "#e41a1c", "2" = "#377eb8", "3" = "#4daf4a",
            "4" = "#984ea3", "5" = "#ff7f00", "0" = "#000000")
var_labels <- c(Temp = "Temperature (°C)", Salinity = "Salinity",
                SedChla = "Sediment chl a (mg/m²)",
                BiomGC = "Biomass (g C/m²)", PhiGTE5 = "Silt & clay (%)")

# -----------------------------------------------------------------------------
# 1. Data preparation (as in arcticts.qmd)
# -----------------------------------------------------------------------------

D0 <- read_xlsx("dataraw/BenthicTimeSeries_UniqueID_0-5nm_DBO_063023_v3.xlsx",
                sheet = 3) %>%
  dplyr::select(-DataYear) %>%
  dplyr::rename(Date = DataDate) %>%
  dplyr::mutate(Date = as.Date(Date, '%Y%m%d'),
                Year = as.integer(format(Date, "%Y")),
                Month = as.integer(format(Date, '%m')),
                StationName_Standard = gsub(' ', '', StationName_Standard),
                DBOnme = gsub(' ', '', DBOnme))

D <- D0 %>%
  dplyr::filter(Month %in% summer) %>%
  dplyr::filter(Year %in% 2010:2019) %>%
  dplyr::filter(!grepl('DBO4', DBOnme) & !grepl('DBO5', DBOnme))

d <- D %>%
  group_by(DBOnme, Year) %>%
  summarise(Temp = mean(Temp, na.rm = TRUE),
            Salinity = mean(Salinity, na.rm = TRUE),
            SedChla = mean(sedchla, na.rm = TRUE),
            BiomGC = mean(BiomGC, na.rm = TRUE),
            PhiGTE5 = mean(phigte5, na.rm = TRUE), .groups = "drop") %>%
  mutate_all(~ replace(., is.nan(.), NA))
vars2study <- names(d)[-c(1:2)]

N_station <- d %>% dplyr::group_by(DBOnme) %>% dplyr::summarise(n = n())
stations2keep <- N_station %>% dplyr::filter(n >= n_thr) %>% dplyr::pull(DBOnme)
d <- d %>% dplyr::filter(DBOnme %in% stations2keep)

d_wide <- lapply(vars2study, function(x)
  d %>%
    dplyr::select(all_of(c("DBOnme", "Year", x))) %>%
    pivot_wider(names_from = DBOnme, values_from = all_of(x)))
names(d_wide) <- vars2study

# Imputation (verbatim from arcticts.qmd)
d_wide_impute <- lapply(d_wide, function(X)
  cbind(X[,1],
        apply(X[, apply(X, 2, function(y) all(is.na(y[2])) & all(!is.na(y[c(1, 3:10)])))], 2, function(x)
          na_kalman(x, model = "StructTS", smooth = TRUE, type = "trend")),
        X[, -1][, apply(X[, -1], 2, function(y) !all(is.na(y[2])) | any(is.na(y[c(1, 3:10)])))]) %>%
    as_tibble %>%
    select(1, sort(names(X)[-1]))
) %>%
  lapply(function(X)
    cbind(X[,1],
          rbind(rep(NA, sum(apply(X, 2, function(y) all(is.na(y[c(1, 3:4)])) & all(!is.na(y[c(2, 5:10)]))))),
                apply(X[2:10, apply(X, 2, function(y) all(is.na(y[c(1, 3:4)])) & all(!is.na(y[c(2, 5:10)])))], 2, function(x)
                  na_kalman(x, model = "StructTS", smooth = TRUE, type = "trend"))),
          X[, -1][, apply(X[, -1], 2, function(y) any(!is.na(y[c(1, 3:4)])) | any(is.na(y[c(2, 5:10)])))]) %>%
      as_tibble %>%
      select(1, sort(names(X)[-1])))

COORD <- D %>%
  dplyr::filter(DBOnme %in% stations2keep) %>%
  dplyr::group_by(DBOnme) %>%
  dplyr::summarise(Latitude = mean(Latitude, na.rm = TRUE),
                   Longitude = mean(Longitude, na.rm = TRUE)) %>%
  mutate(Region = substr(DBOnme, 1, 4),
         Label = sub("^DBO", "", DBOnme))

# Long format of the imputed data used in all trend models
dl <- bind_rows(lapply(vars2study, function(v)
  d_wide_impute[[v]] %>%
    pivot_longer(-Year, names_to = "Station", values_to = "Value") %>%
    filter(!is.na(Value)) %>%
    mutate(Variable = v))) %>%
  mutate(Region = substr(Station, 1, 4))

# -----------------------------------------------------------------------------
# 2. Table S1 (stations) and Table S2 (missing and imputed values)
# -----------------------------------------------------------------------------

# Collapse a set of years into ranges, e.g. c(2010, 2012:2019) -> "2010, 2012-2019"
year_ranges <- function(y) {
  y <- sort(unique(y))
  runs <- split(y, cumsum(c(1, diff(y) != 1)))
  paste(sapply(runs, function(r) if (length(r) == 1) r else paste0(min(r), "-", max(r))),
        collapse = ", ")
}
# Range of numeric values as "min-max" (a single value if min == max)
value_range <- function(x, digits = 0) {
  x <- round(range(x, na.rm = TRUE), digits)
  if (x[1] == x[2]) as.character(x[1]) else paste0(x[1], "-", x[2])
}

tableS1 <- D %>%
  filter(DBOnme %in% stations2keep) %>%
  group_by(DBOnme) %>%
  summarise(Latitude = round(mean(Latitude, na.rm = TRUE), 3),
            Longitude = round(mean(Longitude, na.rm = TRUE), 3),
            Depth_m = value_range(Depth),
            Years_sampled = year_ranges(Year),
            Date_range = paste(format(min(as.Date(paste0("2001", format(Date, "-%m-%d")))), "%d %b"),
                               format(max(as.Date(paste0("2001", format(Date, "-%m-%d")))), "%d %b"),
                               sep = " - "),
            .groups = "drop") %>%
  arrange(DBOnme) %>%
  dplyr::rename(`Station Name` = DBOnme, `Depth (m)` = Depth_m,
                `Years Sampled` = Years_sampled, `Date Range` = Date_range)
write.csv(tableS1, file.path(outdir, "TableS1_stations.csv"), row.names = FALSE, fileEncoding = "UTF-8")

miss <- bind_rows(lapply(vars2study, function(v) {
  a <- d_wide[[v]]; b <- d_wide_impute[[v]]
  # d_wide may lack rows for years in which a station was not visited at all
  a <- tibble(Year = 2010:2019) %>% left_join(a, by = "Year")
  bind_rows(lapply(stations2keep, function(s) {
    tibble(Variable = v, Station = s, Year = 2010:2019,
           observed = !is.na(a[[s]]), final = !is.na(b[[s]]))
  }))
})) %>%
  mutate(Status = case_when(observed ~ "observed",
                            !observed & final ~ "imputed",
                            TRUE ~ "missing (not imputed; series start)"))
tableS2 <- miss %>%
  group_by(Variable) %>%
  summarise(`Values (Total)` = sum(final), `Values (Observed)` = sum(observed),
            `Values (Imputed)` = sum(Status == "imputed"),
            `Values (Missing)` = sum(Status != "observed" & Status != "imputed"),
            `Years Imputed` = paste(sort(unique(Year[Status == "imputed"])), collapse = ", "),
            `Stations Imputed` = paste(sort(unique(Station[Status == "imputed"])), collapse = ", "),
            .groups = "drop") %>%
  arrange(factor(Variable, levels = var_order))
write.csv(tableS2, file.path(outdir, "TableS2_missing_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# -----------------------------------------------------------------------------
# 3. Distances and clustering functions
# -----------------------------------------------------------------------------

# Mean-centered series as named numeric vectors (names = positions on the year grid)
get_series <- function(X, drop_year = NULL) {
  if (!is.null(drop_year)) X <- X[X$Year != drop_year, ]
  pos <- seq_len(nrow(X))
  st <- names(X)[-1]
  out <- lapply(st, function(s) {
    x <- X[[s]]; keep <- !is.na(x); x <- x[keep]
    x <- x - mean(x)
    setNames(as.numeric(x), pos[keep])
  })
  names(out) <- st
  out
}

# DTW for one pair, with a Sakoe-Chiba-type window of w years defined on the
# common year grid. With open.begin = TRUE, dtw() prepends a dummy element to
# the query, hence the (iw - 1). This reproduces sakoeChibaWindowSB() in
# arcticts.qmd for the series lengths in the data and generalizes it to any w.
dtw_pair <- function(q, r, w) {
  off <- as.integer(names(q)[1]) - as.integer(names(r)[1])
  wf <- function(iw, jw, ...) abs((iw - 1 + off) - jw) <= w
  tryCatch(
    dtw::dtw(as.numeric(q), as.numeric(r), step.pattern = asymmetric,
             window.type = wf, open.end = TRUE, open.begin = TRUE)$normalizedDistance,
    error = function(e) NA_real_)
}

dtw_matrix <- function(S, w = 2) {
  n <- length(S); M <- matrix(0, n, n, dimnames = list(names(S), names(S)))
  for (i in 1:(n - 1)) for (j in (i + 1):n) {
    q <- S[[i]]; r <- S[[j]]
    if (length(q) > length(r)) { tmp <- r; r <- q; q <- tmp }
    M[i, j] <- if (length(q) == length(r)) {
      mean(c(dtw_pair(q, r, w), dtw_pair(r, q, w)))
    } else dtw_pair(q, r, w)
  }
  M[lower.tri(M)] <- t(M)[lower.tri(M)]
  as.dist(M)
}

# AR(3) coefficients of each mean-centered series (as in arcticts.qmd)
ar_features <- function(X, order = 3, drop_year = NULL) {
  if (!is.null(drop_year)) X[X$Year == drop_year, -1] <- NA  # keep time spacing
  sapply(X[, -1], function(x) {
    x <- x - mean(x, na.rm = TRUE)
    stats::arima(x, order = c(order, 0, 0), method = "ML", include.mean = FALSE)$coef
  })
}

clust_fixed <- function(dm, method, k) {
  if (method == "PAM") cluster::pam(dm, k = k, diss = TRUE)$clustering
  else cutree(hclust(dm, method = method), k = k)
}
# Algorithm and K with the smallest mean rank across the three validity indices
clust_select <- function(dm) {
  cc <- clucomp(dm, k = 2:5, methods = cl_methods, criteria = cl_criteria, plot = FALSE)
  list(method = cc$opt_method, k = cc$opt_k, labels = clust_fixed(dm, cc$opt_method, cc$opt_k))
}

# Cluster-wise Jaccard similarity (Hennig 2007): for each original cluster, the
# best-matching cluster in a perturbed partition
jaccard_cl <- function(orig, new) {
  new <- new[names(orig)]
  sapply(sort(unique(orig)), function(cc) {
    A <- names(orig)[orig == cc]
    max(sapply(unique(new), function(dd) {
      B <- names(new)[new == dd]
      length(intersect(A, B)) / length(union(A, B))
    }))
  })
}
ari <- function(a, b) mclust::adjustedRandIndex(a[names(a)], b[names(a)])

# -----------------------------------------------------------------------------
# 4. Baseline clusterings and cluster membership (written as Table S3 in section 6)
# -----------------------------------------------------------------------------

AR_dm <- lapply(d_wide_impute, function(X) stats::dist(t(ar_features(X))))
DTW_dm <- lapply(d_wide_impute, function(X) dtw_matrix(get_series(X), w = 2))

base <- list(AR = lapply(AR_dm, clust_select),
             DTW = lapply(DTW_dm, clust_select))

membership <- bind_rows(lapply(c("AR", "DTW"), function(m) bind_rows(lapply(vars2study, function(v)
  tibble(Approach = m, Variable = v, Station = names(base[[m]][[v]]$labels),
         Cluster = as.integer(base[[m]][[v]]$labels),
         Method = base[[m]][[v]]$method, K = base[[m]][[v]]$k)))))

tableS3 <- membership %>%
  group_by(Approach, Variable, Method, K, Cluster) %>%
  summarise(n = n(),
            Stations = paste(sub("^DBO", "", Station), collapse = ", "),
            Regions = paste(names(table(substr(Station, 1, 4))), table(substr(Station, 1, 4)),
                            sep = ":", collapse = " "),
            .groups = "drop")

# -----------------------------------------------------------------------------
# 5. Values quoted in the text
# -----------------------------------------------------------------------------

# Sediment chl a by year (the 2010 low and 2011 increase)
chla_by_year <- d_wide[["SedChla"]] %>%
  pivot_longer(-Year, names_to = "Station", values_to = "SedChla") %>%
  filter(!is.na(SedChla)) %>%
  group_by(Year) %>%
  summarise(mean = mean(SedChla), median = median(SedChla),
            min = min(SedChla), max = max(SedChla), n = n())
write.csv(chla_by_year, file.path(outdir, "SedChla_by_year.csv"), row.names = FALSE)

# Mean bottom water temperature by DBO region and year (2012 and 2018 anomalies)
temp_by_region_year <- dl %>% filter(Variable == "Temp") %>%
  group_by(Region, Year) %>% summarise(mean = mean(Value), .groups = "drop") %>%
  pivot_wider(names_from = Region, values_from = mean)
write.csv(temp_by_region_year, file.path(outdir, "Temp_by_region_year.csv"), row.names = FALSE)

# Biomass station means and SDs (DBO3.8 vs. other stations)
biomass_by_station <- dl %>% filter(Variable == "BiomGC") %>%
  group_by(Station) %>% summarise(mean = mean(Value), sd = sd(Value), .groups = "drop") %>%
  arrange(desc(mean))
write.csv(biomass_by_station, file.path(outdir, "BiomGC_by_station.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Cluster stability (Table S5): leave-one-year-out and DTW window width
# -----------------------------------------------------------------------------
# The algorithm and K are fixed at the baseline values; each perturbed partition
# is compared with the baseline using the adjusted Rand index (ARI) and the
# cluster-wise Jaccard similarity.

years <- 2010:2019
windows <- c(0, 1, 3, 4, 5)   # baseline window is 2 years
stab <- list(); jac <- list()

for (v in vars2study) {
  X <- d_wide_impute[[v]]
  bAR <- base$AR[[v]]; bDTW <- base$DTW[[v]]

  # (a) leave-one-year-out
  for (y in years) {
    lAR <- clust_fixed(stats::dist(t(ar_features(X, drop_year = y))), bAR$method, bAR$k)
    lDTW <- clust_fixed(dtw_matrix(get_series(X, drop_year = y), w = 2), bDTW$method, bDTW$k)
    stab[[length(stab) + 1]] <- tibble(Variable = v, Approach = c("AR", "DTW"),
                                       Setting = "Leave one year out", Value = y,
                                       ARI = c(ari(bAR$labels, lAR), ari(bDTW$labels, lDTW)))
    jac[[length(jac) + 1]] <- bind_rows(
      tibble(Variable = v, Approach = "AR", Cluster = sort(unique(bAR$labels)), Year = y, J = jaccard_cl(bAR$labels, lAR)),
      tibble(Variable = v, Approach = "DTW", Cluster = sort(unique(bDTW$labels)), Year = y, J = jaccard_cl(bDTW$labels, lDTW)))
  }

  # (b) DTW warping window width
  for (w in windows) {
    dm <- dtw_matrix(get_series(X), w = w)
    stab[[length(stab) + 1]] <- tibble(Variable = v, Approach = "DTW", Setting = "DTW window", Value = w,
                                       ARI = ari(bDTW$labels, clust_fixed(dm, bDTW$method, bDTW$k)))
  }
}
stab <- bind_rows(stab) %>% mutate(ARI = round(ARI, 2))
jac <- bind_rows(jac)

loyo_summary <- stab %>% filter(Setting == "Leave one year out") %>%
  group_by(Variable, Approach) %>%
  summarise(ARI_median = median(ARI), ARI_min = min(ARI),
            year_min = paste(Value[ARI == min(ARI)], collapse = ", "), .groups = "drop")

# Cluster-wise Jaccard under leave-one-year-out (cited for individual clusters)
jac_summary <- jac %>% group_by(Approach, Variable, Cluster) %>%
  summarise(Jaccard_mean = round(mean(J), 2), Jaccard_min = round(min(J), 2),
            dissolved_in = paste(Year[J < 0.5], collapse = ", "), .groups = "drop") %>%
  left_join(tableS3 %>% select(Approach, Variable, Cluster, n, Stations),
            by = c("Approach", "Variable", "Cluster"))
write.csv(jac_summary, file.path(outdir, "LOYO_Jaccard_by_cluster.csv"), row.names = FALSE)

# Table S3: cluster membership with cluster-wise Jaccard stability. A cluster is
# "dissolved" in a leave-one-year-out data set when its Jaccard similarity is
# below 0.5 (Hennig, 2007).
tableS3_out <- tableS3 %>%
  left_join(jac_summary %>% select(Approach, Variable, Cluster, Jaccard_mean, Jaccard_min, dissolved_in),
            by = c("Approach", "Variable", "Cluster")) %>%
  arrange(Approach, factor(Variable, levels = var_order), Cluster) %>%
  transmute(Distance = Approach, Variable, Algorithm = Method, K, Cluster, n, Stations,
            `Stations per region` = gsub(" DBO", ", DBO", gsub(":", ": ", Regions)),
            `Jaccard (mean)` = sprintf("%.2f", Jaccard_mean),
            `Jaccard (min)` = sprintf("%.2f", Jaccard_min),
            `Dissolved when omitted` = case_when(
              dissolved_in == "" ~ "–",
              lengths(strsplit(dissolved_in, ", ")) == length(unique(jac$Year)) ~ "2010–2019 (all)",
              TRUE ~ dissolved_in))
write.csv(tableS3_out, file.path(outdir, "TableS3_cluster_summary.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

win_wide <- stab %>% filter(Setting == "DTW window") %>%
  mutate(Value = paste0("ARI, DTW window ", Value, " yr")) %>%
  select(Variable, Approach, Value, ARI) %>%
  pivot_wider(names_from = Value, values_from = ARI)
tableS5 <- loyo_summary %>%
  left_join(tableS3 %>% distinct(Approach, Variable, Method, K), by = c("Approach", "Variable")) %>%
  left_join(win_wide, by = c("Variable", "Approach")) %>%
  arrange(factor(Variable, levels = var_order), Approach) %>%
  transmute(Variable, Approach, Algorithm = Method, K,
            `LOYO ARI (median)` = round(ARI_median, 2), `LOYO ARI (min)` = round(ARI_min, 2),
            `Year omitted at min` = year_min,
            across(starts_with("ARI, DTW window")))
write.csv(tableS5, file.path(outdir, "TableS5_cluster_stability.csv"), row.names = FALSE,
          na = "", fileEncoding = "UTF-8")

# -----------------------------------------------------------------------------
# 7. Station-level trends (Table S4)
# -----------------------------------------------------------------------------

station_trends <- dl %>%
  group_by(Variable, Station) %>%
  group_modify(function(x, ...) {
    f <- lm(Value ~ Year, data = x)
    s <- summary(f)
    ci <- confint(f)["Year", ]
    r <- residuals(f)
    tibble(n = nrow(x), slope = coef(f)[2], lwr = ci[1], upr = ci[2],
           p = s$coefficients["Year", 4], R2 = s$r.squared,
           acf1 = acf(r, plot = FALSE, lag.max = 1)$acf[2],
           DW_p = lmtest::dwtest(f, alternative = "two.sided")$p.value,
           power = pwr.r.test(n = nrow(x), r = cor(x$Year, x$Value))$power)
  }) %>%
  # Benjamini-Hochberg adjustment within each variable (17 stations per variable)
  group_by(Variable) %>%
  mutate(p_BH = p.adjust(p, method = "BH")) %>%
  ungroup()

tableS4 <- station_trends %>%
  select(Variable, Station, n, slope, lwr, upr, p, R2, power, p_BH) %>%
  arrange(factor(Variable, levels = var_order), Station) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  rename(Slope = slope, `Lower CI Bound` = lwr, `Upper CI Bound` = upr, `p-Value` = p,
         Power = power, `Corrected p-Value` = p_BH)
write.csv(tableS4, file.path(outdir, "TableS4_station_trends.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

# Summary by variable (counts of significant trends, R^2, residual
# autocorrelation: lag-1 ACF beyond +/- 2/sqrt(n) and Durbin-Watson p < 0.05)
station_trend_summary <- station_trends %>% group_by(Variable) %>%
  summarise(n_stations = n(), n_p05 = sum(p < 0.05), n_p05_BH = sum(p_BH < 0.05),
            n_pos_signif = sum(p < 0.05 & slope > 0), n_neg_signif = sum(p < 0.05 & slope < 0),
            R2_median = median(R2), R2_min = min(R2), R2_max = max(R2),
            n_acf1_signif = sum(abs(acf1) > 2 / sqrt(n)), n_DW_p05 = sum(DW_p < 0.05),
            power_mean = mean(power), .groups = "drop") %>%
  arrange(factor(Variable, levels = var_order))
write.csv(station_trend_summary, file.path(outdir, "station_trend_summary.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 8. Pooled trend models (Table 1): stations nested in DBO regions, AR
#    clusters, or DTW clusters
# -----------------------------------------------------------------------------

cl_lab <- membership %>%
  select(Approach, Variable, Station, Cluster) %>%
  pivot_wider(names_from = Approach, values_from = Cluster, names_prefix = "cl_")
dm_long <- dl %>% left_join(cl_lab, by = c("Variable", "Station")) %>%
  mutate(across(c(Station, Region, cl_AR, cl_DTW), as.factor),
         Yc = Year - 2014.5)

table1_specs <- list(
  "DBO region"  = Value ~ Yc + (1 | Region) + (1 | Station),
  "AR cluster"  = Value ~ Yc + (1 | cl_AR) + (1 | Station),
  "DTW cluster" = Value ~ Yc + (1 | cl_DTW) + (1 | Station))

z_mdt <- qnorm(1 - alpha / 2) + qnorm(0.80)
trend_models <- list()
for (v in vars2study) {
  x <- dm_long %>% filter(Variable == v)
  for (nm in names(table1_specs)) {
    fml <- table1_specs[[nm]]
    # formulas are inlined with bquote() so that simr can refit the models
    f <- eval(bquote(lmerTest::lmer(.(fml), data = x, REML = TRUE)))
    cs <- coef(summary(f))
    se <- cs["Yc", "Std. Error"]; df <- cs["Yc", "df"]
    ci <- cs["Yc", "Estimate"] + c(-1, 1) * qt(0.975, df) * se   # Satterthwaite df
    f4 <- eval(bquote(lme4::lmer(.(fml), data = x, REML = TRUE)))
    pw <- summary(powerSim(f4, test = fixed("Yc", "lr"), nsim = NSIM, progress = FALSE))
    trend_models[[length(trend_models) + 1]] <- tibble(
      Variable = v, Grouping = nm, Slope = cs["Yc", "Estimate"], SE = se,
      CI_lower = ci[1], CI_upper = ci[2], df = df, p = cs["Yc", "Pr(>|t|)"],
      MDT = z_mdt * se, Power = pw$mean, Power_lower = pw$lower, Power_upper = pw$upper)
  }
}
trend_models <- bind_rows(trend_models) %>%
  arrange(factor(Variable, levels = var_order), factor(Grouping, levels = names(table1_specs)))
table1 <- trend_models %>%
  select(-SE, -df) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  rename(`Lower CI Bound` = CI_lower, `Upper CI Bound` = CI_upper, `p-Value` = p,
         `Power Lower Bound` = Power_lower, `Power Upper Bound` = Power_upper)
write.csv(table1, file.path(outdir, "Table1_revised_trend_models.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

# -----------------------------------------------------------------------------
# 9. Figures
# -----------------------------------------------------------------------------

# Figures 2 and 3: maps with station IDs and time series by cluster
land <- ne_countries(scale = "medium", returnclass = "sf")
bb <- c(xmin = min(COORD$Longitude) - 1.2, xmax = max(COORD$Longitude) + 1.2,
        ymin = min(COORD$Latitude) - 0.6, ymax = max(COORD$Latitude) + 0.6)
# Region labels: DBO1 and DBO2 to the right of their stations; DBO3 to the left,
# since the DBO3 line reaches the eastern edge of the map
region_lab <- COORD %>% group_by(Region) %>%
  summarise(Longitude = if (first(Region) == "DBO3") min(Longitude) - 2.2 else max(Longitude) + 0.3,
            Latitude = mean(Latitude) - if (first(Region) == "DBO3") 0 else 0.35,
            hjust = if (first(Region) == "DBO3") 1 else 0)

# lab: named vector of cluster labels (0 = DBSCAN noise); ttl: panel title
cluster_row <- function(lab, v, ttl) {
  lev <- as.character(c(setdiff(sort(unique(lab)), 0), intersect(0, lab)))   # noise last
  info <- tibble(DBOnme = names(lab), Cluster = factor(lab, levels = lev))
  sizes <- table(lab)
  panel_name <- function(cl) ifelse(cl == "0", paste0("Noise (n = ", sizes[cl], ")"),
                                    paste0("Cluster ", cl, " (n = ", sizes[cl], ")"))
  cmap <- COORD %>% left_join(info, by = "DBOnme")
  pmap <- ggplot() +
    geom_sf(data = land, fill = "antiquewhite", color = "grey40", linewidth = 0.2) +
    geom_point(data = cmap, aes(Longitude, Latitude, fill = Cluster), shape = 21, size = 2.8) +
    geom_text_repel(data = cmap, aes(Longitude, Latitude, label = Label), size = 2.4,
                    min.segment.length = 0, seed = 1, max.overlaps = 50) +
    geom_text(data = region_lab, aes(Longitude, Latitude, label = Region, hjust = hjust),
              size = 2.8, fontface = "bold") +
    scale_fill_manual(values = pal_cl, guide = "none") +
    coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], expand = FALSE) +
    labs(x = NULL, y = NULL, title = ttl) +
    theme(axis.text = element_text(size = 6), plot.title = element_text(size = 9))
  ts <- d_wide_impute[[v]] %>% pivot_longer(-Year, names_to = "DBOnme", values_to = "Value") %>%
    filter(!is.na(Value)) %>% left_join(info, by = "DBOnme") %>%
    mutate(Panel = factor(panel_name(as.character(Cluster)), levels = panel_name(lev)),
           Label = sub("^DBO", "", DBOnme))
  pts <- ggplot(ts, aes(Year, Value, group = DBOnme, color = Cluster)) +
    geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
    # station labels at line ends for clusters of <= 6 stations (larger clusters
    # are identified on the map)
    geom_text_repel(data = ts %>% filter(Year == 2019, sizes[as.character(Cluster)] <= 6 |
                                           Cluster == "0"),
                    aes(label = Label), size = 2.2,
                    direction = "y", nudge_x = 0.6, hjust = 0, segment.size = 0.2,
                    min.segment.length = 0, seed = 1, max.overlaps = 50) +
    facet_wrap(~ Panel, nrow = 1) +
    scale_color_manual(values = pal_cl, guide = "none") +
    scale_x_continuous(breaks = c(2010, 2013, 2016, 2019), limits = c(2010, 2020.5)) +
    labs(x = NULL, y = var_labels[v]) +
    theme(strip.text = element_text(size = 8), axis.text = element_text(size = 7))
  pmap + pts + plot_layout(widths = c(1.3, 3))
}
for (m in c("AR", "DTW")) {
  rows <- lapply(vars2study, function(v)
    cluster_row(base[[m]][[v]]$labels, v, paste0(var_labels[v], ": ", base[[m]][[v]]$method,
                                                 ", K = ", base[[m]][[v]]$k)))
  g <- wrap_plots(rows, ncol = 1) +
    plot_annotation(title = paste0(ifelse(m == "AR", "Autoregressive", "Dynamic time warping"),
                                   " clustering (distance-based)"))
  ggsave(file.path(outdir, paste0("Fig", ifelse(m == "AR", "2", "3"), "_revised_", m, ".png")),
         g, width = 13, height = 15, dpi = 300)
}

# Figures A1 and A2: density-based (DBSCAN) clusterings, same layout as Figures 2
# and 3. minPts = 2 and eps chosen by visual inspection of the k-NN distance plots
# (k = 1), as in arcticts.qmd; noise observations (label 0) are shown in black.
eps_visual <- list(AR = c(Temp = 0.2, Salinity = 0.4, SedChla = 0.3, BiomGC = 0.5, PhiGTE5 = 0.4),
                   DTW = c(Temp = 0.3, Salinity = 0.09, SedChla = 2.5, BiomGC = 3, PhiGTE5 = 1.7))
for (m in c("AR", "DTW")) {
  rows <- lapply(vars2study, function(v) {
    dm <- if (m == "AR") AR_dm[[v]] else DTW_dm[[v]]
    eps <- eps_visual[[m]][[v]]
    lab <- setNames(dbscan::dbscan(dm, eps = eps, minPts = 2)$cluster, attr(dm, "Labels"))
    cluster_row(lab, v, paste0(var_labels[v], ": DBSCAN, eps = ", eps, ", minPts = 2"))
  })
  g <- wrap_plots(rows, ncol = 1) +
    plot_annotation(title = paste0(ifelse(m == "AR", "Autoregressive", "Dynamic time warping"),
                                   " clustering (density-based, DBSCAN)"))
  ggsave(file.path(outdir, paste0("FigA", ifelse(m == "AR", "1", "2"), "_DBSCAN_", m, ".png")),
         g, width = 13, height = 15, dpi = 300)
}

# Figure S1: dendrograms (complete linkage shown where K-medoids was selected)
for (m in c("AR", "DTW")) {
  png(file.path(outdir, paste0("FigS_dendrograms_", m, ".png")), width = 3600, height = 2200, res = 300)
  par(mfrow = c(2, 3), mar = c(5, 4, 3, 1))
  for (v in vars2study) {
    dm <- if (m == "AR") AR_dm[[v]] else DTW_dm[[v]]
    meth <- base[[m]][[v]]$method
    hm <- if (meth == "PAM") "complete" else meth
    hc <- hclust(dm, method = hm)
    lab <- base[[m]][[v]]$labels
    dd <- dendrapply(as.dendrogram(hc), function(n) {
      if (is.leaf(n)) {
        s <- attr(n, "label")
        attr(n, "nodePar") <- list(pch = 19, cex = 0.9, col = pal_cl[as.character(lab[s])])
        attr(n, "label") <- sub("^DBO", "", s)
      }
      n
    })
    plot(dd, main = paste0(v, " (", hm, if (meth == "PAM") "; K-medoids selected" else "", ")"),
         ylab = "Height", cex.main = 1)
    if (meth != "PAM") abline(h = mean(rev(hc$height)[base[[m]][[v]]$k - c(1, 0)]), lty = 2, col = "grey40")
  }
  plot.new()
  legend("center", legend = paste("Cluster", 1:5), pch = 19, col = pal_cl[1:5], bty = "n",
         title = "Selected partition")
  dev.off()
}

# Figure S2: effect of the DTW window on a known delayed response
yrs <- 2010:2019
ref <- c(0, 0, 0, 1, 2.5, 1, 0, 0, 0, 0)        # anomaly peaking in 2014
qry_lag1 <- c(0, 0, 0, 0, 1, 2.5, 1, 0, 0, 0)   # same response, 1-year delay
qry_lag3 <- c(0, 0, 0, 0, 0, 0, 1, 2.5, 1, 0)   # same response, 3-year delay
win_demo <- list()
png(file.path(outdir, "FigS_DTW_window_illustration.png"), width = 3600, height = 2400, res = 300)
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
for (qq in list(list(x = qry_lag1, nm = "1-year delay"), list(x = qry_lag3, nm = "3-year delay"))) {
  for (w in c(1, 2, 4)) {
    wf <- function(iw, jw, ...) abs((iw - 1) - jw) <= w
    al <- dtw::dtw(qq$x, ref, step.pattern = asymmetric, window.type = wf,
                   open.end = TRUE, open.begin = TRUE, keep.internals = TRUE)
    win_demo[[length(win_demo) + 1]] <- tibble(Query = qq$nm, Window = w, Distance = al$normalizedDistance)
    plot(yrs, ref, type = "b", pch = 19, col = "black", ylim = c(-0.5, 5), lwd = 2,
         xlab = "Year", ylab = "Anomaly",
         main = sprintf("%s, window = %d yr\nDTW distance = %.2f", qq$nm, w, al$normalizedDistance))
    lines(yrs, qq$x + 2.5, type = "b", pch = 17, col = "#e41a1c", lwd = 2)
    segments(yrs[al$index1], qq$x[al$index1] + 2.5, yrs[al$index2], ref[al$index2], col = "grey50", lty = 3)
    legend("topleft", c("Reference", "Query (offset +2.5)"), col = c("black", "#e41a1c"),
           pch = c(19, 17), lwd = 2, bty = "n", cex = 0.8)
  }
}
dev.off()
write.csv(bind_rows(win_demo), file.path(outdir, "DTW_window_illustration_distances.csv"), row.names = FALSE)

# Figure S3: Spearman correlations among the five variables, all station-years
# (observed values before imputation)
cor_raw <- cor(d[, vars2study], use = "pairwise.complete.obs", method = "spearman")
write.csv(round(cor_raw, 2), file.path(outdir, "correlation_all_station_years.csv"))
g <- as.data.frame(as.table(cor_raw)) %>%
  mutate(Var1 = factor(Var1, levels = vars2study), Var2 = factor(Var2, levels = rev(vars2study))) %>%
  ggplot(aes(Var1, Var2, fill = Freq)) + geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", ifelse(abs(Freq) < 0.005, 0, Freq))), size = 3.5) +
  scale_fill_gradient2(low = "#2166ac", high = "#b2182b", limits = c(-1, 1), name = "Spearman\nrho") +
  labs(x = NULL, y = NULL) + coord_equal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir, "FigS_correlation_matrix.png"), g, width = 6, height = 5, dpi = 300)

# Figure S4: fitted linear trends at the two highest-power stations per variable
top <- station_trends %>% group_by(Variable) %>% slice_max(power, n = 2, with_ties = FALSE) %>% ungroup()
tdat <- dl %>% inner_join(top %>% select(Variable, Station, slope, p, R2, power), by = c("Variable", "Station")) %>%
  mutate(Variable = factor(Variable, levels = vars2study),
         lab = sprintf("%s: b1 = %.3g/yr, p = %.3f, R² = %.2f, power = %.2f",
                       sub("^DBO", "", Station), slope, p, R2, power))
g <- ggplot(tdat, aes(Year, Value, color = Station)) +
  geom_point() + geom_smooth(method = "lm", se = TRUE, linewidth = 0.7, alpha = 0.15) +
  geom_text(data = tdat %>% group_by(Variable, Station) %>% slice(1) %>% ungroup() %>%
              group_by(Variable) %>% mutate(rank = row_number()) %>% ungroup(),
            aes(x = 2010, y = Inf, label = lab, vjust = 1.5 * rank), hjust = 0, size = 2.6, show.legend = FALSE) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 3, labeller = as_labeller(var_labels)) +
  scale_x_continuous(breaks = c(2010, 2013, 2016, 2019)) +
  labs(y = NULL, color = "Station") + theme(legend.position = "bottom")
ggsave(file.path(outdir, "FigS_top_station_trends.png"), g, width = 12, height = 7, dpi = 300)

# -----------------------------------------------------------------------------
# 10. Save results
# -----------------------------------------------------------------------------

saveRDS(list(tableS1 = tableS1, tableS2 = tableS2, tableS3 = tableS3_out, tableS4 = tableS4,
             tableS5 = tableS5, table1 = table1, trend_models = trend_models,
             base = base, membership = membership,
             stab = stab, jac_summary = jac_summary, station_trends = station_trends,
             station_trend_summary = station_trend_summary, chla_by_year = chla_by_year,
             temp_by_region_year = temp_by_region_year, biomass_by_station = biomass_by_station,
             cor_raw = cor_raw, NSIM = NSIM, sessionInfo = sessionInfo()),
        file.path(outdir, "revision_DSR2_results.rds"))

cat("Done in", round(difftime(Sys.time(), t_start, units = "mins"), 1), "minutes\n")
