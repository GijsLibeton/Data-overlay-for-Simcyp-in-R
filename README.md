# Data-overlay-for-Simcyp-in-R

*Instructions available in SOP - How to use data overlay tool in Rstudio - december 2026.*

```{r}
library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(RSQLite)
library(Simcyp)
library(DT)

# ==============================================================================
# Data overlay app v3.18
# v3.18: molecular weight always read from the workspace (input removed; observed data re-converted
#        before simulating); forest-plot preview gets extra room so the top ratio label is visible.
# v3.17: Clear button also removes observed concentration data (CSV widget reset); default observed
#        units mg/L and mg.h/L; variability as range (min - max) via the Wan et al. 2014 approximation.
# v3.16: tidier evaluation tabs (no overlapping inputs, collapsible windows and help), plot height
#        grows with the number of parameters (fixes "figure margins too large"), compact results table.
# v3.15: model evaluation with the CI of the predicted-to-observed GMR (group-level approach,
#        van Borselen, Sluijterman et al. Clin Pharmacokinet 2024): input tab and results tab.
# v3.14: several AUC windows at once; CL type CL/F (apparent) or CL (systemic, F x Dose/AUC);
#        metric used for each Pred/Obs ratio shown in the table; new tab with CI and CV of the PK parameters;
#        log time-course no longer passes zero band values to log10 (no "infinite values" warning);
#        CL basis chosen explicitly from the reported AUCs (AUCinf, AUC0-last, AUC0-24, AUC windows, AUCtau).
# v3.13: Cmax/Tmax over any window (from - to) for single and multiple dose; observed-parameter
#        inputs aligned on one line under the parameter name.
# v3.12: AUC over any window (from - to, h) replaces AUC0-t; tidier sidebar in four accordion
#        sections with compact observed-parameter rows; restyled header, theme and buttons.
# v3.11: AUC0-t with user-defined t (replaces the study-window AUC); PK table with 5 decimals in
#        the menu and full precision in the CSV, unit and source in separate columns;
#        observed CSV optional (PK extraction only); AUC0-24 relabelled AUC0-<end> when the
#        simulation is shorter than 24 h (observed AUC0-24 then not compared).
# v3.10: all AUCs reported at once (AUC0-last, AUC0-24, AUCinf; multiple dose also AUCtau of the
#        first and last dosing interval and AUC over the study window), each with its own observed input.
# v3.9: AUC choice for every workspace: AUC0-last (entire simulation), AUC0-24 or AUCinf;
#       multiple dose additionally study window, first or last dosing interval.
# v3.8: unit selector for every observed PK parameter (converted before Pred/Obs);
#       all observed points shown (early low points no longer removed); log axes adapt
#       to the data; forest plot shows ratios outside 0.1-10.
# v3.7: standard sampling uses Simcyp's full-resolution CsysFull AUC table; per-parameter choice
#       (study window / first dose / last dose) for Cmax, Tmax and AUC in multiple-dose workspaces.
# v3.6: single/multiple dose selection. Multiple dose: Cmax, Tmax and AUC over 0 h to study end
#       (calculated from the full profile, standard or peripheral), AUCinf and HalfLife from the
#       first dose, CL from first dose (Dose/AUC or Dose/AUCinf) or last dose (Dose/AUCtau).
#       Only the chosen CL is reported. Custom window option removed.
# v3.5: CL in L/h by default (mg/kg doses converted with body weight), CL unit selector,
#       "Unit" column describing each parameter and which CL is reported.
# v3.4: first and last dose only ("Entire simulation" removed); Simcyp CLtot removed;
#       IV detection also matches "i.v.".
# v3.2: CL reported both as Dose/AUCinf and Dose/AUC (choose which to compare);
#       F not reported for IV; duplicate dose-time points handled in the GOF interpolation.
# v3.1: first dose no longer picks the whole-simulation AUC row; number of doses
#       from Doselist; F = 1 for IV; Simcyp CLtot added to the PK table; route and
#       dose unit logged.
# Changes vs v2:
#  - Peripheral Cmax/Tmax/AUC/AUCinf/HalfLife now come from Simcyp itself:
#    GetAUCFrom_DB(ProfileID$CPeripheralFull, ...) (as advised by Certara).
#  - Peripheral time vector is found automatically (v2 used compound = -1,
#    which fails for CPeripheralFull and gave 0 time points).
#  - CL = Dose / AUCinf for single dose or first dose, Dose / AUCtau for the
#    last dose of a multiple-dose regimen (v2 used the 0-24 h AUC, which
#    overestimates CL for single doses).
#  - CL uses the AUC of the chosen sampling site (peripheral AUC in peripheral mode).
#  - Dose per individual, first/last dose ordered by StartTime.
#  - Vd (vdAdj) is reported in L/kg and, if body weight is found, also in L.
#  - Forest plot skips parameters without a prediction.
# ==============================================================================

# ==============================================================================
# Constants
# ==============================================================================
N_INDIV <- 100L   # population size used in all simulations (fixed)

# Fallback result-ID names searched in names(ResultID) (the one used is logged)
F_RESULT_CANDIDATES  <- c("fBio", "Fbio", "F_bio", "Foral")
VD_RESULT_CANDIDATES <- c("vdAdj", "PredictedVss")

# AUC options available for every workspace
# All AUCs are reported at once (table row name = observed input id)
AUC_PARAMS <- c("AUC0_last", "AUC0_24", "AUCinf", "AUCtau_first", "AUCtau_last")
MAX_AUC_WINDOWS <- 8L

# Parameters that are derived from the concentration profile (site dependent)
PROFILE_PARAMS <- c("Cmax", "Tmax", AUC_PARAMS, "HalfLife", "CL", "CL_alt")

# ==============================================================================
# Helper Functions (Outside Shiny Server)
# ==============================================================================

# Helper for geometric mean
geo_mean <- function(x) {
  x_clean <- x[!is.na(x) & x > 0]
  if(length(x_clean) == 0) return(NA)
  exp(mean(log(x_clean)))
}

# Helper for conditional number formatting
format_pk_num <- function(x) {
  if (is.na(x)) return(NA_character_)
  abs_x <- abs(as.numeric(x))
  if (abs_x == 0 || (abs_x >= 1e-3 && abs_x <= 1e3)) {
    return(sprintf("%.3f", as.numeric(x)))
  } else {
    return(sprintf("%.3e", as.numeric(x)))
  }
}

# TRUE if the chosen concentration unit is molar (needs a molecular weight)
is_molar_unit <- function(conc_unit) {
  grepl("mol/l", tolower(gsub("\u00b5", "u", conc_unit)), fixed = TRUE)
}

# Converts observed data to hours and mg/L. mw = molecular weight in g/mol,
# only needed for umol/L and nmol/L (NA gives NA for those units).
standardize_data <- function(df, time_unit, conc_unit, mw = NA_real_) {
  mw <- suppressWarnings(as.numeric(mw))
  if (length(mw) != 1 || is.na(mw) || mw <= 0) mw <- NA_real_
  
  df$Time_h <- switch(tolower(time_unit),
                      "days" = df[[1]] * 24,
                      "hours" = df[[1]],
                      "minutes" = df[[1]] / 60)
  
  cu <- tolower(gsub("\u00b5", "u", conc_unit))
  # All outputs converted to mg/L
  df$Conc_mgL <- switch(cu,
                        "ng/ml" = df[[2]] / 1000,
                        "ng/l" = df[[2]] / 1e6,
                        "ug/ml" = df[[2]],
                        "ug/l" = df[[2]] / 1000,
                        "mg/ml" = df[[2]] * 1000,
                        "mg/l" = df[[2]],
                        "umol/l" = df[[2]] * mw / 1000,
                        "nmol/l" = df[[2]] * mw / 1e6,
                        df[[2]])
  return(df)
}

# ---- Units for the observed PK parameters (converted to the units Simcyp reports)
OBS_CONC_UNITS <- c("ng/mL", "ng/L", "\u00b5g/mL", "\u00b5g/L", "mg/mL", "mg/L", "\u00b5mol/L", "nmol/L")
OBS_TIME_UNITS <- c("h", "min", "days")
OBS_AUC_UNITS  <- c("ng.h/mL", "ng.h/L", "\u00b5g.h/mL", "\u00b5g.h/L", "mg.h/mL", "mg.h/L", "\u00b5mol.h/L", "nmol.h/L",
                    "ng.min/mL", "\u00b5g.min/mL", "mg.min/L")
OBS_F_UNITS    <- c("fraction", "%")
OBS_VD_UNITS   <- c("L", "mL", "L/kg", "mL/kg")
OBS_CL_UNITS   <- c("L/h", "mL/min", "L/min", "mL/h", "L/h/kg", "mL/min/kg")

# Concentration unit -> factor to mg/L (molar units need the MW in g/mol)
conc_factor <- function(unit, mw = NA_real_) {
  u <- tolower(gsub("\u00b5", "u", unit))
  switch(u,
         "ng/ml" = 1e-3, "ng/l" = 1e-6, "ug/ml" = 1, "ug/l" = 1e-3, "mg/ml" = 1e3, "mg/l" = 1,
         "umol/l" = mw / 1000, "nmol/l" = mw / 1e6,
         NA_real_)
}

# Time unit -> factor to hours
time_factor <- function(unit) {
  switch(tolower(unit), "h" = 1, "min" = 1 / 60, "days" = 24, NA_real_)
}

# Observed value in the unit the app reports. family = "abs" or "kg" (Vd and CL only).
convert_observed <- function(param, value, unit, mw = NA_real_) {
  if (grepl("^AUCwin_", param)) param <- "AUC0_last"   # user-defined AUC windows are AUCs too
  out <- function(v, fam = "abs") list(value = v, family = fam)
  if (is.null(unit) || is.na(unit)) return(out(value))
  switch(param,
         "Cmax" = out(value * conc_factor(unit, mw)),
         "Tmax" = , "HalfLife" = out(value * time_factor(unit)),
         "AUC0_last" = , "AUC0_24" = , "AUCinf" = , "AUCtau_first" = , "AUCtau_last" = , "AUC0_t" = {
           t_unit <- if (grepl(".min/", unit, fixed = TRUE)) "min" else "h"
           c_unit <- sub("\\.(h|min)/", "/", unit)
           out(value * conc_factor(c_unit, mw) * time_factor(t_unit))
         },
         "F_Bioavailability" = out(if (unit == "%") value / 100 else value),
         "Vd" = out(value * (if (grepl("^mL", unit)) 1e-3 else 1), if (grepl("/kg", unit)) "kg" else "abs"),
         "CL" = {
           f <- switch(sub("/kg$", "", unit), "L/h" = 1, "mL/min" = 0.06, "L/min" = 60, "mL/h" = 1e-3, NA_real_)
           out(value * f, if (grepl("/kg$", unit)) "kg" else "abs")
         },
         out(value))
}

# Decade breaks for log axes covering the limits
log_breaks_decades <- function(limits) {
  10^(floor(log10(limits[1])):ceiling(log10(limits[2])))
}

round_up <- function(x) { 10^ceiling(log10(x)) }
round_down <- function(x) { 10^floor(log10(x)) }

# Helper to remove anything below 0.01 mg/L ONLY if time is < 1 hour
filter_early_zeros <- function(df, time_col, conc_col) {
  if (is.null(df) || nrow(df) == 0) return(df)
  df[!(df[[time_col]] < 1 & df[[conc_col]] < 0.01), ]
}

# Trapezoidal AUC (no extra package needed)
trapz_simple <- function(x, y) {
  if (length(x) < 2) return(NA_real_)
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Finite positive number or NA
num_or_na <- function(x) {
  v <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
  v <- v[is.finite(v)]
  if (length(v) == 0) NA_real_ else v[1]
}

# Keep the control rows (Inhibition == 0) of a per-dose table, ordered by dose time
control_rows <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(NULL)
  if ("Inhibition" %in% names(df)) {
    d0 <- df[which(df$Inhibition == 0), , drop = FALSE]
    if (nrow(d0) > 0) df <- d0
  }
  # Order by start time, then end time: the extra whole-simulation row (e.g. 0-24 h) that
  # Simcyp adds for multiple doses then sorts after the first dosing interval (e.g. 0-8 h).
  if (all(c("StartTime", "EndTime") %in% names(df))) {
    df <- df[order(suppressWarnings(as.numeric(df$StartTime)), suppressWarnings(as.numeric(df$EndTime))), , drop = FALSE]
  } else if ("StartTime" %in% names(df)) {
    df <- df[order(suppressWarnings(as.numeric(df$StartTime))), , drop = FALSE]
  }
  df
}

# Row of the first or last dose from a per-dose table (GetAUCFrom_DB(..., allDoses = TRUE))
pick_dose_row <- function(df, dose_choice) {
  df <- control_rows(df)
  if (is.null(df)) return(NULL)
  if (identical(dose_choice, "Last dose")) df[nrow(df), , drop = FALSE] else df[1, , drop = FALSE]
}

# Numeric scalar from a possibly vector-valued result (first or last dose)
pick_val <- function(x, dose_choice) {
  v <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
  v <- v[is.finite(v)]
  if (length(v) == 0) return(NA_real_)
  if (identical(dose_choice, "Last dose")) v[length(v)] else v[1]
}

# Try candidate ResultID names (those that exist) until one returns a value
try_result <- function(cands, i, cmpd_id, conn, dose_choice) {
  for (nm in cands[cands %in% names(ResultID)]) {
    v <- tryCatch(GetCompoundResult_DB(individual = i, id = ResultID[[nm]], compound = cmpd_id, conn = conn),
                  error = function(e) NULL)
    val <- pick_val(v, dose_choice)
    if (!is.na(val)) return(list(value = val, source = nm))
  }
  list(value = NA_real_, source = NA_character_)
}

# Body weight (kg) of individual i; tries the IndividualValueID names that look like body weight
get_body_weight <- function(i, conn) {
  ids <- character(0)
  if (exists("IndividualValueID")) {
    nm <- names(IndividualValueID)
    hit <- nm[grepl("^(BodyWeight|Body_Weight|Weight|BW)$", nm, ignore.case = TRUE)]
    ids <- unlist(IndividualValueID[hit], use.names = FALSE)
  }
  ids <- unique(c(ids, "idBodyWeight", "idWeight", "idBW"))
  for (id in ids) {
    v <- tryCatch(num_or_na(GetIndividualValue_DB(i, id, conn = conn)), error = function(e) NA_real_)
    if (is.finite(v) && v > 0 && v < 500) return(list(value = v, source = id))
  }
  list(value = NA_real_, source = NA_character_)
}

# Dose amounts (as stored by Simcyp, site 1) for individual i, in dosing order
get_dose_amounts <- function(dose_tbl, i) {
  if (is.null(dose_tbl) || !"Site1Dose" %in% names(dose_tbl)) return(NA_real_)
  d <- dose_tbl
  ind_col <- grep("^(Individual|IndividualID|IndividualId|IndividualNo|Indiv|Subject|SubjectID)$",
                  names(d), ignore.case = TRUE, value = TRUE)[1]
  if (!is.na(ind_col)) d <- d[which(d[[ind_col]] == i), , drop = FALSE]
  t_col <- grep("time", names(d), ignore.case = TRUE, value = TRUE)[1]
  if (!is.na(t_col)) d <- d[order(suppressWarnings(as.numeric(d[[t_col]]))), , drop = FALSE]
  a <- suppressWarnings(as.numeric(d$Site1Dose))
  a[is.finite(a)]
}

# First dosing-route description of individual i (e.g. "Oral", "IV Bolus")
get_route <- function(dose_tbl, i) {
  if (is.null(dose_tbl)) return(NA_character_)
  col <- intersect(c("DosingRouteDescription", "DosingRoute"), names(dose_tbl))[1]
  if (is.na(col)) return(NA_character_)
  d <- if ("Individual" %in% names(dose_tbl)) dose_tbl[which(dose_tbl$Individual == i), , drop = FALSE] else dose_tbl
  if (nrow(d) == 0) return(NA_character_)
  as.character(d[[col]][1])
}

# Dose unit (Site1Units) of individual i, e.g. "mg" or "mg/kg"
get_dose_unit <- function(dose_tbl, i) {
  if (is.null(dose_tbl) || !"Site1Units" %in% names(dose_tbl)) return(NA_character_)
  d <- if ("Individual" %in% names(dose_tbl)) dose_tbl[which(dose_tbl$Individual == i), , drop = FALSE] else dose_tbl
  if (nrow(d) == 0) return(NA_character_)
  as.character(d$Site1Units[1])
}

is_iv_route <- function(route) {
  !is.na(route) && grepl("\\bi\\.?v\\b|intraven", route, ignore.case = TRUE, perl = TRUE)
}

# CL for the chosen dose and sampling site, two ways:
#   inf = Dose / AUCinf (single dose or first dose)
#   auc = Dose / AUC    (AUC of the dosing interval, i.e. AUCtau; as in the original app)
calc_cl <- function(dose, auc_row) {
  out <- c(inf = NA_real_, auc = NA_real_)
  if (is.null(auc_row) || !is.finite(dose)) return(out)
  auc_inf <- if ("AUCinf" %in% names(auc_row)) num_or_na(auc_row$AUCinf) else NA_real_
  auc_t   <- if ("AUC" %in% names(auc_row)) num_or_na(auc_row$AUC) else NA_real_
  if (is.finite(auc_inf) && auc_inf > 0) out["inf"] <- dose / auc_inf
  if (is.finite(auc_t) && auc_t > 0)     out["auc"] <- dose / auc_t
  out
}

# Full-resolution concentration profile of one individual as a numeric vector
# (profile_id = ProfileID$CsysFull or ProfileID$CPeripheralFull)
get_conc_profile <- function(conn, cmpd_id, i, profile_id) {
  p <- Simcyp::GetProfile_DB(profile_id, individual = i, compound = cmpd_id,
                             conn = conn, inhibition = FALSE)
  m <- suppressWarnings(as.matrix(as.data.frame(p)))
  storage.mode(m) <- "numeric"
  if (ncol(m) == 1 || nrow(m) == 1) return(as.numeric(m))
  # several columns: average them (as in the prototype)
  if (nrow(m) >= ncol(m)) rowMeans(m, na.rm = TRUE) else colMeans(m, na.rm = TRUE)
}

# Time vector (h) that belongs to a full-resolution profile (length n_expected).
# Tries several sources and returns the first one with the right length.
get_profile_time <- function(conn, n_expected, profile_id, stats_times = NULL) {
  tries <- list(
    "nTimeSubFull" = function() Simcyp::GetProfile_DB(ProfileID$nTimeSubFull, individual = 1, compound = -1,
                                                      conn = conn, inhibition = FALSE),
    "profile (compound = -1)" = function() Simcyp::GetProfile_DB(profile_id, individual = 1,
                                                                 compound = -1, conn = conn, inhibition = FALSE),
    "nTimeSub" = function() Simcyp::GetProfile_DB(ProfileID$nTimeSub, individual = 1, compound = -1,
                                                  conn = conn, inhibition = FALSE)
  )
  for (src in names(tries)) {
    v <- tryCatch(suppressWarnings(as.numeric(unlist(tries[[src]](), use.names = FALSE))), error = function(e) NULL)
    if (!is.null(v) && length(v) == n_expected && all(is.finite(v)) && !is.unsorted(v)) {
      return(list(time = v, source = src))
    }
  }
  if (!is.null(stats_times) && length(stats_times) == n_expected) {
    return(list(time = stats_times, source = "GetProfileStats_DB column names"))
  }
  NULL
}

# Cmax, Tmax (absolute time) and AUC of a profile inside [from, to];
# window edges are interpolated if they are not on the time grid.
periph_metrics <- function(time, conc, from, to) {
  na_out <- c(Cmax = NA_real_, Tmax = NA_real_, AUC = NA_real_)
  ok <- is.finite(time) & is.finite(conc)
  time <- time[ok]; conc <- conc[ok]
  if (length(time) < 2) return(na_out)
  inside <- time >= from & time <= to
  t <- time[inside]; y <- conc[inside]
  if (from >= min(time) && from <= max(time) && (length(t) == 0 || min(t) > from)) {
    t <- c(from, t); y <- c(suppressWarnings(approx(time, conc, xout = from, ties = mean)$y), y)
  }
  if (to >= min(time) && to <= max(time) && (length(t) == 0 || max(t) < to)) {
    t <- c(t, to); y <- c(y, suppressWarnings(approx(time, conc, xout = to, ties = mean)$y))
  }
  if (length(t) < 2) return(na_out)
  c(Cmax = max(y, na.rm = TRUE), Tmax = t[which.max(y)], AUC = trapz_simple(t, y))
}

# Summary statistics with confidence intervals and CVs for one parameter (per-individual values)
ci_cv_stats <- function(x) {
  x <- suppressWarnings(as.numeric(x)); x <- x[is.finite(x)]
  n <- length(x)
  out <- data.frame(N = n, Mean = NA_real_, SD = NA_real_, CV_pct = NA_real_,
                    CI95_Mean_Lower = NA_real_, CI95_Mean_Upper = NA_real_,
                    Geometric_Mean = NA_real_, Geo_CV_pct = NA_real_,
                    CI95_GeoMean_Lower = NA_real_, CI95_GeoMean_Upper = NA_real_,
                    P5 = NA_real_, P95 = NA_real_)
  if (n == 0) return(out)
  out$Mean <- mean(x)
  out$P5  <- unname(quantile(x, 0.05))
  out$P95 <- unname(quantile(x, 0.95))
  if (n > 1) {
    tq <- qt(0.975, n - 1)
    out$SD <- sd(x)
    out$CV_pct <- if (out$Mean != 0) 100 * out$SD / abs(out$Mean) else NA_real_
    out$CI95_Mean_Lower <- out$Mean - tq * out$SD / sqrt(n)
    out$CI95_Mean_Upper <- out$Mean + tq * out$SD / sqrt(n)
  }
  xp <- x[x > 0]
  if (length(xp) > 0) {
    lx <- log(xp)
    out$Geometric_Mean <- exp(mean(lx))
    if (length(xp) > 1) {
      tq <- qt(0.975, length(xp) - 1)
      s  <- sd(lx)
      out$Geo_CV_pct <- 100 * sqrt(exp(s^2) - 1)
      out$CI95_GeoMean_Lower <- exp(mean(lx) - tq * s / sqrt(length(xp)))
      out$CI95_GeoMean_Upper <- exp(mean(lx) + tq * s / sqrt(length(xp)))
    }
  }
  out
}

# ==============================================================================
# Model evaluation: CI of the predicted-to-observed geometric mean ratio
# (group-level data approach, van Borselen, Sluijterman et al. 2024)
# ==============================================================================
EVAL_REFERENCE_TEXT <- paste0(
  "van Borselen MD, Sluijterman LA\u00c6, Greupink R, de Wildt SN. Towards More Robust Evaluation of the ",
  "Predictive Performance of Physiologically Based Pharmacokinetic Models: Using Confidence Intervals to ",
  "Support Use of Model-Informed Dosing in Clinical Care. Clin Pharmacokinet. 2024;63(3):343-355. ",
  "doi:10.1007/s40262-023-01326-3")

EVAL_VAR_TYPES <- c("No variability data" = "none",
                    "Geometric CV%" = "gcv",
                    "Arithmetic CV%" = "acv",
                    "SD" = "sd",
                    "Geometric SD (factor)" = "gsd",
                    "90% CI of geometric mean" = "ci90g",
                    "95% CI of geometric mean" = "ci95g",
                    "90% CI of arithmetic mean" = "ci90a",
                    "95% CI of arithmetic mean" = "ci95a",
                    "Range (min - max)" = "range")

EVAL_METRICS <- c("Geometric mean" = "Geometric Mean", "Arithmetic mean" = "Mean", "Median" = "Median")

# Parameter name understood by convert_observed()
eval_param <- function(key) {
  if (key == "Vd_L") return("Vd")
  if (key == "CL_alt") return("CL")
  key
}

# Unit choices for the observed value of one table row (same family as the predicted value)
eval_units <- function(key, cl_unit) {
  base <- eval_param(key)
  if (grepl("^AUC", base)) return(OBS_AUC_UNITS)
  switch(base,
         "Cmax" = OBS_CONC_UNITS,
         "Tmax" = , "HalfLife" = OBS_TIME_UNITS,
         "F_Bioavailability" = OBS_F_UNITS,
         "Vd" = if (key == "Vd") c("L/kg", "mL/kg") else c("L", "mL"),
         "CL" = {
           per_kg <- (key == "CL") == identical(cl_unit, "L/h/kg")
           if (per_kg) c("L/h/kg", "mL/min/kg") else c("L/h", "mL/min", "L/min", "mL/h")
         },
         character(0))
}

# Matching observed-parameter input id in sidebar section 4 (used to pre-fill)
sec4_id <- function(key) {
  if (grepl("^AUCwin_", key)) return(sub("^AUCwin_", "aucwin_", key))
  switch(key, "Cmax" = "cmax", "Tmax" = "tmax", "AUC0_last" = "auc0_last", "AUC0_24" = "auc0_24",
         "AUCinf" = "aucinf", "AUCtau_first" = "auctau_first", "AUCtau_last" = "auctau_last",
         "HalfLife" = "halflife", "F_Bioavailability" = "f_bio", "Vd" = "vd", "Vd_L" = "vd",
         "CL" = "cl", "CL_alt" = "cl", NA_character_)
}

# Default acceptance window (paper: 0.80-1.25 for AUC and Cmax, 0.67-1.50 for t1/2)
eval_default_window <- function(key) if (key == "HalfLife") c(0.67, 1.5) else c(0.8, 1.25)

# Observed mean and variance on the log scale from what a study reports.
# value, v1, v2 are already in the reported model units. Log-normal distribution assumed.
eval_obs_logstats <- function(value, metric, vtype, v1, v2, n_obs) {
  out <- list(mlog = NA_real_, vlog = NA_real_, note = "")
  if (!is.finite(value) || value <= 0) { out$note <- "no observed value"; return(out) }
  ok1 <- !is.null(v1) && is.finite(v1) && v1 > 0
  ok2 <- !is.null(v2) && is.finite(v2) && v2 > 0
  cv2_from_sd <- function(sdv) {
    r <- sdv / value
    if (identical(metric, "Mean")) r^2 else (-1 + sqrt(1 + 4 * r^2)) / 2   # SD around a GM/median: solve CV^2 (1 + CV^2) = (SD/GM)^2
  }
  tq <- function(level) if (is.finite(n_obs) && n_obs > 1) qt(1 - (1 - level) / 2, n_obs - 1) else NA_real_
  vlog <- switch(vtype,
                 "none" = NA_real_,
                 "gcv"  = if (ok1) log1p((v1 / 100)^2) else NA_real_,
                 "acv"  = if (ok1) log1p((v1 / 100)^2) else NA_real_,
                 "gsd"  = if (ok1 && v1 > 1) log(v1)^2 else NA_real_,
                 "sd"   = if (ok1) log1p(cv2_from_sd(v1)) else NA_real_,
                 "ci90g" = , "ci95g" = {
                   lvl <- if (vtype == "ci90g") 0.90 else 0.95
                   if (ok1 && ok2 && v2 > v1 && is.finite(tq(lvl))) (log(v2 / v1) / (2 * tq(lvl)) * sqrt(n_obs))^2 else NA_real_
                 },
                 "ci90a" = , "ci95a" = {
                   lvl <- if (vtype == "ci90a") 0.90 else 0.95
                   if (ok1 && ok2 && v2 > v1 && is.finite(tq(lvl))) log1p(cv2_from_sd((v2 - v1) / (2 * tq(lvl)) * sqrt(n_obs))) else NA_real_
                 },
                 "range" = {
                   # Approximation (not part of the published method): SD on the log scale from the range,
                   # Wan et al. 2014, SD ~ (ln max - ln min) / xi(n), xi(n) = 2 * qnorm((n - 0.375) / (n + 0.25))
                   if (ok1 && ok2 && v2 > v1 && is.finite(n_obs) && n_obs >= 2) {
                     xi <- 2 * qnorm((n_obs - 0.375) / (n_obs + 0.25))
                     (log(v2 / v1) / xi)^2
                   } else NA_real_
                 },
                 NA_real_)
  if (!is.finite(vlog)) {
    out$note <- if (vtype == "none") "no variability data" else "variability could not be calculated (check values and n)"
    return(out)
  }
  out$vlog <- vlog
  out$mlog <- if (identical(metric, "Mean")) log(value) - vlog / 2 else log(value)
  notes <- c(
    switch(vtype, "gcv" = "geometric CV", "acv" = "arithmetic CV converted (log-normal)",
           "gsd" = "geometric SD", "sd" = "SD converted (log-normal)",
           "ci90g" = "from 90% CI of GM", "ci95g" = "from 95% CI of GM",
           "ci90a" = "from 90% CI of mean (log-normal)", "ci95a" = "from 95% CI of mean (log-normal)",
           "range" = "from range: approximation (Wan et al. 2014), not part of the published method"),
    if (identical(metric, "Mean")) "arithmetic mean converted to GM (log-normal)" else NULL,
    if (identical(metric, "Median")) "median used as GM (log-normal)" else NULL)
  out$note <- paste(notes, collapse = "; ")
  out
}

# Group-level CI of the GMR (Welch-type t, equation 2 of the paper)
gld_ci <- function(mlog_p, vlog_p, n_p, mlog_o, vlog_o, n_o, level = 0.90) {
  a <- vlog_o / n_o; b <- vlog_p / n_p
  se <- sqrt(a + b)
  nu <- (a + b)^2 / (a^2 / (n_o - 1) + b^2 / (n_p - 1))
  t  <- qt(1 - (1 - level) / 2, nu)
  gmr <- exp(mlog_p - mlog_o)
  c(GMR = gmr, Lower = gmr * exp(-t * se), Upper = gmr * exp(t * se), df = nu)
}

# Nicely formatted reference box (used on both evaluation tabs)
eval_reference_box <- function() {
  div(class = "ref-box",
      div(class = "ref-title", icon("book-open"), " Method reference"),
      p(class = "ref-lead",
        "Confidence interval of the predicted-to-observed geometric mean ratio, group-level data (G-LD) approach, as proposed by:"),
      p(class = "ref-cite",
        "van Borselen MD, Sluijterman LA\u00c6, Greupink R, de Wildt SN. ",
        "Towards More Robust Evaluation of the Predictive Performance of Physiologically Based Pharmacokinetic Models: ",
        "Using Confidence Intervals to Support Use of Model-Informed Dosing in Clinical Care. ",
        tags$em("Clin Pharmacokinet."), " 2024;63(3):343-355. ",
        tags$a(href = "https://doi.org/10.1007/s40262-023-01326-3", target = "_blank", "doi:10.1007/s40262-023-01326-3")),
      p(class = "ref-links",
        tags$a(href = "https://github.com/LaurensSluyterman/PBPK-evaluation", target = "_blank", icon("github"), " Original implementation (GitHub)")))
}

# Population mean + 2.5/97.5th percentiles from GetProfileStats_DB
pop_stats_df <- function(stats_raw) {
  clean_names <- gsub("[^0-9.]", "", colnames(stats_raw))
  times_vec <- suppressWarnings(as.numeric(clean_names))
  valid_cols <- !is.na(times_vec)
  clean_df <- data.frame(
    Time = times_vec[valid_cols],
    Predicted = as.numeric(stats_raw[1, valid_cols]),
    Lower = as.numeric(stats_raw[2, valid_cols]),
    Upper = as.numeric(stats_raw[3, valid_cols])
  )
  clean_df[!is.na(clean_df$Time) & !is.na(clean_df$Predicted), ]
}

# Compact row for one observed PK parameter: value | unit | metric (labels shown once in a header row)
# Compact row for one observed PK parameter: name on top, then value | unit | metric on one line
METRIC_CHOICES <- c("Geo mean" = "Geometric Mean", "Mean" = "Mean", "Median" = "Median")
obs_row <- function(id, label, units, selected_unit, metric_selected = "Geometric Mean", value = NA) {
  div(class = "obs-row",
      div(class = "obs-name", label),
      layout_columns(
        col_widths = c(4, 4, 4), gap = "6px",
        numericInput(paste0("obs_", id), NULL, value = value),
        selectInput(paste0("unit_", id), NULL, choices = units, selected = selected_unit),
        selectInput(paste0("metric_", id), NULL, choices = METRIC_CHOICES, selected = metric_selected)
      ))
}
obs_header <- function(title) {
  tagList(
    div(class = "obs-group", title),
    layout_columns(col_widths = c(4, 4, 4), gap = "6px", class = "obs-head",
                   span("Value"), span("Unit"), span("Metric"))
  )
}

APP_CSS <- "
  .bslib-sidebar-layout > .sidebar { background-color: #f4f7f9; }
  .sidebar .form-label, .sidebar label { font-size: 0.82rem; font-weight: 600; color: #2c3e50; margin-bottom: 2px; }
  .sidebar .form-group, .sidebar .shiny-input-container { margin-bottom: 8px; }
  .sidebar .form-control, .sidebar .selectize-input { font-size: 0.82rem; min-height: 32px; padding-top: 4px; padding-bottom: 4px; }
  .sidebar .help-block, .sidebar .form-text { font-size: 0.74rem; color: #6c7a89; margin-top: -4px; margin-bottom: 8px; }
  .sidebar .accordion-button { font-weight: 600; font-size: 0.9rem; padding: 10px 14px; }
  .sidebar .accordion-button:not(.collapsed) { background-color: #e3eef4; color: #156790; }
  .sidebar .accordion-body { padding: 10px 12px; }
  .sub-head { font-size: 0.78rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.04em;
              color: #156790; border-bottom: 1px solid #d5e2ea; margin: 10px 0 6px 0; padding-bottom: 2px; }
  .obs-group { font-size: 0.78rem; font-weight: 700; color: #156790; margin: 10px 0 2px 0; }
  .obs-head span { font-size: 0.7rem; color: #6c7a89; text-transform: uppercase; }
  .obs-row { margin-bottom: 2px; }
  .obs-row .obs-name { font-size: 0.78rem; font-weight: 600; color: #2c3e50; margin-bottom: 1px; }
  .obs-row .shiny-input-container { margin-bottom: 4px; width: 100%; }
  .obs-row .form-control, .obs-row .selectize-input { height: 32px; min-height: 32px; white-space: nowrap; overflow: hidden; }
  .run-box { border-top: 1px solid #d5e2ea; padding-top: 10px; margin-top: 4px; }
  .card-header { font-weight: 600; color: #156790; }
  .ref-box { border-left: 4px solid #156790; background: #f4f8fb; border-radius: 6px; padding: 12px 16px; margin-top: 14px; }
  .ref-title { font-weight: 700; color: #156790; font-size: 0.9rem; margin-bottom: 4px; }
  .ref-lead { font-size: 0.8rem; color: #5a6b7b; margin-bottom: 4px; }
  .ref-cite { font-size: 0.85rem; color: #2c3e50; margin-bottom: 4px; line-height: 1.45; }
  .ref-links { font-size: 0.8rem; margin-bottom: 0; }
  .eval-intro { font-size: 0.85rem; color: #2c3e50; }
  .eval-head { border-bottom: 2px solid #d5e2ea; margin-top: 6px; padding-bottom: 2px; }
  .eval-head span { font-size: 0.7rem; font-weight: 700; color: #6c7a89; text-transform: uppercase; }
  .eval-topbar { background: #f4f8fb; border-radius: 6px; padding: 8px 12px 0 12px; margin-bottom: 8px; }
  .eval-topbar label { font-size: 0.8rem; font-weight: 600; }
  .eval-help summary { cursor: pointer; font-size: 0.82rem; font-weight: 600; color: #156790; margin-top: 30px; }
  .eval-help p { font-size: 0.78rem; color: #5a6b7b; margin-top: 4px; }
  .eval-row .form-control, .eval-row .selectize-input { font-size: 0.8rem; min-height: 30px; height: 30px; padding-top: 3px; padding-bottom: 3px; }
  .eval-win { margin-top: 10px; }
  .eval-win summary { cursor: pointer; font-size: 0.82rem; font-weight: 600; color: #156790; }
  .eval-win .shiny-input-container { margin-bottom: 2px; width: 100%; }
  .eval-win .form-control { font-size: 0.8rem; height: 30px; }
  .eval-win .win-name { font-size: 0.8rem; font-weight: 600; padding-top: 5px; }
  .eval-row { border-bottom: 1px solid #eef2f5; padding-top: 4px; }
  .eval-row .shiny-input-container { margin-bottom: 4px; width: 100%; }
  .eval-row .eval-name { font-weight: 600; font-size: 0.82rem; color: #2c3e50; padding-top: 4px; line-height: 1.1; }
  .eval-row .eval-name small { display: block; font-weight: 400; font-size: 0.72rem; color: #6c7a89; }
"

# ==============================================================================
# UI
# ==============================================================================
ui <- page_sidebar(
  title = div(icon("capsules"), "Simcyp Workspace Simulator",
              span("by Gijs Libeton, November 2026", style = "font-size: 0.8rem; opacity: 0.75; margin-left: 8px;")),
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#156790"),
  tags$head(tags$style(HTML(APP_CSS))),
  
  sidebar = sidebar(
    width = 420,
    
    accordion(
      id = "sidebar_acc", multiple = TRUE, open = c("1. Workspace & simulation", "2. PK extraction"),
      
      # ---------------------------------------------------------------- 1
      accordion_panel(
        "1. Workspace & simulation", icon = icon("flask"),
        fileInput("workspace_upload", "Simcyp workspace (.wksz)", accept = c(".wksz")),
        selectInput("sampling_type", "Sampling site (as set in the workspace)",
                    choices = c("Standard (systemic plasma)" = "Standard", "Peripheral sampling" = "Peripheral")),
        selectInput("regimen", "Dosing regimen (as set in the workspace)", choices = c("Single dose", "Multiple dose"))
      ),
      
      # ---------------------------------------------------------------- 2
      accordion_panel(
        "2. PK extraction", icon = icon("chart-line"),
        
        div(class = "sub-head", "AUC windows"),
        selectInput("n_auc_windows", "Number of AUC windows", choices = 0:MAX_AUC_WINDOWS, selected = 1),
        uiOutput("auc_windows_ui"),
        helpText("Any intervals, e.g. 336-342 h and 336-360 h in one run. Empty 'to' = end of the simulation. AUC0-last, AUC0-24 and AUCinf are always reported as well."),
        
        div(class = "sub-head", "Cmax & Tmax"),
        conditionalPanel(
          condition = "input.regimen == 'Single dose'",
          layout_columns(col_widths = c(6, 6),
                         selectInput("src_cmax_single", "Cmax from", choices = c("Simcyp (dose)" = "First dose", "Window (from-to)" = "Study window")),
                         selectInput("src_tmax_single", "Tmax from", choices = c("Simcyp (dose)" = "First dose", "Window (from-to)" = "Study window")))
        ),
        conditionalPanel(
          condition = "input.regimen == 'Multiple dose'",
          layout_columns(col_widths = c(6, 6),
                         selectInput("src_cmax", "Cmax from", choices = c("Window (from-to)" = "Study window", "First dose", "Last dose")),
                         selectInput("src_tmax", "Tmax from", choices = c("Window (from-to)" = "Study window", "First dose", "Last dose")))
        ),
        conditionalPanel(
          condition = "(input.regimen == 'Multiple dose' && (input.src_cmax == 'Study window' || input.src_tmax == 'Study window')) || (input.regimen == 'Single dose' && (input.src_cmax_single == 'Study window' || input.src_tmax_single == 'Study window'))",
          layout_columns(col_widths = c(6, 6),
                         numericInput("win_from", "Window from (h)", value = 0, min = 0, step = 1),
                         numericInput("study_end", "Window to (h)", value = NA, min = 0, step = 1)),
          helpText("Any interval, e.g. 336-342 h. Empty 'to' = end of the simulation. Tmax is then reported as absolute simulation time.")
        ),
        conditionalPanel(
          condition = "input.regimen == 'Multiple dose'",
          helpText("Multiple dose also reports AUCtau of the first and last dosing interval; AUCinf and HalfLife come from the first dose.")
        ),
        
        div(class = "sub-head", "Clearance"),
        uiOutput("cl_basis_ui"),
        layout_columns(col_widths = c(6, 6),
                       selectInput("cl_type", "CL type",
                                   choices = c("CL/F (apparent)" = "apparent", "CL (systemic, x F)" = "systemic")),
                       selectInput("cl_unit", "CL unit", choices = c("L/h", "L/h/kg"))),
        helpText("CL = Dose / the AUC chosen above, per individual. Use Dose / AUCinf for a single dose and Dose / AUCtau of the last interval at steady state. For oral doses this is the apparent CL/F; 'systemic' multiplies by each individual's F (IV: both the same). mg/kg doses are converted with each individual's body weight.")
      ),
      
      # ---------------------------------------------------------------- 3
      accordion_panel(
        "3. Observed concentrations (optional)", icon = icon("table"),
        helpText("Without a CSV the app still simulates, plots the prediction and extracts all PK parameters."),
        selectInput("data_input_type", "Data input type", choices = c("Combined Data", "Individual Data")),
        conditionalPanel(
          condition = "input.data_input_type == 'Combined Data'",
          uiOutput("csv_upload_ui")
        ),
        conditionalPanel(
          condition = "input.data_input_type == 'Individual Data'",
          selectInput("num_indiv_files", "Number of individual CSVs", choices = 0:25, selected = 0),
          uiOutput("indiv_csv_ui")
        ),
        div(class = "sub-head", "Units in the CSV"),
        layout_columns(col_widths = c(6, 6),
                       selectInput("time_unit", "Time", choices = c("Hours", "Minutes", "Days")),
                       selectInput("conc_unit", "Concentration", choices = c("ng/mL", "ng/L", "\u00b5g/mL", "\u00b5g/L", "mg/mL", "mg/L", "\u00b5Mol/L", "nMol/L"))),
        helpText("Molar units (\u00b5Mol/L, nMol/L) are converted with the substrate molecular weight read from the workspace when the simulation runs; until then the Data Preview shows them as empty."),
        actionButton("update_units", "Apply unit changes", icon = icon("rotate"), class = "btn-outline-secondary btn-sm", width = "100%")
      ),
      
      # ---------------------------------------------------------------- 4
      accordion_panel(
        "4. Observed PK parameters (optional)", icon = icon("list-check"),
        helpText("Enter values in the unit used in the study; they are converted before Pred/Obs ratios are calculated."),
        
        obs_header("Concentration & time"),
        obs_row("cmax", "Cmax", OBS_CONC_UNITS, "mg/L"),
        obs_row("tmax", "Tmax", OBS_TIME_UNITS, "h", metric_selected = "Median"),
        
        obs_header("Exposure"),
        obs_row("auc0_last", "AUC0-last", OBS_AUC_UNITS, "mg.h/L"),
        obs_row("auc0_24", "AUC0-24", OBS_AUC_UNITS, "mg.h/L"),
        uiOutput("obs_auc_windows_ui"),
        obs_row("aucinf", "AUCinf", OBS_AUC_UNITS, "mg.h/L"),
        conditionalPanel(
          condition = "input.regimen == 'Multiple dose'",
          obs_row("auctau_first", "AUCtau first", OBS_AUC_UNITS, "mg.h/L"),
          obs_row("auctau_last", "AUCtau last", OBS_AUC_UNITS, "mg.h/L")
        ),
        
        obs_header("Disposition"),
        obs_row("halflife", "HalfLife", OBS_TIME_UNITS, "h"),
        obs_row("f_bio", "F", OBS_F_UNITS, "fraction"),
        obs_row("vd", "Vd", OBS_VD_UNITS, "L"),
        obs_row("cl", "CL or CL/F (type chosen under 2)", OBS_CL_UNITS, "L/h"),
        helpText("Each AUC window is compared with the matching window set under 2. Observed CL is compared with the CL type and basis chosen under 2. The Pred/Obs ratio uses the metric chosen here (Geo mean vs geometric mean, Mean vs mean, Median vs median). Molar units use the substrate molecular weight read from the workspace.")
      )
    ),
    
    div(class = "run-box",
        textInput("plot_title_suffix", "Plot title suffix (optional, e.g. '8 mg IV')", value = ""),
        actionButton("run_sim", "Run simulation & generate plots", icon = icon("play"), class = "btn-primary", width = "100%"),
        actionButton("clear_results", "Clear output, plots & observed data", icon = icon("trash"), class = "btn-outline-danger btn-sm mt-2", width = "100%")
    )
  ),
  
  navset_card_tab(
    nav_panel("Plots",
              layout_columns(
                col_widths = c(6, 6, 6, 6),
                card(
                  card_header("Time-Course Overlay (Linear)", downloadButton("download_time", "Save PNG", class = "btn-sm py-0", style = "float: right;")),
                  plotOutput("time_plot", height = "450px")
                ),
                card(
                  card_header("Time-Course Overlay (Log-Scale)", downloadButton("download_time_log", "Save PNG", class = "btn-sm py-0", style = "float: right;")),
                  plotOutput("time_plot_log", height = "450px")
                ),
                card(
                  card_header("Goodness of Fit (Pop Mean)", downloadButton("download_gof", "Save PNG", class = "btn-sm py-0", style = "float: right;")),
                  plotOutput("gof_plot", height = "450px")
                ),
                card(
                  card_header("Predicted vs. Observed Ratio", downloadButton("download_forest", "Save PNG", class = "btn-sm py-0", style = "float: right;")),
                  plotOutput("forest_plot", height = "450px")
                )
              )
    ),
    nav_panel("PK Parameters",
              card(
                card_header(
                  "Summarized Extracted PK Parameters (N=100)",
                  downloadButton("download_pk", "Save CSV", class = "btn-sm py-0", style = "float: right;")
                ),
                div(style = "overflow-x: auto;", DT::DTOutput("pk_table"))
              )
    ),
    nav_panel("CI and CV of PK Parameters",
              card(
                card_header(
                  "Variability of the Extracted PK Parameters (N=100)",
                  downloadButton("download_ci", "Save CSV", class = "btn-sm py-0", style = "float: right;")
                ),
                helpText("Arithmetic mean with SD, CV% and 95% CI of the mean (t-distribution); geometric mean with geometric CV% (sqrt(exp(SD(ln x)^2) - 1)) and 95% CI of the geometric mean; 5th and 95th percentiles of the 100 individuals."),
                div(style = "overflow-x: auto;", DT::DTOutput("ci_table"))
              )
    ),
    nav_panel("Model evaluation input",
              card(
                fill = FALSE,
                card_header("Observed study data for the confidence-interval method"),
                card_body(
                  fillable = FALSE,
                  div(class = "eval-topbar",
                      layout_columns(col_widths = c(3, 3, 6), gap = "12px",
                                     numericInput("eval_n_obs", "Subjects in the study (n)", value = NA, min = 2, step = 1),
                                     numericInput("eval_ci_level", "Confidence level (%)", value = 90, min = 50, max = 99.9, step = 1),
                                     tags$details(class = "eval-help",
                                                  tags$summary(icon("circle-question"), " How to fill in"),
                                                  p("Enter the study's result as reported in the paper; values from sidebar section 4 are pre-filled after a run. ",
                                                    "Pick how variability is reported; the app converts it to the log-scale variance (log-normal assumed). ",
                                                    "CV% in percent (e.g. 36); SD and CI bounds in the same unit as the observed value. ",
                                                    "Rows without an observed value or variability are skipped."),
                                                  p("'Range (min - max)' is converted with the approximation of Wan X, Wang W, Liu J, Tong T. ",
                                                    tags$em("BMC Med Res Methodol."), " 2014;14:135 (on the log scale). This is an extension, not part of the published CI method, ",
                                                    "which was proposed for AUC, Cmax and t1/2; use results for Tmax or range-based rows with care.")))),
                  uiOutput("eval_input_ui"),
                  eval_reference_box()
                )
              )
    ),
    nav_panel("Model evaluation (CI method)",
              card(
                fill = FALSE,
                card_header(
                  "Predicted-to-observed geometric mean ratio with confidence interval",
                  div(style = "float: right;",
                      downloadButton("download_eval_png", "Save PNG", class = "btn-sm py-0"),
                      downloadButton("download_eval", "Save CSV", class = "btn-sm py-0"))
                ),
                card_body(
                  fillable = FALSE,
                  uiOutput("eval_status_ui"),
                  plotOutput("eval_plot", height = "auto"),
                  div(style = "overflow-x: auto; margin-top: 10px;", DT::DTOutput("eval_table")),
                  eval_reference_box()
                )
              )
    ),
    nav_panel("Data Preview", tableOutput("data_table")),
    nav_panel("System Logs", verbatimTextOutput("logs"))
  )
)

# ==============================================================================
# Server
# ==============================================================================
server <- function(input, output, session) {
  
  rv <- reactiveValues(
    raw_obs_data = NULL,
    obs_data_combined = NULL,
    obs_data_indiv = NULL,
    obs_data = NULL,
    raw_indiv_data = NULL,
    indiv_data = NULL,
    pred_gof = NULL,
    pred_gof_indiv = NULL,
    pred_full = NULL,
    forest_data = NULL,
    pk_data = NULL,
    current_db = NULL,
    logs = c("System Initialized. Awaiting workspace, data upload, and simulation run...")
  )
  
  log_msg <- function(msg) { rv$logs <- c(rv$logs, paste(Sys.time(), "-", msg)) }
  
  pull_population_stats <- function(conn, cmpd_id, profile_id = ProfileID$Csys) {
    stats_raw <- GetProfileStats_DB(profile_id, cmpd_id, Inhibition=FALSE, Trial=FALSE, Upper=97.5, Lower=2.5, conn=conn)
    log_msg(sprintf("Profile statistics rows: %s", paste(rownames(stats_raw)[1:min(3, nrow(stats_raw))], collapse = ", ")))
    pop_stats_df(stats_raw)
  }
  
  # ---- Dynamic AUC windows (settings and matching observed inputs)
  n_auc_win <- reactive({
    n <- suppressWarnings(as.integer(input$n_auc_windows))
    if (length(n) == 0 || is.na(n)) 0L else n
  })
  output$auc_windows_ui <- renderUI({
    n <- n_auc_win()
    if (n == 0) return(NULL)
    tagList(lapply(seq_len(n), function(k) {
      f <- isolate(input[[paste0("auc_from_", k)]]); t <- isolate(input[[paste0("auc_to_", k)]])
      layout_columns(col_widths = c(6, 6), gap = "6px",
                     numericInput(paste0("auc_from_", k), sprintf("Window %d from (h)", k), value = if (is.null(f)) 0 else f, min = 0, step = 1),
                     numericInput(paste0("auc_to_", k), sprintf("Window %d to (h)", k), value = if (is.null(t)) NA else t, min = 0, step = 1))
    }))
  })
  output$obs_auc_windows_ui <- renderUI({
    n <- n_auc_win()
    if (n == 0) return(NULL)
    tagList(lapply(seq_len(n), function(k) {
      id <- paste0("aucwin_", k)
      v <- isolate(input[[paste0("obs_", id)]]); u <- isolate(input[[paste0("unit_", id)]]); m <- isolate(input[[paste0("metric_", id)]])
      obs_row(id, sprintf("AUC window %d", k), OBS_AUC_UNITS,
              if (is.null(u)) "mg.h/L" else u, if (is.null(m)) "Geometric Mean" else m, if (is.null(v)) NA else v)
    }))
  })
  # ---- CL basis: which AUC the clearance is based on (depends on regimen and AUC windows)
  cl_basis_choices <- reactive({
    if (identical(input$regimen, "Multiple dose")) {
      return(c("Dose / AUCtau, last dosing interval (steady state)" = "AUCtau_last",
               "Dose / AUCtau, first dosing interval" = "AUCtau_first",
               "Dose / AUCinf, first dose" = "AUCinf"))
    }
    n <- n_auc_win()
    win <- character(0)
    if (n > 0) {
      win <- paste0("AUCwin_", seq_len(n))
      names(win) <- vapply(seq_len(n), function(k) {
        f <- input[[paste0("auc_from_", k)]]; t <- input[[paste0("auc_to_", k)]]
        sprintf("Dose / AUC window %d (%s-%s h)", k,
                if (is.null(f) || is.na(f)) "0" else format(f), if (is.null(t) || is.na(t)) "end" else format(t))
      }, "")
    }
    c("Dose / AUCinf" = "AUCinf",
      "Dose / AUC0-last (0 h to end of simulation)" = "AUC0_last",
      "Dose / AUC0-24" = "AUC0_24",
      win)
  })
  output$cl_basis_ui <- renderUI({
    ch  <- cl_basis_choices()
    sel <- isolate(input$cl_basis)
    if (is.null(sel) || !sel %in% ch) sel <- unname(ch[1])
    selectInput("cl_basis", "CL basis (AUC used)", choices = ch, selected = sel)
  })
  outputOptions(output, "cl_basis_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "auc_windows_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "obs_auc_windows_ui", suspendWhenHidden = FALSE)
  
  clear_outputs <- function() {
    rv$ci_data <- NULL
    rv$eval_pred <- NULL
    rv$pred_full <- NULL
    rv$pred_gof <- NULL
    rv$pred_gof_indiv <- NULL
    rv$forest_data <- NULL
    rv$pk_data <- NULL
    rv$site_label <- NULL
  }
  
  # CSV upload widget is re-created on 'Clear' so the file name disappears and the same file can be loaded again
  csv_widget_key <- reactiveVal(0)
  output$csv_upload_ui <- renderUI({
    csv_widget_key()
    fileInput("csv_upload", "Mean observed data (CSV)", accept = ".csv")
  })
  outputOptions(output, "csv_upload_ui", suspendWhenHidden = FALSE)
  
  observeEvent(input$clear_results, {
    clear_outputs()
    # Remove all observed concentration data (combined CSV and individual CSVs)
    rv$raw_obs_data <- NULL
    rv$obs_data_combined <- NULL
    rv$raw_indiv_data <- NULL
    rv$indiv_data <- NULL
    rv$obs_data_indiv <- NULL
    rv$obs_data <- NULL
    updateSelectInput(session, "num_indiv_files", selected = 0)
    csv_widget_key(csv_widget_key() + 1)
    log_msg("Output, plots and observed concentration data cleared (the next run extracts PK parameters only, unless a new CSV is uploaded).")
  })
  
  observe({
    req(rv$obs_data, rv$pred_full)
    gof_interp <- approx(x = rv$pred_full$Time, y = rv$pred_full$Predicted, xout = rv$obs_data$Time_h, rule = 2, ties = mean)
    rv$pred_gof <- data.frame(Time = gof_interp$x, Predicted = gof_interp$y)
  })
  
  observe({
    req(rv$indiv_data, rv$pred_full)
    gof_interp_indiv <- approx(x = rv$pred_full$Time, y = rv$pred_full$Predicted, xout = rv$indiv_data$Time_h, rule = 2, ties = mean)
    rv$pred_gof_indiv <- data.frame(Time = gof_interp_indiv$x, Predicted = gof_interp_indiv$y, Observed = rv$indiv_data$Conc_mgL)
  })
  
  observeEvent(input$data_input_type, {
    if (input$data_input_type == "Combined Data") {
      rv$obs_data <- rv$obs_data_combined
    } else {
      rv$obs_data <- rv$obs_data_indiv
    }
    clear_outputs()
  })
  
  observeEvent(input$csv_upload, {
    req(input$csv_upload)
    tryCatch({
      raw_df <- read.csv(input$csv_upload$datapath, header = FALSE)
      raw_df[[1]] <- suppressWarnings(as.numeric(as.character(raw_df[[1]])))
      raw_df[[2]] <- suppressWarnings(as.numeric(as.character(raw_df[[2]])))
      raw_df <- raw_df[!is.na(raw_df[[1]]) & !is.na(raw_df[[2]]), ]
      
      if (ncol(raw_df) >= 2) colnames(raw_df)[1:2] <- c("Time", "Concentration")
      
      rv$raw_obs_data <- raw_df
      rv$obs_data_combined <- standardize_data(raw_df, input$time_unit, input$conc_unit, rv$mw_used)
      log_msg(sprintf("Successfully loaded %s valid data rows from Combined CSV.", nrow(raw_df)))
      
      if (input$data_input_type == "Combined Data") rv$obs_data <- rv$obs_data_combined
    }, error = function(e) { log_msg(paste("Error loading CSV:", e$message)) })
  })
  
  observeEvent(input$update_units, {
    if (input$data_input_type == "Combined Data" && !is.null(rv$raw_obs_data)) {
      rv$obs_data_combined <- standardize_data(rv$raw_obs_data, input$time_unit, input$conc_unit, rv$mw_used)
      rv$obs_data <- rv$obs_data_combined
      log_msg("Combined Data Units updated.")
    } else if (input$data_input_type == "Individual Data" && !is.null(rv$raw_indiv_data)) {
      tmp_indiv <- standardize_data(rv$raw_indiv_data, input$time_unit, input$conc_unit, rv$mw_used)
      rv$indiv_data <- tmp_indiv
      
      mean_df <- tmp_indiv %>%
        mutate(Time_bin = round(Time_h, 1)) %>%
        group_by(Time_bin) %>%
        summarize(Time_h = mean(Time_h, na.rm = TRUE), Conc_mgL = mean(Conc_mgL, na.rm = TRUE), .groups = 'drop') %>%
        arrange(Time_h) %>%
        select(Time_h, Conc_mgL)
      
      rv$obs_data_indiv <- mean_df
      rv$obs_data <- rv$obs_data_indiv
      log_msg("Individual Data Units updated.")
    }
  })
  
  output$indiv_csv_ui <- renderUI({
    n <- as.numeric(input$num_indiv_files)
    if (n > 0) {
      tagList(
        accordion(
          accordion_panel(
            "Individual Data Uploads",
            checkboxInput("show_indiv", "Display Individual Data Points on Plots", value = TRUE),
            actionButton("clear_indiv", "Clear Individual Data", class = "btn-outline-danger btn-sm mb-3", width = "100%"),
            hr(),
            lapply(1:n, function(i) {
              fileInput(paste0("indiv_csv_", i), paste("Upload Individual CSV", i), accept = ".csv")
            })
          )
        )
      )
    }
  })
  
  observeEvent(input$clear_indiv, {
    updateSelectInput(session, "num_indiv_files", selected = 0)
    rv$raw_indiv_data <- NULL
    rv$indiv_data <- NULL
    rv$obs_data_indiv <- NULL
    if (input$data_input_type == "Individual Data") rv$obs_data <- NULL
    log_msg("Manual reset: Individual data points cleared.")
  })
  
  observe({
    n <- as.numeric(input$num_indiv_files)
    if (is.na(n) || n == 0) return()
    
    indiv_list <- list()
    for (i in 1:n) {
      file_input <- input[[paste0("indiv_csv_", i)]]
      if (!is.null(file_input)) {
        raw_df <- read.csv(file_input$datapath, header = FALSE)
        raw_df[[1]] <- suppressWarnings(as.numeric(as.character(raw_df[[1]])))
        raw_df[[2]] <- suppressWarnings(as.numeric(as.character(raw_df[[2]])))
        raw_df <- raw_df[!is.na(raw_df[[1]]) & !is.na(raw_df[[2]]), ]
        
        if(nrow(raw_df) > 0) {
          colnames(raw_df)[1:2] <- c("Time", "Concentration")
          raw_df$Subject <- paste("Subj", i)
          indiv_list[[i]] <- raw_df
        }
      }
    }
    
    if (length(indiv_list) > 0) {
      tmp_raw <- do.call(rbind, indiv_list)
      rv$raw_indiv_data <- tmp_raw
      
      tmp_indiv <- standardize_data(tmp_raw, input$time_unit, input$conc_unit, rv$mw_used)
      rv$indiv_data <- tmp_indiv
      
      mean_df <- tmp_indiv %>%
        mutate(Time_bin = round(Time_h, 1)) %>%
        group_by(Time_bin) %>%
        summarize(Time_h = mean(Time_h, na.rm = TRUE), Conc_mgL = mean(Conc_mgL, na.rm = TRUE), .groups = 'drop') %>%
        arrange(Time_h) %>%
        select(Time_h, Conc_mgL)
      
      rv$obs_data_indiv <- mean_df
      if (input$data_input_type == "Individual Data") rv$obs_data <- rv$obs_data_indiv
    }
  })
  
  output$data_table <- renderTable({ rv$obs_data })
  output$logs <- renderText({ paste(rv$logs, collapse = "\n") })
  
  # Re-standardise raw observed data (used when the MW is typed or read from the workspace)
  rebuild_obs_data <- function(mw) {
    if (!is.null(rv$raw_obs_data)) {
      rv$obs_data_combined <- standardize_data(rv$raw_obs_data, input$time_unit, input$conc_unit, mw)
    }
    if (!is.null(rv$raw_indiv_data)) {
      tmp_indiv <- standardize_data(rv$raw_indiv_data, input$time_unit, input$conc_unit, mw)
      rv$indiv_data <- tmp_indiv
      rv$obs_data_indiv <- tmp_indiv %>%
        mutate(Time_bin = round(Time_h, 1)) %>%
        group_by(Time_bin) %>%
        summarize(Time_h = mean(Time_h, na.rm = TRUE), Conc_mgL = mean(Conc_mgL, na.rm = TRUE), .groups = 'drop') %>%
        arrange(Time_h) %>%
        select(Time_h, Conc_mgL)
    }
    rv$obs_data <- if (input$data_input_type == "Combined Data") rv$obs_data_combined else rv$obs_data_indiv
  }
  
  
  # Plot title: base text plus optional suffix (empty by default)
  make_title <- function(base) {
    s <- trimws(input$plot_title_suffix)
    if (length(s) == 0 || !nzchar(s)) base else paste(base, "|", s)
  }
  
  # ========================================================================
  # ENGINE RUN & DATA EXTRACTION
  # ========================================================================
  observeEvent(input$run_sim, {
    if (is.null(rv$obs_data)) log_msg("No observed concentration data uploaded: simulation and PK extraction only.")
    
    if (is.null(input$workspace_upload)) {
      showNotification("Please upload a Workspace (.wksz) file first.", type = "error", duration = 5)
      return()
    }
    
    log_msg("--- Starting Simulation Process ---")
    clear_outputs()
    
    multi       <- identical(input$regimen, "Multiple dose")
    ch_cl        <- cl_basis_choices()
    cl_basis     <- input$cl_basis
    if (is.null(cl_basis) || !cl_basis %in% ch_cl) cl_basis <- unname(ch_cl[1])
    cl_basis_txt <- names(ch_cl)[match(cl_basis, ch_cl)]
    cl_from      <- if (identical(cl_basis, "AUCtau_last")) "Last dose" else "First dose"   # which dose amount is used
    cl_unit     <- input$cl_unit
    cl_type     <- if (is.null(input$cl_type)) "apparent" else input$cl_type
    use_periph  <- identical(input$sampling_type, "Peripheral")
    pk_src <- if (multi) c(Cmax = input$src_cmax, Tmax = input$src_tmax) else
      c(Cmax = input$src_cmax_single, Tmax = input$src_tmax_single)
    # Cmax/Tmax window (from - to); "Study window" is the internal name of the window option
    use_window <- any(pk_src == "Study window")
    study_end_in <- if (use_window) input$study_end else NA_real_
    win_from_in  <- if (use_window) input$win_from else 0
    
    db_name <- "Shiny_Master_Sim.db"
    rv$current_db <- db_name
    gc()
    
    if (file.exists(db_name)) { try(file.remove(db_name), silent = TRUE) }
    
    withProgress(message = 'Simulation Sequence', value = 0, {
      tryCatch({
        incProgress(0.1, detail = "Loading Uploaded Workspace...")
        
        capture.output({
          suppressMessages({
            Simcyp::Initialise(species = SpeciesID$Human, verbose = FALSE)
            Simcyp::SetWorkspace(input$workspace_upload$datapath)
          })
        })
        
        cmpd_id <- if(!is.null(CompoundID$Substrate)) CompoundID$Substrate else 1L
        
        # ---- Molecular weight: always read from the workspace substrate (before simulating), so molar
        #      observed units (CSV and observed PK parameters) are converted with the correct MW
        ws_mw <- tryCatch(as.numeric(GetCompoundParameter(CompoundParameterID$Mole_Wh, cmpd_id))[1],
                          error = function(e) NA_real_)
        ws_mw_ok <- length(ws_mw) == 1 && is.finite(ws_mw) && ws_mw > 0
        mw_used  <- if (ws_mw_ok) ws_mw else NA_real_
        rv$mw_used <- mw_used
        rv$cl_unit_run <- input$cl_unit
        if (ws_mw_ok) {
          log_msg(sprintf("Molecular weight: %.3f g/mol (read from workspace substrate).", mw_used))
          rebuild_obs_data(mw_used)   # re-convert observed concentrations (needed for molar units)
        } else {
          log_msg("WARNING: the substrate molecular weight could not be read from the workspace.")
        }
        if (is_molar_unit(input$conc_unit) && !is.finite(mw_used)) {
          msg <- "Molar concentration unit selected, but the molecular weight could not be read from the workspace. Choose a mass unit or check the workspace."
          showNotification(msg, type = "error", duration = 8)
          stop(msg)
        }
        
        if (use_window && !is.null(study_end_in) && !is.na(study_end_in) && study_end_in <= 0) {
          stop("Study end must be larger than 0 h (or left empty for the end of the simulation).")
        }
        
        incProgress(0.3, detail = "Engine Simulating (Check Console for Status)...")
        Simulate(database = db_name)
        log_msg(sprintf("Simulation complete. Overwrote database: %s", db_name))
        
        incProgress(0.6, detail = "Extracting Profiles...")
        conn <- RSQLite::dbConnect(RSQLite::SQLite(), db_name)
        tryCatch({
          
          # ---- Dose table (amounts as stored by Simcyp)
          dose_tbl <- tryCatch(RSQLite::dbGetQuery(conn, "SELECT * FROM Doselist"), error = function(e) NULL)
          if (!is.null(dose_tbl)) {
            log_msg(sprintf("Doselist: %d rows | columns: %s", nrow(dose_tbl), paste(names(dose_tbl), collapse = ", ")))
          } else {
            log_msg("Doselist table not found: CL cannot be calculated.")
          }
          
          # ---- Profiles of the sampling site
          #  AUC table / statistics: Csys or CPeripheralFull
          #  Individual full-resolution profile (study window, time-course fallback): CsysFull or CPeripheralFull
          site_name    <- if (use_periph) "Peripheral" else "Systemic (Csys)"
          # Standard sampling: full-resolution CsysFull table (as Simcyp's own sheets and the original app's CL);
          # falls back to Csys if CsysFull gives nothing.
          auc_prof_id <- if (use_periph) ProfileID$CPeripheralFull else {
            t1 <- tryCatch(GetAUCFrom_DB(ProfileID$CsysFull, cmpd_id, individual = 1, conn = conn, allDoses = TRUE),
                           error = function(e) NULL)
            if (!is.null(t1) && is.data.frame(t1) && nrow(t1) > 0) ProfileID$CsysFull else {
              log_msg("CsysFull AUC table not available; Csys AUC table used instead.")
              ProfileID$Csys
            }
          }
          log_msg(sprintf("Simcyp AUC table used: %s", if (use_periph) "CPeripheralFull" else if (identical(auc_prof_id, ProfileID$CsysFull)) "CsysFull" else "Csys"))
          full_prof_id <- if (use_periph) ProfileID$CPeripheralFull else ProfileID$CsysFull
          stats_id     <- if (use_periph) ProfileID$CPeripheralFull else ProfileID$Csys
          
          stats_site <- tryCatch(GetProfileStats_DB(stats_id, cmpd_id, Inhibition = FALSE, Trial = FALSE,
                                                    Upper = 97.5, Lower = 2.5, conn = conn),
                                 error = function(e) { log_msg(paste("GetProfileStats_DB failed (individual profiles used instead):", e$message)); NULL })
          
          need_profiles <- TRUE   # AUC0-24 (and AUC0-last for multiple dose) are calculated from the profile
          p_time <- NULL
          prof_mat <- NULL
          if (need_profiles) {
            prof1 <- tryCatch(get_conc_profile(conn, cmpd_id, 1, full_prof_id),
                              error = function(e) { log_msg(paste("Concentration profile of individual 1 failed:", e$message)); NULL })
            if (!is.null(prof1)) {
              n_time <- length(prof1)
              st_times <- if (use_periph && !is.null(stats_site)) tryCatch(pop_stats_df(stats_site)$Time, error = function(e) NULL) else NULL
              tt <- get_profile_time(conn, n_time, full_prof_id, st_times)
              if (!is.null(tt)) {
                p_time <- tt$time
                prof_mat <- matrix(NA_real_, nrow = N_INDIV, ncol = n_time)
                log_msg(sprintf("%s profile: %d time points (%.2f-%.2f h), time vector from %s.",
                                site_name, n_time, min(p_time), max(p_time), tt$source))
              } else {
                log_msg(sprintf("Profile has %d points, but no time vector of that length was found.", n_time))
              }
            }
            if (use_window && is.null(p_time)) {
              stop("The concentration profile or its time vector could not be read, so the study window cannot be calculated.")
            }
            if (is.null(p_time)) log_msg("WARNING: no concentration profile available: AUC0-24 (and multiple-dose AUC0-last) will be empty.")
          }
          
          # ---- Study window (multiple dose only): 0 h to study end
          study_end <- NA_real_
          win_from  <- 0
          if (use_window) {
            win_from <- if (is.null(win_from_in) || is.na(win_from_in) || win_from_in < 0) 0 else win_from_in
            sim_end <- max(p_time, na.rm = TRUE)
            study_end <- if (is.null(study_end_in) || is.na(study_end_in)) sim_end else study_end_in
            if (study_end > sim_end) {
              log_msg(sprintf("Study end %.2f h is after the end of the simulation; %.2f h used instead.", study_end, sim_end))
              study_end <- sim_end
            }
            if (study_end <= win_from) {
              stop(sprintf("Cmax/Tmax window %s-%s h is not valid: 'to' must be later than 'from'.", format(win_from), format(study_end)))
            }
            log_msg(sprintf("Cmax/Tmax window: %s-%s h.", format(round(win_from, 2)), format(round(study_end, 2))))
          }
          sim_end_t <- if (!is.null(p_time)) max(p_time, na.rm = TRUE) else NA_real_
          # AUC windows (any intervals): from (default 0 h) to (default end of simulation)
          fmt_h <- function(x) format(round(x, 2), trim = TRUE)
          n_win <- isolate(n_auc_win())
          auc_wins <- lapply(seq_len(n_win), function(k) {
            f <- input[[paste0("auc_from_", k)]]; t <- input[[paste0("auc_to_", k)]]
            f_used <- if (is.null(f) || is.na(f) || f < 0) 0 else f
            t_used <- if (is.null(t) || is.na(t)) sim_end_t else min(t, sim_end_t)
            if (!is.null(t) && !is.na(t) && is.finite(sim_end_t) && t > sim_end_t) {
              log_msg(sprintf("AUC window %d end (%.2f h) is after the end of the simulation; %.2f h used instead.", k, t, sim_end_t))
            }
            ok <- is.finite(f_used) && is.finite(t_used) && t_used > f_used
            lab <- if (ok) sprintf("AUC_%s-%s", fmt_h(f_used), fmt_h(t_used)) else sprintf("AUC_window%d_invalid", k)
            if (ok) {
              log_msg(sprintf("AUC window %d: %s-%s h (%s).", k, fmt_h(f_used), fmt_h(t_used), lab))
            } else {
              log_msg(sprintf("WARNING: AUC window %d (%s-%s h) is not valid ('to' must be later than 'from' and within the simulation): left empty.",
                              k, format(f), format(t)))
            }
            list(k = k, key = paste0("AUCwin_", k), from = f_used, to = t_used, ok = ok, label = lab)
          })
          win_keys   <- vapply(auc_wins, function(w) w$key, "")
          win_labels <- make.unique(vapply(auc_wins, function(w) w$label, ""), sep = "_")
          names(win_labels) <- win_keys
          profile_params <- c(PROFILE_PARAMS, win_keys)
          if (is.finite(sim_end_t) && sim_end_t < 24) {
            log_msg(sprintf("WARNING: the simulation ends at %.2f h, so AUC0-24 is only AUC0-%.2f h.", sim_end_t, sim_end_t))
          }
          if (multi) {
            log_msg(sprintf("Multiple dose: Cmax from %s, Tmax from %s%s; AUC0-last, AUC0-24, AUCinf, AUCtau first/last dose reported; CL from the %s (%s).",
                            tolower(pk_src["Cmax"]), tolower(pk_src["Tmax"]),
                            if (use_window) sprintf(" (window %s-%s h, %s profile)", format(round(win_from, 2)), format(round(study_end, 2)), tolower(site_name)) else "",
                            tolower(cl_from), cl_basis_txt))
          } else {
            log_msg(sprintf("Single dose: Cmax from %s, Tmax from %s%s; AUC0-last, AUCinf, HalfLife from Simcyp's AUC table; AUC0-24 from the %s profile; CL = %s.",
                            if (pk_src[["Cmax"]] == "Study window") "window" else "Simcyp",
                            if (pk_src[["Tmax"]] == "Study window") "window" else "Simcyp",
                            if (use_window) sprintf(" (window %s-%s h)", format(round(win_from, 2)), format(round(study_end, 2))) else "",
                            tolower(site_name), cl_basis_txt))
          }
          
          # ---- Per-individual extraction (N = 100)
          incProgress(0.7, detail = sprintf("Extracting PK parameters (N=%d)...", N_INDIV))
          pk_list <- vector("list", N_INDIV)
          f_src <- NA_character_; vd_src <- NA_character_; bw_src <- NA_character_
          n_window <- 0L
          dose_count_warned <- FALSE
          
          route_1  <- get_route(dose_tbl, 1)
          is_iv_ws <- is_iv_route(route_1)
          cl_label <- if (identical(cl_type, "systemic") || is_iv_ws) "CL" else "CL/F"
          log_msg(sprintf("Clearance reported as %s (%s)%s.", cl_label,
                          if (identical(cl_type, "systemic")) "systemic: F x Dose/AUC" else "apparent: Dose/AUC",
                          if (is_iv_ws) "; IV dosing, so CL/F = CL" else ""))
          
          for (i in seq_len(N_INDIV)) {
            # Simcyp per-dose AUC table of the sampling site
            site_all <- tryCatch(GetAUCFrom_DB(auc_prof_id, cmpd_id, individual = i, conn = conn, allDoses = TRUE),
                                 error = function(e) { log_msg(sprintf("    Individual %d: AUC table failed: %s", i, e$message)); NULL })
            site_rows <- control_rows(site_all)
            first_row <- pick_dose_row(site_all, "First dose")
            last_row  <- pick_dose_row(site_all, "Last dose")
            doses     <- get_dose_amounts(dose_tbl, i)
            n_doses   <- length(doses)
            
            if (i == 1) {
              log_msg(paste("AUC table columns:", paste(names(site_all), collapse = ", ")))
              if (!is.null(site_rows) && all(c("StartTime", "EndTime") %in% names(site_rows))) {
                log_msg(paste("AUC table intervals (individual 1):",
                              paste(sprintf("%s-%s h", site_rows$StartTime, site_rows$EndTime), collapse = ", ")))
              }
              if (!is.null(dose_tbl)) {
                log_msg(sprintf("Individual 1: route %s | dose unit %s | number of doses %d",
                                get_route(dose_tbl, 1), get_dose_unit(dose_tbl, 1), n_doses))
              }
            }
            if (!dose_count_warned && n_doses > 0 && ((multi && n_doses == 1) || (!multi && n_doses > 1))) {
              log_msg(sprintf("WARNING: '%s' selected, but the workspace has %d dose(s) per individual. Check the dosing regimen selection.",
                              input$regimen, n_doses))
              dose_count_warned <- TRUE
            }
            
            val <- function(row, nm) if (!is.null(row) && nm %in% names(row)) num_or_na(row[[nm]]) else NA_real_
            rw <- data.frame(Individual = i,
                             Cmax = val(first_row, "Cmax"), Tmax = val(first_row, "Tmax"),
                             AUC0_last = if (multi) NA_real_ else val(first_row, "AUC"),
                             AUC0_24 = NA_real_,
                             AUCinf = val(first_row, "AUCinf"), HalfLife = val(first_row, "HalfLife"))
            for (w in auc_wins) rw[[w$key]] <- NA_real_
            if (multi) {
              rw$AUCtau_first <- val(first_row, "AUC")
              rw$AUCtau_last  <- val(last_row, "AUC")
            }
            
            # Cmax / Tmax from the last dose where chosen (Simcyp AUC table)
            for (nm in names(pk_src)[pk_src == "Last dose"]) rw[[nm]] <- val(last_row, nm)
            
            # Individual full-resolution profile (study window and time-course fallback)
            if (!is.null(prof_mat)) {
              prof <- tryCatch(get_conc_profile(conn, cmpd_id, i, full_prof_id), error = function(e) NULL)
              if (!is.null(prof) && length(prof) == ncol(prof_mat)) {
                prof_mat[i, ] <- prof
                if (use_window) {
                  m <- periph_metrics(p_time, prof, win_from, study_end)
                  for (nm in names(pk_src)[pk_src == "Study window"]) rw[[nm]] <- unname(m[nm])
                  n_window <- n_window + 1L
                }
                rw$AUC0_24 <- unname(periph_metrics(p_time, prof, 0, min(24, max(p_time)))["AUC"])
                for (w in auc_wins) if (w$ok) rw[[w$key]] <- unname(periph_metrics(p_time, prof, w$from, w$to)["AUC"])
                if (multi) rw$AUC0_last <- unname(periph_metrics(p_time, prof, 0, max(p_time))["AUC"])
              } else {
                if (use_window) for (nm in names(pk_src)[pk_src == "Study window"]) rw[[nm]] <- NA_real_
              }
            }
            
            # Body weight, needed for mg/kg <-> mg conversion and Vd in L
            bw <- get_body_weight(i, conn)
            if (is.na(bw_src) && !is.na(bw$source)) bw_src <- bw$source
            
            # CL = Dose / the AUC chosen as CL basis (taken from the values reported above, per individual)
            dose_val <- if (n_doses == 0) NA_real_ else if (identical(cl_from, "Last dose")) doses[n_doses] else doses[1]
            d_unit <- get_dose_unit(dose_tbl, i)
            per_kg <- !is.na(d_unit) && grepl("/\\s*kg", d_unit, ignore.case = TRUE, perl = TRUE)
            dose_mg   <- if (per_kg) dose_val * bw$value else dose_val
            dose_mgkg <- if (per_kg) dose_val else dose_val / bw$value
            cl_dose     <- if (identical(cl_unit, "L/h/kg")) dose_mgkg else dose_mg
            cl_dose_alt <- if (identical(cl_unit, "L/h/kg")) dose_mg else dose_mgkg
            auc_cl <- if (cl_basis %in% names(rw)) num_or_na(rw[[cl_basis]]) else NA_real_
            cl_of  <- function(d) if (is.finite(d) && is.finite(auc_cl) && auc_cl > 0) d / auc_cl else NA_real_
            rw$CL     <- cl_of(cl_dose)
            rw$CL_alt <- cl_of(cl_dose_alt)   # other unit; only shown if the observed CL is given in that unit
            
            # F: not reported for IV; otherwise ADAM result first, then any matching ResultID
            route <- get_route(dose_tbl, i)
            f_val <- if (is_iv_route(route)) NA_real_ else pick_val(tryCatch(GetADAMResults_DB(i, "fBio", compound = cmpd_id, inhibition = FALSE, conn = conn),
                                                                             error = function(e) NA), "First dose")
            if (is_iv_route(route)) {
              if (is.na(f_src)) f_src <- "IV route (F not reported)"
            } else if (!is.na(f_val)) {
              if (is.na(f_src)) f_src <- "GetADAMResults_DB fBio"
            } else {
              r <- try_result(F_RESULT_CANDIDATES, i, cmpd_id, conn, "First dose")
              f_val <- r$value
              if (is.na(f_src) && !is.na(r$source)) f_src <- r$source
            }
            
            # Vd (Vss, L/kg) and, if body weight is available, Vd in L
            r <- try_result(VD_RESULT_CANDIDATES, i, cmpd_id, conn, "First dose")
            vd_val <- r$value
            if (is.na(vd_src) && !is.na(r$source)) vd_src <- r$source
            # Systemic CL = F x Dose/AUC for non-IV doses (Dose/AUC is the apparent CL/F)
            if (identical(cl_type, "systemic") && !is_iv_route(route)) {
              rw$CL     <- if (is.finite(f_val)) rw$CL * f_val else NA_real_
              rw$CL_alt <- if (is.finite(f_val)) rw$CL_alt * f_val else NA_real_
            }
            rw$F_Bioavailability <- f_val
            rw$Vd <- vd_val
            rw$Vd_L <- if (is.finite(vd_val) && is.finite(bw$value)) vd_val * bw$value else NA_real_
            
            if (i == 1) {
              log_msg(sprintf("Individual 1: Cmax %s, Tmax %s h, AUC0-last %s, AUC0-24 %s, AUCinf %s, HalfLife %s h",
                              format(rw$Cmax), format(rw$Tmax), format(rw$AUC0_last), format(rw$AUC0_24), format(rw$AUCinf), format(rw$HalfLife)))
              log_msg(sprintf("Individual 1: CL basis %s (%s = %s mg/L.h): dose %s %s, body weight %s kg, dose used %s %s -> Dose/AUC = %s %s (before any F correction)",
                              cl_basis_txt, cl_basis, format(auc_cl),
                              format(dose_val), ifelse(is.na(d_unit), "(unit unknown)", d_unit),
                              format(bw$value), format(cl_dose), if (identical(cl_unit, "L/h/kg")) "mg/kg" else "mg",
                              format(rw$CL), cl_unit))
              if (!is.na(d_unit) && !grepl("^mg", d_unit, ignore.case = TRUE)) {
                log_msg(sprintf("WARNING: dose unit '%s' is not mg or mg/kg; CL unit is then not %s.", d_unit, cl_unit))
              }
            }
            
            pk_list[[i]] <- rw
          }
          
          raw_pk <- dplyr::bind_rows(Filter(Negate(is.null), pk_list))
          if (nrow(raw_pk) == 0) stop("No individual PK data could be extracted from the database.")
          log_msg(sprintf("Extracted %d of %d individuals. F source: %s | Vd source: %s (L/kg) | body weight source: %s",
                          nrow(raw_pk), N_INDIV,
                          ifelse(is.na(f_src), "none (NA, e.g. non-ADAM model)", f_src),
                          ifelse(is.na(vd_src), "none (NA)", vd_src),
                          ifelse(is.na(bw_src), "not found (Vd_L empty)", bw_src)))
          if (use_window) log_msg(sprintf("Cmax/Tmax window %s-%s h calculated for %d individuals.", format(round(win_from, 2)), format(round(study_end, 2)), n_window))
          
          # ---- Time-course (population mean + 95% interval)
          incProgress(0.85, detail = "Building time-course...")
          pop_profile <- if (!is.null(stats_site)) tryCatch(pop_stats_df(stats_site), error = function(e) NULL) else NULL
          if (!is.null(pop_profile) && nrow(pop_profile) > 1) {
            log_msg(sprintf("Time-course from GetProfileStats_DB (rows: %s).",
                            paste(rownames(stats_site)[1:min(3, nrow(stats_site))], collapse = ", ")))
          } else {
            if (is.null(prof_mat)) {
              # Profiles not loaded yet (standard sampling, single dose): load them now
              prof1 <- tryCatch(get_conc_profile(conn, cmpd_id, 1, full_prof_id), error = function(e) NULL)
              tt <- if (!is.null(prof1)) get_profile_time(conn, length(prof1), full_prof_id) else NULL
              if (!is.null(tt)) {
                p_time <- tt$time
                prof_mat <- matrix(NA_real_, nrow = N_INDIV, ncol = length(p_time))
                for (i in seq_len(N_INDIV)) {
                  prof <- tryCatch(get_conc_profile(conn, cmpd_id, i, full_prof_id), error = function(e) NULL)
                  if (!is.null(prof) && length(prof) == ncol(prof_mat)) prof_mat[i, ] <- prof
                }
              }
            }
            mm <- if (!is.null(prof_mat)) prof_mat[rowSums(is.finite(prof_mat)) > 0, , drop = FALSE] else NULL
            if (is.null(mm) || nrow(mm) == 0) stop("No time-course could be built (no statistics and no individual profiles).")
            pop_profile <- data.frame(
              Time      = p_time,
              Predicted = colMeans(mm, na.rm = TRUE),
              Lower     = apply(mm, 2, quantile, probs = 0.025, na.rm = TRUE),
              Upper     = apply(mm, 2, quantile, probs = 0.975, na.rm = TRUE)
            )
            pop_profile <- pop_profile[is.finite(pop_profile$Time) & is.finite(pop_profile$Predicted), ]
            log_msg(sprintf("Time-course from %d individual profiles (arithmetic mean, 2.5-97.5th percentiles).", nrow(mm)))
          }
          rv$pred_full <- pop_profile
          
          # ---- Summary table + forest data
          param_cols <- setdiff(names(raw_pk)[sapply(raw_pk, is.numeric)], "Individual")
          param_cols <- param_cols[sapply(param_cols, function(p) any(is.finite(raw_pk[[p]])) || p %in% profile_params)]
          
          cl_desc0 <- if (grepl("^AUCwin_", cl_basis) && cl_basis %in% names(win_labels)) {
            sprintf("Dose / %s", win_labels[[cl_basis]])
          } else cl_basis_txt
          cl_desc <- if (identical(cl_type, "systemic") && !is_iv_ws) paste0("F x ", cl_desc0) else cl_desc0
          short_sim <- is.finite(sim_end_t) && sim_end_t < 24
          auc024_label <- if (short_sim) paste0("AUC0_", format(round(sim_end_t, 1))) else "AUC0_24"
          sim_end_txt <- if (is.finite(sim_end_t)) sprintf("%.1f h", sim_end_t) else "end"
          auc_units <- c(
            AUC0_last    = sprintf("mg/L.h (0 h to end of simulation, %s; %s)", sim_end_txt, if (multi) "from profile" else "Simcyp"),
            AUC0_24      = if (short_sim) sprintf("mg/L.h (0-%.1f h: simulation shorter than 24 h, equals AUC0-last; AUC0-24 not available)", sim_end_t)
            else "mg/L.h (0-24 h, from profile)",
            AUCinf       = sprintf("mg/L.h (%sSimcyp)", if (multi) "first dose, " else ""),
            AUCtau_first = "mg/L.h (first dosing interval, Simcyp)",
            AUCtau_last  = "mg/L.h (last dosing interval, Simcyp)"
          )
          src_unit <- function(nm, base, tmax = FALSE) {
            s <- pk_src[[nm]]
            if (s == "Study window") {
              win_txt <- sprintf("window %s-%s h", format(round(win_from, 2)), format(round(study_end, 2)))
              if (tmax) sprintf("h (absolute time, %s)", win_txt) else sprintf("%s (%s, from profile)", base, win_txt)
            } else {
              sprintf("%s (%s%s, Simcyp)", base, tolower(s), if (tmax) ", from dose" else "")
            }
          }
          cl_unit_alt <- if (identical(cl_unit, "L/h/kg")) "L/h" else "L/h/kg"
          unit_map <- if (multi) c(
            Tmax = src_unit("Tmax", "h", tmax = TRUE),
            Cmax = src_unit("Cmax", "mg/L"),
            HalfLife = "h (first dose, Simcyp)"
          ) else c(
            Tmax = if (pk_src[["Tmax"]] == "Study window") src_unit("Tmax", "h", tmax = TRUE) else "h (from dose, Simcyp)",
            Cmax = if (pk_src[["Cmax"]] == "Study window") src_unit("Cmax", "mg/L") else "mg/L (Simcyp)",
            HalfLife = "h (Simcyp)"
          )
          unit_map <- c(unit_map, auc_units)
          for (w in auc_wins) {
            unit_map[w$key] <- if (w$ok) sprintf("mg/L.h (%s-%s h, from profile)", fmt_h(w$from), fmt_h(w$to)) else "mg/L.h (invalid window)"
          }
          unit_map <- c(unit_map,
                        F_Bioavailability = "fraction", Vd = "L/kg", Vd_L = "L",
                        CL = sprintf("%s | %s (%s, Simcyp AUC table)", cl_unit, cl_desc, tolower(site_name)),
                        CL_alt = sprintf("%s | %s (%s, Simcyp AUC table)", cl_unit_alt, cl_desc, tolower(site_name)))
          
          summary_df <- data.frame(
            Parameter = param_cols,
            Site = ifelse(param_cols %in% profile_params, site_name, "Model (systemic)"),
            Unit = unname(sapply(param_cols, function(p) {
              u <- unit_map[p]
              if (is.na(u)) "" else u
            })),
            Mean = sapply(param_cols, function(p) mean(raw_pk[[p]], na.rm = TRUE)),
            Median = sapply(param_cols, function(p) median(raw_pk[[p]], na.rm = TRUE)),
            Geometric_Mean = sapply(param_cols, function(p) geo_mean(raw_pk[[p]])),
            Min_95CI = sapply(param_cols, function(p) quantile(raw_pk[[p]], 0.025, na.rm = TRUE, names = FALSE)),
            Max_95CI = sapply(param_cols, function(p) quantile(raw_pk[[p]], 0.975, na.rm = TRUE, names = FALSE)),
            row.names = NULL, stringsAsFactors = FALSE
          )
          
          raw_obs <- list(
            "Cmax"              = list(val = input$obs_cmax,     unit = input$unit_cmax,     metric = input$metric_cmax),
            "Tmax"              = list(val = input$obs_tmax,     unit = input$unit_tmax,     metric = input$metric_tmax),
            "AUC0_last"         = list(val = input$obs_auc0_last, unit = input$unit_auc0_last, metric = input$metric_auc0_last),
            "AUC0_24"           = list(val = input$obs_auc0_24,  unit = input$unit_auc0_24,  metric = input$metric_auc0_24),
            "AUCinf"            = list(val = input$obs_aucinf,   unit = input$unit_aucinf,   metric = input$metric_aucinf),
            "AUCtau_first"      = list(val = if (multi) input$obs_auctau_first else NA, unit = input$unit_auctau_first, metric = input$metric_auctau_first),
            "AUCtau_last"       = list(val = if (multi) input$obs_auctau_last else NA,  unit = input$unit_auctau_last,  metric = input$metric_auctau_last),
            "HalfLife"          = list(val = input$obs_halflife, unit = input$unit_halflife, metric = input$metric_halflife),
            "F_Bioavailability" = list(val = input$obs_f_bio,    unit = input$unit_f_bio,    metric = input$metric_f_bio),
            "Vd"                = list(val = input$obs_vd,       unit = input$unit_vd,       metric = input$metric_vd),
            "CL"                = list(val = input$obs_cl,       unit = input$unit_cl,       metric = input$metric_cl)
          )
          
          for (w in auc_wins) {
            if (!w$ok) next
            id <- paste0("aucwin_", w$k)
            raw_obs[[w$key]] <- list(val = input[[paste0("obs_", id)]], unit = input[[paste0("unit_", id)]],
                                     metric = input[[paste0("metric_", id)]])
          }
          
          # Display names for internal keys (table rows and forest plot)
          label_map <- c(CL = cl_label, CL_alt = paste0(cl_label, " (", cl_unit_alt, ")"), AUC0_24 = auc024_label, win_labels)
          
          # Convert each observed value to the reported unit and pick the matching table row
          obs_inputs <- list()
          for (nm in names(raw_obs)) {
            o <- raw_obs[[nm]]
            if (is.null(o$val) || is.na(o$val) || o$val <= 0) next
            if (nm == "AUC0_24" && short_sim) {
              log_msg(sprintf("Observed AUC0-24 entered, but the simulation ends at %.1f h: no predicted AUC0-24, so it is not compared.", sim_end_t))
              next
            }
            cv <- convert_observed(nm, o$val, o$unit, mw_used)
            key <- nm
            if (nm == "Vd") key <- if (cv$family == "kg") "Vd" else "Vd_L"
            if (nm == "CL") key <- if ((cv$family == "kg") == identical(cl_unit, "L/h/kg")) "CL" else "CL_alt"
            if (!is.finite(cv$value)) {
              log_msg(sprintf("Observed %s (%s %s) could not be converted (molar unit without MW?): skipped.", nm, format(o$val), o$unit))
              next
            }
            log_msg(sprintf("Observed %s: %s %s -> %s (compared with table row '%s').", nm, format(o$val), o$unit,
                            format(signif(cv$value, 5)), key))
            obs_inputs[[key]] <- list(val = cv$value, metric = if (is.null(o$metric)) "Geometric Mean" else o$metric,
                                      input = sprintf("%s %s", format(o$val), o$unit))
          }
          
          summary_df$Observed_Input <- NA_character_
          summary_df$Obs_Metric <- NA_character_
          summary_df$Observed_Value <- NA
          summary_df$Pred_Obs_Ratio <- NA
          forest_rows <- list()
          
          for (p_name in names(obs_inputs)) {
            obs_val <- obs_inputs[[p_name]]$val
            selected_metric <- obs_inputs[[p_name]]$metric
            
            if (!is.null(obs_val) && !is.na(obs_val) && obs_val > 0) {
              if (!p_name %in% summary_df$Parameter) {
                log_msg(sprintf("Observed %s entered, but no prediction is available for it.", p_name))
                next
              }
              idx <- which(summary_df$Parameter == p_name)
              
              if (selected_metric == "Geometric Mean") {
                pred_val <- summary_df$Geometric_Mean[idx]
              } else if (selected_metric == "Median") {
                pred_val <- summary_df$Median[idx]
              } else {
                pred_val <- summary_df$Mean[idx]
              }
              
              summary_df$Observed_Value[idx] <- signif(obs_val, 5)
              summary_df$Observed_Input[idx] <- obs_inputs[[p_name]]$input
              summary_df$Obs_Metric[idx] <- selected_metric
              if (!is.finite(pred_val)) {
                log_msg(sprintf("Observed %s entered, but the prediction is NA: skipped in the forest plot.", p_name))
                next
              }
              
              ratio <- pred_val / obs_val
              ratio_min <- summary_df$Min_95CI[idx] / obs_val
              ratio_max <- summary_df$Max_95CI[idx] / obs_val
              
              summary_df$Pred_Obs_Ratio[idx] <- ratio
              
              forest_rows[[p_name]] <- data.frame(
                Parameter = if (p_name %in% names(label_map)) unname(label_map[p_name]) else p_name,
                Geomean = pmax(ratio, 1e-5),
                Lower = pmax(ratio_min, 1e-5),
                Upper = pmax(ratio_max, 1e-5),
                stringsAsFactors = FALSE
              )
            }
          }
          
          rv$forest_data <- if (length(forest_rows) > 0) do.call(rbind, forest_rows) else NULL
          
          # Keep full precision (menu shows 5 decimals, CSV keeps all digits); split unit and source
          summary_df$Pred_Obs_Ratio <- as.numeric(summary_df$Pred_Obs_Ratio)
          summary_df$Min_95CI <- NULL
          summary_df$Max_95CI <- NULL
          full_unit <- summary_df$Unit
          summary_df$Unit <- ifelse(grepl(" | ", full_unit, fixed = TRUE), sub(" \\| .*$", "", full_unit), sub(" \\(.*$", "", full_unit))
          summary_df$Source <- ifelse(grepl(" | ", full_unit, fixed = TRUE), sub("^.*? \\| ", "", full_unit, perl = TRUE),
                                      ifelse(grepl("(", full_unit, fixed = TRUE), sub("\\)$", "", sub("^[^(]*\\(", "", full_unit)), ""))
          summary_df <- summary_df[, c("Parameter", "Site", "Unit", "Mean", "Median", "Geometric_Mean",
                                       "Observed_Input", "Obs_Metric", "Observed_Value", "Pred_Obs_Ratio", "Source")]
          # The CL in the other unit is only shown when the observed CL was given in that unit
          if (!"CL_alt" %in% names(obs_inputs)) summary_df <- summary_df[summary_df$Parameter != "CL_alt", , drop = FALSE]
          
          # CI and CV table (same parameters, per-individual values)
          ci_df <- do.call(rbind, lapply(seq_len(nrow(summary_df)), function(r) {
            pkey <- summary_df$Parameter[r]
            cbind(data.frame(Parameter = pkey, Site = summary_df$Site[r], Unit = summary_df$Unit[r], stringsAsFactors = FALSE),
                  ci_cv_stats(raw_pk[[pkey]]))
          }))
          
          # Predicted log-scale statistics per parameter for the CI method (model evaluation tabs)
          rv$eval_pred <- do.call(rbind, lapply(seq_len(nrow(summary_df)), function(r) {
            k <- summary_df$Parameter[r]
            x <- suppressWarnings(as.numeric(raw_pk[[k]])); x <- x[is.finite(x) & x > 0]
            data.frame(key = k, label = if (k %in% names(label_map)) unname(label_map[k]) else k,
                       unit = summary_df$Unit[r], n = length(x),
                       mlog = if (length(x) > 0) mean(log(x)) else NA_real_,
                       vlog = if (length(x) > 1) var(log(x)) else NA_real_,
                       stringsAsFactors = FALSE)
          }))
          
          # Display names
          for (k in names(label_map)) {
            summary_df$Parameter[summary_df$Parameter == k] <- unname(label_map[k])
            ci_df$Parameter[ci_df$Parameter == k] <- unname(label_map[k])
          }
          rv$pk_data <- summary_df
          rv$ci_data <- ci_df
          
          rv$site_label <- if (multi) {
            sprintf("%s | Multiple dose | Cmax: %s, Tmax: %s%s | CL: %s", site_name,
                    tolower(pk_src["Cmax"]), tolower(pk_src["Tmax"]),
                    if (use_window) sprintf(" (window %s-%s h)", format(round(win_from, 2)), format(round(study_end, 2))) else "", cl_basis_txt)
          } else {
            sprintf("%s | Single dose%s", site_name,
                    if (use_window) sprintf(" | Cmax/Tmax window %s-%s h", format(round(win_from, 2)), format(round(study_end, 2))) else "")
          }
          
          log_msg("Data extraction, formatting, and summarization successfully completed.")
        }, finally = {
          RSQLite::dbDisconnect(conn)
        })
        
        incProgress(1.0, detail = "Complete!")
        
      }, error = function(e) {
        log_msg(paste("ERROR during simulation:", e$message))
      })
    })
  })
  
  
  # ========================================================================
  # Plot Generators
  # ========================================================================
  
  build_gof_plot <- reactive({
    if (is.null(rv$obs_data)) {
      return(ggplot() + theme_void() +
               annotate("text", x = 0.5, y = 0.5, label = "No observed concentration data uploaded.\nUpload a CSV to show the goodness-of-fit plot."))
    }
    if (is.null(rv$pred_gof)) return(ggplot() + theme_void())
    
    plot_df <- data.frame(Time = rv$obs_data$Time_h, Observed = rv$obs_data$Conc_mgL, Predicted = rv$pred_gof$Predicted)
    plot_df <- plot_df[!is.na(plot_df$Observed) & !is.na(plot_df$Predicted) & plot_df$Observed > 0 & plot_df$Predicted > 0, ]
    
    plot_df_indiv <- NULL
    if (input$data_input_type == 'Individual Data' && !is.null(rv$pred_gof_indiv)) {
      plot_df_indiv <- rv$pred_gof_indiv
      plot_df_indiv <- plot_df_indiv[!is.na(plot_df_indiv$Observed) & !is.na(plot_df_indiv$Predicted) & plot_df_indiv$Observed > 0 & plot_df_indiv$Predicted > 0, ]
    }
    
    if (input$data_input_type == 'Individual Data' && !is.null(plot_df_indiv)) {
      active_plot_df <- plot_df_indiv
    } else {
      active_plot_df <- plot_df
    }
    
    all_vals <- c(active_plot_df$Observed, active_plot_df$Predicted)
    
    if(length(all_vals) > 0) {
      Limits <- c(round_down(min(all_vals)), round_up(max(all_vals)))
      if (Limits[1] == Limits[2]) Limits <- Limits * c(0.1, 10)
    } else {
      Limits <- c(0.1, 1000)
    }
    breaks <- log_breaks_decades(Limits)
    n_src <- if (input$data_input_type == 'Individual Data' && !is.null(rv$pred_gof_indiv)) nrow(rv$pred_gof_indiv) else nrow(rv$obs_data)
    n_hidden <- n_src - nrow(active_plot_df)
    
    p <- ggplot() +
      geom_abline(slope=1, intercept=0) +
      geom_abline(slope=1.25, intercept=0, color="gray") +
      geom_abline(slope=1/1.25, intercept=0, color="gray") +
      geom_abline(slope=2, intercept=0, color="black", linetype="dashed") +
      geom_abline(slope=1/2, intercept=0, color="black", linetype="dashed") +
      geom_point(data=active_plot_df, aes(x=Observed, y=Predicted), size=2.5, color="black") +
      coord_transform(x = "log10", y = "log10") +
      scale_x_continuous(expand=c(0,0), name="Observed (mg/L)", breaks=breaks, labels=breaks, limits=Limits) +
      scale_y_continuous(expand=c(0,0), name="Predicted Pop Mean (mg/L)", breaks=breaks, labels=breaks, limits=Limits) +
      theme_bw() +
      theme(aspect.ratio = 1,
            plot.title = element_text(color = "black", size = 14, face = "bold", hjust = 0.5),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) +
      ggtitle("Goodness of fit plot - Population Mean") +
      labs(caption = if (n_hidden > 0) sprintf("%d point(s) with a zero value cannot be shown on log axes.", n_hidden) else NULL)
    
    return(p)
  })
  
  build_time_plot <- reactive({
    if (is.null(rv$pred_full)) return(ggplot() + theme_void())
    
    plot_obs_data <- rv$obs_data
    
    p <- ggplot() +
      geom_ribbon(data = rv$pred_full, aes(x = Time, ymin = Lower, ymax = Upper, fill = "95% Interval"), alpha = 0.35) +
      geom_line(data = rv$pred_full, aes(x = Time, y = Predicted, color = "Predicted Mean"), linewidth = 1.2)
    
    if (isTRUE(input$show_indiv) && input$data_input_type == 'Individual Data' && !is.null(rv$indiv_data) && nrow(rv$indiv_data) > 0) {
      plot_indiv_data <- rv$indiv_data
      p <- p +
        geom_point(data = plot_indiv_data, aes(x = Time_h, y = Conc_mgL, group = Subject), color = "gray30", alpha = 0.6, size = 2.5)
    }
    
    if (!is.null(plot_obs_data) && nrow(plot_obs_data) > 0) {
      p <- p + geom_point(data = plot_obs_data, aes(x = Time_h, y = Conc_mgL, color = "Observed Mean"), size = 3)
    }
    
    p <- p + labs(title = make_title("Time-Course"), subtitle = rv$site_label, x = "Time (Hours)", y = "Concentration (mg/L)", color = "Type", fill = "Band") +
      theme_bw() + theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)) +
      scale_color_manual(values = c("Observed Mean" = "black", "Predicted Mean" = "#156790")) +
      scale_fill_manual(values = c("95% Interval" = "gray60"))
    
    return(p)
  })
  
  build_time_plot_log <- reactive({
    if (is.null(rv$pred_full)) return(ggplot() + theme_void())
    
    obs_all <- if (is.null(rv$obs_data)) data.frame(Time_h = numeric(0), Conc_mgL = numeric(0)) else rv$obs_data
    safe_obs <- obs_all[is.finite(obs_all$Conc_mgL) & obs_all$Conc_mgL > 0, ]
    n_hidden <- nrow(obs_all) - nrow(safe_obs)
    # Only strictly positive values can go on a log axis. Early time points can have a positive mean
    # but a 2.5th or even 97.5th percentile of 0 (most individuals not yet absorbed); those band
    # edges are raised to a tiny positive value so log10 never gets a 0 ("infinite values" warning).
    safe_pred <- rv$pred_full[is.finite(rv$pred_full$Predicted) & rv$pred_full$Predicted > 0, ]
    tiny <- min(safe_pred$Predicted, na.rm = TRUE) * 1e-3
    safe_pred$Lower <- ifelse(is.finite(safe_pred$Lower) & safe_pred$Lower > 0, safe_pred$Lower, tiny)
    safe_pred$Upper <- ifelse(is.finite(safe_pred$Upper) & safe_pred$Upper > 0, safe_pred$Upper, safe_pred$Predicted)
    # y-range: from the lowest observed point (or 3 decades below the predicted peak) to the highest value
    y_low  <- min(c(safe_obs$Conc_mgL, max(safe_pred$Predicted, na.rm = TRUE) * 1e-3), na.rm = TRUE)
    y_high <- max(c(safe_obs$Conc_mgL, safe_pred$Upper), na.rm = TRUE)
    
    p <- ggplot() +
      geom_ribbon(data = safe_pred, aes(x = Time, ymin = Lower, ymax = Upper, fill = "95% Interval"), alpha = 0.35) +
      geom_line(data = safe_pred, aes(x = Time, y = Predicted, color = "Predicted Mean"), linewidth = 1.2)
    
    if (isTRUE(input$show_indiv) && input$data_input_type == 'Individual Data' && !is.null(rv$indiv_data) && nrow(rv$indiv_data) > 0) {
      safe_indiv <- rv$indiv_data[is.finite(rv$indiv_data$Conc_mgL) & rv$indiv_data$Conc_mgL > 0, ]
      n_hidden <- n_hidden + nrow(rv$indiv_data) - nrow(safe_indiv)
      if (nrow(safe_indiv) > 0) y_low <- min(y_low, safe_indiv$Conc_mgL)
      p <- p + geom_point(data = safe_indiv, aes(x = Time_h, y = Conc_mgL, group = Subject), color = "gray30", alpha = 0.6, size = 2.5)
    }
    
    if (!is.null(safe_obs) && nrow(safe_obs) > 0) {
      p <- p + geom_point(data = safe_obs, aes(x = Time_h, y = Conc_mgL, color = "Observed Mean"), size = 3)
    }
    
    p <- p + labs(title = make_title("Log-Scale Time-Course"), subtitle = rv$site_label, x = "Time (Hours)", y = "Concentration (mg/L)", color = "Type", fill = "Band",
                  caption = if (n_hidden > 0) sprintf("%d observed point(s) with concentration 0 cannot be shown on a log scale.", n_hidden) else NULL) +
      scale_y_log10() +
      coord_cartesian(ylim = c(y_low / 2, y_high * 1.5)) +
      theme_bw() + theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)) +
      scale_color_manual(values = c("Observed Mean" = "black", "Predicted Mean" = "#156790")) +
      scale_fill_manual(values = c("95% Interval" = "gray60"))
    
    return(p)
  })
  
  # Completely rewritten Forest Plot generator via strict ggplot formatting
  build_forest_plot <- reactive({
    if(is.null(rv$forest_data) || nrow(rv$forest_data) == 0) {
      return(ggplot() + theme_void() +
               annotate("text", x = 0.5, y = 0.5, label = "No Observed Parameters Provided.\nInsert data on the left to render the plot.") +
               theme(plot.margin = margin(2, 2, 2, 2, "cm")))
    }
    
    plot_df <- rv$forest_data
    plot_df$Parameter <- factor(plot_df$Parameter, levels = rev(unique(plot_df$Parameter)))
    
    p <- ggplot(data = plot_df, aes(x = Geomean, y = Parameter)) +
      # Vibrant FDA Interaction Zones Background
      annotate("rect", xmin = 1e-5, xmax = 0.2, ymin = -Inf, ymax = Inf, fill = "#FF4C4C", alpha = 0.5) + # Stronger Red
      annotate("rect", xmin = 0.2, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#FFA500", alpha = 0.5) +    # Vibrant Orange
      annotate("rect", xmin = 0.5, xmax = 0.8, ymin = -Inf, ymax = Inf, fill = "#FFFF66", alpha = 0.5) +    # Vibrant Yellow
      annotate("rect", xmin = 0.8, xmax = 1.25, ymin = -Inf, ymax = Inf, fill = "white", alpha = 0.4) +      # Negligible
      annotate("rect", xmin = 1.25, xmax = 2.0, ymin = -Inf, ymax = Inf, fill = "#FFFF66", alpha = 0.5) + # Weak
      annotate("rect", xmin = 2.0, xmax = 5.0, ymin = -Inf, ymax = Inf, fill = "#FFA500", alpha = 0.5) +    # Moderate
      annotate("rect", xmin = 5.0, xmax = 100, ymin = -Inf, ymax = Inf, fill = "#FF4C4C", alpha = 0.5) +    # Strong
      
      # Gridlines
      geom_vline(xintercept = c(0.8, 1.25), linetype = "dashed", color = "gray50") +
      geom_vline(xintercept = 1, linetype = "solid", color = "black", linewidth = 0.8) +
      
      # Ratio Point Error bars and Centers (updated geometry and alpha)
      geom_errorbar(aes(xmin = Lower, xmax = Upper), width = 0.3, linewidth = 1, orientation = "y", alpha = 0.7) +
      geom_point(size = 4, shape = 21, fill = "#156790", color = "black", stroke = 1, alpha = 0.8) +
      
      # Display the ratio values natively integrated
      geom_text(aes(label = sprintf("%.2f", Geomean)), vjust = -1.5, size = 4.5, fontface = "bold") +
      
      # Strict axis limits
      scale_x_log10(breaks = c(0.001, 0.01, 0.1, 0.2, 0.5, 0.8, 1, 1.25, 2, 5, 10, 100, 1000)) +
      coord_cartesian(xlim = range(c(0.1, 10, plot_df$Lower, plot_df$Upper, plot_df$Geomean), na.rm = TRUE)) +
      labs(x = "Predicted / Observed Ratio", y = "", title = "Pred/Obs PK Parameter Ratios", subtitle = rv$site_label) +
      
      theme_bw() +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        axis.text.y = element_text(face = "bold", size = 12),
        panel.grid.minor = element_blank()
      )
    
    return(p)
  })
  
  output$gof_plot <- renderPlot({ build_gof_plot() })
  output$time_plot <- renderPlot({ build_time_plot() })
  output$time_plot_log <- renderPlot({ build_time_plot_log() })
  # On-screen preview only: extra room above the top row so its ratio label is not cut off
  # (the saved PNG uses build_forest_plot() unchanged)
  output$forest_plot <- renderPlot({
    p <- build_forest_plot()
    if (!is.null(rv$forest_data) && nrow(rv$forest_data) > 0) {
      p <- p + scale_y_discrete(expand = expansion(add = c(0.6, 1.1))) +
        theme(plot.margin = margin(10, 15, 5, 5))
    }
    p
  })
  
  # Using the updated DT namespace
  output$pk_table <- DT::renderDT({
    req(rv$pk_data)
    df <- rv$pk_data
    df$Observed_Value <- NULL   # converted value: in the CSV only
    names(df)[names(df) == "Geometric_Mean"] <- "Geo Mean"
    names(df)[names(df) == "Observed_Input"] <- "Observed"
    names(df)[names(df) == "Obs_Metric"] <- "Metric"
    names(df)[names(df) == "Pred_Obs_Ratio"] <- "Pred/Obs"
    DT::formatStyle(
      DT::formatRound(
        DT::datatable(df, rownames = FALSE, class = "compact stripe",
                      options = list(pageLength = 25, scrollX = TRUE, dom = "t",
                                     columnDefs = list(list(className = "dt-left", targets = "_all")))),
        columns = c("Mean", "Median", "Geo Mean", "Pred/Obs"), digits = 5),
      columns = "Source", fontSize = "80%", color = "#666666")
  })
  
  output$ci_table <- DT::renderDT({
    req(rv$ci_data)
    df <- rv$ci_data
    names(df) <- c("Parameter", "Site", "Unit", "N", "Mean", "SD", "CV%", "95% CI mean (low)", "95% CI mean (high)",
                   "Geo Mean", "Geo CV%", "95% CI geo mean (low)", "95% CI geo mean (high)", "5th pct", "95th pct")
    DT::formatRound(
      DT::datatable(df, rownames = FALSE, class = "compact stripe",
                    options = list(pageLength = 25, scrollX = TRUE, dom = "t",
                                   columnDefs = list(list(className = "dt-left", targets = "_all")))),
      columns = names(df)[5:15], digits = 5)
  })
  
  # ========================================================================
  # Model evaluation (CI method, group-level data approach)
  # ========================================================================
  output$eval_input_ui <- renderUI({
    ep <- rv$eval_pred
    if (is.null(ep) || nrow(ep) == 0) {
      return(div(class = "alert alert-info", icon("circle-info"), " Run a simulation first: the parameters to evaluate appear here."))
    }
    cl_u <- isolate(rv$cl_unit_run)
    head_row <- layout_columns(col_widths = c(2, 2, 2, 2, 2, 1, 1), gap = "6px", class = "eval-head",
                               span("Parameter"), span("Observed"), span("Unit"), span("Reported as"),
                               span("Variability given as"), span("Value / lower"), span("Upper (CI)"))
    rows <- lapply(seq_len(nrow(ep)), function(r) {
      k <- ep$key[r]
      units <- eval_units(k, cl_u)
      if (length(units) == 0) return(NULL)
      cur <- function(nm) isolate(input[[paste0(nm, k)]])
      # pre-fill from sidebar section 4 when nothing was entered here yet
      s4 <- sec4_id(k)
      s4_val <- if (!is.na(s4)) isolate(input[[paste0("obs_", s4)]]) else NULL
      s4_unit <- if (!is.na(s4)) isolate(input[[paste0("unit_", s4)]]) else NULL
      s4_met <- if (!is.na(s4)) isolate(input[[paste0("metric_", s4)]]) else NULL
      if (!is.null(s4_unit) && !s4_unit %in% units) { s4_val <- NULL; s4_unit <- NULL; s4_met <- NULL }
      v0  <- if (!is.null(cur("ev_val_"))) cur("ev_val_") else if (!is.null(s4_val)) s4_val else NA
      u_def <- intersect(c("mg/L", "mg.h/L"), units)
      u0  <- if (!is.null(cur("ev_unit_"))) cur("ev_unit_") else if (!is.null(s4_unit)) s4_unit else if (length(u_def) > 0) u_def[1] else units[1]
      m0  <- if (!is.null(cur("ev_metric_"))) cur("ev_metric_") else if (!is.null(s4_met)) s4_met else "Geometric Mean"
      t0  <- if (!is.null(cur("ev_vtype_"))) cur("ev_vtype_") else "gcv"
      div(class = "eval-row",
          layout_columns(col_widths = c(2, 2, 2, 2, 2, 1, 1), gap = "6px",
                         div(class = "eval-name", ep$label[r], tags$small(sprintf("predicted in %s", ep$unit[r]))),
                         numericInput(paste0("ev_val_", k), NULL, value = v0),
                         selectInput(paste0("ev_unit_", k), NULL, choices = units, selected = u0),
                         selectInput(paste0("ev_metric_", k), NULL, choices = EVAL_METRICS, selected = m0),
                         selectInput(paste0("ev_vtype_", k), NULL, choices = EVAL_VAR_TYPES, selected = t0),
                         numericInput(paste0("ev_v1_", k), NULL, value = if (!is.null(cur("ev_v1_"))) cur("ev_v1_") else NA),
                         numericInput(paste0("ev_v2_", k), NULL, value = if (!is.null(cur("ev_v2_"))) cur("ev_v2_") else NA)))
    })
    # Acceptance windows: collapsible, three parameters per line
    win_cells <- lapply(seq_len(nrow(ep)), function(r) {
      k <- ep$key[r]
      cur <- function(nm) isolate(input[[paste0(nm, k)]])
      w0 <- eval_default_window(k)
      layout_columns(col_widths = c(6, 3, 3), gap = "4px",
                     div(class = "win-name", ep$label[r]),
                     numericInput(paste0("ev_lb_", k), NULL, value = if (!is.null(cur("ev_lb_"))) cur("ev_lb_") else w0[1], step = 0.05),
                     numericInput(paste0("ev_ub_", k), NULL, value = if (!is.null(cur("ev_ub_"))) cur("ev_ub_") else w0[2], step = 0.05))
    })
    win_grid <- do.call(layout_columns, c(list(col_widths = rep(4, length(win_cells)), gap = "14px"), win_cells))
    tagList(head_row, rows,
            tags$details(class = "eval-win",
                         tags$summary(icon("sliders"), " Acceptance windows (defaults 0.80-1.25; t1/2 0.67-1.50) - click to edit"),
                         div(style = "margin-top: 6px;", win_grid)))
  })
  outputOptions(output, "eval_input_ui", suspendWhenHidden = FALSE)
  
  eval_results <- reactive({
    ep <- rv$eval_pred
    req(ep)
    n_obs <- suppressWarnings(as.numeric(input$eval_n_obs))
    if (length(n_obs) == 0) n_obs <- NA_real_
    lvl   <- suppressWarnings(as.numeric(input$eval_ci_level)) / 100
    if (length(lvl) == 0 || !is.finite(lvl) || lvl <= 0 || lvl >= 1) lvl <- 0.90
    mw <- rv$mw_used
    rows <- lapply(seq_len(nrow(ep)), function(r) {
      k <- ep$key[r]
      val <- input[[paste0("ev_val_", k)]]
      if (is.null(val) || is.na(val) || val <= 0) return(NULL)
      unit <- input[[paste0("ev_unit_", k)]]
      f <- convert_observed(eval_param(k), 1, unit, mw)$value
      v1 <- input[[paste0("ev_v1_", k)]]; v2 <- input[[paste0("ev_v2_", k)]]
      vtype <- input[[paste0("ev_vtype_", k)]]; if (is.null(vtype)) vtype <- "none"
      # CV% and geometric SD are unit-free; values, SD and CI bounds are converted like the observed value
      conv <- function(x) if (is.null(x) || is.na(x)) NA_real_ else if (vtype %in% c("gcv", "acv", "gsd")) x else x * f
      metric <- input[[paste0("ev_metric_", k)]]; if (is.null(metric)) metric <- "Geometric Mean"
      os <- eval_obs_logstats(val * f, metric, vtype, conv(v1), conv(v2), n_obs)
      lb <- input[[paste0("ev_lb_", k)]]; ub <- input[[paste0("ev_ub_", k)]]
      res <- c(GMR = NA_real_, Lower = NA_real_, Upper = NA_real_, df = NA_real_)
      verdict <- "Not evaluated"
      if (!is.finite(f)) {
        os$note <- "unit could not be converted (molar unit without MW?)"
      } else if (!is.finite(n_obs) || n_obs < 2) {
        os$note <- paste(c(os$note, "enter n (>= 2) of the study"), collapse = "; ")
      } else if (is.finite(os$vlog) && is.finite(ep$vlog[r]) && ep$n[r] > 1) {
        res <- gld_ci(ep$mlog[r], ep$vlog[r], ep$n[r], os$mlog, os$vlog, n_obs, lvl)
        verdict <- if (is.finite(lb) && is.finite(ub) && res["Lower"] >= lb && res["Upper"] <= ub) "Accept"
        else if (is.finite(lb) && is.finite(ub) && (res["Upper"] < lb || res["Lower"] > ub)) "Reject"
        else "Undecided"
      }
      data.frame(Parameter = ep$label[r], Unit = ep$unit[r], n_obs = n_obs,
                 Obs_GM = if (is.finite(os$mlog)) exp(os$mlog) else NA_real_,
                 Obs_GeoCV_pct = if (is.finite(os$vlog)) 100 * sqrt(exp(os$vlog) - 1) else NA_real_,
                 n_pred = ep$n[r], Pred_GM = exp(ep$mlog[r]),
                 Pred_GeoCV_pct = if (is.finite(ep$vlog[r])) 100 * sqrt(exp(ep$vlog[r]) - 1) else NA_real_,
                 GMR = unname(res["GMR"]), CI_Lower = unname(res["Lower"]), CI_Upper = unname(res["Upper"]),
                 df = unname(res["df"]), CI_level_pct = 100 * lvl,
                 Window_Low = lb, Window_High = ub, Verdict = verdict, Observed_input_note = os$note,
                 stringsAsFactors = FALSE)
    })
    rows <- Filter(Negate(is.null), rows)
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
  })
  
  output$eval_status_ui <- renderUI({
    if (is.null(rv$eval_pred)) {
      return(div(class = "alert alert-info", icon("circle-info"), " Run a simulation and fill in 'Model evaluation input' to see the evaluation."))
    }
    er <- eval_results()
    if (is.null(er)) return(div(class = "alert alert-info", icon("circle-info"), " Enter observed values in 'Model evaluation input'."))
    cnt <- table(factor(er$Verdict, levels = c("Accept", "Undecided", "Reject", "Not evaluated")))
    badge <- function(txt, n, col) span(style = sprintf("background:%s;color:white;border-radius:12px;padding:3px 10px;margin-right:6px;font-size:0.8rem;", col),
                                        sprintf("%s: %d", txt, n))
    div(style = "margin-bottom: 8px;",
        badge("Accept", cnt[["Accept"]], "#2e8b57"), badge("Undecided", cnt[["Undecided"]], "#d4900a"),
        badge("Reject", cnt[["Reject"]], "#c0392b"), badge("Not evaluated", cnt[["Not evaluated"]], "#8a96a3"),
        span(style = "font-size:0.8rem;color:#6c7a89;",
             "Accept: CI entirely inside the window. Reject: CI entirely outside. Undecided: CI crosses a window limit (too much variability or too few subjects)."))
  })
  
  build_eval_plot <- reactive({
    er <- if (is.null(rv$eval_pred)) NULL else eval_results()
    if (is.null(er)) return(ggplot() + theme_void())
    er <- er[is.finite(er$GMR), , drop = FALSE]
    if (nrow(er) == 0) {
      return(ggplot() + theme_void() + annotate("text", x = 0.5, y = 0.5, label = "No parameter could be evaluated yet.\nCheck n and the variability inputs."))
    }
    er$y <- rev(seq_len(nrow(er)))
    er$lab <- sprintf("%.2f [%.2f-%.2f]", er$GMR, er$CI_Lower, er$CI_Upper)
    xr <- range(c(0.5, 2, er$CI_Lower, er$CI_Upper, er$Window_Low, er$Window_High), na.rm = TRUE)
    ggplot(er) +
      geom_rect(aes(xmin = Window_Low, xmax = Window_High, ymin = y - 0.35, ymax = y + 0.35), fill = "#e3f1e6", colour = "#b9dcc2") +
      geom_vline(xintercept = 1, linewidth = 0.8) +
      geom_errorbar(aes(y = y, xmin = CI_Lower, xmax = CI_Upper, colour = Verdict), width = 0.25, linewidth = 1, orientation = "y") +
      geom_point(aes(x = GMR, y = y, colour = Verdict), size = 3.5, shape = 21, fill = "white", stroke = 1.5) +
      geom_text(aes(x = GMR, y = y + 0.38, label = lab), size = 3.6, vjust = 0) +
      scale_colour_manual(values = c("Accept" = "#2e8b57", "Undecided" = "#d4900a", "Reject" = "#c0392b", "Not evaluated" = "#8a96a3"), drop = FALSE) +
      scale_x_log10(breaks = c(0.1, 0.2, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 5, 10)) +
      scale_y_continuous(breaks = er$y, labels = er$Parameter) +
      coord_cartesian(xlim = xr) +
      labs(x = "Predicted / observed geometric mean ratio", y = NULL, colour = NULL,
           title = sprintf("%g%% CI of the predicted-to-observed GMR", er$CI_level_pct[1]),
           subtitle = sprintf("Observed n = %s | green band = acceptance window", format(er$n_obs[1])),
           caption = "Method: van Borselen MD, Sluijterman LA\u00c6, et al. Clin Pharmacokinet. 2024;63(3):343-355.") +
      theme_bw() +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
            plot.subtitle = element_text(hjust = 0.5),
            axis.text.y = element_text(face = "bold", size = 11),
            panel.grid.minor = element_blank(), legend.position = "bottom")
  })
  eval_plot_height <- reactive({
    er <- if (is.null(rv$eval_pred)) NULL else eval_results()
    n <- if (is.null(er)) 0 else sum(is.finite(er$GMR))
    max(260, 140 + 60 * n)
  })
  output$eval_plot <- renderPlot({ build_eval_plot() }, height = function() eval_plot_height())
  
  output$eval_table <- DT::renderDT({
    er <- if (is.null(rv$eval_pred)) NULL else eval_results()
    req(er)
    f3 <- function(x) ifelse(is.finite(x), formatC(x, digits = 5, format = "fg", flag = "#"), "")
    df <- data.frame(
      Parameter = er$Parameter,
      Unit = er$Unit,
      `Obs GM` = f3(er$Obs_GM),
      `Obs GCV%` = ifelse(is.finite(er$Obs_GeoCV_pct), sprintf("%.1f", er$Obs_GeoCV_pct), ""),
      `Pred GM` = f3(er$Pred_GM),
      `Pred GCV%` = ifelse(is.finite(er$Pred_GeoCV_pct), sprintf("%.1f", er$Pred_GeoCV_pct), ""),
      GMR = ifelse(is.finite(er$GMR), sprintf("%.3f", er$GMR), ""),
      CI = ifelse(is.finite(er$CI_Lower), sprintf("%.3f - %.3f", er$CI_Lower, er$CI_Upper), ""),
      Window = sprintf("%.2f - %.2f", er$Window_Low, er$Window_High),
      Verdict = er$Verdict,
      Note = er$Observed_input_note,
      check.names = FALSE, stringsAsFactors = FALSE)
    names(df)[names(df) == "CI"] <- sprintf("%g%% CI", er$CI_level_pct[1])
    DT::formatStyle(
      DT::formatStyle(
        DT::datatable(df, rownames = FALSE, class = "compact stripe",
                      caption = htmltools::tags$caption(style = "caption-side: top; font-size: 0.8rem; color: #6c7a89;",
                                                        sprintf("Observed n = %s, predicted n = %s. Full numbers (df, unrounded values) are in the CSV.",
                                                                format(er$n_obs[1]), format(max(er$n_pred)))),
                      options = list(pageLength = 25, scrollX = TRUE, dom = "t",
                                     columnDefs = list(list(className = "dt-left", targets = "_all")))),
        columns = "Verdict", fontWeight = "bold",
        color = DT::styleEqual(c("Accept", "Undecided", "Reject", "Not evaluated"), c("#2e8b57", "#d4900a", "#c0392b", "#8a96a3"))),
      columns = "Note", fontSize = "78%", color = "#777777")
  })
  
  output$download_eval <- downloadHandler(
    filename = function() { paste0("Model_Evaluation_CI_", Sys.Date(), ".csv") },
    content = function(file) {
      out <- eval_results()
      if (is.null(out)) out <- data.frame(Note = "No evaluation available")
      for (cc in names(out)[sapply(out, is.numeric)]) out[[cc]] <- signif(out[[cc]], 10)
      out$Reference <- c(EVAL_REFERENCE_TEXT, rep("", max(0, nrow(out) - 1)))
      write.csv(out, file, row.names = FALSE)
    }
  )
  output$download_eval_png <- downloadHandler(
    filename = function() { paste0("Model_Evaluation_CI_", Sys.Date(), ".png") },
    content = function(file) { ggsave(file, plot = build_eval_plot(), device = "png", width = 9, height = 6, dpi = 300) }
  )
  
  output$download_ci <- downloadHandler(
    filename = function() { paste0("PK_Parameters_CI_CV_", Sys.Date(), ".csv") },
    content = function(file) {
      out <- rv$ci_data
      for (cc in names(out)[sapply(out, is.numeric)]) out[[cc]] <- signif(out[[cc]], 10)
      write.csv(out, file, row.names = FALSE)
    }
  )
  
  output$download_gof <- downloadHandler(filename = function() { paste0("GOF_", Sys.Date(), ".png") }, content = function(file) { ggsave(file, plot = build_gof_plot(), device = "png", width = 8, height = 8, dpi = 300) })
  output$download_time <- downloadHandler(filename = function() { paste0("TimeCourse_", Sys.Date(), ".png") }, content = function(file) { ggsave(file, plot = build_time_plot(), device = "png", width = 10, height = 6, dpi = 300) })
  output$download_time_log <- downloadHandler(filename = function() { paste0("TimeCourse_Log_", Sys.Date(), ".png") }, content = function(file) { ggsave(file, plot = build_time_plot_log(), device = "png", width = 10, height = 6, dpi = 300) })
  
  output$download_pk <- downloadHandler(
    filename = function() { paste0("Summarized_PK_Parameters_", Sys.Date(), ".csv") },
    content = function(file) {
      out <- rv$pk_data
      num_cols <- c("Mean", "Median", "Geometric_Mean", "Observed_Value", "Pred_Obs_Ratio")
      for (cc in intersect(num_cols, names(out))) out[[cc]] <- signif(as.numeric(out[[cc]]), 10)
      write.csv(out, file, row.names = FALSE)
    }
  )
  
  output$download_forest <- downloadHandler(
    filename = function() { paste0("ForestPlot_", Sys.Date(), ".png") },
    content = function(file) {
      ggsave(file, plot = build_forest_plot(), device = "png", width = 8, height = 6, dpi = 300)
    }
  )
  
}

shinyApp(ui, server)

```
