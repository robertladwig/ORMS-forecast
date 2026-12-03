# =============================================================================
# Helper functions for steps 6-7 of run_hindcast_evaluation.R
#   Data      read_observed_mixing(), read_member_mixing(), forecast_probabilities()
#   Baselines add_baselines(), add_window_baselines()  (persistence, Markov chain,
#             day-of-year climatology, all fitted leave-one-year-out)
#   Scores    brier_summary(), bootstrap_bss(), reliability_table(),
#             contingency_table(), onset_lead_times(), score_metrics()
#   Figures   plot_*()
#   2026      read_live_member_mixing()
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)


# ---- Season helpers ----------------------------------------------------------

# Evaluation window: 15 Apr - 15 Oct. Outside it the density test also calls
# winter inverse stratification "mixed".
in_season <- function(date, from = "04-15", to = "10-15"){
  md <- format(date, "%m-%d")
  md >= from & md <= to
}

season_part <- function(date){
  m <- lubridate::month(date)
  factor(dplyr::case_when(m <= 5 ~ "Apr-May", m <= 8 ~ "Jun-Aug", TRUE ~ "Sep-Oct"),
         levels = c("Apr-May", "Jun-Aug", "Sep-Oct"))
}


# ---- Observations and forecasts ---------------------------------------------

# Daily observed mixed flag (0/1) and density difference from the hindcast targets.
read_observed_mixing <- function(targets_file, noise_file = NULL){
  obs <- readr::read_csv(targets_file, show_col_types = FALSE) |>
    dplyr::filter(variable %in% c("prob_mixed_density", "delta_rho")) |>
    dplyr::mutate(date = as.Date(datetime)) |>
    dplyr::select(date, variable, observation) |>
    tidyr::pivot_wider(names_from = variable, values_from = observation) |>
    dplyr::rename(o = prob_mixed_density) |>
    dplyr::arrange(date)
  if(!is.null(noise_file) && file.exists(noise_file)){
    obs <- obs |> dplyr::left_join(readr::read_csv(noise_file, show_col_types = FALSE), by = "date")
  } else {
    obs$obs_uncertain <- FALSE
  }
  obs
}

# Member-level mixed flag from the forecast temperature at the two mix depths.
# Working from members (not the stored prob_mixed_density) also gives the
# "mixing within the next k days" event.
read_member_mixing <- function(parquet_dir, site_id, model_ids, mix_depths, mix_threshold, max_lead = 14){
  arrow::open_dataset(file.path(parquet_dir, paste0("site_id=", site_id))) |>
    dplyr::filter(model_id %in% model_ids, variable == "temperature", depth %in% mix_depths) |>
    dplyr::select(model_id, reference_datetime, datetime, parameter, depth, prediction) |>
    dplyr::collect() |>
    members_to_mixing(mix_depths, mix_threshold, max_lead)
}

members_to_mixing <- function(df, mix_depths, mix_threshold, max_lead = 14){
  df |>
    dplyr::mutate(ref_date = as.Date(lubridate::as_datetime(reference_datetime)),
                  date = as.Date(lubridate::as_datetime(datetime)),
                  lead = as.integer(date - ref_date),
                  depth = ifelse(depth == mix_depths[1], "top", "bottom")) |>
    dplyr::filter(lead >= 1, lead <= max_lead) |>
    dplyr::select(model_id, ref_date, date, lead, parameter, depth, prediction) |>
    tidyr::pivot_wider(names_from = depth, values_from = prediction) |>
    dplyr::mutate(mixed = as.numeric(rLakeAnalyzer::water.density(bottom) -
                                     rLakeAnalyzer::water.density(top) < mix_threshold)) |>
    dplyr::select(model_id, ref_date, date, lead, parameter, mixed)
}

# Forecast probabilities for the two events:
#   daily  - P(mixed on day ref + lead)
#   window - P(at least one mixed day in ref + 1 ... ref + k), one value per forecast
forecast_probabilities <- function(members, windows = c(3, 7)){
  daily <- members |>
    dplyr::summarise(p_fc = mean(mixed), .by = c(model_id, ref_date, date, lead))

  window <- purrr::map_dfr(windows, function(k){
    members |>
      dplyr::filter(lead <= k) |>
      dplyr::summarise(any_mixed = max(mixed), n_days = dplyr::n(),
                       .by = c(model_id, ref_date, parameter)) |>
      dplyr::filter(n_days == k) |>
      dplyr::summarise(p_fc = mean(any_mixed), .by = c(model_id, ref_date)) |>
      dplyr::mutate(k = k)
  })
  list(daily = daily, window = window)
}


# ---- Baselines (all leave-one-year-out) --------------------------------------
# `history` is the observed record the baselines are fitted on. For the
# 2021-2023 hindcast it is the same record, and each year is forecast from the
# other two; for 2026 it is all of 2021-2023.

# Transition probabilities of the observed two-state chain, by month, for each
# held-out year. p01 = P(mixed | stratified yesterday), p11 = P(mixed | mixed yesterday).
markov_transitions <- function(history, heldout_years){
  pairs <- history |>
    dplyr::arrange(date) |>
    dplyr::mutate(o_next = dplyr::lead(o), gap = as.integer(dplyr::lead(date) - date)) |>
    dplyr::filter(gap == 1, !is.na(o), !is.na(o_next)) |>
    dplyr::mutate(year = lubridate::year(date), month = lubridate::month(date))
  purrr::map_dfr(heldout_years, function(y){
    pairs |>
      dplyr::filter(year != y) |>
      dplyr::summarise(p01 = (sum(o_next[o == 0]) + 0.5) / (sum(o == 0) + 1),
                       p11 = (sum(o_next[o == 1]) + 0.5) / (sum(o == 1) + 1),
                       .by = month) |>
      dplyr::mutate(heldout_year = y)
  })
}

# Observed outcome of the window event: 1 if any of the k days after ref_date is
# mixed (NA unless all k days are observed).
observed_window <- function(obs, ref_dates, k){
  tidyr::expand_grid(ref_date = ref_dates, step = seq_len(k)) |>
    dplyr::mutate(date = ref_date + step) |>
    dplyr::left_join(obs |> dplyr::select(date, o), by = "date") |>
    dplyr::summarise(o_any = if(any(is.na(o))) NA_real_ else max(o), .by = ref_date) |>
    dplyr::mutate(k = k)
}

# Day-of-year climatology: mean of `value` within +-window days of the same day
# of year, in the years other than the target date's year.
doy_climatology <- function(hist_dates, hist_values, dates, window = 15){
  hy <- lubridate::year(hist_dates); hd <- lubridate::yday(hist_dates)
  vapply(seq_along(dates), function(i){
    sel <- hy != lubridate::year(dates[i]) & abs(hd - lubridate::yday(dates[i])) <= window & !is.na(hist_values)
    mean(hist_values[sel])
  }, numeric(1))
}

# Adds the observation and the three baseline probabilities to daily forecast rows.
#   persistence: the observed state on the reference date, carried forward
#   markov:      P(mixed at lead L | state on the reference date), closed form of the
#                two-state chain: pi + (s - pi) * (p11 - p01)^L, pi = p01 / (p01 + 1 - p11)
#   climatology: share of mixed days around the same day of year in other years
add_baselines <- function(daily, obs, history = obs){
  trans <- markov_transitions(history, unique(lubridate::year(daily$ref_date)))
  out <- daily |>
    dplyr::left_join(obs |> dplyr::select(date, o, delta_rho, obs_uncertain), by = "date") |>
    dplyr::left_join(obs |> dplyr::select(ref_date = date, s0 = o), by = "ref_date") |>
    dplyr::filter(!is.na(o), !is.na(s0)) |>
    dplyr::mutate(heldout_year = lubridate::year(ref_date), month = lubridate::month(ref_date)) |>
    dplyr::left_join(trans, by = c("heldout_year", "month")) |>
    dplyr::mutate(pi_m     = p01 / (p01 + 1 - p11),
                  p_pers   = s0,
                  p_markov = pi_m + (s0 - pi_m) * (p11 - p01)^lead) |>
    dplyr::select(-pi_m, -p01, -p11, -heldout_year, -month)
  dates <- unique(out$date)
  clim  <- tibble::tibble(date = dates, p_clim = doy_climatology(history$date, history$o, dates))
  out |> dplyr::left_join(clim, by = "date")
}

# The same baselines for the window event "any mixing in the next k days".
add_window_baselines <- function(window, obs, history = obs){
  trans <- markov_transitions(history, unique(lubridate::year(window$ref_date)))
  out <- purrr::map_dfr(unique(window$k), function(kk){
    w <- window |> dplyr::filter(k == kk)
    hist_any <- observed_window(history, history$date, kk)
    w |>
      dplyr::left_join(observed_window(obs, unique(w$ref_date), kk), by = c("ref_date", "k")) |>
      dplyr::left_join(obs |> dplyr::select(ref_date = date, s0 = o), by = "ref_date") |>
      dplyr::filter(!is.na(o_any), !is.na(s0)) |>
      dplyr::mutate(p_clim = doy_climatology(hist_any$ref_date, hist_any$o_any, ref_date))
  })
  out |>
    dplyr::mutate(heldout_year = lubridate::year(ref_date), month = lubridate::month(ref_date)) |>
    dplyr::left_join(trans, by = c("heldout_year", "month")) |>
    dplyr::mutate(o        = o_any,
                  p_pers   = s0,
                  p_first  = ifelse(s0 == 1, p11, p01),
                  p_markov = 1 - (1 - p_first) * (1 - p01)^(k - 1)) |>
    dplyr::select(-p_first, -p01, -p11, -heldout_year, -month, -o_any)
}


# ---- Scores ------------------------------------------------------------------

brier <- function(p, o) mean((p - o)^2)

# log score (lower is better), probabilities kept away from 0 and 1 because a
# 100-member ensemble can give exactly 0 or 1
log_score <- function(p, o, n_members = 100){
  p <- pmin(pmax(p, 1 / (n_members + 1)), n_members / (n_members + 1))
  -mean(o * log(p) + (1 - o) * log(1 - p))
}

# area under the ROC curve (Mann-Whitney form)
auc <- function(p, o){
  n1 <- sum(o == 1); n0 <- sum(o == 0)
  if(n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[o == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Murphy decomposition BS = reliability - resolution + uncertainty (binned)
murphy <- function(p, o, n_bins = 10){
  bin <- cut(p, seq(0, 1, length.out = n_bins + 1), include.lowest = TRUE)
  obar <- mean(o)
  t <- tibble::tibble(bin, p, o) |>
    dplyr::summarise(n = dplyr::n(), pk = mean(p), ok = mean(o), .by = bin)
  c(reliability = sum(t$n * (t$pk - t$ok)^2) / length(o),
    resolution  = sum(t$n * (t$ok - obar)^2) / length(o),
    uncertainty = obar * (1 - obar))
}

# Brier score, its decomposition, Brier skill against each baseline, AUC and log
# score, for any grouping (e.g. model_id + lead, or + year, or + season part).
brier_summary <- function(eval_df, by = c("model_id", "lead")){
  eval_df |>
    dplyr::summarise(
      n          = dplyr::n(),
      base_rate  = mean(o),
      bs         = brier(p_fc, o),
      bss_pers   = 1 - bs / brier(p_pers, o),
      bss_markov = 1 - bs / brier(p_markov, o),
      bss_clim   = 1 - bs / brier(p_clim, o),
      reliability = murphy(p_fc, o)[["reliability"]],
      resolution  = murphy(p_fc, o)[["resolution"]],
      auc        = auc(p_fc, o),
      logs       = log_score(p_fc, o),
      .by = dplyr::all_of(by))
}

# 90 % interval of the Brier skill score by resampling 7-day blocks of reference
# dates (consecutive forecasts overlap, so single days are not independent).
bootstrap_bss <- function(eval_df, ref_col = "p_markov", by = c("model_id", "lead"),
                          n_boot = 500, seed = 1){
  set.seed(seed)
  eval_df <- eval_df |>
    dplyr::mutate(block = paste(lubridate::year(ref_date), lubridate::isoweek(ref_date)))
  eval_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
    dplyr::group_modify(~ {
      idx <- split(seq_len(nrow(.x)), .x$block)
      e_fc  <- (.x$p_fc - .x$o)^2
      e_ref <- (.x[[ref_col]] - .x$o)^2
      boot <- replicate(n_boot, {
        take <- unlist(idx[sample(length(idx), replace = TRUE)], use.names = FALSE)
        1 - sum(e_fc[take]) / sum(e_ref[take])
      })
      tibble::tibble(baseline = ref_col,
                     bss = 1 - sum(e_fc) / sum(e_ref),
                     lower = unname(stats::quantile(boot, 0.05)),
                     upper = unname(stats::quantile(boot, 0.95)))
    }) |>
    dplyr::ungroup()
}

lead_group <- function(lead){
  factor(dplyr::case_when(lead <= 3 ~ "1-3 days", lead <= 7 ~ "4-7 days", TRUE ~ "8-14 days"),
         levels = c("1-3 days", "4-7 days", "8-14 days"))
}

# Observed frequency of mixing per forecast-probability bin.
reliability_table <- function(eval_df, n_bins = 10){
  eval_df |>
    dplyr::mutate(lead_group = lead_group(lead),
                  bin = cut(p_fc, seq(0, 1, length.out = n_bins + 1), include.lowest = TRUE)) |>
    dplyr::summarise(n = dplyr::n(), p_mean = mean(p_fc), obs_freq = mean(o),
                     .by = c(model_id, lead_group, bin))
}

# Yes/no scores when a warning is issued at P > threshold.
contingency_table <- function(eval_df, thresholds = seq(0.1, 0.9, by = 0.1)){
  purrr::map_dfr(thresholds, function(th){
    eval_df |>
      dplyr::mutate(warn = p_fc > th) |>
      dplyr::summarise(hits = sum(warn & o == 1), misses = sum(!warn & o == 1),
                       false_alarms = sum(warn & o == 0), correct_neg = sum(!warn & o == 0),
                       .by = c(model_id, lead)) |>
      dplyr::mutate(threshold = th,
                    hit_rate = hits / (hits + misses),
                    false_alarm_ratio = false_alarms / pmax(hits + false_alarms, 1),
                    false_alarm_rate = false_alarms / (false_alarms + correct_neg),
                    peirce = hit_rate - false_alarm_rate)
  })
}

# For every observed onset (stratified -> mixed) in the season: the longest lead
# at which the forecast gave P(mixed) above climatology, and kept doing so in every
# shorter-lead forecast. 0 = no useful warning.
onset_lead_times <- function(eval_df, obs){
  onsets <- obs |>
    dplyr::arrange(date) |>
    dplyr::filter(o == 1, dplyr::lag(o) == 0, as.integer(date - dplyr::lag(date)) == 1,
                  in_season(date)) |>
    dplyr::pull(date)
  eval_df |>
    dplyr::filter(date %in% onsets) |>
    dplyr::arrange(model_id, date, lead) |>
    dplyr::summarise(warning_lead = {
      # leads 1, 2, 3, ... for as long as every forecast was above climatology
      ok <- p_fc > p_clim & lead == seq_along(lead)
      first_fail <- which(!ok)[1]
      if(is.na(first_fail)) max(lead) else first_fail - 1L
    }, .by = c(model_id, date)) |>
    dplyr::mutate(year = lubridate::year(date))
}

# False alarms: stratified days that got P(mixed) > 0.5.
false_alarms <- function(eval_df, threshold = 0.5){
  eval_df |>
    dplyr::filter(o == 0) |>
    dplyr::summarise(n_stratified = dplyr::n(), n_false_alarms = sum(p_fc > threshold),
                     .by = c(model_id, lead))
}


# ---- Continuous metrics (Ws, b_var, M1, ...) ----------------------------------

# CRPS, CRPS skill against a day-of-year climatology, bias, spread-error ratio and
# 90 % coverage, by lead day. Metrics that are undefined when the lake is mixed
# are scored on stratified days only.
score_metrics <- function(parquet_dir, site_id, model_ids, targets_file,
                          variables = c("Ws", "b_var", "M1", "M2", "n2_max", "eta", "lambda", "z_therm", "z_n2"),
                          stratified_only = c("eta", "lambda", "z_therm", "z_n2"),
                          max_lead = 14){
  targets <- readr::read_csv(targets_file, show_col_types = FALSE) |>
    dplyr::mutate(date = as.Date(datetime))
  mixed <- targets |> dplyr::filter(variable == "prob_mixed_density") |> dplyr::select(date, o_mixed = observation)
  obs <- targets |>
    dplyr::filter(variable %in% variables, in_season(date)) |>
    dplyr::select(date, variable, observation) |>
    dplyr::left_join(mixed, by = "date") |>
    dplyr::mutate(year = lubridate::year(date), doy = lubridate::yday(date))

  purrr::map_dfr(variables, function(v){
    fc <- arrow::open_dataset(file.path(parquet_dir, paste0("site_id=", site_id))) |>
      dplyr::filter(model_id %in% model_ids, variable == v) |>
      dplyr::select(model_id, reference_datetime, datetime, parameter, prediction) |>
      dplyr::collect() |>
      dplyr::mutate(ref_date = as.Date(lubridate::as_datetime(reference_datetime)),
                    date = as.Date(lubridate::as_datetime(datetime)),
                    lead = as.integer(date - ref_date)) |>
      dplyr::filter(lead >= 1, lead <= max_lead)

    ob <- obs |> dplyr::filter(variable == v)
    if(v %in% stratified_only) ob <- ob |> dplyr::filter(o_mixed == 0)

    fc |>
      dplyr::inner_join(ob |> dplyr::select(date, observation, year, doy), by = "date") |>
      dplyr::summarise(
        observation = observation[1],
        crps  = scoringRules::crps_sample(observation[1], prediction),
        mean  = mean(prediction), sd = stats::sd(prediction),
        q05   = stats::quantile(prediction, 0.05), q95 = stats::quantile(prediction, 0.95),
        year  = year[1], doy = doy[1],
        .by = c(model_id, ref_date, date, lead)) |>
      dplyr::mutate(crps_clim = purrr::map2_dbl(observation, seq_along(observation), function(y, i){
        sel <- ob$year != year[i] & abs(ob$doy - doy[i]) <= 15
        if(sum(sel) < 5) return(NA_real_)
        scoringRules::crps_sample(y, ob$observation[sel])
      })) |>
      dplyr::summarise(
        n        = dplyr::n(),
        crps     = mean(crps),
        crpss_clim = 1 - mean(crps) / mean(crps_clim, na.rm = TRUE),
        bias     = mean(mean - observation),
        spread_error = mean(sd) / sqrt(mean((mean - observation)^2)),
        coverage90 = mean(observation >= q05 & observation <= q95),
        .by = c(model_id, lead)) |>
      dplyr::mutate(variable = v)
  })
}


# ---- Figures -----------------------------------------------------------------

theme_eval <- function() ggplot2::theme_bw(base_size = 11)

# 1. observed density difference and mixed days, with forecast P(mixed) at four leads
plot_season_overview <- function(eval_df, obs, model, leads = c(1, 3, 7, 14), threshold = 0.1){
  ob <- obs |> dplyr::filter(in_season(date)) |> dplyr::mutate(year = lubridate::year(date))
  fc <- eval_df |> dplyr::filter(model_id == model, lead %in% leads) |>
    dplyr::mutate(year = lubridate::year(date), lead = factor(paste(lead, "d"), levels = paste(leads, "d")))
  scale <- max(ob$delta_rho, na.rm = TRUE)
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = ob |> dplyr::filter(o == 1),
                       ggplot2::aes(xmin = date - 0.5, xmax = date + 0.5, ymin = -Inf, ymax = Inf),
                       fill = "grey85") +
    ggplot2::geom_line(data = ob, ggplot2::aes(date, delta_rho / scale), colour = "grey30") +
    ggplot2::geom_hline(yintercept = threshold / scale, linetype = 2, colour = "grey30") +
    ggplot2::geom_line(data = fc, ggplot2::aes(date, p_fc, colour = lead)) +
    ggplot2::facet_wrap(~year, ncol = 1, scales = "free_x") +
    ggplot2::scale_y_continuous("Forecast P(mixed)",
                                sec.axis = ggplot2::sec_axis(~ . * scale, name = "Observed density difference (kg/m3)")) +
    ggplot2::labs(x = NULL, colour = "Lead", subtitle = "Grey bands = observed mixed days") +
    theme_eval()
}

# 2. Brier skill against each baseline by lead, with bootstrap intervals
plot_bss <- function(bss_df){
  ggplot2::ggplot(bss_df, ggplot2::aes(lead, bss, ymin = lower, ymax = upper, colour = model_id, fill = model_id)) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_ribbon(alpha = 0.15, colour = NA) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1) +
    ggplot2::facet_wrap(~baseline) +
    ggplot2::labs(x = "Lead (days)", y = "Brier skill score", colour = NULL, fill = NULL) +
    theme_eval()
}

# 3. reliability diagram
plot_reliability <- function(rel_df){
  ggplot2::ggplot(rel_df, ggplot2::aes(p_mean, obs_freq, colour = model_id)) +
    ggplot2::geom_abline(linetype = 2) +
    ggplot2::geom_line() + ggplot2::geom_point(ggplot2::aes(size = n)) +
    ggplot2::facet_wrap(~lead_group) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Forecast probability", y = "Observed frequency", colour = NULL, size = "Forecasts") +
    theme_eval()
}

# 4. how many days ahead each onset was flagged
plot_onset_leads <- function(onset_df){
  ggplot2::ggplot(onset_df, ggplot2::aes(warning_lead, fill = factor(year))) +
    ggplot2::geom_bar() +
    ggplot2::facet_wrap(~model_id) +
    ggplot2::labs(x = "Warning lead time (days)", y = "Mixing onsets", fill = "Year") +
    theme_eval()
}

# 5. CRPS skill and spread-error ratio of the continuous metrics
plot_metric_skill <- function(metric_df, variables = c("Ws", "b_var", "M1", "n2_max")){
  metric_df |>
    dplyr::filter(variable %in% variables) |>
    tidyr::pivot_longer(c(crpss_clim, spread_error), names_to = "score") |>
    dplyr::mutate(score = dplyr::recode(score, crpss_clim = "CRPS skill vs climatology",
                                        spread_error = "Spread / error (1 = honest)")) |>
    ggplot2::ggplot(ggplot2::aes(lead, value, colour = model_id)) +
    ggplot2::geom_hline(data = tibble::tibble(score = c("CRPS skill vs climatology", "Spread / error (1 = honest)"),
                                              y = c(0, 1)),
                        ggplot2::aes(yintercept = y), linetype = 2) +
    ggplot2::geom_line() +
    ggplot2::facet_grid(score ~ variable, scales = "free_y") +
    ggplot2::labs(x = "Lead (days)", y = NULL, colour = NULL) +
    theme_eval()
}

# 6. live 2026 skill next to the hindcast
plot_live_vs_hindcast <- function(summary_df){
  ggplot2::ggplot(summary_df, ggplot2::aes(lead, bss_markov, colour = period)) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1) +
    ggplot2::labs(x = "Lead (days)", y = "Brier skill vs Markov chain", colour = NULL) +
    theme_eval()
}


# ---- 2026 live forecasts -------------------------------------------------------

# Live forecasts from the OSN bucket, mixed flag recomputed at the same depths as
# the hindcast (the live prob_mixed_density uses 0.5 and 5 m).
read_live_member_mixing <- function(model_id, site_id, mix_depths, mix_threshold, from, to,
                                    bucket = "bio230121-bucket01/flare/forecasts/parquet",
                                    endpoint = "amnh1.osn.mghpcc.org"){
  s3 <- arrow::s3_bucket(paste0(bucket, "/site_id=", site_id), endpoint_override = endpoint, anonymous = TRUE)
  mid <- model_id
  arrow::open_dataset(s3) |>
    dplyr::filter(model_id == mid, variable == "temperature", depth %in% mix_depths,
                  reference_date >= as.character(from), reference_date <= as.character(to)) |>
    dplyr::select(model_id, reference_datetime, datetime, parameter, depth, prediction) |>
    dplyr::collect() |>
    members_to_mixing(mix_depths, mix_threshold)
}

# Observed mixed flag for 2026 from the ORM-buoy GitHub CSV (0.5-4 m profile).
read_observed_mixing_2026 <- function(url, mix_depths, mix_threshold){
  readr::read_csv(url, show_col_types = FALSE) |>
    dplyr::filter(variable == "temperature", depth %in% mix_depths) |>
    dplyr::mutate(date = as.Date(datetime), depth = ifelse(depth == mix_depths[1], "top", "bottom")) |>
    dplyr::select(date, depth, observation) |>
    tidyr::pivot_wider(names_from = depth, values_from = observation) |>
    tidyr::drop_na() |>
    dplyr::mutate(delta_rho = rLakeAnalyzer::water.density(bottom) - rLakeAnalyzer::water.density(top),
                  o = as.numeric(delta_rho < mix_threshold),
                  obs_uncertain = FALSE) |>
    dplyr::select(date, o, delta_rho, obs_uncertain)
}
