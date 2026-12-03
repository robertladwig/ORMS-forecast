# =============================================================================
# Hindcast evaluation of mixing forecasts for Ormstrup Sø, 2021-2023
#
# Follows the work plan in "ORMS hindcast evaluation plan: forecasting lake
# mixing", one block per step:
#
#   Step 1  Protect the live config (configure_run.yml is never written)
#   Step 2  Check core_metrics() in add_metrics.R
#   Step 3  Build the hindcast targets (observed metrics on 1-4 m, mixed flag,
#           gap-filled days removed, observation-noise flags)
#   Step 4  Prepare the hindcast (configs, dates, archived GEFS weather)
#   Step 5  Run the hindcasts (FLARE + add_metrics, resumable)
#   Step 6  Score (mixing events, baselines, continuous metrics, 2026 check)
#   Step 7  Report (tables and figures)
#
# How to use: open the project in RStudio, set the switches under "Which steps
# to run", and source this file. Each step writes its results to disk, so the
# steps can be run on different days. Steps 4 and 5 take long (downloads, about
# 700 FLARE runs per experiment) and can be stopped and restarted.
# =============================================================================

library(tidyverse)
library(lubridate)

lake_directory  <- here::here()
config_set_name <- "glm_flare_v4"
site_id         <- "ORMS"

source(file.path(lake_directory, "workflows", "glm_flare_v4", "add_metrics.R"))
source(file.path(lake_directory, "workflows", "hindcast_evaluation", "hindcast_functions.R"))
source(file.path(lake_directory, "workflows", "hindcast_evaluation", "evaluation_functions.R"))


# ---- Which steps to run -------------------------------------------------------

run_step <- c(
  step1_protect_config = TRUE,
  step2_check_metrics  = TRUE,
  step3_targets        = TRUE,
  step4_prepare        = FALSE,
  step5_run            = FALSE,
  step6_score          = FALSE,
  step7_report         = FALSE
)


# ---- Settings -------------------------------------------------------------------

# Period: model starts 15 Dec 2020; observations 1 Jan 2021 - 31 Dec 2023
spinup_start <- as_date("2020-12-15")
first_date   <- as_date("2021-01-01")
last_date    <- as_date("2023-12-31")

# Depths shared by the 2021-2023 (1-4.5 m) and 2026 (0.5-4 m) buoy records
metric_depths <- c(1, 2, 3, 4)     # profile used for Ws, M1, M2, lambda, ...
mix_depths    <- c(1, 4)           # top and bottom of the density test
mix_threshold <- 0.1               # kg m-3; below this the column counts as mixed
obs_sd        <- 0.25              # degC, as in observations_config_aed.csv
horizon       <- 14                # days

# Experiments (model_id = name). future_met = folder under drivers/met/gefs-v12
experiments <- list(
  reforecast_gefs       = list(future_met = "stage2",            da_method = "enkf"),  # main result
  reforecast_metperfect = list(future_met = "stage2_metperfect", da_method = "enkf"),  # no weather-forecast error
  reforecast_noDA       = list(future_met = "stage2",            da_method = "none")   # no assimilation
)
experiments_to_run <- c("reforecast_gefs")    # add the other two when compute allows

# Files
nml_file          <- file.path(lake_directory, "configuration", config_set_name, "glm3.nml")
raw_targets_file  <- file.path(lake_directory, "targets", site_id, "ORMS-targets-insitu-2021-2023-raw.csv")
targets_name      <- "ORMS-targets-insitu-hindcast.csv"   # FLARE reads it from targets/ORMS/
targets_file      <- file.path(lake_directory, "targets", site_id, targets_name)
noise_file        <- file.path(lake_directory, "targets", site_id, "ORMS-obs-noise-hindcast.csv")
parquet_dir       <- file.path(lake_directory, "forecasts", "parquet")
output_dir        <- file.path(lake_directory, "hindcast_evaluation_output")
dir.create(output_dir, showWarnings = FALSE)

# GEFS grid cell around the lake (from download_met.R)
bbox <- c(left = 9.633681651222531, bottom = 56.32512281611785,
          right = 9.645247335840416, top = 56.32726436739858)

# Live system, for the 2026 check
live_model_id    <- "flare_glm_v4_gefs_seamless"
live_targets_url <- "https://raw.githubusercontent.com/computational-limnology/ORM-buoy/refs/heads/main/output/orm_long_processed.csv"
live_period      <- c(as_date("2026-07-14"), as_date("2026-10-16"))

set.seed(200)


# ---- Step 1: protect the live config -----------------------------------------
# configure_run.yml drives the daily GitHub Action. This pipeline only writes
# configure_run_<experiment>.yml files; the check stops if anything changed it.

if(run_step["step1_protect_config"]){
  check_live_config(lake_directory, config_set_name)
}


# ---- Step 2: check core_metrics() -------------------------------------------------
# Ws, M1, M2 and lambda follow SchmidtR; integrals run over depth.

if(run_step["step2_check_metrics"]){
  check_core_metrics(nml_file)
}


# ---- Step 3: hindcast targets ----------------------------------------------------
# Output: targets/ORMS/ORMS-targets-insitu-hindcast.csv (temperature + observed
# metrics + observed prob_mixed_density) and ORMS-obs-noise-hindcast.csv.

if(run_step["step3_targets"]){
  raw <- get_raw_targets(lake_directory, raw_targets_file, site_id)

  built <- build_hindcast_targets(raw, nml_file, site_id,
                                  first_date = first_date, last_date = last_date,
                                  metric_depths = metric_depths, mix_depths = mix_depths,
                                  mix_threshold = mix_threshold, obs_sd = obs_sd)
  write_csv(built$targets, targets_file)
  write_csv(built$noise, noise_file)

  # quick look: mixed days and onsets per year in May-September
  built$targets |>
    filter(variable == "prob_mixed_density") |>
    mutate(date = as_date(datetime), year = year(date)) |>
    arrange(date) |>
    mutate(onset = observation == 1 & lag(observation) == 0) |>
    filter(month(date) %in% 5:9) |>
    summarise(days = n(), mixed = sum(observation), onsets = sum(onset, na.rm = TRUE), .by = year) |>
    print()
  message("Step 3: ", sum(built$noise$obs_uncertain), " days have a mixed flag that flips under sensor noise.")
}


# ---- Step 4: prepare the hindcast -----------------------------------------------
# Daily forecasts April-October, weekly otherwise; archived GEFS forecasts as issued.

ref_dates <- hindcast_dates(first_date, last_date)

if(run_step["step4_prepare"]){
  message("Step 4: ", length(ref_dates), " reference dates from ", min(ref_dates), " to ", max(ref_dates))

  write_hindcast_configs(lake_directory, config_set_name, experiments[experiments_to_run],
                         obs_filename = targets_name, spinup_start = spinup_start, first_date = first_date)

  download_hindcast_met(lake_directory, ref_dates, site_id, bbox, horizon = horizon)

  if("reforecast_metperfect" %in% experiments_to_run){
    make_metperfect_drivers(lake_directory, ref_dates, site_id, horizon = horizon)
  }
}


# ---- Step 5: run the hindcasts -----------------------------------------------------
# Output: forecasts/parquet/site_id=ORMS/model_id=<experiment>/... with temperature,
# the add_metrics() variables on 1-4 m and prob_mixed_density (1 m vs 4 m).

if(run_step["step5_run"]){
  Sys.setenv("GLM_PATH" = GLMAEDr::glm_path())
  for(e in experiments_to_run){
    run_hindcast(lake_directory, config_set_name, experiment = e, ref_dates = ref_dates,
                 spinup_start = spinup_start, site_id = site_id, nml_file = nml_file,
                 metric_depths = metric_depths, mix_depths = mix_depths,
                 mix_threshold = mix_threshold, horizon = horizon)
  }
}


# ---- Step 6: score --------------------------------------------------------------------
# Mixing events scored 15 Apr - 15 Oct only, per lead day, against persistence,
# a Markov chain and a day-of-year climatology (each fitted on the other years).

if(run_step["step6_score"]){
  obs <- read_observed_mixing(targets_file, noise_file)

  members <- read_member_mixing(parquet_dir, site_id, experiments_to_run, mix_depths, mix_threshold, horizon)
  probs   <- forecast_probabilities(members, windows = c(3, 7))

  # Event 1: mixed on the target day
  eval_daily <- add_baselines(probs$daily, obs) |>
    filter(in_season(date), !obs_uncertain) |>
    mutate(year = year(date), part = season_part(date))

  # Event 2: any mixing in the next 3 or 7 days
  eval_window <- add_window_baselines(probs$window, obs) |>
    filter(in_season(ref_date)) |>
    mutate(year = year(ref_date), part = season_part(ref_date))

  scores <- list(
    by_lead        = brier_summary(eval_daily, by = c("model_id", "lead")),
    by_lead_year   = brier_summary(eval_daily, by = c("model_id", "lead", "year")),
    by_lead_part   = brier_summary(eval_daily, by = c("model_id", "lead", "part")),
    window         = brier_summary(eval_window, by = c("model_id", "k")),
    bss_bootstrap  = bind_rows(lapply(c("p_pers", "p_markov", "p_clim"),
                                      function(b) bootstrap_bss(eval_daily, ref_col = b))),
    reliability    = reliability_table(eval_daily),
    contingency    = contingency_table(eval_daily),
    onsets         = onset_lead_times(eval_daily, obs),
    false_alarms   = false_alarms(eval_daily),
    metrics        = score_metrics(parquet_dir, site_id, experiments_to_run, targets_file)
  )

  # 2026 check: live forecasts, same depths, baselines fitted on 2021-2023
  scores$live_2026 <- tryCatch({
    obs_2026 <- read_observed_mixing_2026(live_targets_url, mix_depths, mix_threshold)
    live <- read_live_member_mixing(live_model_id, site_id, mix_depths, mix_threshold,
                                    from = live_period[1], to = live_period[2])
    add_baselines(forecast_probabilities(live)$daily, obs_2026, history = obs) |>
      brier_summary(by = c("model_id", "lead"))
  }, error = function(e) { warning("2026 check skipped: ", conditionMessage(e)); NULL })

  saveRDS(list(scores = scores, eval_daily = eval_daily, obs = obs),
          file.path(output_dir, "scores.rds"))
  iwalk(scores, ~ if(!is.null(.x)) write_csv(.x, file.path(output_dir, paste0("scores_", .y, ".csv"))))
  message("Step 6: scores written to ", output_dir)
}


# ---- Step 7: report ----------------------------------------------------------------
# Six figures in hindcast_evaluation_output/, plus the headline numbers.

if(run_step["step7_report"]){
  res <- readRDS(file.path(output_dir, "scores.rds"))
  s <- res$scores
  main_model <- experiments_to_run[1]

  save_fig <- function(p, name, w = 9, h = 6) ggsave(file.path(output_dir, name), p, width = w, height = h)

  save_fig(plot_season_overview(res$eval_daily, res$obs, main_model, threshold = mix_threshold),
           "fig1_season_overview.png", h = 8)
  save_fig(plot_bss(s$bss_bootstrap), "fig2_brier_skill.png", h = 4)
  save_fig(plot_reliability(s$reliability), "fig3_reliability.png", h = 4)
  save_fig(plot_onset_leads(s$onsets), "fig4_onset_warning_lead.png", h = 4)
  save_fig(plot_metric_skill(s$metrics), "fig5_metric_skill.png")
  if(!is.null(s$live_2026)){
    both <- bind_rows(s$by_lead |> filter(model_id == main_model) |> mutate(period = "Hindcast 2021-2023"),
                      s$live_2026 |> mutate(period = "Live 2026"))
    save_fig(plot_live_vs_hindcast(both), "fig6_live_vs_hindcast.png", h = 4)
  }

  # Headline: the longest lead at which the forecast still beats each baseline
  # (lower end of the 90 % bootstrap interval above zero)
  s$bss_bootstrap |>
    filter(lower > 0) |>
    summarise(useful_lead_days = max(lead), .by = c(model_id, baseline)) |>
    print()

  s$onsets |>
    summarise(onsets = n(), median_warning_lead = median(warning_lead),
              warned_3_days_ahead = mean(warning_lead >= 3), .by = model_id) |>
    print()

  message("Step 7: figures written to ", output_dir)
}
