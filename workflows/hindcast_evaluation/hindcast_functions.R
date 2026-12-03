# =============================================================================
# Helper functions for steps 1-5 of run_hindcast_evaluation.R
#   Step 1  check_live_config()
#   Step 2  check_core_metrics()
#   Step 3  get_raw_targets(), flag_linear_runs(), build_hindcast_targets()
#   Step 4  hindcast_dates(), write_hindcast_configs(), download_hindcast_met(),
#           make_metperfect_drivers()
#   Step 5  run_hindcast()
# Needs core_metrics(), truncate_hypsography(), get_nml_morphometry() and
# add_metrics() from workflows/glm_flare_v4/add_metrics.R.
# =============================================================================


# ---- Step 1: make sure the live run file is untouched -----------------------

# Stops if configure_run.yml (read by the daily GitHub Action) has uncommitted
# changes. The hindcast never writes to it; this catches older scripts that did.
check_live_config <- function(lake_directory, config_set_name){
  f <- file.path("configuration", config_set_name, "configure_run.yml")
  changed <- tryCatch(
    system2("git", c("-C", lake_directory, "diff", "--name-only", "--", f), stdout = TRUE),
    error = function(e) { warning("git not found: cannot check ", f); character(0) })
  if(length(changed) > 0){
    stop(f, " has uncommitted changes. Restore it before running the hindcast:\n",
         "  git checkout ", f)
  }
  message("Step 1: ", f, " is unchanged.")
  invisible(TRUE)
}


# ---- Step 2: sanity check of core_metrics() ---------------------------------

# A uniform profile must give Ws ~ 0 and a warm-over-cold profile Ws > 0;
# the basin volume from the integration must match the hypsography.
check_core_metrics <- function(nml_file){
  hyps <- get_nml_morphometry(nml_file)
  depth_area <- max(hyps$H) - hyps$H
  z <- seq(0, 6, by = 0.5)

  mixed  <- core_metrics(rep(15, length(z)), z, depth_area, hyps$A)
  strat  <- core_metrics(ifelse(z < 2.5, 22, 12), z, depth_area, hyps$A)

  o <- order(depth_area)
  V_hyps <- sum(diff(depth_area[o]) * (head(hyps$A[o], -1) + tail(hyps$A[o], -1)) / 2)

  stopifnot(abs(mixed$Ws) < 1e-6, strat$Ws > 0, strat$M1 > 0, strat$lambda > 0)
  message(sprintf("Step 2: core_metrics() OK. Basin volume %.0f m3; stratified test profile Ws = %.1f J/m2.",
                  V_hyps, strat$Ws))
  invisible(list(mixed = mixed, stratified = strat))
}


# ---- Step 3: observations for assimilation and scoring ----------------------

# The 2021-2023 targets live in the OSN bucket under the same file name the live
# workflow writes locally, so a separate raw copy is kept.
get_raw_targets <- function(lake_directory, raw_file, site_id,
                            bucket = "bio230121-bucket01/flare/targets",
                            endpoint = "amnh1.osn.mghpcc.org"){
  if(file.exists(raw_file)) return(readr::read_csv(raw_file, show_col_types = FALSE))

  local_copy <- file.path(lake_directory, "targets", site_id, paste0(site_id, "-targets-insitu.csv"))
  raw <- NULL
  if(file.exists(local_copy)){
    tmp <- readr::read_csv(local_copy, show_col_types = FALSE)
    if(min(as.Date(tmp$datetime), na.rm = TRUE) < as.Date("2024-01-01")) raw <- tmp
  }
  if(is.null(raw)){
    file_name <- paste0(site_id, "-targets-insitu.csv")
    url <- paste0("https://", endpoint, "/", bucket, "/", site_id, "/", file_name)
    raw <- tryCatch(
      # 1. public HTTPS read (the bucket allows anonymous reads)
      readr::read_csv(url, show_col_types = FALSE),
      error = function(e1) tryCatch({
        # 2. anonymous S3 read of the single file through arrow
        s3 <- arrow::s3_bucket(paste0(bucket, "/", site_id), endpoint_override = endpoint, anonymous = TRUE)
        stream <- s3$OpenInputStream(file_name)
        on.exit(stream$close())
        arrow::read_csv_arrow(stream) |> as.data.frame()
      }, error = function(e2) stop(
        "Could not read ", url, "\n  (", conditionMessage(e1), ")\n",
        "Download it with FLAREr::flare_get_file() as in reforecast.R and save it as ", raw_file)))
  }
  if(min(as.Date(raw$datetime), na.rm = TRUE) >= as.Date("2024-01-01")){
    stop("The targets file starts on ", min(as.Date(raw$datetime), na.rm = TRUE),
         ", not in 2021. Get the 2021-2023 file from OSN and save it as ", raw_file)
  }
  dir.create(dirname(raw_file), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(raw, raw_file)
  raw
}

# TRUE for values inside a stretch of >= min_len days that lies exactly on a
# straight line, i.e. values that were most likely filled by linear interpolation.
flag_linear_runs <- function(values, min_len = 5, tol = 1e-6){
  n <- length(values)
  flag <- rep(FALSE, n)
  if(n < 3) return(flag)
  straight <- abs(diff(values, differences = 2)) < tol   # point i..i+2 collinear
  straight[is.na(straight)] <- FALSE
  r <- rle(straight)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  for(k in which(r$values & r$lengths + 2 >= min_len)){
    flag[starts[k]:(ends[k] + 2)] <- TRUE
  }
  flag
}

# Builds the file FLARE assimilates and the evaluation scores against:
#   - temperature at all depths, without gap-filled stretches
#   - observed metrics recomputed with core_metrics() on metric_depths
#   - observed prob_mixed_density (0/1) and delta_rho from the mix_depths test
# Also returns, per day, the share of 500 noisy profiles that test as mixed.
build_hindcast_targets <- function(raw, nml_file, site_id, first_date, last_date,
                                   metric_depths, mix_depths, mix_threshold,
                                   obs_sd = 0.25, n_draws = 500){

  # one numeric value per day and depth: numbers stored as text become numeric,
  # missing or non-numeric values are dropped, sub-daily or duplicate rows are averaged
  temp <- raw |>
    dplyr::filter(variable == "temperature") |>
    dplyr::mutate(date = as.Date(lubridate::as_datetime(datetime)),
                  depth = suppressWarnings(as.numeric(depth)),
                  observation = suppressWarnings(as.numeric(observation))) |>
    dplyr::filter(is.finite(observation), is.finite(depth),
                  date >= first_date, date <= last_date) |>
    dplyr::summarise(observation = mean(observation), n_raw = dplyr::n(), .by = c(date, depth)) |>
    dplyr::mutate(datetime = lubridate::as_datetime(date), variable = "temperature")
  if(any(temp$n_raw > 1)){
    message("Step 3: ", sum(temp$n_raw > 1), " day-depths had more than one value and were averaged.")
  }
  temp <- temp |>
    dplyr::select(-n_raw) |>
    dplyr::arrange(depth, date) |>
    dplyr::group_by(depth) |>
    dplyr::mutate(gap_filled = flag_linear_runs(observation)) |>
    dplyr::ungroup()

  flagged <- sort(unique(temp$date[temp$gap_filled]))
  if(length(flagged) > 0){
    stretch <- cumsum(c(1, diff(flagged) != 1))
    ranges  <- tapply(flagged, stretch, function(d) paste(min(d), "to", max(d)))
    message("Step 3: values that look gap-filled (straight lines) are left out: ",
            paste(ranges, collapse = "; "))
  }
  temp <- temp |> dplyr::filter(!gap_filled)

  hyps <- get_nml_morphometry(nml_file)
  cut  <- truncate_hypsography(max(hyps$H) - hyps$H, hyps$A, max(metric_depths))

  metrics <- temp |>
    dplyr::filter(depth %in% metric_depths) |>
    dplyr::group_by(datetime) |>
    dplyr::filter(dplyr::n_distinct(depth) == length(metric_depths)) |>
    dplyr::arrange(depth, .by_group = TRUE) |>
    dplyr::group_modify(~ tryCatch({
      m <- core_metrics(.x$observation, .x$depth, cut$depth, cut$area)
      rho <- rLakeAnalyzer::water.density(.x$observation[match(mix_depths, .x$depth)])
      m$delta_rho <- rho[2] - rho[1]
      m$prob_mixed_density <- as.numeric(m$delta_rho < mix_threshold)
      m
    }, error = function(e){
      message("Step 3: no metrics for ", format(.y$datetime), " (", conditionMessage(e), ")")
      tibble::tibble()
    })) |>
    dplyr::ungroup() |>
    tidyr::pivot_longer(-datetime, names_to = "variable", values_to = "observation") |>
    dplyr::mutate(depth = NA_real_)

  targets <- dplyr::bind_rows(
    temp |> dplyr::select(datetime, depth, observation, variable),
    metrics) |>
    dplyr::mutate(site_id = site_id) |>
    dplyr::select(datetime, site_id, depth, observation, variable) |>
    dplyr::arrange(variable, datetime, depth)

  # observation noise: how often does the mixed flag survive a 0.25 degC sensor error?
  pair <- temp |>
    dplyr::filter(depth %in% mix_depths) |>
    dplyr::select(date, depth, observation) |>
    tidyr::pivot_wider(names_from = depth, values_from = observation, names_prefix = "t") |>
    dplyr::select(date, t_top = dplyr::all_of(paste0("t", mix_depths[1])),
                  t_bottom = dplyr::all_of(paste0("t", mix_depths[2]))) |>
    tidyr::drop_na()
  noise <- pair |>
    dplyr::rowwise() |>
    dplyr::mutate(p_mixed_noise = mean(
      rLakeAnalyzer::water.density(t_bottom + rnorm(n_draws, 0, obs_sd)) -
        rLakeAnalyzer::water.density(t_top + rnorm(n_draws, 0, obs_sd)) < mix_threshold)) |>
    dplyr::ungroup() |>
    dplyr::transmute(date, p_mixed_noise, obs_uncertain = p_mixed_noise > 0.05 & p_mixed_noise < 0.95)

  list(targets = targets, noise = noise)
}


# ---- Step 4: hindcast set-up -------------------------------------------------

# Reference dates: daily in daily_months (stratified season), every winter_step
# days otherwise. The first date only finishes the spin-up (no forecast).
hindcast_dates <- function(first_date, last_date, daily_months = 4:10, winter_step = 7){
  d <- seq(first_date, last_date, by = "day")
  keep <- lubridate::month(d) %in% daily_months | (as.numeric(d - first_date) %% winter_step == 0)
  d[keep]
}

# One FLARE config and one run template per experiment, derived from the live
# configure_flare_glm.yml. Only the hindcast-specific settings change:
# archived GEFS from drivers/met, local storage, hindcast targets, no plots.
write_hindcast_configs <- function(lake_directory, config_set_name, experiments,
                                   obs_filename, spinup_start, first_date,
                                   base_flare_file = "configure_flare_glm.yml"){
  dir  <- file.path(lake_directory, "configuration", config_set_name)
  base <- yaml::read_yaml(file.path(dir, base_flare_file))

  for(e in names(experiments)){
    cfg <- base
    cfg$met$use_openmeteo         <- FALSE
    cfg$met$local_met_directory   <- "drivers/met"
    cfg$met$future_met_use_s3     <- FALSE
    cfg$met$historical_met_use_s3 <- FALSE
    cfg$met$future_met_model      <- paste0("gefs-v12/", experiments[[e]]$future_met,
                                            "/reference_datetime={reference_date}/site_id={site_id}")
    cfg$met$historical_met_model  <- "gefs-v12/stage3/site_id={site_id}"
    cfg$da_setup$obs_filename     <- obs_filename
    cfg$da_setup$da_method        <- experiments[[e]]$da_method
    cfg$output_settings$generate_plots <- FALSE

    flare_file <- paste0("configure_flare_glm_", e, ".yml")
    yaml::write_yaml(cfg, file.path(dir, flare_file))

    run <- list(restart_file = NA,
                start_datetime = paste(spinup_start, "00:00:00"),
                end_datetime = NA,
                forecast_start_datetime = paste(first_date, "00:00:00"),
                forecast_horizon = 0,
                sim_name = e,
                configure_flare = flare_file,
                use_s3 = FALSE,
                use_faasr = FALSE)
    yaml::write_yaml(run, file.path(dir, paste0("configure_run_", e, ".yml")))
  }
  message("Step 4: wrote configs for ", paste(names(experiments), collapse = ", "))
}

# Archived GEFS forecasts (stage 2) for every reference date, and GEFS analysis
# (stage 3) for the whole period, via workflows/reforecast/get_met.R.
# Dates already on disk are skipped, so this can be stopped and restarted.
download_hindcast_met <- function(lake_directory, ref_dates, site_id, bbox, horizon = 14){
  old <- setwd(lake_directory); on.exit(setwd(old))
  source(file.path("workflows", "reforecast", "get_met.R"), local = TRUE)

  stage2 <- file.path("drivers", "met", "gefs-v12", "stage2")
  have <- file.exists(file.path(stage2, paste0("reference_datetime=", ref_dates),
                                paste0("site_id=", site_id), "part-0.parquet"))
  message("Step 4: ", sum(!have), " of ", length(ref_dates), " GEFS forecasts to download")
  for(d in as.character(ref_dates[!have])){
    message("  GEFS forecast ", d)
    .run_get_met_py(stage = "stage2", site_id = site_id, bbox = bbox, reference_datetime = as.Date(d))
  }

  stage3 <- file.path("drivers", "met", "gefs-v12", "stage3", paste0("site_id=", site_id))
  if(!dir.exists(stage3)){
    message("Step 4: downloading GEFS analysis")
    .run_get_met_py(stage = "stage3", site_id = site_id, bbox = bbox,
                    reference_datetime = min(ref_dates) - 30,
                    end_date = max(ref_dates) + horizon + 1)
  }
  invisible(TRUE)
}

# "Perfect weather" forecasts: the GEFS analysis for the forecast days, written in
# the stage 2 layout so FLARE can read it as if it were a forecast.
make_metperfect_drivers <- function(lake_directory, ref_dates, site_id, horizon = 14){
  base   <- file.path(lake_directory, "drivers", "met", "gefs-v12")
  stage3 <- arrow::open_dataset(file.path(base, "stage3", paste0("site_id=", site_id))) |> dplyr::collect()
  for(d in as.character(ref_dates)){
    out <- file.path(base, "stage2_metperfect", paste0("reference_datetime=", d), paste0("site_id=", site_id))
    if(file.exists(file.path(out, "part-0.parquet"))) next
    start <- lubridate::as_datetime(d)
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    stage3 |>
      dplyr::filter(datetime >= start, datetime <= start + lubridate::days(horizon + 1)) |>
      arrow::write_parquet(file.path(out, "part-0.parquet"))
  }
  message("Step 4: perfect-weather drivers ready")
}


# ---- Step 5: run the hindcast -----------------------------------------------

# One unbroken assimilation chain: each run starts from the restart file of the
# previous one, assimilates the observations in between and forecasts 14 days.
# Finished dates (forecast + restart on disk) are skipped, so the loop can resume.
run_hindcast <- function(lake_directory, config_set_name, experiment, ref_dates, spinup_start,
                         site_id, nml_file, metric_depths, mix_depths, mix_threshold, horizon = 14){

  run_file    <- paste0("configure_run_", experiment, ".yml")
  restart_dir <- file.path(lake_directory, "restart", site_id, experiment)
  parquet_dir <- file.path(lake_directory, "forecasts", "parquet")
  dir.create(restart_dir, recursive = TRUE, showWarnings = FALSE)

  starts <- c(spinup_start, head(ref_dates, -1))
  restart_file <- NA

  for(i in seq_along(ref_dates)){
    ref <- ref_dates[i]
    done_fc <- dir.exists(file.path(parquet_dir, paste0("site_id=", site_id),
                                    paste0("model_id=", experiment), paste0("reference_date=", ref)))
    done_rs <- list.files(restart_dir, pattern = paste0("^", site_id, "-", ref, "-.*\\.zip$"))
    if(done_fc && length(done_rs) > 0){
      restart_file <- done_rs[1]
      next
    }

    message(sprintf("Step 5 [%s] %d/%d: forecast from %s", experiment, i, length(ref_dates), ref))

    run_config <- yaml::read_yaml(file.path(lake_directory, "configuration", config_set_name, run_file))
    run_config$start_datetime          <- paste(starts[i], "00:00:00")
    run_config$forecast_start_datetime <- paste(ref, "00:00:00")
    run_config$forecast_horizon        <- if(i == 1) 0 else horizon   # first run = spin-up only
    run_config$restart_file            <- restart_file
    yaml::write_yaml(run_config, file.path(restart_dir, run_file))

    out <- FLAREr::run_flare(lake_directory = lake_directory,
                             configure_run_file = run_file,
                             config_set_name = config_set_name,
                             clean_start = FALSE,
                             sim_name = experiment)
    restart_file <- basename(out$restart_file)

    if(run_config$forecast_horizon > 0){
      add_metrics(use_s3 = FALSE, site_id = site_id,
                  forecast_start_datetime = run_config$forecast_start_datetime,
                  sim_name = experiment, bucket = NULL, endpoint = NULL,
                  local_dir = parquet_dir, nml_file = nml_file,
                  metric_depths = metric_depths, mix_depths = mix_depths,
                  mix_threshold = mix_threshold)
    }
  }
  message("Step 5: ", experiment, " finished.")
}
