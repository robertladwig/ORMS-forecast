# trapezoidal integral of y over x (x = depth axis first)
.trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)

# Mixing metrics of one temperature profile.
# Definitions of Ws, M1, M2 and lambda follow SchmidtR (R/core.R, .moments()):
#   rho_hat = (1/V) int rho A dz                    volume-mean density
#   C1      = (1/V) int (rho - rho_hat)(z - z_v)   A dz
#   C2      = (1/V) int (rho - rho_hat)(z - z_v)^2 A dz
#   Ws      = g * zhat * C1,  zhat = V / A0         Schmidt stability (J m-2)
#   M1      = g * C1 / rho_hat                      (m2 s-2)
#   M2      = g * C2 / rho_hat                      (m3 s-2)
#   lambda  = C2 / C1 = M2 / M1                     (m)
core_metrics <- function(in_temp, in_depth_temp, in_depth_area, in_area, dz = 0.1,
                         g = 9.81){

  max_depth <- max(in_depth_area, in_depth_temp, na.rm = TRUE)

  # regular depth grid, z positive downward from the surface
  depth <- seq(0, max_depth, by = dz)

  area <- approx(x = in_depth_area, y = in_area, xout = depth, method = 'linear', rule = 2)$y
  temp <- approx(x = in_depth_temp, y = in_temp, xout = depth, method = 'linear', rule = 2)$y
  temp <- zoo::na.approx(temp)

  rho <- rLakeAnalyzer::water.density(temp)

  # ---- Basin geometry ----
  V    <- .trapz(depth, area)                  # volume
  z_v  <- .trapz(depth, depth * area) / V      # centre of volume
  A0   <- area[1]                              # surface area
  zhat <- V / A0                               # mean depth

  # ---- Density moments ----
  rho_hat <- .trapz(depth, rho * area) / V
  rho_p   <- rho - rho_hat
  z_p     <- depth - z_v

  C1 <- .trapz(depth, rho_p * z_p   * area) / V
  C2 <- .trapz(depth, rho_p * z_p^2 * area) / V

  Ws     <- g * zhat * C1
  M1     <- g * C1 / rho_hat
  M2     <- g * C2 / rho_hat
  lambda <- C2 / C1

  # ---- Correlation of density and depth (volume-weighted) ----
  sigma_rho <- sqrt(.trapz(depth, rho_p^2 * area) / V)
  sigma_z   <- sqrt(.trapz(depth, z_p^2   * area) / V)
  eta <- C1 / (sigma_rho * sigma_z)

  # ---- Buoyancy variance (volume-weighted) ----
  b_z   <- -g * rho_p / rho_hat
  b_var <- .trapz(depth, b_z^2 * area) / V

  # ---- Position and sharpness of the gradient ----
  z_therm <- rLakeAnalyzer::thermo.depth(wtr = temp, depths = depth)
  z_n2    <- rLakeAnalyzer::center.buoyancy(wtr = temp, depths = depth)
  n2      <- rLakeAnalyzer::buoyancy.freq(wtr = temp, depths = depth)
  n2_max  <- max(n2, na.rm = TRUE)

  return(data.frame(Ws = Ws,
                    M1 = M1, M2 = M2, eta = eta, lambda = lambda,
                    z_therm = z_therm, z_n2 = z_n2, n2_max = n2_max,
                    b_var = b_var))

}

get_nml_morphometry <- function(nml_file){

  lines <- readLines(nml_file, warn = FALSE)
  lines <- sub("!.*$", "", lines)

  get_value <- function(var_name){
    pattern <- paste0("^\\s*", var_name, "\\s*=")
    line <- lines[grepl(pattern, lines)][1]
    value_str <- sub(pattern, "", line)
    as.numeric(trimws(strsplit(value_str, ",")[[1]]))
  }

  list(H = get_value("H"), A = get_value("A"))
}

# Cut the hypsography at max_depth (interpolating the area there), so that
# metrics computed on a partial profile use the matching part of the basin.
truncate_hypsography <- function(depth_area, area, max_depth){
  o <- order(depth_area); depth_area <- depth_area[o]; area <- area[o]
  keep <- depth_area < max_depth
  list(depth = c(depth_area[keep], max_depth),
       area  = c(area[keep], approx(depth_area, area, xout = max_depth, rule = 2)$y))
}

# metric_depths: NULL = use every modelled depth (live forecasts);
#                a vector (e.g. c(1, 2, 3, 4)) = only those depths, with the
#                hypsography cut at the deepest one (hindcast evaluation).
# mix_depths:    top and bottom depth of the density test for prob_mixed_density.
# mix_threshold: density difference (kg m-3) below which a member counts as mixed.
add_metrics <- function(use_s3, site_id, forecast_start_datetime, sim_name, bucket, endpoint, local_dir, nml_file,
                        metric_depths = NULL, mix_depths = c(0.5, 5.0), mix_threshold = 0.1){

  morphometry <- get_nml_morphometry(nml_file)
  in_area <- morphometry$A
  in_depth_area <- max(morphometry$H) - morphometry$H
  if(!is.null(metric_depths)){
    hyps <- truncate_hypsography(in_depth_area, in_area, max(metric_depths))
    in_depth_area <- hyps$depth
    in_area <- hyps$area
  }

  if(use_s3){
    s3 <- arrow::s3_bucket(paste0(bucket, "/site_id=", site_id),
                           endpoint_override = endpoint,
                           anonymous = TRUE)
  }else{
    s3 <- local_dir
  }

  ref_date <- as.character(lubridate::as_date(forecast_start_datetime))
  forecast_df <- arrow::open_dataset(s3) |>
    filter(model_id == sim_name,
           reference_date == ref_date) |>
    collect() |>
    mutate(datetime = lubridate::as_datetime(datetime),
           site_id = site_id) |>
    # drop metrics from an earlier call, so running add_metrics() twice
    # replaces them instead of duplicating them
    filter(!(variable %in% c("prob_mixed_density", "Ws", "M1", "M2", "eta", "lambda",
                             "m_ratio", "z_therm", "z_n2", "n2_max", "b_var")))

  # Calculate probability of being mixed
  min_depth <- mix_depths[1]
  max_depth <- mix_depths[2]
  threshold <- mix_threshold

  # implementation of physical mixing metrics -------------------------------

  # parameter = ensemble member number
  # datetime =  the datetime that the forecast applies.
  # reference_datetime = start of the 14-day ahead forecast

  physics_forecast <- forecast_df %>%
    filter(variable == "temperature",
           is.null(metric_depths) | depth %in% metric_depths) %>%
    group_by(datetime, reference_datetime, parameter, model_id, pub_datetime) %>%
    group_modify(~ {

      core_metrics(
        in_temp = .x$prediction,
        in_depth_temp = .x$depth,
        in_depth_area = in_depth_area,
        in_area = in_area
      )

    })

  mix_physics_df <- physics_forecast %>%
    pivot_longer(
      cols = Ws:last_col(),
      names_to = "variable",
      values_to = "prediction"
    ) %>%
    dplyr::mutate(family = "ensemble", #something else
                  depth = NA,
                  variable_type = "diagnostic",
                  reference_date = as.character(as_date(reference_datetime)),
                  log_weight = 0,
                  forecast = NA,
                  site_id = site_id
                  ) |>
    dplyr::select(names(forecast_df))

  ###

  temp_forecast <- forecast_df |>
    filter(variable == "temperature",
           depth %in% c(min_depth, max_depth)) |>
    mutate(depth_type = ifelse(depth == min_depth, "min_depth", "max_depth"),
           site_id = site_id) |>
    select(-depth) |>
    pivot_wider(names_from = depth_type, values_from = prediction)

  mix_binary_df <- temp_forecast |>
    mutate(min_depth = rLakeAnalyzer::water.density(min_depth),
           max_depth = rLakeAnalyzer::water.density(max_depth),
           mixed = ifelse((max_depth - min_depth) < threshold, 1, 0)) |>
    summarise(prediction = (sum(mixed)/n()), .by = c(datetime, reference_datetime, model_id, site_id, variable, pub_datetime)) |>
    dplyr::mutate(family = "bernoulli",
                  parameter = "prob",
                  variable = "prob_mixed_density",
                  depth = NA,
                  datetime = lubridate::as_datetime(datetime),
                  variable_type = "diagnostic",
                  reference_date = as.character(as_date(reference_datetime)),
                  log_weight = 0,
                  forecast = NA,
                  site_id = site_id) |>
    dplyr::select(names(forecast_df))

  forecast_df <- forecast_df |>
    mutate(parameter = as.character(parameter))
  mix_physics_df <- mix_physics_df |>
    mutate(parameter = as.character(parameter))
  mix_binary_df <- mix_binary_df |>
    mutate(parameter = as.character(parameter))


  combined_df <- bind_rows(forecast_df, mix_binary_df, mix_physics_df) |>
    mutate(site_id = site_id)


  if(use_s3){
    s3 <-  arrow::s3_bucket(paste0(bucket), endpoint_override = endpoint)
  }else{
    s3 <- local_dir
  }

  arrow::write_dataset(dataset = combined_df,
                       path = s3,
                       partitioning = c("site_id", "model_id","reference_date"))
}
