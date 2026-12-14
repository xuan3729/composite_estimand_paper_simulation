truncate_range <- function(
    x,
    lower = -Inf,
    upper = Inf
) {
  pmin(
    pmax(x, lower),
    upper
  )
}

.mean_or_na <- function(x) {
  x <- x[!is.na(x)]
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  mean(x)
}

.sd_or_na <- function(x) {
  x <- x[!is.na(x)]
  
  if (length(x) <= 1L) {
    return(NA_real_)
  }
  
  stats::sd(x)
}

.se_mean_or_na <- function(x) {
  x <- x[!is.na(x)]
  
  if (length(x) <= 1L) {
    return(NA_real_)
  }
  
  stats::sd(x) / sqrt(length(x))
}

.mcse_mean <- function(x) {
  .se_mean_or_na(x)
}

.prop_mcse <- function(p, n) {
  ifelse(
    is.na(p) | is.na(n) | n <= 0,
    NA_real_,
    sqrt(p * (1 - p) / n)
  )
}

.extract_first_existing_col <- function(
    dat,
    candidates,
    required = TRUE,
    what = "column"
) {
  hit <- intersect(
    candidates,
    names(dat)
  )
  
  if (length(hit) > 0L) {
    return(hit[[1]])
  }
  
  if (isTRUE(required)) {
    stop(
      "Could not find ",
      what,
      ". Tried: ",
      paste(candidates, collapse = ", "),
      ". Available columns: ",
      paste(names(dat), collapse = ", ")
    )
  }
  
  NA_character_
}

generate_baseline_endpoint <- function(
    n,
    baseline_dist = "normal",
    lower = 0,
    upper = 10,
    normal_sd = NULL
) {
  baseline_dist <- match.arg(
    baseline_dist,
    choices = c(
      "normal",
      "left_skewed",
      "right_skewed"
    )
  )
  
  if (is.null(normal_sd)) {
    normal_sd <- (upper - lower) / 6
  }
  
  out <- switch(
    baseline_dist,
    
    normal = stats::rnorm(
      n,
      mean = (lower + upper) / 2,
      sd = normal_sd
    ),
    
    left_skewed = lower +
      (upper - lower) * stats::rbeta(
        n,
        shape1 = 5,
        shape2 = 2
      ),
    
    right_skewed = lower +
      (upper - lower) * stats::rbeta(
        n,
        shape1 = 2,
        shape2 = 5
      )
  )
  
  truncate_range(
    out,
    lower = lower,
    upper = upper
  )
}

generate_baseline_covariate <- function(
    n,
    baseline_dist = "normal"
) {
  baseline_dist <- match.arg(
    baseline_dist,
    choices = c(
      "normal",
      "left_skewed",
      "right_skewed"
    )
  )
  
  switch(
    baseline_dist,
    
    normal = stats::rnorm(
      n,
      mean = 0,
      sd = 1
    ),
    
    left_skewed = -abs(
      stats::rnorm(n)
    ),
    
    right_skewed = abs(
      stats::rnorm(n)
    )
  )
}

make_ar1_cor <- function(
    visits,
    rho = 0.5
) {
  n_visits <- length(visits)
  
  if (n_visits < 1L) {
    stop("visits must contain at least one visit.")
  }
  
  rho ^ abs(
    outer(
      seq_len(n_visits),
      seq_len(n_visits),
      "-"
    )
  )
}

get_beta_shapes_for_endpoint <- function(
    endpoint_dist = c(
      "left_skewed",
      "right_skewed"
    ),
    endpoint_beta_concentration = 12
) {
  endpoint_dist <- match.arg(endpoint_dist)
  
  endpoint_beta_concentration <- max(
    endpoint_beta_concentration,
    2.01
  )
  
  if (endpoint_dist == "right_skewed") {
    mean_beta <- 0.30
  } else if (endpoint_dist == "left_skewed") {
    mean_beta <- 0.70
  } else {
    stop(
      "endpoint_dist must be left_skewed or right_skewed."
    )
  }
  
  shape1 <- mean_beta *
    endpoint_beta_concentration
  
  shape2 <- (1 - mean_beta) *
    endpoint_beta_concentration
  
  c(
    shape1 = shape1,
    shape2 = shape2
  )
}

generate_copula_bounded_matrix <- function(
    n,
    visits,
    dist = c(
      "normal",
      "left_skewed",
      "right_skewed"
    ),
    lower = -10,
    upper = 10,
    rho = 0.5,
    beta_concentration = 12,
    normal_mean = 0,
    normal_sd = NULL
) {
  dist <- match.arg(dist)
  
  n_visits <- length(visits)
  
  if (upper <= lower) {
    stop("upper must be greater than lower.")
  }
  
  if (n_visits < 1L) {
    stop("visits must contain at least one visit.")
  }
  
  width <- upper - lower
  
  if (is.null(normal_sd)) {
    normal_sd <- width / 6
  }
  
  cor_mat <- make_ar1_cor(
    visits = visits,
    rho = rho
  )
  
  Z <- MASS::mvrnorm(
    n = n,
    mu = rep(0, n_visits),
    Sigma = cor_mat
  )
  
  if (n_visits == 1L) {
    Z <- matrix(
      Z,
      ncol = 1
    )
  }
  
  U <- stats::pnorm(Z)
  
  U <- pmin(
    pmax(U, 1e-10),
    1 - 1e-10
  )
  
  if (dist == "normal") {
    Y <- stats::qnorm(
      U,
      mean = normal_mean,
      sd = normal_sd
    )
    
    Y <- truncate_range(
      Y,
      lower = lower,
      upper = upper
    )
  } else {
    beta_shapes <- get_beta_shapes_for_endpoint(
      endpoint_dist = dist,
      endpoint_beta_concentration = beta_concentration
    )
    
    B <- stats::qbeta(
      U,
      shape1 = beta_shapes[["shape1"]],
      shape2 = beta_shapes[["shape2"]]
    )
    
    Y <- lower + width * B
    
    Y <- truncate_range(
      Y,
      lower = lower,
      upper = upper
    )
  }
  
  Y
}

generate_copula_endpoint_matrix <- function(
    n,
    visits,
    endpoint_dist = c(
      "normal",
      "left_skewed",
      "right_skewed"
    ),
    endpoint_lower = 0,
    endpoint_upper = 10,
    rho = 0.5,
    endpoint_beta_concentration = 12,
    endpoint_normal_sd = NULL
) {
  endpoint_dist <- match.arg(endpoint_dist)
  
  endpoint_mid <- (
    endpoint_lower + endpoint_upper
  ) / 2
  
  generate_copula_bounded_matrix(
    n = n,
    visits = visits,
    dist = endpoint_dist,
    lower = endpoint_lower,
    upper = endpoint_upper,
    rho = rho,
    beta_concentration = endpoint_beta_concentration,
    normal_mean = endpoint_mid,
    normal_sd = endpoint_normal_sd
  )
}

generate_copula_change_matrix <- function(
    n,
    visits,
    endpoint_dist = c(
      "normal",
      "left_skewed",
      "right_skewed"
    ),
    change_lower = -10,
    change_upper = 10,
    rho = 0.5,
    change_beta_concentration = 12,
    change_normal_sd = NULL
) {
  endpoint_dist <- match.arg(endpoint_dist)
  
  generate_copula_bounded_matrix(
    n = n,
    visits = visits,
    dist = endpoint_dist,
    lower = change_lower,
    upper = change_upper,
    rho = rho,
    beta_concentration = change_beta_concentration,
    normal_mean = 0,
    normal_sd = change_normal_sd
  )
}

finalize_endpoint_and_change <- function(
    base,
    chg,
    truncate_change = TRUE,
    change_lower = -10,
    change_upper = 10,
    truncate_endpoint = TRUE,
    endpoint_lower = 0,
    endpoint_upper = 10
) {
  chg_final <- chg
  
  if (isTRUE(truncate_change)) {
    chg_final <- truncate_range(
      chg_final,
      lower = change_lower,
      upper = change_upper
    )
  }
  
  y_final <- base + chg_final
  
  if (isTRUE(truncate_endpoint)) {
    y_final <- truncate_range(
      y_final,
      lower = endpoint_lower,
      upper = endpoint_upper
    )
  }
  
  chg_final <- y_final - base
  
  list(
    y = y_final,
    chg = chg_final
  )
}

simulate_longitudinal <- function(
    n_per_arm = 150,
    visits = c(
      4, 8, 12, 16, 20, 24, 28,
      32, 36, 40, 44, 48, 52
    ),
    baseline_dist = "normal",
    baseline2 = FALSE,
    beta_base = 0.3,
    beta_base2 = 0.2,
    endpoint_dist = c(
      "normal",
      "left_skewed",
      "right_skewed"
    ),
    baseline_endpoint = TRUE,
    baseline_endpoint_lower = 0,
    baseline_endpoint_upper = 10,
    placebo_slope = 0,
    delta_slope = 0,
    sd_error = 2,
    rho = 0.5,
    truncate_endpoint = TRUE,
    endpoint_lower = 0,
    endpoint_upper = 10,
    truncate_change = TRUE,
    change_lower = -10,
    change_upper = 10,
    prob_ice1_c = 0.05,
    prob_ice1_t = 0.05,
    ice_type = c(
      "MAR",
      "MCAR",
      "endpoint_dependent"
    ),
    ice_strength = 1,
    ice_base_strength = 0.3,
    ice_worse = c(
      "higher",
      "lower"
    ),
    prob_miss = 0,
    missing_type = c(
      "NONE",
      "MCAR",
      "MNAR_prev",
      "MAR_trt_base"
    ),
    missing_strength = 1,
    post_ice_slope_c = 0,
    post_ice_slope_t = 0,
    endpoint_beta_concentration = 12,
    endpoint_normal_sd = NULL,
    longitudinal_change_normal_sd = NULL,
    center_baseline_effect = TRUE,
    seed = NULL
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  endpoint_dist <- match.arg(endpoint_dist)
  ice_worse <- match.arg(ice_worse)
  ice_type <- match.arg(ice_type)
  missing_type <- match.arg(missing_type)
  
  if (ice_type == "endpoint_dependent") {
    ice_type <- "MAR"
  }
  
  baseline_dist <- match.arg(
    baseline_dist,
    choices = c(
      "normal",
      "left_skewed",
      "right_skewed"
    )
  )
  
  n_total <- 2 * n_per_arm
  
  id <- seq_len(n_total)
  
  trt <- rep(
    c(0L, 1L),
    each = n_per_arm
  )
  
  baseline_endpoint_normal_sd <- endpoint_normal_sd
  
  if (is.null(baseline_endpoint_normal_sd)) {
    baseline_endpoint_normal_sd <- sd_error
  }
  
  change_normal_sd_use <- longitudinal_change_normal_sd
  
  if (is.null(change_normal_sd_use)) {
    change_normal_sd_use <- baseline_endpoint_normal_sd
  }
  
  if (isTRUE(baseline_endpoint)) {
    base <- generate_baseline_endpoint(
      n = n_total,
      baseline_dist = baseline_dist,
      lower = endpoint_lower,
      upper = endpoint_upper,
      normal_sd = baseline_endpoint_normal_sd
    )
  } else {
    base <- generate_baseline_covariate(
      n = n_total,
      baseline_dist = baseline_dist
    )
  }
  
  if (baseline2) {
    base2 <- generate_baseline_covariate(
      n = n_total,
      baseline_dist = baseline_dist
    )
  } else {
    base2 <- rep(0, n_total)
  }
  
  Cc_base <- generate_copula_change_matrix(
    n = n_per_arm,
    visits = visits,
    endpoint_dist = endpoint_dist,
    change_lower = change_lower,
    change_upper = change_upper,
    rho = rho,
    change_beta_concentration = endpoint_beta_concentration,
    change_normal_sd = change_normal_sd_use
  )
  
  Ct_base <- generate_copula_change_matrix(
    n = n_per_arm,
    visits = visits,
    endpoint_dist = endpoint_dist,
    change_lower = change_lower,
    change_upper = change_upper,
    rho = rho,
    change_beta_concentration = endpoint_beta_concentration,
    change_normal_sd = change_normal_sd_use
  )
  
  C_change <- rbind(
    Cc_base,
    Ct_base
  )
  
  dat <- expand.grid(
    id = id,
    AVISITN = visits
  )
  
  dat <- dat[
    order(dat$id, dat$AVISITN),
  ]
  
  dat$trt <- trt[dat$id]
  dat$base <- base[dat$id]
  
  if (baseline2) {
    dat$base2 <- base2[dat$id]
  }
  
  visit_index <- match(
    dat$AVISITN,
    visits
  )
  
  time_frac <- dat$AVISITN / max(visits)
  
  dat$chg_full <- C_change[
    cbind(dat$id, visit_index)
  ]
  
  placebo_effect <- placebo_slope *
    time_frac
  
  treatment_effect <- dat$trt *
    (-delta_slope) *
    time_frac
  
  if (isTRUE(center_baseline_effect)) {
    base_adj <- beta_base *
      (dat$base - mean(base, na.rm = TRUE))
    
    if (baseline2) {
      base2_adj <- beta_base2 * dat$base2
    } else {
      base2_adj <- 0
    }
  } else {
    base_adj <- beta_base * dat$base
    
    if (baseline2) {
      base2_adj <- beta_base2 * dat$base2
    } else {
      base2_adj <- 0
    }
  }
  
  dat$chg_full <- dat$chg_full +
    placebo_effect +
    treatment_effect +
    base_adj +
    base2_adj
  
  finalized <- finalize_endpoint_and_change(
    base = dat$base,
    chg = dat$chg_full,
    truncate_change = truncate_change,
    change_lower = change_lower,
    change_upper = change_upper,
    truncate_endpoint = truncate_endpoint,
    endpoint_lower = endpoint_lower,
    endpoint_upper = endpoint_upper
  )
  
  dat$y_full <- finalized$y
  dat$chg_full <- finalized$chg
  
  if (
    length(visits) == 0L ||
    anyNA(visits) ||
    anyDuplicated(visits)
  ) {
    stop(
      "visits must contain distinct, nonmissing values."
    )
  }
  
  ordered_visits <- sort(visits)
  
  n_visits <- length(ordered_visits)
  
  p0 <- ifelse(
    trt == 1L,
    prob_ice1_t,
    prob_ice1_c
  )
  
  p0 <- pmin(
    pmax(p0, 1e-6),
    1 - 1e-6
  )
  
  ice_visit <- rep(
    Inf,
    n_total
  )
  
  miss_random_mar <- integer(
    nrow(dat)
  )
  
  if (ice_type == "MCAR") {
    has_ice <- stats::rbinom(
      n_total,
      1,
      p0
    ) == 1L
    
    if (any(has_ice)) {
      ice_visit[has_ice] <- sample(
        visits,
        sum(has_ice),
        replace = TRUE
      )
    }
  } else if (ice_type == "MAR") {
    scale_available <- function(x) {
      out <- rep(
        0,
        length(x)
      )
      
      ok <- is.finite(x)
      
      if (sum(ok) < 2L) {
        return(out)
      }
      
      sx <- stats::sd(x[ok])
      
      if (!is.finite(sx) || sx <= 0) {
        return(out)
      }
      
      out[ok] <- (
        x[ok] - mean(x[ok])
      ) / sx
      
      out
    }
    
    baseline_z <- scale_available(base)
    
    if (ice_worse == "lower") {
      baseline_z <- -baseline_z
    }
    
    last_observed_y <- rep(
      NA_real_,
      n_total
    )
    
    previous_full_y <- rep(
      NA_real_,
      n_total
    )
    
    if (
      missing_type == "MNAR_prev" &&
      prob_miss > 0
    ) {
      dat$prev_y <- NA_real_
    }
    
    for (j in seq_along(ordered_visits)) {
      current_visit <- ordered_visits[[j]]
      
      rows_j <- which(
        dat$AVISITN == current_visit
      )
      
      rows_j <- rows_j[
        order(dat$id[rows_j])
      ]
      
      ids_j <- dat$id[rows_j]
      
      if (
        length(rows_j) != n_total ||
        !identical(
          as.integer(ids_j),
          as.integer(id)
        )
      ) {
        stop(
          "Unexpected subject structure at visit ",
          current_visit
        )
      }
      
      at_risk <- is.infinite(ice_visit)
      
      history_z <- rep(
        0,
        n_total
      )
      
      if (j > 1L) {
        has_history <- at_risk &
          is.finite(last_observed_y)
        
        if (any(has_history)) {
          history_z[has_history] <- scale_available(
            last_observed_y[has_history]
          )
        }
        
        if (ice_worse == "lower") {
          history_z <- -history_z
        }
      }
      
      neutral_hazard <- p0 / (
        n_visits - (j - 1L) * p0
      )
      
      ice_prob_j <- stats::plogis(
        stats::qlogis(neutral_hazard) +
          ice_base_strength * baseline_z +
          ice_strength * history_z
      )
      
      risk_ids <- which(at_risk)
      
      if (length(risk_ids) > 0L) {
        new_ice <- stats::rbinom(
          length(risk_ids),
          size = 1L,
          prob = ice_prob_j[risk_ids]
        ) == 1L
        
        ice_visit[
          risk_ids[new_ice]
        ] <- current_visit
      }
      
      pre_ice_now <- is.infinite(ice_visit)
      
      eligible_ids <- which(pre_ice_now)
      
      missing_j <- integer(n_total)
      
      if (
        length(eligible_ids) > 0L &&
        missing_type != "NONE" &&
        prob_miss > 0
      ) {
        if (missing_type == "MCAR") {
          missing_j[eligible_ids] <- stats::rbinom(
            length(eligible_ids),
            size = 1L,
            prob = prob_miss
          )
        } else if (
          missing_type == "MAR_trt_base"
        ) {
          base_z_missing <- scale_available(base)
          
          miss_prob <- stats::plogis(
            stats::qlogis(
              pmin(
                pmax(prob_miss, 1e-6),
                1 - 1e-6
              )
            ) +
              missing_strength * (
                0.5 * trt +
                  0.5 * base_z_missing
              )
          )
          
          missing_j[eligible_ids] <- stats::rbinom(
            length(eligible_ids),
            size = 1L,
            prob = miss_prob[eligible_ids]
          )
        } else if (
          missing_type == "MNAR_prev"
        ) {
          dat$prev_y[rows_j] <- previous_full_y
          
          prev_z <- rep(
            0,
            n_total
          )
          
          has_previous <- pre_ice_now &
            is.finite(previous_full_y)
          
          if (any(has_previous)) {
            prev_z[has_previous] <- scale_available(
              previous_full_y[has_previous]
            )
          }
          
          miss_prob <- stats::plogis(
            stats::qlogis(
              pmin(
                pmax(prob_miss, 1e-6),
                1 - 1e-6
              )
            ) +
              missing_strength * prev_z
          )
          
          missing_j[eligible_ids] <- stats::rbinom(
            length(eligible_ids),
            size = 1L,
            prob = miss_prob[eligible_ids]
          )
        } else {
          stop(
            "Unknown missing_type: ",
            missing_type
          )
        }
      }
      
      miss_random_mar[rows_j] <- missing_j
      
      y_current <- dat$y_full[rows_j]
      
      observed_now <- pre_ice_now &
        missing_j == 0L &
        is.finite(y_current)
      
      last_observed_y[observed_now] <-
        y_current[observed_now]
      
      previous_full_y[pre_ice_now] <-
        y_current[pre_ice_now]
    }
  } else {
    stop(
      "Unknown ice_type: ",
      ice_type
    )
  }
  
  dat$ice_onset <- ice_visit[dat$id]
  
  dat$ice <- as.integer(
    dat$AVISITN >= dat$ice_onset
  )
  
  t_since_ice <- pmax(
    0,
    dat$AVISITN - dat$ice_onset
  ) / max(visits)
  
  post_slope <- ifelse(
    dat$trt == 1,
    post_ice_slope_t,
    post_ice_slope_c
  )
  
  dat$chg_full <- dat$chg_full +
    dat$ice * post_slope * t_since_ice
  
  finalized_post_ice <- finalize_endpoint_and_change(
    base = dat$base,
    chg = dat$chg_full,
    truncate_change = truncate_change,
    change_lower = change_lower,
    change_upper = change_upper,
    truncate_endpoint = truncate_endpoint,
    endpoint_lower = endpoint_lower,
    endpoint_upper = endpoint_upper
  )
  
  dat$y_full <- finalized_post_ice$y
  dat$chg_full <- finalized_post_ice$chg
  
  dat$true <- -delta_slope * time_frac +
    dat$ice *
    (post_ice_slope_t - post_ice_slope_c) *
    t_since_ice
  
  dat$y <- dat$y_full
  dat$chg <- dat$chg_full
  
  dat$miss_random <- 0L
  
  idx_pre_ice <- dat$ice == 0L
  
  if (ice_type == "MAR") {
    dat$miss_random <- miss_random_mar
  } else if (
    missing_type == "NONE" ||
    prob_miss <= 0
  ) {
    dat$miss_random <- 0L
  } else if (missing_type == "MCAR") {
    if (
      prob_miss > 0 &&
      any(idx_pre_ice)
    ) {
      dat$miss_random[idx_pre_ice] <- stats::rbinom(
        sum(idx_pre_ice),
        1,
        prob_miss
      )
    }
  } else if (missing_type == "MNAR_prev") {
    dat <- dat |>
      dplyr::group_by(.data$id) |>
      dplyr::arrange(
        .data$AVISITN,
        .by_group = TRUE
      ) |>
      dplyr::mutate(
        prev_y = dplyr::lag(.data$y_full)
      ) |>
      dplyr::ungroup()
    
    prev_scaled <- as.numeric(
      scale(dat$prev_y)
    )
    
    prev_scaled[is.na(prev_scaled)] <- 0
    
    prob <- stats::plogis(
      stats::qlogis(
        pmin(
          pmax(prob_miss, 1e-6),
          1 - 1e-6
        )
      ) +
        missing_strength * prev_scaled
    )
    
    dat$miss_random[idx_pre_ice] <- stats::rbinom(
      sum(idx_pre_ice),
      1,
      prob[idx_pre_ice]
    )
  } else if (missing_type == "MAR_trt_base") {
    base_scaled <- as.numeric(
      scale(dat$base)
    )
    
    base_scaled[is.na(base_scaled)] <- 0
    
    linpred <- stats::qlogis(
      pmin(
        pmax(prob_miss, 1e-6),
        1 - 1e-6
      )
    ) +
      missing_strength * (
        0.5 * dat$trt +
          0.5 * base_scaled
      )
    
    prob <- stats::plogis(linpred)
    
    dat$miss_random[idx_pre_ice] <- stats::rbinom(
      sum(idx_pre_ice),
      1,
      prob[idx_pre_ice]
    )
  } else {
    stop(
      "Unknown missing_type: ",
      missing_type
    )
  }
  
  dat$y[
    dat$miss_random == 1L
  ] <- NA_real_
  
  dat$chg[
    dat$miss_random == 1L
  ] <- NA_real_
  
  dat$y[
    dat$ice == 1L
  ] <- NA_real_
  
  dat$chg[
    dat$ice == 1L
  ] <- NA_real_
  
  tibble::as_tibble(dat)
}

generate_sim_data <- function(
    scenario_name,
    nsim,
    visits,
    ...,
    seed0 = 1001
) {
  sims <- purrr::map(
    seq_len(nsim),
    function(i) {
      simulate_longitudinal(
        visits = visits,
        seed = seed0 + i,
        ...
      )
    }
  )
  
  tibble::tibble(
    scenario_name = scenario_name,
    sim_id = seq_len(nsim),
    data = sims
  )
}

make_sim_params <- function(
    endpoint_category,
    endpoint_lower,
    endpoint_upper,
    baseline_endpoint_lower,
    baseline_endpoint_upper,
    change_lower,
    change_upper,
    endpoint_width,
    sd_error_sim,
    endpoint_dist,
    scenario_name,
    scenario_group_label,
    baseline_dist,
    baseline_endpoint,
    prob_ice1_c,
    prob_ice1_t,
    ice_type,
    baseline_endpoint_normal_sd_sim = NULL,
    change_normal_sd_sim = NULL
) {
  list(
    n_per_arm = 150,
    placebo_slope = 0,
    delta_slope = 0,
    endpoint_dist = endpoint_dist,
    post_ice_slope_c = 0,
    post_ice_slope_t = 0,
    prob_ice1_c = prob_ice1_c,
    prob_ice1_t = prob_ice1_t,
    ice_type = ice_type,
    ice_strength = 1,
    ice_base_strength = 0.3,
    ice_worse = "higher",
    sd_error = sd_error_sim,
    rho = 0.5,
    prob_miss = 0,
    missing_type = "NONE",
    missing_strength = 1,
    baseline_dist = baseline_dist,
    baseline2 = TRUE,
    beta_base = 0.3,
    beta_base2 = 0.2,
    baseline_endpoint = baseline_endpoint,
    baseline_endpoint_lower = baseline_endpoint_lower,
    baseline_endpoint_upper = baseline_endpoint_upper,
    truncate_endpoint = TRUE,
    endpoint_lower = endpoint_lower,
    endpoint_upper = endpoint_upper,
    truncate_change = TRUE,
    change_lower = change_lower,
    change_upper = change_upper,
    endpoint_beta_concentration = 12,
    endpoint_normal_sd = baseline_endpoint_normal_sd_sim,
    longitudinal_change_normal_sd = change_normal_sd_sim
  )
}

.normalize_strategy_output <- function(x) {
  if (inherits(x, "data.frame")) {
    return(
      tibble::as_tibble(x)
    )
  }
  
  if (is.list(x)) {
    df_idx <- which(
      vapply(
        x,
        inherits,
        logical(1),
        what = "data.frame"
      )
    )
    
    if (length(df_idx) > 0L) {
      return(
        tibble::as_tibble(
          x[[df_idx[[1]]]]
        )
      )
    }
  }
  
  stop(
    "apply_worst_score_strategy did not return a data frame ",
    "or a list containing a data frame."
  )
}

.safe_apply_worst_score_strategy <- function(
    dat,
    analysis_visit,
    outcome_var,
    worst_strategy,
    worse,
    endpoint_lower,
    endpoint_upper,
    analysis_scale = "change"
) {
  if (!exists(
    "apply_worst_score_strategy",
    mode = "function"
  )) {
    stop(
      "apply_worst_score_strategy() is not available."
    )
  }
  
  dat_strategy <- apply_worst_score_strategy(
    dat = dat,
    y_var = outcome_var,
    endpoint_var = "y",
    ice_var = "ice",
    visit_var = "AVISITN",
    baseline_var = "base",
    trt_var = "trt",
    worst_strategy = worst_strategy,
    worse = worse,
    endpoint_lower = endpoint_lower,
    endpoint_upper = endpoint_upper,
    analysis_scale = analysis_scale
  )
  
  .normalize_strategy_output(dat_strategy)
}

.compute_true_estimand_one_strategy <- function(
    dat_big,
    analysis_visit,
    outcome_var,
    worst_strategy,
    worse,
    endpoint_lower,
    endpoint_upper
) {
  dat_strategy <- .safe_apply_worst_score_strategy(
    dat = dat_big,
    analysis_visit = analysis_visit,
    outcome_var = outcome_var,
    worst_strategy = worst_strategy,
    worse = worse,
    endpoint_lower = endpoint_lower,
    endpoint_upper = endpoint_upper,
    analysis_scale = "change"
  )
  
  if ("AVISITN" %in% names(dat_strategy)) {
    dat_strategy <- dat_strategy |>
      dplyr::filter(
        .data$AVISITN == analysis_visit
      )
  }
  
  trt_col <- .extract_first_existing_col(
    dat_strategy,
    candidates = c(
      "trt",
      "TRT",
      "treatment",
      "arm"
    ),
    required = TRUE,
    what = "treatment column"
  )
  
  outcome_col <- .extract_first_existing_col(
    dat_strategy,
    candidates = c(
      outcome_var,
      "chg",
      "CHG",
      "analysis_value",
      "aval",
      "AVAL",
      "y",
      "Y",
      "outcome"
    ),
    required = TRUE,
    what = "analysis outcome column"
  )
  
  dat_strategy <- dat_strategy |>
    dplyr::filter(
      !is.na(.data[[trt_col]]),
      !is.na(.data[[outcome_col]])
    )
  
  mean_t <- mean(
    dat_strategy[[outcome_col]][
      dat_strategy[[trt_col]] == 1
    ],
    na.rm = TRUE
  )
  
  mean_c <- mean(
    dat_strategy[[outcome_col]][
      dat_strategy[[trt_col]] == 0
    ],
    na.rm = TRUE
  )
  
  tibble::tibble(
    worst_strategy = worst_strategy,
    true_estimand = mean_t - mean_c,
    benchmark_mean_treatment = mean_t,
    benchmark_mean_control = mean_c,
    benchmark_n_analysis = nrow(dat_strategy),
    benchmark_n_treatment = sum(
      dat_strategy[[trt_col]] == 1,
      na.rm = TRUE
    ),
    benchmark_n_control = sum(
      dat_strategy[[trt_col]] == 0,
      na.rm = TRUE
    )
  )
}

benchmark_parallel_func <- function(
    scenario_index,
    scenarios_expanded,
    benchmark_n_per_arm,
    benchmark_seed0,
    sim_visits,
    analysis_visit,
    worst_strategy_grid_string,
    outcome_var,
    worst_direction,
    rng1,
    rng2,
    rng3,
    rng4,
    rng5,
    rng6,
    rng7
) {
  worst_strategy_grid <- strsplit(
    worst_strategy_grid_string,
    "|",
    fixed = TRUE
  )[[1]]
  
  scenarios_expanded <- tibble::as_tibble(
    scenarios_expanded
  )
  
  scenario_one <- scenarios_expanded[
    which(
      scenarios_expanded$.scenario_index == scenario_index
    ),
    ,
    drop = FALSE
  ]
  
  if (nrow(scenario_one) != 1L) {
    stop(
      "Expected exactly one scenario row for scenario_index = ",
      scenario_index
    )
  }
  
  params_j <- scenario_one$params[[1]]
  
  params_j$n_per_arm <- benchmark_n_per_arm
  
  endpoint_lower_j <- scenario_one$endpoint_lower[[1]]
  endpoint_upper_j <- scenario_one$endpoint_upper[[1]]
  
  sim_args <- c(
    list(
      visits = sim_visits,
      seed = NULL
    ),
    params_j
  )
  
  rng_state <- as.integer(
    c(
      rng1,
      rng2,
      rng3,
      rng4,
      rng5,
      rng6,
      rng7
    )
  )
  
  if (
    length(rng_state) != 7L ||
    is.na(rng_state[1])
  ) {
    stop(
      "Invalid benchmark L'Ecuyer-CMRG RNG state."
    )
  }
  
  assign(
    ".Random.seed",
    rng_state,
    envir = .GlobalEnv
  )
  
  dat_big <- do.call(
    simulate_longitudinal,
    sim_args
  )
  
  true_tbl <- purrr::map_dfr(
    worst_strategy_grid,
    ~ .compute_true_estimand_one_strategy(
      dat_big = dat_big,
      analysis_visit = analysis_visit,
      outcome_var = outcome_var,
      worst_strategy = .x,
      worse = worst_direction,
      endpoint_lower = endpoint_lower_j,
      endpoint_upper = endpoint_upper_j
    )
  )
  
  meta_j <- scenario_one |>
    dplyr::select(
      -dplyr::any_of("params")
    ) |>
    dplyr::rename(
      scenario_index = .scenario_index
    )
  
  out <- true_tbl |>
    dplyr::mutate(
      scenario_index = scenario_index
    ) |>
    dplyr::left_join(
      meta_j,
      by = "scenario_index"
    )
  
  rm(dat_big)
  gc()
  
  out
}

standardize_fit_results <- function(
    fit_results,
    alpha
) {
  fit_results <- tibble::as_tibble(
    fit_results
  )
  
  estimate_col <- .extract_first_existing_col(
    fit_results,
    candidates = c(
      "treatment_difference",
      "trt_diff",
      "estimate",
      "est",
      "diff",
      "trt_effect",
      "effect",
      "coef",
      "estimate_trt"
    ),
    required = TRUE,
    what = "treatment difference estimate column"
  )
  
  se_col <- .extract_first_existing_col(
    fit_results,
    candidates = c(
      "estimated_se",
      "se",
      "SE",
      "std_error",
      "stderr",
      "standard_error",
      "robust_se",
      "se_trt"
    ),
    required = FALSE,
    what = "estimated SE column"
  )
  
  p_col <- .extract_first_existing_col(
    fit_results,
    candidates = c(
      "p_value",
      "pvalue",
      "p.value",
      "pval",
      "p",
      "Pr(>|t|)",
      "Pr(>|z|)"
    ),
    required = TRUE,
    what = "p-value column"
  )
  
  if (!"error" %in% names(fit_results)) {
    fit_results$error <- NA_character_
  }
  
  fit_results |>
    dplyr::mutate(
      treatment_difference = as.numeric(
        .data[[estimate_col]]
      ),
      
      estimated_se = if (!is.na(se_col)) {
        as.numeric(.data[[se_col]])
      } else {
        NA_real_
      },
      
      p_value = as.numeric(
        .data[[p_col]]
      ),
      
      reject = dplyr::if_else(
        !is.na(.data$p_value) &
          .data$p_value < alpha,
        TRUE,
        FALSE,
        missing = FALSE
      )
    )
}

summarise_operating_characteristics <- function(
    fit_results,
    benchmark_estimands,
    alpha
) {
  fit_std <- standardize_fit_results(
    fit_results = fit_results,
    alpha = alpha
  )
  
  grouping_candidates <- c(
    "scenario_index",
    "endpoint_category",
    "endpoint_dist",
    "scenario_name",
    "scenario_group_label",
    "scenario_group",
    "scenario_label",
    "delta_slope",
    "endpoint_lower",
    "endpoint_upper",
    "endpoint_width",
    "sd_error_sim",
    "baseline_endpoint_normal_sd_sim",
    "change_normal_sd_sim",
    "prob_ice1_c",
    "prob_ice1_t",
    "baseline_dist",
    "baseline_endpoint",
    "ice_type",
    "method",
    "worst_strategy"
  )
  
  grouping_vars <- intersect(
    grouping_candidates,
    names(fit_std)
  )
  
  needed <- c(
    "scenario_index",
    "method",
    "worst_strategy"
  )
  
  if (!all(needed %in% names(fit_std))) {
    stop(
      "fit_results must contain columns: ",
      paste(needed, collapse = ", ")
    )
  }
  
  oc_summary <- fit_std |>
    dplyr::group_by(
      dplyr::across(
        dplyr::all_of(grouping_vars)
      )
    ) |>
    dplyr::summarise(
      n_replicates = dplyr::n(),
      
      n_failed = sum(
        !is.na(.data$error)
      ),
      
      failure_rate = mean(
        !is.na(.data$error)
      ),
      
      n_nonmissing_estimates = sum(
        !is.na(.data$treatment_difference)
      ),
      
      n_nonmissing_se = sum(
        !is.na(.data$estimated_se)
      ),
      
      n_nonmissing_p = sum(
        !is.na(.data$p_value)
      ),
      
      rejection_rate = mean(
        .data$reject,
        na.rm = TRUE
      ),
      
      rejection_rate_mcse = .prop_mcse(
        rejection_rate,
        n_nonmissing_p
      ),
      
      mean_treatment_difference = .mean_or_na(
        .data$treatment_difference
      ),
      
      mean_treatment_difference_mcse = .mcse_mean(
        .data$treatment_difference
      ),
      
      mean_estimated_se = .mean_or_na(
        .data$estimated_se
      ),
      
      mean_estimated_se_mcse = .mcse_mean(
        .data$estimated_se
      ),
      
      empirical_sd_treatment_difference = .sd_or_na(
        .data$treatment_difference
      ),
      
      se_of_mean_treatment_difference = .se_mean_or_na(
        .data$treatment_difference
      ),
      
      .groups = "drop"
    )
  
  benchmark_key <- benchmark_estimands |>
    dplyr::select(
      scenario_index,
      worst_strategy,
      true_estimand,
      benchmark_mean_treatment,
      benchmark_mean_control,
      benchmark_n_analysis,
      benchmark_n_treatment,
      benchmark_n_control
    ) |>
    dplyr::distinct()
  
  oc_summary <- oc_summary |>
    dplyr::left_join(
      benchmark_key,
      by = c(
        "scenario_index",
        "worst_strategy"
      )
    ) |>
    dplyr::mutate(
      bias = .data$mean_treatment_difference -
        .data$true_estimand,
      
      bias_mcse =
        .data$se_of_mean_treatment_difference,
      
      se_calibration_ratio =
        .data$mean_estimated_se /
        .data$empirical_sd_treatment_difference,
      
      se_calibration_difference =
        .data$mean_estimated_se -
        .data$empirical_sd_treatment_difference,
      
      type1_error = dplyr::if_else(
        !is.na(.data$delta_slope) &
          abs(.data$delta_slope) < 1e-12,
        .data$rejection_rate,
        NA_real_
      ),
      
      type1_error_mcse = dplyr::if_else(
        !is.na(.data$delta_slope) &
          abs(.data$delta_slope) < 1e-12,
        .data$rejection_rate_mcse,
        NA_real_
      ),
      
      power = dplyr::if_else(
        !is.na(.data$delta_slope) &
          abs(.data$delta_slope) >= 1e-12,
        .data$rejection_rate,
        NA_real_
      ),
      
      power_mcse = dplyr::if_else(
        !is.na(.data$delta_slope) &
          abs(.data$delta_slope) >= 1e-12,
        .data$rejection_rate_mcse,
        NA_real_
      )
    )
  
  oc_summary
}

model_fitting_parallel_func <- function(
    iteration_id,
    scenario_index,
    nsim = NULL,
    scenarios_expanded,
    seed0,
    sim_visits,
    analysis_visit,
    alpha,
    methods_to_run_string,
    worst_strategy_grid_string,
    outcome_var,
    worst_direction,
    rng1,
    rng2,
    rng3,
    rng4,
    rng5,
    rng6,
    rng7
) {
  methods_to_run <- strsplit(
    methods_to_run_string,
    "|",
    fixed = TRUE
  )[[1]]
  
  worst_strategy_grid <- strsplit(
    worst_strategy_grid_string,
    "|",
    fixed = TRUE
  )[[1]]
  
  scenarios_expanded <- tibble::as_tibble(
    scenarios_expanded
  )
  
  scenario_one <- scenarios_expanded[
    which(
      scenarios_expanded$.scenario_index == scenario_index
    ),
    ,
    drop = FALSE
  ]
  
  if (nrow(scenario_one) != 1L) {
    stop(
      "Expected exactly one scenario row for scenario_index = ",
      scenario_index
    )
  }
  
  params_j <- scenario_one$params[[1]]
  
  scenario_index_j <- as.integer(
    scenario_one$.scenario_index[[1]]
  )
  
  iteration_id_j <- as.integer(
    iteration_id
  )
  
  endpoint_lower_j <- scenario_one$endpoint_lower[[1]]
  endpoint_upper_j <- scenario_one$endpoint_upper[[1]]
  
  sim_row_id_j <- as.numeric(scenario_index_j) *
    100000 +
    as.numeric(iteration_id_j)
  
  seed_j <- NA_integer_
  
  rng_state <- as.integer(
    c(
      rng1,
      rng2,
      rng3,
      rng4,
      rng5,
      rng6,
      rng7
    )
  )
  
  if (
    length(rng_state) != 7L ||
    is.na(rng_state[1])
  ) {
    stop(
      "Invalid fitting L'Ecuyer-CMRG RNG state."
    )
  }
  
  sim_args <- c(
    list(
      visits = sim_visits,
      seed = NULL
    ),
    params_j
  )
  
  assign(
    ".Random.seed",
    rng_state,
    envir = .GlobalEnv
  )
  
  dat_j <- do.call(
    simulate_longitudinal,
    sim_args
  )
  
  meta_j <- scenario_one |>
    dplyr::select(
      -dplyr::any_of(
        c(
          "params",
          ".scenario_index"
        )
      )
    )
  
  sim_one <- tibble::tibble(
    scenario_name = scenario_one$scenario_name[[1]],
    sim_id = iteration_id_j,
    data = list(dat_j)
  ) |>
    dplyr::bind_cols(
      meta_j |>
        dplyr::select(
          -dplyr::any_of("scenario_name")
        )
    ) |>
    dplyr::mutate(
      sim_row_id = sim_row_id_j,
      simulation_seed = seed_j
    )
  
  fit_list <- vector(
    "list",
    length(worst_strategy_grid)
  )
  
  for (s in seq_along(worst_strategy_grid)) {
    worst_strategy <- worst_strategy_grid[[s]]
    
    fit_list[[s]] <- fit_simulation_data(
      sim_tbl = sim_one,
      visits = analysis_visit,
      alpha = alpha,
      methods_to_run = methods_to_run,
      outcome_var = outcome_var,
      worst_strategy = worst_strategy,
      worse = worst_direction,
      endpoint_lower = endpoint_lower_j,
      endpoint_upper = endpoint_upper_j,
      analysis_scale = "change"
    ) |>
      dplyr::mutate(
        iteration_id = iteration_id_j,
        scenario_index = scenario_index_j,
        sim_row_id = sim_row_id_j,
        simulation_seed = seed_j,
        worst_strategy = worst_strategy
      )
  }
  
  out <- dplyr::bind_rows(fit_list)
  
  rm(dat_j)
  gc()
  
  out
}