required_method_packages <- c(
  "MASS",
  "sandwich",
  "lmtest",
  "dplyr",
  "tibble"
)

missing_method_packages <- required_method_packages[
  !vapply(
    required_method_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_method_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_method_packages, collapse = ", ")
  )
}

rm(
  required_method_packages,
  missing_method_packages
)

.make_formula <- function(
    outcome = "y",
    trt = "trt",
    covars = character()
) {
  rhs <- c(trt, covars)
  rhs <- rhs[nzchar(rhs)]
  
  stats::as.formula(
    paste(
      outcome,
      "~",
      paste(rhs, collapse = " + ")
    )
  )
}

.extract_p_value <- function(x) {
  if (is.null(x)) {
    return(NA_real_)
  }
  
  if (is.numeric(x) && length(x) == 1L) {
    return(as.numeric(x))
  }
  
  if (inherits(x, "htest")) {
    return(as.numeric(x$p.value))
  }
  
  if (is.list(x)) {
    common_names <- c(
      "p.value",
      "pvalue",
      "p.value.W",
      "p.value.N",
      "pval",
      "p"
    )
    
    for (nm in common_names) {
      if (!is.null(x[[nm]]) && is.numeric(x[[nm]])) {
        return(as.numeric(x[[nm]][1]))
      }
    }
    
    flat <- unlist(
      x,
      recursive = TRUE
    )
    
    flat_names <- names(flat)
    
    if (!is.null(flat_names)) {
      idx <- grep(
        "p",
        flat_names,
        ignore.case = TRUE
      )
      
      if (length(idx) > 0L) {
        val <- suppressWarnings(
          as.numeric(flat[idx[1]])
        )
        
        if (!is.na(val)) {
          return(val)
        }
      }
    }
  }
  
  NA_real_
}

get_default_covars <- function(dat) {
  covars <- c(
    "base",
    "base2"
  )
  
  covars[covars %in% names(dat)]
}

.safe_ols_trt <- function(
    dat,
    covars = c("base"),
    robust = FALSE,
    hc_type = "HC3",
    method_label = "ANCOVA"
) {
  if (!all(c("y", "trt") %in% names(dat))) {
    stop("Variables 'y' and 'trt' are required.")
  }
  
  covars <- covars[covars %in% names(dat)]
  
  use_vars <- unique(
    c(
      "y",
      "trt",
      covars
    )
  )
  
  dat <- dat[, use_vars, drop = FALSE]
  
  dat <- dat[
    stats::complete.cases(
      dat[, c("y", "trt"), drop = FALSE]
    ),
    ,
    drop = FALSE
  ]
  
  if (nrow(dat) < 3L) {
    stop("Too few observed rows for ANCOVA.")
  }
  
  if (length(unique(dat$trt)) < 2L) {
    stop("Both treatment groups must be present.")
  }
  
  dat$trt <- as.numeric(dat$trt)
  
  form <- .make_formula(
    outcome = "y",
    trt = "trt",
    covars = covars
  )
  
  mf <- stats::model.frame(
    form,
    data = dat,
    na.action = stats::na.omit
  )
  
  y <- stats::model.response(mf)
  
  X <- stats::model.matrix(
    form,
    data = mf
  )
  
  if (!"trt" %in% colnames(X)) {
    stop("Treatment coefficient 'trt' not found in model matrix.")
  }
  
  n <- nrow(X)
  p <- ncol(X)
  
  if (n <= p) {
    stop("Not enough observations for ANCOVA degrees of freedom.")
  }
  
  qrX <- qr(X)
  rankX <- qrX$rank
  
  if (rankX < p) {
    keep <- qrX$pivot[seq_len(rankX)]
    Xr <- X[, keep, drop = FALSE]
  } else {
    keep <- seq_len(p)
    Xr <- X
  }
  
  if (!"trt" %in% colnames(Xr)) {
    stop(
      "Treatment coefficient is not estimable because of rank deficiency."
    )
  }
  
  qrR <- qr(Xr)
  
  beta_r <- as.numeric(
    qr.coef(
      qrR,
      y
    )
  )
  
  names(beta_r) <- colnames(Xr)
  
  fitted <- as.numeric(
    Xr %*% beta_r
  )
  
  resid <- as.numeric(
    y - fitted
  )
  
  df <- n - ncol(Xr)
  
  if (df <= 0L) {
    stop("Non-positive residual degrees of freedom.")
  }
  
  Rmat <- qr.R(qrR)
  
  bread <- chol2inv(Rmat)
  
  dimnames(bread) <- list(
    colnames(Xr),
    colnames(Xr)
  )
  
  if (isTRUE(robust)) {
    if (!identical(hc_type, "HC3")) {
      stop("ANCOVA supports HC3 only.")
    }
    
    Qmat <- qr.Q(qrR)
    
    h <- rowSums(Qmat^2)
    
    h <- pmin(
      h,
      1 - 1e-8
    )
    
    omega <- (
      resid / (1 - h)
    )^2
    
    meat <- t(Xr) %*% (
      Xr * omega
    )
    
    dimnames(meat) <- list(
      colnames(Xr),
      colnames(Xr)
    )
    
    V <- bread %*% meat %*% bread
  } else {
    sigma2 <- sum(resid^2) / df
    
    V <- sigma2 * bread
  }
  
  dimnames(V) <- list(
    colnames(Xr),
    colnames(Xr)
  )
  
  est <- as.numeric(
    beta_r["trt"]
  )
  
  se <- sqrt(
    as.numeric(
      V["trt", "trt"]
    )
  )
  
  if (!is.finite(se) || se <= 0) {
    pval <- NA_real_
  } else {
    tval <- est / se
    
    pval <- 2 * stats::pt(
      abs(tval),
      df = df,
      lower.tail = FALSE
    )
  }
  
  list(
    method = method_label,
    est = est,
    se = se,
    p = as.numeric(pval),
    pvalue = as.numeric(pval),
    estimand = "mean_diff"
  )
}

fit_ancova <- function(
    dat,
    covars = c("base")
) {
  .safe_ols_trt(
    dat = dat,
    covars = covars,
    robust = FALSE,
    method_label = "ANCOVA"
  )
}

fit_ancova_sandwich <- function(
    dat,
    covars = c("base"),
    hc_type = "HC3",
    install_if_missing = getOption(
      "install_if_missing",
      FALSE
    )
) {
  .safe_ols_trt(
    dat = dat,
    covars = covars,
    robust = TRUE,
    hc_type = hc_type,
    method_label = paste0(
      "ANCOVA+",
      hc_type
    )
  )
}

fit_huber_sandwich <- function(
    dat,
    covars = c("base"),
    hc_type = "HC3",
    install_if_missing = getOption(
      "install_if_missing",
      FALSE
    )
) {
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Package 'MASS' is required for Huber regression.")
  }
  
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    stop("Package 'sandwich' is required for Huber+HC3.")
  }
  
  if (!requireNamespace("lmtest", quietly = TRUE)) {
    stop("Package 'lmtest' is required for Huber+HC3.")
  }
  
  if (!all(c("y", "trt") %in% names(dat))) {
    stop("Variables 'y' and 'trt' are required.")
  }
  
  covars <- covars[covars %in% names(dat)]
  
  use_vars <- unique(
    c(
      "y",
      "trt",
      covars
    )
  )
  
  dat <- dat[, use_vars, drop = FALSE]
  
  dat <- dat[
    stats::complete.cases(
      dat[, c("y", "trt"), drop = FALSE]
    ),
    ,
    drop = FALSE
  ]
  
  if (nrow(dat) < 3L) {
    stop("Too few observed rows for Huber.")
  }
  
  if (length(unique(dat$trt)) < 2L) {
    stop("Both treatment groups must be present.")
  }
  
  form <- .make_formula(
    outcome = "y",
    trt = "trt",
    covars = covars
  )
  
  first_convergence_warnings <- character(0)
  
  fit <- withCallingHandlers(
    MASS::rlm(
      form,
      data = dat,
      psi = MASS::psi.huber
    ),
    warning = function(w) {
      warning_text <- conditionMessage(w)
      
      if (
        grepl(
          "'rlm' failed to converge",
          warning_text,
          fixed = TRUE
        )
      ) {
        first_convergence_warnings <<- c(
          first_convergence_warnings,
          warning_text
        )
        
        invokeRestart("muffleWarning")
      }
    }
  )
  
  huber_initial_nonconverged <- !isTRUE(fit$converged)
  
  huber_retry_attempted <- FALSE
  
  if (huber_initial_nonconverged) {
    huber_retry_attempted <- TRUE
    
    fit_retry <- tryCatch(
      MASS::rlm(
        form,
        data = dat,
        psi = MASS::psi.huber,
        maxit = 200
      ),
      error = function(e) e
    )
    
    if (inherits(fit_retry, "error")) {
      if (length(first_convergence_warnings) > 0L) {
        warning(
          paste(
            unique(first_convergence_warnings),
            collapse = "; "
          ),
          call. = FALSE
        )
      }
      
      return(
        list(
          method = paste0("Huber+", hc_type),
          est = NA_real_,
          se = NA_real_,
          p = NA_real_,
          pvalue = NA_real_,
          estimand = "mean_diff",
          error = paste0(
            "Huber retry failed with an error: ",
            conditionMessage(fit_retry)
          ),
          fit_status = "retry_error",
          huber_initial_nonconverged = TRUE,
          huber_retry_attempted = TRUE,
          huber_nonconverged = NA
        )
      )
    }
    
    fit <- fit_retry
  }
  
  if (!isTRUE(fit$converged)) {
    if (length(first_convergence_warnings) > 0L) {
      warning(
        paste(
          unique(first_convergence_warnings),
          collapse = "; "
        ),
        call. = FALSE
      )
    }
    
    return(
      list(
        method = paste0("Huber+", hc_type),
        est = NA_real_,
        se = NA_real_,
        p = NA_real_,
        pvalue = NA_real_,
        estimand = "mean_diff",
        error = paste0(
          "Huber regression did not converge after retry ",
          "with maxit = 200."
        ),
        fit_status = "nonconverged",
        huber_initial_nonconverged = TRUE,
        huber_retry_attempted = TRUE,
        huber_nonconverged = TRUE
      )
    )
  }
  
  inference <- tryCatch(
    {
      V <- sandwich::vcovHC(
        fit,
        type = hc_type
      )
      
      tt <- lmtest::coeftest(
        fit,
        vcov. = V
      )
      
      pcol <- intersect(
        colnames(tt),
        c(
          "Pr(>|t|)",
          "Pr(>|z|)"
        )
      )[1]
      
      pval <- if (
        !is.na(pcol) &&
        "trt" %in% rownames(tt)
      ) {
        as.numeric(tt["trt", pcol])
      } else {
        NA_real_
      }
      
      list(
        est = as.numeric(tt["trt", "Estimate"]),
        se = as.numeric(tt["trt", "Std. Error"]),
        p = pval
      )
    },
    error = function(e) e
  )
  
  if (inherits(inference, "error")) {
    return(
      list(
        method = paste0("Huber+", hc_type),
        est = NA_real_,
        se = NA_real_,
        p = NA_real_,
        pvalue = NA_real_,
        estimand = "mean_diff",
        error = paste0(
          "Huber converged, but HC3 inference failed: ",
          conditionMessage(inference)
        ),
        fit_status = "inference_error",
        huber_initial_nonconverged =
          huber_initial_nonconverged,
        huber_retry_attempted =
          huber_retry_attempted,
        huber_nonconverged = FALSE
      )
    )
  }
  
  list(
    method = paste0("Huber+", hc_type),
    est = inference$est,
    se = inference$se,
    p = inference$p,
    pvalue = inference$p,
    estimand = "mean_diff",
    error = NA_character_,
    fit_status = "converged",
    huber_initial_nonconverged =
      huber_initial_nonconverged,
    huber_retry_attempted =
      huber_retry_attempted,
    huber_nonconverged = FALSE
  )
}

apply_worst_score_strategy <- function(
    dat,
    y_var = "chg",
    endpoint_var = "y",
    ice_var = "ice",
    visit_var = "AVISITN",
    baseline_var = "base",
    trt_var = "trt",
    worst_strategy = c(
      "worst_overall",
      "worst_concurrent_visit",
      "q90_overall",
      "q90_concurrent_visit",
      "q90_control_overall",
      "q90_control_concurrent_visit",
      "worst_baseline",
      "worst_theoretical",
      "worst_theoretical_q90_endpoint",
      "worst_theoretical_q75_endpoint",
      "fixed_endpoint_value"
    ),
    worse = c(
      "higher",
      "lower"
    ),
    endpoint_lower = 0,
    endpoint_upper = 10,
    analysis_scale = c(
      "change",
      "endpoint"
    ),
    q_prob = 0.90,
    fixed_endpoint_value = NULL
) {
  worst_strategy <- match.arg(worst_strategy)
  worse <- match.arg(worse)
  analysis_scale <- match.arg(analysis_scale)
  
  required_vars <- c(
    y_var,
    endpoint_var,
    ice_var,
    visit_var,
    baseline_var,
    trt_var
  )
  
  missing_vars <- setdiff(
    required_vars,
    names(dat)
  )
  
  if (length(missing_vars) > 0L) {
    stop(
      "Required variables are missing in dat: ",
      paste(missing_vars, collapse = ", ")
    )
  }
  
  idx <- dat[[ice_var]] == 1L |
    is.na(dat[[y_var]])
  
  idx[is.na(idx)] <- FALSE
  
  if (!any(idx)) {
    return(dat)
  }
  
  worst_fun <- if (worse == "higher") {
    max
  } else {
    min
  }
  
  set_endpoint_value <- function(val_endpoint) {
    if (!is.finite(val_endpoint)) {
      stop("Replacement endpoint value is not finite.")
    }
    
    if (analysis_scale == "endpoint") {
      dat[[y_var]][idx] <<- val_endpoint
    } else {
      dat[[y_var]][idx] <<-
        val_endpoint - dat[[baseline_var]][idx]
    }
    
    dat[[endpoint_var]][idx] <<- val_endpoint
  }
  
  if (worst_strategy == "fixed_endpoint_value") {
    if (
      is.null(fixed_endpoint_value) ||
      !is.finite(fixed_endpoint_value)
    ) {
      stop(
        "fixed_endpoint_value must be supplied when ",
        "worst_strategy = 'fixed_endpoint_value'."
      )
    }
    
    set_endpoint_value(fixed_endpoint_value)
    
    return(dat)
  }
  
  observed_endpoint_all <- dat[[endpoint_var]][
    !is.na(dat[[endpoint_var]])
  ]
  
  observed_endpoint_control <- dat[[endpoint_var]][
    !is.na(dat[[endpoint_var]]) &
      dat[[trt_var]] == 0
  ]
  
  if (length(observed_endpoint_all) == 0L) {
    observed_endpoint_all <- dat[[baseline_var]][
      !is.na(dat[[baseline_var]])
    ]
  }
  
  if (length(observed_endpoint_control) == 0L) {
    observed_endpoint_control <- observed_endpoint_all
  }
  
  if (worst_strategy == "worst_overall") {
    val <- worst_fun(
      observed_endpoint_all,
      na.rm = TRUE
    )
    
    set_endpoint_value(val)
    
    return(dat)
  }
  
  if (worst_strategy == "q90_overall") {
    val <- as.numeric(
      stats::quantile(
        observed_endpoint_all,
        probs = q_prob,
        na.rm = TRUE,
        type = 7
      )
    )
    
    set_endpoint_value(val)
    
    return(dat)
  }
  
  if (worst_strategy == "q90_control_overall") {
    val <- as.numeric(
      stats::quantile(
        observed_endpoint_control,
        probs = q_prob,
        na.rm = TRUE,
        type = 7
      )
    )
    
    set_endpoint_value(val)
    
    return(dat)
  }
  
  if (worst_strategy == "worst_baseline") {
    val <- worst_fun(
      dat[[baseline_var]],
      na.rm = TRUE
    )
    
    set_endpoint_value(val)
    
    return(dat)
  }
  
  if (worst_strategy == "worst_theoretical") {
    val <- if (worse == "higher") {
      endpoint_upper
    } else {
      endpoint_lower
    }
    
    set_endpoint_value(val)
    
    return(dat)
  }
  
  if (
    worst_strategy %in%
    c(
      "worst_theoretical_q90_endpoint",
      "worst_theoretical_q75_endpoint"
    )
  ) {
    q_theoretical <- if (
      worst_strategy == "worst_theoretical_q90_endpoint"
    ) {
      0.90
    } else {
      0.75
    }
    
    val <- if (worse == "higher") {
      endpoint_lower +
        q_theoretical * (
          endpoint_upper - endpoint_lower
        )
    } else {
      endpoint_upper -
        q_theoretical * (
          endpoint_upper - endpoint_lower
        )
    }
    
    set_endpoint_value(val)
    
    return(dat)
  }
  
  if (
    worst_strategy %in%
    c(
      "worst_concurrent_visit",
      "q90_concurrent_visit",
      "q90_control_concurrent_visit"
    )
  ) {
    if (worst_strategy == "worst_concurrent_visit") {
      by_visit <- dat |>
        dplyr::group_by(.data[[visit_var]]) |>
        dplyr::summarise(
          impute_endpoint = worst_fun(
            .data[[endpoint_var]],
            na.rm = TRUE
          ),
          .groups = "drop"
        )
    } else if (
      worst_strategy == "q90_concurrent_visit"
    ) {
      by_visit <- dat |>
        dplyr::group_by(.data[[visit_var]]) |>
        dplyr::summarise(
          impute_endpoint = as.numeric(
            stats::quantile(
              .data[[endpoint_var]],
              probs = q_prob,
              na.rm = TRUE,
              type = 7
            )
          ),
          .groups = "drop"
        )
    } else {
      by_visit <- dat |>
        dplyr::group_by(.data[[visit_var]]) |>
        dplyr::summarise(
          impute_endpoint = {
            x <- .data[[endpoint_var]][
              .data[[trt_var]] == 0
            ]
            
            if (
              length(x) == 0L ||
              all(is.na(x))
            ) {
              x <- .data[[endpoint_var]]
            }
            
            as.numeric(
              stats::quantile(
                x,
                probs = q_prob,
                na.rm = TRUE,
                type = 7
              )
            )
          },
          .groups = "drop"
        )
    }
    
    dat <- dplyr::left_join(
      dat,
      by_visit,
      by = visit_var
    )
    
    if (analysis_scale == "endpoint") {
      dat[[y_var]][idx] <-
        dat$impute_endpoint[idx]
    } else {
      dat[[y_var]][idx] <-
        dat$impute_endpoint[idx] -
        dat[[baseline_var]][idx]
    }
    
    dat[[endpoint_var]][idx] <-
      dat$impute_endpoint[idx]
    
    dat$impute_endpoint <- NULL
    
    return(dat)
  }
  
  stop("Unknown worst_strategy: ", worst_strategy)
}

METHOD_REGISTRY <- list(
  "ANCOVA" = function(dat, covars) {
    fit_ancova(
      dat,
      covars
    )
  },
  
  "ANCOVA+HC3" = function(dat, covars) {
    fit_ancova_sandwich(
      dat,
      covars,
      hc_type = "HC3"
    )
  },
  
  "Huber+HC3" = function(dat, covars) {
    fit_huber_sandwich(
      dat,
      covars,
      hc_type = "HC3"
    )
  }
)

run_all_methods <- function(
    dat,
    covars = c("base"),
    method_registry = METHOD_REGISTRY,
    methods_to_run = NULL
) {
  if (is.null(methods_to_run)) {
    methods_to_run <- names(method_registry)
  }
  
  methods_to_run <- intersect(
    methods_to_run,
    names(method_registry)
  )
  
  if (length(methods_to_run) == 0L) {
    stop("No requested methods are available in method_registry.")
  }
  
  out_list <- vector(
    "list",
    length(methods_to_run)
  )
  
  for (k in seq_along(methods_to_run)) {
    meth <- methods_to_run[[k]]
    
    out <- tryCatch(
      method_registry[[meth]](
        dat,
        covars
      ),
      error = function(e) {
        list(
          method = meth,
          est = NA_real_,
          se = NA_real_,
          p = NA_real_,
          pvalue = NA_real_,
          estimand = NA_character_,
          error = conditionMessage(e),
          fit_status = "error",
          huber_initial_nonconverged = NA,
          huber_retry_attempted = NA,
          huber_nonconverged = NA
        )
      }
    )
    
    out_list[[k]] <- tibble::tibble(
      method = as.character(out$method),
      
      est = as.numeric(out$est),
      
      se = as.numeric(out$se),
      
      p = as.numeric(out$p),
      
      pvalue = if (is.null(out$pvalue)) {
        as.numeric(out$p)
      } else {
        as.numeric(out$pvalue)
      },
      
      estimand = as.character(out$estimand),
      
      error = if (is.null(out$error)) {
        NA_character_
      } else {
        as.character(out$error)
      },
      
      fit_status = if (is.null(out$fit_status)) {
        if (
          is.null(out$error) ||
          is.na(out$error)
        ) {
          "ok"
        } else {
          "error"
        }
      } else {
        as.character(out$fit_status)
      },
      
      huber_initial_nonconverged =
        if (is.null(out$huber_initial_nonconverged)) {
          NA
        } else {
          as.logical(out$huber_initial_nonconverged)
        },
      
      huber_retry_attempted =
        if (is.null(out$huber_retry_attempted)) {
          NA
        } else {
          as.logical(out$huber_retry_attempted)
        },
      
      huber_nonconverged =
        if (is.null(out$huber_nonconverged)) {
          NA
        } else {
          as.logical(out$huber_nonconverged)
        }
    )
  }
  
  dplyr::bind_rows(out_list)
}

fit_simulation_data <- function(
    sim_tbl,
    visits,
    alpha = 0.05,
    methods_to_run = names(METHOD_REGISTRY),
    outcome_var = "chg",
    worst_strategy = "worst_overall",
    worse = "higher",
    endpoint_lower = 0,
    endpoint_upper = 10,
    analysis_scale = "change",
    q_prob = 0.90,
    fixed_endpoint_value = NULL
) {
  visits <- sort(
    unique(visits)
  )
  
  sim_out <- vector(
    "list",
    nrow(sim_tbl)
  )
  
  for (i in seq_len(nrow(sim_tbl))) {
    row_i <- sim_tbl[i, , drop = FALSE]
    
    dat0 <- row_i$data[[1]]
    
    dat0 <- apply_worst_score_strategy(
      dat = dat0,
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
      analysis_scale = analysis_scale,
      q_prob = q_prob,
      fixed_endpoint_value = fixed_endpoint_value
    )
    
    visit_out <- vector(
      "list",
      length(visits)
    )
    
    for (vv in seq_along(visits)) {
      v <- visits[[vv]]
      
      dat_v <- dat0 |>
        dplyr::filter(
          .data$AVISITN == v
        ) |>
        dplyr::mutate(
          endpoint_score = .data$y,
          y = .data[[outcome_var]]
        )
      
      covars_v <- get_default_covars(dat_v)
      
      fits <- run_all_methods(
        dat = dat_v,
        covars = covars_v,
        method_registry = METHOD_REGISTRY,
        methods_to_run = methods_to_run
      )
      
      true_v <- unique(dat_v$true)
      
      true_v <- true_v[
        !is.na(true_v)
      ]
      
      true_val_mean <- if (length(true_v) > 0L) {
        mean(true_v)
      } else {
        NA_real_
      }
      
      out <- fits |>
        dplyr::mutate(
          AVISITN = v,
          alpha = alpha,
          analysis_outcome = outcome_var,
          
          true = dplyr::case_when(
            estimand == "mean_diff" ~ true_val_mean,
            TRUE ~ NA_real_
          ),
          
          reject = !is.na(p) & p < alpha,
          
          bias = ifelse(
            !is.na(est) & !is.na(true),
            est - true,
            NA_real_
          ),
          
          lcl = ifelse(
            !is.na(est) & !is.na(se),
            est - stats::qnorm(1 - alpha / 2) * se,
            NA_real_
          ),
          
          ucl = ifelse(
            !is.na(est) & !is.na(se),
            est + stats::qnorm(1 - alpha / 2) * se,
            NA_real_
          ),
          
          cover = ifelse(
            !is.na(lcl) &
              !is.na(ucl) &
              !is.na(true),
            lcl <= true & true <= ucl,
            NA
          ),
          
          ci_width = ifelse(
            !is.na(lcl) & !is.na(ucl),
            ucl - lcl,
            NA_real_
          ),
          
          p_value = pvalue,
          pvalue = pvalue
        )
      
      meta_names <- setdiff(
        names(row_i),
        "data"
      )
      
      meta <- row_i[
        ,
        meta_names,
        drop = FALSE
      ]
      
      visit_out[[vv]] <- dplyr::bind_cols(
        meta[
          rep(
            1,
            nrow(out)
          ),
          ,
          drop = FALSE
        ],
        out
      )
    }
    
    sim_out[[i]] <- dplyr::bind_rows(
      visit_out
    )
  }
  
  dplyr::bind_rows(sim_out)
}

make_method_description_table <- function() {
  tibble::tribble(
    ~method, ~covariate_adjusted, ~estimand_scale,
    ~se_type, ~description,
    
    "ANCOVA",
    "Yes",
    "Mean difference",
    "Model-based",
    "Covariate-adjusted linear model.",
    
    "ANCOVA+HC3",
    "Yes",
    "Mean difference",
    "HC3 robust sandwich",
    "Covariate-adjusted linear model with HC3 robust SE.",
    
    "Huber+HC3",
    "Yes",
    "Robust location contrast",
    "HC3 robust sandwich",
    "Covariate-adjusted Huber regression with retry on nonconvergence."
  )
}

make_distribution_parameter_table <- function() {
  tibble::tribble(
    ~component, ~distribution, ~parameters,
    
    "Baseline endpoint",
    "Normal",
    "Mean at endpoint midpoint; SD specified by endpoint_normal_sd.",
    
    "Baseline endpoint",
    "Left-skewed beta",
    "Beta(5, 2), rescaled to endpoint range.",
    
    "Baseline endpoint",
    "Right-skewed beta",
    "Beta(2, 5), rescaled to endpoint range.",
    
    "Longitudinal change",
    "Normal",
    "Gaussian copula with normal marginal distribution, bounded to the change range.",
    
    "Longitudinal change",
    "Left-skewed beta",
    "Gaussian copula with beta mean 0.70 and concentration 12.",
    
    "Longitudinal change",
    "Right-skewed beta",
    "Gaussian copula with beta mean 0.30 and concentration 12.",
    
    "Correlation",
    "AR(1)",
    "Correlation is rho to the absolute visit-index distance."
  )
}