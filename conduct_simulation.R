setTimeLimit(
  cpu = Inf,
  elapsed = Inf,
  transient = FALSE
)

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble",
  "MASS",
  "sandwich",
  "lmtest",
  "clustermq",
  "data.table"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(data.table)
})

arguments <- commandArgs(trailingOnly = TRUE)

test_run <- "--test" %in% arguments ||
  identical(
    tolower(
      Sys.getenv(
        "SIM_TEST",
        unset = "false"
      )
    ),
    "true"
  )

resolve_project_dir <- function() {
  script_path <- NA_character_
  
  for (i in rev(seq_len(sys.nframe()))) {
    sourced_file <- get0(
      "ofile",
      envir = sys.frame(i),
      inherits = FALSE
    )
    
    if (
      is.character(sourced_file) &&
      length(sourced_file) == 1L &&
      !is.na(sourced_file) &&
      nzchar(sourced_file) &&
      identical(
        basename(sourced_file),
        "conduct_simulation.R"
      )
    ) {
      script_path <- sourced_file
      break
    }
  }
  
  if (is.na(script_path)) {
    all_args <- commandArgs(
      trailingOnly = FALSE
    )
    
    file_arg <- grep(
      "^--file=",
      all_args,
      value = TRUE
    )
    
    if (length(file_arg) == 1L) {
      candidate <- sub(
        "^--file=",
        "",
        file_arg
      )
      
      if (
        identical(
          basename(candidate),
          "conduct_simulation.R"
        )
      ) {
        script_path <- candidate
      }
    }
    
    if (is.na(script_path)) {
      f_index <- which(
        all_args == "-f"
      )
      
      if (
        length(f_index) == 1L &&
        f_index < length(all_args)
      ) {
        candidate <- all_args[[f_index + 1L]]
        
        if (
          identical(
            basename(candidate),
            "conduct_simulation.R"
          )
        ) {
          script_path <- candidate
        }
      }
    }
  }
  
  if (is.na(script_path)) {
    stop(
      "Could not determine the location of conduct_simulation.R. ",
      "Run it with Rscript or source the file by path."
    )
  }
  
  dirname(
    normalizePath(
      path.expand(script_path),
      winslash = "/",
      mustWork = TRUE
    )
  )
}

project_dir <- resolve_project_dir()

simulation_function_file <- file.path(
  project_dir,
  "functions",
  "function_simulation.R"
)

methods_function_file <- file.path(
  project_dir,
  "functions",
  "function_methods.R"
)

required_files <- c(
  simulation_function_file,
  methods_function_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Required function files were not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

source(
  simulation_function_file,
  local = .GlobalEnv
)

source(
  methods_function_file,
  local = .GlobalEnv
)

required_functions <- c(
  "simulate_longitudinal",
  "generate_baseline_endpoint",
  "generate_baseline_covariate",
  "generate_copula_change_matrix",
  "generate_copula_bounded_matrix",
  "generate_copula_endpoint_matrix",
  "make_ar1_cor",
  "get_beta_shapes_for_endpoint",
  "finalize_endpoint_and_change",
  "truncate_range",
  "apply_worst_score_strategy",
  "fit_simulation_data",
  "run_all_methods",
  "benchmark_parallel_func",
  "model_fitting_parallel_func",
  ".compute_true_estimand_one_strategy",
  ".safe_apply_worst_score_strategy",
  ".normalize_strategy_output",
  ".extract_first_existing_col",
  "get_default_covars",
  "fit_ancova",
  "fit_ancova_sandwich",
  "fit_huber_sandwich",
  ".safe_ols_trt",
  ".make_formula",
  ".extract_p_value",
  "make_sim_params"
)

missing_functions <- required_functions[
  !vapply(
    required_functions,
    exists,
    logical(1),
    mode = "function",
    inherits = TRUE
  )
]

if (length(missing_functions) > 0L) {
  stop(
    "Required functions were not found: ",
    paste(missing_functions, collapse = ", ")
  )
}

if (!exists("METHOD_REGISTRY", inherits = TRUE)) {
  stop("METHOD_REGISTRY was not found.")
}

alpha <- 0.05

visits <- c(
  4, 12, 20, 28, 36, 44, 52
)

analysis_visit <- 52

wide_delta_grid <- seq(
  0,
  16,
  by = 2
)

narrow_delta_grid <- seq(
  0,
  1.6,
  by = 0.2
)

worst_direction <- "higher"

seed0 <- 1001

benchmark_seed0 <- 9000001

rng_root_seed <- 1234567L

if (test_run) {
  run_name <- "simulation_test"
  
  nsim_type1 <- 3L
  nsim_power <- 3L
  
  benchmark_n_total <- 100L
  
  fit_n_jobs <- 2L
  benchmark_n_jobs <- 2L
  
  fit_batch_size <- 200L
} else {
  run_name <- "simulation"
  
  nsim_type1 <- 10000L
  nsim_power <- 10000L
  
  benchmark_n_total <- 250000L
  
  fit_n_jobs <- 50L
  benchmark_n_jobs <- 5L
  
  fit_batch_size <- 50000L
}

benchmark_n_per_arm <- as.integer(
  benchmark_n_total / 2L
)

if (benchmark_n_per_arm * 2L != benchmark_n_total) {
  stop("benchmark_n_total must be even.")
}

methods_to_run <- c(
  "ANCOVA",
  "ANCOVA+HC3",
  "Huber+HC3"
)

worst_strategy_grid <- c(
  "worst_overall",
  "worst_concurrent_visit",
  "q90_overall",
  "q90_control_overall",
  "q90_concurrent_visit",
  "q90_control_concurrent_visit",
  "worst_baseline",
  "worst_theoretical",
  "worst_theoretical_q90_endpoint",
  "worst_theoretical_q75_endpoint"
)

output_dir <- path.expand(
  Sys.getenv(
    "SIM_OUTPUT_DIR",
    unset = file.path(project_dir, "output")
  )
)

if (!nzchar(output_dir)) {
  stop("SIM_OUTPUT_DIR must not be empty.")
}

if (!dir.exists(output_dir)) {
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (!dir.exists(output_dir)) {
  stop(
    "Could not create output directory: ",
    output_dir
  )
}

final_rds_file <- file.path(
  output_dir,
  paste0(
    run_name,
    "_all_oc.rds"
  )
)

if (file.exists(final_rds_file)) {
  stop(
    "The final result file already exists. ",
    "Preserve or move it before starting this run: ",
    final_rds_file
  )
}

endpoint_category_defs <- tibble::tibble(
  endpoint_category = c(
    "wide",
    "narrow"
  ),
  
  endpoint_lower = c(
    0,
    0
  ),
  
  endpoint_upper = c(
    150,
    10
  ),
  
  baseline_endpoint_lower = c(
    0,
    0
  ),
  
  baseline_endpoint_upper = c(
    150,
    10
  ),
  
  change_lower = c(
    -150,
    -10
  ),
  
  change_upper = c(
    150,
    10
  ),
  
  endpoint_width = c(
    150,
    10
  ),
  
  sd_error_sim = c(
    1,
    0.5
  ),
  
  baseline_endpoint_normal_sd_sim = c(
    24,
    1.6
  ),
  
  change_normal_sd_sim = c(
    38,
    2.54
  ),
  
  delta_grid = list(
    wide_delta_grid,
    narrow_delta_grid
  )
)

endpoint_distribution_defs <- tibble::tribble(
  ~endpoint_dist,
  "normal",
  "left_skewed",
  "right_skewed"
)

scenario_variant_defs <- tibble::tribble(
  ~scenario_name,
  ~scenario_group_label,
  ~prob_ice1_c,
  ~prob_ice1_t,
  ~baseline_dist,
  ~baseline_endpoint,
  ~ice_type,
  
  "base",
  "Base",
  0.10,
  0.10,
  "normal",
  TRUE,
  "MCAR",
  
  "small_ice_balanced",
  "Small ICE balanced",
  0.05,
  0.05,
  "normal",
  TRUE,
  "MCAR",
  
  "high_ice_balanced",
  "High ICE balanced",
  0.20,
  0.20,
  "normal",
  TRUE,
  "MCAR",
  
  "placebo_higher_ice",
  "ICE imbalance placebo higher",
  0.20,
  0.05,
  "normal",
  TRUE,
  "MCAR",
  
  "normal_baseline",
  "ICE MAR normal baseline",
  0.10,
  0.10,
  "normal",
  TRUE,
  "MAR",
  
  "left_skewed_baseline",
  "ICE MAR left skewed baseline",
  0.10,
  0.10,
  "left_skewed",
  TRUE,
  "MAR",
  
  "right_skewed_baseline",
  "ICE MAR right skewed baseline",
  0.10,
  0.10,
  "right_skewed",
  TRUE,
  "MAR"
)

scenario_defs <- tidyr::expand_grid(
  endpoint_category_defs,
  endpoint_distribution_defs,
  scenario_variant_defs
) |>
  dplyr::mutate(
    scenario_group = paste(
      endpoint_category,
      endpoint_dist,
      scenario_group_label,
      sep = " | "
    ),
    
    scenario_label = paste(
      endpoint_category,
      endpoint_dist,
      scenario_group_label,
      sep = " | "
    ),
    
    params = purrr::pmap(
      list(
        endpoint_category = endpoint_category,
        endpoint_lower = endpoint_lower,
        endpoint_upper = endpoint_upper,
        baseline_endpoint_lower = baseline_endpoint_lower,
        baseline_endpoint_upper = baseline_endpoint_upper,
        change_lower = change_lower,
        change_upper = change_upper,
        endpoint_width = endpoint_width,
        sd_error_sim = sd_error_sim,
        baseline_endpoint_normal_sd_sim =
          baseline_endpoint_normal_sd_sim,
        change_normal_sd_sim = change_normal_sd_sim,
        endpoint_dist = endpoint_dist,
        scenario_name = scenario_name,
        scenario_group_label = scenario_group_label,
        baseline_dist = baseline_dist,
        baseline_endpoint = baseline_endpoint,
        prob_ice1_c = prob_ice1_c,
        prob_ice1_t = prob_ice1_t,
        ice_type = ice_type
      ),
      make_sim_params
    )
  )

scenarios_expanded <- scenario_defs |>
  dplyr::mutate(
    delta_slope = delta_grid
  ) |>
  tidyr::unnest(
    cols = c(delta_slope)
  ) |>
  dplyr::mutate(
    params = purrr::map2(
      params,
      delta_slope,
      function(p, d) {
        p$delta_slope <- d
        p
      }
    ),
    
    .scenario_index = dplyr::row_number(),
    
    nsim_scenario = dplyr::if_else(
      !is.na(delta_slope) &
        abs(delta_slope) < 1e-12,
      nsim_type1,
      nsim_power
    )
  ) |>
  dplyr::select(
    -delta_grid
  )

expected_base_scenarios <- 2L * 3L * 7L

expected_expanded_scenarios <-
  expected_base_scenarios * 9L

if (
  nrow(scenario_defs) != expected_base_scenarios ||
  nrow(scenarios_expanded) != expected_expanded_scenarios
) {
  stop("Unexpected number of scenario rows.")
}

expected_benchmark_rows <-
  expected_expanded_scenarios *
  length(worst_strategy_grid)

expected_fitting_jobs <- sum(
  scenarios_expanded$nsim_scenario
)

RNGkind("L'Ecuyer-CMRG")

set.seed(rng_root_seed)

rng_next_state <- .Random.seed

allocate_rng_streams <- function(n) {
  n <- as.integer(n)
  
  if (is.na(n) || n < 0L) {
    stop("n must be a nonnegative integer.")
  }
  
  states <- matrix(
    NA_integer_,
    nrow = n,
    ncol = 7L
  )
  
  if (n > 0L) {
    for (i in seq_len(n)) {
      states[i, ] <- rng_next_state
      
      rng_next_state <<- parallel::nextRNGStream(
        rng_next_state
      )
    }
  }
  
  colnames(states) <- paste0(
    "rng",
    seq_len(7L)
  )
  
  states
}

error_message <- function(x) {
  if (inherits(x, "condition")) {
    return(conditionMessage(x))
  }
  
  if (inherits(x, "try-error")) {
    return(as.character(x))
  }
  
  if (is.character(x)) {
    return(paste(x, collapse = "\n"))
  }
  
  if (
    is.list(x) &&
    !is.null(x$message)
  ) {
    return(as.character(x$message))
  }
  
  paste(
    capture.output(
      str(x, max.level = 2)
    ),
    collapse = "\n"
  )
}

find_column <- function(
    x,
    candidates,
    required = TRUE,
    label = "column"
) {
  found <- candidates[
    candidates %in% names(x)
  ]
  
  if (length(found) > 0L) {
    return(found[[1]])
  }
  
  if (isTRUE(required)) {
    stop(
      "Could not find ",
      label,
      ". Tried: ",
      paste(candidates, collapse = ", "),
      ". Available columns: ",
      paste(names(x), collapse = ", ")
    )
  }
  
  NA_character_
}

benchmark_const <- list(
  scenarios_expanded = scenarios_expanded,
  
  benchmark_n_per_arm = benchmark_n_per_arm,
  
  benchmark_seed0 = benchmark_seed0,
  
  sim_visits = visits,
  
  analysis_visit = analysis_visit,
  
  worst_strategy_grid_string = paste(
    worst_strategy_grid,
    collapse = "|"
  ),
  
  outcome_var = "chg",
  
  worst_direction = worst_direction
)

benchmark_grid <- tibble::tibble(
  scenario_index = scenarios_expanded$.scenario_index
)

benchmark_rng <- allocate_rng_streams(
  nrow(benchmark_grid)
)

benchmark_grid <- dplyr::bind_cols(
  benchmark_grid,
  tibble::as_tibble(benchmark_rng)
)

rm(benchmark_rng)

benchmark_export <- list(
  benchmark_parallel_func = benchmark_parallel_func,
  
  simulate_longitudinal = simulate_longitudinal,
  
  generate_baseline_endpoint =
    generate_baseline_endpoint,
  
  generate_baseline_covariate =
    generate_baseline_covariate,
  
  generate_copula_change_matrix =
    generate_copula_change_matrix,
  
  generate_copula_bounded_matrix =
    generate_copula_bounded_matrix,
  
  generate_copula_endpoint_matrix =
    generate_copula_endpoint_matrix,
  
  make_ar1_cor = make_ar1_cor,
  
  get_beta_shapes_for_endpoint =
    get_beta_shapes_for_endpoint,
  
  finalize_endpoint_and_change =
    finalize_endpoint_and_change,
  
  truncate_range = truncate_range,
  
  apply_worst_score_strategy =
    apply_worst_score_strategy,
  
  .compute_true_estimand_one_strategy =
    .compute_true_estimand_one_strategy,
  
  .safe_apply_worst_score_strategy =
    .safe_apply_worst_score_strategy,
  
  .normalize_strategy_output =
    .normalize_strategy_output,
  
  .extract_first_existing_col =
    .extract_first_existing_col
)

benchmark_list <- suppressMessages(
  clustermq::Q_rows(
    fun = benchmark_parallel_func,
    
    df = benchmark_grid,
    
    const = benchmark_const,
    
    n_jobs = min(
      nrow(benchmark_grid),
      benchmark_n_jobs
    ),
    
    fail_on_error = FALSE,
    
    pkgs = c(
      "dplyr",
      "tidyr",
      "purrr",
      "tibble",
      "MASS"
    ),
    
    export = benchmark_export
  )
)

benchmark_ok <- vapply(
  benchmark_list,
  inherits,
  logical(1),
  what = "data.frame"
)

if (!all(benchmark_ok)) {
  failed_ids <- which(!benchmark_ok)
  
  n_show <- min(
    length(failed_ids),
    10L
  )
  
  failure_messages <- vapply(
    benchmark_list[
      failed_ids[seq_len(n_show)]
    ],
    error_message,
    character(1)
  )
  
  stop(
    "Benchmark jobs failed. Indices: ",
    paste(failed_ids, collapse = ", "),
    "\n",
    paste(
      failure_messages,
      collapse = "\n\n"
    )
  )
}

benchmark_estimands <- dplyr::bind_rows(
  benchmark_list
)

if (
  nrow(benchmark_estimands) !=
  expected_benchmark_rows
) {
  stop(
    "Unexpected benchmark row count. Expected ",
    expected_benchmark_rows,
    ", found ",
    nrow(benchmark_estimands),
    "."
  )
}

rm(
  benchmark_list,
  benchmark_export
)

gc()

benchmark_key_check <- benchmark_estimands |>
  dplyr::count(
    scenario_index,
    worst_strategy
  )

if (
  nrow(benchmark_key_check) != expected_benchmark_rows ||
  any(benchmark_key_check$n != 1L) ||
  any(!is.finite(benchmark_estimands$true_estimand))
) {
  stop(
    "Benchmark results are incomplete, duplicated, or non-finite."
  )
}

fit_const <- list(
  scenarios_expanded = scenarios_expanded,
  
  seed0 = seed0,
  
  nsim = max(
    scenarios_expanded$nsim_scenario
  ),
  
  sim_visits = visits,
  
  analysis_visit = analysis_visit,
  
  alpha = alpha,
  
  methods_to_run_string = paste(
    methods_to_run,
    collapse = "|"
  ),
  
  worst_strategy_grid_string = paste(
    worst_strategy_grid,
    collapse = "|"
  ),
  
  outcome_var = "chg",
  
  worst_direction = worst_direction
)

fit_grid <- scenarios_expanded |>
  dplyr::transmute(
    scenario_index = .scenario_index,
    
    nsim_scenario = nsim_scenario
  ) |>
  dplyr::rowwise() |>
  dplyr::reframe(
    scenario_index = scenario_index,
    
    iteration_id = seq_len(nsim_scenario)
  ) |>
  dplyr::ungroup()

if (nrow(fit_grid) != expected_fitting_jobs) {
  stop(
    "Unexpected number of fitting jobs. Expected ",
    expected_fitting_jobs,
    ", found ",
    nrow(fit_grid),
    "."
  )
}

fit_export <- list(
  METHOD_REGISTRY = METHOD_REGISTRY,
  
  model_fitting_parallel_func =
    model_fitting_parallel_func,
  
  simulate_longitudinal = simulate_longitudinal,
  
  generate_baseline_endpoint =
    generate_baseline_endpoint,
  
  generate_baseline_covariate =
    generate_baseline_covariate,
  
  generate_copula_change_matrix =
    generate_copula_change_matrix,
  
  generate_copula_bounded_matrix =
    generate_copula_bounded_matrix,
  
  generate_copula_endpoint_matrix =
    generate_copula_endpoint_matrix,
  
  make_ar1_cor = make_ar1_cor,
  
  get_beta_shapes_for_endpoint =
    get_beta_shapes_for_endpoint,
  
  finalize_endpoint_and_change =
    finalize_endpoint_and_change,
  
  truncate_range = truncate_range,
  
  fit_simulation_data = fit_simulation_data,
  
  apply_worst_score_strategy =
    apply_worst_score_strategy,
  
  run_all_methods = run_all_methods,
  
  get_default_covars = get_default_covars,
  
  fit_ancova = fit_ancova,
  
  fit_ancova_sandwich = fit_ancova_sandwich,
  
  fit_huber_sandwich = fit_huber_sandwich,
  
  .safe_ols_trt = .safe_ols_trt,
  
  .make_formula = .make_formula,
  
  .extract_p_value = .extract_p_value,
  
  .extract_first_existing_col =
    .extract_first_existing_col
)

fit_batches <- split(
  fit_grid,
  
  ceiling(
    seq_len(nrow(fit_grid)) /
      fit_batch_size
  )
)

summarise_fit_batch <- function(
    fit_results,
    alpha
) {
  dt <- data.table::as.data.table(
    fit_results
  )
  
  scenario_col <- find_column(
    dt,
    c(
      "scenario_index",
      ".scenario_index"
    ),
    label = "scenario index"
  )
  
  method_col <- find_column(
    dt,
    c(
      "method",
      "method_name"
    ),
    label = "method"
  )
  
  strategy_col <- find_column(
    dt,
    c(
      "worst_strategy",
      "strategy"
    ),
    label = "composite strategy"
  )
  
  estimate_col <- find_column(
    dt,
    c(
      "treatment_difference",
      "mean_treatment_difference",
      "estimate",
      "est",
      "trt_estimate",
      "trt_effect",
      "treatment_effect"
    ),
    label = "treatment estimate"
  )
  
  se_col <- find_column(
    dt,
    c(
      "estimated_se",
      "std_error",
      "standard_error",
      "se",
      "robust_se"
    ),
    required = FALSE,
    label = "estimated SE"
  )
  
  p_col <- find_column(
    dt,
    c(
      "p_value",
      "pval",
      "p.value",
      "p"
    ),
    label = "p-value"
  )
  
  data.table::setnames(
    dt,
    
    c(
      scenario_col,
      method_col,
      strategy_col,
      estimate_col,
      p_col
    ),
    
    c(
      "scenario_index",
      "method",
      "worst_strategy",
      "treatment_difference",
      "p_value"
    )
  )
  
  if (!is.na(se_col)) {
    data.table::setnames(
      dt,
      se_col,
      "estimated_se"
    )
  } else {
    dt[, estimated_se := NA_real_]
  }
  
  dt[
    ,
    treatment_difference :=
      as.numeric(treatment_difference)
  ]
  
  dt[
    ,
    estimated_se :=
      as.numeric(estimated_se)
  ]
  
  dt[
    ,
    p_value :=
      as.numeric(p_value)
  ]
  
  dt[
    ,
    fit_ok :=
      is.finite(treatment_difference) &
      is.finite(p_value)
  ]
  
  dt[
    ,
    se_ok :=
      fit_ok &
      is.finite(estimated_se)
  ]
  
  dt[
    ,
    reject :=
      fit_ok &
      p_value < alpha
  ]
  
  dt[
    ,
    .(
      attempted = .N,
      
      valid_fits = sum(fit_ok),
      
      rejections = sum(reject),
      
      estimate_sum = sum(
        treatment_difference[fit_ok]
      ),
      
      estimate_square_sum = sum(
        treatment_difference[fit_ok]^2
      ),
      
      valid_se = sum(se_ok),
      
      se_sum = sum(
        estimated_se[se_ok]
      )
    ),
    
    by = .(
      scenario_index,
      method,
      worst_strategy
    )
  ]
}

batch_summaries <- vector(
  "list",
  length(fit_batches)
)

for (b in seq_along(fit_batches)) {
  batch_rng <- allocate_rng_streams(
    nrow(fit_batches[[b]])
  )
  
  batch_grid <- dplyr::bind_cols(
    fit_batches[[b]],
    tibble::as_tibble(batch_rng)
  )
  
  rm(batch_rng)
  
  batch_results <- suppressMessages(
    clustermq::Q_rows(
      fun = model_fitting_parallel_func,
      
      df = batch_grid,
      
      const = fit_const,
      
      n_jobs = min(
        nrow(batch_grid),
        fit_n_jobs
      ),
      
      fail_on_error = FALSE,
      
      pkgs = c(
        "dplyr",
        "tidyr",
        "purrr",
        "tibble",
        "MASS",
        "sandwich",
        "lmtest"
      ),
      
      export = fit_export
    )
  )
  
  batch_ok <- vapply(
    batch_results,
    inherits,
    logical(1),
    what = "data.frame"
  )
  
  if (!all(batch_ok)) {
    failed_ids <- which(!batch_ok)
    
    n_show <- min(
      length(failed_ids),
      10L
    )
    
    failure_messages <- vapply(
      batch_results[
        failed_ids[seq_len(n_show)]
      ],
      error_message,
      character(1)
    )
    
    stop(
      "Fitting jobs failed in batch ",
      b,
      ". Indices: ",
      paste(failed_ids, collapse = ", "),
      "\n",
      paste(
        failure_messages,
        collapse = "\n\n"
      )
    )
  }
  
  fit_results_batch <- dplyr::bind_rows(
    batch_results
  )
  
  expected_batch_rows <-
    nrow(batch_grid) *
    length(methods_to_run) *
    length(worst_strategy_grid)
  
  if (nrow(fit_results_batch) != expected_batch_rows) {
    stop(
      "Unexpected number of fitting result rows in batch ",
      b,
      ". Expected ",
      expected_batch_rows,
      ", found ",
      nrow(fit_results_batch),
      "."
    )
  }
  
  batch_summaries[[b]] <- summarise_fit_batch(
    fit_results = fit_results_batch,
    alpha = alpha
  )
  
  rm(
    batch_results,
    fit_results_batch,
    batch_grid
  )
  
  gc()
}

fit_summary <- data.table::rbindlist(
  batch_summaries,
  use.names = TRUE,
  fill = TRUE
)

rm(batch_summaries)

fit_summary <- fit_summary[
  ,
  .(
    attempted = sum(attempted),
    
    valid_fits = sum(valid_fits),
    
    rejections = sum(rejections),
    
    estimate_sum = sum(estimate_sum),
    
    estimate_square_sum = sum(
      estimate_square_sum
    ),
    
    valid_se = sum(valid_se),
    
    se_sum = sum(se_sum)
  ),
  
  by = .(
    scenario_index,
    method,
    worst_strategy
  )
]

fit_summary[
  ,
  rejection_rate := data.table::fifelse(
    valid_fits > 0,
    
    rejections / valid_fits,
    
    NA_real_
  )
]

fit_summary[
  ,
  rejection_mcse := data.table::fifelse(
    valid_fits > 0,
    
    sqrt(
      rejection_rate *
        (1 - rejection_rate) /
        valid_fits
    ),
    
    NA_real_
  )
]

fit_summary[
  ,
  mean_estimate := data.table::fifelse(
    valid_fits > 0,
    
    estimate_sum / valid_fits,
    
    NA_real_
  )
]

fit_summary[
  ,
  empirical_sd := data.table::fifelse(
    valid_fits > 1,
    
    sqrt(
      pmax(
        0,
        
        (
          estimate_square_sum -
            estimate_sum^2 / valid_fits
        ) /
          (valid_fits - 1)
      )
    ),
    
    NA_real_
  )
]

fit_summary[
  ,
  mean_se := data.table::fifelse(
    valid_se > 0,
    
    se_sum / valid_se,
    
    NA_real_
  )
]

scenario_metadata <- scenarios_expanded |>
  dplyr::select(
    scenario_index = .scenario_index,
    endpoint_category,
    endpoint_dist,
    scenario_name,
    scenario_group_label,
    delta_slope,
    expected_attempts = nsim_scenario
  )

benchmark_key <- benchmark_estimands |>
  dplyr::select(
    scenario_index,
    worst_strategy,
    true_estimand
  )

fit_summary <- merge(
  fit_summary,
  
  data.table::as.data.table(
    scenario_metadata
  ),
  
  by = "scenario_index",
  
  all.x = TRUE
)

fit_summary <- merge(
  fit_summary,
  
  data.table::as.data.table(
    benchmark_key
  ),
  
  by = c(
    "scenario_index",
    "worst_strategy"
  ),
  
  all.x = TRUE
)

expected_oc_rows <-
  nrow(scenarios_expanded) *
  length(methods_to_run) *
  length(worst_strategy_grid)

if (nrow(fit_summary) != expected_oc_rows) {
  stop(
    "Unexpected number of scenario, method, and strategy combinations."
  )
}

if (
  anyNA(fit_summary$expected_attempts) ||
  any(
    fit_summary$attempted !=
    fit_summary$expected_attempts
  )
) {
  stop(
    "At least one scenario, method, and strategy combination ",
    "has an unexpected number of attempted fits."
  )
}

if (any(!is.finite(fit_summary$true_estimand))) {
  stop(
    "At least one benchmark estimand could not be matched."
  )
}

if (
  !setequal(
    unique(fit_summary$method),
    methods_to_run
  )
) {
  stop(
    "The methods in the results do not match the requested methods."
  )
}

if (
  !setequal(
    unique(fit_summary$worst_strategy),
    worst_strategy_grid
  )
) {
  stop(
    "The strategies in the results do not match the requested strategies."
  )
}

fit_summary[
  ,
  bias := mean_estimate - true_estimand
]

fit_summary[
  ,
  bias_mcse := data.table::fifelse(
    valid_fits > 0,
    
    empirical_sd / sqrt(valid_fits),
    
    NA_real_
  )
]

fit_summary[
  ,
  se_calibration_ratio := data.table::fifelse(
    is.finite(empirical_sd) &
      empirical_sd > 0,
    
    mean_se / empirical_sd,
    
    NA_real_
  )
]

fit_summary[
  ,
  type1_error_plot := data.table::fifelse(
    !is.na(delta_slope) &
      abs(delta_slope) < 1e-12,
    
    rejection_rate,
    
    NA_real_
  )
]

fit_summary[
  ,
  type1_error_mcse := data.table::fifelse(
    !is.na(delta_slope) &
      abs(delta_slope) < 1e-12,
    
    rejection_mcse,
    
    NA_real_
  )
]

fit_summary[
  ,
  power_plot := data.table::fifelse(
    !is.na(delta_slope) &
      abs(delta_slope) >= 1e-12,
    
    rejection_rate,
    
    NA_real_
  )
]

fit_summary[
  ,
  power_mcse := data.table::fifelse(
    !is.na(delta_slope) &
      abs(delta_slope) >= 1e-12,
    
    rejection_mcse,
    
    NA_real_
  )
]

plot_results <- tibble::as_tibble(
  fit_summary
) |>
  dplyr::select(
    endpoint_category,
    endpoint_dist,
    scenario_name,
    scenario_group_label,
    delta_slope,
    method,
    worst_strategy,
    power_plot,
    power_mcse,
    type1_error_plot,
    type1_error_mcse,
    bias,
    bias_mcse,
    se_calibration_ratio
  )

saveRDS(
  plot_results,
  final_rds_file,
  compress = "xz"
)

message(
  "Results saved to: ",
  final_rds_file
)

invisible(plot_results)