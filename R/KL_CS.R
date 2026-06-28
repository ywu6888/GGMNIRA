#' Case-Dropping Bootstrap for KL Divergence
#'
#' Computes case-dropping bootstrap samples for GGMNIRA KL indicators. The same
#' framework supports Node-level joint KL, Cross-construct marginal KL,
#' and Construct-level joint KL. Stability is evaluated with
#' Pearson-correlation-based CS for all result types.
#'
#' @param data A data frame or matrix containing the observed variables.
#' @param nBoots Integer. Number of successful case-dropping bootstrap samples.
#' @param nCores Integer. Number of parallel workers. By default, the
#'   function uses the detected number of physical cores minus one, with a
#'   lower bound of 2. Set `nCores = 1` for serial computation.
#' @param caseMin Numeric. Minimum case-dropping proportion.
#' @param caseMax Numeric. Maximum case-dropping proportion.
#' @param caseN Integer. Number of case-dropping levels. A default value of 10 yields 10 levels evenly spaced from 0.05 to 0.75
#'   before rounding retained sample sizes.
#' @param manipulation_I Positive integer. Applied manipulation intensity used to compute the KL values. The default is 1; for fixed positive manipulation intensities, changing this value does not change Pearson-based CS because the KL values are scaled by a common positive constant within each resample.
#' @param type Optional construct-membership vector passed to `GGM_NIRA()`.
#' @param result_type Character. One of `"node_joint"`, `"cross_marginal"`, or
#'   `"construct_joint"`.
#' @param source_construct Optional source construct filter used by
#'   `GGMNIRA_result()` when `result_type = "cross_marginal"`.
#' @param target_construct Optional target construct filter used by
#'   `GGMNIRA_result()` when `result_type = "cross_marginal"`.
#' @details Cross-marginal stability is evaluated for cross-construct marginal KL results only. Within-construct and all-relation modes are intentionally not exposed in this wrapper.
#' @param gamma Numeric EBIC tuning parameter passed to `bootnet::estimateNetwork()`.
#' @param use_cor_auto Logical. If `TRUE`, `corMethod = "cor_auto"` is used;
#'   otherwise `corMethod = "cor"` is used.
#' @param max_attempts Integer or `Inf`. Maximum total bootstrap attempts allowed
#'   to obtain `nBoots` successful samples. If reached before `nBoots` successes,
#'   the function stops without returning a partial result.
#' @param seed Optional integer random seed. When supplied, it controls the main-process RNG and the parallel worker RNG streams; when NULL, results are stochastic.
#' @param verbose Logical. If `TRUE`, prints progress messages.
#'
#' @returns An object of class `KL_boot_result`.
#'
#' @export
bootnet_KL <- function(data,
                       nBoots = 2500,
                       nCores = max(2L, parallel::detectCores(logical = FALSE) - 1L, na.rm = TRUE),
                       caseMin = 0.05,
                       caseMax = 0.75,
                       caseN = 10,
                       manipulation_I = 1,
                       type = NULL,
                       result_type = c("node_joint", "cross_marginal", "construct_joint"),
                       source_construct = NULL,
                       target_construct = NULL,
                       gamma = 0.5,
                       use_cor_auto = TRUE,
                       max_attempts = nBoots * 50L,
                       seed = NULL,
                       verbose = FALSE) {
  result_type <- match.arg(result_type)

  if (!is.data.frame(data)) data <- as.data.frame(data)
  Np <- nrow(data)
  p <- ncol(data)

  is_whole_number <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && abs(x - round(x)) < sqrt(.Machine$double.eps)
  }

  if (Np < 5) stop("The sample size is too small; at least 5 rows are required.")
  if (p < 2) stop("At least 2 nodes or columns are required.")
  if (!is_whole_number(nBoots) || nBoots < 1) stop("nBoots must be a positive integer.")
  if (!is_whole_number(nCores) || nCores < 1) stop("nCores must be a positive integer.")
  nBoots <- as.integer(round(nBoots))
  nCores <- as.integer(round(nCores))
  if (!is.numeric(max_attempts) || length(max_attempts) != 1L ||
      (!is.infinite(max_attempts) && (!is_whole_number(max_attempts) || max_attempts < nBoots))) {
    stop("max_attempts must be Inf or a single integer value not smaller than nBoots.")
  }
  if (is.finite(max_attempts)) max_attempts <- as.integer(round(max_attempts))
  if (!is.null(seed) && !is_whole_number(seed)) {
    stop("seed must be NULL or a single finite integer value.")
  }
  if (!requireNamespace("bootnet", quietly = TRUE)) {
    stop("Package 'bootnet' is required. Install it before running bootnet_KL().")
  }
  if (nCores > 1L && !requireNamespace("snow", quietly = TRUE)) {
    stop("Package 'snow' is required for parallel mode. Install it before running bootnet_KL().")
  }
  if (nCores > 1L && !requireNamespace("pbapply", quietly = TRUE)) {
    stop("Package 'pbapply' is required for parallel mode. Install it with install.packages('pbapply').")
  }
  if (!is.null(seed)) set.seed(as.integer(seed))
  if (!is_whole_number(manipulation_I) || manipulation_I <= 0) {
    stop("manipulation_I must be a single positive integer value; it is the applied integer manipulation intensity.")
  }
  manipulation_I <- as.integer(round(manipulation_I))
  if (caseMin <= 0 || caseMax >= 1 || caseMin >= caseMax) {
    stop("The case-dropping range must satisfy 0 < caseMin < caseMax < 1.")
  }
  if (caseN < 2) stop("caseN must be at least 2.")
  if (caseN > nBoots) {
    warning("caseN > nBoots; some case-dropping levels may receive no samples. Consider increasing nBoots.")
  }
  if (!is.null(type) && length(type) != p) {
    stop("type must be NULL or have length equal to the number of columns in data.")
  }
  if (result_type %in% c("cross_marginal", "construct_joint") && is.null(type)) {
    stop("type must be supplied for cross_marginal and construct_joint result types.")
  }
  if (!exists("GGM_NIRA", mode = "function", inherits = TRUE)) {
    stop("GGM_NIRA() was not found. Source or load the current GGMNIRA code before running bootnet_KL().")
  }
  if (!exists("GGMNIRA_result", mode = "function", inherits = TRUE)) {
    stop("GGMNIRA_result() was not found. Source or load the current GGMNIRA code before running bootnet_KL().")
  }

  GGM_NIRA <- get("GGM_NIRA", mode = "function", inherits = TRUE)
  GGMNIRA_result <- get("GGMNIRA_result", mode = "function", inherits = TRUE)

  id_separator <- "\u001F"

  .KLCS_standardize_result <- function(tab, result_type) {
    if (!is.data.frame(tab)) tab <- as.data.frame(tab)

    if (result_type == "node_joint") {
      if (!all(c("manipulated_node", "KL") %in% names(tab))) return(NULL)
      out <- data.frame(
        id = as.character(tab$manipulated_node),
        value = as.numeric(tab$KL),
        stringsAsFactors = FALSE
      )
    } else if (result_type == "cross_marginal") {
      if (!all(c("source_construct", "target_construct", "manipulated_node", "KL") %in% names(tab))) return(NULL)
      out <- data.frame(
        id = paste(tab$source_construct, tab$target_construct, tab$manipulated_node, sep = id_separator),
        value = as.numeric(tab$KL),
        source_construct = as.character(tab$source_construct),
        target_construct = as.character(tab$target_construct),
        manipulated_node = as.character(tab$manipulated_node),
        stringsAsFactors = FALSE
      )
    } else if (result_type == "construct_joint") {
      if (!all(c("manipulated_construct", "KL") %in% names(tab))) return(NULL)
      out <- data.frame(
        id = as.character(tab$manipulated_construct),
        value = as.numeric(tab$KL),
        n_manipulated_nodes = if ("n_manipulated_nodes" %in% names(tab)) tab$n_manipulated_nodes else NA_integer_,
        stringsAsFactors = FALSE
      )
    } else {
      stop("Unknown result type.")
    }

    out <- out[!duplicated(out$id), , drop = FALSE]
    rownames(out) <- NULL
    out
  }

  estimate_KL_from_data <- function(input_data) {
    if (!is.data.frame(input_data)) input_data <- as.data.frame(input_data)
    if (nrow(input_data) < 2) return(NULL)

    cor_method <- if (isTRUE(use_cor_auto)) "cor_auto" else "cor"

    net <- tryCatch({
      net_tmp <- NULL
      invisible(utils::capture.output(
        invisible(utils::capture.output(
          net_tmp <- suppressWarnings(suppressMessages(
            bootnet::estimateNetwork(
              input_data,
              default = "EBICglasso",
              corMethod = cor_method,
              tuning = gamma,
              verbose = FALSE
            )
          )),
          type = "message"
        )),
        type = "output"
      ))
      net_tmp
    }, error = function(e) NULL)

    if (is.null(net)) return(NULL)

    fit <- tryCatch(
      suppressMessages(
        GGM_NIRA(
          net = net,
          type = type,
          result_type = result_type,
          manipulation_I = manipulation_I,
          verbose = FALSE
        )
      ),
      error = function(e) NULL
    )

    if (is.null(fit)) return(NULL)

    tab <- tryCatch(
      {
        if (identical(result_type, "cross_marginal")) {
          GGMNIRA_result(
            fit,
            result_type = result_type,
            source_construct = source_construct,
            target_construct = target_construct,
            sort = FALSE
          )
        } else {
          GGMNIRA_result(
            fit,
            result_type = result_type,
            sort = FALSE
          )
        }
      },
      error = function(e) NULL
    )

    if (is.null(tab)) return(NULL)
    std <- .KLCS_standardize_result(tab, result_type)
    if (is.null(std) || nrow(std) < 1L) return(NULL)
    if (any(!is.finite(std$value))) return(NULL)

    std
  }

  if (isTRUE(verbose)) message("Estimating GGMNIRA KL values in the original sample...")

  original_result <- estimate_KL_from_data(data)

  if (is.null(original_result)) stop("GGMNIRA KL estimation failed in the original sample. Please check the data and result settings.")

  if (result_type %in% c("node_joint", "cross_marginal") && nrow(original_result) < 2L) {
    stop("At least two result entries are required for Pearson-correlation-based stability.")
  }
  if (result_type == "construct_joint" && nrow(original_result) < 2L) {
    stop("At least two constructs are required for Pearson-correlation-based stability.")
  }

  if (isTRUE(verbose)) {
    message(sprintf(
      "Done. Number of result entries: %d; KL range: [%.4f, %.4f]",
      nrow(original_result),
      min(original_result$value, na.rm = TRUE),
      max(original_result$value, na.rm = TRUE)
    ))
  }

  drop_seq <- seq(caseMin, caseMax, length.out = caseN)
  subCases_raw <- round((1 - drop_seq) * Np)
  subCases <- unique(subCases_raw)
  subCases <- subCases[subCases >= 2]
  subCases <- sort(subCases, decreasing = TRUE)

  if (length(subCases) < caseN) {
    warning(sprintf(
      "After rounding, duplicate retained-sample sizes were detected; the number of case-dropping levels was reduced from %d to %d.",
      caseN, length(subCases)
    ))
  }

  drop_props <- round(1 - subCases / Np, 10)

  if (isTRUE(verbose)) {
    message(sprintf("\nCase-dropping levels (%d total):", length(subCases)))
    message(sprintf("  %-8s %-10s %-12s", "Level", "Retained", "Dropped"))
    for (k in seq_along(subCases)) {
      message(sprintf("  %-8d %-10d %.1f%%", k, subCases[k], 100 * drop_props[k]))
    }
  }

  single_boot <- function(b) {
    level_id <- sample(seq_along(subCases), size = 1)
    nPerson <- subCases[level_id]
    this_prop <- drop_props[level_id]

    idx <- sort(sample(seq_len(Np), size = nPerson, replace = FALSE))
    boot_data <- data[idx, , drop = FALSE]
    err_msg <- NULL

    boot_values <- tryCatch(
      estimate_KL_from_data(boot_data),
      error = function(e) {
        err_msg <<- conditionMessage(e)
        NULL
      }
    )

    list(
      boot_id = b,
      level_id = level_id,
      nPerson = nPerson,
      prop = this_prop,
      success = !is.null(boot_values),
      result_values = boot_values,
      error_msg = err_msg
    )
  }

  boot_records <- vector("list", nBoots)
  n_success <- 0L
  n_failed <- 0L
  n_attempts_total <- 0L
  attempt_counts <- integer(length(subCases))
  success_counts <- integer(length(subCases))
  failure_counts <- integer(length(subCases))
  parallel_seed <- NA_integer_

  if (nCores == 1) {
    if (isTRUE(verbose)) {
      message(sprintf("\nRunning case-dropping bootstrap serially; target successful samples: %d", nBoots))
    }

    fail_examples <- character(0)

    while (n_success < nBoots && n_attempts_total < max_attempts) {
      n_attempts_total <- n_attempts_total + 1L
      rec <- single_boot(n_attempts_total)
      attempt_counts[rec$level_id] <- attempt_counts[rec$level_id] + 1L

      if (isTRUE(rec$success)) {
        n_success <- n_success + 1L
        success_counts[rec$level_id] <- success_counts[rec$level_id] + 1L
        rec$boot_id <- n_success
        boot_records[[n_success]] <- rec
      } else {
        n_failed <- n_failed + 1L
        failure_counts[rec$level_id] <- failure_counts[rec$level_id] + 1L
        if (!is.null(rec$error_msg) && nzchar(rec$error_msg)) {
          fail_examples <- unique(c(fail_examples, rec$error_msg))
        }
      }

      if (isTRUE(verbose) && (n_attempts_total %% 200 == 0 || n_success == nBoots)) {
        message(sprintf(
          "  Progress: %d / %d successful, %d failed, %d total attempts",
          n_success, nBoots, n_failed, n_attempts_total
        ))
      }
    }

    if (n_success < nBoots) {
      msg <- sprintf(
        "Reached max_attempts = %s before obtaining nBoots = %d successful samples; only %d successful samples were obtained. Increase max_attempts or inspect failure causes.",
        as.character(max_attempts), nBoots, n_success
      )
      if (length(fail_examples) > 0L) msg <- paste0(msg, " Example failure message: ", fail_examples[1L])
      stop(msg)
    }
  } else {
    if (isTRUE(verbose)) {
      message(sprintf(
        "\nRunning case-dropping bootstrap in parallel; target successful samples: %d, workers: %d",
        nBoots, nCores
      ))
    }

    if (Sys.getenv("RSTUDIO") == "1" &&
        !nzchar(Sys.getenv("RSTUDIO_TERM")) &&
        Sys.info()["sysname"] == "Darwin" &&
        gsub("\\..*", "", getRversion()) == "4") {
      snow::setDefaultClusterOptions(setup_strategy = "sequential")
    }

    nClust <- as.integer(nCores)
    cl <- snow::makeSOCKcluster(nClust)
    on.exit(snow::stopCluster(cl), add = TRUE)

    snow::clusterEvalQ(cl, {
      if (!requireNamespace("bootnet", quietly = TRUE)) {
        stop("Package 'bootnet' is required on worker nodes.")
      }
      NULL
    })

    snow::clusterExport(cl, c("GGM_NIRA", "GGMNIRA_result"), envir = environment())

    helper_envs <- list(environment(GGM_NIRA), environment(GGMNIRA_result))
    for (helper_env in helper_envs) {
      if (!is.null(helper_env)) {
        helper_names <- ls(envir = helper_env, pattern = "^\\.GGMNIRA_", all.names = TRUE)
        helper_names <- helper_names[
          vapply(helper_names, exists, logical(1), envir = helper_env, inherits = FALSE)
        ]
        if (length(helper_names) > 0L) {
          snow::clusterExport(cl, helper_names, envir = helper_env)
        }
      }
    }

    snow::clusterExport(
      cl,
      c(
        "data", "subCases", "drop_props", "Np", "manipulation_I",
        "type", "result_type", "source_construct", "target_construct",
        "gamma", "use_cor_auto", ".KLCS_standardize_result", "estimate_KL_from_data"
      ),
      envir = environment()
    )

    worker_ready <- unlist(
      snow::clusterEvalQ(cl, {
        exists("estimate_KL_from_data", inherits = TRUE) &&
          exists("GGM_NIRA", inherits = TRUE) &&
          exists("GGMNIRA_result", inherits = TRUE) &&
          ("bootnet" %in% loadedNamespaces())
      })
    )

    if (!all(worker_ready)) {
      stop("Parallel worker initialization failed: at least one worker could not access estimate_KL_from_data(), GGM_NIRA(), GGMNIRA_result(), or bootnet.")
    }

    worker_helpers <- snow::clusterEvalQ(cl, {
      ls(envir = .GlobalEnv, pattern = "^\\.GGMNIRA_", all.names = TRUE)
    })
    if (isTRUE(verbose)) {
      n_worker_helpers <- vapply(worker_helpers, length, integer(1))
      message(sprintf(
        "  Exported GGMNIRA helper functions per worker: %s",
        paste(n_worker_helpers, collapse = ", ")
      ))
    }

    parallel_seed <- if (is.null(seed)) sample.int(.Machine$integer.max, 1) else as.integer(seed)
    parallel::clusterSetRNGStream(cl, iseed = parallel_seed)

    snow::clusterEvalQ(cl, {
      worker_single_boot <- function(b) {
        level_id <- sample(seq_along(subCases), size = 1)
        nPerson <- subCases[level_id]
        this_prop <- drop_props[level_id]

        idx <- sort(sample(seq_len(Np), size = nPerson, replace = FALSE))
        boot_data <- data[idx, , drop = FALSE]
        err_msg <- NULL

        boot_values <- tryCatch(
          estimate_KL_from_data(boot_data),
          error = function(e) {
            err_msg <<- conditionMessage(e)
            NULL
          }
        )

        list(
          boot_id = b,
          level_id = level_id,
          nPerson = nPerson,
          prop = this_prop,
          success = !is.null(boot_values),
          result_values = boot_values,
          error_msg = err_msg
        )
      }
      NULL
    })

    fail_examples <- character(0)

    while (n_success < nBoots && n_attempts_total < max_attempts) {
      n_remaining_attempts <- max_attempts - n_attempts_total
      n_to_run <- min(nBoots - n_success, n_remaining_attempts)
      attempt_ids <- seq.int(n_attempts_total + 1L, n_attempts_total + n_to_run)

      batch_records <- pbapply::pblapply(
        attempt_ids,
        FUN = function(b) worker_single_boot(b),
        cl = cl
      )

      n_attempts_total <- n_attempts_total + length(batch_records)
      is_success <- vapply(batch_records, function(r) isTRUE(r$success), logical(1))
      level_ids <- vapply(batch_records, function(r) as.integer(r$level_id), integer(1))
      valid_level <- !is.na(level_ids) & level_ids >= 1L & level_ids <= length(subCases)
      if (any(valid_level)) {
        attempt_counts <- attempt_counts + tabulate(level_ids[valid_level], nbins = length(subCases))
        success_counts <- success_counts + tabulate(level_ids[valid_level & is_success], nbins = length(subCases))
        failure_counts <- failure_counts + tabulate(level_ids[valid_level & !is_success], nbins = length(subCases))
      }

      if (any(is_success)) {
        for (rec in batch_records[is_success]) {
          n_success <- n_success + 1L
          rec$boot_id <- n_success
          boot_records[[n_success]] <- rec
        }
      }

      n_failed <- n_failed + sum(!is_success)

      fail_examples <- unique(c(
        fail_examples,
        vapply(
          batch_records[!is_success],
          function(r) {
            if (is.null(r$error_msg) || !nzchar(r$error_msg)) {
              "estimate_KL_from_data() returned NULL; estimateNetwork(), GGM_NIRA(), or GGMNIRA_result() failed internally."
            } else {
              r$error_msg
            }
          },
          character(1)
        )
      ))
      fail_examples <- fail_examples[nzchar(fail_examples)]

      if (isTRUE(verbose)) {
        message(sprintf(
          "  Progress: %d / %d successful, %d failed, %d total attempts",
          n_success, nBoots, n_failed, n_attempts_total
        ))
      }

    }

    if (n_success < nBoots) {
      msg <- sprintf(
        "Reached max_attempts = %s before obtaining nBoots = %d successful samples; only %d successful samples were obtained. Increase max_attempts or inspect failure causes.",
        as.character(max_attempts), nBoots, n_success
      )
      if (length(fail_examples) > 0L) msg <- paste0(msg, " Example failure message: ", fail_examples[1L])
      stop(msg)
    }

    if (isTRUE(verbose) && n_failed > 0L && length(fail_examples) > 0L) {
      message("  Example failure messages, up to 3:")
      for (msg in head(fail_examples, 3L)) {
        message("    - ", msg)
      }
    }
  }

  failure_rate <- if (n_attempts_total == 0L) 0 else n_failed / n_attempts_total

  if (isTRUE(verbose)) {
    message(sprintf(
      "\nDone. Successful samples: %d; failed attempts: %d; total attempts: %d; failure rate: %.1f%%.",
      n_success, n_failed, n_attempts_total, 100 * failure_rate
    ))
    if (failure_rate > 0.1) {
      warning(sprintf("The failure rate is %.1f%%, which exceeds 10%%. Interpret the results with caution.", 100 * failure_rate))
    }
  }

  attempt_table <- data.frame(
    level_id = seq_along(subCases),
    nPerson = subCases,
    prop = drop_props,
    n_attempts = attempt_counts,
    n_success = success_counts,
    n_failed = failure_counts,
    stringsAsFactors = FALSE
  )

  result_object <- list(
    original_result = original_result,
    original_KL = original_result,
    boot_records = boot_records,
    attempt_table = attempt_table,
    subCases = subCases,
    drop_props = drop_props,
    Np = Np,
    p = p,
    nBoots = nBoots,
    nCores = nCores,
    n_success = n_success,
    n_failed = n_failed,
    n_attempts_total = n_attempts_total,
    caseMin = caseMin,
    caseMax = caseMax,
    caseN = caseN,
    manipulation_I = manipulation_I,
    max_attempts = max_attempts,
    seed = seed,
    parallel_seed = parallel_seed,
    type = type,
    result_type = result_type,
    source_construct = source_construct,
    target_construct = target_construct,
    relation = "cross",
    gamma = gamma,
    use_cor_auto = use_cor_auto
  )

  class(result_object) <- "KL_boot_result"
  result_object
}

#' Compute the Stability Coefficient for KL Divergence
#'
#' Computes the Pearson-correlation-based CS coefficient for KL Divergence
#' Results across all result types.
#'
#' @param boot_result A `KL_boot_result` object returned by `bootnet_KL()`.
#' @param cor_threshold Numeric. Correlation threshold for Pearson-based CS.
#' @param p_threshold Numeric. Probability/proportion threshold. Defaults to .95.
#' @param verbose Logical. If `TRUE`, prints the final stability coefficient.
#'
#' @returns Invisibly returns a list containing the coefficient, probability
#'   table, bootstrap stability values, and thresholds used.
#'
#' @export
corStability_KL <- function(boot_result,
                            cor_threshold = 0.7,
                            p_threshold = 0.95,
                            verbose = TRUE) {
  original_result <- if (!is.null(boot_result$original_result)) boot_result$original_result else boot_result$original_KL
  boot_records <- boot_result$boot_records
  drop_props <- boot_result$drop_props
  subCases <- boot_result$subCases
  result_type <- boot_result$result_type

  if (is.null(original_result) || !all(c("id", "value") %in% names(original_result))) {
    stop("boot_result does not contain a standardized original_result table with id and value columns.")
  }

  item_names <- original_result$id
  original_vec <- original_result$value

  if (length(item_names) < 2) stop("Too few result entries to compute stability.")

  stab_list <- lapply(boot_records, function(rec) {
    values <- rec$result_values

    if (!isTRUE(rec$success) || is.null(values)) {
      stab_val <- NA_real_
    } else {
      idx <- match(item_names, values$id)
      if (any(is.na(idx))) {
        stab_val <- NA_real_
      } else {
        boot_vec <- values$value[idx]
        ok <- is.finite(boot_vec) & is.finite(original_vec)
        x <- boot_vec[ok]
        y <- original_vec[ok]

        if (length(x) < 2) {
          stab_val <- NA_real_
        } else if (sd(x) == 0 || sd(y) == 0) {
          stab_val <- 0
        } else {
          stab_val <- suppressWarnings(cor(x, y, method = "pearson"))
        }
      }
    }

    data.frame(
      boot_id = rec$boot_id,
      level_id = rec$level_id,
      nPerson = rec$nPerson,
      prop = rec$prop,
      success = isTRUE(rec$success),
      stability = stab_val,
      stringsAsFactors = FALSE
    )
  })

  stab_df <- do.call(rbind, stab_list)
  attempt_table <- boot_result$attempt_table

  P_list <- lapply(seq_along(subCases), function(k) {
    rows <- stab_df[stab_df$level_id == k, , drop = FALSE]

    evaluable <- rows[rows$success & is.finite(rows$stability), , drop = FALSE]
    n_evaluable <- nrow(evaluable)

    if (!is.null(attempt_table) && all(c("level_id", "n_attempts", "n_success", "n_failed") %in% names(attempt_table))) {
      attempt_row <- attempt_table[attempt_table$level_id == k, , drop = FALSE]
      n_attempts <- if (nrow(attempt_row) == 1L) attempt_row$n_attempts else NA_integer_
      n_success_loc <- if (nrow(attempt_row) == 1L) attempt_row$n_success else nrow(rows)
      n_failed_loc <- if (nrow(attempt_row) == 1L) attempt_row$n_failed else NA_integer_
    } else {
      n_attempts <- NA_integer_
      n_success_loc <- nrow(rows)
      n_failed_loc <- NA_integer_
    }

    P <- if (n_evaluable == 0L) NA_real_ else mean(evaluable$stability >= cor_threshold)

    data.frame(
      level_id = k,
      nPerson = subCases[k],
      prop = drop_props[k],
      n_attempts = n_attempts,
      n_success = n_success_loc,
      n_failed = n_failed_loc,
      n_evaluable = n_evaluable,
      P = P,
      stringsAsFactors = FALSE
    )
  })

  P_table <- do.call(rbind, P_list)
  P_table <- P_table[order(P_table$prop), ]
  rownames(P_table) <- NULL

  qualifying <- P_table$prop[!is.na(P_table$P) & P_table$P >= p_threshold]
  CS <- if (length(qualifying) == 0) 0 else max(qualifying)

  if (isTRUE(verbose)) {
    cat(sprintf("CS coefficient = %.3f\n", CS))
  }

  out <- list(
    CS = CS,
    P_table = P_table,
    stab_df = stab_df,
    stability_method = "pearson",
    result_type = result_type,
    cor_threshold = cor_threshold,
    p_threshold = p_threshold
  )

  invisible(out)
}

#' Plot Case-Dropping Stability for KL Divergence
#'
#' @param CS_result A result object returned by `corStability_KL()`.
#' @param boot_result A `KL_boot_result` object returned by `bootnet_KL()`.
#' @param indicator_name Character. Legend label for the plotted indicator.
#' @param CIstyle Character. Either `"quantiles"` or `"SE"`.
#' @param areaAlpha Numeric. Transparency of the confidence ribbon.
#' @param samplelwd Numeric. Line width of the stability curve.
#' @param show_threshold Logical. If TRUE, adds a dashed horizontal line at the
#'   correlation threshold used to evaluate stability. Defaults to FALSE.
#'
#' @returns A `ggplot` object.
#'
#' @importFrom rlang .data
#' @export
plot_KL <- function(CS_result,
                    boot_result,
                    indicator_name = NULL,
                    CIstyle = c("quantiles", "SE"),
                    areaAlpha = 0.1,
                    samplelwd = 1,
                    show_threshold = FALSE) {
  CIstyle <- match.arg(CIstyle)

  stab_df <- CS_result$stab_df
  subCases <- boot_result$subCases
  drop_props <- boot_result$drop_props
  Np <- boot_result$Np

  if (is.null(indicator_name)) {
    indicator_name <- "KL"
  }

  naTo0 <- function(x) if (is.na(x) || is.nan(x)) 0 else x

  Sum_list <- lapply(seq_along(subCases), function(k) {
    vals <- stab_df$stability[
      stab_df$level_id == k & is.finite(stab_df$stability)
    ]

    if (length(vals) == 0) {
      return(data.frame(
        nPerson = subCases[k],
        prop = drop_props[k],
        mean = NA_real_,
        sd = NA_real_,
        q2.5 = NA_real_,
        q97.5 = NA_real_,
        CIlower = NA_real_,
        CIupper = NA_real_,
        type = indicator_name,
        stringsAsFactors = FALSE
      ))
    }

    m <- mean(vals, na.rm = TRUE)
    s <- sd(vals, na.rm = TRUE)
    q25 <- naTo0(quantile(vals, 0.025, na.rm = TRUE, type = 6, names = FALSE))
    q975 <- naTo0(quantile(vals, 0.975, na.rm = TRUE, type = 6, names = FALSE))

    data.frame(
      nPerson = subCases[k],
      prop = drop_props[k],
      mean = m,
      sd = s,
      q2.5 = q25,
      q97.5 = q975,
      CIlower = m - 2 * s,
      CIupper = m + 2 * s,
      type = indicator_name,
      stringsAsFactors = FALSE
    )
  })

  Sum <- do.call(rbind, Sum_list)
  Sum <- Sum[order(Sum$nPerson, decreasing = TRUE), ]
  Sum <- Sum[!is.na(Sum$mean), ]

  if (CIstyle == "quantiles") {
    minArea <- "q2.5"
    maxArea <- "q97.5"
  } else {
    minArea <- "CIlower"
    maxArea <- "CIupper"
  }

  g <- ggplot2::ggplot(
    Sum,
    ggplot2::aes(
      x = .data[["nPerson"]],
      y = .data[["mean"]],
      group = .data[["type"]],
      colour = .data[["type"]],
      ymin = .data[[minArea]],
      ymax = .data[[maxArea]],
      fill = .data[["type"]]
    )
  )

  g <- g + ggplot2::geom_ribbon(colour = NA, alpha = areaAlpha)

  g <- g +
    ggplot2::geom_line(lwd = samplelwd) +
    ggplot2::geom_point() +
    ggplot2::theme_bw() +
    ggplot2::xlab("Sampled cases") +
    ggplot2::ylab("Average correlation with original sample") +
    ggplot2::scale_x_reverse(
      breaks = seq(0.9, 0.1, by = -0.1) * Np,
      labels = paste0(seq(90, 10, by = -10), "%"),
      limits = rev(range(Sum$nPerson))
    ) +
    ggplot2::scale_colour_discrete("") +
    ggplot2::scale_fill_discrete("") +
    ggplot2::theme(legend.position = "top") +
    ggplot2::ylim(-1, 1)

  if (isTRUE(show_threshold)) {
    g <- g + ggplot2::geom_hline(yintercept = CS_result$cor_threshold, linetype = "dashed")
  }

  return(g)
}
