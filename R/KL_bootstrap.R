#' Standardize compact GGMNIRA KL result tables
#'
#' @noRd
.KLBT_standardize_result <- function(tab,
                                     result_type = c("node_joint", "cross_marginal", "construct_joint"),
                                     source_construct = NULL,
                                     target_construct = NULL,
                                     id_separator = "\u001F") {
  result_type <- match.arg(result_type)
  if (!is.data.frame(tab)) tab <- as.data.frame(tab)

  if (result_type == "node_joint") {
    id_col <- if ("manipulated_node" %in% names(tab)) {
      "manipulated_node"
    } else if ("node" %in% names(tab)) {
      "node"
    } else {
      NULL
    }

    value_col <- if ("KL" %in% names(tab)) {
      "KL"
    } else if ("KL_full_network" %in% names(tab)) {
      "KL_full_network"
    } else {
      NULL
    }

    if (is.null(id_col) || is.null(value_col)) return(NULL)

    out <- data.frame(
      id = as.character(tab[[id_col]]),
      label = as.character(tab[[id_col]]),
      value = as.numeric(tab[[value_col]]),
      stringsAsFactors = FALSE
    )
  } else if (result_type == "cross_marginal") {
    needed <- c("source_construct", "target_construct", "manipulated_node")
    if (!all(needed %in% names(tab))) return(NULL)

    value_col <- if ("KL" %in% names(tab)) {
      "KL"
    } else if ("KL_target_marginal" %in% names(tab)) {
      "KL_target_marginal"
    } else {
      NULL
    }
    if (is.null(value_col)) return(NULL)

    if (!is.null(source_construct)) {
      tab <- tab[tab$source_construct == source_construct, , drop = FALSE]
    }
    if (!is.null(target_construct)) {
      tab <- tab[tab$target_construct == target_construct, , drop = FALSE]
    }
    if (nrow(tab) < 1L) return(NULL)

    use_node_only_id <- !is.null(source_construct) && !is.null(target_construct)
    id <- if (use_node_only_id) {
      as.character(tab$manipulated_node)
    } else {
      paste(tab$source_construct, tab$target_construct, tab$manipulated_node, sep = id_separator)
    }
    label <- if (use_node_only_id) {
      as.character(tab$manipulated_node)
    } else {
      paste0(tab$source_construct, "->", tab$target_construct, ": ", tab$manipulated_node)
    }

    out <- data.frame(
      id = id,
      label = label,
      value = as.numeric(tab[[value_col]]),
      source_construct = as.character(tab$source_construct),
      target_construct = as.character(tab$target_construct),
      manipulated_node = as.character(tab$manipulated_node),
      stringsAsFactors = FALSE
    )
  } else if (result_type == "construct_joint") {
    if (!"manipulated_construct" %in% names(tab)) return(NULL)

    value_col <- if ("KL" %in% names(tab)) {
      "KL"
    } else if ("KL_joint_network" %in% names(tab)) {
      "KL_joint_network"
    } else {
      NULL
    }
    if (is.null(value_col)) return(NULL)

    out <- data.frame(
      id = as.character(tab$manipulated_construct),
      label = as.character(tab$manipulated_construct),
      value = as.numeric(tab[[value_col]]),
      manipulated_construct = as.character(tab$manipulated_construct),
      stringsAsFactors = FALSE
    )
    if ("n_manipulated_nodes" %in% names(tab)) {
      out$n_manipulated_nodes <- tab$n_manipulated_nodes
    }
  } else {
    stop("Unknown result type.")
  }

  if (anyDuplicated(out$id)) return(NULL)
  out <- out[is.finite(out$value), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Run GGM_NIRA with optional multi-construct arguments
#'
#' @noRd
.KLBT_run_GGM_NIRA <- function(net,
                               type = NULL,
                               result_type = c("node_joint", "cross_marginal", "construct_joint"),
                               manipulation_I = 1) {
  result_type <- match.arg(result_type)
  GGM_NIRA <- get("GGM_NIRA", mode = "function", inherits = TRUE)
  args <- list(net = net, manipulation_I = manipulation_I, verbose = FALSE)
  fml <- names(formals(GGM_NIRA))
  if (result_type != "node_joint" && !is.null(type) && ("type" %in% fml || "..." %in% fml)) {
    args$type <- type
  }
  if ("result_type" %in% fml || "..." %in% fml) {
    args$result_type <- result_type
  }
  do.call(GGM_NIRA, args)
}

#' Extract a compact KL result table from GGM_NIRA output
#'
#' @noRd
.KLBT_extract_result_table <- function(fit,
                                       result_type = c("node_joint", "cross_marginal", "construct_joint"),
                                       source_construct = NULL,
                                       target_construct = NULL) {
  result_type <- match.arg(result_type)

  if (exists("GGMNIRA_result", mode = "function", inherits = TRUE)) {
    GGMNIRA_result <- get("GGMNIRA_result", mode = "function", inherits = TRUE)
    args <- list(fit)
    fml <- names(formals(GGMNIRA_result))
    if ("result_type" %in% fml || "..." %in% fml) {
      args$result_type <- result_type
    }
    if (result_type == "cross_marginal") {
      if (!is.null(source_construct) && ("source_construct" %in% fml || "..." %in% fml)) {
        args$source_construct <- source_construct
      }
      if (!is.null(target_construct) && ("target_construct" %in% fml || "..." %in% fml)) {
        args$target_construct <- target_construct
      }
    }
    if ("sort" %in% fml || "..." %in% fml) args$sort <- FALSE
    return(do.call(GGMNIRA_result, args))
  }

  if (result_type == "node_joint") return(as.data.frame(fit))
  stop("GGMNIRA_result() must be available for cross_marginal and construct_joint result types.")
}

#' Estimate compact KL scores from one dataset or one network
#'
#' @noRd
.KLBT_estimate_from_net <- function(net,
                                    type = NULL,
                                    result_type = c("node_joint", "cross_marginal", "construct_joint"),
                                    source_construct = NULL,
                                    target_construct = NULL,
                                    manipulation_I = 1,
                                    id_separator = "\u001F") {
  result_type <- match.arg(result_type)

  fit <- .KLBT_run_GGM_NIRA(
    net = net,
    type = type,
    result_type = result_type,
    manipulation_I = manipulation_I
  )

  tab <- .KLBT_extract_result_table(
    fit = fit,
    result_type = result_type,
    source_construct = source_construct,
    target_construct = target_construct
  )

  .KLBT_standardize_result(
    tab = tab,
    result_type = result_type,
    source_construct = source_construct,
    target_construct = target_construct,
    id_separator = id_separator
  )
}

#' Nonparametric Bootstrap for KL Divergence Difference Testing
#'
#' Performs a nonparametric bootstrap for Kullback--Leibler (KL) divergence
#' values. The function supports three result types:
#' Node-level joint KL, Cross-construct marginal KL, and Construct-level
#' joint KL.
#'
#' @param data A data frame or matrix. Rows are observations and columns are
#'   nodes. Column names are used as node names.
#' @param net The network object estimated from the original sample, typically
#'   from `bootnet::estimateNetwork()` with `default = "EBICglasso"`.
#' @param type Optional construct/type vector required by the current multi-
#'   construct `GGM_NIRA()` when `result_type = "cross_marginal"` or
#'   `result_type = "construct_joint"`.
#' @param result_type Character. One of `"node_joint"`, `"cross_marginal"`, or
#'   `"construct_joint"`.
#' @param source_construct Optional source construct filter for
#'   `result_type = "cross_marginal"`.
#' @param target_construct Optional target construct filter for
#'   `result_type = "cross_marginal"`.
#' @param nBoots Integer. Number of successful bootstrap samples to obtain.
#' @param gamma Numeric. EBIC tuning parameter passed to `qgraph::EBICglasso()`.
#' @param nlambda Integer. Number of lambda values used by `qgraph::EBICglasso()`.
#' @param lambda.min.ratio Numeric. Minimum lambda ratio passed to
#'   `qgraph::EBICglasso()`.
#' @param manipulation_I Positive integer. Applied integer manipulation
#'   intensity used by `GGM_NIRA()`.
#' @param max_attempts Optional numeric. Maximum total number of bootstrap attempts.
#'   If `NULL`, defaults to `max(10 * nBoots, nBoots + 1000)`.
#' @param seed Optional integer. Random seed used before drawing bootstrap
#'   samples. If `NULL`, the current R random-number state is used.
#' @param verbose Logical. If `TRUE`, a progress bar and summary message are
#'   printed.
#'
#' @returns A list containing original-sample KL values, the bootstrap KL matrix,
#'   result-type identifiers, the number of successful bootstrap samples, failed
#'   attempts, and analysis settings.
#'
#' @examples
#' \dontrun{
#' boot_node <- bootnet_KL_nonparametric(
#'   data = RIdata,
#'   net = net,
#'   result_type = "node_joint",
#'   nBoots = 1000
#' )
#'
#' boot_target <- bootnet_KL_nonparametric(
#'   data = RIdata,
#'   net = net,
#'   type = type,
#'   result_type = "cross_marginal",
#'   source_construct = "A",
#'   target_construct = "B",
#'   nBoots = 1000
#' )
#'
#' boot_construct <- bootnet_KL_nonparametric(
#'   data = RIdata,
#'   net = net,
#'   type = type,
#'   result_type = "construct_joint",
#'   nBoots = 1000
#' )
#' }
#'
#' @export
bootnet_KL_nonparametric <- function(data,
                                     net,
                                     type = NULL,
                                     result_type = c("node_joint", "cross_marginal", "construct_joint"),
                                     source_construct = NULL,
                                     target_construct = NULL,
                                     nBoots = 1000,
                                     gamma = 0.5,
                                     nlambda = 100,
                                     lambda.min.ratio = 0.01,
                                     manipulation_I = 1,
                                     max_attempts = NULL,
                                     seed = NULL,
                                     verbose = TRUE) {
  result_type <- match.arg(result_type)

  if (missing(net) || is.null(net)) {
    stop("Please provide the estimated network object from the original sample.")
  }
  if (!exists("GGM_NIRA", mode = "function", inherits = TRUE)) {
    stop("GGM_NIRA() must be available before running bootnet_KL_nonparametric().")
  }
  if (result_type %in% c("cross_marginal", "construct_joint") && is.null(type)) {
    stop("type must be supplied for cross_marginal and construct_joint result types.")
  }
  if (result_type != "cross_marginal" && (!is.null(source_construct) || !is.null(target_construct))) {
    warning("source_construct and target_construct are only used when result_type = 'cross_marginal'.")
  }
  if (!requireNamespace("qgraph", quietly = TRUE)) {
    stop("Package 'qgraph' is required. Install it before running bootnet_KL_nonparametric().")
  }

  if (!is.data.frame(data)) data <- as.data.frame(data)
  data <- as.data.frame(lapply(data, function(x) as.numeric(as.character(x))))

  n <- nrow(data)
  p <- ncol(data)
  node_names <- colnames(data)

  if (is.null(node_names) || any(node_names == "")) {
    stop("data must contain valid column names.")
  }
  if (n < 2) stop("data must contain at least two rows.")
  if (p < 2) stop("data must contain at least two nodes.")
  if (!is.null(type) && length(type) != p) {
    stop("type must be NULL or have length equal to the number of columns in data.")
  }
  if (!is.null(type)) {
    type <- as.character(type)
    if (any(is.na(type)) || any(type == "")) {
      stop("type must not contain NA or empty construct labels.")
    }
    construct_labels <- unique(type)
    if (result_type %in% c("cross_marginal", "construct_joint") && length(construct_labels) < 2L) {
      stop(sprintf(
        "type must contain at least two distinct construct labels for result_type = '%s'.",
        result_type
      ))
    }
    if (result_type == "cross_marginal") {
      if (!is.null(source_construct) && !source_construct %in% construct_labels) {
        stop("source_construct must be one of the construct labels in type.")
      }
      if (!is.null(target_construct) && !target_construct %in% construct_labels) {
        stop("target_construct must be one of the construct labels in type.")
      }
      if (!is.null(source_construct) && !is.null(target_construct) &&
          identical(source_construct, target_construct)) {
        stop("source_construct and target_construct must be different for cross_marginal results.")
      }
    }
  }
  if (!is.numeric(nBoots) || length(nBoots) != 1 || nBoots < 1) {
    stop("nBoots must be a positive integer.")
  }
  if (!is.numeric(manipulation_I) || length(manipulation_I) != 1 || !is.finite(manipulation_I) || manipulation_I <= 0) {
    stop("manipulation_I must be a single positive finite value.")
  }
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed) ||
        abs(seed - round(seed)) >= sqrt(.Machine$double.eps) || seed < 0) {
      stop("seed must be NULL or a single non-negative integer.")
    }
    seed <- as.integer(round(seed))
  }

  nBoots <- as.integer(ceiling(nBoots))

  if (is.null(max_attempts)) {
    max_attempts <- max(10L * nBoots, nBoots + 1000L)
  } else {
    if (!is.numeric(max_attempts) || length(max_attempts) != 1 ||
        !is.finite(max_attempts) || max_attempts < nBoots) {
      stop("max_attempts must be NULL or a single finite numeric value no smaller than nBoots.")
    }
    max_attempts <- as.integer(ceiling(max_attempts))
  }

  if (abs(manipulation_I - round(manipulation_I)) >= sqrt(.Machine$double.eps)) {
    warning(sprintf(
      "manipulation_I is not an integer; using ceiling(manipulation_I) = %d.",
      as.integer(ceiling(manipulation_I))
    ))
  }
  manipulation_I <- as.integer(ceiling(manipulation_I))
  id_separator <- "\u001F"

  if (verbose) message("Estimating KL values in the original sample...")

  KL_sample <- tryCatch(
    suppressMessages(
      .KLBT_estimate_from_net(
        net = net,
        type = type,
        result_type = result_type,
        source_construct = source_construct,
        target_construct = target_construct,
        manipulation_I = manipulation_I,
        id_separator = id_separator
      )
    ),
    error = function(e) {
      stop("KL estimation failed for the original network: ", e$message)
    }
  )

  if (is.null(KL_sample) || nrow(KL_sample) < 2L) {
    stop("The original KL result must contain at least two comparable entries.")
  }

  item_ids <- KL_sample$id
  item_labels <- KL_sample$label
  names(item_labels) <- item_ids
  n_items <- length(item_ids)

  if (verbose) {
    message(sprintf(
      "Original KL range: [%.4f, %.4f]",
      min(KL_sample$value, na.rm = TRUE),
      max(KL_sample$value, na.rm = TRUE)
    ))
  }

  boot_KL_mat <- matrix(NA_real_, nrow = nBoots, ncol = n_items)
  colnames(boot_KL_mat) <- item_ids

  n_success <- 0L
  n_failed <- 0L
  n_attempts_total <- 0L

  if (verbose) {
    message(sprintf(
      "Running nonparametric bootstrap until %d successful samples are obtained...",
      nBoots
    ))
    pb <- utils::txtProgressBar(min = 0, max = nBoots, style = 3)
    on.exit({
      if (exists("pb", inherits = FALSE)) close(pb)
    }, add = TRUE)
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  while (n_success < nBoots) {
    if (n_attempts_total >= max_attempts) {
      stop(sprintf(
        "Stopped after %d attempts with only %d successful bootstrap samples. Increase max_attempts or inspect the data/model.",
        n_attempts_total, n_success
      ))
    }

    n_attempts_total <- n_attempts_total + 1L

    boot_idx <- sample(seq_len(n), size = n, replace = TRUE)
    boot_data <- data[boot_idx, , drop = FALSE]

    near_constant <- vapply(boot_data, function(x) {
      sd_val <- stats::sd(x, na.rm = TRUE)
      !is.finite(sd_val) || sd_val < sqrt(.Machine$double.eps)
    }, logical(1))
    if (any(near_constant)) {
      n_failed <- n_failed + 1L
      next
    }

    S_b <- tryCatch(
      suppressWarnings(stats::cor(boot_data, use = "pairwise.complete.obs")),
      error = function(e) NULL
    )
    if (is.null(S_b) || any(!is.finite(S_b))) {
      n_failed <- n_failed + 1L
      next
    }

    dimnames(S_b) <- list(node_names, node_names)

    fit_b <- tryCatch({
      fit_tmp <- NULL
      invisible(utils::capture.output(
        fit_tmp <- suppressWarnings(suppressMessages(
          qgraph::EBICglasso(
            S = S_b,
            n = nrow(boot_data),
            gamma = gamma,
            returnAllResults = TRUE,
            nlambda = nlambda,
            lambda.min.ratio = lambda.min.ratio,
            penalize.diagonal = FALSE,
            checkPD = TRUE,
            verbose = FALSE
          )
        )),
        type = "output"
      ))
      fit_tmp
    }, error = function(e) NULL)

    if (is.null(fit_b) || is.null(fit_b$optwi)) {
      n_failed <- n_failed + 1L
      next
    }

    Theta_b <- fit_b$optwi
    dimnames(Theta_b) <- list(node_names, node_names)

    net_b <- list(
      results = list(optwi = Theta_b),
      graph = S_b
    )

    KL_b <- tryCatch(
      suppressMessages(
        .KLBT_estimate_from_net(
          net = net_b,
          type = type,
          result_type = result_type,
          source_construct = source_construct,
          target_construct = target_construct,
          manipulation_I = manipulation_I,
          id_separator = id_separator
        )
      ),
      error = function(e) NULL
    )
    if (is.null(KL_b) || !all(c("id", "value") %in% names(KL_b))) {
      n_failed <- n_failed + 1L
      next
    }

    idx <- match(item_ids, KL_b$id)
    if (any(is.na(idx)) || any(!is.finite(KL_b$value[idx]))) {
      n_failed <- n_failed + 1L
      next
    }

    n_success <- n_success + 1L
    boot_KL_mat[n_success, ] <- KL_b$value[idx]

    if (verbose) utils::setTxtProgressBar(pb, n_success)
  }

  failure_rate <- n_failed / n_attempts_total

  if (verbose) {
    message(sprintf(
      "\nCompleted: %d successful samples, %d failed attempts, %d total attempts (failure rate %.1f%%).",
      n_success, n_failed, n_attempts_total, 100 * failure_rate
    ))
  }

  out <- list(
    sample_KL = KL_sample,
    boot_KL_mat = boot_KL_mat,
    item_ids = item_ids,
    item_labels = item_labels,
    node_names = item_ids,
    result_type = result_type,
    source_construct = source_construct,
    target_construct = target_construct,
    n_success = n_success,
    n_failed = n_failed,
    n_attempts_total = n_attempts_total,
    nBoots = nBoots,
    max_attempts = max_attempts,
    seed = seed,
    gamma = gamma,
    nlambda = nlambda,
    lambda.min.ratio = lambda.min.ratio,
    manipulation_I = manipulation_I,
    type = type
  )
  class(out) <- c("GGMNIRA_KL_bootstrap_difference", class(out))
  out
}

#' Bootstrap Difference Test for KL Divergence
#'
#' Computes percentile bootstrap confidence intervals for all pairwise
#' differences in KL divergence values. A pairwise difference is marked as
#' significant when the bootstrap confidence interval does not contain zero.
#'
#' @param boot_result Output from [bootnet_KL_nonparametric()].
#' @param alpha Numeric. Significance level used to construct percentile
#'   bootstrap confidence intervals.
#' @param verbose Logical. If `TRUE`, a short summary is printed.
#'
#' @returns A data frame containing pair identifiers, lower and upper confidence
#'   interval bounds, whether the interval contains zero, and whether the
#'   pairwise difference is significant.
#'
#' @export

differenceTest_KL <- function(boot_result,
                              alpha = 0.05,
                              verbose = TRUE) {
  boot_KL_mat <- boot_result$boot_KL_mat
  item_ids <- boot_result$item_ids
  item_labels <- boot_result$item_labels
  n_success <- boot_result$n_success

  if (is.null(boot_KL_mat) || is.null(item_ids)) {
    stop("boot_result must contain boot_KL_mat and item_ids.")
  }
  if (is.null(item_labels)) {
    item_labels <- item_ids
    names(item_labels) <- item_ids
  }
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single numeric value in the interval (0, 1).")
  }
  if (any(!is.finite(boot_KL_mat))) {
    stop("boot_result$boot_KL_mat contains non-finite values. Inspect the bootstrap result before running differenceTest_KL().")
  }

  if (verbose) {
    alpha_actual <- 2 / n_success
    message(sprintf(
      "Approximate minimum attainable alpha based on %d successful bootstrap samples: %.4f",
      n_success, alpha_actual
    ))
    if (alpha < alpha_actual) {
      warning(sprintf(
        "The requested alpha = %.3f is below the approximate attainable alpha = %.4f. Increase nBoots.",
        alpha, alpha_actual
      ))
    }
  }

  all_pairs <- expand.grid(
    id1 = item_ids,
    id2 = item_ids,
    stringsAsFactors = FALSE
  )

  results <- lapply(seq_len(nrow(all_pairs)), function(k) {
    id1 <- all_pairs$id1[k]
    id2 <- all_pairs$id2[k]

    if (id1 == id2) {
      return(data.frame(
        id1 = id1,
        id2 = id2,
        label1 = unname(item_labels[id1]),
        label2 = unname(item_labels[id2]),
        lower = 0,
        upper = 0,
        contain0 = TRUE,
        significant = FALSE,
        stringsAsFactors = FALSE
      ))
    }

    d <- boot_KL_mat[, id2] - boot_KL_mat[, id1]

    if (length(d) < ceiling(2 / alpha)) {
      return(data.frame(
        id1 = id1,
        id2 = id2,
        label1 = unname(item_labels[id1]),
        label2 = unname(item_labels[id2]),
        lower = NA_real_,
        upper = NA_real_,
        contain0 = NA,
        significant = NA,
        stringsAsFactors = FALSE
      ))
    }

    lower <- stats::quantile(d, alpha / 2, type = 6, names = FALSE)
    upper <- stats::quantile(d, 1 - alpha / 2, type = 6, names = FALSE)

    contain0 <- (lower <= 0) & (upper >= 0)
    significant <- !contain0

    data.frame(
      id1 = id1,
      id2 = id2,
      label1 = unname(item_labels[id1]),
      label2 = unname(item_labels[id2]),
      lower = lower,
      upper = upper,
      contain0 = contain0,
      significant = significant,
      stringsAsFactors = FALSE
    )
  })

  Quantiles <- do.call(rbind, results)
  rownames(Quantiles) <- NULL
  attr(Quantiles, "result_type") <- boot_result$result_type

  if (verbose) {
    n_sig <- sum(Quantiles$significant, na.rm = TRUE)
    n_off <- sum(Quantiles$id1 != Quantiles$id2)
    message(sprintf(
      "Significant pairwise differences: %d / %d (%.1f%%)",
      n_sig, n_off, 100 * n_sig / n_off
    ))
  }

  Quantiles
}

#' Plot the Bootstrap Difference Matrix for KL Divergence
#'
#' Plots an bootstrap difference matrix for KL Divergence.
#' Diagonal cells display original-sample KL values, light gray cells
#' indicate nonsignificant pairwise differences, and black cells indicate
#' significant pairwise differences.
#'
#' @param diff_result Output from [differenceTest_KL()].
#' @param sample_KL Original-sample KL values, typically
#'   `boot_result$sample_KL`.
#' @param order Character. `"sample"` orders entries by original-sample KL
#'   values; `"id"` orders entries by labels.
#' @param title Optional plot title.
#'
#' @returns A `ggplot` object.
#'
#' @export
plot_KL_difference <- function(diff_result,
                               sample_KL,
                               order = c("sample", "id"),
                               title = NULL) {
  order <- match.arg(order)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required. Install it before running plot_KL_difference().")
  }

  if (is.null(sample_KL$id) || is.null(sample_KL$value)) {
    stop("sample_KL must be the standardized table returned by bootnet_KL_nonparametric(), with columns id and value.")
  }

  DF <- data.frame(
    id1 = sample_KL$id,
    id2 = sample_KL$id,
    value = sample_KL$value,
    label = format(signif(sample_KL$value, 2), scientific = FALSE),
    axis_label = if (!is.null(sample_KL$label)) sample_KL$label else sample_KL$id,
    fill = "same",
    stringsAsFactors = FALSE
  )

  if (order == "sample") {
    levels <- DF$id1[order(DF$value, decreasing = FALSE)]
  } else {
    levels <- if (requireNamespace("gtools", quietly = TRUE)) {
      DF$id1[match(gtools::mixedsort(DF$axis_label), DF$axis_label)]
    } else {
      DF$id1[order(DF$axis_label)]
    }
  }

  axis_labels <- DF$axis_label
  names(axis_labels) <- DF$id1

  Quantiles <- diff_result
  Quantiles$fill <- ifelse(
    Quantiles$id1 == Quantiles$id2,
    "same",
    ifelse(
      is.na(Quantiles$contain0),
      "nonsig",
      ifelse(Quantiles$contain0, "nonsig", "sig")
    )
  )

  Quantiles$id1 <- factor(Quantiles$id1, levels = levels)
  Quantiles$id2 <- factor(Quantiles$id2, levels = levels)
  DF$id1 <- factor(DF$id1, levels = levels)
  DF$id2 <- factor(DF$id2, levels = levels)

  colorValues <- c(
    same = "white",
    nonsig = "lightgray",
    sig = "black"
  )

  base_size <- 9

  ggplot2::ggplot(
    Quantiles,
    ggplot2::aes(x = id1, y = id2, fill = fill)
  ) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_manual(values = colorValues) +
    ggplot2::geom_text(
      data = DF,
      ggplot2::aes(label = label),
      size = base_size * 0.3,
      color = "black"
    ) +
    ggplot2::ggtitle(title) +
    ggplot2::theme_grey(base_size = base_size) +
    ggplot2::labs(x = "", y = "") +
    ggplot2::scale_x_discrete(expand = c(0, 0), labels = axis_labels) +
    ggplot2::scale_y_discrete(expand = c(0, 0), labels = axis_labels) +
    ggplot2::theme(
      legend.position = "none",
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        size = base_size * 0.8,
        angle = 270,
        hjust = 0,
        colour = "grey50"
      ),
      axis.text.y = ggplot2::element_text(
        size = base_size * 0.8,
        colour = "grey50"
      ),
      plot.title = ggplot2::element_text(size = base_size + 1)
    )
}
