#' @noRd
.GGMNIRA_compact_node <- function(x) {
  if (!is.data.frame(x)) x <- as.data.frame(x)

  if (!"manipulated_node" %in% names(x)) {
    stop("The node-level result table must contain manipulated_node.")
  }

  kl_col <- if ("KL_full_network" %in% names(x)) {
    "KL_full_network"
  } else if ("KL" %in% names(x)) {
    "KL"
  } else {
    stop("The node-level result table must contain KL_full_network or KL.")
  }

  required_col <- if ("required_manipulation_I" %in% names(x)) {
    "required_manipulation_I"
  } else if ("required_C_full_network_node_exact" %in% names(x)) {
    "required_C_full_network_node_exact"
  } else {
    NULL
  }

  keep <- c("manipulated_node", required_col, kl_col)
  keep <- keep[!is.na(keep) & keep %in% names(x)]
  out <- x[, keep, drop = FALSE]

  if (!is.null(required_col) && required_col %in% names(out)) {
    names(out)[names(out) == required_col] <- "required_manipulation_I"
  }
  names(out)[names(out) == kl_col] <- "KL"

  rownames(out) <- NULL
  out
}
#' @noRd
.GGMNIRA_compact_target <- function(x) {
  if (!is.data.frame(x)) x <- as.data.frame(x)

  required_col <- if ("required_manipulation_I" %in% names(x)) {
    "required_manipulation_I"
  } else if ("required_C_node_target_marginal_exact" %in% names(x)) {
    "required_C_node_target_marginal_exact"
  } else if ("required_C_source_to_target_exact" %in% names(x)) {
    "required_C_source_to_target_exact"
  } else {
    NULL
  }

  kl_col <- if ("KL_target_marginal" %in% names(x)) {
    "KL_target_marginal"
  } else if ("KL" %in% names(x)) {
    "KL"
  } else {
    stop("The cross-construct marginal result table must contain KL_target_marginal or KL.")
  }

  keep <- c("source_construct", "target_construct", "manipulated_node", required_col, kl_col)

  keep <- keep[!is.na(keep) & keep %in% names(x)]
  out <- x[, keep, drop = FALSE]

  if (!is.null(required_col) && required_col %in% names(out)) {
    names(out)[names(out) == required_col] <- "required_manipulation_I"
  }
  names(out)[names(out) == kl_col] <- "KL"

  rownames(out) <- NULL
  out
}
#' @noRd
.GGMNIRA_compact_construct <- function(x) {
  if (!is.data.frame(x)) x <- as.data.frame(x)

  required_col <- NULL
  if ("required_manipulation_I" %in% names(x)) {
    required_col <- "required_manipulation_I"
  } else if ("required_C_construct_joint_unit_norm_exact" %in% names(x)) {
    required_col <- "required_C_construct_joint_unit_norm_exact"
  }

  kl_col <- if ("KL_joint_network" %in% names(x)) {
    "KL_joint_network"
  } else if ("KL" %in% names(x)) {
    "KL"
  } else {
    stop("The construct-level joint result table must contain KL_joint_network or KL.")
  }

  keep <- c("manipulated_construct", "n_manipulated_nodes", required_col, "manipulation_per_node", kl_col)
  keep <- keep[!is.na(keep) & keep %in% names(x)]
  out <- x[, keep, drop = FALSE]

  if (!is.null(required_col) && required_col %in% names(out)) {
    names(out)[names(out) == required_col] <- "required_manipulation_I"
  }
  names(out)[names(out) == kl_col] <- "KL"

  rownames(out) <- NULL
  out
}

#' @noRd
.GGMNIRA_round_numeric <- function(x, digits = NULL) {
  if (is.null(digits)) return(x)
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) || digits < 0) {
    stop("digits must be NULL or a single non-negative numeric value.")
  }
  digits <- as.integer(digits)
  num_cols <- vapply(x, is.numeric, logical(1L))
  x[num_cols] <- lapply(x[num_cols], round, digits = digits)
  x
}

#' @noRd
.GGMNIRA_sort_by <- function(x, score_col, sort = TRUE, decreasing = TRUE) {
  if (isTRUE(sort) && score_col %in% names(x)) {
    ord <- order(x[[score_col]], decreasing = decreasing, na.last = TRUE)
    x <- x[ord, , drop = FALSE]
  }
  rownames(x) <- NULL
  x
}

#' Compute the KL divergence indicator for GGMNIRA to evaluate the node projected importance
#'
#' This version computes three level GGMNIRA indicators: Node-level joint KL(corresponding to the node-level GGMNIRA from the joint-network perspective),
#' Cross-construct marginal KL(corresponding to the node-level GGMNIRA from the construct-specific perspective), and Construct-level joint KL(corresponding to the construct-level GGMNIRA from the joint-network perspective). In construct-level simultaneous
#' manipulation, only unit-norm construct directions are used.
#'
#' @param net A list containing the fitted network object. When theta is not
#'   supplied, the function attempts to extract the regularized precision
#'   matrix from the `optwi` element inside the `results` component of `net`.
#' @param theta Optional numeric precision matrix. If supplied, this matrix is
#'   used directly as Theta.
#' @param manipulation_I Optional single non-negative numeric value. If supplied,
#'   KL values are computed at this manipulation intensity. If NULL, the value is
#'   automatically determined from result_type using the smallest integer not less than the analytic required manipulation intensity.
#' @param alpha Single numeric value in the interval (0, 1). Used to compute
#'   one-half chi-square Mahalanobis probability-contour KL thresholds.
#' @param result_type Character. One of "node_joint", "cross_marginal", or
#'   "construct_joint". If manipulation_I is NULL, this determines
#'   which of the three KL result types is used for automatic manipulation-intensity selection.
#' @param auto_start Smallest allowed integer manipulation intensity for automatic selection.
#' @param auto_max Largest allowed integer manipulation intensity for automatic selection.
#' @param type Optional character vector indicating construct membership for
#'   each node. For example, type = rep(c("Depression", "Anxiety"), c(9, 7)).
#'   If NULL, all nodes are treated as belonging to one construct.
#' @param verbose Logical. If TRUE, prints diagnostic messages.
#'
#' @returns
#' In single-construct mode, a data frame with Node-level joint KL values.
#' In multi-construct mode, a list with result tables and auto-intensity tables.
#'
#' @export
GGM_NIRA <- function(net = NULL,
                     theta = NULL,
                     manipulation_I = NULL,
                     alpha = 0.05,
                     result_type = c("node_joint", "cross_marginal", "construct_joint"),
                     auto_start = 1,
                     auto_max = 10000,
                     type = NULL,
                     verbose = TRUE) {

  result_type <- match.arg(result_type)

  required_C <- function(q, chisq_crit) {
    q <- as.numeric(q)
    out <- rep(Inf, length(q))
    ok <- is.finite(q) & q > 0
    out[ok] <- sqrt(chisq_crit / q[ok])
    out
  }

  finite_min_value <- function(x) {
    x <- as.numeric(x)
    x <- x[is.finite(x)]
    if (length(x) == 0L) return(Inf)
    min(x)
  }

  finite_min_index <- function(x) {
    x <- as.numeric(x)
    idx <- which(is.finite(x))
    if (length(idx) == 0L) return(NA_integer_)
    idx[which.min(x[idx])]
  }


  # Automatic selection uses the smallest allowed integer not less than the analytic required intensity.
  is_whole_number <- function(x) {
    is.finite(x) && abs(x - round(x)) < sqrt(.Machine$double.eps)
  }

  if (!is.numeric(auto_start) || length(auto_start) != 1L ||
      !is_whole_number(auto_start) || auto_start <= 0) {
    stop("auto_start must be a single positive integer value.")
  }

  if (!is.numeric(auto_max) || length(auto_max) != 1L ||
      !is_whole_number(auto_max) || auto_max < auto_start) {
    stop("auto_max must be a single integer value and cannot be smaller than auto_start.")
  }

  auto_start <- as.integer(round(auto_start))
  auto_max <- as.integer(round(auto_max))

  integer_C <- function(c_exact) {
    c_exact <- as.numeric(c_exact)
    out <- rep(Inf, length(c_exact))

    for (ii in seq_along(c_exact)) {
      if (is.finite(c_exact[ii])) {
        applied <- ceiling(c_exact[ii])
        applied <- max(applied, auto_start)
        if (applied <= auto_max) out[ii] <- applied
      }
    }

    out
  }

  # Extract or validate precision matrix
  if (is.null(theta)) {
    if (is.null(net) || !is.list(net)) {
      stop("Argument 'net' must be a list containing 'results' and 'graph' or a similar structure.")
    }

    if (is.null(net[["results"]]) || is.null(net[["results"]][["optwi"]])) {
      stop("net[['results']][['optwi']] was not found. Please ensure that net contains the regularized precision matrix Theta.")
    }

    Theta <- net[["results"]][["optwi"]]
  } else {
    Theta <- theta
  }

  if (!is.matrix(Theta)) Theta <- as.matrix(Theta)
  if (!is.numeric(Theta)) stop("Theta must be numeric.")
  if (nrow(Theta) != ncol(Theta)) stop("Theta must be a square matrix.")
  if (any(!is.finite(Theta))) stop("Theta contains non-finite values.")

  p <- nrow(Theta)

  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single numeric value in the interval (0, 1).")
  }


  if (!is.logical(verbose) || length(verbose) != 1L) {
    stop("verbose must be a single logical value.")
  }

  # Node names
  node_names <- NULL

  if (!is.null(colnames(Theta)) && length(colnames(Theta)) == p) {
    node_names <- colnames(Theta)
  } else if (!is.null(net) &&
             !is.null(net[["graph"]]) &&
             (is.data.frame(net[["graph"]]) || is.matrix(net[["graph"]]))) {
    node_names <- colnames(net[["graph"]])
  }

  if (is.null(node_names)) node_names <- paste0("V", seq_len(p))

  if (length(node_names) != p) {
    warning("The length of node names does not match the dimension of Theta. Automatically generated node names will be used.")
    node_names <- paste0("V", seq_len(p))
  }

  rownames(Theta) <- colnames(Theta) <- node_names

  # Construct labels
  if (is.null(type)) {
    type <- rep("Network", p)
  }

  if (length(type) != p) {
    stop("Argument 'type' must have the same length as the number of nodes in Theta.")
  }

  type <- as.character(type)

  if (any(is.na(type)) || any(type == "")) {
    stop("Argument 'type' must not contain NA or empty construct labels.")
  }

  construct_names <- unique(type)
  is_multi_construct <- length(construct_names) > 1L
  result_type_effective <- result_type

  if (!is_multi_construct && result_type_effective %in% c("cross_marginal", "construct_joint")) {
    stop("result_type = 'cross_marginal' or 'construct_joint' requires at least two constructs in type.")
  }

  # Construct regression coefficient matrix B: B[i, j] = -Theta[i, j] / Theta[i, i]
  B <- matrix(0, p, p)
  rownames(B) <- colnames(B) <- node_names

  diag_theta <- diag(Theta)

  if (any(diag_theta == 0)) {
    warning("Some diagonal elements of Theta are zero, which may lead to division by zero. Please check Theta.")
  }

  for (i in seq_len(p)) {
    for (j in seq_len(p)) {
      if (i != j) {
        B[i, j] <- -Theta[i, j] / Theta[i, i]
      }
    }
  }

  # Spectral radius check: keep the original rule, only stop when rho(B) is numerically equal to 1.
  eigs <- eigen(B, symmetric = FALSE, only.values = TRUE)$values
  rho <- max(Mod(eigs), na.rm = TRUE)

  if (!is.finite(rho)) {
    warning(sprintf("The computed spectral radius is non-finite: rho = %g. Computation is terminated.", rho))
    stop("Computation terminated: non-finite spectral radius.")
  }

  if (abs(rho - 1) < 1e-8) {
    warning(sprintf("The spectral radius rho(B) = %g. Computation is terminated because rho(B) is numerically equal to 1.", rho))
    stop("Computation terminated: the spectral radius is numerically equal to 1.")
  }

  if (isTRUE(verbose)) {
    message(sprintf("Spectral radius rho(B) = %g (rho != 1)", rho))
  }

  # Network multiplier matrix M = (I - B)^(-1)
  Id <- diag(p)
  rownames(Id) <- colnames(Id) <- node_names

  M <- tryCatch(
    solve(Id - B),
    error = function(e) {
      stop("Matrix (I - B) is not invertible: ", e$message)
    }
  )

  rownames(M) <- colnames(M) <- node_names

  # Joint node-level KL components
  quad_full <- diag(t(M) %*% Theta %*% M)
  quad_full <- pmax(as.numeric(quad_full), 0)

  chisq_full_network <- qchisq(1 - alpha, df = p)
  KL_threshold_full_network <- 0.5 * chisq_full_network

  full_node_required_exact <- required_C(quad_full, chisq_full_network)
  full_node_applied_integer <- integer_C(full_node_required_exact)
  full_node_trigger_integer <- finite_min_index(full_node_required_exact)

  full_network_node_auto_table <- data.frame(
    manipulated_node = node_names,
    manipulated_node_index = seq_len(p),
    construct = type,
    q_full_network = as.numeric(quad_full),
    df_full_network = p,
    KL_threshold_full_network = as.numeric(KL_threshold_full_network),
    required_C_full_network_node_exact = as.numeric(full_node_required_exact),
    applied_manipulation_I_full_network_node = as.numeric(full_node_applied_integer),
    metric_space = "full_joint_distribution",
    metric_matrix = "Theta",
    stringsAsFactors = FALSE
  )

  full_network_node_auto <- list(
    global_applied_manipulation_I = finite_min_value(full_node_applied_integer),
    global_required_C_exact = finite_min_value(full_node_required_exact),
    trigger_node = if (is.na(full_node_trigger_integer)) NA_character_ else node_names[full_node_trigger_integer],
    trigger_node_index = if (is.na(full_node_trigger_integer)) NA_integer_ else full_node_trigger_integer,
    auto_table = full_network_node_auto_table,
    definition = "Smallest integer manipulation intensity not less than the analytic required intensity over nodes such that Node-level joint KL reaches the p-dimensional joint-distribution Mahalanobis probability-contour threshold."
  )

  Sigma <- NULL
  target_precision_list <- list()
  target_threshold_list <- list()
  target_marginal_auto_node_table <- data.frame()
  target_marginal_auto_pair_table <- data.frame()
  target_marginal_auto <- NULL
  construct_joint_unit_norm_auto_table <- data.frame()
  construct_joint_unit_norm_auto <- NULL

  if (is_multi_construct) {
    Sigma <- tryCatch(
      solve(Theta),
      error = function(e) {
        stop("Theta is not invertible, so target-construct marginal KL values cannot be computed: ", e$message)
      }
    )

    rownames(Sigma) <- colnames(Sigma) <- node_names

    target_precision_list <- vector("list", length(construct_names))
    names(target_precision_list) <- construct_names

    target_threshold_list <- vector("list", length(construct_names))
    names(target_threshold_list) <- construct_names

    for (target_construct in construct_names) {
      target_idx <- which(type == target_construct)
      Sigma_target <- Sigma[target_idx, target_idx, drop = FALSE]

      target_precision_list[[target_construct]] <- tryCatch(
        solve(Sigma_target),
        error = function(e) {
          stop(
            "The marginal covariance matrix for construct '",
            target_construct,
            "' is not invertible: ",
            e$message
          )
        }
      )

      target_threshold_list[[target_construct]] <- 0.5 * qchisq(
        1 - alpha,
        df = length(target_idx)
      )
    }

    # Source-to-target marginal auto by node
    marginal_auto_node_list <- list()
    row_id <- 1L

    for (source_construct in construct_names) {
      source_idx <- which(type == source_construct)

      for (target_construct in construct_names) {
        same_construct <- identical(source_construct, target_construct)

        if (same_construct) {
          next
        }

        target_idx <- which(type == target_construct)
        target_precision <- target_precision_list[[target_construct]]
        target_df <- length(target_idx)
        chisq_target <- qchisq(1 - alpha, df = target_df)
        KL_threshold_target <- target_threshold_list[[target_construct]]

        for (node_i in source_idx) {
          target_shift_unit <- M[target_idx, node_i, drop = FALSE]
          q_target_marginal <- drop(t(target_shift_unit) %*% target_precision %*% target_shift_unit)
          q_target_marginal <- max(as.numeric(q_target_marginal), 0)

          required_exact <- required_C(q_target_marginal, chisq_target)
          applied_integer_node <- integer_C(required_exact)

          marginal_auto_node_list[[row_id]] <- data.frame(
            source_construct = source_construct,
            manipulated_node = node_names[node_i],
            manipulated_node_index = node_i,
            target_construct = target_construct,
            relation_type = "cross_construct_marginal",
            q_target_marginal = as.numeric(q_target_marginal),
            target_df = target_df,
            KL_threshold_target_marginal = as.numeric(KL_threshold_target),
            required_C_node_target_marginal_exact = as.numeric(required_exact),
            applied_manipulation_I_node_target_marginal = as.numeric(applied_integer_node),
            metric_space = "target_construct_marginal_distribution",
            metric_matrix = "Sigma_TT_inverse",
            stringsAsFactors = FALSE
          )

          row_id <- row_id + 1L
        }
      }
    }

    if (length(marginal_auto_node_list) > 0L) {
      target_marginal_auto_node_table <- do.call(rbind, marginal_auto_node_list)
      rownames(target_marginal_auto_node_table) <- NULL

      pair_keys <- unique(target_marginal_auto_node_table[, c("source_construct", "target_construct", "relation_type")])
      pair_list <- list()

      for (rr in seq_len(nrow(pair_keys))) {
        keep <- target_marginal_auto_node_table$source_construct == pair_keys$source_construct[rr] &
          target_marginal_auto_node_table$target_construct == pair_keys$target_construct[rr] &
          target_marginal_auto_node_table$relation_type == pair_keys$relation_type[rr]

        sub <- target_marginal_auto_node_table[keep, , drop = FALSE]
        trigger_idx <- finite_min_index(sub$required_C_node_target_marginal_exact)

        pair_list[[rr]] <- data.frame(
          source_construct = pair_keys$source_construct[rr],
          target_construct = pair_keys$target_construct[rr],
          relation_type = pair_keys$relation_type[rr],
          target_df = unique(sub$target_df)[1],
          KL_threshold_target_marginal = unique(sub$KL_threshold_target_marginal)[1],
          required_C_source_to_target_exact = finite_min_value(sub$required_C_node_target_marginal_exact),
          applied_manipulation_I_source_to_target = finite_min_value(sub$applied_manipulation_I_node_target_marginal),
          trigger_node = if (is.na(trigger_idx)) NA_character_ else sub$manipulated_node[trigger_idx],
          trigger_node_index = if (is.na(trigger_idx)) NA_integer_ else sub$manipulated_node_index[trigger_idx],
          trigger_node_q_target_marginal = if (is.na(trigger_idx)) NA_real_ else sub$q_target_marginal[trigger_idx],
          metric_space = "target_construct_marginal_distribution",
          metric_matrix = "Sigma_TT_inverse",
          stringsAsFactors = FALSE
        )
      }

      target_marginal_auto_pair_table <- do.call(rbind, pair_list)
      rownames(target_marginal_auto_pair_table) <- NULL
    } else {
      target_marginal_auto_node_table <- data.frame(
        source_construct = character(0),
        manipulated_node = character(0),
        manipulated_node_index = integer(0),
        target_construct = character(0),
        relation_type = character(0),
        q_target_marginal = numeric(0),
        target_df = integer(0),
        KL_threshold_target_marginal = numeric(0),
        required_C_node_target_marginal_exact = numeric(0),
        applied_manipulation_I_node_target_marginal = numeric(0),
        metric_space = character(0),
        metric_matrix = character(0),
        stringsAsFactors = FALSE
      )

      target_marginal_auto_pair_table <- data.frame(
        source_construct = character(0),
        target_construct = character(0),
        relation_type = character(0),
        target_df = integer(0),
        KL_threshold_target_marginal = numeric(0),
        required_C_source_to_target_exact = numeric(0),
        applied_manipulation_I_source_to_target = numeric(0),
        trigger_node = character(0),
        trigger_node_index = integer(0),
        trigger_node_q_target_marginal = numeric(0),
        metric_space = character(0),
        metric_matrix = character(0),
        stringsAsFactors = FALSE
      )
    }

    cross_pair_table <- target_marginal_auto_pair_table[
      target_marginal_auto_pair_table$relation_type == "cross_construct_marginal",
      ,
      drop = FALSE
    ]

    selected_pair_idx <- finite_min_index(cross_pair_table$required_C_source_to_target_exact)

    target_marginal_auto <- list(
      global_applied_manipulation_I = finite_min_value(cross_pair_table$applied_manipulation_I_source_to_target),
      global_required_C_exact = finite_min_value(cross_pair_table$required_C_source_to_target_exact),
      trigger_source_construct = if (is.na(selected_pair_idx)) NA_character_ else cross_pair_table$source_construct[selected_pair_idx],
      trigger_target_construct = if (is.na(selected_pair_idx)) NA_character_ else cross_pair_table$target_construct[selected_pair_idx],
      trigger_node = if (is.na(selected_pair_idx)) NA_character_ else cross_pair_table$trigger_node[selected_pair_idx],
      pair_table = cross_pair_table,
      node_table = target_marginal_auto_node_table[target_marginal_auto_node_table$relation_type == "cross_construct_marginal", , drop = FALSE],
      split = list(
        cross = target_marginal_auto_node_table[target_marginal_auto_node_table$relation_type == "cross_construct_marginal", , drop = FALSE]
      ),
      definition = "Across all cross-construct source-to-target pairs, the smallest integer manipulation intensity not less than the analytic required intensity over source nodes such that target-construct marginal KL reaches the target construct's Mahalanobis probability-contour threshold."
    )

    # Construct-level joint auto with unit-norm construct directions only
    construct_auto_list <- list()

    for (construct_i in seq_along(construct_names)) {
      construct_now <- construct_names[construct_i]
      idx <- which(type == construct_now)
      a_vec <- rep(0, p)
      names(a_vec) <- node_names
      a_vec[idx] <- 1 / sqrt(length(idx))

      joint_shift_unit <- as.vector(M %*% a_vec)
      q_construct_joint <- drop(t(joint_shift_unit) %*% Theta %*% joint_shift_unit)
      q_construct_joint <- max(as.numeric(q_construct_joint), 0)

      required_exact <- required_C(q_construct_joint, chisq_full_network)
      applied_integer_construct <- integer_C(required_exact)

      construct_auto_list[[construct_i]] <- data.frame(
        manipulated_construct = construct_now,
        n_manipulated_nodes = length(idx),
        construct_scale = "unit_norm",
        q_joint_network_unit_norm = as.numeric(q_construct_joint),
        df_joint_network = p,
        KL_threshold_joint_network = as.numeric(KL_threshold_full_network),
        required_C_construct_joint_unit_norm_exact = as.numeric(required_exact),
        applied_manipulation_I_construct_joint_unit_norm = as.numeric(applied_integer_construct),
        metric_space = "full_joint_distribution_under_simultaneous_construct_manipulation",
        metric_matrix = "Theta",
        stringsAsFactors = FALSE
      )
    }

    construct_joint_unit_norm_auto_table <- do.call(rbind, construct_auto_list)
    rownames(construct_joint_unit_norm_auto_table) <- NULL

    construct_trigger_idx <- finite_min_index(construct_joint_unit_norm_auto_table$required_C_construct_joint_unit_norm_exact)

    construct_joint_unit_norm_auto <- list(
      global_applied_manipulation_I = finite_min_value(construct_joint_unit_norm_auto_table$applied_manipulation_I_construct_joint_unit_norm),
      global_required_C_exact = finite_min_value(construct_joint_unit_norm_auto_table$required_C_construct_joint_unit_norm_exact),
      trigger_construct = if (is.na(construct_trigger_idx)) NA_character_ else construct_joint_unit_norm_auto_table$manipulated_construct[construct_trigger_idx],
      auto_table = construct_joint_unit_norm_auto_table,
      definition = "Smallest integer manipulation intensity not less than the analytic required intensity over unit-norm construct directions such that Construct-level joint KL reaches the p-dimensional joint-distribution Mahalanobis probability-contour threshold."
    )
  }

  auto_results <- list(
    node_joint = full_network_node_auto,
    cross_marginal = target_marginal_auto,
    construct_joint = construct_joint_unit_norm_auto,
    result_type_effective = result_type_effective,
    auto_method = "integer",
    threshold_interpretation = paste0(
      "KL thresholds are one-half of chi-square Mahalanobis probability-contour thresholds. ",
      "KL itself is not assumed to follow a chi-square distribution."
    )
  )


  if (isTRUE(verbose)) {
    if (result_type_effective == "node_joint") {
      message(sprintf(
        "Node-level joint KL: joint dimension p = %d, alpha = %.4f, joint KL threshold = %.6f",
        p, alpha, KL_threshold_full_network
      ))
    }

    if (result_type_effective == "cross_marginal") {
      target_threshold_text <- paste(
        vapply(construct_names, function(target_construct) {
          target_idx <- which(type == target_construct)
          sprintf(
            "%s: df = %d, marginal KL threshold = %.6f",
            target_construct,
            length(target_idx),
            target_threshold_list[[target_construct]]
          )
        }, character(1L)),
        collapse = "; "
      )

      message(sprintf(
        "Cross-construct marginal KL: alpha = %.4f; target marginal thresholds: %s",
        alpha,
        target_threshold_text
      ))
    }

    if (result_type_effective == "construct_joint") {
      message(sprintf(
        "Construct-level joint KL: joint dimension p = %d, alpha = %.4f, joint KL threshold = %.6f; construct perturbations use unit-norm directions",
        p, alpha, KL_threshold_full_network
      ))
    }
  }

  result_type_label <- switch(
    result_type_effective,
    node_joint = "Node-level joint KL",
    cross_marginal = "Cross-construct marginal KL",
    construct_joint = "Construct-level joint KL"
  )

  KL_threshold_result_type <- if (result_type_effective == "cross_marginal") {
    if (nrow(target_marginal_auto_pair_table) > 0L) {
      unique(target_marginal_auto_pair_table[, c("target_construct", "target_df", "KL_threshold_target_marginal"), drop = FALSE])
    } else {
      data.frame(
        target_construct = character(0),
        target_df = integer(0),
        KL_threshold_target_marginal = numeric(0),
        stringsAsFactors = FALSE
      )
    }
  } else {
    KL_threshold_full_network
  }

  # Determine manipulation intensity
  manipulation_I_used <- NA_real_

  if (!is.null(manipulation_I)) {
    if (!is.numeric(manipulation_I) || length(manipulation_I) != 1L ||
        !is.finite(manipulation_I) || manipulation_I < 0) {
      stop("manipulation_I must be a single non-negative numeric value. Use manipulation_I = NULL for automatic integer selection based on result_type.")
    }

    manipulation_I_used <- manipulation_I
    mode_used <- "manual"

  } else {
    if (result_type_effective == "node_joint") {
      manipulation_I_used <- full_network_node_auto$global_applied_manipulation_I
    }

    if (result_type_effective == "cross_marginal") {
      if (!is_multi_construct) stop("result_type = 'cross_marginal' requires at least two constructs.")
      manipulation_I_used <- target_marginal_auto$global_applied_manipulation_I
    }

    if (result_type_effective == "construct_joint") {
      if (!is_multi_construct) stop("result_type = 'construct_joint' requires at least two constructs.")
      manipulation_I_used <- construct_joint_unit_norm_auto$global_applied_manipulation_I
    }

    if (!is.finite(manipulation_I_used)) {
      stop(paste0(
        "Automatic manipulation intensity could not be determined within the allowed integer range. ",
        "Check result_type and increase auto_max if needed."
      ))
    }

    mode_used <- paste0("auto_", result_type_effective, "_integer")
  }

  if (isTRUE(verbose)) {
    if (is.null(manipulation_I)) {
      if (result_type_effective == "node_joint") {
        message(sprintf(
          "Automatic integer manipulation intensity for Node-level joint KL = %.6f (trigger node: %s)",
          manipulation_I_used,
          full_network_node_auto$trigger_node
        ))
      }

      if (result_type_effective == "cross_marginal") {
        message(sprintf(
          "Automatic integer manipulation intensity for Cross-construct marginal KL = %.6f (trigger path: %s -> %s; trigger node: %s)",
          manipulation_I_used,
          target_marginal_auto$trigger_source_construct,
          target_marginal_auto$trigger_target_construct,
          target_marginal_auto$trigger_node
        ))
      }

      if (result_type_effective == "construct_joint") {
        message(sprintf(
          "Automatic integer manipulation intensity for Construct-level joint KL = %.6f (trigger construct: %s)",
          manipulation_I_used,
          construct_joint_unit_norm_auto$trigger_construct
        ))
      }
    } else {
      message(sprintf(
        "Manual manipulation intensity used for reported KL values = %.6f; result_type = '%s'",
        manipulation_I_used,
        result_type_effective
      ))
    }
  }

  # Joint node-level KL table at manipulation_I_used
  KL_full_network <- 0.5 * (manipulation_I_used^2) * quad_full

  node_level_full_network_details <- data.frame(
    manipulated_node = node_names,
    manipulated_node_index = seq_len(p),
    construct = type,
    KL_full_network = as.numeric(KL_full_network),
    df_full_network = p,
    KL_threshold_full_network = as.numeric(KL_threshold_full_network),
    q_full_network = as.numeric(quad_full),
    required_C_full_network_node_exact = as.numeric(full_node_required_exact),
    applied_manipulation_I_full_network_node = as.numeric(full_node_applied_integer),
    metric_space = "full_joint_distribution",
    metric_matrix = "Theta",
    stringsAsFactors = FALSE
  )

  node_level_full_network <- .GGMNIRA_compact_node(node_level_full_network_details)

  attr(node_level_full_network, "mode") <- mode_used
  attr(node_level_full_network, "manipulation_I_used") <- manipulation_I_used
  attr(node_level_full_network, "alpha") <- alpha
  attr(node_level_full_network, "rho_B") <- rho
  attr(node_level_full_network, "result_type") <- result_type_effective
  attr(node_level_full_network, "result_type_label") <- result_type_label
  attr(node_level_full_network, "KL_threshold_result_type") <- KL_threshold_result_type
  attr(node_level_full_network, "auto_method") <- "integer"
  attr(node_level_full_network, "auto_results") <- auto_results
  attr(node_level_full_network, "details") <- list(
    node_level_full_network = node_level_full_network_details
  )
  attr(node_level_full_network, "KL_definition") <- "0.5 * C^2 * M[, i]' * Theta * M[, i]"

  # Single-construct mode returns a compact Node-level joint table
  if (!is_multi_construct) {
    class(node_level_full_network) <- c("GGM_NIRA_single", class(node_level_full_network))
    return(node_level_full_network)
  }

  # Target-construct marginal KL after source-node manipulation at manipulation_I_used
  marginal_list <- list()
  row_id <- 1L

  for (source_construct in construct_names) {
    source_idx <- which(type == source_construct)

    for (target_construct in construct_names) {
      same_construct <- identical(source_construct, target_construct)

      if (same_construct) {
        next
      }

      target_idx <- which(type == target_construct)
      KL_threshold_target <- target_threshold_list[[target_construct]]
      target_df <- length(target_idx)
      relation_now <- "cross_construct_marginal"

      pair_keep <- target_marginal_auto_pair_table$source_construct == source_construct &
        target_marginal_auto_pair_table$target_construct == target_construct &
        target_marginal_auto_pair_table$relation_type == relation_now
      pair_required_exact <- if (any(pair_keep)) target_marginal_auto_pair_table$required_C_source_to_target_exact[which(pair_keep)[1]] else NA_real_
      pair_applied_integer <- if (any(pair_keep)) target_marginal_auto_pair_table$applied_manipulation_I_source_to_target[which(pair_keep)[1]] else NA_real_

      node_pair_keep <- target_marginal_auto_node_table$source_construct == source_construct &
        target_marginal_auto_node_table$target_construct == target_construct &
        target_marginal_auto_node_table$relation_type == relation_now
      node_pair_table <- target_marginal_auto_node_table[node_pair_keep, , drop = FALSE]

      for (node_i in source_idx) {
        node_keep <- node_pair_table$manipulated_node_index == node_i

        if (any(node_keep)) {
          node_row <- node_pair_table[which(node_keep)[1], , drop = FALSE]
          q_target_marginal <- node_row$q_target_marginal
          required_exact <- node_row$required_C_node_target_marginal_exact
          applied_integer <- node_row$applied_manipulation_I_node_target_marginal
        } else {
          q_target_marginal <- NA_real_
          required_exact <- NA_real_
          applied_integer <- NA_real_
        }

        KL_target_marginal <- if (is.finite(q_target_marginal)) {
          0.5 * (manipulation_I_used^2) * q_target_marginal
        } else {
          NA_real_
        }

        marginal_list[[row_id]] <- data.frame(
          source_construct = source_construct,
          manipulated_node = node_names[node_i],
          manipulated_node_index = node_i,
          target_construct = target_construct,
          relation_type = relation_now,
          target_df = target_df,
          KL_target_marginal = as.numeric(ifelse(is.finite(KL_target_marginal), max(KL_target_marginal, 0), NA_real_)),
          KL_threshold_target_marginal = as.numeric(KL_threshold_target),
          q_target_marginal = as.numeric(q_target_marginal),
          required_C_node_target_marginal_exact = as.numeric(required_exact),
          applied_manipulation_I_node_target_marginal = as.numeric(applied_integer),
          required_C_source_to_target_exact = as.numeric(pair_required_exact),
          applied_manipulation_I_source_to_target = as.numeric(pair_applied_integer),
          metric_space = "target_construct_marginal_distribution",
          metric_matrix = "Sigma_TT_inverse",
          comparability_note = "Not directly comparable to KL_full_network or KL_joint_network.",
          stringsAsFactors = FALSE
        )

        row_id <- row_id + 1L
      }
    }
  }

  if (length(marginal_list) > 0L) {
    target_construct_marginal <- do.call(rbind, marginal_list)
    rownames(target_construct_marginal) <- NULL
  } else {
    target_construct_marginal <- data.frame(
      source_construct = character(0),
      manipulated_node = character(0),
      manipulated_node_index = integer(0),
      target_construct = character(0),
      relation_type = character(0),
      target_df = integer(0),
      KL_target_marginal = numeric(0),
      KL_threshold_target_marginal = numeric(0),
      q_target_marginal = numeric(0),
      required_C_node_target_marginal_exact = numeric(0),
      applied_manipulation_I_node_target_marginal = numeric(0),
      required_C_source_to_target_exact = numeric(0),
      applied_manipulation_I_source_to_target = numeric(0),
      metric_space = character(0),
      metric_matrix = character(0),
      comparability_note = character(0),
      stringsAsFactors = FALSE
    )
  }

  target_construct_marginal_details <- target_construct_marginal
  target_construct_marginal <- .GGMNIRA_compact_target(
    target_construct_marginal_details[target_construct_marginal_details$relation_type == "cross_construct_marginal", , drop = FALSE]
  )

  target_construct_marginal_split <- list(
    cross = target_construct_marginal
  )

  # Construct-level simultaneous manipulation and full joint KL at manipulation_I_used.
  # Only unit-norm construct directions are used.
  construct_list <- list()

  for (construct_i in seq_along(construct_names)) {
    source_construct <- construct_names[construct_i]
    source_idx <- which(type == source_construct)

    unit_auto_keep <- construct_joint_unit_norm_auto_table$manipulated_construct == source_construct
    unit_row <- if (any(unit_auto_keep)) {
      construct_joint_unit_norm_auto_table[which(unit_auto_keep)[1], , drop = FALSE]
    } else {
      NULL
    }

    q_joint_network <- if (!is.null(unit_row)) {
      unit_row$q_joint_network_unit_norm[1]
    } else {
      NA_real_
    }

    KL_joint_network <- if (is.finite(q_joint_network)) {
      0.5 * (manipulation_I_used^2) * q_joint_network
    } else {
      NA_real_
    }

    unit_required_exact <- if (!is.null(unit_row)) {
      unit_row$required_C_construct_joint_unit_norm_exact[1]
    } else {
      NA_real_
    }
    unit_applied_integer <- if (!is.null(unit_row)) {
      unit_row$applied_manipulation_I_construct_joint_unit_norm[1]
    } else {
      NA_real_
    }

    construct_list[[construct_i]] <- data.frame(
      manipulated_construct = source_construct,
      n_manipulated_nodes = length(source_idx),
      construct_scale = "unit_norm",
      construct_scale_definition = "The manipulated construct vector has Euclidean norm manipulation_I.",
      manipulation_per_node = manipulation_I_used / sqrt(length(source_idx)),
      manipulation_vector_norm = manipulation_I_used,
      KL_joint_network = as.numeric(max(KL_joint_network, 0)),
      df_joint_network = p,
      KL_threshold_joint_network = as.numeric(KL_threshold_full_network),
      q_joint_network_unit_norm = as.numeric(q_joint_network),
      required_C_construct_joint_unit_norm_exact = as.numeric(unit_required_exact),
      applied_manipulation_I_construct_joint_unit_norm = as.numeric(unit_applied_integer),
      metric_space = "full_joint_distribution_under_simultaneous_construct_manipulation",
      metric_matrix = "Theta",
      interpretation_note = paste0(
        "Construct-level joint KL uses unit-norm construct directions and depends on network propagation, ",
        "within-construct cross terms, and construct size through the unit-norm direction."
      ),
      stringsAsFactors = FALSE
    )
  }

  construct_level_joint_network_details <- do.call(rbind, construct_list)
  rownames(construct_level_joint_network_details) <- NULL
  construct_level_joint_network <- .GGMNIRA_compact_construct(construct_level_joint_network_details)

  notes <- c(
    "Node-level joint KL is computed in the full p-dimensional joint distribution using Theta.",
    "Cross-construct marginal KL is computed in the target construct marginal distribution using Sigma_TT_inverse.",
    "Construct-level joint KL is computed in the full p-dimensional joint distribution after simultaneous unit-norm construct manipulation using Theta.",
    "Node-level joint KL, Cross-construct marginal KL, and Construct-level joint KL should not be interpreted as directly comparable quantities or as proportions of one another.",
    "Automatic manipulation intensity is not unique in multi-construct networks; result_type explicitly defines the reported KL metric and the automatic manipulation-intensity criterion.",
    "All automatic manipulation intensity selection in this version uses the smallest integer not less than the analytic required manipulation intensity.",
    "For cross_marginal, the global automatic value is the smallest integer value over all cross-construct source-to-target marginal KL directions.",
    "For construct_joint, construct-specific automatic intensities are returned. The global value is the smallest integer value over unit-norm construct directions.",
    "Construct-level simultaneous manipulation uses unit-norm construct directions only. The previous per-node construct-level option has been removed."
  )

  out <- list(
    mode = mode_used,
    manipulation_I_used = manipulation_I_used,
    result_type = result_type_effective,
    result_type_label = result_type_label,
    KL_threshold_result_type = KL_threshold_result_type,
    auto_method = "integer",
    alpha = alpha,
    rho_B = rho,
    constructs = construct_names,
    type = type,
    construct_scale = "unit_norm",
    KL_threshold_full_network = KL_threshold_full_network,
    node_level_full_network = node_level_full_network,
    target_construct_marginal = target_construct_marginal,
    target_construct_marginal_split = target_construct_marginal_split,
    construct_level_joint_network = construct_level_joint_network,
    auto_results = auto_results,
    details = list(
      node_level_full_network = node_level_full_network_details,
      target_construct_marginal = target_construct_marginal_details,
      construct_level_joint_network = construct_level_joint_network_details
    ),
    interpretation_notes = notes
  )


  class(out) <- "GGM_NIRA_multi"
  return(out)
}

