#' Standardize GGMNIRA result table for plotting
#'
#' @noRd
.GGMNIRA_plot_standardize <- function(tab,
                                      result_type = c("node_joint", "cross_marginal", "construct_joint"),
                                      node_col = NULL,
                                      kl_col = NULL,
                                      id_separator = "\u001F") {
  result_type <- match.arg(result_type)
  if (!is.data.frame(tab)) stop("x must be a data frame returned by GGMNIRA_result().")

  if (result_type == "node_joint") {
    id_col <- if (!is.null(node_col) && node_col %in% names(tab)) {
      node_col
    } else if ("manipulated_node" %in% names(tab)) {
      "manipulated_node"
    } else if ("node" %in% names(tab)) {
      "node"
    } else {
      NULL
    }

    value_col <- if (!is.null(kl_col) && kl_col %in% names(tab)) {
      kl_col
    } else if ("KL" %in% names(tab)) {
      "KL"
    } else if ("KL_full_network" %in% names(tab)) {
      "KL_full_network"
    } else {
      NULL
    }

    if (is.null(id_col) || is.null(value_col)) {
      stop("For result_type = 'node_joint', x must contain a node column and a KL column.")
    }

    out <- data.frame(
      id = as.character(tab[[id_col]]),
      label = as.character(tab[[id_col]]),
      value = as.numeric(tab[[value_col]]),
      stringsAsFactors = FALSE
    )

  } else if (result_type == "cross_marginal") {
    needed <- c("source_construct", "target_construct", "manipulated_node")
    if (!all(needed %in% names(tab))) {
      stop("For result_type = 'cross_marginal', x must contain source_construct, target_construct, and manipulated_node.")
    }

    value_col <- if (!is.null(kl_col) && kl_col %in% names(tab)) {
      kl_col
    } else if ("KL" %in% names(tab)) {
      "KL"
    } else if ("KL_target_marginal" %in% names(tab)) {
      "KL_target_marginal"
    } else {
      NULL
    }
    if (is.null(value_col)) {
      stop("For result_type = 'cross_marginal', x must contain KL or a valid kl_col.")
    }

    id <- as.character(tab$manipulated_node)
    if (anyDuplicated(id)) {
      id <- paste(tab$source_construct, tab$target_construct, tab$manipulated_node, sep = id_separator)
    }

    out <- data.frame(
      id = id,
      label = as.character(tab$manipulated_node),
      value = as.numeric(tab[[value_col]]),
      source_construct = as.character(tab$source_construct),
      target_construct = as.character(tab$target_construct),
      manipulated_node = as.character(tab$manipulated_node),
      stringsAsFactors = FALSE
    )

  } else if (result_type == "construct_joint") {
    id_col <- if (!is.null(node_col) && node_col %in% names(tab)) {
      node_col
    } else if ("manipulated_construct" %in% names(tab)) {
      "manipulated_construct"
    } else {
      NULL
    }

    value_col <- if (!is.null(kl_col) && kl_col %in% names(tab)) {
      kl_col
    } else if ("KL" %in% names(tab)) {
      "KL"
    } else if ("KL_joint_network" %in% names(tab)) {
      "KL_joint_network"
    } else {
      NULL
    }

    if (is.null(id_col) || is.null(value_col)) {
      stop("For result_type = 'construct_joint', x must contain manipulated_construct and KL.")
    }

    out <- data.frame(
      id = as.character(tab[[id_col]]),
      label = as.character(tab[[id_col]]),
      value = as.numeric(tab[[value_col]]),
      stringsAsFactors = FALSE
    )
  }

  if ("required_manipulation_I" %in% names(tab)) {
    out$required_manipulation_I <- as.numeric(tab$required_manipulation_I)
  }
  if ("n_manipulated_nodes" %in% names(tab)) {
    out$n_manipulated_nodes <- tab$n_manipulated_nodes
  }
  if ("manipulation_per_node" %in% names(tab)) {
    out$manipulation_per_node <- tab$manipulation_per_node
  }

  if (anyDuplicated(out$id)) {
    stop("Plot identifiers are duplicated. Check the result table or provide a more specific table from GGMNIRA_result().")
  }

  keep <- is.finite(out$value)
  if (!all(keep)) out <- out[keep, , drop = FALSE]
  if (nrow(out) < 1L) stop("No finite KL values are available for plotting.")

  rownames(out) <- NULL
  out
}

#' Infer GGMNIRA plot result type
#'
#' @noRd
.GGMNIRA_plot_infer_type <- function(x) {
  if (!is.data.frame(x)) {
    stop("x must be a data frame returned by GGMNIRA_result().")
  }

  has_kl <- "KL" %in% names(x) || "KL_full_network" %in% names(x) ||
    "KL_target_marginal" %in% names(x) || "KL_joint_network" %in% names(x)

  if (all(c("source_construct", "target_construct", "manipulated_node") %in% names(x)) && has_kl) {
    return("cross_marginal")
  }
  if ("manipulated_construct" %in% names(x) && has_kl) {
    return("construct_joint")
  }
  if (("manipulated_node" %in% names(x) || "node" %in% names(x)) && has_kl) {
    return("node_joint")
  }

  stop("Could not infer the GGMNIRA result type from x. Expected a table returned by GGMNIRA_result().")
}

#' Plot KL-divergence-based simulated manipulation effects
#'
#' Visualizes KL divergence values for Node-level joint KL,
#' Cross-construct marginal KL, or Construct-level joint KL.
#'
#' @param x A result table.
#' @param original_score Numeric value used as the baseline score for the
#'   original network. Defaults to `0`.
#' @param node_col Optional character string naming the entry column when a
#'   custom data frame is supplied.
#' @param kl_col Optional character string naming the KL column when a custom
#'   data frame is supplied.
#' @param original_label Character string. Label used for the original baseline
#'   point. Defaults to `"original"`.
#' @param kl_threshold Optional single numeric KL threshold. If supplied, entries
#'   with KL values greater than or equal to this threshold are marked.
#' @param manipulation_I Optional single numeric manipulation intensity. When
#'   `kl_threshold = NULL` and `x` contains `required_manipulation_I`, entries
#'   with `required_manipulation_I <= manipulation_I` are marked.
#' @param sig_symbol Character string. Symbol used to mark entries that reach the
#'   threshold. Defaults to `"*"`.
#' @param show_significance Logical. If `TRUE`, significance markers are shown
#'   when they can be determined.
#' @param show_threshold_line Logical. If `TRUE`, a horizontal KL threshold line
#'   is drawn when `kl_threshold` is supplied.
#' @param threshold_line_col Character string. Color of the optional threshold
#'   line.
#' @param threshold_line_type Character string. Line type of the optional
#'   threshold line.
#' @param line_col Character string. Color of the line connecting points.
#' @param point_col Character string. Color of the plotted points.
#' @param grid_col Character string. Color of the horizontal major grid lines.
#' @param base_size Numeric value. Base font size used by
#'   `ggplot2::theme_classic()`.
#' @param sort Logical. If `TRUE`, entries are ordered by KL values.
#' @param decreasing Logical. Sorting direction for KL values.
#' @param xlab Optional x-axis label. If `NULL`, a label is chosen from
#'   the inferred result type.
#' @param ylab Optional y-axis label. Defaults to `"Kullback-Leibler Divergence"`.
#' @param return_data Logical. If `TRUE`, returns a list containing both the plot
#'   and the plotting data.
#'
#' @returns A `ggplot2` object, or a list with `plot` and `data` when
#'   `return_data = TRUE`.
#'
#' @export
GGMNIRA_plot <- function(x,
                         original_score = 0,
                         node_col = NULL,
                         kl_col = NULL,
                         original_label = "original",
                         kl_threshold = NULL,
                         manipulation_I = NULL,
                         sig_symbol = "*",
                         show_significance = TRUE,
                         show_threshold_line = FALSE,
                         threshold_line_col = "firebrick",
                         threshold_line_type = "dashed",
                         line_col = "#407BD0",
                         point_col = "#A32A31",
                         grid_col = "grey85",
                         base_size = 13,
                         sort = TRUE,
                         decreasing = TRUE,
                         xlab = NULL,
                         ylab = "Kullback-Leibler Divergence",
                         return_data = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required. Install it before running GGMNIRA_plot().")
  }

  if (!is.data.frame(x)) {
    stop("x must be a data frame returned by GGMNIRA_result().")
  }

  result_type <- .GGMNIRA_plot_infer_type(x)

  if (!is.numeric(original_score) || length(original_score) != 1L || !is.finite(original_score)) {
    stop("original_score must be a single finite numeric value.")
  }
  if (!is.null(kl_threshold) &&
      (!is.numeric(kl_threshold) || length(kl_threshold) != 1L || !is.finite(kl_threshold))) {
    stop("kl_threshold must be NULL or a single finite numeric value.")
  }
  if (!is.null(manipulation_I) &&
      (!is.numeric(manipulation_I) || length(manipulation_I) != 1L || !is.finite(manipulation_I) || manipulation_I < 0)) {
    stop("manipulation_I must be NULL or a single non-negative finite numeric value.")
  }
  if (!is.logical(show_significance) || length(show_significance) != 1L) {
    stop("show_significance must be a single logical value.")
  }
  if (!is.logical(show_threshold_line) || length(show_threshold_line) != 1L) {
    stop("show_threshold_line must be a single logical value.")
  }
  if (!is.logical(sort) || length(sort) != 1L) {
    stop("sort must be a single logical value.")
  }
  if (!is.logical(decreasing) || length(decreasing) != 1L) {
    stop("decreasing must be a single logical value.")
  }
  if (!is.logical(return_data) || length(return_data) != 1L) {
    stop("return_data must be a single logical value.")
  }

  plot_df <- .GGMNIRA_plot_standardize(
    tab = x,
    result_type = result_type,
    node_col = node_col,
    kl_col = kl_col
  )

  if (isTRUE(sort)) {
    ord <- order(plot_df$value, decreasing = decreasing, na.last = TRUE)
    plot_df <- plot_df[ord, , drop = FALSE]
  }

  if (!is.null(kl_threshold)) {
    plot_df$significant <- plot_df$value >= kl_threshold
  } else if (!is.null(manipulation_I) && "required_manipulation_I" %in% names(plot_df)) {
    plot_df$significant <- is.finite(plot_df$required_manipulation_I) &
      plot_df$required_manipulation_I <= manipulation_I
  } else {
    plot_df$significant <- FALSE
  }

  plot_df <- data.frame(
    id = c("__GGMNIRA_original__", plot_df$id),
    label = c(original_label, plot_df$label),
    value = c(original_score, plot_df$value),
    entry_type = c("original", rep("manipulated", nrow(plot_df))),
    significant = c(FALSE, plot_df$significant),
    stringsAsFactors = FALSE
  )

  y_vals <- plot_df$value
  y_rng <- range(y_vals, na.rm = TRUE)
  y_span <- diff(y_rng)
  if (!is.finite(y_span) || y_span == 0) {
    y_span <- max(abs(y_vals), na.rm = TRUE)
    if (!is.finite(y_span) || y_span == 0) y_span <- 1
  }
  star_offset <- 0.06 * y_span

  plot_df$sig_label <- ifelse(isTRUE(show_significance) & plot_df$significant, sig_symbol, "")
  plot_df$sig_y <- ifelse(plot_df$value >= 0, plot_df$value + star_offset, plot_df$value - star_offset)

  plot_df$id_factor <- factor(plot_df$id, levels = plot_df$id)
  axis_labels <- plot_df$label
  names(axis_labels) <- plot_df$id

  if (is.null(xlab)) {
    xlab <- switch(
      result_type,
      node_joint = "Node of which the conditional mean is altered",
      cross_marginal = "Source node of which the conditional mean is altered",
      construct_joint = "Construct of which the conditional mean is altered"
    )
  }

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = id_factor, y = value, group = 1)
  ) +
    ggplot2::geom_line(linewidth = 1.1, color = line_col) +
    ggplot2::geom_point(size = 2.8, color = point_col) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(color = grid_col, linewidth = 0.6),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    ) +
    ggplot2::labs(x = xlab, y = ylab) +
    ggplot2::scale_x_discrete(labels = axis_labels)

  if (isTRUE(show_threshold_line) && !is.null(kl_threshold)) {
    p <- p + ggplot2::geom_hline(
      yintercept = kl_threshold,
      color = threshold_line_col,
      linetype = threshold_line_type,
      linewidth = 0.8
    )
  }

  if (isTRUE(show_significance) && any(plot_df$significant, na.rm = TRUE)) {
    p <- p + ggplot2::geom_text(
      data = plot_df[plot_df$significant, , drop = FALSE],
      ggplot2::aes(x = id_factor, y = sig_y, label = sig_label),
      inherit.aes = FALSE,
      size = 6,
      vjust = 0
    )
  }

  if (isTRUE(return_data)) return(list(plot = p, data = plot_df))
  p
}
