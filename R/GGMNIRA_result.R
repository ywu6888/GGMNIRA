#' Extract compact final result tables from GGM_NIRA output
#'
#' @param x A result object returned by GGM_NIRA.
#' @param result_type Character. One of "node_joint", "cross_marginal", or
#'   "construct_joint". The default is "node_joint".
#' @param source_construct Optional source construct filter for
#'   result_type = "cross_marginal".
#' @param target_construct Optional target construct filter for
#'   result_type = "cross_marginal".
#' @param sort Logical. If TRUE, rows are sorted by the relevant KL column.
#' @param decreasing Logical. Sorting direction for the relevant KL column.
#' @param digits Optional number of digits for rounding numeric columns.
#'
#' @returns A compact data frame containing only final result columns. The KL column is named KL for all result types.
#'
#' @export
GGMNIRA_result <- function(x,
                           result_type = c("node_joint", "cross_marginal", "construct_joint"),
                           source_construct = NULL,
                           target_construct = NULL,
                           sort = TRUE,
                           decreasing = TRUE,
                           digits = NULL) {
  result_type <- match.arg(result_type)

  if (!is.logical(sort) || length(sort) != 1L) {
    stop("sort must be a single logical value.")
  }
  if (!is.logical(decreasing) || length(decreasing) != 1L) {
    stop("decreasing must be a single logical value.")
  }
  if (!is.null(source_construct) && (!is.character(source_construct) || length(source_construct) != 1L || is.na(source_construct) || source_construct == "")) {
    stop("source_construct must be NULL or a single non-empty character value.")
  }
  if (!is.null(target_construct) && (!is.character(target_construct) || length(target_construct) != 1L || is.na(target_construct) || target_construct == "")) {
    stop("target_construct must be NULL or a single non-empty character value.")
  }

  is_single <- inherits(x, "GGM_NIRA_single")
  is_multi <- inherits(x, "GGM_NIRA_multi")

  if (!is_single && !is_multi) {
    stop("x must be an object returned by GGM_NIRA.")
  }

  if (is_single && result_type != "node_joint") {
    stop("Single-construct GGM_NIRA output only supports result_type = 'node_joint'.")
  }

  if (result_type == "node_joint") {
    if (is_single) {
      details <- attr(x, "details")
      if (!is.null(details) && !is.null(details$node_level_full_network)) {
        out <- .GGMNIRA_compact_node(details$node_level_full_network)
      } else {
        out <- .GGMNIRA_compact_node(as.data.frame(x))
      }
    } else {
      if (!is.null(x$details) && !is.null(x$details$node_level_full_network)) {
        out <- .GGMNIRA_compact_node(x$details$node_level_full_network)
      } else {
        out <- .GGMNIRA_compact_node(x$node_level_full_network)
      }
    }

    out <- .GGMNIRA_sort_by(out, "KL", sort = sort, decreasing = decreasing)
    out <- .GGMNIRA_round_numeric(out, digits = digits)
    return(out)
  }

  if (result_type == "cross_marginal") {
    if (!is.null(x$details) && !is.null(x$details$target_construct_marginal)) {
      tbl <- x$details$target_construct_marginal
    } else {
      tbl <- x$target_construct_marginal
    }

    if (!is.null(source_construct) && "source_construct" %in% names(tbl)) {
      tbl <- tbl[tbl$source_construct == source_construct, , drop = FALSE]
    }
    if (!is.null(target_construct) && "target_construct" %in% names(tbl)) {
      tbl <- tbl[tbl$target_construct == target_construct, , drop = FALSE]
    }
    if ("relation_type" %in% names(tbl)) {
      tbl <- tbl[tbl$relation_type == "cross_construct_marginal", , drop = FALSE]
    }

    out <- .GGMNIRA_compact_target(tbl)
    out <- .GGMNIRA_sort_by(out, "KL", sort = sort, decreasing = decreasing)
    out <- .GGMNIRA_round_numeric(out, digits = digits)
    return(out)
  }

  if (result_type == "construct_joint") {
    if (!is.null(x$details) && !is.null(x$details$construct_level_joint_network)) {
      out <- .GGMNIRA_compact_construct(x$details$construct_level_joint_network)
    } else {
      out <- .GGMNIRA_compact_construct(x$construct_level_joint_network)
    }

    out <- .GGMNIRA_sort_by(out, "KL", sort = sort, decreasing = decreasing)
    out <- .GGMNIRA_round_numeric(out, digits = digits)
    return(out)
  }
}


#' Print a Multi-Construct GGM_NIRA Object
#'
#' Prints a brief summary of a multi-construct GGM_NIRA result object.
#'
#' @param x An object of class `GGM_NIRA_multi`.
#' @param ... Additional arguments, currently unused.
#'
#' @return Invisibly returns `x`.
#'
#' @export
print.GGM_NIRA_multi <- function(x, ...) {
  cat("GGM_NIRA multi-construct result\n")
  cat("Mode:", x$mode, "\n")
  cat("Applied integer manipulation intensity used:", x$manipulation_I_used, "\n")
  cat("Result type:", x$result_type, "\n")
  cat("Result label:", x$result_type_label, "\n")
  cat("Constructs:", paste(x$constructs, collapse = ", "), "\n")
  cat("\nCompact result extraction:\n")
  cat("  GGMNIRA_result(x)\n")
  cat("  GGMNIRA_result(x, result_type = 'cross_marginal')\n")
  cat("  GGMNIRA_result(x, result_type = 'construct_joint')\n")
  invisible(x)
}

#' Print a Single-Construct GGM_NIRA Object
#'
#' Prints a brief summary of a single-construct GGM_NIRA result object.
#'
#' @param x An object of class `GGM_NIRA_single`.
#' @param ... Additional arguments, currently unused.
#'
#' @return Invisibly returns `x`.
#'
#' @export
print.GGM_NIRA_single <- function(x, ...) {
  cat("GGM_NIRA single-construct result\n")
  cat("Mode:", attr(x, "mode"), "\n")
  cat("Applied integer manipulation intensity used:", attr(x, "manipulation_I_used"), "\n")
  cat("Result type:", attr(x, "result_type"), "\n")
  cat("Result label:", attr(x, "result_type_label"), "\n\n")
  print.data.frame(as.data.frame(x), ...)
  invisible(x)
}
