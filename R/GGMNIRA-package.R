#' GGMNIRA: Gaussian Graphical Model-Based NodeIdentifyR Algorithm
#'
#' @keywords internal
#' @importFrom stats cor qchisq quantile sd
#' @importFrom utils head
#' @importFrom rlang .data
"_PACKAGE"

utils::globalVariables(c(
  "id_factor",
  "value",
  "sig_y",
  "sig_label",
  "id1",
  "id2",
  "fill",
  "label"
))
