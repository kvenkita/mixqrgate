## Label-switching: order components by a fixed rule (Wu & Yao Thm 2.1). -------

#' Permutation that orders components by slope (default) or intercept.
#' @keywords internal
order_components <- function(beta, label_order = "slope") {
  if (identical(label_order, "intercept") || nrow(beta) < 2L) {
    key <- beta[1, ]
  } else {
    key <- beta[2, ]                 # first slope coordinate
  }
  order(key)
}
