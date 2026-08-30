#' Closed-form recentered influence function for the expectile
#'
#' Constructs the recentered influence function (RIF) of the
#' \eqn{\alpha}-expectile at each observation, using the closed-form
#' expression that depends only on primitive moments of the outcome and
#' requires no density estimation.
#'
#' The population influence function of the \eqn{\alpha}-expectile is
#' \deqn{\mathrm{IF}(y; e_\alpha, F_Y) = \frac{|\alpha - 1\{y < e_\alpha\}|(y - e_\alpha)}{E\left[|\alpha - 1\{Y < e_\alpha\}|\right]},}
#' and the recentered influence function is
#' \eqn{\mathrm{RIF}(y; e_\alpha, F_Y) = e_\alpha + \mathrm{IF}(y; e_\alpha, F_Y)}.
#' The empirical RIF used here replaces population quantities with their
#' weighted sample analogues. By construction, and unlike the quantile RIF,
#' this expression never requires an estimated density: the denominator is
#' a sample average of an asymmetric 0/1-type weight, not a density
#' evaluation. When \code{y} and \code{e_alpha} come from the same sample
#' with the same weights, and an intercept is included in any subsequent
#' regression of the RIF on covariates, the sample mean of the returned
#' vector equals \code{e_alpha} exactly (a finite-sample identity, not an
#' asymptotic approximation); see the package vignette for a numerical
#' illustration of this identity and its consequence for two-sample
#' decompositions.
#'
#' @param y Numeric vector of observations.
#' @param e_alpha Numeric scalar, typically the output of
#'   \code{\link{rif_expectile_fit}} applied to the same \code{y} (and the
#'   same weights, if any).
#' @param alpha Numeric scalar in \eqn{(0,1)}, the expectile level.
#' @param w Optional numeric vector of sampling weights, the same length as
#'   \code{y}. If \code{NULL} (the default), all observations are equally
#'   weighted.
#'
#' @return A numeric vector of the same length as \code{y} (after removing
#'   non-finite entries), the recentered influence function evaluated at
#'   each observation.
#'
#' @seealso \code{\link{rif_expectile_fit}}, \code{\link{rif_decompose}}
#'
#' @examples
#' set.seed(1)
#' y <- rlnorm(1000)
#' e50 <- rif_expectile_fit(y, 0.5)
#' r <- rif_expectile(y, e50, 0.5)
#' mean(r) - e50  # approximately 0, exactly 0 up to floating point
#'
#' @export
rif_expectile <- function(y, e_alpha, alpha, w = NULL) {
  if (!is.numeric(y)) stop("'y' must be numeric.")
  keep <- is.finite(y)
  y <- y[keep]
  if (is.null(w)) {
    w <- rep(1, length(y))
  } else {
    w <- w[keep]
  }
  tau <- abs(alpha - as.numeric(y < e_alpha))
  denom <- stats::weighted.mean(tau, w)
  denom <- max(denom, .Machine$double.eps)
  e_alpha + tau * (y - e_alpha) / denom
}
