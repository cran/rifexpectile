#' Sample expectile via iteratively reweighted least squares
#'
#' Computes the sample \eqn{\alpha}-expectile of a numeric vector by
#' iteratively reweighted least squares (IRLS), the standard algorithm for
#' the asymmetric least-squares problem of Newey and Powell (1987).
#'
#' The \eqn{\alpha}-expectile \eqn{e_\alpha} of a random variable \eqn{Y} is
#' defined as the unique solution to the asymmetric least-squares
#' minimization problem
#' \deqn{e_\alpha = \arg\min_t \, E\left[ |\alpha - 1\{Y < t\}| (Y - t)^2 \right].}
#' Differentiating and setting the first-order condition to zero gives an
#' estimating equation solved here by IRLS: starting from the sample mean,
#' each iteration recomputes asymmetric weights
#' \eqn{w_i = |\alpha - 1\{y_i < \hat e\}|} and updates
#' \eqn{\hat e \leftarrow \sum w_i y_i / \sum w_i} until convergence.
#'
#' @param y Numeric vector of observations.
#' @param alpha Numeric scalar in \eqn{(0,1)}, the expectile level.
#'   \code{alpha = 0.5} recovers the sample mean exactly.
#' @param w Optional numeric vector of nonnegative sampling weights, the
#'   same length as \code{y}. If \code{NULL} (the default), all
#'   observations are equally weighted.
#' @param tol Convergence tolerance on successive iterates. Default
#'   \code{1e-10}.
#' @param maxit Maximum number of IRLS iterations. Default \code{500}.
#'
#' @return A numeric scalar, the estimated \eqn{\alpha}-expectile.
#'
#' @references
#' Newey, W. K. and Powell, J. L. (1987). Asymmetric least squares
#' estimation and testing. \emph{Econometrica}, 55(4), 819-847.
#'
#' @examples
#' set.seed(1)
#' y <- rlnorm(1000)
#' rif_expectile_fit(y, 0.5)          # approximately mean(y)
#' rif_expectile_fit(y, 0.9)          # upper-tail location
#'
#' @export
rif_expectile_fit <- function(y, alpha, w = NULL, tol = 1e-10, maxit = 500) {
  if (!is.numeric(y)) stop("'y' must be numeric.")
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a single number strictly between 0 and 1.")
  }
  keep <- is.finite(y)
  y <- y[keep]
  if (length(y) == 0L) stop("'y' has no finite observations.")

  if (is.null(w)) {
    w <- rep(1, length(y))
  } else {
    if (length(w) != length(keep)) {
      stop("'w' must have the same length as 'y'.")
    }
    w <- w[keep]
    if (any(w < 0, na.rm = TRUE)) stop("'w' must be nonnegative.")
  }

  eta <- stats::weighted.mean(y, w)
  for (it in seq_len(maxit)) {
    tau <- abs(alpha - as.numeric(y < eta))
    ww <- tau * w
    eta_new <- sum(ww * y) / sum(ww)
    if (abs(eta_new - eta) < tol) {
      eta <- eta_new
      break
    }
    eta <- eta_new
  }
  eta
}

#' Vectorized sample expectiles over a grid of levels
#'
#' Convenience wrapper computing \code{\link{rif_expectile_fit}} at several
#' expectile levels.
#'
#' @param y Numeric vector of observations.
#' @param alpha Numeric vector of expectile levels in \eqn{(0,1)}.
#' @param w Optional numeric vector of sampling weights (see
#'   \code{\link{rif_expectile_fit}}).
#' @param ... Additional arguments passed to \code{\link{rif_expectile_fit}}.
#'
#' @return A named numeric vector of estimated expectiles, one per element
#'   of \code{alpha}.
#'
#' @examples
#' set.seed(1)
#' y <- rlnorm(1000)
#' rif_expectile_grid(y, c(0.1, 0.5, 0.9))
#'
#' @export
rif_expectile_grid <- function(y, alpha, w = NULL, ...) {
  out <- vapply(alpha, function(a) rif_expectile_fit(y, a, w = w, ...), numeric(1))
  names(out) <- alpha
  out
}
