#' Simulate two-group income data for examples and testing
#'
#' Generates a synthetic two-group data set with a log-normal outcome and
#' covariates, group-specific coefficients, and (optionally) sampling
#' weights, for use in examples, tests, and the package vignette. No real
#' or proprietary data are used or required anywhere in this package.
#'
#' The outcome is generated as
#' \deqn{\log y_i = \beta_{0,g} + \beta_{1,g} x_{1i} + \beta_{2,g} x_{2i} + \varepsilon_i,}
#' with group-specific intercepts and slopes controlled by \code{shift} and
#' \code{group_diff}, and \eqn{\varepsilon_i} drawn from a normal
#' distribution with standard deviation \code{sd}, so that \eqn{y_i} is
#' log-normal within each group and each covariate combination.
#'
#' @param n Integer, number of observations per group. Default \code{1000}.
#' @param group_diff Numeric scalar controlling how much the two groups'
#'   slope on \code{x1} differs (a stylized "returns" shift analogous to a
#'   structure effect). Default \code{0.15}.
#' @param shift Numeric scalar added to the second group's intercept (a
#'   stylized aggregate shift). Default \code{0.3}.
#' @param sd Standard deviation of the residual on the log scale. Default
#'   \code{0.4}.
#' @param with_weights Logical; if \code{TRUE} (the default), a
#'   \code{weight} column is included, drawn to be mildly correlated with
#'   \code{x2} so that weighted and unweighted decompositions can differ,
#'   mimicking a stylized survey design effect.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A data frame with columns \code{group} (a two-level factor,
#'   \code{"A"} and \code{"B"}), \code{y} (the level of the outcome),
#'   \code{logy} (its log), \code{x1} (a continuous covariate), \code{x2}
#'   (a binary covariate), and, if \code{with_weights = TRUE}, \code{weight}.
#'
#' @examples
#' dat <- simulate_income_data(n = 300, seed = 1)
#' fit <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
#'                       ref_group = "A", boot_reps = 50, seed = 2)
#' print(fit)
#'
#' @export
simulate_income_data <- function(n = 1000, group_diff = 0.15, shift = 0.3,
                                  sd = 0.4, with_weights = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  group <- factor(rep(c("A", "B"), each = n), levels = c("A", "B"))
  x1 <- stats::rnorm(2 * n)
  x2 <- stats::rbinom(2 * n, size = 1, prob = 0.4)

  beta0 <- ifelse(group == "A", 8.0, 8.0 + shift)
  beta1 <- ifelse(group == "A", 0.30, 0.30 + group_diff)
  beta2 <- 0.20

  logy <- beta0 + beta1 * x1 + beta2 * x2 + stats::rnorm(2 * n, sd = sd)
  y <- exp(logy)

  out <- data.frame(group = group, y = y, logy = logy, x1 = x1, x2 = x2)

  if (with_weights) {
    # Mildly informative weights, correlated with x2, so that weighted and
    # unweighted decompositions can differ (as in real survey applications).
    raw_w <- exp(0.3 * x2 + stats::rnorm(2 * n, sd = 0.2))
    out$weight <- raw_w / mean(raw_w)
  }

  out
}
