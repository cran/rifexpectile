#' Two-sample RIF-Oaxaca-Blinder decomposition of unconditional expectiles
#'
#' Decomposes the gap in the \eqn{\alpha}-expectile of an outcome between
#' two groups into a composition (endowment) effect and a structure
#' (coefficient) effect, at each of a grid of expectile levels, using the
#' density-free expectile RIF of \code{\link{rif_expectile}} embedded in a
#' standard two-fold Oaxaca-Blinder decomposition.
#'
#' For each group \eqn{g \in \{A, B\}} and expectile level \eqn{\alpha}, the
#' \eqn{\alpha}-expectile is estimated by \code{\link{rif_expectile_fit}},
#' the recentered influence function is constructed by
#' \code{\link{rif_expectile}}, and a linear regression of the RIF on the
#' covariates in \code{formula} (including an intercept) is estimated by
#' (weighted) least squares. Writing \eqn{\bar X_g} for the sample mean
#' covariate vector and \eqn{\hat\beta_{g,\alpha}} for the estimated
#' coefficients in group \eqn{g}, with group \code{B} as the reference
#' group, the two-fold decomposition is
#' \deqn{\underbrace{\hat e_{A,\alpha} - \hat e_{B,\alpha}}_{\text{Total}}
#' = \underbrace{(\bar X_A - \bar X_B)'\hat\beta_{B,\alpha}}_{\text{Composition}}
#' + \underbrace{\bar X_A'(\hat\beta_{A,\alpha} - \hat\beta_{B,\alpha})}_{\text{Structure}}.}
#' Because an intercept is included, the Total term above coincides exactly
#' (to floating-point precision, not only asymptotically) with the
#' difference of the two sample expectiles; see the package vignette for a
#' demonstration and discussion.
#'
#' @param formula A formula of the form \code{y ~ x1 + x2 + ...} giving the
#'   outcome and covariates. An intercept is always included.
#' @param data A data frame containing the outcome, covariates, group
#'   indicator, and (optionally) weights, for both groups.
#' @param group A string naming the column of \code{data} identifying group
#'   membership. Must have exactly two distinct values.
#' @param ref_group The value of \code{group} to use as the reference group
#'   \code{B} (whose coefficients are used for the composition term). If
#'   \code{NULL} (the default), the first value in
#'   \code{sort(unique(data[[group]]))} is used.
#' @param alpha Numeric vector of expectile levels in \eqn{(0,1)} at which
#'   to compute the decomposition. Default \code{seq(0.1, 0.9, by = 0.1)}.
#' @param weights Optional string naming a column of \code{data} with
#'   nonnegative sampling weights. If \code{NULL} (the default), the
#'   decomposition is unweighted.
#' @param boot_reps Integer, number of bootstrap replications for standard
#'   errors and confidence intervals, stratified by group (each replication
#'   resamples \eqn{n_A} observations from group A and \eqn{n_B} from group
#'   B, with replacement). Default \code{200}. Set to \code{0} to skip
#'   bootstrap inference (point estimates only, computed much faster).
#' @param conf_level Confidence level for the bootstrap percentile
#'   intervals. Default \code{0.95}.
#' @param seed Optional integer seed for the bootstrap random number
#'   generator, for reproducibility.
#'
#' @return An object of class \code{"rifdecomp"}, a list with components:
#' \describe{
#'   \item{alpha}{The grid of expectile levels used.}
#'   \item{total, composition, structure}{Numeric vectors (one entry per
#'     value of \code{alpha}) of the aggregate total, composition, and
#'     structure effects.}
#'   \item{se_total, se_composition, se_structure}{Bootstrap standard
#'     errors, or \code{NULL} if \code{boot_reps = 0}.}
#'   \item{ci_total, ci_composition, ci_structure}{Two-column matrices of
#'     bootstrap percentile confidence interval bounds, or \code{NULL} if
#'     \code{boot_reps = 0}.}
#'   \item{beta_ref, beta_other}{Matrices of covariate-level regression
#'     coefficients (rows = covariates including the intercept, columns =
#'     \code{alpha} grid) for the reference and comparison groups.}
#'   \item{detail_composition, detail_structure}{Matrices of covariate-level
#'     composition and structure contributions (same layout as
#'     \code{beta_ref}), so that each column sums to the corresponding
#'     aggregate \code{composition}/\code{structure} entry.}
#'   \item{group_labels}{The two group values, in (other, reference) order.}
#'   \item{call}{The matched call.}
#' }
#'
#' @examples
#' set.seed(42)
#' n <- 500
#' dat <- data.frame(
#'   grp = rep(c("2000", "2010"), each = n),
#'   x1  = rnorm(2 * n),
#'   x2  = rbinom(2 * n, 1, 0.4)
#' )
#' dat$y <- with(dat, 1 + 0.5 * x1 + 0.3 * x2 +
#'                 0.2 * (grp == "2010") * x1 + rnorm(2 * n, sd = 0.5))
#' fit <- rif_decompose(y ~ x1 + x2, data = dat, group = "grp",
#'                       ref_group = "2000", alpha = c(0.1, 0.5, 0.9),
#'                       boot_reps = 50, seed = 1)
#' print(fit)
#'
#' @export
rif_decompose <- function(formula, data, group, ref_group = NULL,
                           alpha = seq(0.1, 0.9, by = 0.1),
                           weights = NULL, boot_reps = 200,
                           conf_level = 0.95, seed = NULL) {

  cl <- match.call()

  if (!is.data.frame(data)) stop("'data' must be a data frame.")
  if (!group %in% names(data)) stop("'group' column not found in 'data'.")
  data[[group]] <- as.character(data[[group]])
  gvals <- sort(unique(data[[group]]))
  if (length(gvals) != 2L) {
    stop("'group' must have exactly two distinct values; found ",
         length(gvals), ".")
  }
  if (is.null(ref_group)) ref_group <- gvals[1]
  ref_group <- as.character(ref_group)
  if (!ref_group %in% gvals) stop("'ref_group' is not one of the values of 'group'.")
  other_group <- gvals[gvals != ref_group]

  if (any(alpha <= 0 | alpha >= 1)) {
    stop("All values of 'alpha' must be strictly between 0 and 1.")
  }

  form_vars <- all.vars(formula)
  needed_cols <- unique(c(form_vars, group))
  if (!is.null(weights)) needed_cols <- c(needed_cols, weights)
  missing_cols <- setdiff(needed_cols, names(data))
  if (length(missing_cols) > 0L) {
    stop("Column(s) not found in 'data': ", paste(missing_cols, collapse = ", "))
  }
  complete <- stats::complete.cases(data[, needed_cols, drop = FALSE])
  if (!all(complete)) {
    data <- data[complete, , drop = FALSE]
  }

  yname  <- form_vars[1]
  y_full <- data[[yname]]
  Xall   <- stats::model.matrix(formula, data = data)  # includes intercept
  grp_full <- data[[group]]
  w_full <- if (is.null(weights)) rep(1, nrow(data)) else data[[weights]]
  if (!is.null(weights) && any(w_full < 0, na.rm = TRUE)) {
    stop("Weights column '", weights, "' contains negative values.")
  }

  idx_ref   <- which(grp_full == ref_group)
  idx_other <- which(grp_full == other_group)

  Xref   <- Xall[idx_ref, , drop = FALSE]
  Xother <- Xall[idx_other, , drop = FALSE]
  yref   <- y_full[idx_ref]
  yother <- y_full[idx_other]
  wref   <- w_full[idx_ref]
  wother <- w_full[idx_other]

  covnames <- colnames(Xall)
  K <- length(covnames)
  nA <- length(idx_other)  # "A" = other/comparison group
  nB <- length(idx_ref)    # "B" = reference group

  .fit_one <- function(y, X, w, a) {
    e_a <- rif_expectile_fit(y, a, w = w)
    r   <- rif_expectile(y, e_a, a, w = w)
    sw  <- sqrt(w)
    Xw  <- X * sw
    rw  <- r * sw
    beta <- as.numeric(stats::.lm.fit(Xw, rw)$coefficients)
    xbar <- as.numeric(colSums(X * w) / sum(w))
    list(e = e_a, beta = beta, xbar = xbar)
  }

  n_a <- length(alpha)
  total <- composition <- structure_eff <- numeric(n_a)
  beta_ref_mat <- beta_other_mat <- matrix(NA_real_, K, n_a, dimnames = list(covnames, alpha))
  detail_comp  <- detail_struc  <- matrix(NA_real_, K, n_a, dimnames = list(covnames, alpha))

  for (j in seq_len(n_a)) {
    a <- alpha[j]
    fit_ref   <- .fit_one(yref, Xref, wref, a)
    fit_other <- .fit_one(yother, Xother, wother, a)

    comp_k  <- (fit_other$xbar - fit_ref$xbar) * fit_ref$beta
    struc_k <- fit_other$xbar * (fit_other$beta - fit_ref$beta)

    beta_ref_mat[, j]   <- fit_ref$beta
    beta_other_mat[, j] <- fit_other$beta
    detail_comp[, j]    <- comp_k
    detail_struc[, j]   <- struc_k

    composition[j]   <- sum(comp_k)
    structure_eff[j] <- sum(struc_k)
    total[j]         <- fit_other$e - fit_ref$e
  }

  se_total <- se_comp <- se_struc <- NULL
  ci_total <- ci_comp <- ci_struc <- NULL

  if (boot_reps > 0) {
    if (!is.null(seed)) set.seed(seed)
    boot_total <- boot_comp <- boot_struc <- matrix(NA_real_, boot_reps, n_a)
    for (b in seq_len(boot_reps)) {
      bi_ref   <- sample(seq_len(nB), nB, replace = TRUE)
      bi_other <- sample(seq_len(nA), nA, replace = TRUE)
      for (j in seq_len(n_a)) {
        a <- alpha[j]
        fr <- .fit_one(yref[bi_ref], Xref[bi_ref, , drop = FALSE], wref[bi_ref], a)
        fo <- .fit_one(yother[bi_other], Xother[bi_other, , drop = FALSE], wother[bi_other], a)
        boot_comp[b, j]  <- sum((fo$xbar - fr$xbar) * fr$beta)
        boot_struc[b, j] <- sum(fo$xbar * (fo$beta - fr$beta))
        boot_total[b, j] <- fo$e - fr$e
      }
    }
    alpha_ci <- (1 - conf_level) / 2
    qfun <- function(m) apply(m, 2, stats::quantile, probs = c(alpha_ci, 1 - alpha_ci), na.rm = TRUE)

    se_total <- apply(boot_total, 2, stats::sd, na.rm = TRUE)
    se_comp  <- apply(boot_comp,  2, stats::sd, na.rm = TRUE)
    se_struc <- apply(boot_struc, 2, stats::sd, na.rm = TRUE)
    ci_total <- t(qfun(boot_total))
    ci_comp  <- t(qfun(boot_comp))
    ci_struc <- t(qfun(boot_struc))
    colnames(ci_total) <- colnames(ci_comp) <- colnames(ci_struc) <- c("lower", "upper")
  }

  structure(
    list(
      alpha = alpha,
      total = total, composition = composition, structure = structure_eff,
      se_total = se_total, se_composition = se_comp, se_structure = se_struc,
      ci_total = ci_total, ci_composition = ci_comp, ci_structure = ci_struc,
      beta_ref = beta_ref_mat, beta_other = beta_other_mat,
      detail_composition = detail_comp, detail_structure = detail_struc,
      group_labels = c(other = other_group, reference = ref_group),
      n = c(reference = nB, other = nA),
      boot_reps = boot_reps,
      call = cl
    ),
    class = "rifdecomp"
  )
}

#' @export
print.rifdecomp <- function(x, digits = 4, ...) {
  cat("Density-free RIF-Oaxaca-Blinder decomposition of unconditional expectiles\n")
  cat(sprintf("Groups: '%s' (reference) vs. '%s'  (n = %d vs. %d)\n",
              x$group_labels["reference"], x$group_labels["other"],
              x$n["reference"], x$n["other"]))
  cat(sprintf("Bootstrap replications: %d\n\n", x$boot_reps))
  tab <- data.frame(
    alpha = x$alpha,
    total = round(x$total, digits),
    composition = round(x$composition, digits),
    structure = round(x$structure, digits)
  )
  print(tab, row.names = FALSE)
  invisible(x)
}

#' @export
summary.rifdecomp <- function(object, digits = 4, ...) {
  print(object, digits = digits, ...)
  if (object$boot_reps > 0) {
    cat("\nBootstrap standard errors:\n")
    tab <- data.frame(
      alpha = object$alpha,
      se_total = round(object$se_total, digits),
      se_composition = round(object$se_composition, digits),
      se_structure = round(object$se_structure, digits)
    )
    print(tab, row.names = FALSE)
  }
  invisible(object)
}


#' Plot a density-free RIF decomposition
#'
#' Plots the total, composition, and structure effects across the grid of
#' expectile levels, with bootstrap confidence bands if available.
#'
#' @param x An object of class \code{"rifdecomp"}, as returned by
#'   \code{\link{rif_decompose}}.
#' @param which One of \code{"total"}, \code{"composition"}, or
#'   \code{"structure"}, the component to plot.
#' @param ... Additional arguments passed to \code{\link[graphics]{plot}}.
#'
#' @return Invisibly returns \code{x} (the input \code{"rifdecomp"} object,
#'   unmodified). Called primarily for its side effect of producing a plot
#'   on the current graphics device.
#'
#' @export
plot.rifdecomp <- function(x, which = c("total", "composition", "structure"), ...) {
  which <- match.arg(which)
  y  <- x[[which]]
  ci_name <- paste0("ci_", which)
  
  graphics::plot(x$alpha, y, type = "b", pch = 19,
                 xlab = expression(alpha), ylab = which,
                 main = paste("RIF decomposition:", which,
                              "effect,", x$group_labels["other"], "vs.",
                              x$group_labels["reference"]),
                 ylim = if (!is.null(x[[ci_name]])) range(c(y, x[[ci_name]])) else range(y),
                 ...)
  graphics::abline(h = 0, lty = 2, col = "grey50")
  if (!is.null(x[[ci_name]])) {
    graphics::lines(x$alpha, x[[ci_name]][, "lower"], lty = 3)
    graphics::lines(x$alpha, x[[ci_name]][, "upper"], lty = 3)
  }
  invisible(x)
}
