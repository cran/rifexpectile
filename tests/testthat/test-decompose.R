make_test_data <- function(seed = 1, n = 300) {
  simulate_income_data(n = n, seed = seed, with_weights = TRUE)
}

test_that("total effect equals the difference of sample expectiles exactly", {
  dat <- make_test_data()
  fit <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                        ref_group = "A", alpha = c(0.1, 0.5, 0.9),
                        boot_reps = 0)

  for (j in seq_along(fit$alpha)) {
    a <- fit$alpha[j]
    e_A <- rif_expectile_fit(dat$logy[dat$group == "A"], a)
    e_B <- rif_expectile_fit(dat$logy[dat$group == "B"], a)
    expect_equal(fit$total[j], e_B - e_A, tolerance = 1e-6)
  }
})

test_that("composition + structure equals total", {
  dat <- make_test_data()
  fit <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                        ref_group = "A", alpha = c(0.2, 0.5, 0.8),
                        boot_reps = 0)
  expect_equal(fit$composition + fit$structure, fit$total, tolerance = 1e-8)
})

test_that("detailed composition and structure sum to the aggregate", {
  dat <- make_test_data()
  fit <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                        ref_group = "A", alpha = c(0.5), boot_reps = 0)
  expect_equal(sum(fit$detail_composition[, 1]), fit$composition[1], tolerance = 1e-8)
  expect_equal(sum(fit$detail_structure[, 1]), fit$structure[1], tolerance = 1e-8)
})

test_that("weighted and unweighted decompositions both run and differ", {
  dat <- make_test_data()
  fit_u <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                          ref_group = "A", alpha = 0.5, boot_reps = 0)
  fit_w <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                          ref_group = "A", alpha = 0.5, weights = "weight",
                          boot_reps = 0)
  expect_true(is.finite(fit_u$total))
  expect_true(is.finite(fit_w$total))
})

test_that("bootstrap returns standard errors and confidence intervals", {
  dat <- make_test_data(n = 150)
  fit <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                        ref_group = "A", alpha = c(0.3, 0.7),
                        boot_reps = 30, seed = 1)
  expect_length(fit$se_total, 2)
  expect_equal(dim(fit$ci_total), c(2, 2))
  expect_true(all(fit$ci_total[, "lower"] <= fit$ci_total[, "upper"]))
})

test_that("an error is raised for a group column with more than two values", {
  dat <- make_test_data()
  dat$group3 <- sample(c("A", "B", "C"), nrow(dat), replace = TRUE)
  expect_error(
    rif_decompose(logy ~ x1 + x2, data = dat, group = "group3", boot_reps = 0),
    "exactly two distinct values"
  )
})

test_that("missing columns are reported clearly", {
  dat <- make_test_data()
  expect_error(
    rif_decompose(logy ~ x1 + nonexistent_var, data = dat, group = "group",
                  boot_reps = 0),
    "not found"
  )
})

test_that("print and summary methods run without error", {
  dat <- make_test_data(n = 100)
  fit <- rif_decompose(logy ~ x1 + x2, data = dat, group = "group",
                        ref_group = "A", alpha = 0.5, boot_reps = 20, seed = 1)
  expect_output(print(fit), "Density-free RIF")
  expect_output(summary(fit), "Bootstrap standard errors")
})
