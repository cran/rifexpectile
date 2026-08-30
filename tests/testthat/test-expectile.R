test_that("alpha = 0.5 recovers the sample mean", {
  set.seed(1)
  y <- rnorm(500, mean = 10, sd = 2)
  expect_equal(rif_expectile_fit(y, 0.5), mean(y), tolerance = 1e-8)
})

test_that("weighted alpha = 0.5 recovers the weighted mean", {
  set.seed(2)
  y <- rnorm(500, mean = 5, sd = 1)
  w <- runif(500, 0.5, 2)
  expect_equal(rif_expectile_fit(y, 0.5, w = w),
               stats::weighted.mean(y, w), tolerance = 1e-8)
})

test_that("expectile is monotone increasing in alpha", {
  set.seed(3)
  y <- rlnorm(1000)
  grid <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  e <- rif_expectile_grid(y, grid)
  expect_true(all(diff(e) > 0))
})

test_that("invalid alpha is rejected", {
  y <- rnorm(100)
  expect_error(rif_expectile_fit(y, 0), "between 0 and 1")
  expect_error(rif_expectile_fit(y, 1), "between 0 and 1")
  expect_error(rif_expectile_fit(y, 1.5), "between 0 and 1")
})

test_that("non-numeric input is rejected", {
  expect_error(rif_expectile_fit(letters, 0.5), "must be numeric")
})

test_that("mean(RIF) equals the sample expectile exactly", {
  set.seed(4)
  y <- rlnorm(800)
  for (a in c(0.1, 0.3, 0.5, 0.7, 0.9)) {
    e_a <- rif_expectile_fit(y, a)
    r <- rif_expectile(y, e_a, a)
    expect_equal(mean(r), e_a, tolerance = 1e-8)
  }
})
