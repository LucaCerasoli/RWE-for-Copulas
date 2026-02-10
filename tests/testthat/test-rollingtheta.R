rt <- function(...) suppressMessages(rollingtheta(...))

test_that("rollingtheta validates inputs", {
  expect_error(rt("nope", "Clayton", 5), "coercible to a numeric")
  expect_error(rt(matrix(1:10, ncol = 1), "Clayton", 5), "at least bivariate")
  expect_error(rt(matrix(rnorm(20), ncol = 2), "BadCopula", 5), "not been added")
  expect_error(rt(matrix(rnorm(20), ncol = 2), "Clayton", 1), "`window` >= 2")
  expect_error(rt(matrix(rnorm(20), ncol = 2), "Clayton", 999), "must not exceed")
})

test_that("rollingtheta returns expected dimensions and columns", {
  set.seed(1)
  n <- 60
  w <- 10
  x <- matrix(stats::runif(n * 2), ncol = 2)

  out <- rt(x, copula = "Clayton", window = w, use_parallel = FALSE)

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), n - w + 1)
  expect_equal(colnames(out), c("paramest","Tauest","Rhoest","Std.Err","LogLik"))
})

test_that("compute_se controls Std.Err", {
  set.seed(2)
  x <- matrix(stats::runif(80 * 2), ncol = 2)

  out_no <- rt(x, "Frank", window = 20, use_parallel = FALSE, compute_se = FALSE)
  expect_true(all(is.na(out_no$Std.Err)))

  out_yes <- rt(x, "Frank", window = 20, use_parallel = FALSE, compute_se = TRUE)
  expect_true(any(is.finite(out_yes$Std.Err)))
})

test_that("windows with NA return NA rows", {
  set.seed(3)
  n <- 40
  w <- 10
  x <- matrix(stats::runif(n * 2), ncol = 2)
  x[15, 1] <- NA_real_

  out <- rt(x, "Normal", window = w, use_parallel = FALSE)

  t_vals <- w:n
  contaminated <- t_vals >= 15 & t_vals <= (15 + w - 1)

  expect_true(all(is.na(out$paramest[contaminated])))
  expect_true(all(is.na(out$Tauest[contaminated])))
  expect_true(all(is.na(out$Rhoest[contaminated])))
  expect_true(all(is.na(out$Std.Err[contaminated])))
  expect_true(all(is.na(out$LogLik[contaminated])))
})

test_that("bivariate_only ignores extra columns", {
  set.seed(4)
  x <- matrix(stats::runif(100 * 4), ncol = 4)

  out2 <- suppressWarnings(
    rt(x, "Gumbel", window = 25, bivariate_only = TRUE, use_parallel = FALSE)
  )

  expect_equal(ncol(out2), 5)
  expect_equal(colnames(out2), c("paramest","Tauest","Rhoest","Std.Err","LogLik"))
})

test_that("parallel and sequential results are consistent (when parallel available)", {
  skip_if_not_installed("parallel")
  set.seed(5)
  x <- matrix(stats::runif(60 * 2), ncol = 2)

  seq_out <- rt(x, "Clayton", window = 15, use_parallel = FALSE)
  par_out <- rt(x, "Clayton", window = 15, use_parallel = TRUE, workers = 2)

  expect_equal(nrow(seq_out), nrow(par_out))
  expect_equal(seq_out$paramest, par_out$paramest, tolerance = 1e-6)
  expect_equal(seq_out$LogLik,   par_out$LogLik,   tolerance = 1e-6)
})

test_that("Student copula branch works when VineCopula is installed", {
  skip_if_not_installed("VineCopula")
  set.seed(6)
  x <- matrix(stats::runif(80 * 2), ncol = 2)

  out <- rt(x, "Student", window = 20, use_parallel = FALSE)
  expect_equal(colnames(out), c("paramest","Tauest","Rhoest","Std.Err","LogLik"))
  expect_equal(nrow(out), 80 - 20 + 1)
})
