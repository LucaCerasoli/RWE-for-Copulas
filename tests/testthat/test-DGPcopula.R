test_that("DGPCopula basic output structure is correct", {
  set.seed(1)
  out <- DGPCopula(
    family = "Normal", j = 50,
    omega = 0, beta = 0.2, alpha = 0.5, begin = 0,
    trend_period = 20, noise_sd = 0.1
  )

  expect_s3_class(out, "data.frame")
  expect_equal(colnames(out), c("X1","X2","Parameter"))
  expect_equal(nrow(out), 50)

  expect_true(all(is.finite(out$X1)))
  expect_true(all(is.finite(out$X2)))
  expect_true(all(is.finite(out$Parameter)))

  expect_true(all(out$X1 >= 0 & out$X1 <= 1))
  expect_true(all(out$X2 >= 0 & out$X2 <= 1))

  expect_equal(out$Parameter[1], 0)
})


test_that("DGPCopula respects parameter bounds per family", {
  set.seed(2)
  j <- 80

  # Normal: (-1,1)
  out <- DGPCopula("Normal", j, omega=0, beta=0.2, alpha=0.3, begin=0, trend_period=25, noise_sd=0.2)
  expect_true(all(out$Parameter[-1] > -1 & out$Parameter[-1] < 1))

  # AMH: (-1,1)
  out <- DGPCopula("amh", j, omega=0, beta=0.2, alpha=0.3, begin=0, trend_period=25, noise_sd=0.2)
  expect_true(all(out$Parameter[-1] > -1 & out$Parameter[-1] < 1))

  # Student: (-1,1)
  out <- DGPCopula("Student", j, omega=0, beta=0.2, alpha=0.3, begin=0, df=8, trend_period=25, noise_sd=0.2)
  expect_true(all(out$Parameter[-1] > -1 & out$Parameter[-1] < 1))

  # Joe: >= 1
  out <- DGPCopula("Joe", j, omega=0, beta=0.2, alpha=0.3, begin=1.2, trend_period=25, noise_sd=0.2)
  expect_true(all(out$Parameter >= 1))

  # Clayton: > 0
  out <- DGPCopula("Clayton", j, omega=0, beta=0.2, alpha=0.3, begin=1, trend_period=25, noise_sd=0.2)
  expect_true(all(out$Parameter > 0))

  # Gumbel: >= 1
  out <- DGPCopula("Gumbel", j, omega=0, beta=0.2, alpha=0.3, begin=1.2, trend_period=25, noise_sd=0.2)
  expect_true(all(out$Parameter >= 1))

  # Frank: real-valued, just finite
  out <- DGPCopula("Frank", j, omega=0, beta=0.2, alpha=0.3, begin=0, trend_period=25, noise_sd=0.2)
  expect_true(all(is.finite(out$Parameter)))
})

test_that("DGPCopula is reproducible with set.seed", {
  set.seed(123)
  a <- DGPCopula("Normal", j=30, omega=0, beta=0.2, alpha=0.5, begin=0, trend_period=10, noise_sd=0.1)
  set.seed(123)
  b <- DGPCopula("Normal", j=30, omega=0, beta=0.2, alpha=0.5, begin=0, trend_period=10, noise_sd=0.1)

  expect_equal(a$X1[1:5], b$X1[1:5])
  expect_equal(a$X2[1:5], b$X2[1:5])
  expect_equal(a$Parameter[1:10], b$Parameter[1:10])
})

test_that("DGPCopula works with alpha = 0 (no random walk noise)", {
  set.seed(4)
  out <- DGPCopula("Normal", j=60, omega=0.1, beta=0.4, alpha=0, begin=0, trend_period=20, noise_sd=999)

  expect_true(all(is.finite(out$Parameter)))
  expect_true(all(out$Parameter[-1] > -1 & out$Parameter[-1] < 1))
})

test_that("DGPCopula errors on invalid begin for constrained families", {
  expect_error(DGPCopula("Joe", j=10, omega=0, beta=0.2, alpha=0.3, begin=0.5))
  expect_error(DGPCopula("Gumbel", j=10, omega=0, beta=0.2, alpha=0.3, begin=0.5))
  expect_error(DGPCopula("Clayton", j=10, omega=0, beta=0.2, alpha=0.3, begin=),)
})

