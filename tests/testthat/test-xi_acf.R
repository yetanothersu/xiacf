test_that("xi_acf function works and returns correct structure", {
  set.seed(42)
  x <- rnorm(100)
  max_lag <- 10
  res <- suppressWarnings(xiacf::xi_acf(x, max_lag = max_lag, n_surr = 20))

  expect_s3_class(res, "xi_acf")
  expected_cols <- c(
    "Lag",
    "ACF",
    "Xi",
    "Global_Threshold",
    "ACF_CI",
    "Xi_Excess"
  )
  expect_true(all(expected_cols %in% names(res$data)))
})

test_that("xi_acf handles input errors gracefully", {
  expect_error(xiacf::xi_acf(c(1, 2, 3)), "too short")
  expect_error(xiacf::xi_acf(rep(1, 100)), "zero variance")
  expect_error(xiacf::xi_acf(c(rnorm(10), NA), max_lag = 5), "NA values")
})

test_that("sig_level dynamically adjusts thresholds and CIs", {
  set.seed(42)
  x <- rnorm(100)

  # Reuse the same surrogate seed to isolate the effect of sig_level
  set.seed(123)
  res_05 <- suppressWarnings(xiacf::xi_acf(
    x,
    max_lag = 5,
    n_surr = 100,
    sig_level = 0.05
  ))
  set.seed(123)
  res_01 <- suppressWarnings(xiacf::xi_acf(
    x,
    max_lag = 5,
    n_surr = 100,
    sig_level = 0.01
  ))

  expect_gt(res_01$data$ACF_CI[1], res_05$data$ACF_CI[1])
  expect_gt(
    mean(res_01$data$Global_Threshold),
    mean(res_05$data$Global_Threshold)
  )
})

test_that("Pointwise_Threshold is computed per lag and handles max_lag = 1", {
  set.seed(101)
  x <- as.numeric(stats::arima.sim(list(ar = 0.7), n = 120))
  res <- suppressWarnings(xiacf::xi_acf(x, max_lag = 6, n_surr = 99))

  expect_length(res$data$Pointwise_Threshold, 6L)
  expect_gt(length(unique(res$data$Pointwise_Threshold)), 1L)
  expect_true(all(res$data$Pointwise_Threshold <= res$data$Global_Threshold))

  # max_lag = 1 should not drop dimensions
  set.seed(102)
  res1 <- suppressWarnings(xiacf::xi_acf(x, max_lag = 1, n_surr = 39))
  expect_equal(nrow(res1$data), 1L)
  expect_length(res1$data$Pointwise_Threshold, 1L)
  expect_equal(res1$data$Pointwise_Threshold, res1$data$Global_Threshold)
})

test_that("xi_acf rejects non-finite, non-numeric, and invalid scalar inputs", {
  set.seed(42)
  x <- rnorm(50)

  expect_error(xiacf::xi_acf("not numeric"), "numeric")
  expect_error(xiacf::xi_acf(c(x[1:49], Inf), max_lag = 3), "non-finite")
  expect_error(xiacf::xi_acf(c(x[1:49], -Inf), max_lag = 3), "non-finite")
  expect_error(xiacf::xi_acf(c(x[1:49], NaN), max_lag = 3), "NA values")
  expect_error(xiacf::xi_acf(x, max_lag = 0, n_surr = 39), "max_lag")
  expect_error(xiacf::xi_acf(x, max_lag = -2, n_surr = 39), "max_lag")
  expect_error(xiacf::xi_acf(x, max_lag = 2.5, n_surr = 39), "max_lag")
  expect_error(xiacf::xi_acf(x, max_lag = 2, n_surr = 0), "n_surr")
  expect_error(xiacf::xi_acf(x, max_lag = 2, max_iter = 0), "max_iter")
  expect_error(xiacf::xi_acf(x, max_lag = 2, sig_level = NA_real_), "sig_level")
})

test_that("xi_acf finite-sample +1 threshold, P_Value, null_dist, and default call are consistent", {
  set.seed(2026)
  n <- 80
  x <- numeric(n)
  x[1] <- rnorm(1)
  for (t in 2:n) {
    x[t] <- abs(x[t - 1]) - 0.8 + rnorm(1, sd = 0.2)
  }

  expect_no_warning(res <- xiacf::xi_acf(x))
  expect_equal(res$max_lag, 10L)
  expect_equal(res$n_surr, 399L)
  expect_equal(res$max_iter, 100L)
  expect_true("P_Value" %in% colnames(res$data))
  expect_true(is.numeric(res$null_dist$max_stat) && is.null(dim(res$null_dist$max_stat)))
  expect_length(res$null_dist$max_stat, 399L)

  # Strict equivalence: Xi > Global_Threshold <=> P_Value <= sig_level
  expect_identical(
    res$data$Xi > res$data$Global_Threshold,
    res$data$P_Value <= res$sig_level
  )

  # Print method includes P_Value without error
  out_txt <- capture.output(print(res))
  expect_true(any(grepl("P_Value", out_txt)))
})
