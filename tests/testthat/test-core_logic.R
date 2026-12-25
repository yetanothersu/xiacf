test_that("xi_coefficient detects linear and non-linear relationships", {
    n <- 100
    x <- 1:n
    y <- x
    xi_val <- xiacf::xi_coefficient(x, y)
    expect_gt(xi_val, 0.96)

    x_para <- seq(-10, 10, length.out = 100)
    y_para <- x_para^2
    xi_val_para <- xiacf::xi_coefficient(x_para, y_para)
    expect_gt(xi_val_para, 0.5)
})

test_that("Xi coefficient asymptotically converges to 0 for independent noise", {
    set.seed(123)
    n <- 1000
    x <- rnorm(n)
    y <- rnorm(n)
    xi_val_noise <- xiacf::xi_coefficient(x, y)

    # Due to the corrected denominator (n^2 - 1),
    # independent noise must yield a value very close to 0.
    expect_lt(abs(xi_val_noise), 0.05)
})

test_that("compute_xi_acf_maxstat_cpp throws error when max_lag is too large", {
    x_short <- rnorm(10)
    max_lag <- 20
    n_surr <- 20

    # Test strict validation 'n > max_lag + 1' in C++ engine
    expect_error(
        xiacf:::compute_xi_acf_maxstat_cpp(x_short, max_lag, n_surr, 10L),
        "strictly greater"
    )
})

test_that("xi_coefficient matches classic continuous formula when no ties exist", {
    set.seed(7)
    n <- 250
    x <- rnorm(n)
    y <- sin(x) + rnorm(n, sd = 0.3)

    r <- rank(y)
    sr <- r[order(x)]
    expected <- 1 - 3 * sum(abs(diff(sr))) / (n^2 - 1)

    expect_equal(xiacf::xi_coefficient(x, y), expected, tolerance = 1e-12)
})

test_that("xi_coefficient is deterministic and matches exact expectation over X ties", {
    # Small vector where all tie permutations can be enumerated analytically
    x <- c(1, 1, 2, 2, 2, 3)
    y <- c(10, 30, 20, 20, 40, 50)

    set.seed(1)
    val1 <- xiacf::xi_coefficient(x, y)
    set.seed(999)
    val2 <- xiacf::xi_coefficient(x, y)
    expect_identical(val1, val2)

    # Brute-force average over all 2! * 3! = 12 tie-breaking permutations of X
    n <- length(y)
    r <- sapply(y, function(v) sum(y <= v))
    l <- sapply(y, function(v) sum(y >= v))
    denom <- 2 * sum(l * (n - l)) / n

    g1_perms <- list(c(1, 2), c(2, 1))
    g2_perms <- list(
        c(3, 4, 5), c(3, 5, 4), c(4, 3, 5),
        c(4, 5, 3), c(5, 3, 4), c(5, 4, 3)
    )
    xi_all <- c()
    for (p1 in g1_perms) {
        for (p2 in g2_perms) {
            ord <- c(p1, p2, 6)
            xi_all <- c(xi_all, 1 - sum(abs(diff(r[ord]))) / denom)
        }
    }
    expect_equal(val1, mean(xi_all), tolerance = 1e-12)
})

test_that("xi_coefficient prevents tie inflation for persistent X ties and autocorrelated Y", {
    set.seed(2026)
    n <- 600
    n_rep <- 40

    xi_vals <- replicate(n_rep, {
        # Persistent binary X (stay probability 0.95)
        x_bin <- numeric(n)
        for (t in 2:n) {
            x_bin[t] <- if (runif(1) < 0.95) x_bin[t - 1] else 1 - x_bin[t - 1]
        }
        # Independent AR(1) Y
        y_ar <- as.numeric(stats::arima.sim(list(ar = 0.7), n = n))
        xiacf::xi_coefficient(x_bin, y_ar)
    })

    expect_lt(abs(mean(xi_vals)), 0.03)
})

test_that("xi_coefficient accurately handles discrete and binary Y without underestimation", {
    n <- 200
    x_bin <- rep(c(0, 1), each = n / 2)
    # Exact deterministic binary relation: Chatterjee general formula yields 1 - 2/n
    expect_equal(xiacf::xi_coefficient(x_bin, x_bin), 1 - 2 / n, tolerance = 1e-12)

    # Constant X carries zero information about non-constant Y -> exact 0
    expect_equal(xiacf::xi_coefficient(rep(1, n), x_bin), 0, tolerance = 1e-12)
})

test_that("xi_coefficient safely handles edge cases and large n without overflow", {
    # Constant Y yields NA (zero denominator)
    expect_true(is.na(xiacf::xi_coefficient(1:10, rep(5, 10))))
    # Too short or mismatched length or non-finite values
    expect_true(is.na(xiacf::xi_coefficient(1, 1)))
    expect_true(is.na(xiacf::xi_coefficient(1:5, 1:4)))
    expect_true(is.na(xiacf::xi_coefficient(c(1, NA, 3), c(1, 2, 3))))
    expect_true(is.na(xiacf::xi_coefficient(c(1, 2, 3), c(1, Inf, 3))))

    # Minimum valid length n = 2
    expect_true(is.finite(xiacf::xi_coefficient(c(1, 2), c(10, 20))))

    # Large n (n = 5000) should not overflow 32-bit integer arithmetic
    set.seed(11)
    x_big <- rnorm(5000)
    xi_big <- xiacf::xi_coefficient(x_big, x_big)
    expect_equal(xi_big, 1 - 3 / (5000 + 1), tolerance = 1e-10)
})

test_that("Finite-sample +1 FWER threshold and p-value helpers are exact and fail-fast", {
    # Exact tie and floating-point boundary (B = 29, alpha = 1/3 => k = 20)
    null_dist <- seq_len(29) / 30
    thr <- xiacf:::compute_fwer_threshold(null_dist, sig_level = 1 / 3)
    expect_equal(thr, 20 / 30)

    # Strictly above threshold => p = (1 + 9) / 30 = 1/3 <= 1/3
    expect_lte(xiacf:::compute_fwer_pvalue(thr + 1e-9, null_dist), 1 / 3)
    # Exactly equal to threshold (tie) => p = (1 + 10) / 30 > 1/3
    expect_gt(xiacf:::compute_fwer_pvalue(thr, null_dist), 1 / 3)

    # Fail-Fast on NA / non-finite / empty null distributions
    expect_error(xiacf:::compute_fwer_threshold(c(0.1, NA, 0.2), 0.05), "non-finite")
    expect_error(xiacf:::compute_fwer_threshold(c(0.1, Inf, 0.2), 0.05), "non-finite")
    expect_error(xiacf:::compute_fwer_threshold(numeric(0), 0.05), "empty")
    expect_error(xiacf:::compute_fwer_pvalue(0.5, c(0.1, NA, 0.2)), "non-finite")
})

test_that("C++ entry points enforce parameter, length, and finiteness guards", {
    x <- rnorm(30)
    y <- rnorm(30)

    expect_error(xiacf:::compute_xi_acf_maxstat_cpp(x, 0L, 10L, 10L), "max_lag")
    expect_error(xiacf:::compute_xi_acf_maxstat_cpp(x, 2L, 0L, 10L), "n_surr")
    expect_error(xiacf:::compute_xi_acf_maxstat_cpp(c(x[1:29], NA), 2L, 10L, 10L), "non-finite")
    expect_error(xiacf:::compute_xi_ccf_maxstat_cpp(x, y[1:20], 2L, 10L, 10L, TRUE), "same length")
    expect_error(xiacf:::compute_xi_ccf_maxstat_cpp(x, y, -1L, 10L, 10L, TRUE), "max_lag")
    expect_error(xiacf:::compute_xi_ccf_maxstat_cpp(c(x[1:29], Inf), y, 2L, 10L, 10L, TRUE), "finite")
    expect_error(xiacf:::compute_xi_matrix_maxstat_cpp(matrix(x, ncol = 1), 2L, 10L, 10L), "at least 2")
    expect_error(xiacf:::compute_xi_matrix_maxstat_cpp(cbind(x, y), -1L, 10L, 10L), "max_lag")
    expect_error(xiacf:::compute_xi_matrix_maxstat_cpp(cbind(c(x[1:29], NaN), y), 2L, 10L, 10L), "non-finite")

    # Exported surrogate_iaaft_cpp & internal miaaft_single_cpp guards
    expect_error(surrogate_iaaft_cpp(1.0, 5L, 10L), "at least 2")
    expect_error(surrogate_iaaft_cpp(c(x[1:29], NA), 5L, 10L), "non-finite")
    expect_error(surrogate_iaaft_cpp(x, -1L, 10L), "n_surr")
    expect_error(surrogate_iaaft_cpp(x, 5L, 0L), "max_iter")
    expect_error(xiacf:::miaaft_single_cpp(matrix(x, ncol = 1), 10L), "at least 2")
    expect_error(xiacf:::miaaft_single_cpp(cbind(c(x[1:29], Inf), y), 10L), "non-finite")
    expect_error(xiacf:::miaaft_single_cpp(cbind(x, y), 0L), "max_iter")
})

test_that("Input validators catch integer overflow, matrices, and unused dots", {
    set.seed(42)
    x <- rnorm(40)
    y <- rnorm(40)

    # Integer overflow (> .Machine$integer.max)
    expect_error(xi_acf(x, max_lag = 1e12, n_surr = 39), "single finite integer")
    expect_error(xi_ccf(x, y, n_surr = 1e12), "single finite integer")

    # Matrix rejected for 1D functions; 1D ts object still accepted
    expect_error(xi_acf(matrix(x, ncol = 2), max_lag = 2, n_surr = 39), "numeric vector")
    expect_error(xi_ccf(matrix(x, ncol = 2), y, max_lag = 2, n_surr = 39), "numeric vector")
    res_ts <- suppressWarnings(xi_acf(stats::ts(x), max_lag = 2, n_surr = 39))
    expect_s3_class(res_ts, "xi_acf")

    # Unused arguments passed via ... emit a warning
    expect_warning(
        suppressMessages(xi_acf(x, max_lag = 2, n_surr = 399, lag.max = 5)),
        "Unused argument\\(s\\).*lag\\.max"
    )
    expect_warning(
        suppressMessages(xi_ccf(x, y, max_lag = 2, n_surr = 399, lag.max = 5)),
        "Unused argument\\(s\\).*lag\\.max"
    )
    expect_warning(
        suppressMessages(xi_matrix(data.frame(A = x, B = y), max_lag = 2, n_surr = 399, lag.max = 5)),
        "Unused argument\\(s\\).*lag\\.max"
    )
})

test_that("autoplot methods render cleanly including negative thresholds", {
    set.seed(42)
    x <- rnorm(40)
    y <- rnorm(40)

    res_acf <- suppressWarnings(xi_acf(x, max_lag = 3, n_surr = 39))
    res_acf$data$Global_Threshold[1] <- -0.05
    p_acf <- ggplot2::autoplot(res_acf)
    expect_s3_class(p_acf, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p_acf))

    res_ccf <- suppressWarnings(xi_ccf(x, y, max_lag = 3, n_surr = 39))
    res_ccf$data$Global_Threshold[1] <- -0.05
    p_ccf <- ggplot2::autoplot(res_ccf)
    expect_s3_class(p_ccf, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p_ccf))

    res_mat <- suppressWarnings(xi_matrix(data.frame(A = x, B = y), max_lag = 2, n_surr = 39))
    p_mat <- ggplot2::autoplot(res_mat)
    expect_s3_class(p_mat, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p_mat))
})

test_that("Native DLL enforces forceSymbols = TRUE and dynamicLookup = FALSE", {
    dll <- getLoadedDLLs()[["xiacf"]]
    expect_false(is.null(dll))
    expect_false(isTRUE(dll[["dynamicLookup"]]))
    expect_true(isTRUE(dll[["forceSymbols"]]))
})
