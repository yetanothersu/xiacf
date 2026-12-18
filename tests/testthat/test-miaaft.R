test_that("miaaft_single_cpp preserves marginal distributions and cross-correlations", {
    # Test both even (256) and odd (225) lengths using composite sizes for fast FFT
    for (n in c(256L, 225L)) {
        set.seed(100 + n)
        z1 <- as.numeric(stats::arima.sim(list(ar = 0.6), n = n))
        z2 <- -0.5 * z1 + as.numeric(stats::arima.sim(list(ar = 0.4), n = n))
        z3 <- numeric(n)
        for (t in 2:n) {
            z3[t] <- 0.55 * z1[t - 1] + stats::rnorm(1, sd = 0.8)
        }
        X <- cbind(z1, z2, z3)

        orig_cor <- unname(stats::cor(X))
        orig_ccf <- as.numeric(
            stats::ccf(X[, 1], X[, 3], lag.max = 2, plot = FALSE)$acf
        )

        n_check <- 15L
        cor_sum <- matrix(0, 3, 3)
        ccf_sum <- numeric(length(orig_ccf))

        for (s in seq_len(n_check)) {
            S <- xiacf:::miaaft_single_cpp(X, max_iter = 100L)
            expect_equal(dim(S), dim(X))

            # Marginal distributions must match exactly
            for (j in 1:3) {
                expect_equal(sort(S[, j]), sort(X[, j]), tolerance = 1e-12)
            }

            cor_sum <- cor_sum + unname(stats::cor(S))
            ccf_sum <- ccf_sum + as.numeric(
                stats::ccf(S[, 1], S[, 3], lag.max = 2, plot = FALSE)$acf
            )
        }

        mean_cor <- cor_sum / n_check
        mean_ccf <- ccf_sum / n_check

        # Negative and positive lag-0 correlations must be preserved (no sign flip)
        expect_lt(mean_cor[1, 2], -0.3)
        expect_equal(mean_cor, orig_cor, tolerance = 0.05)
        # Lagged linear CCF must also be preserved
        expect_equal(mean_ccf, orig_ccf, tolerance = 0.05)
    }
})

test_that("surrogate_iaaft_cpp preserves marginal distribution and autocorrelation", {
    set.seed(42)
    n <- 300
    x <- as.numeric(stats::arima.sim(list(ar = 0.7), n = n))
    surrs <- xiacf::surrogate_iaaft_cpp(x, n_surr = 10L, max_iter = 100L)

    expect_equal(dim(surrs), c(n, 10L))
    for (s in 1:10) {
        expect_equal(sort(surrs[, s]), sort(x), tolerance = 1e-12)
    }

    orig_acf1 <- stats::acf(x, lag.max = 1, plot = FALSE)$acf[2]
    surr_acf1 <- mean(apply(surrs, 2, function(col) {
        stats::acf(col, lag.max = 1, plot = FALSE)$acf[2]
    }))
    expect_equal(surr_acf1, orig_acf1, tolerance = 0.06)
})

test_that("MIAAFT surrogates and xi_ccf are bit-for-bit reproducible under set.seed", {
    set.seed(77)
    n <- 150
    X <- cbind(stats::rnorm(n), stats::rnorm(n))

    set.seed(1234)
    S1 <- xiacf:::miaaft_single_cpp(X, max_iter = 50L)
    set.seed(1234)
    S2 <- xiacf:::miaaft_single_cpp(X, max_iter = 50L)
    expect_identical(S1, S2)

    set.seed(5678)
    r1 <- suppressWarnings(xiacf::xi_ccf(X[, 1], X[, 2], max_lag = 3, n_surr = 30))
    set.seed(5678)
    r2 <- suppressWarnings(xiacf::xi_ccf(X[, 1], X[, 2], max_lag = 3, n_surr = 30))
    expect_identical(r1$data, r2$data)
})

test_that("xi_ccf detects nonlinear U-shaped dependence while preserving linear negative null", {
    set.seed(314)
    n <- 256
    x <- as.numeric(stats::arima.sim(list(ar = 0.5), n = n))

    # Nonlinear lag-2 quadratic dependence (near-zero Pearson correlation)
    y_nl <- numeric(n)
    for (t in 3:n) {
        y_nl[t] <- x[t - 2]^2 + stats::rnorm(1, sd = 0.3)
    }
    res_nl <- suppressWarnings(
        xiacf::xi_ccf(x, y_nl, max_lag = 4, n_surr = 99, direction = "x_leads")
    )
    lag2_row <- res_nl$data[res_nl$data$Lag == 2, ]
    expect_gt(lag2_row$Xi_Excess, 0)

    # Purely linear negatively correlated Gaussian pair: should not trigger inflated lag-0 positive artifact
    y_lin <- -0.4 * x + stats::rnorm(n, sd = 0.9)
    res_lin <- suppressWarnings(
        xiacf::xi_ccf(x, y_lin, max_lag = 4, n_surr = 99, direction = "x_leads")
    )
    expect_lt(res_lin$data$Global_Threshold[res_lin$data$Lag == 0], 0.25)
})

test_that("IAAFT preserves DC component and MIAAFT is stable with sparse spectra and large offsets", {
    set.seed(99)
    n <- 128L

    # Negative-mean series for univariate IAAFT DC preservation
    x_neg <- -1e4 + stats::rnorm(n, sd = 1)
    surr_neg <- xiacf::surrogate_iaaft_cpp(x_neg, n_surr = 5L, max_iter = 50L)
    expect_true(all(is.finite(surr_neg)))
    expect_equal(colMeans(surr_neg), rep(mean(x_neg), 5L), tolerance = 1e-8)

    # Pure harmonic + large DC offset (many near-zero frequency bins) for MIAAFT guard
    t_idx <- seq_len(n)
    s1 <- 1e6 + sin(2 * pi * 4 * t_idx / n)
    s2 <- -1e6 + cos(2 * pi * 4 * t_idx / n) + 0.2 * sin(2 * pi * 8 * t_idx / n)
    X_sparse <- cbind(s1, s2)

    S <- xiacf:::miaaft_single_cpp(X_sparse, max_iter = 50L)
    expect_true(all(is.finite(S)))
    expect_equal(sort(S[, 1]), sort(X_sparse[, 1]), tolerance = 1e-9)
    expect_equal(sort(S[, 2]), sort(X_sparse[, 2]), tolerance = 1e-9)
})
