# tests/testthat/test-xi_matrix.R

test_that("xi_matrix input validation works", {
    expect_error(xi_matrix(c(1, 2, 3)), "numeric matrix or data.frame")
    expect_error(
        xi_matrix(data.frame(A = letters[1:10], B = 1:10)),
        "completely numeric"
    )
    expect_error(
        xi_matrix(data.frame(A = c(1, NA, 3, 4, 5), B = 1:5)),
        "NA values"
    )
    expect_error(xi_matrix(matrix(rnorm(10), ncol = 1)), "at least 2 columns")
})

test_that("xi_matrix computes correctly and returns proper structure", {
    set.seed(42)
    df <- data.frame(A = rnorm(30), B = rnorm(30), C = rnorm(30))
    p <- ncol(df)
    max_lag <- 2

    res <- suppressWarnings(xi_matrix(df, max_lag = max_lag, n_surr = 20))

    expect_s3_class(res, "xi_matrix")

    # Because it includes Lag 0, the total number of rows is p * p * (max_lag + 1)
    expect_equal(nrow(res$data), p * p * (max_lag + 1))

    # Check if data_raw is saved correctly
    expect_identical(res$data_raw, df)

    # Check if threshold and Excess for diagonal elements (autocorrelation) are NA (confirming self-loop exclusion)
    diags <- res$data[res$data$Lead_Var == res$data$Lag_Var, ]
    expect_true(all(is.na(diags$Global_Threshold)))
    expect_true(all(is.na(diags$Xi_Excess)))

    # Check if threshold is calculated for off-diagonal elements (cross-correlation)
    off_diags <- res$data[res$data$Lead_Var != res$data$Lag_Var, ]
    expect_true(all(!is.na(off_diags$Global_Threshold)))
    expect_true(all(!is.na(off_diags$Xi_Excess)))
})

test_that("xi_matrix properly handles Dual-Family FWER and completely excludes autocorrelations", {
    set.seed(42)
    df_input <- data.frame(A = rnorm(50), B = rnorm(50), C = rnorm(50))

    res <- suppressWarnings(xiacf::xi_matrix(
        df_input,
        max_lag = 2,
        n_surr = 100,
        sig_level = 0.05
    ))

    df <- res$data

    # 1. Autocorrelation Exclusion (Must be NA to prevent FWER inflation)
    auto_corr <- df[df$Lead_Var == df$Lag_Var, ]
    expect_true(all(is.na(auto_corr$Global_Threshold)))
    expect_true(all(is.na(auto_corr$Xi_Excess)))

    # 2. Dual-Family Thresholds for Cross-correlation
    cross_corr <- df[df$Lead_Var != df$Lag_Var, ]
    thresh_lag0 <- cross_corr$Global_Threshold[cross_corr$Lag == 0][1]
    thresh_lagged <- cross_corr$Global_Threshold[cross_corr$Lag > 0][1]

    expect_false(is.na(thresh_lag0))
    expect_false(is.na(thresh_lagged))

    # Thresholds must be distinct due to the Dual-Family separation policy
    expect_true(thresh_lag0 != thresh_lagged)
})

test_that("xi_matrix handles Inf/NaN, max_lag = 0, and preserves exact (i, j, k) vectorization order", {
    set.seed(42)
    df <- data.frame(A = rnorm(40), B = rnorm(40), C = rnorm(40))

    df_inf <- df
    df_inf$A[1] <- Inf
    expect_error(xi_matrix(df_inf, max_lag = 2, n_surr = 39), "non-finite")

    df_nan <- df
    df_nan$B[2] <- NaN
    expect_error(xi_matrix(df_nan, max_lag = 2, n_surr = 39), "NA values")

    expect_error(xi_matrix(df, max_lag = -1, n_surr = 39), "max_lag")

    # Verify vectorized grid order and exact mapping to xi_emp[i, j, k + 1]
    set.seed(77)
    res <- suppressWarnings(xi_matrix(df, max_lag = 2, n_surr = 39))
    set.seed(77)
    cpp_direct <- xiacf:::compute_xi_matrix_maxstat_cpp(as.matrix(df), 2L, 39L, 100L)

    vars <- colnames(df)
    row_idx <- 1L
    for (i in seq_along(vars)) {
        for (j in seq_along(vars)) {
            for (k in 0:2) {
                expect_identical(res$data$Lead_Var[row_idx], vars[i])
                expect_identical(res$data$Lag_Var[row_idx], vars[j])
                expect_identical(res$data$Lag[row_idx], as.integer(k))
                expect_equal(res$data$Xi[row_idx], cpp_direct$xi_emp[i, j, k + 1L])
                row_idx <- row_idx + 1L
            }
        }
    }

    # max_lag = 0 works cleanly and stores empty numeric(0) for lagged null
    res0 <- suppressWarnings(xi_matrix(df, max_lag = 0, n_surr = 39))
    expect_equal(nrow(res0$data), 3L * 3L)
    expect_true(all(res0$data$Lag == 0L))
    expect_identical(res0$null_dist$lagged, numeric(0))
    off0 <- res0$data[res0$data$Lead_Var != res0$data$Lag_Var, ]
    diag0 <- res0$data[res0$data$Lead_Var == res0$data$Lag_Var, ]
    expect_true(all(is.finite(off0$Global_Threshold)))
    expect_true(all(is.finite(off0$P_Value)))
    expect_true(all(is.na(diag0$P_Value)))
})

test_that("xi_matrix 2-column default call emits no warning and matches +1 P_Value rule", {
    set.seed(123)
    n <- 80
    a <- rnorm(n)
    b <- c(rnorm(1), a[1:(n - 1)]^2 + rnorm(n - 1, sd = 0.2))
    df2 <- data.frame(A = a, B = b)

    expect_no_warning(res <- xi_matrix(df2))
    expect_equal(res$max_lag, 10L)
    expect_equal(res$n_surr, 399L)
    expect_equal(res$max_iter, 100L)
    expect_true("P_Value" %in% colnames(res$data))
    expect_true(is.numeric(res$null_dist$lag0) && is.null(dim(res$null_dist$lag0)))
    expect_true(is.numeric(res$null_dist$lagged) && is.null(dim(res$null_dist$lagged)))

    off_diag <- res$data[res$data$Lead_Var != res$data$Lag_Var, ]
    diag_rows <- res$data[res$data$Lead_Var == res$data$Lag_Var, ]
    expect_true(all(is.na(diag_rows$P_Value)))
    expect_identical(
        off_diag$Xi > off_diag$Global_Threshold,
        off_diag$P_Value <= res$sig_level
    )

    out_txt <- capture.output(print(res))
    expect_true(any(grepl("Non-linear Directional Dependencies", out_txt)))
    expect_true(any(grepl("P_Value", out_txt)))
})

test_that("xi_matrix rejects duplicate, empty, or NA column names", {
    set.seed(42)
    m_dup <- matrix(rnorm(90), ncol = 3)
    colnames(m_dup) <- c("A", "A", "B")
    expect_error(xi_matrix(m_dup, max_lag = 2, n_surr = 39), "unique")

    m_empty <- matrix(rnorm(60), ncol = 2)
    colnames(m_empty) <- c("A", "")
    expect_error(xi_matrix(m_empty, max_lag = 2, n_surr = 39), "non-empty")

    m_na <- matrix(rnorm(60), ncol = 2)
    colnames(m_na) <- c("A", NA_character_)
    expect_error(xi_matrix(m_na, max_lag = 2, n_surr = 39), "non-empty")

    # Unnamed matrix still gets V1..Vp automatically
    m_unnamed <- matrix(rnorm(60), ncol = 2)
    res_u <- suppressWarnings(xi_matrix(m_unnamed, max_lag = 2, n_surr = 39))
    expect_identical(res_u$var_names, c("V1", "V2"))
})
