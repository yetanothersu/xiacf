# tests/testthat/test-extractors.R

test_that("extract_xi_acf and extract_xi_ccf work correctly and clean variable names", {
    set.seed(42)
    n_test <- 50
    df_test <- data.frame(
        X = rnorm(n_test),
        Y = rnorm(n_test),
        Z = rnorm(n_test)
    )

    # Calculation of the parent xi_matrix
    res_mat <- suppressWarnings(xi_matrix(df_test, max_lag = 2, n_surr = 20))

    # 1. Test for extract_xi_acf
    ext_acf <- suppressWarnings(extract_xi_acf(res_mat, var = "X"))
    expect_s3_class(ext_acf, "xi_acf")
    # Check if variable names are cleaned up correctly
    expect_equal(ext_acf$x_name, "X")

    # 2. Test for extract_xi_ccf
    ext_ccf <- suppressWarnings(extract_xi_ccf(
        res_mat,
        var_x = "X",
        var_y = "Y",
        direction = "both"
    ))
    expect_s3_class(ext_ccf, "xi_ccf")

    # Check cleanup of variable names (metadata)
    expect_equal(ext_ccf$x_name, "X")
    expect_equal(ext_ccf$y_name, "Y")

    # Check cleanup of variable names (Lead_Var, Lag_Var) in the tidy data frame
    expect_true(all(ext_ccf$data$Lead_Var %in% c("X", "Y")))
    expect_true(all(ext_ccf$data$Lag_Var %in% c("X", "Y")))
})

test_that("extractors throw errors for invalid inputs", {
    set.seed(42)
    df_test <- data.frame(X = rnorm(30), Y = rnorm(30))
    res_mat <- suppressWarnings(xi_matrix(df_test, max_lag = 2, n_surr = 20))

    # Specify a non-existent variable name
    expect_error(extract_xi_acf(res_mat, var = "Missing"), "not found")
    expect_error(
        extract_xi_ccf(res_mat, var_x = "X", var_y = "Missing"),
        "not found"
    )

    # Pass an invalid object
    expect_error(extract_xi_acf(list(), var = "X"), "must be of class")
})

test_that("extractors enforce anti-p-hacking inheritance and allow precision upgrades", {
    set.seed(42)
    df_test <- data.frame(X = rnorm(40), Y = rnorm(40), Z = rnorm(40))
    res_mat <- suppressWarnings(xi_matrix(
        df_test,
        max_lag = 2,
        n_surr = 39,
        max_iter = 50
    ))

    # Increasing n_surr and max_iter is allowed and reflected in returned objects
    ext_acf <- suppressWarnings(extract_xi_acf(
        res_mat,
        var = "X",
        n_surr = 79,
        max_iter = 80
    ))
    expect_equal(ext_acf$n_surr, 79L)
    expect_equal(ext_acf$max_iter, 80L)
    expect_equal(ext_acf$max_lag, 2L)

    ext_ccf <- suppressWarnings(extract_xi_ccf(
        res_mat,
        var_x = "X",
        var_y = "Y",
        direction = "x_leads",
        n_surr = 79,
        max_iter = 80
    ))
    expect_equal(ext_ccf$n_surr, 79L)
    expect_equal(ext_ccf$max_iter, 80L)
    expect_equal(ext_ccf$direction, "x_leads")

    # Decreasing n_surr or max_iter is rejected with explicit error
    expect_error(
        extract_xi_acf(res_mat, var = "X", n_surr = 20),
        "greater than or equal"
    )
    expect_error(
        extract_xi_acf(res_mat, var = "X", max_iter = 20),
        "greater than or equal"
    )
    expect_error(
        extract_xi_ccf(res_mat, var_x = "X", var_y = "Y", n_surr = 20),
        "greater than or equal"
    )
    expect_error(
        extract_xi_ccf(res_mat, var_x = "X", var_y = "Y", max_iter = 20),
        "greater than or equal"
    )

    # Overriding max_lag or sig_level via ... is rejected for anti-p-hacking
    expect_error(
        extract_xi_acf(res_mat, var = "X", max_lag = 5),
        "post-hoc p-hacking"
    )
    expect_error(
        extract_xi_acf(res_mat, var = "X", sig_level = 0.01),
        "post-hoc p-hacking"
    )
    expect_error(
        extract_xi_ccf(res_mat, var_x = "X", var_y = "Y", max_lag = 5),
        "post-hoc p-hacking"
    )
    expect_error(
        extract_xi_ccf(res_mat, var_x = "X", var_y = "Y", sig_level = 0.01),
        "post-hoc p-hacking"
    )

    # Legacy xi_matrix object without max_iter falls back to 100L
    res_legacy <- res_mat
    res_legacy$max_iter <- NULL
    ext_leg <- suppressWarnings(extract_xi_acf(res_legacy, var = "X"))
    expect_equal(ext_leg$max_iter, 100L)
    expect_error(
        extract_xi_acf(res_legacy, var = "X", max_iter = 50),
        "greater than or equal"
    )

    # max_lag = 0 xi_matrix rejects extract_xi_acf but allows extract_xi_ccf
    res_mat0 <- suppressWarnings(xi_matrix(df_test, max_lag = 0, n_surr = 39))
    expect_error(
        extract_xi_acf(res_mat0, var = "X"),
        "max_lag < 1"
    )
    ext_ccf0 <- suppressWarnings(extract_xi_ccf(res_mat0, var_x = "X", var_y = "Y"))
    expect_equal(ext_ccf0$max_lag, 0L)
})
