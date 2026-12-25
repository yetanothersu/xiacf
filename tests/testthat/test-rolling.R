test_that("run_rolling_xi_acf works and saves intermediate results", {
    set.seed(42)
    x_test <- rnorm(100)
    tmp_dir <- tempfile("xi_rolling_test")
    dir.create(tmp_dir)
    on.exit(unlink(tmp_dir, recursive = TRUE))

    res_initial <- suppressWarnings(run_rolling_xi_acf(
        x = x_test,
        window_size = 80,
        step_size = 10,
        max_lag = 2,
        n_surr = 20,
        n_cores = 1L,
        save_dir = tmp_dir
    ))
    expect_length(list.files(tmp_dir, pattern = "^window_[0-9]+\\.rds$"), 3)
    expect_true(file.exists(file.path(tmp_dir, "checkpoint_meta.rds")))
    expect_s3_class(res_initial, "data.frame")
    expect_true("Global_Threshold" %in% names(res_initial))
})

test_that("run_rolling_xi_ccf works sequentially", {
    set.seed(42)
    x <- rnorm(100)
    y <- rnorm(100)
    window_size <- 50
    step_size <- 10
    max_lag <- 2

    res <- suppressWarnings(run_rolling_xi_ccf(
        x = x,
        y = y,
        window_size = window_size,
        step_size = step_size,
        max_lag = max_lag,
        n_surr = 20,
        n_cores = 1L
    ))

    expect_s3_class(res, "data.frame")
    expected_windows <- length(seq(1, 100 - window_size + 1, by = step_size))
    expected_rows_per_window <- 2 * (max_lag + 1) # Lag 0起点の双方向
    expect_equal(nrow(res), expected_windows * expected_rows_per_window)
})

test_that("Rolling functions strictly preserve Window_ID for traceability", {
    set.seed(42)
    x <- rnorm(100)
    y <- rnorm(100)

    # Check univariate rolling
    res_acf <- suppressWarnings(xiacf::run_rolling_xi_acf(
        x,
        window_size = 50,
        step_size = 10,
        max_lag = 2,
        n_surr = 50
    ))
    expect_true("Window_ID" %in% colnames(res_acf))
    expect_true(is.numeric(res_acf$Window_ID))
    # Starting at 1, step 10 -> indices 1, 11, 21, 31, 41, 51 (Total 6 windows)
    expect_equal(length(unique(res_acf$Window_ID)), 6)

    # Check bivariate rolling
    res_ccf <- suppressWarnings(xiacf::run_rolling_xi_ccf(
        x,
        y,
        window_size = 50,
        step_size = 10,
        max_lag = 2,
        n_surr = 50
    ))
    expect_true("Window_ID" %in% colnames(res_ccf))
    expect_true(is.numeric(res_ccf$Window_ID))
    expect_true("P_Value" %in% colnames(res_acf))
    expect_true("P_Value" %in% colnames(res_ccf))
})

test_that("Rolling functions respect and restore future::plan() without side effects", {
    set.seed(42)
    x <- rnorm(60)
    y <- rnorm(60)

    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)

    # With n_cores = NULL, existing sequential plan is left intact
    future::plan(future::sequential)
    res1 <- suppressWarnings(run_rolling_xi_acf(
        x = x,
        window_size = 40,
        step_size = 20,
        max_lag = 2,
        n_surr = 25,
        n_cores = NULL
    ))
    expect_true(inherits(future::plan(), "sequential"))
    expect_true(nrow(res1) > 0)

    # With explicit n_cores = 1L, existing plan is restored on exit
    res2 <- suppressWarnings(run_rolling_xi_ccf(
        x = x,
        y = y,
        window_size = 40,
        step_size = 20,
        max_lag = 2,
        n_surr = 25,
        n_cores = 1L
    ))
    expect_true(inherits(future::plan(), "sequential"))
    expect_true(nrow(res2) > 0)
})

test_that("Rolling functions resume from saved checkpoints and preserve variable names", {
    set.seed(123)
    series_alpha <- rnorm(70)
    series_beta <- rnorm(70)

    tmp_acf <- tempfile("xi_roll_resume_acf")
    tmp_ccf <- tempfile("xi_roll_resume_ccf")
    dir.create(tmp_acf)
    dir.create(tmp_ccf)
    on.exit(unlink(c(tmp_acf, tmp_ccf), recursive = TRUE), add = TRUE)

    # Initial run saves checkpoints
    res_acf1 <- suppressWarnings(run_rolling_xi_acf(
        x = series_alpha,
        window_size = 50,
        step_size = 10,
        max_lag = 2,
        n_surr = 25,
        n_cores = 1L,
        save_dir = tmp_acf
    ))

    # Stamp a sentinel value into window 1 checkpoint (preserving valid meta_hash) to verify resume skips recomputation
    ckpt1 <- file.path(tmp_acf, "window_000001.rds")
    ckpt1_obj <- readRDS(ckpt1)
    ckpt1_obj$data$Xi[1] <- 0.987654321
    saveRDS(ckpt1_obj, ckpt1)

    res_acf2 <- suppressWarnings(run_rolling_xi_acf(
        x = series_alpha,
        window_size = 50,
        step_size = 10,
        max_lag = 2,
        n_surr = 25,
        n_cores = 1L,
        save_dir = tmp_acf
    ))
    expect_equal(res_acf2$Xi[res_acf2$Window_ID == 1 & res_acf2$Lag == 1], 0.987654321)
    expect_identical(
        res_acf2[res_acf2$Window_ID != 1, ],
        res_acf1[res_acf1$Window_ID != 1, ]
    )

    # Mismatched data or parameters in the same save_dir must fail fast (never reuse stale checkpoints)
    expect_error(
        suppressWarnings(run_rolling_xi_acf(
            x = series_alpha + 1,
            window_size = 50,
            step_size = 10,
            max_lag = 2,
            n_surr = 25,
            n_cores = 1L,
            save_dir = tmp_acf
        )),
        "does not match"
    )
    expect_error(
        suppressWarnings(run_rolling_xi_acf(
            x = series_alpha,
            window_size = 50,
            step_size = 10,
            max_lag = 3,
            n_surr = 25,
            n_cores = 1L,
            save_dir = tmp_acf
        )),
        "does not match"
    )

    # Orphaned window_*.rds without checkpoint_meta.rds must fail fast
    tmp_orphan <- tempfile("xi_roll_orphan")
    dir.create(tmp_orphan)
    on.exit(unlink(tmp_orphan, recursive = TRUE), add = TRUE)
    saveRDS(res_acf1[1:2, ], file.path(tmp_orphan, "window_000001.rds"))
    expect_error(
        suppressWarnings(run_rolling_xi_acf(
            x = series_alpha,
            window_size = 50,
            step_size = 10,
            max_lag = 2,
            n_surr = 25,
            n_cores = 1L,
            save_dir = tmp_orphan
        )),
        "without a matching"
    )

    # CCF checkpoint resume + variable name preservation (not hardcoded "x"/"y")
    res_ccf1 <- suppressWarnings(run_rolling_xi_ccf(
        x = series_alpha,
        y = series_beta,
        window_size = 50,
        step_size = 10,
        max_lag = 2,
        n_surr = 25,
        n_cores = 1L,
        save_dir = tmp_ccf
    ))
    expect_true(all(res_ccf1$Lead_Var %in% c("series_alpha", "series_beta")))
    expect_true(all(res_ccf1$Lag_Var %in% c("series_alpha", "series_beta")))

    res_ccf2 <- suppressWarnings(run_rolling_xi_ccf(
        x = series_alpha,
        y = series_beta,
        window_size = 50,
        step_size = 10,
        max_lag = 2,
        n_surr = 25,
        n_cores = 1L,
        save_dir = tmp_ccf
    ))
    expect_identical(res_ccf1, res_ccf2)

    # Corrupted individual window checkpoint file must raise an error (not be silently skipped)
    writeLines("corrupted binary content", file.path(tmp_acf, "window_000001.rds"))
    expect_error(
        suppressWarnings(run_rolling_xi_acf(
            x = series_alpha,
            window_size = 50,
            step_size = 10,
            max_lag = 2,
            n_surr = 25,
            n_cores = 1L,
            save_dir = tmp_acf
        )),
        "Failed to read checkpoint file"
    )

    # Window checkpoint with mismatched per-file meta_hash must also raise an error
    ckpt_ccf1 <- file.path(tmp_ccf, "window_000001.rds")
    bad_obj <- readRDS(ckpt_ccf1)
    bad_obj$meta_hash <- "deadbeef"
    saveRDS(bad_obj, ckpt_ccf1)
    expect_error(
        suppressWarnings(run_rolling_xi_ccf(
            x = series_alpha,
            y = series_beta,
            window_size = 50,
            step_size = 10,
            max_lag = 2,
            n_surr = 25,
            n_cores = 1L,
            save_dir = tmp_ccf
        )),
        "does not match current run metadata or is corrupted"
    )
})

test_that("Rolling functions validate NA/Inf, parameters, surrogate counts, and max_lag = 0", {
    set.seed(42)
    x <- rnorm(60)
    y <- rnorm(60)

    expect_error(
        run_rolling_xi_acf(c(x[1:59], NA), window_size = 30, max_lag = 2, n_surr = 25),
        "NA values"
    )
    expect_error(
        run_rolling_xi_acf(c(x[1:59], Inf), window_size = 30, max_lag = 2, n_surr = 25),
        "non-finite"
    )
    expect_error(
        run_rolling_xi_acf(x, window_size = 30, max_lag = 0, n_surr = 25),
        "max_lag"
    )
    expect_error(
        run_rolling_xi_acf(x, window_size = 30, step_size = 0, max_lag = 2, n_surr = 25),
        "step_size"
    )
    expect_error(
        run_rolling_xi_acf(x, window_size = 30, max_lag = 2, n_surr = 5),
        "too small"
    )
    expect_error(
        run_rolling_xi_acf(x, window_size = 30, max_lag = 2, n_surr = 25, n_cores = 0),
        "n_cores"
    )

    expect_error(
        run_rolling_xi_ccf(x, c(y[1:59], Inf), window_size = 30, max_lag = 2, n_surr = 25),
        "non-finite"
    )
    expect_error(
        run_rolling_xi_ccf(x, y, window_size = 30, max_lag = -1, n_surr = 25),
        "max_lag"
    )
    expect_error(
        run_rolling_xi_ccf(x, y, window_size = 30, max_lag = 2, n_surr = 5),
        "too small"
    )

    # max_lag = 0 works cleanly in run_rolling_xi_ccf
    res0 <- suppressWarnings(run_rolling_xi_ccf(
        x = x,
        y = y,
        window_size = 40,
        step_size = 20,
        max_lag = 0,
        n_surr = 25,
        n_cores = 1L
    ))
    expect_true(all(res0$Lag == 0L))
    expect_true(all(is.finite(res0$Global_Threshold)))
    expect_true(all(is.finite(res0$P_Value)))

    # Invalid save_dir is rejected
    expect_error(
        run_rolling_xi_acf(x, window_size = 30, max_lag = 2, n_surr = 25, save_dir = ""),
        "save_dir"
    )
    expect_error(
        run_rolling_xi_ccf(x, y, window_size = 30, max_lag = 2, n_surr = 25, save_dir = c("a", "b")),
        "save_dir"
    )
})

test_that("Rolling functions warn on zero-variance skipped windows and preserve empty schema", {
    x_const <- rep(1.0, 50)
    y_const <- rep(2.0, 50)
    t_idx <- seq.Date(as.Date("2025-01-01"), by = "day", length.out = 50)

    # Check explicit skipped-window warning when n_surr = 399 (no surrogate warning)
    expect_warning(
        res_empty_acf <- run_rolling_xi_acf(
            x_const,
            time_index = t_idx,
            window_size = 30,
            step_size = 10,
            max_lag = 2,
            n_surr = 399
        ),
        "rolling windows skipped"
    )
    expect_equal(nrow(res_empty_acf), 0L)
    expect_identical(
        colnames(res_empty_acf),
        c(
            "Window_ID",
            "Lag",
            "Xi",
            "Global_Threshold",
            "Xi_Excess",
            "P_Value",
            "Window_Start_Time",
            "Window_End_Time"
        )
    )
    expect_s3_class(res_empty_acf$Window_Start_Time, "Date")

    expect_warning(
        res_empty_ccf <- run_rolling_xi_ccf(
            x_const,
            y_const,
            window_size = 30,
            step_size = 10,
            max_lag = 2,
            n_surr = 399
        ),
        "rolling windows skipped"
    )
    expect_equal(nrow(res_empty_ccf), 0L)
    expect_identical(
        colnames(res_empty_ccf),
        c(
            "Window_ID",
            "Lead_Var",
            "Lag_Var",
            "Lag",
            "Xi",
            "Global_Threshold",
            "Xi_Excess",
            "P_Value"
        )
    )
})
