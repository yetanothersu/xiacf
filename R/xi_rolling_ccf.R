#' Rolling Directional Xi-CCF Analysis
#'
#' Performs a rolling window analysis using Chatterjee's Xi cross-correlation to assess
#' the time-varying non-linear lead-lag relationship between two time series with
#' within-window FWER control.
#'
#' @param x A numeric vector representing the first time series.
#' @param y A numeric vector representing the second time series.
#' @param time_index An optional vector representing timestamps.
#' @param window_size An integer specifying the size of the rolling window.
#' @param step_size An integer specifying the step size. Default is 1.
#' @param max_lag An integer specifying the maximum positive lag to compute.
#' @param n_surr An integer specifying the number of MIAAFT surrogate datasets. Default is 399.
#' @param sig_level A numeric value specifying the within-window significance level (FWER). Default is 0.05.
#'   Values greater than 0.5 (legacy confidence-level convention) are converted to \code{1 - sig_level} with a warning.
#' @param max_iter An integer specifying the maximum iterations for the MIAAFT algorithm. Default is 100.
#' @param n_cores Optional positive integer specifying the number of worker cores.
#'   When \code{NULL} (default), the caller's existing \code{future::plan()} is
#'   respected without modification. When explicitly provided, \code{n_cores = 1}
#'   uses \code{future::sequential} and \code{n_cores > 1} temporarily switches
#'   to \code{future::multisession} (capped at \code{future::availableCores()}),
#'   restoring the previous plan on exit.
#' @param save_dir Optional single non-empty character path to save intermediate
#'   checkpoint files (\code{window_XXXXXX.rds}) alongside a metadata manifest
#'   (\code{checkpoint_meta.rds}). Cached windows are only resumed when the
#'   input data, parameters, and package version match; otherwise an error is
#'   raised to prevent silently reusing stale results.
#'
#' @details
#' \strong{Within-Window FWER Control:} Within each rolling window, Lag 0 and
#' Lag > 0 families are each controlled at level \code{sig_level} (combined
#' within-window upper bound \code{2 * sig_level} for simultaneous claims across
#' both families). Multiplicity across multiple rolling windows is not adjusted.
#'
#' \strong{Stationarity and Skipped Windows:} Each window should be
#' approximately stationary (detrended / seasonally adjusted as appropriate).
#' Windows with zero or non-finite variance in either series are skipped with a
#' warning. If all windows are skipped or fail, a zero-row data frame preserving
#' the expected column schema is returned.
#'
#' @return A \code{data.frame} with columns \code{Window_ID}, \code{Lead_Var},
#'   \code{Lag_Var}, \code{Lag}, \code{Xi}, \code{Global_Threshold},
#'   \code{Xi_Excess}, \code{P_Value}, and (when \code{time_index} is supplied)
#'   \code{Window_Start_Time} and \code{Window_End_Time}.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' x <- rnorm(120)
#' y <- rnorm(120)
#' res <- run_rolling_xi_ccf(x, y, window_size = 60, step_size = 30, max_lag = 3, n_surr = 399)
#' head(res)
#' }
#'
#' @importFrom foreach foreach
#' @importFrom doFuture registerDoFuture %dofuture%
#' @importFrom future plan multisession sequential availableCores
#' @importFrom progressr progressor with_progress
#' @importFrom dplyr bind_rows
#' @export
run_rolling_xi_ccf <- function(
    x,
    y,
    time_index = NULL,
    window_size,
    step_size = 1,
    max_lag,
    n_surr = 399,
    sig_level = 0.05,
    max_iter = 100,
    n_cores = NULL,
    save_dir = NULL
) {
    # Capture variable names prior to evaluation
    x_name <- paste(deparse(substitute(x)), collapse = "")
    y_name <- paste(deparse(substitute(y)), collapse = "")

    # --- Validate sig_level and input arguments ---
    sig_level <- validate_sig_level(sig_level)
    validate_numeric_series(x, "x", "run_rolling_xi_ccf")
    validate_numeric_series(y, "y", "run_rolling_xi_ccf")

    n <- length(x)
    if (length(y) != n) {
        stop("x and y must have the same length.")
    }

    window_size <- validate_scalar_int(window_size, "window_size", min_val = 2L)
    step_size <- validate_scalar_int(step_size, "step_size", min_val = 1L)
    max_lag <- validate_scalar_int(max_lag, "max_lag", min_val = 0L)
    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)

    # --- Validate time_index length ---
    if (!is.null(time_index)) {
        if (length(time_index) != n) {
            stop(
                "The length of 'time_index' must exactly match the length of the input time series."
            )
        }
    }

    if (n < window_size) {
        stop("window_size must not exceed the length of the time series.")
    }

    if (window_size < 2L || max_lag > window_size - 2L) {
        stop("window_size must be strictly greater than max_lag + 1.")
    }

    if (!is.null(n_cores)) {
        n_cores <- validate_scalar_int(n_cores, "n_cores", min_val = 1L)
        max_cores <- as.integer(future::availableCores())
        if (is.finite(max_cores) && max_cores >= 1L && n_cores > max_cores) {
            warning(
                sprintf(
                    "Requested n_cores = %d exceeds available cores (%d); capping at %d.",
                    n_cores,
                    max_cores,
                    max_cores
                ),
                call. = FALSE
            )
            n_cores <- max_cores
        }
    }

    if (
        !is.null(save_dir) &&
            (!is.character(save_dir) ||
                length(save_dir) != 1L ||
                is.na(save_dir) ||
                !nzchar(trimws(save_dir)))
    ) {
        stop(
            "Parameter 'save_dir' must be NULL or a single non-empty character path."
        )
    }

    check_surrogate_count(
        n_surr = n_surr,
        sig_level = sig_level,
        num_tests = max(2L, 2L * max_lag)
    )

    meta_hash <- NULL
    if (!is.null(save_dir)) {
        ckpt_meta <- list(
            fn = "run_rolling_xi_ccf",
            pkg_version = as.character(utils::packageVersion("xiacf")),
            data_hash = compute_object_md5(list(
                x = as.numeric(x),
                y = as.numeric(y),
                time_index = time_index,
                x_name = x_name,
                y_name = y_name
            )),
            params = list(
                window_size = window_size,
                step_size = step_size,
                max_lag = max_lag,
                n_surr = n_surr,
                sig_level = sig_level,
                max_iter = max_iter
            )
        )
        meta_hash <- prepare_checkpoint_dir(save_dir, ckpt_meta)
    }

    starts <- seq(1L, n - window_size + 1L, by = step_size)
    num_windows <- length(starts)

    if (!is.null(n_cores)) {
        if (n_cores == 1L) {
            old_plan <- future::plan(future::sequential)
        } else {
            old_plan <- future::plan(future::multisession, workers = n_cores)
        }
        on.exit(future::plan(old_plan), add = TRUE)
    }

    fwer_thresh <- compute_fwer_threshold
    fwer_pval <- compute_fwer_pvalue
    atomic_save <- save_rds_atomic

    run_with_progress <- function() {
        p <- progressr::progressor(steps = num_windows)

        results_list <- foreach::foreach(
            i = 1:num_windows,
            .options.future = list(packages = c("xiacf", "stats"), seed = TRUE),
            .errorhandling = "pass"
        ) %dofuture%
            {
                p()

                ckpt_file <- if (!is.null(save_dir)) {
                    file.path(save_dir, sprintf("window_%06d.rds", i))
                } else {
                    NULL
                }
                if (!is.null(ckpt_file) && file.exists(ckpt_file)) {
                    cached <- readRDS(ckpt_file)
                    if (
                        !is.list(cached) ||
                            !identical(cached$meta_hash, meta_hash) ||
                            !is.data.frame(cached$data)
                    ) {
                        stop(sprintf(
                            "Checkpoint file '%s' does not match current run metadata or is corrupted.",
                            ckpt_file
                        ))
                    }
                    return(cached$data)
                }

                idx_start <- starts[i]
                idx_end <- idx_start + window_size - 1L
                x_win <- x[idx_start:idx_end]
                y_win <- y[idx_start:idx_end]

                # Check for zero or non-finite variance
                v_x <- stats::var(x_win)
                v_y <- stats::var(y_win)
                if (
                    is.na(v_x) ||
                        !is.finite(v_x) ||
                        v_x == 0 ||
                        is.na(v_y) ||
                        !is.finite(v_y) ||
                        v_y == 0
                ) {
                    return(NULL)
                }

                # Execute C++ engine for the window
                cpp_res <- compute_xi_ccf_maxstat_cpp(
                    x = as.numeric(x_win),
                    y = as.numeric(y_win),
                    max_lag = as.integer(max_lag),
                    n_surr = as.integer(n_surr),
                    max_iter = as.integer(max_iter),
                    both_directions = TRUE
                )

                # Calculate two independent global thresholds (+1 finite-sample correction)
                threshold_lag0 <- fwer_thresh(
                    cpp_res$max_dist_lag0,
                    sig_level = sig_level
                )

                threshold_lagged <- if (max_lag > 0L) {
                    fwer_thresh(
                        cpp_res$max_dist_lagged,
                        sig_level = sig_level
                    )
                } else {
                    NA_real_
                }

                lag_vec <- 0:max_lag
                df_window <- data.frame(
                    Window_ID = i,
                    Lead_Var = c(
                        rep(x_name, length(lag_vec)),
                        rep(y_name, length(lag_vec))
                    ),
                    Lag_Var = c(
                        rep(y_name, length(lag_vec)),
                        rep(x_name, length(lag_vec))
                    ),
                    Lag = c(lag_vec, lag_vec),
                    Xi = c(
                        as.numeric(cpp_res$xi_emp_x_leads),
                        as.numeric(cpp_res$xi_emp_y_leads)
                    ),
                    stringsAsFactors = FALSE
                )

                # Dynamic threshold assignment based on Lag
                is_lag_zero <- df_window$Lag == 0
                df_window$Global_Threshold <- NA_real_
                df_window$Global_Threshold[is_lag_zero] <- threshold_lag0
                df_window$Global_Threshold[!is_lag_zero] <- threshold_lagged

                # Calculate excess Xi above the threshold
                df_window$Xi_Excess <- pmax(
                    0,
                    df_window$Xi - df_window$Global_Threshold
                )

                # Calculate family-specific FWER-adjusted empirical p-values
                df_window$P_Value <- NA_real_
                df_window$P_Value[is_lag_zero] <- fwer_pval(
                    df_window$Xi[is_lag_zero],
                    cpp_res$max_dist_lag0
                )
                if (max_lag > 0L) {
                    df_window$P_Value[!is_lag_zero] <- fwer_pval(
                        df_window$Xi[!is_lag_zero],
                        cpp_res$max_dist_lagged
                    )
                }

                # Map timestamps if available
                if (!is.null(time_index)) {
                    df_window$Window_Start_Time <- time_index[idx_start]
                    df_window$Window_End_Time <- time_index[idx_end]
                }

                # Save checkpoint atomically with metadata hash
                if (!is.null(ckpt_file)) {
                    atomic_save(
                        list(meta_hash = meta_hash, data = df_window),
                        file = ckpt_file
                    )
                }

                return(df_window)
            }
        return(results_list)
    }

    # Execute with progress bar
    new_results_list <- progressr::with_progress(run_with_progress())

    # --- Error & Skipped Window Reporting ---
    error_items <- Filter(
        function(res) inherits(res, "error"),
        new_results_list
    )
    if (length(error_items) > 0L) {
        warning(sprintf(
            "[%d rolling windows failed] The computation failed for some windows and they were removed. First error message: %s",
            length(error_items),
            conditionMessage(error_items[[1]])
        ))
    }

    n_skipped <- sum(vapply(new_results_list, is.null, logical(1L)))
    if (n_skipped > 0L) {
        warning(sprintf(
            "[%d rolling windows skipped] Windows with zero or non-finite variance were skipped.",
            n_skipped
        ))
    }

    valid_results <- Filter(is.data.frame, new_results_list)
    if (length(valid_results) == 0L) {
        empty_df <- data.frame(
            Window_ID = integer(0),
            Lead_Var = character(0),
            Lag_Var = character(0),
            Lag = integer(0),
            Xi = numeric(0),
            Global_Threshold = numeric(0),
            Xi_Excess = numeric(0),
            P_Value = numeric(0),
            stringsAsFactors = FALSE
        )
        if (!is.null(time_index)) {
            empty_df$Window_Start_Time <- time_index[0]
            empty_df$Window_End_Time <- time_index[0]
        }
        return(empty_df)
    }

    final_df <- dplyr::bind_rows(valid_results)
    return(final_df)
}
