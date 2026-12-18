#' Rolling Window Analysis for Xi-ACF
#'
#' @param x A numeric vector representing the time series data.
#' @param time_index An optional vector representing timestamps.
#' @param window_size An integer specifying the size of the rolling window.
#' @param step_size An integer specifying the step size. Default is 1.
#' @param max_lag An integer specifying the maximum lag to compute.
#' @param n_surr An integer specifying the number of IAAFT surrogate datasets. Default is 399.
#' @param sig_level A numeric value specifying the significance level (FWER). Default is 0.05.
#' @param max_iter An integer specifying the maximum iterations for the IAAFT algorithm. Default is 100.
#' @param n_cores Optional positive integer specifying the number of worker cores.
#'   When \code{NULL} (default), the caller's existing \code{future::plan()} is
#'   respected without modification. When explicitly provided, \code{n_cores = 1}
#'   uses \code{future::sequential} and \code{n_cores > 1} temporarily switches
#'   to \code{future::multisession}, restoring the previous plan on exit.
#' @param save_dir A character string specifying the directory path to save
#'   intermediate checkpoint files (\code{window_XXXXXX.rds}). If a checkpoint
#'   file already exists for a window, its cached result is loaded and
#'   recomputation is skipped.
#'
#' @return A \code{data.frame} containing the rolling window results.
#'
#' @importFrom foreach foreach
#' @importFrom doFuture registerDoFuture %dofuture%
#' @importFrom future plan multisession sequential
#' @importFrom progressr progressor with_progress
#' @importFrom dplyr bind_rows
#' @export
run_rolling_xi_acf <- function(
    x,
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
    # --- Validate sig_level and input arguments ---
    sig_level <- validate_sig_level(sig_level)
    validate_numeric_series(x, "x", "run_rolling_xi_acf")

    window_size <- validate_scalar_int(window_size, "window_size", min_val = 3L)
    step_size <- validate_scalar_int(step_size, "step_size", min_val = 1L)
    max_lag <- validate_scalar_int(max_lag, "max_lag", min_val = 1L)
    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)

    n <- length(x)
    if (n < window_size) {
        stop("window_size must not exceed the length of the time series.")
    }

    # --- Validate time_index length ---
    if (!is.null(time_index)) {
        if (length(time_index) != n) {
            stop(
                "The length of 'time_index' must exactly match the length of the input time series."
            )
        }
    }

    if (window_size < max_lag + 2L) {
        stop("window_size must be strictly greater than max_lag + 1.")
    }

    if (!is.null(n_cores)) {
        n_cores <- validate_scalar_int(n_cores, "n_cores", min_val = 1L)
    }

    check_surrogate_count(
        n_surr = n_surr,
        sig_level = sig_level,
        num_tests = max_lag
    )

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

    if (!is.null(save_dir) && !dir.exists(save_dir)) {
        dir.create(save_dir, recursive = TRUE)
    }

    fwer_thresh <- compute_fwer_threshold
    fwer_pval <- compute_fwer_pvalue

    run_with_progress <- function() {
        p <- progressr::progressor(steps = num_windows)

        results_list <- foreach::foreach(
            i = 1:num_windows,
            .options.future = list(
                packages = c("xiacf", "stats"),
                seed = TRUE
            ),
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
                    return(readRDS(ckpt_file))
                }

                idx_start <- starts[i]
                idx_end <- idx_start + window_size - 1L
                x_win <- x[idx_start:idx_end]

                # Check for zero or non-finite variance
                v_x <- stats::var(x_win)
                if (is.na(v_x) || !is.finite(v_x) || v_x == 0) {
                    return(NULL)
                }

                # Execute C++ engine for the window
                cpp_res <- compute_xi_acf_maxstat_cpp(
                    x = as.numeric(x_win),
                    max_lag = as.integer(max_lag),
                    n_surr = as.integer(n_surr),
                    max_iter = as.integer(max_iter)
                )

                global_threshold <- fwer_thresh(
                    cpp_res$max_statistic_dist,
                    sig_level = sig_level
                )
                p_values <- fwer_pval(
                    cpp_res$xi_empirical,
                    cpp_res$max_statistic_dist
                )

                df_window <- data.frame(
                    Window_ID = i,
                    Lag = 1:max_lag,
                    Xi = as.numeric(cpp_res$xi_empirical),
                    Global_Threshold = rep(global_threshold, max_lag),
                    stringsAsFactors = FALSE
                )

                df_window$Xi_Excess <- pmax(
                    0,
                    df_window$Xi - df_window$Global_Threshold
                )
                df_window$P_Value <- p_values

                if (!is.null(time_index)) {
                    df_window$Window_Start_Time <- time_index[idx_start]
                    df_window$Window_End_Time <- time_index[idx_end]
                }

                if (!is.null(ckpt_file)) {
                    saveRDS(df_window, file = ckpt_file)
                }

                return(df_window)
            }
        return(results_list)
    }

    new_results_list <- progressr::with_progress(run_with_progress())

    # --- Error Handling & Reporting ---
    error_items <- Filter(
        function(res) inherits(res, "error"),
        new_results_list
    )
    if (length(error_items) > 0) {
        warning(sprintf(
            "[%d rolling windows failed] The computation failed for some windows and they were removed. First error message: %s",
            length(error_items),
            conditionMessage(error_items[[1]])
        ))
    }

    new_results_list <- Filter(is.data.frame, new_results_list)
    final_df <- dplyr::bind_rows(new_results_list)

    return(final_df)
}
