#' Bivariate Xi-Cross-Correlation Function
#'
#' Computes the directional Chatterjee's Xi coefficient between two time series
#' across multiple lags, with Family-Wise Error Rate (FWER) control.
#'
#' @param x A numeric vector representing the first time series.
#' @param y A numeric vector representing the second time series.
#' @param max_lag An integer specifying the maximum lag to compute. Default is 10.
#' @param n_surr An integer specifying the number of MIAAFT surrogate datasets. Default is 399.
#' @param sig_level A numeric value specifying the significance level (FWER). Default is 0.05.
#'   For backward compatibility, values greater than 0.5 (legacy confidence-level convention, e.g., 0.95)
#'   are automatically converted to \code{1 - sig_level} with a warning.
#' @param max_iter An integer specifying the maximum iterations for the MIAAFT algorithm. Default is 100.
#' @param direction A character string specifying the testing direction.
#'        "both" computes X->Y and Y->X. "x_leads" computes only X->Y. Default is "both".
#' @param ... Additional arguments (currently ignored; passing unused arguments triggers a warning).
#'
#' @details
#' \strong{MIAAFT Null Hypothesis:} Statistical significance is evaluated against
#' phase-difference-preserving Multivariate IAAFT (MIAAFT) surrogates
#' (Schreiber & Schmitz, 2000), which exactly preserve each series' empirical
#' marginal distribution and approximately preserve the auto-spectra and linear
#' cross-spectrum (all lagged linear cross-correlations) after the final
#' rank-matching step, while destroying higher-order nonlinear dependence.
#' Iterations stop when ranks reach a fixed point, the relative time-domain
#' change falls below tolerance, or \code{max_iter} is reached.
#'
#' \strong{Stationarity:} Both Chatterjee's \eqn{\xi} and Fourier-based MIAAFT
#' surrogates assume stationary inputs. Deterministic trends or shared seasonal
#' cycles should be removed (e.g., via differencing or seasonal adjustment)
#' prior to analysis.
#'
#' \strong{Dual-Family FWER Control:} To avoid the Lag-0 Masking Effect,
#' contemporaneous tests (\code{Lag == 0}) and temporal propagation tests
#' (\code{Lag > 0}) are controlled as two separate max-statistic families, each
#' at level \code{sig_level}. When simultaneous claims are made across both
#' families, the combined family-wise error rate is bounded above by
#' \code{2 * sig_level}. Users requiring strict overall FWER control at level
#' \eqn{\alpha} across both families simultaneously should specify
#' \code{sig_level = alpha / 2}.
#'
#' \strong{Finite-Sample (+1 Corrected) Thresholds and P-Values:} Within each
#' family (Lag 0 and Lag > 0), \code{Global_Threshold} is the exact order
#' statistic \eqn{M_{(k)}} with \eqn{k = \lceil (1 - \alpha)(B + 1) \rceil}
#' (clamped to \eqn{[1, B]}), and \code{P_Value} is the FWER-adjusted empirical
#' p-value \eqn{(1 + \sum_{b=1}^{B} \mathbf{1}(M_b \ge \xi_{\mathrm{obs}})) / (B + 1)}.
#' Ties are handled conservatively (\eqn{\ge} in the p-value), so
#' \code{Xi > Global_Threshold} is equivalent to \code{P_Value <= sig_level}
#' whenever \eqn{B \ge \lceil 1/\alpha \rceil - 1}.
#'
#' \strong{Baseline Linear Reference (\code{CCF_CI}):} \code{CCF_CI} provides
#' the pointwise asymptotic white-noise confidence interval
#' (\eqn{\pm z_{1-\alpha/2}/\sqrt{n}}) for Pearson's linear cross-correlation
#' as a visual reference band only; unlike \code{Global_Threshold}, it is not
#' FWER-adjusted for multiple lag comparisons.
#'
#' \strong{Tie Handling:} Each directional \code{xi_coefficient()} uses
#' Chatterjee's (2021) general tie-aware formula for the response series and the
#' exact analytical expectation over all uniform random tie-breakings of the
#' predictor series, eliminating autocorrelation-induced tie inflation and
#' discrete-response underestimation.
#'
#' @return An S3 object of class \code{xi_ccf} with components:
#' \describe{
#'   \item{data}{A tidy data frame with columns \code{Lead_Var}, \code{Lag_Var},
#'     \code{Lag}, \code{Xi}, \code{CCF} (linear Pearson CCF), \code{CCF_CI},
#'     \code{Global_Threshold}, \code{Xi_Excess}
#'     (\code{pmax(0, Xi - Global_Threshold)}), and \code{P_Value} (family-wise
#'     FWER-adjusted empirical p-value).}
#'   \item{n, max_lag, n_surr, sig_level, max_iter, direction, x_name, y_name}{Analysis metadata.}
#'   \item{null_dist}{List with numeric vectors \code{lag0} and \code{lagged}
#'     (\code{numeric(0)} when \code{max_lag == 0}).}
#' }
#' @examples
#' \donttest{
#' set.seed(42)
#' x <- rnorm(100)
#' y <- c(0, x[-100]^2) + rnorm(100, sd = 0.2)
#' res <- xi_ccf(x, y, max_lag = 5, n_surr = 399)
#' print(res)
#' }
#' @export
xi_ccf <- function(
    x,
    y,
    max_lag = 10,
    n_surr = 399,
    sig_level = 0.05,
    max_iter = 100,
    direction = c("both", "x_leads"),
    ...
) {
    warn_unused_dots(..., fn_name = "xi_ccf")

    # Parse direction argument
    direction <- match.arg(direction)
    both_directions <- (direction == "both")

    # Extract variable names for plotting
    x_name <- paste(deparse(substitute(x)), collapse = "")
    y_name <- paste(deparse(substitute(y)), collapse = "")

    # --- Validate sig_level and input arguments ---
    sig_level <- validate_sig_level(sig_level)

    validate_numeric_series(x, "x", "xi_ccf")
    validate_numeric_series(y, "y", "xi_ccf")

    if (length(x) != length(y)) {
        stop("Time series 'x' and 'y' must have the same length.")
    }

    max_lag <- validate_scalar_int(max_lag, "max_lag", min_val = 0L)
    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)

    n <- length(x)
    if (n < 2L || max_lag > n - 2L) {
        stop(sprintf(
            "Time series length (%d) is too short for max_lag = %d.",
            n,
            max_lag
        ))
    }

    v_x <- stats::var(x)
    v_y <- stats::var(y)
    if (is.na(v_x) || !is.finite(v_x) || is.na(v_y) || !is.finite(v_y)) {
        stop("Time series 'x' and 'y' must have finite variance.")
    }
    if (v_x == 0 || v_y == 0) {
        stop("Time series 'x' and 'y' must have non-zero variance.")
    }

    # Dynamic calculation of family size for Dual-Family FWER control
    num_tests_lag0 <- if (both_directions) 2 else 1
    num_tests_lagged <- if (both_directions) 2 * max_lag else max_lag

    # Use the maximum family size between Lag 0 and Lag > 0 for surrogate stability check
    num_tests <- max(num_tests_lag0, num_tests_lagged)

    check_surrogate_count(
        n_surr = n_surr,
        sig_level = sig_level,
        num_tests = num_tests
    )

    # Execute C++ engine
    cpp_res <- compute_xi_ccf_maxstat_cpp(
        x = as.numeric(x),
        y = as.numeric(y),
        max_lag = as.integer(max_lag),
        n_surr = as.integer(n_surr),
        max_iter = as.integer(max_iter),
        both_directions = both_directions
    )

    # Calculate two independent global thresholds (+1 finite-sample correction)
    threshold_lag0 <- compute_fwer_threshold(
        cpp_res$max_dist_lag0,
        sig_level = sig_level
    )
    threshold_lagged <- if (max_lag > 0L) {
        compute_fwer_threshold(
            cpp_res$max_dist_lagged,
            sig_level = sig_level
        )
    } else {
        NA_real_
    }

    # =========================================================================
    # Compute linear CCF and Confidence Interval (CI)
    # Note: In standard stats::ccf(), negative lags represent X->Y,
    # and positive lags represent Y->X.
    # =========================================================================
    ccf_obj <- stats::ccf(
        as.numeric(x),
        as.numeric(y),
        lag.max = max_lag,
        plot = FALSE
    )

    # X leads Y (lag 0 to max_lag): extract and reverse the negative lag side of CCF
    ccf_x_leads <- rev(as.vector(ccf_obj$acf[1:(max_lag + 1)]))
    # Y leads X (lag 0 to max_lag): extract the positive lag side of CCF
    ccf_y_leads <- as.vector(ccf_obj$acf[(max_lag + 1):(2 * max_lag + 1)])

    # Asymptotic confidence interval for CCF
    ccf_ci <- stats::qnorm(1 - sig_level / 2) / sqrt(n)

    # Format output into a tidy data frame
    lag_vec <- 0:max_lag

    if (both_directions) {
        # Bind both directions vertically (Long format)
        res_df <- data.frame(
            Lead_Var = c(
                rep(x_name, length(lag_vec)),
                rep(y_name, length(lag_vec))
            ),
            Lag_Var = c(
                rep(y_name, length(lag_vec)),
                rep(x_name, length(lag_vec))
            ),
            Lag = c(lag_vec, lag_vec),
            Xi = c(cpp_res$xi_emp_x_leads, cpp_res$xi_emp_y_leads),
            CCF = c(ccf_x_leads, ccf_y_leads),
            CCF_CI = rep(ccf_ci, 2 * length(lag_vec)),
            stringsAsFactors = FALSE
        )
    } else {
        # X leads Y only
        res_df <- data.frame(
            Lead_Var = rep(x_name, length(lag_vec)),
            Lag_Var = rep(y_name, length(lag_vec)),
            Lag = lag_vec,
            Xi = cpp_res$xi_emp_x_leads,
            CCF = ccf_x_leads,
            CCF_CI = rep(ccf_ci, length(lag_vec)),
            stringsAsFactors = FALSE
        )
    }

    # Dynamic threshold and empirical p-value assignment based on Lag
    is_lag_zero <- res_df$Lag == 0
    res_df$Global_Threshold <- NA_real_
    res_df$Global_Threshold[is_lag_zero] <- threshold_lag0
    res_df$Global_Threshold[!is_lag_zero] <- threshold_lagged

    # Calculate Xi_Excess
    res_df$Xi_Excess <- pmax(0, res_df$Xi - res_df$Global_Threshold)

    # Calculate family-specific FWER-adjusted empirical p-values
    res_df$P_Value <- NA_real_
    res_df$P_Value[is_lag_zero] <- compute_fwer_pvalue(
        res_df$Xi[is_lag_zero],
        cpp_res$max_dist_lag0
    )
    if (max_lag > 0L) {
        res_df$P_Value[!is_lag_zero] <- compute_fwer_pvalue(
            res_df$Xi[!is_lag_zero],
            cpp_res$max_dist_lagged
        )
    }

    # Construct output object
    out <- list(
        data = res_df,
        n = n,
        max_lag = max_lag,
        n_surr = n_surr,
        sig_level = sig_level,
        max_iter = max_iter,
        direction = direction,
        x_name = x_name,
        y_name = y_name,
        null_dist = list(
            lag0 = as.numeric(cpp_res$max_dist_lag0),
            lagged = if (max_lag > 0L) {
                as.numeric(cpp_res$max_dist_lagged)
            } else {
                numeric(0)
            }
        )
    )

    class(out) <- "xi_ccf"
    return(out)
}

#' Print method for xi_ccf
#' @param x An object of class \code{xi_ccf}.
#' @param ... Additional arguments passed to print.
#' @return The original object \code{x} invisibly.
#' @importFrom utils head
#' @export
print.xi_ccf <- function(x, ...) {
    cat("\n=== Bivariate Xi-Cross-Correlation (CCF) ===\n")
    cat(sprintf("Variables: %s, %s\n", x$x_name, x$y_name))
    cat(sprintf("Time series length: %d\n", x$n))
    cat(sprintf("Max Lag: %d\n", x$max_lag))
    cat(sprintf("Direction: %s\n", x$direction))
    cat(sprintf("Surrogates (MIAAFT): %d\n", x$n_surr))
    cat(sprintf("Significance Level: %g (FWER controlled)\n", x$sig_level))
    cat("============================================\n")

    # Safely extract significant paths
    display_cols <- intersect(
        c(
            "Lead_Var",
            "Lag_Var",
            "Lag",
            "Xi",
            "CCF",
            "Global_Threshold",
            "Xi_Excess",
            "P_Value"
        ),
        colnames(x$data)
    )
    sig_data <- x$data[
        which(x$data$Xi_Excess > 0),
        display_cols,
        drop = FALSE
    ]

    if (nrow(sig_data) == 0) {
        cat(
            "No significant directional dependencies found above the global threshold.\n"
        )
    } else {
        cat("Top 5 Strongest Directional Dependencies:\n")
        print(
            utils::head(sig_data[order(-sig_data$Xi_Excess), , drop = FALSE], 5),
            digits = 4,
            row.names = FALSE
        )
    }
    cat("\n")
    invisible(x)
}
