#' @importFrom Rcpp evalCpp
#' @useDynLib xiacf, .registration = TRUE
NULL

#' Compute empirical Xi-ACF and its significance via IAAFT surrogates
#'
#' @param x A numeric vector representing the time series data. Must not contain missing values (NA) or be a constant.
#' @param max_lag An integer specifying the maximum lag to compute. Default is 10.
#' @param n_surr An integer specifying the number of surrogate datasets to generate. Default is 399.
#' @param sig_level A numeric value between 0 and 1 specifying the significance level. Default is 0.05.
#'   For backward compatibility, values greater than 0.5 (legacy confidence-level convention, e.g., 0.95)
#'   are automatically converted to \code{1 - sig_level} with a warning.
#' @param max_iter An integer specifying the maximum iterations for the IAAFT algorithm. Default is 100.
#' @param ... Additional arguments (currently ignored; passing unused arguments triggers a warning).
#'
#' @details
#' \strong{Finite-Sample (+1 Corrected) FWER Control:} Both \code{Global_Threshold}
#' and \code{Pointwise_Threshold} are computed as the exact finite-sample order
#' statistic \eqn{M_{(k)}} with \eqn{k = \lceil (1 - \alpha)(B + 1) \rceil}
#' (clamped to \eqn{[1, B]}). The \code{P_Value} column reports the FWER-adjusted
#' global empirical p-value corresponding to \code{Global_Threshold} (not
#' \code{Pointwise_Threshold}):
#' \deqn{p = \frac{1 + \sum_{b=1}^{B} \mathbf{1}(M_b \ge \xi_{\mathrm{obs}})}{B + 1}.}
#' Because the threshold uses the matching rank statistic (handling ties
#' conservatively via \eqn{\ge} in the p-value), \code{Xi > Global_Threshold}
#' is equivalent to \code{P_Value <= sig_level} whenever \eqn{B \ge \lceil 1/\alpha \rceil - 1}.
#'
#' \strong{Stationarity and IAAFT Convergence:} Both Chatterjee's \eqn{\xi} and
#' Fourier-based IAAFT surrogates assume a stationary series. Deterministic
#' trends or strong seasonal cycles should be removed (e.g., via differencing
#' or seasonal adjustment) prior to analysis. IAAFT iterations stop when ranks
#' reach a fixed point, the relative time-domain change falls below tolerance,
#' or \code{max_iter} iterations are reached.
#'
#' \strong{Baseline Linear Reference (\code{ACF_CI}):} \code{ACF_CI} provides
#' the pointwise asymptotic white-noise confidence interval
#' (\eqn{\pm z_{1-\alpha/2}/\sqrt{n}}) for Pearson's linear autocorrelation as
#' a visual reference band only; unlike \code{Global_Threshold}, it is not
#' FWER-adjusted for multiple lag comparisons.
#'
#' @return An S3 object of class \code{xi_acf} with components:
#' \describe{
#'   \item{data}{A data frame with columns \code{Lag}, \code{ACF} (linear
#'     Pearson ACF), \code{Xi} (empirical Chatterjee's \eqn{\xi}),
#'     \code{Pointwise_Threshold}, \code{Global_Threshold}, \code{ACF_CI},
#'     \code{Xi_Excess} (\code{pmax(0, Xi - Global_Threshold)}), and
#'     \code{P_Value} (FWER-adjusted empirical p-value).}
#'   \item{n, max_lag, n_surr, sig_level, max_iter}{Analysis metadata.}
#'   \item{null_dist}{List containing numeric vector \code{max_stat} of length
#'     \code{n_surr} with the surrogate max-statistic null distribution.}
#' }
#' @examples
#' \donttest{
#' set.seed(42)
#' x <- rnorm(100)
#' res <- xi_acf(x, max_lag = 5, n_surr = 399)
#' print(res)
#' }
#' @export
xi_acf <- function(
    x,
    max_lag = 10,
    n_surr = 399,
    sig_level = 0.05,
    max_iter = 100,
    ...
) {
    warn_unused_dots(..., fn_name = "xi_acf")

    # --- Validate sig_level and input arguments ---
    sig_level <- validate_sig_level(sig_level)
    validate_numeric_series(x, "x", "xi_acf")

    max_lag <- validate_scalar_int(max_lag, "max_lag", min_val = 1L)
    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)

    n <- length(x)
    if (n < 3L || max_lag > n - 2L) {
        stop(sprintf(
            "Time series length (%d) is too short for max_lag = %d. Minimum length required is %.0f.",
            n,
            max_lag,
            as.numeric(max_lag) + 2
        ))
    }
    v_x <- stats::var(x)
    if (is.na(v_x) || !is.finite(v_x)) {
        stop("Input 'x' has non-finite variance. Xi coefficient cannot be computed.")
    }
    if (v_x == 0) {
        stop(
            "Input 'x' has zero variance (constant series). Xi coefficient cannot be computed."
        )
    }

    check_surrogate_count(
        n_surr = n_surr,
        sig_level = sig_level,
        num_tests = max_lag
    )

    acf_vals <- as.numeric(stats::acf(x, lag.max = max_lag, plot = FALSE)$acf[
        -1
    ])

    cpp_res <- compute_xi_acf_maxstat_cpp(
        x = as.numeric(x),
        max_lag = as.integer(max_lag),
        n_surr = as.integer(n_surr),
        max_iter = as.integer(max_iter)
    )

    pointwise_threshold <- as.numeric(apply(
        cpp_res$pointwise_dist,
        1L,
        compute_fwer_threshold,
        sig_level = sig_level
    ))
    global_threshold <- compute_fwer_threshold(
        cpp_res$max_statistic_dist,
        sig_level = sig_level
    )
    p_values <- compute_fwer_pvalue(
        cpp_res$xi_empirical,
        cpp_res$max_statistic_dist
    )

    acf_ci <- stats::qnorm(1 - sig_level / 2) / sqrt(n)

    df_res <- data.frame(
        Lag = 1:max_lag,
        ACF = acf_vals,
        Xi = as.numeric(cpp_res$xi_empirical),
        Pointwise_Threshold = pointwise_threshold,
        Global_Threshold = rep(global_threshold, max_lag),
        ACF_CI = rep(acf_ci, max_lag)
    )

    df_res$Xi_Excess <- pmax(0, df_res$Xi - df_res$Global_Threshold)
    df_res$P_Value <- p_values

    structure(
        list(
            data = df_res,
            n = n,
            max_lag = max_lag,
            n_surr = n_surr,
            sig_level = sig_level,
            max_iter = max_iter,
            null_dist = list(
                max_stat = as.numeric(cpp_res$max_statistic_dist)
            )
        ),
        class = "xi_acf"
    )
}

#' @rdname xi_acf
#' @export
print.xi_acf <- function(x, ...) {
    cat("\n=== Univariate Xi-Autocorrelation Function ===\n")
    cat(sprintf("Time series length: %d\n", x$n))
    cat(sprintf("Max Lag: %d\n", x$max_lag))
    cat(sprintf("Surrogates (IAAFT): %d\n", x$n_surr))
    cat(sprintf("Significance Level: %g (FWER controlled)\n", x$sig_level))
    cat("==============================================\n")

    display_cols <- intersect(
        c("Lag", "Xi", "Global_Threshold", "Xi_Excess", "P_Value"),
        colnames(x$data)
    )
    sig_data <- x$data[
        which(x$data$Xi_Excess > 0),
        display_cols,
        drop = FALSE
    ]

    if (nrow(sig_data) == 0) {
        cat(
            "No significant autocorrelations found above the global threshold.\n"
        )
    } else {
        cat("Significant Lags:\n")
        print(sig_data, digits = 4, row.names = FALSE)
    }
    cat("\n")
    invisible(x)
}
