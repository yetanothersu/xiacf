#' Multivariate Xi-Correlogram Matrix
#'
#' Computes the pairwise directional Chatterjee's Xi coefficient for a multivariate time series.
#'
#' @param x A numeric matrix or data.frame containing the multivariate time series (columns = variables).
#' @param max_lag An integer specifying the maximum positive lag to compute. Default is 10.
#' @param n_surr An integer specifying the number of MIAAFT surrogate datasets. Default is 399.
#' @param sig_level A numeric value between 0 and 1 specifying the significance level. Default is 0.05.
#'   For backward compatibility, values greater than 0.5 (legacy confidence-level convention, e.g., 0.95)
#'   are automatically converted to \code{1 - sig_level} with a warning.
#' @param max_iter An integer specifying the maximum iterations for the MIAAFT algorithm. Default is 100.
#' @param ... Additional arguments (currently ignored; passing unused arguments triggers a warning).
#'
#' @details
#' \strong{MIAAFT Null Hypothesis:} Statistical significance is evaluated against
#' phase-difference-preserving Multivariate IAAFT (MIAAFT) surrogates
#' (Schreiber & Schmitz, 2000), exactly preserving each variable's empirical
#' marginal distribution and approximately preserving auto-spectra and pairwise
#' linear cross-spectra after the final rank-matching step, while destroying
#' nonlinear cross-dependence. Iterations stop when ranks reach a fixed point,
#' the relative time-domain change falls below tolerance, or \code{max_iter} is
#' reached.
#'
#' \strong{Stationarity:} Both Chatterjee's \eqn{\xi} and Fourier-based MIAAFT
#' surrogates assume stationary inputs. Deterministic trends or shared seasonal
#' cycles should be removed prior to analysis.
#'
#' \strong{Dual-Family FWER Control:} Diagonal elements (autocorrelations) are
#' excluded from the FWER search space. Off-diagonal contemporaneous edges
#' (\code{Lag == 0}) and lagged temporal edges (\code{Lag > 0}) are evaluated
#' against two separate max-statistic null distributions, each controlled at
#' level \code{sig_level}. When simultaneous claims are made across both
#' families, the combined family-wise error rate is bounded above by
#' \code{2 * sig_level} (use \code{sig_level = alpha / 2} for strict combined
#' control at \eqn{\alpha}).
#'
#' \strong{Finite-Sample (+1 Corrected) Thresholds and P-Values:} Within each
#' off-diagonal family (Lag 0 and Lag > 0), \code{Global_Threshold} is the exact
#' order statistic \eqn{M_{(k)}} with \eqn{k = \lceil (1 - \alpha)(B + 1) \rceil}
#' (clamped to \eqn{[1, B]}), and \code{P_Value} is the FWER-adjusted empirical
#' p-value \eqn{(1 + \sum_{b=1}^{B} \mathbf{1}(M_b \ge \xi_{\mathrm{obs}})) / (B + 1)}.
#' Ties are handled conservatively (\eqn{\ge} in the p-value), so
#' \code{Xi > Global_Threshold} is equivalent to \code{P_Value <= sig_level}
#' whenever \eqn{B \ge \lceil 1/\alpha \rceil - 1}. Diagonal (self-loop) rows
#' receive \code{NA} for \code{Global_Threshold}, \code{Xi_Excess}, and \code{P_Value}.
#'
#' \strong{Tie Handling:} Pairwise \code{xi_coefficient()} values use
#' Chatterjee's (2021) general tie-aware formula for the lagging variable and
#' the exact analytical expectation over all uniform random tie-breakings of the
#' leading variable.
#'
#' @return An S3 object of class \code{xi_matrix} with components:
#' \describe{
#'   \item{data}{A tidy data frame with columns \code{Lead_Var}, \code{Lag_Var},
#'     \code{Lag}, \code{Xi}, \code{Global_Threshold}, \code{Xi_Excess}
#'     (\code{pmax(0, Xi - Global_Threshold)}), and \code{P_Value} (all three
#'     \code{NA} on diagonal self-loops).}
#'   \item{n, p, max_lag, n_surr, sig_level, max_iter, var_names}{Analysis metadata.}
#'   \item{data_raw}{Data frame copy of the input matrix used by
#'     \code{extract_xi_acf()} and \code{extract_xi_ccf()}.}
#'   \item{null_dist}{List with numeric vectors \code{lag0} and \code{lagged}
#'     (\code{numeric(0)} when \code{max_lag == 0}).}
#' }
#' @examples
#' \donttest{
#' set.seed(42)
#' df <- data.frame(A = rnorm(100), B = rnorm(100))
#' res <- xi_matrix(df, max_lag = 3, n_surr = 399)
#' print(res)
#' }
#' @importFrom stats var
#' @export
xi_matrix <- function(
    x,
    max_lag = 10,
    n_surr = 399,
    sig_level = 0.05,
    max_iter = 100,
    ...
) {
    warn_unused_dots(..., fn_name = "xi_matrix")

    # --- Validate sig_level and input arguments ---
    sig_level <- validate_sig_level(sig_level)

    if (!is.matrix(x) && !is.data.frame(x)) {
        stop("Input 'x' must be a numeric matrix or data.frame.")
    }
    x_mat <- as.matrix(x)

    if (!is.numeric(x_mat)) {
        stop("Input 'x' must be completely numeric.")
    }
    if (any(is.na(x_mat))) {
        stop(
            "Input 'x' contains NA values. Please handle them before running xi_matrix()."
        )
    }
    if (any(!is.finite(x_mat))) {
        stop(
            "Input 'x' contains non-finite values (Inf/-Inf). Please handle them before running xi_matrix()."
        )
    }

    max_lag <- validate_scalar_int(max_lag, "max_lag", min_val = 0L)
    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)

    n <- nrow(x_mat)
    p <- ncol(x_mat)

    if (p < 2L) {
        stop(
            "Input 'x' must have at least 2 columns to compute pairwise correlations."
        )
    }
    if (n < 2L || max_lag > n - 2L) {
        stop(sprintf(
            "Time series length (%d) is too short for max_lag = %d.",
            n,
            max_lag
        ))
    }

    var_names <- colnames(x)
    if (is.null(var_names)) {
        var_names <- paste0("V", seq_len(p))
    } else {
        if (any(is.na(var_names)) || any(!nzchar(trimws(var_names)))) {
            stop("Column names of 'x' must be non-empty and non-NA.")
        }
        if (anyDuplicated(var_names)) {
            stop("Column names of 'x' must be unique.")
        }
    }

    for (j in 1:p) {
        v_j <- stats::var(x_mat[, j])
        if (is.na(v_j) || !is.finite(v_j)) {
            stop(sprintf(
                "Variable '%s' has non-finite variance. Matrix calculations cannot proceed.",
                var_names[j]
            ))
        }
        if (v_j == 0) {
            stop(sprintf(
                "Variable '%s' has zero variance. Matrix calculations cannot proceed.",
                var_names[j]
            ))
        }
    }

    num_pairs <- p * (p - 1)

    # Family A (Lag 0) has 'num_pairs' tests.
    # Family B (Lag > 0) has 'num_pairs * max_lag' tests.
    # We use the maximum family size to evaluate the required number of surrogates.
    num_tests <- num_pairs * max(1, max_lag)

    check_surrogate_count(
        n_surr = n_surr,
        sig_level = sig_level,
        num_tests = num_tests
    )

    # Execute C++ engine for the entire matrix
    cpp_res <- compute_xi_matrix_maxstat_cpp(
        X = x_mat,
        max_lag = as.integer(max_lag),
        n_surr = as.integer(n_surr),
        max_iter = as.integer(max_iter)
    )

    # Extract results and populate dataframe via vectorized grid indexing
    # Preserves row ordering: i (outer), j (middle), k (inner)
    grid <- expand.grid(
        k = 0:max_lag,
        j = seq_len(p),
        i = seq_len(p),
        KEEP.OUT.ATTRS = FALSE
    )
    res_df <- data.frame(
        Lead_Var = var_names[grid$i],
        Lag_Var = var_names[grid$j],
        Lag = as.integer(grid$k),
        Xi = as.numeric(cpp_res$xi_emp[cbind(grid$i, grid$j, grid$k + 1L)]),
        stringsAsFactors = FALSE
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

    # Identify row attributes by matrix index (never solely by name)
    is_self <- grid$i == grid$j
    is_lag_zero <- res_df$Lag == 0

    # Dynamic threshold assignment (Disable for autocorrelation by setting to NA)
    res_df$Global_Threshold <- NA_real_
    res_df$Global_Threshold[!is_self & is_lag_zero] <- threshold_lag0 # Strict threshold for Lag 0 confounding
    res_df$Global_Threshold[!is_self & !is_lag_zero] <- threshold_lagged # Normal threshold for Lag > 0 propagation

    # Calculate Xi_Excess
    res_df$Xi_Excess <- NA_real_
    res_df$Xi_Excess[!is_self] <- pmax(
        0,
        res_df$Xi[!is_self] - res_df$Global_Threshold[!is_self]
    )

    # Calculate family-specific FWER-adjusted empirical p-values (NA on diagonal)
    res_df$P_Value <- NA_real_
    off_lag0 <- !is_self & is_lag_zero
    res_df$P_Value[off_lag0] <- compute_fwer_pvalue(
        res_df$Xi[off_lag0],
        cpp_res$max_dist_lag0
    )
    if (max_lag > 0L) {
        off_lagged <- !is_self & !is_lag_zero
        res_df$P_Value[off_lagged] <- compute_fwer_pvalue(
            res_df$Xi[off_lagged],
            cpp_res$max_dist_lagged
        )
    }

    # Store raw data for extractors
    df_raw <- as.data.frame(x_mat)
    colnames(df_raw) <- var_names

    out <- list(
        data = res_df,
        n = n,
        p = p,
        max_lag = max_lag,
        n_surr = n_surr,
        sig_level = sig_level,
        max_iter = max_iter,
        var_names = var_names,
        data_raw = df_raw,
        null_dist = list(
            lag0 = as.numeric(cpp_res$max_dist_lag0),
            lagged = if (max_lag > 0L) {
                as.numeric(cpp_res$max_dist_lagged)
            } else {
                numeric(0)
            }
        )
    )

    class(out) <- "xi_matrix"
    return(out)
}

#' Print method for xi_matrix
#' @param x An object of class \code{xi_matrix}.
#' @param ... Additional arguments passed to print.
#' @return The original object \code{x} invisibly.
#' @importFrom utils head
#' @export
print.xi_matrix <- function(x, ...) {
    cat("\n=== Multivariate Xi-Correlogram Matrix ===\n")
    cat(sprintf(
        "Variables: %d (%s)\n",
        x$p,
        paste(x$var_names, collapse = ", ")
    ))
    cat(sprintf("Time series length: %d\n", x$n))
    cat(sprintf("Max Lag: %d\n", x$max_lag))
    cat(sprintf("Surrogates (MIAAFT): %d\n", x$n_surr))
    cat(sprintf("Significance Level: %g (FWER controlled)\n", x$sig_level))
    cat("==========================================\n")

    display_cols <- intersect(
        c(
            "Lead_Var",
            "Lag_Var",
            "Lag",
            "Xi",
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
            "No significant multivariate dependencies found above the global threshold.\n"
        )
    } else {
        cat("Top 5 Strongest Non-linear Directional Dependencies:\n")
        print(
            utils::head(sig_data[order(-sig_data$Xi_Excess), , drop = FALSE], 5),
            digits = 4,
            row.names = FALSE
        )
    }
    cat("\n")
    invisible(x)
}
