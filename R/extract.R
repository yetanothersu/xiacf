#' Extract Univariate Xi-ACF from a Multivariate Xi-Matrix
#'
#' @param obj An object of class \code{xi_matrix}.
#' @param var A character string specifying the variable name to extract.
#' @param n_surr An integer specifying the number of IAAFT surrogate datasets.
#'   Defaults to the parent \code{xi_matrix} setting (\code{obj$n_surr}). Must
#'   be greater than or equal to \code{obj$n_surr} to preserve or improve Monte
#'   Carlo precision.
#' @param max_iter An optional integer specifying the maximum IAAFT iterations.
#'   Defaults to \code{NULL}, which inherits \code{obj$max_iter} (or \code{100L}
#'   for legacy objects without \code{max_iter}). When provided, must be greater
#'   than or equal to the parent setting.
#' @param ... Additional arguments passed to \code{xi_acf}. Overriding
#'   \code{max_lag} or \code{sig_level} is explicitly forbidden to prevent
#'   post-hoc p-hacking.
#'
#' @return An object of class \code{xi_acf}.
#' @note
#' This function performs a fresh re-calculation of the surrogate data distribution specifically for the targeted variable.
#' As a result, the following properties apply:
#' 1. **Anti p-hacking Parameter Inheritance:** Both \code{max_lag} and \code{sig_level} are strictly inherited from the parent \code{xi_matrix} object and cannot be overridden. Precision parameters (\code{n_surr} and \code{max_iter}) may only be kept equal to or increased above the parent setting.
#' 2. **FWER Recalibration:** The global threshold is recalibrated for the univariate family (\code{max_lag} tests), typically making it less conservative than the multivariate matrix threshold and restoring statistical power for the specific variable.
#' 3. **Monte Carlo Variation:** Due to the randomized nature of surrogate data generation, slight numerical variations in thresholds and p-values may occur unless a random seed is explicitly set (e.g., \code{set.seed()}) immediately prior to calling this extraction function.
#' @export
extract_xi_acf <- function(obj, var, n_surr = obj$n_surr, max_iter = NULL, ...) {
    if (!inherits(obj, "xi_matrix")) {
        stop("Object must be of class 'xi_matrix'.")
    }

    dots <- list(...)
    if (any(c("max_lag", "sig_level") %in% names(dots))) {
        stop(
            "Cannot override 'max_lag' or 'sig_level' in extract_xi_acf() to prevent post-hoc p-hacking. Call xi_acf() directly if you intend to change the testing specification."
        )
    }

    if (is.null(obj$max_lag) || obj$max_lag < 1L) {
        stop(
            "Cannot extract univariate Xi-ACF from a xi_matrix object with max_lag < 1 because xi_acf() excludes Lag 0."
        )
    }

    raw_data_name <- "data_raw"
    if (is.null(obj[[raw_data_name]])) {
        stop(
            "Raw data is not preserved in the xi_matrix object. Cannot compute on-demand ACF."
        )
    }

    if (!(var %in% colnames(obj[[raw_data_name]]))) {
        stop(sprintf(
            "Variable '%s' not found in the original matrix data.",
            var
        ))
    }

    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    if (n_surr < obj$n_surr) {
        stop(sprintf(
            "'n_surr' in extract_xi_acf() must be greater than or equal to the parent xi_matrix setting (%d) to preserve or improve Monte Carlo precision.",
            as.integer(obj$n_surr)
        ))
    }

    parent_max_iter <- if (is.null(obj$max_iter)) {
        100L
    } else {
        as.integer(obj$max_iter)
    }
    if (is.null(max_iter)) {
        max_iter <- parent_max_iter
    } else {
        max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)
        if (max_iter < parent_max_iter) {
            stop(sprintf(
                "'max_iter' in extract_xi_acf() must be greater than or equal to the parent xi_matrix setting (%d) to preserve or improve IAAFT convergence precision.",
                parent_max_iter
            ))
        }
    }

    x_raw <- obj[[raw_data_name]][[var]]

    # Re-calculate xi_acf on demand
    res <- xi_acf(
        x = x_raw,
        max_lag = obj$max_lag,
        n_surr = n_surr,
        sig_level = obj$sig_level,
        max_iter = max_iter,
        ...
    )

    # Clean up the messy deparsed variable name
    res$x_name <- var

    return(res)
}

#' Extract Bivariate Xi-CCF from a Multivariate Xi-Matrix
#'
#' @param obj An object of class \code{xi_matrix}.
#' @param var_x A character string specifying the lead variable.
#' @param var_y A character string specifying the lag variable.
#' @param direction A character string specifying the testing direction:
#'   \code{"both"} (default) or \code{"x_leads"}.
#' @param n_surr An integer specifying the number of MIAAFT surrogate datasets.
#'   Defaults to the parent \code{xi_matrix} setting (\code{obj$n_surr}). Must
#'   be greater than or equal to \code{obj$n_surr} to preserve or improve Monte
#'   Carlo precision.
#' @param max_iter An optional integer specifying the maximum MIAAFT iterations.
#'   Defaults to \code{NULL}, which inherits \code{obj$max_iter} (or \code{100L}
#'   for legacy objects without \code{max_iter}). When provided, must be greater
#'   than or equal to the parent setting.
#' @param ... Additional arguments passed to \code{xi_ccf}. Overriding
#'   \code{max_lag} or \code{sig_level} is explicitly forbidden to prevent
#'   post-hoc p-hacking.
#'
#' @return An object of class \code{xi_ccf}.
#' @note
#' This function performs a fresh re-calculation of the surrogate data distribution specifically for the targeted variable pair.
#' As a result, the following properties apply:
#' 1. **Anti p-hacking Parameter Inheritance:** Both \code{max_lag} and \code{sig_level} are strictly inherited from the parent \code{xi_matrix} object and cannot be overridden. Precision parameters (\code{n_surr} and \code{max_iter}) may only be kept equal to or increased above the parent setting.
#' 2. **FWER Recalibration:** The global threshold is recalibrated for the bivariate case, typically making it less conservative than the multivariate matrix threshold and restoring statistical power for the specific pathway.
#' 3. **Monte Carlo Variation:** Due to the randomized nature of surrogate data generation, slight numerical variations in thresholds and p-values may occur unless a random seed is explicitly set (e.g., \code{set.seed()}) immediately prior to calling this extraction function.
#' @export
extract_xi_ccf <- function(
    obj,
    var_x,
    var_y,
    direction = c("both", "x_leads"),
    n_surr = obj$n_surr,
    max_iter = NULL,
    ...
) {
    if (!inherits(obj, "xi_matrix")) {
        stop("Object must be of class 'xi_matrix'.")
    }

    direction <- match.arg(direction)

    dots <- list(...)
    if (any(c("max_lag", "sig_level") %in% names(dots))) {
        stop(
            "Cannot override 'max_lag' or 'sig_level' in extract_xi_ccf() to prevent post-hoc p-hacking. Call xi_ccf() directly if you intend to change the testing specification."
        )
    }

    raw_data_name <- "data_raw"
    if (is.null(obj[[raw_data_name]])) {
        stop(
            "Raw data is not preserved in the xi_matrix object. Cannot compute on-demand CCF."
        )
    }

    if (
        !(var_x %in% colnames(obj[[raw_data_name]])) ||
            !(var_y %in% colnames(obj[[raw_data_name]]))
    ) {
        stop(sprintf(
            "Variables '%s' and/or '%s' not found in the original matrix data.",
            var_x,
            var_y
        ))
    }

    n_surr <- validate_scalar_int(n_surr, "n_surr", min_val = 1L)
    if (n_surr < obj$n_surr) {
        stop(sprintf(
            "'n_surr' in extract_xi_ccf() must be greater than or equal to the parent xi_matrix setting (%d) to preserve or improve Monte Carlo precision.",
            as.integer(obj$n_surr)
        ))
    }

    parent_max_iter <- if (is.null(obj$max_iter)) {
        100L
    } else {
        as.integer(obj$max_iter)
    }
    if (is.null(max_iter)) {
        max_iter <- parent_max_iter
    } else {
        max_iter <- validate_scalar_int(max_iter, "max_iter", min_val = 1L)
        if (max_iter < parent_max_iter) {
            stop(sprintf(
                "'max_iter' in extract_xi_ccf() must be greater than or equal to the parent xi_matrix setting (%d) to preserve or improve MIAAFT convergence precision.",
                parent_max_iter
            ))
        }
    }

    # Re-calculate xi_ccf on demand
    res <- xi_ccf(
        x = obj[[raw_data_name]][[var_x]],
        y = obj[[raw_data_name]][[var_y]],
        max_lag = obj$max_lag,
        n_surr = n_surr,
        sig_level = obj$sig_level,
        max_iter = max_iter,
        direction = direction,
        ...
    )

    # Capture the messy auto-generated names from substitute()
    old_x <- res$x_name
    old_y <- res$y_name

    # Override the metadata names
    res$x_name <- var_x
    res$y_name <- var_y

    # Clean up the data frame columns so autoplot facet labels are elegant
    if (!is.null(res$data$Lead_Var)) {
        res$data$Lead_Var[res$data$Lead_Var == old_x] <- var_x
        res$data$Lead_Var[res$data$Lead_Var == old_y] <- var_y
    }
    if (!is.null(res$data$Lag_Var)) {
        res$data$Lag_Var[res$data$Lag_Var == old_x] <- var_x
        res$data$Lag_Var[res$data$Lag_Var == old_y] <- var_y
    }

    return(res)
}
