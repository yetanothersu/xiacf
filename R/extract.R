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
#'   \code{max_lag} or \code{sig_level} is disallowed as a guardrail against
#'   silently relaxing the parent testing specification.
#'
#' @return An S3 object of class \code{xi_acf}. See \code{\link{xi_acf}} for
#'   the returned structure and column definitions.
#' @note
#' This function performs a fresh re-calculation of the surrogate data distribution specifically for the targeted variable.
#' As a result, the following properties apply:
#' 1. **Parameter Inheritance Guardrail:** Both \code{max_lag} and \code{sig_level} are inherited from the parent \code{xi_matrix} object and cannot be overridden via \code{...}. Precision parameters (\code{n_surr} and \code{max_iter}) may only be kept equal to or increased above the parent setting.
#' 2. **FWER Recalibration and Selective Inference Caveat:** The global threshold is recalibrated for the smaller univariate family (\code{max_lag} tests), which is typically less conservative than the full multivariate matrix threshold. Note that recalibrating on a subset selected *after* inspecting \code{xi_matrix()} results introduces a selective-inference effect and does \emph{not} preserve the overall multivariate FWER across post-hoc selected variables; use extraction for visual follow-up of already-significant pathways or pre-specified hypotheses.
#' 3. **Monte Carlo Variation:** Due to the randomized nature of surrogate data generation, slight numerical variations in thresholds and p-values may occur unless a random seed is explicitly set (e.g., \code{set.seed()}) immediately prior to calling this extraction function.
#' @examples
#' \donttest{
#' set.seed(42)
#' df <- data.frame(X = rnorm(100), Y = rnorm(100))
#' mat <- xi_matrix(df, max_lag = 3, n_surr = 399)
#' acf_x <- extract_xi_acf(mat, var = "X")
#' print(acf_x)
#' }
#' @export
extract_xi_acf <- function(obj, var, n_surr = obj$n_surr, max_iter = NULL, ...) {
    if (!inherits(obj, "xi_matrix")) {
        stop("Object must be of class 'xi_matrix'.")
    }

    dots <- list(...)
    if (any(c("max_lag", "sig_level") %in% names(dots))) {
        stop(
            "Cannot override 'max_lag' or 'sig_level' in extract_xi_acf(); these parameters are inherited as a guardrail from the parent xi_matrix. Call xi_acf() directly if you intend to change the testing specification."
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
#'   \code{max_lag} or \code{sig_level} is disallowed as a guardrail against
#'   silently relaxing the parent testing specification.
#'
#' @return An S3 object of class \code{xi_ccf}. See \code{\link{xi_ccf}} for
#'   the returned structure and column definitions.
#' @note
#' This function performs a fresh re-calculation of the surrogate data distribution specifically for the targeted variable pair.
#' As a result, the following properties apply:
#' 1. **Parameter Inheritance Guardrail:** Both \code{max_lag} and \code{sig_level} are inherited from the parent \code{xi_matrix} object and cannot be overridden via \code{...}. Precision parameters (\code{n_surr} and \code{max_iter}) may only be kept equal to or increased above the parent setting.
#' 2. **FWER Recalibration and Selective Inference Caveat:** The global threshold is recalibrated for the smaller bivariate family (and further reduced if \code{direction = "x_leads"} is chosen instead of \code{"both"}). Note that recalibrating on a pair or direction chosen *after* inspecting \code{xi_matrix()} results introduces a selective-inference effect and does \emph{not} preserve the overall multivariate FWER; use extraction for detailed follow-up of pathways already identified by \code{xi_matrix()} or pre-specified hypotheses.
#' 3. **Monte Carlo Variation:** Due to the randomized nature of surrogate data generation, slight numerical variations in thresholds and p-values may occur unless a random seed is explicitly set (e.g., \code{set.seed()}) immediately prior to calling this extraction function.
#' @examples
#' \donttest{
#' set.seed(42)
#' df <- data.frame(X = rnorm(100), Y = rnorm(100))
#' mat <- xi_matrix(df, max_lag = 3, n_surr = 399)
#' ccf_xy <- extract_xi_ccf(mat, var_x = "X", var_y = "Y")
#' print(ccf_xy)
#' }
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
            "Cannot override 'max_lag' or 'sig_level' in extract_xi_ccf(); these parameters are inherited as a guardrail from the parent xi_matrix. Call xi_ccf() directly if you intend to change the testing specification."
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
