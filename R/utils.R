#' Validate and Normalize Significance Level
#'
#' Validates that `sig_level` is a single finite numeric value strictly between
#' 0 and 1, converting legacy confidence-level inputs (> 0.5) with a warning.
#'
#' @param sig_level Numeric scalar strictly between 0 and 1.
#' @return Normalized numeric significance level in (0, 0.5].
#' @noRd
validate_sig_level <- function(sig_level) {
    if (
        !is.numeric(sig_level) ||
            length(sig_level) != 1L ||
            !is.finite(sig_level) ||
            sig_level <= 0 ||
            sig_level >= 1
    ) {
        stop("Parameter 'sig_level' must be strictly between 0 and 1.")
    }
    if (sig_level > 0.5) {
        warning(
            sprintf(
                "The interpretation of 'sig_level' has changed from Confidence Level to Significance Level. Your input %g has been automatically converted to %g. Please use sig_level = %g in the future.",
                sig_level,
                1 - sig_level,
                1 - sig_level
            ),
            call. = FALSE
        )
        sig_level <- 1 - sig_level
    }
    sig_level
}

#' Validate a Single Finite Integer Parameter
#'
#' @param value Input value to validate.
#' @param name Parameter name for error reporting.
#' @param min_val Minimum allowed integer value.
#' @return Validated integer scalar.
#' @noRd
validate_scalar_int <- function(value, name, min_val = 1L) {
    if (
        !is.numeric(value) ||
            length(value) != 1L ||
            !is.finite(value) ||
            value != floor(value) ||
            value < min_val ||
            value > .Machine$integer.max
    ) {
        stop(sprintf(
            "Parameter '%s' must be a single finite integer >= %d (and <= %d).",
            name,
            as.integer(min_val),
            .Machine$integer.max
        ))
    }
    as.integer(value)
}

#' Validate a Numeric Time Series Vector
#'
#' @param x Input vector.
#' @param name Variable name for error messages.
#' @param fn_name Calling function name for error messages.
#' @return Invisible NULL.
#' @noRd
validate_numeric_series <- function(x, name, fn_name) {
    if (!is.numeric(x) || !is.null(dim(x))) {
        stop(sprintf(
            "Input '%s' must be a numeric vector (matrices and arrays are not supported).",
            name
        ))
    }
    if (any(is.na(x))) {
        stop(sprintf(
            "Input '%s' contains NA values. Please impute or remove them before running %s().",
            name,
            fn_name
        ))
    }
    if (any(!is.finite(x))) {
        stop(sprintf(
            "Input '%s' contains non-finite values (Inf/-Inf). Please handle them before running %s().",
            name,
            fn_name
        ))
    }
    invisible(NULL)
}

#' Warn When Unused Arguments Are Passed Through Dots
#'
#' @param ... Ellipsis arguments captured from the calling function.
#' @param fn_name Calling function name for warning messages.
#' @return Invisible NULL.
#' @noRd
warn_unused_dots <- function(..., fn_name) {
    dots <- list(...)
    if (length(dots) > 0L) {
        arg_names <- names(dots)
        if (is.null(arg_names)) {
            arg_names <- rep("<unnamed>", length(dots))
        } else {
            arg_names[!nzchar(arg_names)] <- "<unnamed>"
        }
        warning(
            sprintf(
                "Unused argument(s) passed to %s() via '...' were ignored: %s.",
                fn_name,
                paste(arg_names, collapse = ", ")
            ),
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Validate Number of Surrogates for Max-Statistic FWER Control
#'
#' This is an internal helper function to ensure that the user has provided
#' a sufficient number of surrogate datasets to estimate the specified
#' significance level (e.g., 0.05) stably in the tail of the empirical distribution.
#'
#' @param n_surr An integer specifying the number of surrogates requested.
#' @param sig_level A numeric value for the significance level (e.g., 0.05).
#' @param num_tests An integer specifying the number of simultaneous tests (e.g., max_lag or p*(p-1)/2).
#' @return NULL. Throws an error or warning if n_surr is insufficient.
#' @noRd
check_surrogate_count <- function(n_surr, sig_level, num_tests) {
    # 1. Minimum required just to calculate the quantile
    # Example: If sig_level = 0.05, we need at least 1/0.05 - 1 = 19 surrogates.
    min_required <- ceiling(1 / sig_level) - 1
    if (n_surr < min_required) {
        stop(sprintf(
            "n_surr = %d is too small to calculate the %g%% threshold. Minimum required is %d.",
            n_surr,
            (1 - sig_level) * 100,
            min_required
        ))
    }

    # 2. Recommended number for stable max-statistic estimation in the right tail
    # The tail becomes thicker with more simultaneous tests.
    recommended <- as.integer(ceiling(num_tests / sig_level) - 1)
    recommended <- max(399L, recommended) # Enforce typical non-parametric baseline (e.g., 399 or 999)

    if (n_surr < recommended) {
        warning(sprintf(
            "For %d simultaneous tests at sig_level = %g, the empirical distribution of the max-statistic may be unstable with n_surr = %d. Recommended n_surr is at least %d.",
            num_tests,
            sig_level,
            n_surr,
            recommended
        ))
    }

    invisible(NULL)
}

#' Compute Finite-Sample (+1 Corrected) FWER Critical Threshold
#'
#' Computes the exact order statistic from the surrogate null distribution
#' consistent with the +1-corrected empirical p-value rule:
#' \eqn{p = (1 + \#\{M_b \ge \xi\}) / (B + 1) \le \alpha \iff \xi > M_{(k)}}
#' for \eqn{k = (B + 1) - \lfloor \alpha (B + 1) \rfloor} (clamped to [1, B]).
#'
#' @param null_dist Numeric vector of surrogate null statistics of length B.
#' @param sig_level Significance level strictly between 0 and 1.
#' @return Numeric scalar threshold.
#' @noRd
compute_fwer_threshold <- function(null_dist, sig_level) {
    null_vec <- as.numeric(null_dist)
    B <- length(null_vec)
    if (B < 1L || any(!is.finite(null_vec))) {
        stop(
            "Surrogate null distribution is empty or contains non-finite values. Cannot compute a valid threshold."
        )
    }
    k <- (B + 1L) - as.integer(floor(sig_level * (B + 1) + 1e-12))
    k <- max(1L, min(B, k))
    sort(null_vec, decreasing = FALSE)[k]
}

#' Compute Finite-Sample (+1 Corrected) Empirical FWER-Adjusted P-Values
#'
#' Computes \eqn{p = (1 + \sum_{b=1}^B I(M_b \ge \xi)) / (B + 1)} for each
#' observed statistic in \code{obs_xi}.
#'
#' @param obs_xi Numeric vector of observed Xi statistics.
#' @param null_dist Numeric vector of surrogate null statistics of length B.
#' @return Numeric vector of empirical p-values of the same length as \code{obs_xi}.
#' @noRd
compute_fwer_pvalue <- function(obs_xi, null_dist) {
    null_vec <- as.numeric(null_dist)
    B <- length(null_vec)
    if (B < 1L || any(!is.finite(null_vec))) {
        stop(
            "Surrogate null distribution is empty or contains non-finite values. Cannot compute empirical p-values."
        )
    }
    obs_vec <- as.numeric(obs_xi)
    vapply(
        obs_vec,
        function(val) {
            if (!is.finite(val)) {
                return(NA_real_)
            }
            (1 + sum(null_vec >= val)) / (B + 1)
        },
        numeric(1L)
    )
}

#' Compute Deterministic MD5 Hash of an R Object
#'
#' Uses base \code{tools::md5sum()} on a temporary serialized binary file so no
#' extra package dependency is required.
#'
#' @param obj Any R object.
#' @return Character scalar MD5 digest.
#' @noRd
compute_object_md5 <- function(obj) {
    tmp_file <- tempfile(pattern = "xiacf_md5_")
    on.exit(if (file.exists(tmp_file)) unlink(tmp_file), add = TRUE)
    writeBin(serialize(obj, connection = NULL), tmp_file)
    unname(tools::md5sum(tmp_file))
}

#' Atomically Save an RDS File
#'
#' Writes to a temporary file in the same directory (without consuming R's RNG
#' state) and renames it into place to avoid partial/corrupted checkpoints.
#'
#' @param object R object to save.
#' @param file Target file path.
#' @return Invisible target file path.
#' @noRd
save_rds_atomic <- function(object, file) {
    tmp_file <- tempfile(pattern = ".ckpt_tmp_", tmpdir = dirname(file))
    on.exit(if (file.exists(tmp_file)) unlink(tmp_file), add = TRUE)
    saveRDS(object, file = tmp_file)
    if (!file.rename(tmp_file, file)) {
        stop(sprintf(
            "Failed to atomically write checkpoint file '%s'.",
            file
        ))
    }
    invisible(file)
}

#' Validate and Initialize Rolling Checkpoint Directory
#'
#' Ensures \code{save_dir} is valid and writable, and verifies that any
#' existing checkpoint metadata matches the current inputs, parameters, and
#' package version.
#'
#' @param save_dir Character scalar path or \code{NULL}.
#' @param ckpt_meta List of metadata fields describing the current run.
#' @return Character scalar MD5 hash of \code{ckpt_meta}, or \code{NULL} if
#'   \code{save_dir} is \code{NULL}.
#' @noRd
prepare_checkpoint_dir <- function(save_dir, ckpt_meta) {
    if (is.null(save_dir)) {
        return(NULL)
    }
    if (
        !is.character(save_dir) ||
            length(save_dir) != 1L ||
            is.na(save_dir) ||
            !nzchar(trimws(save_dir))
    ) {
        stop("Parameter 'save_dir' must be NULL or a single non-empty character path.")
    }

    if (!dir.exists(save_dir)) {
        created <- dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
        if (!created && !dir.exists(save_dir)) {
            stop(sprintf(
                "Failed to create checkpoint directory '%s'.",
                save_dir
            ))
        }
    }

    meta_file <- file.path(save_dir, "checkpoint_meta.rds")
    meta_hash <- compute_object_md5(ckpt_meta)

    if (file.exists(meta_file)) {
        saved_meta <- tryCatch(
            readRDS(meta_file),
            error = function(e) {
                stop(sprintf(
                    "Failed to read checkpoint metadata '%s': %s. Use a fresh 'save_dir' or remove corrupted checkpoints.",
                    meta_file,
                    conditionMessage(e)
                ))
            }
        )
        if (!identical(saved_meta, ckpt_meta)) {
            stop(
                "Checkpoint metadata in 'save_dir' does not match the current data, parameters, or package version. Use a fresh 'save_dir' or remove stale checkpoints before rerunning."
            )
        }
    } else {
        existing_ckpts <- list.files(
            save_dir,
            pattern = "^window_[0-9]+\\.rds$"
        )
        if (length(existing_ckpts) > 0L) {
            stop(
                "Found existing window checkpoint files in 'save_dir' without a matching 'checkpoint_meta.rds'. Use a fresh 'save_dir' or remove stale checkpoints."
            )
        }
        save_rds_atomic(ckpt_meta, meta_file)
    }

    meta_hash
}

#' Read and Verify a Single Rolling Window Checkpoint
#'
#' Loads a cached \code{window_XXXXXX.rds} file and verifies its metadata hash
#' and payload structure. Raises an error of class
#' \code{"xiacf_checkpoint_error"} on read failure, corruption, or metadata
#' mismatch so the caller can fail fast instead of silently skipping the window.
#'
#' @param ckpt_file Path to the window checkpoint \code{.rds} file.
#' @param meta_hash Expected character scalar MD5 hash of the run metadata.
#' @return The cached window \code{data.frame}.
#' @noRd
read_window_checkpoint <- function(ckpt_file, meta_hash) {
    cached <- tryCatch(
        readRDS(ckpt_file),
        error = function(e) {
            stop(structure(
                list(
                    message = sprintf(
                        "Failed to read checkpoint file '%s': %s. Remove corrupted checkpoints or use a fresh 'save_dir'.",
                        ckpt_file,
                        conditionMessage(e)
                    ),
                    call = NULL
                ),
                class = c("xiacf_checkpoint_error", "error", "condition")
            ))
        }
    )
    if (
        !is.list(cached) ||
            !identical(cached$meta_hash, meta_hash) ||
            !is.data.frame(cached$data)
    ) {
        stop(structure(
            list(
                message = sprintf(
                    "Checkpoint file '%s' does not match current run metadata or is corrupted.",
                    ckpt_file
                ),
                call = NULL
            ),
            class = c("xiacf_checkpoint_error", "error", "condition")
        ))
    }
    cached$data
}
