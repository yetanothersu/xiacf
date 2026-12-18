#include <RcppArmadillo.h>
#include <cmath>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// Forward declarations from other files
double xi_coefficient(arma::vec x, arma::vec y);
void generate_single_iaaft_worker(
    const arma::vec& x_sorted,
    const arma::cx_vec& X_f,
    const arma::vec& X_amp,
    arma::vec& x_surr,
    int max_iter
);
arma::mat surrogate_iaaft_cpp(const arma::vec& x, int n_surr, int max_iter);
void generate_single_miaaft_worker(
    const arma::mat& X_sorted,
    const arma::cx_mat& X_f,
    const arma::mat& X_phase,
    const arma::mat& X_amp,
    arma::mat& X_surr,
    int max_iter
);

//' Compute empirical Xi-ACF and Max-Statistic null distribution
//' @export
//' @keywords internal
// [[Rcpp::export]]
List compute_xi_acf_maxstat_cpp(NumericVector x, int max_lag, int n_surr, int max_iter = 100) {
    vec y = as<vec>(x);
    int n = y.n_elem;

    if (!y.is_finite()) {
        stop("C++ Error: Input 'x' contains non-finite values (NA/NaN/Inf).");
    }
    if (max_lag < 1) {
        stop("C++ Error: 'max_lag' must be >= 1 for Xi-ACF.");
    }
    if (n_surr < 1) {
        stop("C++ Error: 'n_surr' must be >= 1.");
    }
    if (max_iter < 1) {
        stop("C++ Error: 'max_iter' must be >= 1.");
    }
    if (n < 3 || max_lag > n - 2) {
        stop("C++ Error: Time series length 'n' must be strictly greater than 'max_lag + 1'.");
    }

    // 1. Original empirical ACF
    vec xi_emp(max_lag, fill::zeros);
    for(int k = 1; k <= max_lag; k++) {
            xi_emp(k-1) = xi_coefficient(y.subvec(0, n - k - 1), y.subvec(k, n - 1));
    }
    
    // 2. Generate Surrogates
    vec max_stat_vec(n_surr, fill::zeros);
    mat pointwise_xi(max_lag, n_surr, fill::zeros);
        
    // Precompute for IAAFT (Done only ONCE per time series)
    vec y_sorted = sort(y);
    cx_vec Y_f = fft(y);
    vec Y_amp = abs(Y_f);
    
    // Allocate a SINGLE vector to hold the surrogate (Memory Churn Eliminated)
    vec surr(n);
    
    for(int s = 0; s < n_surr; s++) {
        // Generate surrogate in-place
        generate_single_iaaft_worker(y_sorted, Y_f, Y_amp, surr, max_iter);
        
        bool has_valid = false;
        bool has_nonfinite = false;
        double max_val = NA_REAL;
        for(int k = 1; k <= max_lag; k++) {
            double xi_val = xi_coefficient(surr.subvec(0, n - k - 1), surr.subvec(k, n - 1));
            pointwise_xi(k-1, s) = xi_val;
            if (!std::isfinite(xi_val)) {
                has_nonfinite = true;
            } else if (!has_valid || xi_val > max_val) {
                max_val = xi_val;
                has_valid = true;
            }
        }
        max_stat_vec(s) = (has_nonfinite || !has_valid) ? NA_REAL : max_val;
    }
    
    return List::create(
        Named("xi_empirical") = xi_emp,
        Named("max_statistic_dist") = max_stat_vec,
        Named("pointwise_dist") = pointwise_xi
    );
}

//' Compute empirical Xi-CCF and Max-Statistic null distribution
//' @export
//' @keywords internal
// [[Rcpp::export]]
List compute_xi_ccf_maxstat_cpp(NumericVector x, NumericVector y, int max_lag, int n_surr, int max_iter = 100, bool both_directions = true) {
    vec vx = as<vec>(x);
    vec vy = as<vec>(y);
    int n = vx.n_elem;

    if (vx.n_elem != vy.n_elem) {
        stop("C++ Error: Time series 'x' and 'y' must have the same length.");
    }
    if (!vx.is_finite() || !vy.is_finite()) {
        stop("C++ Error: Inputs 'x' and 'y' must contain only finite values.");
    }
    if (max_lag < 0) {
        stop("C++ Error: 'max_lag' must be >= 0 for Xi-CCF.");
    }
    if (n_surr < 1) {
        stop("C++ Error: 'n_surr' must be >= 1.");
    }
    if (max_iter < 1) {
        stop("C++ Error: 'max_iter' must be >= 1.");
    }
    if (n < 2 || max_lag > n - 2) {
        stop("C++ Error: Time series length is too short.");
    }

    // 1. Empirical CCF (Compute directed dependencies starting from lag 0)
    vec xi_emp_x_leads(max_lag + 1, fill::zeros);
    vec xi_emp_y_leads;
    
    if (both_directions) {
        xi_emp_y_leads.zeros(max_lag + 1);
    }

    for (int k = 0; k <= max_lag; k++) {
        // X leads Y: X_t -> Y_{t+k} (k=0 is contemporaneous X -> Y)
        xi_emp_x_leads(k) = xi_coefficient(vx.subvec(0, n - k - 1), vy.subvec(k, n - 1));
        
        if (both_directions) {
            xi_emp_y_leads(k) = xi_coefficient(vy.subvec(0, n - k - 1), vx.subvec(k, n - 1));
        }
    }

    // 2. Surrogate distributions (Dual-Family FWER Control)
    arma::mat X(n, 2);
    X.col(0) = vx;
    X.col(1) = vy;

    // Precompute MIAAFT quantities once outside the Monte Carlo loop
    arma::mat X_sorted(n, 2);
    arma::cx_mat X_f(n, 2);
    arma::mat X_phase(n, 2);
    arma::mat X_amp(n, 2);
    for (int j = 0; j < 2; ++j) {
        X_sorted.col(j) = sort(X.col(j));
        X_f.col(j) = fft(X.col(j));
        X_phase.col(j) = arg(X_f.col(j));
        X_amp.col(j) = abs(X_f.col(j));
    }

    arma::vec max_dist_lag0(n_surr, fill::zeros);
    arma::vec max_dist_lagged(n_surr, fill::zeros);

    // Allocate a SINGLE matrix buffer for in-place surrogate recycling
    arma::mat X_surr(n, 2);

    for (int s = 0; s < n_surr; s++) {
        generate_single_miaaft_worker(X_sorted, X_f, X_phase, X_amp, X_surr, max_iter);
        vec x_surr = X_surr.col(0);
        vec y_surr = X_surr.col(1);

        bool has_valid_lag0 = false;
        bool has_nonfinite_lag0 = false;
        double current_max_lag0 = NA_REAL;

        // --- Family A: Lag 0 (Evaluate both directions due to functional asymmetry) ---
        double val_0_xy = xi_coefficient(x_surr, y_surr);
        if (!std::isfinite(val_0_xy)) {
            has_nonfinite_lag0 = true;
        } else {
            current_max_lag0 = val_0_xy;
            has_valid_lag0 = true;
        }

        if (both_directions) {
            double val_0_yx = xi_coefficient(y_surr, x_surr);
            if (!std::isfinite(val_0_yx)) {
                has_nonfinite_lag0 = true;
            } else if (!has_valid_lag0 || val_0_yx > current_max_lag0) {
                current_max_lag0 = val_0_yx;
                has_valid_lag0 = true;
            }
        }

        // --- Family B: Lag > 0 (Temporal Propagation) ---
        bool has_valid_lagged = false;
        bool has_nonfinite_lagged = false;
        double current_max_lagged = NA_REAL;

        for (int k = 1; k <= max_lag; k++) {
            double val_x_leads = xi_coefficient(x_surr.subvec(0, n - k - 1), y_surr.subvec(k, n - 1));
            if (!std::isfinite(val_x_leads)) {
                has_nonfinite_lagged = true;
            } else if (!has_valid_lagged || val_x_leads > current_max_lagged) {
                current_max_lagged = val_x_leads;
                has_valid_lagged = true;
            }

            if (both_directions) {
                double val_y_leads = xi_coefficient(y_surr.subvec(0, n - k - 1), x_surr.subvec(k, n - 1));
                if (!std::isfinite(val_y_leads)) {
                    has_nonfinite_lagged = true;
                } else if (!has_valid_lagged || val_y_leads > current_max_lagged) {
                    current_max_lagged = val_y_leads;
                    has_valid_lagged = true;
                }
            }
        }
        max_dist_lag0(s) = (has_nonfinite_lag0 || !has_valid_lag0) ? NA_REAL : current_max_lag0;
        max_dist_lagged(s) = (has_nonfinite_lagged || !has_valid_lagged) ? NA_REAL : current_max_lagged;
    }

    return List::create(
        Named("xi_emp_x_leads") = xi_emp_x_leads,
        Named("xi_emp_y_leads") = xi_emp_y_leads,
        Named("max_dist_lag0") = max_dist_lag0,
        Named("max_dist_lagged") = max_dist_lagged
    );
}

//' Compute empirical Xi-Matrix and Max-Statistic null distribution
//' @export
//' @keywords internal
// [[Rcpp::export]]
List compute_xi_matrix_maxstat_cpp(const arma::mat& X, int max_lag, int n_surr, int max_iter = 100) {
    int n = X.n_rows;
    int p = X.n_cols;

    if (p < 2) {
        stop("C++ Error: Matrix 'X' must have at least 2 columns.");
    }
    if (!X.is_finite()) {
        stop("C++ Error: Matrix 'X' contains non-finite values (NA/NaN/Inf).");
    }
    if (max_lag < 0) {
        stop("C++ Error: 'max_lag' must be >= 0 for Xi-Matrix.");
    }
    if (n_surr < 1) {
        stop("C++ Error: 'n_surr' must be >= 1.");
    }
    if (max_iter < 1) {
        stop("C++ Error: 'max_iter' must be >= 1.");
    }
    if (n < 2 || max_lag > n - 2) {
        stop("C++ Error: Time series length is too short.");
    }

    // 1. Empirical Xi-Matrix
    arma::cube xi_emp(p, p, max_lag + 1, fill::zeros);
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++) {
            for (int k = 0; k <= max_lag; k++) {
                xi_emp(i, j, k) = xi_coefficient(X.col(i).subvec(0, n - k - 1), X.col(j).subvec(k, n - 1));
            }
        }
    }

    // 2. Surrogate distributions (Dual-Family FWER Control)
    // Precompute MIAAFT quantities once outside the Monte Carlo loop
    arma::mat X_sorted(n, p);
    arma::cx_mat X_f(n, p);
    arma::mat X_phase(n, p);
    arma::mat X_amp(n, p);
    for (int j = 0; j < p; ++j) {
        X_sorted.col(j) = sort(X.col(j));
        X_f.col(j) = fft(X.col(j));
        X_phase.col(j) = arg(X_f.col(j));
        X_amp.col(j) = abs(X_f.col(j));
    }

    arma::vec max_dist_lag0(n_surr, fill::zeros);
    arma::vec max_dist_lagged(n_surr, fill::zeros);

    // Allocate a SINGLE matrix buffer for in-place surrogate recycling
    arma::mat X_surr(n, p);

    for (int s = 0; s < n_surr; s++) {
        generate_single_miaaft_worker(X_sorted, X_f, X_phase, X_amp, X_surr, max_iter);
        
        bool has_valid_lag0 = false;
        bool has_nonfinite_lag0 = false;
        double current_max_lag0 = NA_REAL;

        bool has_valid_lagged = false;
        bool has_nonfinite_lagged = false;
        double current_max_lagged = NA_REAL;

        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                if (i == j) continue; // Completely exclude autocorrelation from the FWER search space

                // --- Family A: Lag 0 (Contemporaneous Confounding) ---
                double val_0 = xi_coefficient(X_surr.col(i), X_surr.col(j));
                if (!std::isfinite(val_0)) {
                    has_nonfinite_lag0 = true;
                } else if (!has_valid_lag0 || val_0 > current_max_lag0) {
                    current_max_lag0 = val_0;
                    has_valid_lag0 = true;
                }

                // --- Family B: Lag > 0 (Temporal Causal Propagation) ---
                // * Start the loop from k = 1 to separate temporal effects
                for (int k = 1; k <= max_lag; k++) {
                    double val_k = xi_coefficient(X_surr.col(i).subvec(0, n - k - 1), X_surr.col(j).subvec(k, n - 1));
                    if (!std::isfinite(val_k)) {
                        has_nonfinite_lagged = true;
                    } else if (!has_valid_lagged || val_k > current_max_lagged) {
                        current_max_lagged = val_k;
                        has_valid_lagged = true;
                    }
                }
            }
        }
        max_dist_lag0(s) = (has_nonfinite_lag0 || !has_valid_lag0) ? NA_REAL : current_max_lag0;
        max_dist_lagged(s) = (has_nonfinite_lagged || !has_valid_lagged) ? NA_REAL : current_max_lagged;
    }

    // Return two independent null distributions to R
    return List::create(
        Named("xi_emp") = xi_emp,
        Named("max_dist_lag0") = max_dist_lag0,
        Named("max_dist_lagged") = max_dist_lagged
    );
}