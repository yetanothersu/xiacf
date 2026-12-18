#include <RcppArmadillo.h>
#include <cmath>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// Helper: Generate Hermitian-symmetric random phase shifts using R's RNG
vec generate_shared_random_phases(int n) {
    vec phases(n, fill::zeros);
    const int half_n = (n - 1) / 2;
    for (int k = 1; k <= half_n; ++k) {
        const double p = R::runif(0.0, 2.0 * M_PI);
        phases(k) = p;
        phases(n - k) = -p;
    }
    if (n % 2 == 0) {
        phases(n / 2) = (R::runif(0.0, 1.0) < 0.5) ? 0.0 : M_PI;
    }
    return phases;
}

// Helper: Build unit complex phase rotation vector from Hermitian-symmetric phases
cx_vec build_phase_rotation(const vec& phases) {
    const int n = phases.n_elem;
    cx_vec rot(n);
    rot(0) = cx_double(1.0, 0.0);
    const int half_n = (n - 1) / 2;
    for (int k = 1; k <= half_n; ++k) {
        const cx_double e_pos(std::cos(phases(k)), std::sin(phases(k)));
        rot(k) = e_pos;
        rot(n - k) = std::conj(e_pos);
    }
    if (n % 2 == 0) {
        rot(n / 2) = (std::cos(phases(n / 2)) >= 0.0)
            ? cx_double(1.0, 0.0)
            : cx_double(-1.0, 0.0);
    }
    return rot;
}

//' @noRd
void generate_single_iaaft_worker(
    const arma::vec& x_sorted,
    const arma::cx_vec& X_f,
    const arma::vec& X_amp,
    arma::vec& x_surr,
    int max_iter
) {
    const int n = x_sorted.n_elem;

    // Initial Hermitian-symmetric phase randomization preserving DC and amplitude
    vec rand_phases = generate_shared_random_phases(n);
    cx_vec rot = build_phase_rotation(rand_phases);
    cx_vec S_f = X_f % rot;
    vec s_t = real(ifft(S_f));

    vec s_t_matched(n);
    uvec prev_rank_idx;
    const double tol = 1e-6 * std::max(1e-12, abs(x_sorted).max());

    for (int iter = 0; iter < max_iter; ++iter) {
        uvec rank_idx = sort_index(s_t);
        if (iter > 0 && arma::all(rank_idx == prev_rank_idx)) {
            break;
        }
        prev_rank_idx = rank_idx;

        s_t_matched(rank_idx) = x_sorted;

        cx_vec S_matched_f = fft(s_t_matched);
        vec phases = arg(S_matched_f);
        cx_vec S_f_new = X_amp % exp(cx_vec(zeros<vec>(n), phases));
        S_f_new(0) = X_f(0);
        vec s_t_new = real(ifft(S_f_new));

        if (abs(s_t_new - s_t).max() <= tol) {
            s_t = s_t_new;
            break;
        }
        s_t = s_t_new;
    }

    uvec final_rank_idx = sort_index(s_t);
    x_surr(final_rank_idx) = x_sorted;
}

//' Generate Multiple IAAFT Surrogates (Univariate)
//' @param x A numeric vector.
//' @param n_surr Number of surrogates to generate.
//' @param max_iter Maximum iterations for IAAFT.
//' @return A matrix of surrogates (N x n_surr).
//' @export
// [[Rcpp::export]]
arma::mat surrogate_iaaft_cpp(const arma::vec& x, int n_surr, int max_iter = 100) {
    const int n = x.n_elem;
    if (n < 2) {
        stop("C++ Error: Input 'x' must have at least 2 observations.");
    }
    if (!x.is_finite()) {
        stop("C++ Error: Input 'x' contains non-finite values (NA/NaN/Inf).");
    }
    if (n_surr < 1) {
        stop("C++ Error: 'n_surr' must be >= 1.");
    }
    if (max_iter < 1) {
        stop("C++ Error: 'max_iter' must be >= 1.");
    }
    arma::mat surrogates(n, n_surr);

    // Precompute FFT and sort outside the loop for performance
    vec x_sorted = sort(x);
    cx_vec X_f = fft(x);
    vec X_amp = abs(X_f);

    vec x_surr(n);
    for (int s = 0; s < n_surr; ++s) {
        generate_single_iaaft_worker(x_sorted, X_f, X_amp, x_surr, max_iter);
        surrogates.col(s) = x_surr;
    }

    return surrogates;
}

// Helper: Precomputed in-place MIAAFT worker (Schreiber & Schmitz, 2000)
// Preserves original phase differences (cross-spectrum) across all columns via
// frequency-wise common phase shifts alpha_k.
void generate_single_miaaft_worker(
    const arma::mat& X_sorted,
    const arma::cx_mat& X_f,
    const arma::mat& X_phase,
    const arma::mat& X_amp,
    arma::mat& X_surr,
    int max_iter
) {
    const int n = X_sorted.n_rows;
    const int p = X_sorted.n_cols;
    const int half_n = (n - 1) / 2;

    // 1. Initial shared phase shift added to original phases: S_f = X_f * exp(i * alpha)
    vec shared_phases = generate_shared_random_phases(n);
    cx_vec init_rot = build_phase_rotation(shared_phases);

    mat S_t(n, p);
    for (int j = 0; j < p; ++j) {
        cx_vec S_f = X_f.col(j) % init_rot;
        S_t.col(j) = real(ifft(S_f));
    }

    // 2. Iterative amplitude and phase-difference-preserving spectral matching
    mat S_t_matched(n, p);
    mat S_t_new(n, p);
    cx_mat S_matched_f(n, p);
    umat prev_ranks(n, p);
    umat curr_ranks(n, p);
    vec temp_col(n);
    cx_vec rot(n);

    // Per-column scale-invariant convergence tolerances and AC amplitude guard
    vec col_tol(p);
    vec max_ac_amp(p, fill::zeros);
    for (int j = 0; j < p; ++j) {
        col_tol(j) = 1e-6 * std::max(1e-12, abs(X_sorted.col(j)).max());
        if (n > 1) {
            max_ac_amp(j) = X_amp.col(j).subvec(1, n - 1).max();
        }
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        bool ranks_unchanged = (iter > 0);
        for (int j = 0; j < p; ++j) {
            uvec rank_idx = sort_index(S_t.col(j));
            if (ranks_unchanged && !arma::all(rank_idx == prev_ranks.col(j))) {
                ranks_unchanged = false;
            }
            curr_ranks.col(j) = rank_idx;
            temp_col(rank_idx) = X_sorted.col(j);
            S_t_matched.col(j) = temp_col;
        }

        if (ranks_unchanged) {
            break;
        }
        prev_ranks = curr_ranks;

        for (int j = 0; j < p; ++j) {
            S_matched_f.col(j) = fft(S_t_matched.col(j));
        }

        // Preserve DC component exactly
        rot(0) = cx_double(1.0, 0.0);

        // Optimal common phase shift alpha_k minimizing sum_j (1 - cos(psi_{j,k} - phi_{j,k} - alpha_k))
        for (int k = 1; k <= half_n; ++k) {
            double sum_cos = 0.0;
            double sum_sin = 0.0;
            for (int j = 0; j < p; ++j) {
                const double amp_eps = 1e-12 * max_ac_amp(j);
                if (X_amp(k, j) <= amp_eps) continue;
                const cx_double z = S_matched_f(k, j);
                if (std::abs(z) <= amp_eps) continue;
                const double delta = std::arg(z) - X_phase(k, j);
                sum_cos += std::cos(delta);
                sum_sin += std::sin(delta);
            }
            double alpha = 0.0;
            if (sum_cos != 0.0 || sum_sin != 0.0) {
                alpha = std::atan2(sum_sin, sum_cos);
            }
            const cx_double e_pos(std::cos(alpha), std::sin(alpha));
            rot(k) = e_pos;
            rot(n - k) = std::conj(e_pos);
        }

        // Nyquist frequency for even n: common sign flip (+1 or -1)
        if (n % 2 == 0) {
            const int nyq = n / 2;
            double sum_cos = 0.0;
            for (int j = 0; j < p; ++j) {
                const double amp_eps = 1e-12 * max_ac_amp(j);
                if (X_amp(nyq, j) <= amp_eps) continue;
                const double re_m = S_matched_f(nyq, j).real();
                const double re_x = X_f(nyq, j).real();
                if (std::abs(re_m) <= amp_eps || std::abs(re_x) <= amp_eps) continue;
                sum_cos += ((re_m > 0.0) == (re_x > 0.0)) ? 1.0 : -1.0;
            }
            rot(nyq) = (sum_cos >= 0.0) ? cx_double(1.0, 0.0) : cx_double(-1.0, 0.0);
        }

        bool converged = true;
        for (int j = 0; j < p; ++j) {
            cx_vec S_f = X_f.col(j) % rot;
            S_t_new.col(j) = real(ifft(S_f));
            if (converged && abs(S_t_new.col(j) - S_t.col(j)).max() > col_tol(j)) {
                converged = false;
            }
        }
        S_t = S_t_new;
        if (converged) {
            break;
        }
    }

    // 3. Final marginal distribution matching
    for (int j = 0; j < p; ++j) {
        uvec rank_idx = sort_index(S_t.col(j));
        temp_col(rank_idx) = X_sorted.col(j);
        X_surr.col(j) = temp_col;
    }
}

// Convenience wrapper: Single MIAAFT generation from raw matrix
void generate_single_miaaft(const arma::mat& X, arma::mat& X_surr, int max_iter) {
    const int n = X.n_rows;
    const int p = X.n_cols;

    mat X_sorted(n, p);
    cx_mat X_f(n, p);
    mat X_phase(n, p);
    mat X_amp(n, p);

    for (int j = 0; j < p; ++j) {
        X_sorted.col(j) = sort(X.col(j));
        X_f.col(j) = fft(X.col(j));
        X_phase.col(j) = arg(X_f.col(j));
        X_amp.col(j) = abs(X_f.col(j));
    }

    generate_single_miaaft_worker(X_sorted, X_f, X_phase, X_amp, X_surr, max_iter);
}

//' Generate a Single MIAAFT Surrogate (Internal)
//'
//' Internal helper returning a single (N x p) MIAAFT surrogate matrix for unit
//' testing cross-spectrum and phase-difference preservation without allocating
//' large multi-surrogate 3D arrays.
//'
//' @param X A numeric matrix (N x p).
//' @param max_iter Maximum iterations for MIAAFT.
//' @return A single surrogate matrix (N x p).
//' @noRd
// [[Rcpp::export]]
arma::mat miaaft_single_cpp(const arma::mat& X, int max_iter = 100) {
    if (X.n_rows < 2 || X.n_cols < 2) {
        stop("C++ Error: Matrix 'X' must have at least 2 rows and 2 columns.");
    }
    if (!X.is_finite()) {
        stop("C++ Error: Matrix 'X' contains non-finite values (NA/NaN/Inf).");
    }
    if (max_iter < 1) {
        stop("C++ Error: 'max_iter' must be >= 1.");
    }
    arma::mat X_surr(X.n_rows, X.n_cols);
    generate_single_miaaft(X, X_surr, max_iter);
    return X_surr;
}

