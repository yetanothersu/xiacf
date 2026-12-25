#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

//' Compute Chatterjee's Xi Coefficient (Internal)
//'
//' Uses Chatterjee's (2021) general tie-aware formula for Y ranks and denominator
//' together with the exact closed-form expectation over all uniform random
//' tie-breakings of X. Matches the continuous formula 1 - 3*sum(|dr|)/(n^2 - 1)
//' identically when there are no ties, runs in O(n log n), and is fully
//' deterministic.
//'
//' @noRd
double xi_coefficient(arma::vec x, arma::vec y) {
    const uword n = x.n_elem;
    if (n < 2 || y.n_elem != n) return NA_REAL;
    if (!x.is_finite() || !y.is_finite()) return NA_REAL;

    const double n_dbl = static_cast<double>(n);

    // 1. Compute Y upper ranks r_i = #{j : Y_j <= Y_i}, lower counts
    //    l_i = #{j : Y_j >= Y_i}, and Chatterjee's general denominator
    //    denom = (2 / n) * sum_i l_i * (n - l_i).
    uvec y_ord = sort_index(y);
    std::vector<double> r(n);
    double denom = 0.0;

    for (uword i = 0; i < n; ) {
        uword j = i + 1;
        const double y_val = y[y_ord[i]];
        while (j < n && y[y_ord[j]] == y_val) {
            j++;
        }

        const double r_val = static_cast<double>(j);
        const double l_val = static_cast<double>(n - i);
        const double block_len = static_cast<double>(j - i);

        for (uword k = i; k < j; ++k) {
            r[y_ord[k]] = r_val;
        }
        denom += 2.0 * block_len * l_val * (n_dbl - l_val) / n_dbl;
        i = j;
    }

    // Constant Y yields a zero denominator
    if (denom <= 0.0) return NA_REAL;

    // 2. Sort X and compute the exact expected numerator over all uniform
    //    random tie-breakings within each X tie group in O(n log n).
    uvec x_ord = sort_index(x);
    double expected_num = 0.0;

    std::vector<double> prev_group;
    std::vector<double> curr_group;

    for (uword i = 0; i < n; ) {
        uword j = i + 1;
        const double x_val = x[x_ord[i]];
        while (j < n && x[x_ord[j]] == x_val) {
            j++;
        }

        const uword k_curr = j - i;
        curr_group.resize(k_curr);
        double curr_total = 0.0;
        for (uword m = 0; m < k_curr; ++m) {
            const double rv = r[x_ord[i + m]];
            curr_group[m] = rv;
            curr_total += rv;
        }

        // Within-group edges: E[sum |r_{t+1} - r_t|] = (2 / k) * sum_{a < b} (s_b - s_a)
        if (k_curr > 1) {
            std::sort(curr_group.begin(), curr_group.end());
            double within_sum = 0.0;
            const double k_dbl = static_cast<double>(k_curr);
            for (uword m = 0; m < k_curr; ++m) {
                within_sum += (2.0 * static_cast<double>(m) - k_dbl + 1.0) * curr_group[m];
            }
            expected_num += (2.0 * within_sum) / k_dbl;
        }

        // Between-group edge from prev_group to curr_group
        if (!prev_group.empty()) {
            const uword k_prev = prev_group.size();
            if (k_prev == 1 && k_curr == 1) {
                expected_num += std::abs(curr_group[0] - prev_group[0]);
            } else {
                // Two-pointer scan over sorted groups for exact E[|u - v|]
                double cross_sum = 0.0;
                double prefix_curr = 0.0;
                uword c = 0;
                const double k_curr_dbl = static_cast<double>(k_curr);

                for (uword a = 0; a < k_prev; ++a) {
                    const double u = prev_group[a];
                    while (c < k_curr && curr_group[c] <= u) {
                        prefix_curr += curr_group[c];
                        c++;
                    }
                    const double c_dbl = static_cast<double>(c);
                    cross_sum += (c_dbl * u - prefix_curr) +
                                 ((curr_total - prefix_curr) - (k_curr_dbl - c_dbl) * u);
                }
                expected_num += cross_sum / (static_cast<double>(k_prev) * k_curr_dbl);
            }
        }

        prev_group.swap(curr_group);
        i = j;
    }

    return 1.0 - expected_num / denom;
}

//' Compute Chatterjee's Xi coefficient (Exported to R)
//'
//' Computes Chatterjee's (2021) rank correlation coefficient using the general
//' tie-aware definition for \code{y} and the exact analytical expectation over
//' all uniform random tie-breakings of \code{x}. When no ties are present, this
//' reduces identically to \eqn{1 - 3 \sum |r_{i+1} - r_i| / (n^2 - 1)}.
//'
//' @param x A numeric vector.
//' @param y A numeric vector.
//' @return The deterministic Xi coefficient, or \code{NA} if \code{n < 2},
//'   lengths mismatch, non-finite values are present, or \code{y} is constant.
//' @export
// [[Rcpp::export(name = "xi_coefficient")]]
double xi_coefficient_export(NumericVector x, NumericVector y) {
    return xi_coefficient(as<vec>(x), as<vec>(y));
}

// [[Rcpp::init]]
void xiacf_init_force_symbols(DllInfo *dll) {
    R_forceSymbols(dll, TRUE);
}
