
# xiacf: Nonlinear Dependence and Lead-Lag Analysis via Chatterjee’s Xi

[![CRAN
status](https://img.shields.io/cran/v/xiacf.svg)](https://CRAN.R-project.org/package=xiacf)
[![R-CMD-check](https://img.shields.io/github/actions/workflow/status/yetanothersu/xiacf/R-CMD-check.yaml?branch=main&label=R-CMD-check)](https://github.com/yetanothersu/xiacf/actions/workflows/R-CMD-check.yaml)
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.19247735-blue.svg)](https://doi.org/10.5281/zenodo.19247735)

## Introduction

The **xiacf** package provides a model-free framework for detecting
complex nonlinear and functional dependencies in time series data.
Traditional linear metrics, such as the standard Autocorrelation
Function (ACF) and Cross-Correlation Function (CCF), often fail to
capture symmetric (e.g., U-shaped or V-shaped) or purely deterministic
nonlinear relationships. Furthermore, conventional nonlinearity tests
typically rely on parametric ARMA pre-whitening, which risks
finite-sample size distortions and fails to distinguish stochastic
volatility (e.g., GARCH effects) from true structural dependence (e.g.,
threshold dynamics).

This package overcomes these limitations by extending **Chatterjee’s
Rank Correlation
(![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
"\\xi"))** to univariate
(![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
"\\xi")-ACF) and multivariate
(![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
"\\xi")-CCF) time series frameworks. Powered by Iterative Amplitude
Adjusted Fourier Transform (IAAFT and MIAAFT) surrogates and
resampling-based max-statistic Family-Wise Error Rate (FWER) control,
**xiacf** directly isolates local structural dependencies without
requiring parametric pre-whitening. All core algorithms are implemented
in high-performance C++ using `RcppArmadillo`.

## Citation

If you use `xiacf` in your research, please cite our latest working
paper detailing the methodology:

> Watanabe, Y. (2026). Differential diagnosis of nonlinearity:
> Integrating the BDS omnibus test with chatterjee’s xi for local
> structural identification. In Social Science Research Network.
> <https://doi.org/10.2139/ssrn.6829431>

## Key Features

  - **Model-Free Structural Identification
    (![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
    "\\xi")-ACF &
    ![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
    "\\xi")-CCF):** Directly pinpoints functional dependencies across
    lags while remaining naturally orthogonal to purely probabilistic
    volatility (such as GARCH processes), eliminating the need for
    fragile linear pre-whitening.
  - **Directional Lead-Lag Evaluation:** Exploits the inherent asymmetry
    of Chatterjee’s
    ![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
    "\\xi") (![\\xi(X, Y) \\neq \\xi(Y,
    X)](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi%28X%2C%20Y%29%20%5Cneq%20%5Cxi%28Y%2C%20X%29
    "\\xi(X, Y) \\neq \\xi(Y, X)")) to explicitly separate causal
    directions (![X \\to
    Y](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;X%20%5Cto%20Y
    "X \\to Y") vs. ![Y \\to
    X](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;Y%20%5Cto%20X
    "Y \\to X")) in bivariate and multivariate systems.
  - **Multivariate Network Matrix (`xi_matrix`):** Simultaneously
    evaluate causal pathways across an entire system of time series to
    build directed non-linear networks.
  - **Surrogate-Based FWER Control with Practical Safeguards:** Controls
    multiple testing bias across lags and variable pairs via IAAFT and
    phase-difference-preserving MIAAFT (Schreiber & Schmitz, 2000)
    max-statistic distributions. For multivariate analyses,
    contemporaneous correlations (Lag 0) and self-loops
    (autocorrelations) are evaluated separately from lagged
    cross-correlations (Lag \> 0) as a practical safeguard against
    threshold inflation (note that because Lag 0 and Lag \> 0 families
    are each controlled at `sig_level`, simultaneous claims across both
    families carry a combined FWER upper bound of `2 * sig_level`;
    specify `sig_level = alpha / 2` for strict overall control at
    ![\\alpha](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Calpha
    "\\alpha")).
  - **Exact Tie-Aware Computation:** Implements Chatterjee’s (2021)
    general tie-aware formula for the response series together with the
    exact analytical expectation over all uniform random tie-breakings
    of the predictor series in ![O(n \\log
    n)](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;O%28n%20%5Clog%20n%29
    "O(n \\log n)") time, ensuring deterministic results without
    autocorrelation-induced tie inflation or discrete-response
    underestimation.
  - **Tidyverse-ready & Publication-Quality UI:** All functions return
    Tidy data frames. The `autoplot()` methods instantly generate
    beautiful, unified, and publication-ready `ggplot2` visualizations.
  - **High-Performance Rolling Analysis:** Fully parallelized (via
    `doFuture`) rolling window functions to capture time-varying
    dependencies smoothly and efficiently.

## Note on Stationarity and Preprocessing

While **xiacf** is model-free and avoids parametric pre-whitening, both
Chatterjee’s
![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
"\\xi") and Fourier-based (IAAFT/MIAAFT) surrogates strictly assume
**stationarity**. Deterministic trends or strong seasonal cycles act as
dominant functional mappings that can trivially inflate
![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
"\\xi") and distort surrogate null distributions. Users should apply
non-parametric detrending (e.g., first differencing) and, where
appropriate, seasonal adjustment prior to analysis.

## Installation

You can install the stable version of xiacf from CRAN with:

``` r
install.packages("xiacf")
```

You can install the development version from
[GitHub](https://github.com/yetanothersu/xiacf) with:

``` r
# install.packages("remotes")
remotes::install_github("yetanothersu/xiacf")
```

## Basic Usage

### 1\. Univariate Non-linear ACF (![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi "\\xi")-ACF)

Detecting strong non-linear auto-dependence that standard linear ACF
fails to capture.

``` r
### 1. Univariate Non-linear ACF (xi-ACF)

library(xiacf)
library(ggplot2)

set.seed(42)
n <- 300

# Generate a series with V-shaped auto-dependence (mean zero)
# Standard Pearson ACF will miss this, but Xi-ACF will detect it.
A <- numeric(n)
A[1] <- rnorm(1)
for (t in 2:n) {
  # Subtracting 0.8 keeps the series centered around 0
  A[t] <- abs(A[t - 1]) - 0.8 + rnorm(1, sd = 0.2)
}

res_acf <- xi_acf(A, max_lag = 5, n_surr = 249)
#> Warning in check_surrogate_count(n_surr = n_surr, sig_level = sig_level, : For
#> 5 simultaneous tests at sig_level = 0.05, the empirical distribution of the
#> max-statistic may be unstable with n_surr = 249. Recommended n_surr is at least
#> 399.
print(res_acf)
#> 
#> === Univariate Xi-Autocorrelation Function ===
#> Time series length: 300
#> Max Lag: 5
#> Surrogates (IAAFT): 249
#> Significance Level: 0.05 (FWER controlled)
#> ==============================================
#> Significant Lags:
#>  Lag        Xi Global_Threshold Xi_Excess
#>    1 0.4470805        0.2941409 0.1529396
autoplot(res_acf)
```

<img src="man/figures/README-xi-acf-1.png" alt="" width="100%" />

### 2\. Bivariate Non-linear CCF (![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi "\\xi")-CCF)

Discovering hidden causal pathways across different time series.

``` r
### 2. Bivariate Non-linear CCF (xi-CCF)

# X is pure noise (mean 0, symmetric)
X <- rnorm(n)
Y <- numeric(n)

# Y is a purely quadratic function of X at lag 2
for (t in 3:n) {
  Y[t] <- X[t - 2]^2 + rnorm(1, sd = 0.2)
}

# Center Y so it contains both negative and positive values.
# Without this, Y is always positive, making abs(Y) purely linear later!
Y <- as.numeric(scale(Y))

res_ccf <- xi_ccf(X, Y, max_lag = 5, n_surr = 249, direction = "both")
#> Warning in check_surrogate_count(n_surr = n_surr, sig_level = sig_level, : For
#> 10 simultaneous tests at sig_level = 0.05, the empirical distribution of the
#> max-statistic may be unstable with n_surr = 249. Recommended n_surr is at least
#> 399.
print(res_ccf)
#> 
#> === Bivariate Xi-Cross-Correlation (CCF) ===
#> Variables: X, Y
#> Time series length: 300
#> Max Lag: 5
#> Direction: both
#> Surrogates (MIAAFT): 249
#> Significance Level: 0.05 (FWER controlled)
#> ============================================
#> Top 5 Strongest Causal Pathways:
#>  Lead_Var Lag_Var Lag        Xi       CCF Global_Threshold Xi_Excess
#>         X       Y   2 0.6736935 0.1458793       0.09556424 0.5781292
autoplot(res_ccf)
```

<img src="man/figures/README-xi-ccf-1.png" alt="" width="100%" />

### 3\. Multivariate Network Matrix

Analyze an entire system of variables at once.

``` r
### 3. Multivariate Network Matrix & Pathway Extraction

Z <- numeric(n)

# Z depends on the absolute value of Y at lag 1
# Because Y is centered, this creates a true V-shaped non-linear relationship
for (t in 2:n) {
  Z[t] <- abs(Y[t - 1]) + rnorm(1, sd = 0.2)
}
Z <- as.numeric(scale(Z))

df_system <- data.frame(X = X, Y = Y, Z = Z)

# Compute the multivariate Xi-correlogram matrix
res_matrix <- xi_matrix(df_system, max_lag = 3, n_surr = 499)

autoplot(res_matrix)
```

<img src="man/figures/README-xi-matrix-1.png" alt="" width="100%" />

``` r

# Extract it for a detailed bivariate analysis with exact FWER re-evaluation!
ext_ccf <- extract_xi_ccf(res_matrix, var_x = "X", var_y = "Z", direction = "x_leads")
autoplot(ext_ccf)
```

<img src="man/figures/README-xi-matrix-2.png" alt="" width="100%" />

### 4\. Rolling Analysis for Dynamic Relationships

Extract time-varying non-linear dependencies. The output is a Tidy data
frame, perfectly structured for custom EDA and visualization.

``` r
### 4. Rolling Analysis for Dynamic Relationships

library(future)
plan(multisession) # or multicore on Linux/macOS

rolling_res <- run_rolling_xi_ccf(
  x = X,
  y = Y,
  window_size = 50,
  step_size = 10,
  max_lag = 3,
  n_surr = 399
)

head(rolling_res)
#>   Window_ID Lead_Var Lag_Var Lag          Xi Global_Threshold Xi_Excess
#> 1         1        x       y   0  0.12200520        0.1446187 0.0000000
#> 2         1        x       y   1 -0.02000000        0.2088976 0.0000000
#> 3         1        x       y   2  0.60790274        0.2088976 0.3990052
#> 4         1        x       y   3 -0.04755435        0.2088976 0.0000000
#> 5         1        y       x   0 -0.14285714        0.1446187 0.0000000
#> 6         1        y       x   1  0.09750000        0.2088976 0.0000000
```

## References

The theoretical foundation and surrogate data methodologies implemented
in this package are based on the following works:

  - **Chatterjee’s
    ![\\xi](https://latex.codecogs.com/png.image?%5Cdpi%7B110%7D&space;%5Cbg_white&space;%5Cxi
    "\\xi"):** Chatterjee, S. (2021). A new coefficient of correlation.
    *Journal of the American Statistical Association*, 116(536),
    2009-2022. <https://doi.org/10.1080/01621459.2020.1758115>
  - **IAAFT / Surrogate Data:** Schreiber, T., & Schmitz, A. (1996).
    Improved surrogate data for nonlinearity tests. *Physical Review
    Letters*, 77(4), 635. <https://doi.org/10.1103/PhysRevLett.77.635>
  - **Multivariate IAAFT (MIAAFT):** Schreiber, T., & Schmitz, A.
    (2000). Surrogate time series. *Physica D: Nonlinear Phenomena*,
    142(3-4), 346-382. <https://doi.org/10.1016/S0167-2789(00)00043-9>
  - **Local Structural Identification (Package Methodology):** Watanabe,
    Y. (2026). Differential diagnosis of nonlinearity: Integrating the
    BDS omnibus test with chatterjee’s xi for local structural
    identification. *SSRN Preprint*.
    <https://doi.org/10.2139/ssrn.6829431>

## License

This project is licensed under the MIT License - see the LICENSE file
for details.
