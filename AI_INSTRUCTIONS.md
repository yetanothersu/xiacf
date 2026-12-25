# AI Assistant Instructions for `xiacf` Package Development

Welcome, AI Assistant! Before proposing any code modifications, refactoring, or generating new files for the `xiacf` repository, you MUST read and strictly adhere to the guidelines and specifications in this document. 

## 1. Core Philosophy

The `xiacf` package is designed to measure non-linear autocorrelation and directional causal spillover using Chatterjee's Xi coefficient, strictly controlling the Family-Wise Error Rate (FWER).

| Aspect | Principle |
| :--- | :--- |
| **Primary Goal** | Provide a model-free, non-parametric framework for identifying nonlinear structural dependencies in time series via Chatterjee's $\xi$ and IAAFT/MIAAFT surrogates. |
| **Scientific Rigor** | **Pursue scientific precision and statistical rigor above all.** Features and algorithms must be mathematically and econometrically valid. Never compromise statistical correctness for the sake of simpler or more elegant code. |
| **Target User** | Researchers and practitioners conducting Exploratory Data Analysis (EDA). |
| **Trade-offs** | Prioritize User Experience (UX) and analytical convenience **only within the strict boundaries of scientific validity.** |
| **Core Academic Value** | 1. **No Parametric Pre-whitening**: Avoids specification errors associated with linear ARMA filtering.<br>2. **Differential Diagnosis**: Isolates deterministic/functional structural dependence (e.g., TAR, chaos) while remaining insensitive to stochastic volatility (e.g., GARCH).<br>3. **Directional Asymmetry**: Separates $X \to Y$ and $Y \to X$ dynamics. |
| **Framing Rule for AI** | **DO NOT overhype "Dual-Family FWER control" as the primary theoretical breakthrough.** Separating Lag 0 and Lag > 0 (and excluding diagonal self-loops in `xi_matrix`) is a **practical engineering calibration** to prevent MIAAFT's preserved contemporaneous correlations from inflating lagged thresholds. Treat it as an essential implementation safeguard, not the main academic contribution. |
| **Stationarity Premise** | "Model-free" does NOT mean "preprocessing-free." The framework strictly requires stationary inputs (prior detrending and deseasonalizing via differencing/filtering are required in empirical use). |

## 2. Rules for AI Behavior

* **Strict English Policy for Codebase:** Regardless of the conversational language used in the prompt (e.g., Japanese), all code comments, ROxygen documentation, and suggested Git commit messages MUST be written in professional English.
* **No Destructive Refactoring:** Do NOT delete existing functions, arguments, or data frame columns just to make the code "cleaner" or "shorter."
* **Preserve Baselines:** Never remove linear metrics (Pearson's ACF/CCF and their confidence intervals). Users absolutely need these as a baseline to compare against non-linear signals.
* **Propose Delta Changes:** Keep existing logic and English ROxygen comments intact. Propose modifications only for the requested scope.
* **Ask Before Deleting:** If you believe a feature or column is truly obsolete, you must explain your reasoning and get explicit permission from the user before removing it.
* **Fail-Fast Principle:** Do NOT silently suppress errors or `NA` values (e.g., using `na.rm = TRUE` in `quantile()` for thresholds). If the C++ engine produces `NA`, the surrogate distribution is compromised, and the execution MUST fail or bypass that specific window safely.

## 3. The "Holy" Specifications (Crucial Features & Mathematics to Maintain)

### A. Immutable Data Structures (Tidy Format)

The output of all core functions must always return a tidy `data.frame` (or `tibble`) containing exactly the following columns. Do not rename, retype, or remove them:

* **`xi_acf` Output Format:**
  * `Lag`: The integer lag value (strictly greater than 0).
  * `ACF`: Linear autocorrelation coefficient (Mandatory for baseline comparison).
  * `Xi`: Chatterjee's Xi value for the given lag.
  * `Pointwise_Threshold`: The per-lag pointwise significance threshold.
  * `Global_Threshold`: The FWER-controlled max-statistic threshold.
  * `ACF_CI`: Pointwise white-noise asymptotic confidence interval for the linear autocorrelation.
  * `Xi_Excess`: The excess dependence (`pmax(0, Xi - Global_Threshold)`).
  * `P_Value`: The finite-sample (+1 corrected) FWER-adjusted global empirical p-value corresponding to `Global_Threshold`.
  * *(In rolling functions, ensure `Window_ID` and `P_Value` are strictly preserved.)*

* **`xi_ccf` and `xi_matrix` Output Format:**
  * `Lead_Var`: The leading variable name (Candidate lead variable).
  * `Lag_Var`: The lagging variable name (Candidate lagging variable).
  * `Lag`: The integer lag value.
  * `Xi`: Chatterjee's Xi value.
  * `Global_Threshold`: The FWER-controlled max-statistic threshold.
  * `Xi_Excess`: The excess dependence (`pmax(0, Xi - Global_Threshold)`).
  * `P_Value`: The finite-sample (+1 corrected) family-specific FWER-adjusted empirical p-value (`NA` on `xi_matrix` diagonals).
  * `CCF`: Linear cross-correlation coefficient in `xi_ccf` (Mandatory for baseline comparison).
  * `CCF_CI`: Pointwise white-noise asymptotic confidence interval for the linear correlation in `xi_ccf`.
  * *(In rolling functions, ensure `Window_ID` and `P_Value` are strictly preserved.)*

### B. Strict Mathematical Definition of Chatterjee's Xi

* **Chatterjee (2021) General Tie-Aware Formula:** You MUST implement Chatterjee's general tie-aware definition for the response $Y$ using upper ranks $r_i = \#\{j : Y_j \le Y_i\}$, lower counts $l_i = \#\{j : Y_j \ge Y_i\}$, and the normalized general denominator $\frac{2}{n}\sum_{i=1}^n l_i (n - l_i)$ (computed in `double` precision to prevent 32-bit integer overflow; return `NA_REAL` if the denominator is $\le 0$, e.g. constant $Y$).
  * When there are no ties in $Y$, this general denominator reduces identically to $(n^2 - 1) / 3$, yielding the exact continuous formula $\xi = 1 - \frac{3 \sum |r_{i+1} - r_i|}{n^2 - 1}$.
  * NEVER use Kendall's $\tau$ denominator $n(n-1)/2$, and NEVER break ties in $Y$ randomly with a fixed $n^2 - 1$ denominator (which severely underestimates $\xi$ for discrete/binary $Y$ and introduces seed-dependent variance).
* **Exact Closed-Form Tie Averaging for $X$:** For ties in the predictor $X$, you MUST compute the exact analytical expectation of $\sum |r_{i+1} - r_i|$ over all uniform random tie-breakings within each $X$ tie group (within-group edges via sorted group weights and between-group edges via a two-pointer prefix-sum scan in $O(n \log n)$ total time).
  * NEVER leave $X$ ties in the arbitrary order returned by `arma::sort_index(x)` (`std::sort`), as residual temporal ordering within persistent $X$ tie blocks leaks autocorrelation from $Y$ and severely inflates $\xi$ even under independence.
  * This closed-form estimator is deterministic (no RNG consumption), matches the tie-free continuous formula identically when no ties exist, and runs in $O(n \log n)$.

### C. Core Functions & C++ Boundaries

* **C++ Engine (`src/testing_engine.cpp` or equivalent)**:
  * `compute_xi_acf_maxstat_cpp`: Must evaluate single time-series non-linear autocorrelation thresholds under the null hypothesis using proper surrogate/shuffling methods (`generate_single_iaaft_worker` with Hermitian-symmetric random phases).
  * `compute_xi_matrix_maxstat_cpp`: Must SKIP self-loops (`i == j`) in the FWER max-statistic search to isolate pure cross-edges.
  * `compute_xi_ccf_maxstat_cpp`: Must independently evaluate X -> Y and Y -> X based on the `both_directions` flag. Do not revert to the legacy continuous negative-to-positive lag implementation.
  * **Memory Management:** Surrogate generation (`generate_single_iaaft_worker` and `generate_single_miaaft_worker`) must precompute sorted series and FFT spectra outside the Monte Carlo loop and use an **in-place update** structure inside the FWER loop. Do NOT rewrite this to generate massive 3D arrays upfront, as it will cause critical memory overflow. An unexported single-surrogate helper (`miaaft_single_cpp`, returning one $N \times p$ matrix only) is permitted solely for internal unit testing and must NEVER be exported in `NAMESPACE`.
  * **Native Routine Registration (`R_forceSymbols`):** Keep the `// [[Rcpp::init]]` hook `xiacf_init_force_symbols(DllInfo *dll)` in `src/xi_math.cpp` calling `R_forceSymbols(dll, TRUE);` so `Rcpp::compileAttributes()` automatically enforces `forceSymbols = TRUE` on every regeneration.
* **R Wrappers (`R/xi_acf.R`, `R/xi_ccf.R`, `R/xi_matrix.R`, `R/extract.R`)**:
  * `xi_acf` must calculate linear ACF using `stats::acf` to populate the baseline `ACF` and `ACF_CI` columns, and compute `Pointwise_Threshold` row-wise per lag.
  * `xi_ccf` must default to `max_lag = 10` (aligned with `xi_acf` and `xi_matrix`), support the `direction = c("both", "x_leads")` argument, and dynamically scale the family size (`num_tests`) for FWER penalty calculations.
  * All three core functions must store `max_iter` and `null_dist` (plain numeric vectors; `numeric(0)` for `lagged` when `max_lag = 0`) in the returned S3 object.
  * **Extractor Inheritance Guardrail (`extract_xi_acf`, `extract_xi_ccf`):** As a guardrail against silently relaxing the parent specification, `max_lag` and `sig_level` are inherited from the parent `xi_matrix` object and MUST NOT be overridden via `...`. Precision parameters (`n_surr`, `max_iter`) may be passed explicitly only when greater than or equal to the parent settings (with legacy fallback `100L` when `obj$max_iter` is `NULL`). `extract_xi_acf()` must reject parent objects with `max_lag < 1`. Document clearly that recalibrating on subsets chosen after exploratory screening introduces selective inference and does not preserve overall multivariate FWER.
  * **Strict NA / Non-Finite Handling:** Do NOT use `na.omit()` or implicit omissions as it distorts time-series lag structures. If `NA`, `NaN`, or `Inf`/`-Inf` values are present anywhere in the input vectors or matrices, throw a hard `stop()`.

### D. Domain-Specific Mathematical Rules & FWER Control

* **Anti p-hacking:** Do not alter the family size calculations used for FWER thresholds (e.g., `p*(p-1)` for matrix analysis, or `max_lag` for ACF analysis) to simplify code. These are mathematically required to maintain statistical validity.
* **Lag 0 Exclusion in `xi_acf`:** Lag 0 represents perfect self-identity and carries no statistical meaning for autocorrelation testing. It MUST be excluded from both the calculation and the FWER family size (`num_tests = max_lag`) to avoid inflating the global threshold unnecessarily.
* **Asymmetry in CCF:** Chatterjee's Xi is strictly asymmetric. Even at Lag 0 (contemporaneous), X -> Y and Y -> X must be treated, stored, and plotted as independent values.
* **Preserving Linear Structures in MIAAFT (Schreiber & Schmitz, 2000):** When generating multivariate surrogates, you MUST preserve both auto-spectra and pairwise linear cross-spectra (all lagged linear cross-correlations) by preserving the original Fourier phase differences $\phi_{j,k} - \phi_{l,k}$:
  * **Initialization:** Add a single Hermitian-symmetric shared random phase shift $\alpha_k$ to each series' original complex Fourier spectrum: $S_f(k, j) = X_f(k, j) e^{i\alpha_k}$ (keeping DC intact with $\alpha_0 = 0$ and a common sign flip at the Nyquist frequency for even $n$). NEVER discard original phases by multiplying $|X_f|$ directly by shared phases, as that resets all phase differences to zero and injects spurious positive lag-0 correlation.
  * **Iteration:** After marginal rank matching, update phases across all series using a single frequency-wise optimal common phase shift $\alpha_k = \operatorname{atan2}(\sum_j \sin(\psi_{j,k} - \phi_{j,k}), \sum_j \cos(\psi_{j,k} - \phi_{j,k}))$ applied to $X_f(k, j)$ (with Hermitian symmetry $\alpha_{n-k} = -\alpha_k$). NEVER update column phases independently during MIAAFT iterations, as that destroys the cross-spectrum.
* **Dual-Family FWER Control (Lag 0 vs Lag > 0):** In multivariate and bivariate analyses (`xi_matrix`, `xi_ccf`), Lag 0 (contemporaneous confounding) and Lag > 0 (temporal causal propagation) represent fundamentally different hypotheses. They MUST be evaluated against **separate FWER max-statistic distributions** (e.g., `max_dist_lag0` and `max_dist_lagged` in C++). NEVER merge them into a single global threshold, as MIAAFT's preservation of Lag 0 structures will cause a massive "Masking Effect" that destroys the statistical power of lagged signals. Document clearly that because each family is controlled at `sig_level`, simultaneous claims across both families carry a combined FWER upper bound of `2 * sig_level` (recommend `sig_level = alpha / 2` when strict combined control is desired).
* **Lag-0 & Self-Loop Exclusion in FWER Calculations**:
   - In `xi_acf`, Lag 0 ($\xi = 1$) must be excluded; `num_tests = max_lag`.
   - In `xi_ccf` and `xi_matrix`, keep the max-statistic distributions for Lag 0 (`max_dist_lag0`) and Lag > 0 (`max_dist_lagged`) strictly separate in the C++ engine.
   - In `xi_matrix`, diagonal elements (autocorrelations, `i == j`) must be excluded from FWER threshold calculations (`Global_Threshold = NA`), scaling the family size to $p(p-1)$.
* **Finite-Sample (+1 Corrected) Rank Thresholds & P-Values:** All FWER thresholds and `P_Value` columns MUST use the centralized finite-sample (+1 corrected) helpers (`compute_fwer_threshold()`, `compute_fwer_pvalue()`):
  * Empirical p-value: $p = (1 + \sum_{b=1}^B \mathbf{1}(M_b \ge \xi_{\text{obs}})) / (B + 1)$.
  * Critical threshold: exact order statistic $M_{(k)}$ with $k = (B + 1) - \lfloor \alpha (B + 1) + 10^{-12} \rfloor$ (clamped to $[1, B]$), guaranteeing `Xi > Global_Threshold` $\iff$ `P_Value <= sig_level` (including ties) whenever $B \ge \lceil 1/\alpha \rceil - 1$.
  * Fail-Fast: Never pass `na.rm = TRUE` when computing thresholds or p-values; any non-finite value in the active null distribution must throw an immediate error.
* **Surrogate Count Validation:** The package MUST verify that the user-provided `n_surr` is sufficient to compute the threshold for the given `sig_level` and search family size using the centralized `check_surrogate_count()` utility (aligned with the $B + 1$ rule: `min_required = ceiling(1 / sig_level) - 1`, `recommended = max(399L, ceiling(num_tests / sig_level) - 1L)`).

### E. UI & Visualization Rules (Print and Autoplot)

* **`autoplot` Stabilization (DO NOT TOUCH VISUALS WITHOUT PERMISSION):**
  * The current chart layouts, custom themes, color palettes, and ribbon layers (`geom_ribbon` for confidence intervals, `geom_hline`/`geom_line` for significance thresholds) are carefully designed for EDA.
  * Do NOT modify the theme settings, font scaling, axis boundaries, or layer ordering in `R/autoplot.R`.
  * For `autoplot.xi_acf` and `autoplot.xi_ccf`, the visual comparison between linear metrics (with their CIs) and non-linear `Xi` (with its `Global_Threshold`) must remain clear and integrated as currently implemented.
  * For `autoplot.xi_matrix`, the multi-panel matrix grid or network plot layout must preserve its custom mapping aesthetics.
* **`print` Methods (S3 Method Consistency):**
  * Console print output (e.g., `print.xi_matrix`, `print.xi_acf`, `print.xi_ccf`) must cleanly summarize key metadata (e.g., number of series `p`, time-series length `n`, `max_lag`, `n_surr`, and `sig_level`).
  * Do NOT rewrite print methods to output raw data frame dumps or truncate important analytical configurations unless requested.

### F. Parallelization & Reproducibility

* **Parallel Framework (`doFuture`):** The package strictly uses the `doFuture` framework (with `foreach` and `%dofuture%`) for parallel processing (e.g., in rolling analyses). Do NOT replace this with `parallel::mclapply`, `pbapply`, or `furrr` unless explicitly requested. Ensure cross-platform compatibility.
* **CRAN CPU Core & `future::plan()` Policy (Strict Compliance):** NEVER use `parallel::detectCores()` and NEVER overwrite the caller's `future::plan()` behind their back. In rolling functions (`run_rolling_xi_acf`, `run_rolling_xi_ccf`), when `n_cores = NULL` (default), strictly respect and leave the active `future::plan()` unchanged. Only when the user explicitly supplies `n_cores` (`1L` -> `future::sequential`, `> 1L` -> `future::multisession`, capped at `parallelly::availableCores()` with a warning) should the plan be switched, always saving `old_plan <- future::plan(...)` and restoring it via `on.exit(future::plan(old_plan), add = TRUE)`. Rolling checkpoints in `save_dir` must be written atomically and validated against a metadata manifest (`checkpoint_meta.rds`) to prevent silently reusing stale results; corrupted or mismatched window checkpoints must fail fast with an error.
* **Sequential Testing:** All test suites (e.g., `testthat`) MUST be strictly constrained to sequential execution to comply with CRAN's 2-core limit. Ensure `future::plan(future::sequential)` is explicitly declared in a global `tests/testthat/setup.R` file.
* **Explicit Package Loading:** When using `%dofuture%`, you MUST explicitly pass `.options.future = list(packages = c("xiacf", "stats"))` to ensure worker processes can find internal C++ functions.
* **Strict RNG Control:** Scientific reproducibility is an absolute requirement.
  * **In R:** When executing parallel loops, always ensure proper random seed handling by explicitly passing `.options.future = list(seed = TRUE)` to `foreach`.
  * **In C++:** Strictly rely on R's random number generator (e.g., via `Rcpp::RNGScope` and R's native C API like `R::runif` in helper functions such as `generate_shared_random_phases`). Do NOT use standard C++ `<random>` libraries that bypass R's RNG state. Calling `set.seed()` in the R session must guarantee identical, bit-for-bit reproducible results across all surrogate generations and statistical tests.
    * **Floating-Point Safeguard:** When using `R::runif(0, 1)` for dynamic index generation (e.g., in shuffling or randomized tie-breaking algorithms like `floor(R::runif(0, 1) * (i + 1))`), floating-point rounding errors can catastrophically cause the value to evaluate exactly to `i + 1` during massive Monte Carlo loops. This will result in an out-of-bounds memory access and a segmentation fault (`exit code -11`). You MUST always explicitly clamp generated indices using `std::min` or an equivalent defensive guard to guarantee they never exceed the valid array boundaries.
* **Defensive C++ Memory & Thread Safety for Parallel Computing:**
  * **Nested Parallelism Fatalities:** The `xiacf` package actively leverages high-level R parallel frameworks (`future`, `future.apply`, `doFuture` with `foreach`). R's core APIs and memory management tools (such as garbage collection) are fundamentally single-threaded and not thread-safe. 
  * **Strict Constraints on C++ Sub-threads:** Inside any exported C++ (Rcpp) function, you MUST NOT introduce independent or nested multi-threading (e.g., unconstrained OpenMP loops or dynamic BLAS thread spawning) that conflicts with the parent R parallel workers. Such behavior will exhaust system connections, trigger race conditions over the RNG state, and cause the child process to be immediately aborted with a `FutureInterruptError` or a crash. Keep all internal C++ loops lean, safe, and thread-isolated.
  * **The Armadillo Subview Reference Trap:** When passing Armadillo subviews (e.g., `X.subvec(...)` or `X.col(...)`) to helper functions like `xi_coefficient` within intense Monte Carlo loops, **NEVER** use `const arma::vec&` (pass-by-reference). Armadillo dynamically generates temporary objects for subviews. In high-concurrency parallel environments (`multisession`), the rapid creation and destruction of these temporaries leads to dangling pointers, memory access violations, and immediate worker segmentation faults. You **MUST** use pass-by-value (`arma::vec`) for these functional inputs to guarantee a safe, thread-local memory copy.
  * **Strict In-Place Memory Recycling:** When generating surrogate data, **NEVER** allocate massive upfront matrices or 3D arrays (e.g., `arma::cube` of size N x p x n_surr). This will instantly trigger OS-level OOM-killers during parallel executions. You **MUST** strictly adhere to in-place memory recycling (e.g., allocating a single `arma::vec` or `arma::mat` outside the loop and overwriting it iteratively via internal worker functions like `generate_single_iaaft_worker`).

**Acknowledgment:** Upon reading this file at the start of a session, reply ONLY with: "Guidelines acknowledged. What are the requirements for the current task?"