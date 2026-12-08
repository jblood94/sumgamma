# sumgamma

**`sumgamma`** provides fast, machine-precision distribution functions, quantile inversion, random sampling, and exact closed-form moments for the convolution of arbitrary independent, non-identical Gamma random variables:

$$X = \sum_{i=1}^K X_i, \qquad X_i \sim \text{Gamma}(\text{shape} = \alpha_i, \; \text{rate} = \tau_i)$$

Built on **C++17** and **Rcpp** with **zero external R package dependencies** beyond base `stats`, `sumgamma` is designed to handle both routine convolutions and extreme multi-scale or heavy-tailed parameter regimes (e.g., $\tau_{\max} / \tau_{\min} \gg 10^4$, $K > 10^3$, or $\sum \alpha_i < 0.1$) with $\le 10^{-12}$ absolute error and full log-space tail accuracy down to $10^{-300}$.

---

## ✨ Key Features & Numerical Architecture

| Component | Algorithm | Highlights |
| :--- | :--- | :--- |
| **80-bit FFT Mixture** | Moschopoulos (1985) infinite Gamma mixture via an 80-bit `long double` Radix-2 FFT (`compute_w_fft_ld`) with active-set shrinking and Poisson-windowed C++ evaluation. | Pushes the FFT noise floor from $10^{-12}$ (64-bit) down to $10^{-16}$; supports exact categorical-Gamma sampling. |
| **Saddlepoint Contour Integral** | Unified Bromwich / Gil-Pelaez contour shifted to $s = \hat{t} + iz$ (`psumgamma_inv_cpp`, `dsumgamma_inv_cpp`) with hyperbolic singularity scaling, geometric midpoint splitting, Wynn's $\epsilon$-algorithm, and $\mathcal{O}(1)$ suffix-moment Taylor acceleration. | Computes $\log F(x)$ ($x < \mu$) and $\log S(x)$ ($x > \mu$) directly with $\mathcal{O}(N)$ memory and zero subtractive cancellation. |
| **Adaptive Hyman Log-Splines** | Leave-Half-Out (Richardson) adaptive knot refinement in $(\log x, \log p)$ space with $C^1$ log-linear tail clamping and 1-step Newton-polished quantile inversion. | $\le 10^{-12}$ CDF/SF error with nanosecond $\mathcal{O}(1)$ evaluation and guaranteed monotonicity on $(-\infty, \infty)$. |
| **Exact Closed-Form Moments** | Analytical cumulants $\kappa_m = (m-1)! \sum \alpha_i \tau_i^{-m}$ and complete Bell polynomial recursion (`msumgamma`). | Exact mean, variance, skewness, excess kurtosis, and raw/central moments in $\mathcal{O}(K)$ time. |

**Note on Deep-Tail Accuracy ($p < 10^{-15}$):**
The `"spline"` and `"mixture"` methods target probabilities down to $e^{-35} \approx 6.3 \times 10^{-16}$. For rare-event log-likelihoods or extreme-tail queries below $10^{-15}$ (e.g., $p = 10^{-100}$), use `method = "integration"` with `log.p = TRUE` (or `log = TRUE`), which evaluates $\log F(x)$, $\log S(x)$, and $\log f(x)$ directly with ~14-digit accuracy and zero subtractive cancellation.

---

## 📦 Installation

Requires a C++17-compatible compiler (`Rtools` on Windows, `Xcode` CLI tools on macOS, or `g++`/`clang++` on Linux).

```r
# Install from GitHub
remotes::install_github("jblood94/sumgamma")

# Or install locally from the package root
devtools::install()
```

