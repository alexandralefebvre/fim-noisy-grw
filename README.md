Observed Fisher information in a noisy Gaussian random walk
================

Code accompanying the study \[1\] on the exact score and observed
information matrix for a Gaussian random walk under noise (A. Lefebvre
and G. Nuel, 2026).

# Notation

Let $X = (X_1, \ldots, X_n)$ denote the latent chain and
$Z = (Z_1, \ldots, Z_n)$ the observations. We set
$X_1 \sim \mathcal{N}(\alpha, \varepsilon^2)$,
$X_i = X_{i-1} + \varepsilon U_{i-1}$ for $i > 1$, and
$Z_i = X_i + \eta V_i$ for $i \geq 1$, with i.i.d. standard normal
$U_i, V_i$.

# Main functions

Source files are located in folder `R/`. The core function `grw_der()`
in `compute_derivatives.R` takes `c(log(eta), log(epsilon))`, fixed
`alpha`, and a list of observed series as input. It returns the
log-likelihood, score, Hessian matrix, and optionally posterior state
mean and variance when `post_x` is `TRUE`.

Below we simulate paths via `simu()` in `simulation.R`, evaluate
`grw_der()` at `(log eta, log epsilon) = (0.8, 0.6)`, and check
analytical derivatives against finite differences.

``` r
source("R/simulation.R")
source("R/compute_derivatives.R")

alpha <- 1
sim <- simu(
  n = rep(100, 25),
  eta = 1.1,
  epsilon = 0.2,
  alpha = alpha,
  seed = 42
)

at <- c(log_eta = 0.8, log_epsilon = 0.6)
res <- grw_der(param = at, alpha = alpha, data = sim$z, hessian = TRUE)
res
```

    ## $loglik
    ## [1] -5485.59
    ## 
    ## $score
    ##     log_eta log_epsilon 
    ##  -1262.7549   -845.0436 
    ## 
    ## $hessian
    ##                log_eta log_epsilon
    ## log_eta     -1125.4748    551.1198
    ## log_epsilon   551.1198   -761.1679

``` r
h <- 1e-6
res_eta <- grw_der(
  param = at + c(h, 0),
  data = sim$z,
  alpha = alpha,
  hessian = FALSE
)
res_eps <- grw_der(
  param = at + c(0, h),
  data = sim$z,
  alpha = alpha,
  hessian = FALSE
)
score_fd <- c(
  (res_eta$loglik - res$loglik) / h,
  (res_eps$loglik - res$loglik) / h
)
knitr::kable(
  rbind(Exact = res$score, Approx = score_fd),
  col.names = c("log eta", "log epsilon"),
  caption = paste(
    "Analytical score versus finite differences of the log-likelihood", 
    "reported as partial derivatives with respect to the parameter in the",
    "header row."
  )
)
```

|        |   log eta | log epsilon |
|:-------|----------:|------------:|
| Exact  | -1262.755 |   -845.0436 |
| Approx | -1262.755 |   -845.0440 |

Analytical score versus finite differences of the log-likelihood
reported as partial derivatives with respect to the parameter in the
header row.

``` r
fim_fd <- -rbind(
  (res_eta$score - res$score) / h,
  (res_eps$score - res$score) / h
)[-2]
knitr::kable(
  rbind(Exact = -res$hessian[-2], Approx = fim_fd),
  col.names = c(
    "(log eta, log eta)",
    "(log epsilon, log eta)",
    "(log epsilon, log epsilon)"
  ),
  caption = paste(
    "Analytical observed information versus finite differences of the score,",
    "reported as partial derivatives with respect to the parameters in the",
    "header row."
    )
)
```

|        | (log eta, log eta) | (log epsilon, log eta) | (log epsilon, log epsilon) |
|:-------|-------------------:|-----------------------:|---------------------------:|
| Exact  |           1125.475 |              -551.1198 |                   761.1679 |
| Approx |           1125.475 |              -551.1199 |                   761.1681 |

Analytical observed information versus finite differences of the score,
reported as partial derivatives with respect to the parameters in the
header row.

# Newton-Raphson estimation and intervals

Maximum likelihood estimation and asymptotic intervals are illustrated
using `init_nr()` and `optim_nr()` from `nr_algo.R`. When `verbose` is
set to `TRUE`, each step prints diagnostics including `max_score`, the
largest absolute value of the exact score (meant to check whether the
score vanishes at the last iteration).

``` r
source("R/nr_algo.R")

alpha <- 1
sim <- simu(
  n = rep(100, 25),
  eta = 1.1,
  epsilon = 0.2,
  alpha = alpha,
  seed = 42
)
init <- init_nr(nrep = 10, data = sim$z, alpha = alpha, verbose = FALSE)
opt <- optim_nr(
  param = init,
  data = sim$z,
  alpha = alpha,
  niter = 20,
  tol = 1e-15,
  verbose = TRUE
)
```

    ## param = 0.2014617 -1.354124 loglik = -4042.882 tol = 0.2379223 max_score = 453.4392 
    ## param = 0.07857706 -1.592046 loglik = -4009.416 tol = 0.0156611 max_score = 71.1541 
    ## param = 0.09423816 -1.584686 loglik = -4008.833 tol = 0.0002706038 max_score = 1.013108 
    ## param = 0.09445903 -1.584416 loglik = -4008.833 tol = 5.123867e-08 max_score = 0.0002313469 
    ## param = 0.09445908 -1.584416 loglik = -4008.833 tol = 2.766335e-15 max_score = 1.233147e-11 
    ## param = 0.09445908 -1.584416 loglik = -4008.833 tol = 2.497533e-15 max_score = 5.644374e-13 
    ## param = 0.09445908 -1.584416 loglik = -4008.833 tol = 1.343739e-16 max_score = 1.966205e-13

``` r
opt$score
```

    ##       log_eta   log_epsilon 
    ## -1.966205e-13 -4.085621e-14

``` r
opt$hessian
```

    ##                log_eta log_epsilon
    ## log_eta     -4305.5656   -227.8851
    ## log_epsilon  -227.8851   -238.6641

``` r
inv_fim <- -solve(opt$hessian) # Inverse of the Fisher information
se <- sqrt(diag(inv_fim))
ci_tbl <- rbind(
  eta = exp(opt$param[1] + c(0, -1, 1) * 1.96 * se[1]),
  epsilon = exp(opt$param[2] + c(0, -1, 1) * 1.96 * se[2])
)
knitr::kable(
  ci_tbl,
  col.names = c("estimate", "lower bound", "upper bound"),
  caption = "Estimates and 95% Wald confidence intervals."
)
```

|         |  estimate | lower bound | upper bound |
|:--------|----------:|------------:|------------:|
| eta     | 1.0990642 |   1.0658835 |   1.1332778 |
| epsilon | 0.2050676 |   0.1800322 |   0.2335844 |

Estimates and 95% Wald confidence intervals.

# Posterior latent state densities

Setting `post_x` to `TRUE` instructs `grw_der()` to return posterior
state means and variances.

``` r
alpha <- 1
sim <- simu(n = 300, eta = 1.1, epsilon = 0.2, alpha = alpha, seed = 42)

init <- init_nr(nrep = 10, data = sim$z, alpha = alpha, verbose = FALSE)
opt <- optim_nr(
  param = init,
  data = sim$z,
  alpha = alpha,
  niter = 20,
  tol = 1e-15,
  verbose = FALSE
)
res <- grw_der(
  param = opt$param,
  data = sim$z,
  alpha = alpha,
  hessian = FALSE,
  post_x = TRUE
)

j <- 1
idx <- seq_along(sim$z[[j]])
mean_j <- res$post_x$M[[j]]
sd_j <- sqrt(res$post_x$S2[[j]])

plot(sim$z[[j]], xlab = "index i", ylab = "", cex.lab = 1.4, cex.axis = 1.4)
lines(sim$x[[j]], col = "blue")
lines(mean_j, col = "red")
polygon(
  c(idx, rev(idx)),
  c(mean_j - 1.96 * sd_j, rev(mean_j + 1.96 * sd_j)),
  col = rgb(1, 0, 0, alpha = 0.20),
  border = FALSE
)
legend(
  "topright",
  legend = c("Observed Z", "'True' latent X", "Estimate {X|Z}"),
  lty = c(NA, 1, 1),
  pch = c(1, NA, NA),
  bg = "white",
  col = c("black", "blue", "red"),
  cex = 0.8
)
```

<figure>
<img src="README_files/figure-gfm/post_state-1.png"
alt="Observed sequence Z, true latent random walk X (used for simulations), and posterior mean of X given Z with its 95% pointwise credibility band." />
<figcaption aria-hidden="true">Observed sequence Z, true latent random
walk X (used for simulations), and posterior mean of X given Z with its
95% pointwise credibility band.</figcaption>
</figure>

# Contact

Please send any questions or suggestions to [Alexandra
Lefebvre](mailto:alexandra.lefebvre@math.cnrs.fr).

# References

\[1\] Lefebvre, A., & Nuel, G. (2026). *Observed Fisher Information in
hidden Markov models - Application to a noisy Gaussian random walk*.
Preprint on arXiv.
[doi:10.48550/arXiv.2606.02118](https://doi.org/10.48550/arXiv.2606.02118)

\[2\] Oakes, D. (1999). *Direct calculation of the information matrix
via the EM algorithm*. JRSS: Series B, 61(2), 479–482.
[doi:10.1111/1467-9868.00188](https://doi.org/10.1111/1467-9868.00188)
