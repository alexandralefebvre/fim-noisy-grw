# This file contains the main function `grw_der()`, which computes the
# log-likelihood of a noisy GRW, its score, and its Hessian matrix.

#' Log-likelihood, score, and Hessian of a noisy Gaussian random walk
#'
#' @param param Numeric vector of length 2 giving the log-transformed
#'   parameters `c(log(eta), log(epsilon))`.
#' @param alpha Numeric scalar; fixed mean of the initial latent state.
#' @param data List of observed sequences in the same format as element `z`
#'   returned by `simu()`.
#' @param hessian Logical scalar; if `TRUE`, the Hessian matrix of the
#'   log-likelihood is returned (default: `TRUE`).
#' @param post_x Logical scalar; if `TRUE`, the posterior means and variances
#'   of the latent states are returned (default: `FALSE`).
#'
#' @return A list containing:
#' \describe{
#'   \item{loglik}{Numeric scalar giving the log-likelihood at `param`.}
#'   \item{score}{Numeric vector of length 2 giving the score (gradient of the
#'     log-likelihood with respect to `param`).}
#'   \item{hessian}{2x2 numeric Hessian matrix of the log-likelihood (only
#'     returned when `hessian = TRUE`).}
#'   \item{post_x}{List with two elements (only returned when `post_x = TRUE`):
#'     `M`, a list of the same length as `data` whose `j`-th element is the
#'     vector of posterior means of the latent states, and `S2`, a list of the
#'     same length as `data` whose `j`-th element is the vector of posterior
#'     variances.}
#' }
grw_der <- function(param, data, alpha, hessian = TRUE, post_x = FALSE) {
  # Initialize outputs
  res_loglik <- 0
  res_grad <- rep(0, length(param))
  if (hessian) {
    hessian_11 <- 0
    hessian_21 <- 0
    hessian_22 <- 0
  }
  if (post_x) {
    n_seq <- length(data)
    x <- list(M = vector("list", n_seq), S2 = vector("list", n_seq))
  }
  
  eta <- exp(param[1])
  epsilon <- exp(param[2])
  aux_e <- exp(-2 * param) # stored as it is reused throughout
  
  # Forward-backward passes and their derivatives
  for (j in seq_along(data)) {
    # Notation matches Lefebvre & Nuel (2026), arXiv:2606.02118:
    #   K, L      : forward and backward log-normalizing constants
    #   mu, sigma : forward filtering mean and standard deviation
    #   nu, tau   : backward message mean and standard deviation
    #   A, B      : forward and backward polynomial coefficients (dim n x 2 x 3)
    #   M, S2     : posterior latent state mean and variance
    #   P, Q, N   : terms in the posterior mean on two consecutive latent states
    #   R2, T2    : terms in the posterior variance on two consecutive latent states
    # Notation differences with the article:
    #   hessian_11, hessian_21, hessian_22: (1, 1), (1, 2), and (2, 2) entries of
    #     the Hessian (denoted H11, H12, and H22, respectively, in the article)
    
    z <- data[[j]]
    n <- length(z)
    
    K <- rep(NA_real_, n)
    L <- rep(NA_real_, n)
    mu <- rep(NA_real_, n)
    sigma <- rep(NA_real_, n)
    nu <- rep(NA_real_, n)
    tau <- rep(NA_real_, n)
    A <- array(NA_real_, dim = c(n, 2, 3))
    B <- array(NA_real_, dim = c(n, 2, 3))
    
    # Forward pass
    K[1] <- dnorm(z[1], alpha, sqrt(epsilon^2 + eta^2), log = TRUE)
    mu[1] <- (z[1] * epsilon^2 + alpha * eta^2) / (epsilon^2 + eta^2)
    sigma[1] <- sqrt((epsilon^2 * eta^2) / (epsilon^2 + eta^2))
    
    # Distribute '*' row by row (arrays and matrices differ in R)
    tmp <- rbind(
      c(z[1]^2, -2 * z[1], 1) * aux_e[1],
      c(alpha^2, -2 * alpha, 1) * aux_e[2]
    )
    tmp[, 1] <- tmp[, 1] - 1
    A[1, , ] <- tmp
    
    for (i in 2:n) {
      var_prev <- sigma[i - 1]^2 + epsilon^2
      var_tot <- eta^2 + var_prev
      K[i] <- K[i - 1] + dnorm(z[i], mu[i - 1], sqrt(var_tot), log = TRUE)
      mu[i] <- (mu[i - 1] * eta^2 + z[i] * var_prev) / var_tot
      sigma[i] <- sqrt((eta^2 * var_prev) / var_tot)
    }
    
    # Store P, Q, R2 for reuse in the recursion for A and the (2, 2) entry
    # of the Hessian (hessian_22)
    P <- sigma[-n]^2 / (epsilon^2 + sigma[-n]^2)
    Q <- mu[-n] * epsilon^2 / (epsilon^2 + sigma[-n]^2)
    R2 <- epsilon^2 * sigma[-n]^2 / (epsilon^2 + sigma[-n]^2)
    
    for (i in 2:n) {
      q_prev <- Q[i - 1]
      p_prev <- P[i - 1]
      r2_prev <- R2[i - 1]
      
      tmp <- rbind(
        c(z[i]^2, -2 * z[i], 1) * aux_e[1],
        c(
          q_prev^2 + r2_prev,
          2 * (p_prev - 1) * q_prev,
          (p_prev - 1)^2
        ) * aux_e[2]
      )
      tmp[, 1] <- tmp[, 1] - 1
      
      trans_a <- rbind(
        c(1, 0, 0),
        c(q_prev, p_prev, 0),
        c(q_prev^2 + r2_prev, 2 * p_prev * q_prev, p_prev^2)
      )
      A[i, , ] <- tmp + A[i - 1, , ] %*% trans_a
    }
    
    # Log-likelihood and score
    res_loglik <- res_loglik + K[n]
    grad <- as.numeric(A[n, , ] %*% c(1, mu[n], mu[n]^2 + sigma[n]^2))
    res_grad <- res_grad + grad
    
    if (!hessian && !post_x) {
      next
    }
    
    # Backward pass
    L[n] <- -dnorm(0, 0, 1e5, log = TRUE)
    nu[n] <- 0
    tau[n] <- 1e5
    B[n, , ] <- matrix(0, nrow = 2, ncol = 3)
    
    for (i in n:2) {
      var_b <- eta^2 + tau[i]^2
      L[i - 1] <- L[i] + dnorm(z[i], nu[i], sqrt(var_b), log = TRUE)
      nu[i - 1] <- (nu[i] * eta^2 + z[i] * tau[i]^2) / var_b
      omega2 <- eta^2 * tau[i]^2 / var_b
      tau[i - 1] <- sqrt(epsilon^2 + omega2)
      
      p_tilde <- omega2 / (epsilon^2 + omega2)
      q_tilde <- nu[i - 1] * epsilon^2 / (epsilon^2 + omega2)
      r2_tilde <- p_tilde * epsilon^2
      
      tmp <- rbind(
        c(
          (q_tilde - z[i])^2 + r2_tilde,
          2 * p_tilde * (q_tilde - z[i]),
          p_tilde^2
        ) * aux_e[1],
        c(
          q_tilde^2 + r2_tilde,
          2 * (p_tilde - 1) * q_tilde,
          (p_tilde - 1)^2
        ) * aux_e[2]
      )
      tmp[, 1] <- tmp[, 1] - 1
      
      trans_b <- rbind(
        c(1, 0, 0),
        c(q_tilde, p_tilde, 0),
        c(q_tilde^2 + r2_tilde, 2 * p_tilde * q_tilde, p_tilde^2)
      )
      B[i - 1, , ] <- tmp + B[i, , ] %*% trans_b
    }
    
    # Posterior state means and variances
    M <- (nu * sigma^2 + mu * tau^2) / (sigma^2 + tau^2)
    S2 <- sigma^2 * tau^2 / (sigma^2 + tau^2)
    if (post_x) {
      x$M[[j]] <- M
      x$S2[[j]] <- S2
    }
    
    if (!hessian) {
      next
    }
    
    # (1, 1) and (2, 1) entries of the Hessian
    for (i in seq_len(n)) {
      aux_abg <- A[i, , ] + B[i, , ]
      aux_abg[, 1] <- aux_abg[, 1] - grad
      
      tmp <- c(z[i]^2, -2 * z[i], 1) * aux_e[1]
      tmp[1] <- tmp[1] - 1
      
      mom_i <- rbind(
        1,
        M[i],
        M[i]^2 + S2[i],
        M[i]^3 + 3 * M[i] * S2[i],
        M[i]^4 + 6 * M[i]^2 * S2[i] + 3 * S2[i]^2
      )
      
      mat_c <- cbind(
        c(aux_abg[1, ], 0, 0),
        c(0, aux_abg[1, ], 0),
        c(0, 0, aux_abg[1, ])
      )
      C <- mat_c %*% tmp - 2 * aux_e[1] * c(z[i]^2, -2 * z[i], 1, 0, 0)
      hessian_11 <- hessian_11 + sum(t(C) %*% mom_i)
      
      mat_d <- cbind(
        c(aux_abg[2, ], 0, 0),
        c(0, aux_abg[2, ], 0),
        c(0, 0, aux_abg[2, ])
      )
      D <- mat_d %*% tmp
      hessian_21 <- hessian_21 + sum(t(D) %*% mom_i)
    }
    
    # (2, 2) entry of the Hessian: part 1 (i = 1)
    aux_abg <- (A[1, , ] + B[1, , ])[2, ]
    aux_abg[1] <- aux_abg[1] - grad[2]
    tmp <- c(alpha^2, -2 * alpha, 1) * aux_e[2]
    tmp[1] <- tmp[1] - 1
    
    mat_e1 <- cbind(
      c(aux_abg, 0, 0),
      c(0, aux_abg, 0),
      c(0, 0, aux_abg)
    )
    E1 <- mat_e1 %*% tmp - 2 * aux_e[2] * c(alpha^2, -2 * alpha, 1, 0, 0)
    mom_1 <- rbind(
      1,
      M[1],
      M[1]^2 + S2[1],
      M[1]^3 + 3 * M[1] * S2[1],
      M[1]^4 + 6 * M[1]^2 * S2[1] + 3 * S2[1]^2
    )
    hessian_22 <- hessian_22 + sum(t(E1) %*% mom_1)
    
    # (2, 2) entry of the Hessian: part 2 (i = 2, ..., n)
    omega2 <- eta^2 * tau[-1]^2 / (eta^2 + tau[-1]^2)
    denom <- omega2 + epsilon^2 + sigma[-n]^2
    N <- (nu[-n] * (epsilon^2 + sigma[-n]^2) + mu[-n] * omega2) / denom
    T2 <- omega2 * (epsilon^2 + sigma[-n]^2) / denom
    
    moments <- rbind(
      c(N),
      c(N^2 + T2),
      c(N^3 + 3 * N * T2),
      c(N^4 + 6 * N^2 * T2 + 3 * T2^2)
    )
    
    # Note: 3rd dimension of A and B is 0-indexed in the paper (+1 here)
    e00 <- -A[-n, 2, 1] - B[-1, 2, 1] + 1 + grad[2]
    e00p3e <- (e00 + 3) * aux_e[2]
    
    # Constant x0y0
    hessian_22 <- hessian_22 + sum(e00)
    # Terms x and y
    hessian_22 <- hessian_22 + sum(-A[-n, 2, 2] * (P * N + Q))
    hessian_22 <- hessian_22 + sum(-B[-1, 2, 2] * N)
    # Terms x2, y2, and xy
    hessian_22 <- hessian_22 + sum(
      -(A[-n, 2, 3] + e00p3e) * (P^2 * moments[2, ] + 2 * P * Q * N + Q^2 + R2)
    )
    hessian_22 <- hessian_22 + sum(-(B[-1, 2, 3] + e00p3e) * moments[2, ])
    hessian_22 <- hessian_22 + sum(2 * e00p3e * (P * moments[2, ] + Q * N))
    # Terms x3 and y3
    hessian_22 <- hessian_22 + sum(
      A[-n, 2, 2] * (
        P^3 * moments[3, ] +
          3 * P^2 * Q * moments[2, ] +
          3 * P * (Q^2 + R2) * N +
          Q^3 +
          3 * Q * R2
      )
    ) * aux_e[2]
    hessian_22 <- hessian_22 + sum(B[-1, 2, 2] * moments[3, ]) * aux_e[2]
    # Terms x2y and xy2
    hessian_22 <- hessian_22 + sum(
      (-2 * A[-n, 2, 2] + B[-1, 2, 2]) * (
        P^2 * moments[3, ] + 2 * P * Q * moments[2, ] + (Q^2 + R2) * N
      )
    ) * aux_e[2]
    hessian_22 <- hessian_22 + sum(
      (-2 * B[-1, 2, 2] + A[-n, 2, 2]) * (
        P * moments[3, ] + Q * moments[2, ]
      )
    ) * aux_e[2]
    # Terms x4 and y4
    hessian_22 <- hessian_22 + sum(
      (A[-n, 2, 3] + aux_e[2]) * (
        P^4 * moments[4, ] +
          4 * P^3 * Q * moments[3, ] +
          6 * P^2 * (Q^2 + R2) * moments[2, ] +
          (4 * P * Q^3 + 12 * P * Q * R2) * N +
          Q^4 +
          6 * R2 * Q^2 +
          3 * R2^2
      )
    ) * aux_e[2]
    hessian_22 <- hessian_22 + sum((B[-1, 2, 3] + aux_e[2]) * moments[4, ]) * aux_e[2]
    # Terms x3y, xy3, and x2y2
    hessian_22 <- hessian_22 - sum(
      (A[-n, 2, 3] + 2 * aux_e[2]) * (
        P^3 * moments[4, ] +
          3 * P^2 * Q * moments[3, ] +
          3 * P * (Q^2 + R2) * moments[2, ] +
          (Q^3 + 3 * Q * R2) * N
      )
    ) * (2 * aux_e[2])
    hessian_22 <- hessian_22 - sum(
      (B[-1, 2, 3] + 2 * aux_e[2]) * (P * moments[4, ] + Q * moments[3, ])
    ) * (2 * aux_e[2])
    hessian_22 <- hessian_22 + sum(
      (A[-n, 2, 3] + B[-1, 2, 3] + 6 * aux_e[2]) * (
        P^2 * moments[4, ] + 2 * P * Q * moments[3, ] + (Q^2 + R2) * moments[2, ]
      )
    ) * aux_e[2]
  }
  
  param_names <- c("log_eta", "log_epsilon")
  names(res_grad) <- param_names
  
  res <- list(loglik = res_loglik, score = res_grad)
  if (hessian) {
    res$hessian <- matrix(
      c(hessian_11, hessian_21, hessian_21, hessian_22),
      nrow = 2,
      dimnames = list(param_names, param_names)
    )
  }
  if (post_x) {
    res$post_x <- x
  }
  res
}


