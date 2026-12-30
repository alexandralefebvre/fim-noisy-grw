#' Initialize parameters for the Newton-Raphson algorithm
#'
#' Evaluates `nrep` random starting points drawn uniformly on `(0.01, 1.5)` for
#' `(eta, epsilon)` and returns the log-transformed point with the highest
#' log-likelihood.
#'
#' @param nrep Positive integer giving the number of random starting points to
#'   evaluate (keep sufficiently large; default: `30`).
#' @param data List of observed sequences in the same format as element `z`
#'   returned by `simu()`.
#' @param alpha Numeric scalar; fixed mean of the initial latent state.
#' @param verbose Logical scalar; if `TRUE`, prints the current replicate index
#'   at each evaluation (default: `FALSE`).
#'
#' @return Numeric vector of length 2 giving the starting parameter
#'   `c(log(eta), log(epsilon))` with the highest log-likelihood.
init_nr <- function(nrep = 30, data, alpha, verbose = FALSE) {
  init <- matrix(NA_real_, nrow = nrep, ncol = 2)
  loglik <- rep(NA_real_, nrep)
  
  for (rep in seq_len(nrep)) {
    init[rep, ] <- log(runif(2, 0.01, 1.5))
    if (verbose) {
      cat("rep =", rep, "\n")
    }
    loglik[rep] <- grw_der(
      init[rep, ],
      data,
      alpha,
      hessian = FALSE,
      post_x = FALSE
    )$loglik
  }
  
  init[which.max(loglik), ]
}


#' Maximize the log-likelihood with the Newton-Raphson algorithm
#'
#' @param param Numeric vector of length 2 giving the starting values
#'   `c(log(eta), log(epsilon))`, in the same format as for `grw_der()`.
#' @param data List of observed sequences in the same format as for `grw_der()`.
#' @param alpha Numeric scalar; fixed mean of the initial latent state.
#' @param niter Positive integer giving the maximal number of iterations
#'   (default: `20`).
#' @param tol Positive numeric scalar; stops when `max(abs(new - param))` drops
#'   below `tol` (default: `1e-6`).
#' @param tol_score Positive numeric scalar; tolerance on the score magnitude at
#'   convergence (default: `1e-10`).
#' @param verbose Logical scalar; if `TRUE`, prints iteration diagnostics
#'   (parameters, log-likelihood, step size, and score) at each iteration
#'   (default: `FALSE`).
#'
#' @return A list containing:
#' \describe{
#'   \item{param}{Numeric vector of length 2 giving the estimated parameters
#'     `c(log(eta), log(epsilon))`.}
#'   \item{score}{Numeric vector of length 2 giving the score at `param`.}
#'   \item{hessian}{2x2 numeric Hessian matrix at `param`.}
#' }
optim_nr <- function(
    param,
    data,
    alpha,
    niter = 20,
    tol = 1e-6,
    tol_score = 1e-10,
    verbose = FALSE
) {
  for (iter in seq_len(niter)) {
    res <- grw_der(param, data, alpha, hessian = TRUE, post_x = FALSE)
    step <- as.numeric(solve(res$hessian, res$score))
    new <- param - step
    diff_param <- max(abs(step))
    max_score <- max(abs(res$score))
    
    if (verbose) {
      cat(
        "param =", param,
        "loglik =", res$loglik,
        "tol =", diff_param,
        "max_score =", max_score,
        "\n"
      )
    }
    
    if (is.nan(res$loglik)) {
      stop("Convergence issue. Try more initial values for init_nr()?")
    }
    
    # Check convergence
    if (diff_param < tol) {
      if (max_score > tol_score) {
        warning("Non-zero score. Try more initial values for init_nr()?")
      }
      break
    }
    
    param <- new
    if (iter == niter) {
      warning(
        "Maximal number of iterations reached. ",
        "Try more initial values for init_nr()?"
      )
    }
  }
  
  names(param) <- c("log_eta", "log_epsilon")
  list(param = param, score = res$score, hessian = res$hessian)
}

