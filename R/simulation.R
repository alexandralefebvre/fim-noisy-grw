
# this file contains the functions simu that generates a simulated dataset

#' @param n Integer vector giving the length of each simulated sequence
#'   (default: `rep(100, 1)`, i.e., one sequence of length 100).
#' @param eta Positive numeric scalar; standard deviation of the Gaussian
#'   observation (emission) noise.
#' @param epsilon Positive numeric scalar; standard deviation of the initial
#'   and transition increments of the latent random walk.
#' @param alpha Numeric scalar; fixed mean of the initial latent state.
#' @param seed Optional integer seed passed to `set.seed()`.
#'
#' @return A list with four elements:
#' \describe{
#'   \item{x}{List of the same length as `n`, where each `j-th` element is a 
#'     numeric vector of length `n[j]` containing a simulated latent random 
#'     walk.}
#'   \item{z}{List of the same length as `n`, where each element is the
#'     corresponding observed sequence.}
#'   \item{star}{True parameter vector composed of `eta`, `epsilon`, and the
#'     fixed `alpha`.}
#'   \item{seed}{The random seed if provided as input, otherwise `NULL`.}
#' }
simu <- function(n = rep(100, 1), eta, epsilon, alpha, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  n_seq <- length(n)
  x <- vector("list", n_seq)
  z <- vector("list", n_seq)
  
  for (j in seq_len(n_seq)) {
    increments <- rnorm(n[j], mean = c(alpha, rep(0, n[j] - 1)), sd = epsilon)
    xj <- cumsum(increments)
    x[[j]] <- xj
    z[[j]] <- xj + rnorm(n[j], mean = 0, sd = eta)
  }
  
  list(
    x = x,
    z = z,
    star = c(eta = eta, epsilon = epsilon, alpha = alpha),
    seed = seed
  )
}


