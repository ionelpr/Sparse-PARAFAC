# cp_lam_path: solutions of PARAFAC-l0 (or PARAFAC-l1) for a decreasing sequence of values of
# the tuning parameters, computed with warm starts.
#
# 1. The starting solution is a PARAFAC solution, unless A0, B0 and C0 are given.
# 2. t (lambda_e in the text) is decreased by the factor backtrack_factor until a feasible
#    solution is found, i.e., one where no column of A, B or C has all zeros.
# 3. Starting from this solution, K solutions are computed for t decreasing by the constant
#    factor t_decay. Values leading to unfeasible solutions are skipped.
# 4. The solution with lamA = lamB = lamC = 0 is added at the end: K + 1 solutions in total.
#
# Input
#   X:              data matricized along the first mode (n x mp)
#   n, m, p, r:     numbers of units, variables, occasions and components
#   L0:             TRUE for PARAFAC-l0, FALSE for PARAFAC-l1 (see CPL1.R)
#   exact:          only for L0 = TRUE. TRUE: exact updates (CPL0EX); FALSE: L0Learn.fit (CPL0LAM)
#   K:              length of the sequence (L in the text)
#   t_init:         first value of t
#   t_decay, backtrack_factor: decrease factors (alpha in the text)
#   sA, sB, sC:     weights of the penalties: lamA = t*sA, lamB = t*sB, lamC = t*sC.
#                   Defaults: mp, np, nm for PARAFAC-l0 and their square roots for PARAFAC-l1
#   conv, maxit:    convergence criterion and maximum number of iterations
#   start:          0: PARAFAC solution; 1: random orthonormal matrices
#   A0, B0, C0:     optional starting matrices
#   max_backtrack:  maximum number of attempts in step 2
#
# Output
#   solutions:      list of the solutions
#   CPRF:           table of the solutions, i.e., the input of DimSelectorPenalty
#   lamMat, t_grid, scales, decay, status

source("unitNorm.R")
require(ThreeWay)

cp_lam_path <- function(X, n, m, p, r,
                        L0 = TRUE, exact = TRUE,
                        K = 50, t_decay = 0.9, t_init = 1,
                        sA = if (L0) m*p else sqrt(m*p),
                        sB = if (L0) n*p else sqrt(n*p),
                        sC = if (L0) n*m else sqrt(n*m),
                        conv = 1e-6, maxit = 500, start = 0,
                        A0 = NULL, B0 = NULL, C0 = NULL,
                        backtrack_factor = 0.9, max_backtrack = 500,
                        verbose = FALSE) {

  # solution for given tuning parameters, starting from A, B and C
  fit_one <- function(lamA, lamB, lamC, A, B, C) {
    try({
      if (L0) {
        solver <- if (exact) CPL0EX else CPL0LAM
        solver(X = X, n = n, m = m, p = p, r = r, lamA = lamA, lamB = lamB, lamC = lamC,
               conv = conv, maxit = maxit, start = 2, A = A, B = B, C = C)
      } else {
        CPL1(X = X, n = n, m = m, p = p, r = r, lamA = lamA, lamB = lamB, lamC = lamC,
             maxit = maxit, conv = conv, start = 2, A = A, B = B, C = C)
      }
    }, silent = TRUE)
  }
  # feasible: computed without errors and without null columns
  feasible <- function(s) {
    !inherits(s, "try-error") &&
      all(is.finite(s$A)) && all(is.finite(s$B)) && all(is.finite(s$C)) &&
      all(colSums(s$A^2) > 1e-14) && all(colSums(s$B^2) > 1e-14) && all(colSums(s$C^2) > 1e-14)
  }
  if (!L0 && !exists("CPL1", mode = "function")) stop("CPL1 is not available: see CPL1.R")

  # 1) starting solution
  if (is.null(A0) || is.null(B0) || is.null(C0)) {
    if (start == 0) {
      invisible(capture.output(
        init <- CPfunc(X = X, n = n, m = m, p = p, r = r, conv = 1e-8, maxit = 500, start = 0,
                       ort1 = 1, ort2 = 1, ort3 = 1)))
      A <- init$A; B <- init$B; C <- init$C
    } else {
      rnd <- function(k) {
        if (k >= r) orth(matrix(runif(k*r), nrow = k) - 0.5)
        else orth(matrix(runif(r*r), nrow = r) - 0.5)[1:k, , drop = FALSE]
      }
      A <- rnd(n); B <- rnd(m); C <- rnd(p)
    }
  } else {
    A <- A0; B <- B0; C <- C0
  }

  # 2) first feasible solution
  t <- t_init
  bt <- 0
  repeat {
    res <- fit_one(0.99*t*sA, 0.99*t*sB, 0.99*t*sC, A, B, C)
    if (feasible(res)) break
    bt <- bt + 1
    if (bt > max_backtrack) stop("No feasible solution found: use a smaller t_init.")
    t <- t * backtrack_factor
  }
  A <- unitNorm(res$A)$Ms; B <- unitNorm(res$B)$Ms; C <- unitNorm(res$C)$Ms
  if (verbose) cat(sprintf("First feasible solution: t = %.4g (%d attempts)\n", t, bt + 1))
  t <- t * backtrack_factor               # the sequence starts one step below

  # 3) decreasing sequence, and 4) solution without penalties
  t_grid <- t * t_decay^(0:((K + 500) - 1))
  solutions <- vector("list", K + 1)
  status <- integer(K)
  k <- 1                                  # solutions found
  j <- 1                                  # position in t_grid
  while (k <= (K + 1)) {
    tk <- if (k == (K + 1)) 0 else t_grid[j]
    lamA <- 0.99*tk*sA; lamB <- 0.99*tk*sB; lamC <- 0.99*tk*sC

    fit <- fit_one(lamA, lamB, lamC, A, B, C)      # warm start
    if (!feasible(fit)) {
      if (k == (K + 1) || j == length(t_grid)) break
      j <- j + 1
      next
    }
    A <- unitNorm(fit$A)$Ms; B <- unitNorm(fit$B)$Ms; C <- unitNorm(fit$C)$Ms

    solutions[[k]] <- list(
      t = tk, lambda = c(lamA = lamA, lamB = lamB, lamC = lamC),
      A = fit$A, B = fit$B, C = fit$C,
      n0A = sum(fit$A == 0), n0B = sum(fit$B == 0), n0C = sum(fit$C == 0),
      nfp = sum(fit$A != 0) + sum(fit$B != 0) + sum(fit$C != 0) - 2*r,
      fp = fit$fp, cputime = fit$cputime[1],
      lamA = fit$lamA, lamB = fit$lamB, lamC = fit$lamC, tripcos = fit$tripcos,
      iter = if (is.null(fit$iter)) NA else fit$iter)
    if (verbose) cat(sprintf("[%02d] t = %.4g  zeros = %d, %d, %d  fit = %.2f\n", k, tk,
                             solutions[[k]]$n0A, solutions[[k]]$n0B, solutions[[k]]$n0C, fit$fp))
    j <- j + 1
    status[k] <- 1
    k <- k + 1
  }

  solutions <- Filter(Negate(is.null), solutions)
  tab <- do.call(rbind, lapply(solutions, function(x) c(x$n0A, x$n0B, x$n0C, x$fp, r, x$nfp, x$lambda)))
  colnames(tab) <- c("n0.A", "n0.B", "n0.C", "Fit", "S", "nfp", "lamA", "lamB", "lamC")

  list(solutions = solutions, status = status, t_grid = t_grid,
       scales = c(sA = sA, sB = sB, sC = sC), decay = t_decay,
       lamMat = do.call(rbind, lapply(solutions, function(x) x$lambda)), CPRF = tab)
}
