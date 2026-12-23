# CPL0EX: PARAFAC-l0 for given values of the tuning parameters, with exact updates.
# Same arguments, objective function, stopping rule and output as CPL0LAM (see CPL0LAM.R);
# only the updates of A, B and C differ. L0Learn is not needed.

source("ssq.R")
source("Phi.R")
require(ThreeWay)

# exact_rows: exact solution of  min || Y - M Fm' ||^2 + pen ||M||_0
# The problem separates over the rows of M. For every row, all the 2^S subsets of components are
# compared: S must therefore be small (as is usual in PARAFAC).
#   Y:   I x JK matrix (matricized data)
#   Fm:  JK x S matrix (Khatri-Rao product of the other two component matrices)
#   pen: penalty for each non-zero element
exact_rows <- function(Y, Fm, pen) {
  S <- ncol(Fm)
  G <- crossprod(Fm)
  g <- Y %*% Fm
  base <- rowSums(Y^2)                    # objective with all the scores of the row equal to zero
  best_obj <- base
  best <- matrix(0, nrow(Y), S)
  for (m in 1:(2^S - 1)) {
    T <- which(bitwAnd(m, 2^(0:(S - 1))) > 0)
    beta <- t(solve(G[T, T, drop = FALSE], t(g[, T, drop = FALSE])))
    obj <- base - rowSums(beta * g[, T, drop = FALSE]) + pen * length(T)
    upd <- obj < best_obj - 1e-12
    if (any(upd)) {
      best_obj[upd] <- obj[upd]
      best[upd, ] <- 0
      best[upd, T] <- beta[upd, , drop = FALSE]
    }
  }
  best
}

CPL0EX <- function (X, n, m, p, r, lamA, lamB, lamC, conv, maxit, start, A = NULL, B = NULL, C = NULL) 
{
    cputime <- system.time({
        ssx <- ssq(X)
        if (start == 0) {
            A <- eigen(X %*% t(X))$vectors[, 1:r]
            Z <- permnew(X, n, m, p)
            B <- eigen(Z %*% t(Z))$vectors[, 1:r]
            Z <- permnew(Z, m, p, n)
            C <- eigen(Z %*% t(Z))$vectors[, 1:r]
        }
        if (start == 1) {
            A <- orth(matrix(runif(n * r), n, r) - 0.5)
            B <- orth(matrix(runif(m * r), m, r) - 0.5)
            C <- orth(matrix(runif(p * r), p, r) - 0.5)
        }
        H <- matrix(0, r, r * r)
        for (ii in 1:r) {
            H[ii, (ii - 1) * r + ii] <- 1
        }
        H1 <- permnew(H, r, r, r)
        H1 <- permnew(B %*% H1, m, r, r)
        H1 <- permnew(C %*% H1, p, r, m)
        f <- ssq(X - A %*% H1) + 2 * ssx * (lamA * sum(A != 0) + lamB * sum(B != 0) + lamC * sum(C != 
            0))
        fold <- f + 2 * conv * f
        iter <- 0
        while ((fold - f > conv * f | iter < 2) & f > conv^2 & iter < maxit) {
            fold <- f
            A <- exact_rows(X, t(H1), 2 * ssx * lamA)
            if (any(colSums(A == 0) == n)) {
                A <- matrix(NA, n, r)
                B <- matrix(NA, m, r)
                C <- matrix(NA, p, r)
                f <- NA
                break
            }
            Z <- permnew(X, n, m, p)
            H1 <- permnew(H, r, r, r)
            H1 <- permnew(C %*% H1, p, r, r)
            H1 <- permnew(A %*% H1, n, r, p)
            B <- exact_rows(Z, t(H1), 2 * ssx * lamB)
            if (any(colSums(B == 0) == m)) {
                A <- matrix(NA, n, r)
                B <- matrix(NA, m, r)
                C <- matrix(NA, p, r)
                f <- NA
                break
            }
            Z <- permnew(permnew(X, n, m, p), m, p, n)
            H1 <- permnew(H, r, r, r)
            H1 <- permnew(A %*% H1, n, r, r)
            H1 <- permnew(B %*% H1, m, r, n)
            C <- exact_rows(Z, t(H1), 2 * ssx * lamC)
            if (any(colSums(C == 0) == p)) {
                A <- matrix(NA, n, r)
                B <- matrix(NA, m, r)
                C <- matrix(NA, p, r)
                f <- NA
                break
            }
            H1 <- permnew(H, r, r, r)
            H1 <- permnew(B %*% H1, m, r, r)
            H1 <- permnew(C %*% H1, p, r, m)
            f <- ssq(X - A %*% H1) + 2 * ssx * (lamA * sum(A != 0) + lamB * sum(B != 0) + lamC * sum(C != 
                0))
            iter <- iter + 1
        }
    })
    tripcos = min(Phi(A, A) * Phi(B, B) * Phi(C, C))
    fp <- 100 - 100 * ssq(X - A %*% H1)/(ssq(X))
    return(list(A = A, B = B, C = C, f = f, fp = fp, cputime = cputime, lamA = lamA, lamB = lamB, lamC = lamC, 
        tripcos = tripcos, iter = iter))
}
