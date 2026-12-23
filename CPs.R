# CPs: PARAFAC, PARAFAC-l1 and PARAFAC-l0 (two versions) on a generated data set, with the true
# number of components. For the penalized methods, the reported solution is the one selected by
# the CHull procedure (Step 1) among those of the sequence computed by cp_lam_path.
# PARAFAC-l1 is applied only if the function CPL1 is available (see CPL1.R).

source("CPL0LAM.R")
source("CPL0EX.R")
source("CPL1.R")
source("TwoStepCHull.R")
source("orthNorm.R")
require(ThreeWay)

CPs <- function(gencp, grow){
  I <- gencp$I; J <- gencp$J; K <- gencp$K; S <- grow$S
  Xa <- gencp$Xa
  nrep <- 20      # random starts of PARAFAC
  nlambda <- 50   # length of the sequence

  ### PARAFAC
  set.seed(grow$seed)
  invisible(capture.output(ALS <- lapply(1:nrep, function(x) {
    Astart <- orthNorm(I, S); Bstart <- orthNorm(J, S); Cstart <- orthNorm(K, S)
    CPfunc(X = Xa, n = I, m = J, p = K, ort1 = 1, ort2 = 1, ort3 = 1, r = S, start = 2,
           A = Astart, B = Bstart, C = Cstart, conv = 1e-6, maxit = 500)
  })))
  best <- ALS[[which.max(sapply(ALS, function(x) x$fp))]]
  best$Vabc <- rbind(colSums(best$A^2), colSums(best$B^2), colSums(best$C^2))
  best$pathTime <- sum(sapply(ALS, function(x) x$cputime))   # total time of the random starts

  ### penalized methods: sequence of solutions and selection
  penalized <- function(L0, exact) {
    tt <- system.time(clp <- cp_lam_path(X = Xa, n = I, m = J, p = K, r = S, L0 = L0, exact = exact,
                                         K = nlambda, t_init = 1, t_decay = 0.9,
                                         backtrack_factor = 0.9, max_backtrack = 500, maxit = 500))
    sol <- pick_on_path(clp)
    sol$pathTime <- as.numeric(tt[1])
    sol
  }
  out <- list(ALS = best, L0 = penalized(TRUE, FALSE), L0X = penalized(TRUE, TRUE))
  if (exists("CPL1", mode = "function")) out$L1 <- penalized(FALSE, FALSE)
  out
}
