# gold: one row of the simulation design. Generates the data set, applies the methods and
# computes the performance measures.
# Prefixes of the output: ALS_ (PARAFAC), L0_ (PARAFAC-l0, L0Learn.fit), L0X_ (PARAFAC-l0, exact
# updates) and, if CPL1 is available, L1_ (PARAFAC-l1).

source("GenCP.R")
source("CPs.R")
source("Eval.R")

gold <- function(grow){
  set.seed(grow$seed)
  gencp <- GenCP(grow)
  cps <- CPs(gencp = gencp, grow = grow)

  measures <- function(sol) {
    lam <- if (is.null(sol$lambda)) c(0, 0, 0) else as.numeric(sol$lambda)
    c(unlist(Eval(gencp = gencp, cpsModBest = sol)),
      fp = as.numeric(sol$fp), time = as.numeric(sol$pathTime),
      lamA = lam[1], lamB = lam[2], lamC = lam[3], tripcos = as.numeric(sol$tripcos),
      zA = sum(sol$A == 0), zB = sum(sol$B == 0), zC = sum(sol$C == 0))
  }
  res <- lapply(names(cps), function(nm) {
    v <- measures(cps[[nm]])
    names(v) <- paste0(nm, "_", names(v))
    v
  })
  c(unlist(grow), pA = gencp$pA, pB = gencp$pB, pC = gencp$pC, unlist(res))
}
