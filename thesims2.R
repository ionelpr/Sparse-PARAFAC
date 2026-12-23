# Simulation study: PARAFAC, PARAFAC-l0 and, if CPL1 is available (see CPL1.R), PARAFAC-l1.
# Run the script from the folder that contains the code. The complete design has 7200 data sets
# and is meant for a cluster; use M <- 1 for a smaller run.

if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}
dir.create("thesims_out", showWarnings = FALSE)
require(doParallel)
source("GenCP.R")    # IJKmat (data sizes) and SIMPmat (proportions of non-zero scores)

# Design variables
M    <- 1:10             # replicates
IJK  <- 1:nrow(IJKmat)   # data size
S    <- c(2, 3, 4)       # number of components
SIMP <- 1:nrow(SIMPmat)  # sparsity of A, B and C
snr  <- c(0.25, 0.5, 1)  # signal-to-noise ratio
Grid <- expand.grid(M = M, IJK = IJK, S = S, SIMP = SIMP, snr = snr)
Grid$seed <- 1:nrow(Grid)

## one row of the design
# source("gold.R"); out <- gold(Grid[31, ])

# Parallel computation, with incremental saving
N <- nrow(Grid)
cores <- max(1, detectCores() - 2)
cl <- makeCluster(cores)
registerDoParallel(cl)
invisible(clusterCall(cl, function(d) { setwd(d); source("gold.R"); NULL }, getwd()))

models_out <- list()
for (s in seq(1, N, by = cores)) {
  rows <- s:min(N, s + cores - 1)
  models_out[rows] <- foreach(j = rows, .noexport = c("models_out"),
                              .packages = c("ThreeWay", "MASS", "L0Learn")) %dopar% {
    suppressWarnings(gold(Grid[j, ]))
  }
  save(models_out, file = "thesims_out/out.RData")
}
stopCluster(cl)

models_mat <- do.call(rbind, models_out)
save(models_mat, file = "thesims_out/out_mat.RData")
