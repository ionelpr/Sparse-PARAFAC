# Modified two-step CHull procedure for PARAFAC-l0 (or PARAFAC-l1).

source("DimSelectorPenalty.R")
source("CpLamPath.R")
source("CPL0LAM.R")   # updates by L0Learn.fit
source("CPL0EX.R")    # exact updates

# pick_on_path (Step 1): solution selected by the CHull procedure among those of a sequence.
#   clp: output of cp_lam_path; threeway: see DimSelectorPenalty.R
pick_on_path <- function(clp, threeway = FALSE) {
  sel <- DimSelectorPenalty(clp$CPRF, threeway = threeway)
  target <- as.numeric(sel$st_max[c("lamA", "lamB", "lamC")])
  idx <- which(sapply(clp$solutions, function(s) all(as.numeric(s$lambda) == target)))
  sol <- clp$solutions[[idx[1]]]
  sol$Vabc <- rbind(colSums(sol$A^2), colSums(sol$B^2), colSums(sol$C^2))
  sol$nhull <- nrow(sel$out_st)                     # number of solutions on the convex hull
  sol$NRDimSel <- as.numeric(nrow(sel$out_st) < 3)  # 1 if the scree test cannot be used
  sol
}

# two_step_chull: joint selection of the number of components and of the tuning parameters.
#   X, n, m, p:  data matricized along the first mode and its sizes
#   Smin, Smax:  smallest and largest number of components
#   threeway:    how the convex hull is computed, see DimSelectorPenalty.R
#   ...:         other arguments of cp_lam_path (e.g., L0, exact, K, t_decay)
# Output: S, selected number of components; solution, selected solution;
#         step1, solutions selected in Step 1; step2, output of DimSelectorPenalty in Step 2;
#         paths, output of cp_lam_path for every number of components.
two_step_chull <- function(X, n, m, p, Smin = 1, Smax = 6, threeway = FALSE, ...) {
  Svals <- Smin:Smax
  paths <- lapply(Svals, function(S) cp_lam_path(X = X, n = n, m = m, p = p, r = S, ...))
  sols  <- lapply(paths, pick_on_path, threeway = threeway)
  tab <- t(sapply(seq_along(sols), function(k) {
    s <- sols[[k]]
    c(n0.A = s$n0A, n0.B = s$n0B, n0.C = s$n0C, Fit = s$fp, S = Svals[k], nfp = s$nfp, s$lambda)
  }))
  step2 <- DimSelectorPenalty(tab, threeway = threeway)
  S <- as.integer(step2$st_max["S"])
  list(S = S, solution = sols[[match(S, Svals)]], step1 = tab, step2 = step2, paths = paths)
}
