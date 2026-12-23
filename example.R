# PARAFAC-l0 on the Sentinel-5P data of the Abruzzo region (Data.Rdata).
# Run the script from the folder that contains the code. It takes a few minutes.

source("TwoStepCHull.R")

load("Data.Rdata")   # Xa: 16 sites x (7 variables x 16 occasions), centered and scaled;
                     # sites, vars, days: labels of the three modes

# Two-step CHull procedure with S = 1, ..., 6 components.
# exact = FALSE: updates by L0Learn.fit; exact = TRUE: exact updates.
# threeway = TRUE: convex hull computed as in the package ThreeWay.
res <- two_step_chull(Xa, n = 16, m = 7, p = 16, Smin = 1, Smax = 6,
                      exact = FALSE, threeway = TRUE)
cols <- c("n0.A", "n0.B", "n0.C", "Fit", "S", "nfp", "st")

cat("\nStep 1: selected solution for every S\n")
print(round(res$step1[, 1:6], 2))
cat("\nStep 2, threeway = TRUE. Selected S:", res$S, "\n")
print(round(res$step2$out_st[, cols], 2))

# Step 2 when also the last interior solution is compared with its neighbors
alt <- DimSelectorPenalty(res$step1, threeway = FALSE)
cat("\nStep 2, threeway = FALSE. Selected S:", alt$st_max["S"], "\n")
print(round(alt$out_st[, cols], 2))

# Component matrices of the solution with S = 4, with unit-norm columns
sol <- res$solution
A <- unitNorm(sol$A)$Ms; rownames(A) <- sites
B <- unitNorm(sol$B)$Ms; rownames(B) <- vars
C <- unitNorm(sol$C)$Ms; rownames(C) <- days
cat("\nMatrix B for S =", res$S, "\n")
print(round(B, 3))
