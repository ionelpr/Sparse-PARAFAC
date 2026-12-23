# CPL1: PARAFAC-l1 for given values of the tuning parameters.
#
# The PARAFAC-l1 routines are not distributed here. They are based on the implementation
# available in the supplementary material associated with Madrid-Padilla & Scott, 2017 (JCGS)
# https://amstat.tandfonline.com/doi/suppl/10.1080/10618600.2016.1255638?scroll=top
#
# Used routines:
#   L1_update_unconstrained, soft_tresholding, inits, product, PTD_L1L1L1 (S = 1 component),
#   multiple_factors (S > 1 components, calling PTD_L1L1L1)
#
# To run PARAFAC-l1 with cp_lam_path (L0 = FALSE), a function
#   CPL1(X, n, m, p, r, lamA, lamB, lamC, maxit, conv, start, A, B, C)
# has to be defined, returning at least A, B, C, lamA, lamB, lamC, fp, cputime, tripcos and iter.
#
# With respect to the original routines, in our simulations:
#   - every component is updated starting from its current value, instead of a random vector,
#     and the updates of a component are iterated until convergence;
#   - the algorithm stops when the relative decrease of the objective function is below conv;
#   - the fit is 100 (1 - ||X - Xhat||^2 / ||X||^2), as for the other methods.
