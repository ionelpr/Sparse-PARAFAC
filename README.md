# Sparse-PARAFAC

R code for PARAFAC with l0 penalties on the three component matrices (PARAFAC-l0).

## Requirements

R packages `ThreeWay`, `MASS` and `L0Learn`; `doParallel` for the simulation study.
Tested with R 4.3.3, ThreeWay 1.1.3, L0Learn 2.1.0.

## Quick start

Download the repository, set its folder as the working directory and run `example.R`.
For your own data, matricized along the first mode (`n x mp`):

```r
source("TwoStepCHull.R")
clp <- cp_lam_path(X, n, m, p, r = 3, exact = TRUE)   # solutions with 3 components
sol <- pick_on_path(clp)                              # solution selected by CHull
res <- two_step_chull(X, n, m, p, Smin = 1, Smax = 6) # joint selection of S and of the penalties
```

## Files

| File | Content |
|---|---|
| `CPL0EX.R` | PARAFAC-l0 with exact updates (all the subsets of components are compared, row by row) |
| `CPL0LAM.R` | PARAFAC-l0 with updates by `L0Learn.fit` |
| `CpLamPath.R` | Solutions for a decreasing sequence of the tuning parameters, with warm starts |
| `DimSelectorPenalty.R` | CHull selection, with two ways of computing the convex hull (argument `threeway`) |
| `TwoStepCHull.R` | Modified two-step CHull procedure |
| `example.R`, `Data.Rdata` | Application to air pollution data (16 sites, 7 variables, 16 occasions) |
| `thesims2.R` | Simulation study: design and parallel computation |
| `GenCP.R`, `gold.R`, `CPs.R`, `Eval.R` | Data generation, methods and performance measures |
| `CPL1.R` | Notes on the PARAFAC-l1 routines, which are not distributed here |
| `genW.R`, `randMat.R`, `orthNorm.R`, `unitNorm.R`, `Phi.R`, `ssq.R` | Auxiliary functions |

## Changes, December 2026

- Added the exact updates, the function computing the sequence of solutions and the two-step procedure.
- `CPL0LAM`: the objective function used by the stopping rule is now the one minimized by `L0Learn.fit`.
- `DimSelectorPenalty`: new argument `threeway`. By default, also the last interior solution is
  compared with its neighbors; `threeway = TRUE` follows the function `DimSelector` of `ThreeWay`,
  as in the previous version.
- Simulation study: the reported solutions are those selected along the sequence; added the
  percentage of correctly estimated non-zeros and the exact version of PARAFAC-l0.
- `Data.Rdata`: replaced with the array analyzed in the application.
