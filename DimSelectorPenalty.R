# DimSelectorPenalty: CHull selection (Step 1 and Step 2 of the modified two-step procedure).
#
# out: matrix with one row per solution and columns
#      n0.A, n0.B, n0.C (numbers of zeros), Fit (%), S, nfp (number of free parameters),
#      lamA, lamB, lamC, as returned by cp_lam_path in $CPRF.
# Output: out_st, the solutions on the upper boundary of the convex hull with their st values;
#         st_max, the selected solution.
#
# threeway: how the solutions below the convex hull are discarded.
#   FALSE (default): all the interior solutions are compared with their neighbors, until no
#                    further solution can be excluded. Used in the simulation study.
#   TRUE:            as in the function DimSelector of the package ThreeWay, where the last
#                    interior solution is not compared with its neighbors, so that a solution
#                    below the convex hull may be kept. Used in the application (example.R).

require(ThreeWay)   # LineCon

DimSelectorPenalty <- function(out, threeway = FALSE, verbose = FALSE)
{
  tmp1 = nrow(out)
  fpi = sort(unique(out[, 6]))  # distinct numbers of free parameters, increasing

  # for each number of free parameters, keep the solution with the largest fit
  tmp3 = length(fpi)
  out_best = matrix(0, tmp3, ncol(out))
  for (i in 1:tmp3) {
    for (j in 1:tmp1) {
      if (fpi[i] == out[j, 6]) {
        if (out_best[i, 4] < out[j, 4]) {
          out_best[i, ] = out[j, ]
        }
      }
    }
  }

  # drop solutions whose fit is not larger than that of a less complex solution
  out_best_best = out_best[1, , drop = FALSE]
  if (tmp3 >= 2) {
    for (i in 2:tmp3) {
      if (max(out_best_best[, 4]) < out_best[i, 4]) {
        out_best_best = rbind(out_best_best, out_best[i, ])
      }
    }
  }
  tmp4 = nrow(out_best_best)

  # drop solutions below the line joining their neighbours
  i = 2
  while (tmp4 > 2 && i <= (tmp4 - 1 - threeway)) {
    f1 = out_best_best[(i - 1), 4]; f2 = out_best_best[i, 4]; f3 = out_best_best[(i + 1), 4]
    fp1 = out_best_best[(i - 1), 6]; fp2 = out_best_best[i, 6]; fp3 = out_best_best[(i + 1), 6]
    if (LineCon(f1, f2, f3, fp1, fp2, fp3) == 0) {
      out_best_best = out_best_best[-i, , drop = FALSE]
      tmp4 = nrow(out_best_best)
      i = 1
    }
    i = i + 1
  }
  tmp4 = nrow(out_best_best)

  if (tmp4 >= 3) {
    st = cbind(vector(mode = "numeric", length = tmp4))
    for (i in 2:(tmp4 - 1)) {
      fi = out_best_best[i, 4]; fi_p = out_best_best[(i - 1), 4]; fi_n = out_best_best[(i + 1), 4]
      fpi = out_best_best[i, 6]; fpi_p = out_best_best[(i - 1), 6]; fpi_n = out_best_best[(i + 1), 6]
      if (st[i - 1] < Inf) {
        st[i] = ((fi - fi_p)/(fpi - fpi_p))/((fi_n - fi)/(fpi_n - fpi))
      } else {
        st[i] = Inf
      }
    }
  }
  if (tmp4 == 1) {
    st = 0
  }
  if (tmp4 == 2) {
    st = c(out_best_best[1, 4]/out_best_best[1, 6], out_best_best[2, 4]/out_best_best[2, 6])
  }
  out_st = cbind(out_best_best, st)
  colnames(out_st) <- c(colnames(out), "st")
  if (verbose) print(out_st)
  st_max = out_st[which.max(out_st[, ncol(out_st)]), ]
  return(list(out_st = out_st, st_max = st_max))
}
