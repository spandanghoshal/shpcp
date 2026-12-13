// shpcp: Change-Point Detection with the Shortest Hamiltonian Path
// Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
// All rights reserved. Use is subject to the academic use licence in the file LICENSE;
// copying, redistribution or modification requires the authors' written permission.

// ---------------------------------------------------------------------------
// dist.cpp  --  distances that are slow in R.
//
// dist_psi_cpp : D(x, y) = (1/d) sum_q psi(|x_q - y_q|), the inner part of the
//                generalized dissimilarity omega((1/d) sum_q psi(|x_q - y_q|)) of the
//                paper (Sarkar and Ghosh). type 1: psi(u) = 1 - exp(-u);
//                type 2: psi(u) = u; type 3: psi(u) = u^2.
// madd_cpp     : MADD(i, j) = (1/(n-2)) sum_{k != i, j} |D(i, k) - D(j, k)|,
//                the mean absolute difference of distances, from any distance matrix D.
// ---------------------------------------------------------------------------
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

//' @noRd
// [[Rcpp::export]]
NumericMatrix dist_psi_cpp(NumericMatrix X, int type) {
  int n = X.nrow(), d = X.ncol();
  NumericMatrix D(n, n);
  for (int i = 0; i < n - 1; i++) {
    for (int j = i + 1; j < n; j++) {
      double s = 0.0;
      for (int q = 0; q < d; q++) {
        double u = std::fabs(X(i, q) - X(j, q));
        if (type == 1) s += 1.0 - std::exp(-u);
        else if (type == 2) s += u;
        else s += u * u;
      }
      s /= d;
      D(i, j) = s; D(j, i) = s;
    }
  }
  return D;
}

//' @noRd
// [[Rcpp::export]]
NumericMatrix madd_cpp(NumericMatrix D) {
  int n = D.nrow();
  NumericMatrix M(n, n);
  for (int i = 0; i < n - 1; i++) {
    for (int j = i + 1; j < n; j++) {
      double s = 0.0;
      for (int k = 0; k < n; k++) {
        if (k == i || k == j) continue;
        s += std::fabs(D(i, k) - D(j, k));
      }
      s /= (n - 2.0);
      M(i, j) = s; M(j, i) = s;
    }
  }
  return M;
}
