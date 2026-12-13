// shpcp: Change-Point Detection with the Shortest Hamiltonian Path
// Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
// All rights reserved. Use is subject to the academic use licence in the file LICENSE;
// copying, redistribution or modification requires the authors' written permission.

// ---------------------------------------------------------------------------
// scan.cpp  --  the SHP run-count scan, its exact null law, the exact confidence
//               set and the serial-dependence check.
//
// A path is given by `lab`: lab[k] is the time index (1..n) of the k-th vertex
// on the path. For a split t, C(t) is the number of path edges whose two ends
// lie on different sides of t, i.e. edges (a, b) with min(a,b) <= t < max(a,b).
// Under H0 the path visits the observations in a uniformly random order
// (the exact-calibration theorem of the paper), so the null law of the scan is obtained by
// applying the same computation to uniformly random permutations of 1..n.
//
// Z(t) = (C(t) - e(t)) / sqrt(e(t) (e(t) - 1) / (n - 1)),  e(t) = 2 t (n - t) / n,
// which equals (R_n(t) - E_n(t)) / V_n(t)^{1/2} in the paper, since R = C + 1.
// All random numbers come from R's generator, so set.seed() controls them.
// ---------------------------------------------------------------------------
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
using namespace Rcpp;

static inline void shuffle_int(std::vector<int>& v) {
  for (int i = (int) v.size() - 1; i > 0; i--) {
    int j = (int) std::floor(unif_rand() * (i + 1.0));
    if (j > i) j = i;
    int tmp = v[i]; v[i] = v[j]; v[j] = tmp;
  }
}

// crossing counts C[t], t = 1..n-1 (C has length n + 1, diff has length n + 2)
static inline void crossings(const int* lab, int n, std::vector<int>& diff, std::vector<int>& C) {
  std::fill(diff.begin(), diff.end(), 0);
  for (int k = 0; k < n - 1; k++) {
    int a = lab[k], b = lab[k + 1];
    int lo = a < b ? a : b, hi = a < b ? b : a;
    diff[lo] += 1; diff[hi] -= 1;
  }
  int c = 0;
  for (int t = 1; t < n; t++) { c += diff[t]; C[t] = c; }
}

static void moments(int n, const IntegerVector& tv, std::vector<double>& e, std::vector<double>& sd) {
  int T = tv.size(); e.resize(T); sd.resize(T);
  for (int k = 0; k < T; k++) {
    double t = tv[k];
    e[k] = 2.0 * t * (n - t) / n;
    sd[k] = std::sqrt(e[k] * (e[k] - 1.0) / (n - 1.0));
  }
}

//' Crossing counts of a path (internal)
//' @noRd
// [[Rcpp::export]]
IntegerVector shp_crossings_cpp(IntegerVector lab) {
  int n = lab.size();
  std::vector<int> L(lab.begin(), lab.end()), diff(n + 2), C(n + 1);
  crossings(L.data(), n, diff, C);
  IntegerVector out(n - 1);
  for (int t = 1; t < n; t++) out[t - 1] = C[t];
  return out;
}

//' B draws from the exact null law of min_t Z(t) for sample size n (internal)
//' @noRd
// [[Rcpp::export]]
NumericVector shp_null_cpp(int n, IntegerVector tv, int B) {
  RNGScope scope;
  std::vector<double> e, sd; moments(n, tv, e, sd);
  int T = tv.size();
  std::vector<int> L(n), diff(n + 2), C(n + 1);
  for (int i = 0; i < n; i++) L[i] = i + 1;
  NumericVector out(B);
  for (int b = 0; b < B; b++) {
    shuffle_int(L);
    crossings(L.data(), n, diff, C);
    double mn = std::numeric_limits<double>::infinity();
    for (int k = 0; k < T; k++) {
      double z = (C[tv[k]] - e[k]) / sd[k];
      if (z < mn) mn = z;
    }
    out[b] = mn;
  }
  return out;
}

//' Shuffle p-values p_n(t) of the exact confidence set (internal)
//' For every candidate t in tv, the path is kept fixed and the indices 1..t are
//' placed in a uniformly random order on the positions that carry early indices,
//' and independently the indices t+1..n on the others.
//' @noRd
// [[Rcpp::export]]
NumericVector shp_confset_cpp(IntegerVector lab, IntegerVector tv, int B) {
  RNGScope scope;
  int n = lab.size(), T = tv.size();
  std::vector<double> e, sd; moments(n, tv, e, sd);
  std::vector<int> L(lab.begin(), lab.end()), W(n), diff(n + 2), C(n + 1);
  crossings(L.data(), n, diff, C);
  std::vector<double> Zobs(T);
  double mn = std::numeric_limits<double>::infinity();
  for (int k = 0; k < T; k++) { Zobs[k] = (C[tv[k]] - e[k]) / sd[k]; if (Zobs[k] < mn) mn = Zobs[k]; }
  NumericVector p(T);
  std::vector<int> early, late;
  for (int k = 0; k < T; k++) {
    int t = tv[k];
    double S = mn - Zobs[k];                          // S_n(t) <= 0
    early.clear(); late.clear();
    for (int i = 0; i < n; i++) { if (L[i] <= t) early.push_back(i); else late.push_back(i); }
    std::vector<int> ve(t), vl(n - t);
    for (int i = 0; i < t; i++) ve[i] = i + 1;
    for (int i = 0; i < n - t; i++) vl[i] = t + 1 + i;
    int cnt = 0;
    for (int b = 0; b < B; b++) {
      shuffle_int(ve); shuffle_int(vl);
      for (int i = 0; i < t; i++) W[early[i]] = ve[i];
      for (int i = 0; i < n - t; i++) W[late[i]] = vl[i];
      crossings(W.data(), n, diff, C);
      double mnb = std::numeric_limits<double>::infinity(), zt = 0.0;
      for (int kk = 0; kk < T; kk++) {
        double z = (C[tv[kk]] - e[kk]) / sd[kk];
        if (z < mnb) mnb = z;
        if (kk == k) zt = z;
      }
      if (mnb - zt <= S + 1e-9) cnt++;
    }
    p[k] = (1.0 + cnt) / (B + 1.0);
  }
  return p;
}

//' Null draws of the number of path edges that join observations adjacent in time,
//' shuffling the time indices within the segments ending at `ends` (internal)
//' @noRd
// [[Rcpp::export]]
IntegerVector shp_adjacent_null_cpp(IntegerVector lab, IntegerVector ends, int B) {
  RNGScope scope;
  int n = lab.size(), K = ends.size();
  std::vector<int> segOf(n + 1);
  int start = 1;
  for (int s = 0; s < K; s++) { for (int v = start; v <= ends[s]; v++) segOf[v] = s; start = ends[s] + 1; }
  std::vector< std::vector<int> > pos(K), val(K);
  for (int i = 0; i < n; i++) { int s = segOf[lab[i]]; pos[s].push_back(i); val[s].push_back(lab[i]); }
  std::vector<int> W(n);
  IntegerVector out(B);
  for (int b = 0; b < B; b++) {
    for (int s = 0; s < K; s++) {
      shuffle_int(val[s]);
      for (size_t i = 0; i < pos[s].size(); i++) W[pos[s][i]] = val[s][i];
    }
    int cnt = 0;
    for (int k = 0; k < n - 1; k++) if (std::abs(W[k] - W[k + 1]) == 1) cnt++;
    out[b] = cnt;
  }
  return out;
}
