#include <Rcpp.h>
#include <vector>
#include <algorithm>
using namespace Rcpp;

// Weighted cross-product H' diag(w) H of an n x K matrix, where the weights can be negative (the observed
// information of the penalized pi0 model). The rows are read in blocks, and so no n x K matrix is created.
// [[Rcpp::export(name = ".wcrossprod")]]
NumericMatrix wcrossprod(NumericMatrix H, NumericVector w) {
  const int n = H.nrow(), K = H.ncol(), B = 256;
  if (w.size() != n) stop("'w' must have one weight per row of 'H'.");
  NumericMatrix A(K, K);
  std::vector<double> buf((size_t)B * K);
  for (int i0 = 0; i0 < n; i0 += B) {
    const int nb = std::min(B, n - i0);
    for (int j = 0; j < K; ++j) {
      const double* col = &H(i0, j);
      for (int r = 0; r < nb; ++r) buf[(size_t)r * K + j] = col[r];
    }
    for (int r = 0; r < nb; ++r) {
      const double wi = w[i0 + r];
      if (wi == 0.0) continue;
      const double* h = &buf[(size_t)r * K];
      for (int j = 0; j < K; ++j) {
        const double a = wi * h[j];
        double* Aj = &A(0, j);
        for (int k = 0; k <= j; ++k) Aj[k] += a * h[k];
      }
    }
  }
  for (int j = 0; j < K; ++j) for (int k = 0; k < j; ++k) A(j, k) = A(k, j);
  return A;
}
