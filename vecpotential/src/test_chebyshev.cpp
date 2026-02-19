#include <algorithm>
#include <cmath>
#include <iostream>

#include "chebyshev.hpp"

using namespace std;

Real fun(Real x) { return 2 * x * sin(x) + 3; }
Real d1fun(Real x) { return 2 * x * cos(x) + 2 * sin(x); }
Real d2fun(Real x) { return -2 * x * sin(x) + 4 * cos(x); }

template <int N> void test_diff(Real &err1, Real &err2) {
  ChebyshevQuadrature<N, true> quad;
  ChebyshevDerivatives<N, true> ops;

  Real fx[N + 1];
  for (int i = 0; i < N + 1; ++i) {
    fx[i] = fun(quad.x[i]);
  }

  Real d1fx[N + 1], d2fx[N + 1];
  for (int i = 0; i < N + 1; ++i) {
    d1fx[i] = d2fx[i] = 0;
    for (int j = 0; j < N + 1; ++j) {
      d1fx[i] += ops.D1[i][j] * fx[j];
      d2fx[i] += ops.D2[i][j] * fx[j];
    }
  }

  err1 = err2 = 0;
  for (int i = 0; i < N + 1; ++i) {
    err1 = max(err1, abs(d1fx[i] - d1fun(quad.x[i])));
    err2 = max(err2, abs(d2fx[i] - d2fun(quad.x[i])));
  }
}

template<int N> void run_test_1d() {
  Real err1, err2;
  test_diff<N>(err1, err2);
  cout << N << " " << err1 << " " << err2 << endl;
}

template<int N> void test_transform() {
  ChebyshevTransform<N, true> transf;
  Real err = 0;
  Real M[N+1][N+1];
  for (int i = 0; i <= N; ++i) {
    for (int j = 0; j <= N; ++j) {
      M[i][j] = 0.0;
      for (int k = 0; k <= N; ++k) {
        M[i][j] += transf.IDT[i][k] * transf.DT[k][j];
      }
      err = max(err, abs(M[i][j] - (i == j ? 1.0 : 0.0)));
    }
  }
  cout << N << " " << err << endl;
}

int main(void) {
  cout << "# Derivative errors";
  cout << "# 1:N 2:err1 3:err2\n";
  cout << scientific;
  run_test_1d<4>();
  run_test_1d<6>();
  run_test_1d<8>();
  run_test_1d<10>();
  run_test_1d<12>();
  run_test_1d<14>();
  run_test_1d<16>();
  run_test_1d<24>();
  run_test_1d<32>();
  cout << "\n\n";
  cout << "# Transform errors\n";
  cout << "# 1:N 2:err\n";
  test_transform<8>();
  test_transform<16>();
  test_transform<24>();
}