#include <algorithm>
#include <cmath>
#include <iostream>

#include "chebyshev.hpp"

using namespace std;

Real fun(Real x) { return 2 * x * sin(x) + exp(-x * x) + 3; }
Real fun3d(Real x, Real y, Real z) { return 2 * x * sin(y) + exp(-x * z) + 3; }

template <int N>
void run_test_1d() {
 ChebyshevInterpolation<N, true> interp;

  Real fx[N + 1];
  for (int i = 0; i < N + 1; ++i) {
    fx[i] = fun(interp.quad.x[i]);
  }

  Real x_n = std::cos(M_PI * (N - 1.) / (2. * N));

  Real err_c0 = std::abs(interp.eval(fx, x_n, 0.0) - fun(x_n));
  Real err_c2 = std::abs(interp.eval(fx, x_n, 0.1) - fun(x_n));
  cout << N << " " << err_c0 << " " << err_c2 << endl;
}

template <int N>
void run_test_3d() {
  ChebyshevInterpolation<N, true> interp;

  Real fxyz[N + 1][N + 1][N + 1];
  for (int i = 0; i <= N; ++i) {
    for (int j = 0; j <= N; ++j) {
      for (int k = 0; k <= N; ++k) {
        fxyz[i][j][k] =
            fun3d(interp.quad.x[i], interp.quad.x[j], interp.quad.x[k]);
      }
    }
  }

  Real x_n = std::cos(M_PI * (N - 1.) / (2. * N));
  Real y_n = 0.0;
  Real z_n = 1.0/sqrt(2.0);
  Real err_c0 = std::abs(interp.eval(fxyz, x_n, y_n, z_n, 0.0) - fun3d(x_n, y_n, z_n));
  Real err_c2 = std::abs(interp.eval(fxyz, x_n, y_n, z_n, 0.1) - fun3d(x_n, y_n, z_n));

  cout << N << " " << err_c0 << " " << err_c2 << endl;
}

template <int NB, int NS>
void run_test_lagrange_3d() {
  LagrangeChebyshevInterpolation<NB, NS, true> interp;

  Real fxyz[NB + 1][NB + 1][NB + 1];
  for (int i = 0; i <= NB; ++i) {
    for (int j = 0; j <= NB; ++j) {
      for (int k = 0; k <= NB; ++k) {
        fxyz[i][j][k] =
            fun3d(interp.xp[i], interp.xp[j], interp.xp[k]);
      }
    }
  }

  Real x_n = 1.0;
  Real y_n = M_PI/4;
  Real z_n = -1.0;
  interp.SetInterpolationPoint(x_n, y_n, z_n);

  Real err = std::abs(interp.Eval(fxyz) - fun3d(x_n, y_n, z_n));
  cout << NB << " " << NS << " " << err << endl;
}

int main(void) {
  cout << "# 1D interpolation\n";
  cout << "# 1:N 2:err 3:err.cutoff\n";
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

  cout << "\n\n# 3D interpolation\n";
  cout << "# 1:N 2:err 3:err.cutoff\n";
  run_test_3d<4>();
  run_test_3d<6>();
  run_test_3d<8>();
  run_test_3d<10>();
  run_test_3d<12>();
  run_test_3d<14>();
  run_test_3d<16>();
  run_test_3d<24>();
  run_test_3d<32>();

  cout << "\n\n# 1D Lagrange interpolation\n";
  cout << "# 1:NB 2:NS 3:err\n";
  run_test_lagrange_3d<8,1>();
  run_test_lagrange_3d<8,2>();
  run_test_lagrange_3d<8,3>();
  run_test_lagrange_3d<16,1>();
  run_test_lagrange_3d<16,2>();
  run_test_lagrange_3d<16,3>();
  run_test_lagrange_3d<16,4>();
  run_test_lagrange_3d<32,1>();
  run_test_lagrange_3d<32,2>();
  run_test_lagrange_3d<32,3>();
  run_test_lagrange_3d<32,4>();

#define N (15)

  cout << "\n\n# Interpolation weights\n";
  ChebyshevInterpolation<N, true> interp;
  Real w[N+1];
  interp.weights(&w[0], 0.0, 0.1);
  Real sum = 0.0;
  for (int i = 0; i <= N; ++i) {
    sum += w[i];
    cout << i << " " << w[i] << endl;
  }
  cout << "# sum = " << sum << endl;
}