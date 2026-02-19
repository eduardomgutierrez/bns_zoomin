#include <algorithm>
#include <cmath>
#include <iostream>

#include "chebyshev.hpp"
#include "clock.hpp"

#define NCHEBY (63)
#define NSTENCIL (2)
#define NTRIALS (1000)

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

  Real x_n = std::cos(M_PI * (NB - 1.) / (2. * NB));
  Real y_n = 0.0;
  Real z_n = 1.0/sqrt(2.0);
  interp.SetInterpolationPoint(x_n, y_n, z_n);

  Real err = std::abs(interp.Eval(fxyz) - fun3d(x_n, y_n, z_n));
  cout << NB << " " << NS << " " << err << endl;
}

int main(void) {
  LagrangeChebyshevInterpolation<NCHEBY, NSTENCIL, true> interp;

  Real fxyz[NCHEBY + 1][NCHEBY + 1][NCHEBY + 1];
  for (int i = 0; i <= NCHEBY; ++i) {
    for (int j = 0; j <= NCHEBY; ++j) {
      for (int k = 0; k <= NCHEBY; ++k) {
        fxyz[i][j][k] =
            fun3d(interp.xp[i], interp.xp[j], interp.xp[k]);
      }
    }
  }

  Real x_n = 1.0;
  Real y_n = -0.5;
  Real z_n = 0.75;

  volatile Real out = 0;

  Clock clock;
  clock.Tick();
  for (int k = 0; k < NTRIALS; ++k) {
    interp.SetInterpolationPoint(x_n, y_n, z_n);
    out = interp.Eval(fxyz);
  }
  clock.Tock();

  cout << "Elapsed: " << clock.Elapsed() << " seconds" << endl;
}