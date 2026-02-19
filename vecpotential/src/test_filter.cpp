#include <algorithm>
#include <cmath>
#include <iostream>

#include "chebyshev.hpp"

using namespace std;

#define N (15)

Real fun(Real x) { return (1 - x*x) + sin(3 * M_PI * x); }

ChebyshevTransform<N, true> transf;

void filter(Real fu[N + 1], Real const u[N + 1], Real (*fptr)(Real)) {
  Real u_hat[N + 1];
  for (int i = 0; i <= N; ++i) {
    u_hat[i] = 0.0;
    for (int k = 0; k <= N; ++k) {
      u_hat[i] += transf.DT[i][k] * u[k];
    }
  }
  for (int i = 0; i <= N; ++i) {
    fu[i] = 0.0;
    for (int k = 0; k <= N; ++k) {
      Real nu = static_cast<Real>(k)/static_cast<Real>(N+1);
      Real sigma = fptr(nu);
      fu[i] += sigma * transf.IDT[i][k] * u_hat[k];
    }
  }
}

int main(void) {
  Real u[N+1], Fu_l[N+1], Fu_e[N+1];
  for (int i = 0; i <= N; ++i) {
    u[i] = fun(transf.quad.x[i]);
  }
  filter(Fu_l, u, &lanczos_filter);
  filter(Fu_e, u, &exponential_filter);

  std::cout << "# 1:x 2:u 3:Fu_lanczos 4:Fu_exponential\n";
  std::cout << std::scientific;
  for (int i = 0; i <= N; ++i) {
    std::cout << transf.quad.x[i] << " "
              << u[i] << " "
              << Fu_l[i] << " "
              << Fu_e[i] << std::endl;
  }
}