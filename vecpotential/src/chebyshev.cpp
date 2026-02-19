#include "chebyshev.hpp"

#include <cmath>

Real lanczos_filter(Real nu) {
  if (nu == 0) {
    return 1.0;
  } else {
    return sin(M_PI * nu) / (M_PI * nu);
  }
}

template<>
double exponential_filter(double nu) {
  return exp(-35*(nu*nu*nu*nu));
}

template<>
float exponential_filter(float nu) {
  return exp(-15*(nu*nu*nu*nu));
}