#ifndef VECPOTENTIAL_CHEBYSHEV_HPP_
#define VECPOTENTIAL_CHEBYSHEV_HPP_

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>

#include "config.hpp"

//! A class representing Chebyshev polynomials
template <int N>
class ChebyshevBasis {
 public:
  inline Real GetPoint() const { return mx; }
  //! Set current position
  void SetPoint(Real x) {
    mx = x;

    mt[0] = 1;
    mt[1] = x;
    for (int n = 1; n < N; ++n) {
      mt[n + 1] = 2 * x * mt[n] - mt[n - 1];
    }
  }

  //! Get value of polynomials
  inline Real Value(int j) const { return mt[j]; }
  inline Real *data() { return &mt[0]; }

 private:
  Real mx;         //! Evaluation point
  Real mt[N + 1];  //! Chebyshev polynomials of the first kind at x
};

//! A class representing a Gauss-Chebyshev quadrature on (-1,1)
/*!
 *  Integrals are computed as
 *  \f[ \int_{-1}^1 f(x) w(x) dx \approx \sum_i f(x_i) w_i \f]
 *  where \f$ w(x) = (1 - x^2)^{-1/2} \f$.
 */
template <int N, bool endpoints>
class ChebyshevQuadrature {
 public:
  static inline Real MapToPhysical(Real xmin, Real xmax, Real x) {
    return xmin + 0.5 * (xmax - xmin) * (x - 1.0);
  }
  static inline Real Jacobian(Real xmin, Real xmax) {
    return 0.5 / (xmax - xmin);
  }

 public:
  static inline Real Node(int j) {
    if constexpr (endpoints) {
      Real tj = (M_PI * j) / N;
      return std::cos(tj);
    } else {
      Real tj = ((2 * j + 1) * M_PI) / (2 * N + 2);
      return std::cos(tj);
    }
  }
  static inline Real Weight(int j) {
    if constexpr (endpoints) {
      return M_PI / ((0 == j || N == j ? 2 : 1) * N);
    } else {
      return M_PI / (N + 1);
    }
  }

  ChebyshevQuadrature() {
    for (int j = 0; j <= N; ++j) {
      x[j] = Node(j);
      w[j] = Weight(j);
    }
  }
  Real x[N + 1];
  Real w[N + 1];
};

//! Lanczos filter
Real lanczos_filter(Real nu);

template <typename T>
T exponential_filter(T nu);

template <>
double exponential_filter(double nu);

template <>
float exponential_filter(float nu);

//! A class implementing a Chebyshev discrete transform
template <int N, bool endpoints>
class ChebyshevTransform;

//! Note that this introduces an aliasing error
template <int N>
class ChebyshevTransform<N, true> {
 public:
  ChebyshevTransform() {
    for (int n = 0; n <= N; ++n) {
      mbasis.SetPoint(quad.x[n]);
      for (int m = 0; m <= N; ++m) {
        IDT[n][m] = mbasis.Value(m);
      }
    }
    for (int n = 0; n <= N; ++n) {
      for (int m = 0; m <= N; ++m) {
        Real pn = (n == 0 ? 1.0 : 2.0);
        DT[n][m] = pn / M_PI * IDT[m][n] * quad.w[m];
      }
    }
  }

 public:
  Real DT[N + 1][N + 1];
  Real IDT[N + 1][N + 1];
  ChebyshevQuadrature<N, true> quad;

 private:
  ChebyshevBasis<N> mbasis;
};

//! A class for Chebyshev interpolation using cardinal functions
template <int N, bool endpoints>
class ChebyshevInterpolation;

// From Boyd, Chebyshev and Fourier Spectral Methods
template <int N>
class ChebyshevInterpolation<N, true> {
 public:
  static inline Real MapToCollocation(Real xmin, Real xmax, Real x) {
    return 2.0 * (x - xmin) / (xmax - xmin) - 1.0;
  }

 public:
  ChebyshevInterpolation() {
    for (int j = 0; j <= N; ++j) {
      mbasis.SetPoint(quad.x[j]);
      std::memcpy(&mt[j][0], mbasis.data(), (N + 1) * sizeof(Real));
    }
  }

  void weights(Real w[N + 1], Real x, Real cutoff) {
    mbasis.SetPoint(x);
    for (int j = 0; j <= N; ++j) {
      w[j] = 0.0;
      Real pj = (j == 0 || j == N ? 2.0 : 1.0);
      for (int m = 0; m <= N; ++m) {
        Real pm = (m == 0 || m == N ? 2.0 : 1.0);
        Real tmx = mbasis.Value(m);
        w[j] += 2.0 / (pm * pj * N) * mt[j][m] * tmx;
      }
    }
    if (cutoff > 0.0) {
      for (int j = 0; j <= N; ++j) {
        if (std::abs(w[j]) < cutoff) {
          w[j] = 0.0;
        }
      }
      Real sum = 0;
      for (int j = 0; j <= N; ++j) {
        sum += w[j];
      }
      for (int j = 0; j <= N; ++j) {
        w[j] /= sum;
      }
    }
  }

  Real eval(Real const f[N + 1], Real x, Real cutoff) {
    Real w[N + 1];
    weights(w, x, cutoff);

    Real out = 0.0;
    for (int j = 0; j <= N; ++j) {
      out += w[j] * f[j];
    }

    return out;
  }
  // Evaluate f(x,y) given the collocation points f[i][j] at (x_i, y_j)
  Real eval(Real const f[N + 1][N + 1], Real x, Real y, Real cutoff) {
    Real fy[N + 1];
    for (int j = 0; j <= N; ++j) {
      fy[j] = eval(&f[j][0], y, cutoff);
    }
    return eval(fy, x, cutoff);
  }
  // Evaluate f(x,y,z) given the collocation points f[i][j][k] at (x_i,y_j, z_k)
  Real eval(Real const f[N + 1][N + 1][N + 1], Real x, Real y, Real z,
            Real cutoff) {
    Real fz[N + 1][N + 1];
    for (int i = 0; i <= N; ++i) {
      for (int j = 0; j <= N; ++j) {
        fz[i][j] = eval(&f[i][j][0], z, cutoff);
      }
    }
    return eval(fz, x, y, cutoff);
  }
  ChebyshevQuadrature<N, true> quad;

 private:
  ChebyshevBasis<N> mbasis;
  Real mt[N + 1][N + 1];
};

//! Lagrange interpolation on a Chebyshev grid
template<int NB, int NS, bool endpoints>
class LagrangeChebyshevInterpolation;

template <int NB, int NS>
class LagrangeChebyshevInterpolation<NB, NS, true> {
 public:
  static Real MapToCollocation(Real xmin, Real xmax, Real x) {
    Real xi = 2.0 * (x - xmin) / (xmax - xmin) - 1.0;
    assert(fabs(xi) <= 1.0);
    return xi;
  }

 public:
  LagrangeChebyshevInterpolation() {
    static_assert(NS < NB / 2);
    for (int j = 0; j <= NB; ++j) {
      xp[j] = cos((M_PI * j) / NB);
    }
  }

  int _lower_bound(Real x) {
    int count = NB + 1;
    int step;

    int first = 0;
    int it;

    while (count > 0) {
      it = first;
      step = count/2;
      it += step;
      if (xp[it] > x) {
        first = it + 1;
        count -= step + 1;
      }
      else {
        count = step;
      }
    }

    return first;
  }

  void ComputeInterpolationWeights(Real *w, int &xs, int &xe, Real x) {
    //int j0 = _lower_bound(x);
    int j0 = 0;
    while (xp[j0 + 1] > x && j0 < NB) {
      j0++;
    }

    xs = j0 - NS;
    xe = j0 + NS + 1;
    while (xs < 0) {
      xs++;
      xe++;
    }
    while (xe > NB) {
      xe--;
      xs--;
    }

    for (int j = xs; j <= xe; ++j) {
      Real num = 1.0;
      Real den = 1.0;
      for (int k = xs; k <= xe; ++k) {
        if (k != j) {
          num = num * (x - xp[k]);
          den = den * (xp[j] - xp[k]);
        }
      }
      w[j - xs] = num / den;
    }
  }

  void SetInterpolationPoint(Real x, Real y, Real z) {
    ComputeInterpolationWeights(&wx[0], is, ie, x);
    ComputeInterpolationWeights(&wy[0], js, je, y);
    ComputeInterpolationWeights(&wz[0], ks, ke, z);
  }

  Real Eval(Real const var[NB + 1][NB + 1][NB + 1]) {
    Real out = 0.0;
    for (int k = ks; k <= ke; ++k) {
      for (int j = js; j <= je; ++j) {
        for (int i = is; i <= ie; ++i) {
          out += wx[i - is] * wy[j - js] * wz[k - ks] * var[i][j][k];
        }
      }
    }
    return out;
  }

 public:
  // Quadrature points
  Real xp[NB + 1];
  // Interpolation weights
  Real wx[2 * NS + 2];
  Real wy[2 * NS + 2];
  Real wz[2 * NS + 2];
  // Interpolation stencil
  int is, ie;
  int js, je;
  int ks, ke;
};

//! A class representing the derivative operators
template <int N, bool endpoints>
class ChebyshevDerivatives;

// From Boyd, Chebyshev and Fourier Spectral Methods
template <int N>
class ChebyshevDerivatives<N, false> {
 public:
  ChebyshevDerivatives() {
    for (int i = 0; i <= N; ++i) {
      Real xi = std::cos(((2. * i + 1.) * M_PI) / (2. * N + 2.));
      for (int j = 0; j <= N; ++j) {
        Real xj = std::cos(((2. * j + 1.) * M_PI) / (2. * N + 2.));
        if (i == j) {
          D1[i][j] = 0.5 * xj / (1 - xj * xj);
          D2[i][j] =
              xj * xj / pow2(1 - xj * xj) - (N * N - 1.) / (3. * (1 - xj * xj));
        } else {
          Real sign = ((i + j) % 2 == 0 ? 1 : -1);
          D1[i][j] =
              sign * std::sqrt((1 - xj * xj) * (1 - xi * xi)) / (xi - xj);
          D2[i][j] = D1[i][j] * (xi / (1 - xi * xi) - 2.0 / (xi - xj));
        }
      }
    }
  }
  Real D1[N + 1][N + 1];
  Real D2[N + 1][N + 1];
};

// From Canuto, Hussaini, Quarteroni, Zang, Spectral Methods (2007)
template <int N>
class ChebyshevDerivatives<N, true> {
 public:
  ChebyshevDerivatives() {
    for (int j = 0; j <= N; ++j) {
      Real xj = std::cos((M_PI * j) / N);
      Real cj = (j == 0 || j == N ? 2 : 1);
      for (int l = 0; l <= N; ++l) {
        Real xl = std::cos((M_PI * l) / N);
        Real cl = (l == 0 || l == N ? 2 : 1);

        // First derivative operator
        if (j == 0 && j == l) {
          D1[j][l] = (2. * N * N + 1.) / 6.;
        } else if (j == N && j == l) {
          D1[j][l] = -(2. * N * N + 1.) / 6.;
        } else if (j == l) {
          D1[j][l] = -xl / (2. * (1 - xl * xl));
        } else {
          Real sign = ((j + l) % 2 == 0 ? 1 : -1);
          D1[j][l] = (cj / cl) * sign / (xj - xl);
        }

        // Second derivative
        if (j == 0) {
          if (l == 0) {
            D2[j][l] = (pow4(N) - 1.) / 15.;
          } else {
            Real sign = (l % 2 == 0 ? 1 : -1);
            D2[j][l] = (2. / 3.) * sign / cl *
                       ((2. * N * N + 1.) * (1. - xl) - 6.) / pow2(1 - xl);
          }
        } else if (j == N) {
          if (l == N) {
            D2[j][l] = (pow4(N) - 1.) / 15.;
          } else {
            Real sign = ((l + N) % 2 == 0 ? 1 : -1);
            D2[j][l] = (2. / 3.) * sign / cl *
                       ((2 * N * N + 1) * (1 + xl) - 6) / pow2(1 + xl);
          }
        } else if (j == l) {
          D2[j][l] =
              -((N * N - 1.) * (1 - xj * xj) + 3.) / (3. * pow2(1 - xj * xj));
        } else {
          Real sign = ((j + l) % 2 == 0 ? 1 : -1);
          D2[j][l] = sign / cl * (xj * xj + xj * xl - 2.) /
                     ((1. - xj * xj) * pow2(xj - xl));
        }
      }
    }
  }
  Real D1[N + 1][N + 1];
  Real D2[N + 1][N + 1];
};

#endif