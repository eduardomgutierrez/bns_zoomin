#ifndef VECPOTENTIAL_VECPOTENTIAL_HPP_
#define VECPOTENTIAL_VECPOTENTIAL_HPP_

#include <gsl/gsl_integration.h>

#include <Eigen/OrderingMethods>
#include <Eigen/Sparse>
#include <Eigen/SparseQR>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <limits>
#include <list>

#include "chebyshev.hpp"
#include "config.hpp"

using Vector = Eigen::Vector<Real, Eigen::Dynamic>;
using Triplet = Eigen::Triplet<Real>;
using Matrix = Eigen::SparseMatrix<Real>;
using MatrixDecomp = Eigen::SparseQR<Matrix, Eigen::COLAMDOrdering<int>>;

// Finds the index of a token in a space separated string
int find_token_index(char const *str, char const *token);
// Prints a line separator to stdout
void print_line();

// Region representing the cube [ai*(-1,1) + bi]^3
struct BoundingBox {
  Real ax, ay, az;
  Real bx, by, bz;
};

struct Vec3d {
  Real x, y, z;
};

template <int N, int NS = 1>
class VecPotentialSolver {
 public:
  VecPotentialSolver(BoundingBox const &box)
      : box(box),
        B(Vector::Zero(3 * ndof)),
        A(Vector::Zero(3 * ndof)),
        Grad(3 * ndof, ndof),
        Curl(3 * ndof, 3 * ndof),
        Div(ndof, 3 * ndof),
        Stiff(4 * ndof, 3 * ndof),
        Grad_init(false),
        Curl_init(false),
        Div_init(false),
        Stiff_init(false),
        psolver(nullptr) {}
  ~VecPotentialSolver() { delete psolver; }

  void InitGrad() {
    if (Grad_init) {
      return;
    }
    std::list<Triplet> G;

    Real idx = 1.0 / box.ax;
    Real idy = 1.0 / box.ay;
    Real idz = 1.0 / box.az;

    Real(&D1)[N + 1][N + 1] = operators.D1;
    int a, b;
    for (int i = 0; i <= N; ++i) {
      for (int j = 0; j <= N; ++j) {
        for (int k = 0; k <= N; ++k) {
          b = index(0, i, j, k);
          for (int ip = 0; ip <= N; ++ip) {
            a = index(0, ip, j, k);
            G.push_back(Triplet(a, b, idx * D1[i][ip]));

            a = index(1, i, ip, j);
            G.push_back(Triplet(a, b, idy * D1[j][ip]));

            a = index(2, i, j, ip);
            G.push_back(Triplet(a, b, idz * D1[k][ip]));
          }
        }
      }
    }
    Grad.setFromTriplets(G.begin(), G.end());

    Grad_init = true;
  }

  void InitCurl() {
    if (Curl_init) {
      return;
    }
    std::list<Triplet> C;

    Real idx = 1.0 / box.ax;
    Real idy = 1.0 / box.ay;
    Real idz = 1.0 / box.az;

    Real(&D1)[N + 1][N + 1] = operators.D1;
    int a, b;
    for (int i = 0; i <= N; ++i) {
      for (int j = 0; j <= N; ++j) {
        for (int k = 0; k <= N; ++k) {
          a = index(0, i, j, k);
          for (int ip = 0; ip <= N; ++ip) {
            b = index(1, i, j, ip);
            C.push_back(Triplet(a, b, -idz * D1[k][ip]));

            b = index(2, i, ip, k);
            C.push_back(Triplet(a, b, idy * D1[j][ip]));
          }

          a = index(1, i, j, k);
          for (int ip = 0; ip <= N; ++ip) {
            b = index(0, i, j, ip);
            C.push_back(Triplet(a, b, idz * D1[k][ip]));

            b = index(2, ip, j, k);
            C.push_back(Triplet(a, b, -idx * D1[i][ip]));
          }

          a = index(2, i, j, k);
          for (int ip = 0; ip <= N; ++ip) {
            b = index(0, i, ip, k);
            C.push_back(Triplet(a, b, -idy * D1[j][ip]));

            b = index(1, ip, j, k);
            C.push_back(Triplet(a, b, idx * D1[i][ip]));
          }
        }
      }
    }
    Curl.setFromTriplets(C.begin(), C.end());

    Curl_init = true;
  }

  void InitDiv() {
    if (Div_init) {
      return;
    }
    std::list<Triplet> D;

    Real idx = 1.0 / box.ax;
    Real idy = 1.0 / box.ay;
    Real idz = 1.0 / box.az;

    Real(&D1)[N + 1][N + 1] = operators.D1;
    int a, b;
    for (int i = 0; i <= N; ++i) {
      for (int j = 0; j <= N; ++j) {
        for (int k = 0; k <= N; ++k) {
          a = index(0, i, j, k);
          for (int ip = 0; ip <= N; ++ip) {
            b = index(0, ip, j, k);
            D.push_back(Triplet(a, b, idx * D1[i][ip]));

            b = index(1, i, ip, k);
            D.push_back(Triplet(a, b, idy * D1[j][ip]));

            b = index(2, i, j, ip);
            D.push_back(Triplet(a, b, idz * D1[k][ip]));
          }
        }
      }
    }
    Div.setFromTriplets(D.begin(), D.end());

    Div_init = true;
  }

  void InitStiff() {
    if (Stiff_init) {
      return;
    }
    if (!Curl_init) {
      InitCurl();
    }
    if (!Div_init) {
      InitDiv();
    }
    Stiff.leftCols(3 * ndof) = Curl.transpose() * Curl;
    Stiff.rightCols(ndof) = Div;

    Stiff_init = true;
  }

  size_t index(int a, int i, int j, int k) const {
    return k + j * (N + 1) + i * pow2(N + 1) + a * pow3(N + 1);
  }

  inline Vec3d MapToPhysical(Vec3d p) const {
    return {box.ax * p.x + box.bx, box.ay * p.y + box.by,
            box.az * p.z + box.bz};
  }
  inline Vec3d MapToReference(Vec3d p) const {
    return {(p.x - box.bx) / box.ax, (p.y - box.by) / box.ay,
            (p.z - box.bz) / box.az};
  }
  Vec3d CollocationPoint(int i, int j, int k) const {
    return MapToPhysical({quad.x[i], quad.x[j], quad.x[k]});
  }

  Vec3d InterpField(LagrangeChebyshevInterpolation<N, NS, true> &interp,
                    Vector const &vec, Real x, Real y, Real z) {
    Vec3d V{0.0};
    Vec3d X{x, y, z};
    Vec3d xi = MapToReference(X);
    interp.SetInterpolationPoint(xi.x, xi.y, xi.z);
    for (int k = interp.ks; k <= interp.ke; ++k) {
      for (int j = interp.js; j <= interp.je; ++j) {
        for (int i = interp.is; i <= interp.ie; ++i) {
          V.x += interp.wx[i - interp.is] * interp.wy[j - interp.js] *
                 interp.wz[k - interp.ks] * vec(index(0, i, j, k));
          V.y += interp.wx[i - interp.is] * interp.wy[j - interp.js] *
                 interp.wz[k - interp.ks] * vec(index(1, i, j, k));
          V.z += interp.wx[i - interp.is] * interp.wy[j - interp.js] *
                 interp.wz[k - interp.ks] * vec(index(2, i, j, k));
        }
      }
    }
    return V;
  }

  struct MetaData {
    int cycle;
    float time;
    float center[3];
    float extent[3];
    int numpoints[3];
    bool is_cheb;
    int noutvars;
  };
  void DumpVecField(char const *fname, Vector const &vec, char const *label,
                    int cycle = 0, Real time = 0.0) const {
    // Open output file
    FILE *fp = fopen(fname, "wb");
    if (fp == NULL) {
      fprintf(stderr, "I/O Error: could not open \"%s\"", fname);
      fflush(stderr);
      abort();
    }

    // Assemble metadata
    MetaData md;
    md.cycle = cycle;
    md.time = time;
    md.center[0] = box.bx;
    md.center[1] = box.by;
    md.center[2] = box.bz;
    md.extent[0] = box.ax;
    md.extent[1] = box.ay;
    md.extent[2] = box.az;
    md.numpoints[0] = N + 1;
    md.numpoints[1] = N + 1;
    md.numpoints[2] = N + 1;
    md.is_cheb = true;
    md.noutvars = 3;

    // Write metadata
    fwrite(&md, sizeof(MetaData), 1, fp);

    // Write list of variables
    char msg[BUFSIZ];
    snprintf(msg, BUFSIZ, "%s1 %s2 %s3", label, label, label);
    int len = strlen(msg);
    fwrite(&len, sizeof(int), 1, fp);
    fwrite(&msg[0], 1, strlen(msg), fp);

    // Now write data (note that we transpose data when writing)
    for (int c = 0; c < 3; ++c) {
      for (int k = 0; k <= N; ++k) {
        for (int j = 0; j <= N; ++j) {
          for (int i = 0; i <= N; ++i) {
            float val = vec(index(c, i, j, k));
            fwrite(&val, sizeof(float), 1, fp);
          }
        }
      }
    }

    fclose(fp);
  }

  MetaData ReadVecField(char const *fname, Vector &vec,
                        char const *field = nullptr) const {
    // Open output file
    FILE *fp = fopen(fname, "rb");
    if (fp == NULL) {
      fprintf(stderr, "I/O Error: could not open \"%s\"", fname);
      fflush(stderr);
      abort();
    }

    // Read metadata
    MetaData md;
    size_t sread = fread(&md, sizeof(MetaData), 1, fp);
    assert(md.numpoints[0] == N + 1);
    assert(md.numpoints[1] == N + 1);
    assert(md.numpoints[2] == N + 1);

    // Read list of variables
    int len;
    sread = fread(&len, sizeof(int), 1, fp);
    assert(len < BUFSIZ);
    char msg[BUFSIZ];
    sread = fread(&msg[0], 1, len, fp);

    // Find desired variable
    int offset = 0;
    if (nullptr != field) {
      offset = find_token_index(msg, field);
      assert(offset >= 0);
    }

    // Jump to the correct offset
    fseek(fp, offset * pow3(N + 1) * sizeof(float), SEEK_CUR);

    // Now read the data
    for (int c = 0; c < 3; ++c) {
      for (int k = 0; k <= N; ++k) {
        for (int j = 0; j <= N; ++j) {
          for (int i = 0; i <= N; ++i) {
            float val;
            sread = fread(&val, sizeof(float), 1, fp);
            assert(sread == 1);
            vec(index(c, i, j, k)) = val;
          }
        }
      }
    }

    fclose(fp);
    return md;
  }

  void Factorize() {
    if (!Stiff_init) {
      InitStiff();
    }
    psolver = new MatrixDecomp(Stiff);
  }

  void Solve() {
    if (nullptr == psolver) {
      Factorize();
    }

    // Aseemble RHS
    RHS.setZero(4 * ndof);
    RHS(Eigen::seqN(0, 3 * ndof)) = Curl.transpose() * B;

    // Solve problem
    A = psolver->solve(RHS);
  }

  // Compute the vector potential using the homotopy method of
  // Webb et al. (2020) DOI:0.1029/2010JA015513
  void Integrate(int nquad = 12) {
#pragma omp parallel
    {
      gsl_integration_fixed_workspace *quad = gsl_integration_fixed_alloc(
          gsl_integration_fixed_legendre, nquad, 0, 1, 0, 0);
      LagrangeChebyshevInterpolation<N, NS, true> interp;

#pragma omp for schedule(static)
      for (int i = 0; i <= N; ++i) {
        for (int j = 0; j <= N; ++j) {
          for (int k = 0; k <= N; ++k) {
            Vec3d r = CollocationPoint(i, j, k);
            Vec3d Ap{0.0};
            for (int a = 0; a < quad->n; ++a) {
              Real lam = quad->x[a];
              Vec3d Bp = InterpField(interp, B, lam * r.x, lam * r.y, lam * r.z);
              Ap.x += lam * quad->weights[a] * (Bp.y * r.z - Bp.z * r.y);
              Ap.y += lam * quad->weights[a] * (Bp.z * r.x - Bp.x * r.z);
              Ap.z += lam * quad->weights[a] * (Bp.x * r.y - Bp.y * r.x);
            }
            A(index(0, i, j, k)) = Ap.x;
            A(index(1, i, j, k)) = Ap.y;
            A(index(2, i, j, k)) = Ap.z;
          }
        }
      }

      gsl_integration_fixed_free(quad);
    }
  }

  void Transform(Vector &V_hat, Vector const &V, bool filter) {
    for (int d = 0; d < 3; ++d) {
      for (int k1 = 0; k1 <= N; ++k1) {
        Real w1 = 1.0;
        if (filter) {
          Real nu1 = static_cast<Real>(k1) / static_cast<Real>(N);
          w1 = exponential_filter(nu1);
        }
        for (int k2 = 0; k2 <= N; ++k2) {
          Real w2 = 1.0;
          if (filter) {
            Real nu2 = static_cast<Real>(k2) / static_cast<Real>(N);
            w2 = exponential_filter(nu2);
          }
          for (int k3 = 0; k3 <= N; ++k3) {
            Real w3 = 1.0;
            if (filter) {
              Real nu3 = static_cast<Real>(k3) / static_cast<Real>(N);
              w3 = exponential_filter(nu3);
            }
            int a = index(d, k1, k2, k3);
            V_hat(a) = 0.0;
            for (int i1 = 0; i1 <= N; ++i1) {
              for (int i2 = 0; i2 <= N; ++i2) {
                for (int i3 = 0; i3 <= N; ++i3) {
                  int b = index(d, i1, i2, i3);
                  V_hat(a) += w1 * w2 * w3 * transf.DT[k1][i1] *
                              transf.DT[k2][i2] * transf.DT[k3][i3] * V(b);
                }
              }
            }
          }
        }
      }
    }
  }

  void InverseTransform(Vector &V, Vector const &V_hat) {
    for (int d = 0; d < 3; ++d) {
      for (int k1 = 0; k1 <= N; ++k1) {
        for (int k2 = 0; k2 <= N; ++k2) {
          for (int k3 = 0; k3 <= N; ++k3) {
            int a = index(d, k1, k2, k3);
            V(a) = 0.0;
            for (int i1 = 0; i1 <= N; ++i1) {
              for (int i2 = 0; i2 <= N; ++i2) {
                for (int i3 = 0; i3 <= N; ++i3) {
                  int b = index(d, i1, i2, i3);
                  V(a) += transf.IDT[k1][i1] * transf.IDT[k2][i2] *
                          transf.IDT[k3][i3] * V_hat(b);
                }
              }
            }
          }
        }
      }
    }
  }

  void Filter(Vector &V) {
    s1 = V;
    s2.resize(s1.rows(), s1.cols());
    Transform(s2, s1, true);
    InverseTransform(V, s2);
  }

  int const ndof = (N + 1) * (N + 1) * (N + 1);

 public:
  BoundingBox const box;
  ChebyshevBasis<N> basis;
  ChebyshevQuadrature<N, true> quad;
  ChebyshevTransform<N, true> transf;
  ChebyshevDerivatives<N, true> operators;

 public:
  Vector B;
  Vector A;

  Matrix Grad;
  Matrix Curl;
  Matrix Div;

  Matrix Stiff;
  Vector RHS;

 private:
  MatrixDecomp *psolver;
  Vector s1, s2;  // scratch space

 public:
  bool IsGradInitialized() const { return Grad_init; }
  bool IsCurlInitialized() const { return Curl_init; }
  bool IsDivInitialized() const { return Div_init; }
  bool IsStiffInitialized() const { return Stiff_init; }

 private:
  bool Grad_init;
  bool Curl_init;
  bool Div_init;
  bool Stiff_init;
};

#endif