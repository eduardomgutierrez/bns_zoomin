#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

#include "vecpotential.hpp"

using namespace std;

Real Avec(int c, Real x, Real y, Real z) {
  switch (c) {
  case 0:
    return y * y * z;
  case 1:
    return sin(x) * exp(z);
  case 2:
    return y + 2 * x * z;
  default:
    assert(false);
  }
}

Real Bvec(int c, Real x, Real y, Real z) {
  switch (c) {
  case 0:
    return 1 - exp(z) * sin(x);
  case 1:
    return y * y - 2 * z;
  case 2:
    return exp(z) * cos(x) - 2 * y * z;
  default:
    assert(false);
  }
}

template <int N> void test_curl() {
  BoundingBox bbox{M_PI, M_PI, M_PI, 0, 0, 0};
  VecPotentialSolver<N> solver(bbox);
  solver.InitCurl();

  for (int i = 0; i <= N; ++i) {
    for (int j = 0; j <= N; ++j) {
      for (int k = 0; k <= N; ++k) {
        Vec3d r = solver.CollocationPoint(i, j, k);
        for (int c = 0; c < 3; ++c) {
          solver.A(solver.index(c, i, j, k)) = Avec(c, r.x, r.y, r.z);
        }
      }
    }
  }

  solver.B = solver.Curl * solver.A;

  Vec3d err = {0, 0, 0};
  for (int i = 0; i <= N; ++i) {
    for (int j = 0; j <= N; ++j) {
      for (int k = 0; k <= N; ++k) {
        Vec3d r = solver.CollocationPoint(i, j, k);
        err.x = max(err.x, abs(solver.B(solver.index(0, i, j, k)) -
                               Bvec(0, r.x, r.y, r.z)));
        err.y = max(err.y, abs(solver.B(solver.index(1, i, j, k)) -
                               Bvec(1, r.x, r.y, r.z)));
        err.z = max(err.z, abs(solver.B(solver.index(2, i, j, k)) -
                               Bvec(2, r.x, r.y, r.z)));
      }
    }
  }

  cout << N << " " << err.x << " " << err.y << " " << err.z << " "
       << max(err.x, max(err.y, err.z)) << endl;
}

int main(void) {
  cout << "# 1:N 2:err.x 3:err.y 4:err.z 5:err.inf\n";
  cout << scientific;
  test_curl<4>();
  test_curl<6>();
  test_curl<10>();
  test_curl<12>();
  test_curl<14>();
  test_curl<16>();
}