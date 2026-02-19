#include <algorithm>
#include <iostream>

#include "clock.hpp"
#include "vecpotential.hpp"

#ifndef N
#define N (12)
#endif

#ifndef FILTER
#define FILTER (false)
#endif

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

int main(void) {
  BoundingBox bbox{M_PI, M_PI, M_PI, 0., 0., 0.};

  Clock clock;

  cout << "Initializing solver..." << flush;
  clock.Tick();
  VecPotentialSolver<N> solver(bbox);
  solver.InitCurl();
  solver.InitDiv();
  solver.InitStiff();
  clock.Tock();
  cout << "done! (" << clock.Elapsed() << " s)" << endl << flush;

  cout << "Initializing B field..." << flush;
  clock.Tick();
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
  clock.Tock();
  cout << "done! (" << clock.Elapsed() << " s)" << endl << flush;

  solver.DumpVecField("avec.orig.bin", solver.A, "avec");
  solver.DumpVecField("bvec.orig.bin", solver.B, "bvec");

  {
    Vector B_read{Vector::Zero(3 * solver.ndof)};
    solver.ReadVecField("bvec.orig.bin", B_read);
    Vector D = solver.B - B_read;
    cout << "Error in I/O = " << D.lpNorm<Eigen::Infinity>() << endl;
  }

  cout << "Check div A = " << (solver.Div * solver.A).lpNorm<Eigen::Infinity>() << endl;
  cout << "Check div B = " << (solver.Div * solver.B).lpNorm<Eigen::Infinity>() << endl;

  cout << "Curl error = ";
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
  cout << max(err.x, max(err.y, err.z)) << endl;

  Vector B_old = solver.B;
  if (FILTER) {
    solver.Filter(solver.B);
  }

  cout << "Factorize stiffness matrix..." << flush;
  clock.Tick();
  solver.Factorize();
  clock.Tock();
  cout << "done! (" << clock.Elapsed() << " s)" << endl << flush;

  cout << "Solving least-square problem..." << flush;
  clock.Tick();
  solver.Solve();
  solver.B = solver.Curl * solver.A;
  clock.Tock();
  solver.DumpVecField("avec.new.bin", solver.A, "avec");
  solver.DumpVecField("bvec.new.bin", solver.B, "bvec");
  cout << "done! (" << clock.Elapsed() << " s)" << endl << flush;

  Vector R = solver.Stiff * solver.A - solver.RHS;
  cout << "Residual = " << R.lpNorm<Eigen::Infinity>() << endl;

  cout << "Check div A = " << (solver.Div * solver.A).lpNorm<Eigen::Infinity>()
       << endl;

  Vector D = solver.B - B_old;
  cout << "Error on B = " << D.lpNorm<Eigen::Infinity>() << endl;
}