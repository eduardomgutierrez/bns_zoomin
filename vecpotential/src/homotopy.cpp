#include <cstdio>
#include <cstring>
#include <iostream>
#include <list>
#include <string>
#include <tuple>

#include "clock.hpp"
#include "vecpotential.hpp"

using namespace std;

#ifndef NCHEBY
#define NCHEBY (63)
#endif

#ifndef NQUAD
#define NQUAD (12)
#endif

#ifndef NINTERP
#define NINTERP (4)
#endif

#ifndef FILTER
#define FILTER (false)
#endif

#ifndef CALC_ERROR
#define CALC_ERROR (false)
#endif

int main(int argc, char **argv) {
  // 1st step: parse CLI
  FILE *pinput = NULL;
  if (argc < 2 || strcmp(argv[1], "-h") == 0 ||
      strcmp(argv[1], "--help") == 0) {
    printf("Usage: %s input.txt\n", argv[0]);
    puts("The input file format is");
    puts("extent: ax ay az");
    puts("center: cx cy cz");
    puts("bns.mhd_w_bcc.00000.bin bns.avec.000000.bin bns.bvec.000000.bin");
    puts("bns.mhd_w_bcc.00001.bin bns.avec.000001.bin bns.bvec.000001.bin");
    puts("...");
    exit(0);
  } else {
    pinput = fopen(argv[1], "r");
    if (NULL == pinput) {
      fprintf(stderr, "Could not open input file: \"%s\"\n", argv[1]);
      exit(1);
    }
  }

  // 2nd step: read input file
  Real ax, ay, az;
  Real cx, cy, cz;
  int count = fscanf(pinput, "extent: %lf %lf %lf\n", &ax, &ay, &az);
  if (count != 3) {
    fprintf(stderr, "Could not read grid extent from \"%s\"\n", argv[1]);
    exit(1);
  }
  count = fscanf(pinput, "center: %lf %lf %lf\n", &cx, &cy, &cz);
  if (count != 3) {
    fprintf(stderr, "Could not read grid center from \"%s\"\n", argv[1]);
    exit(1);
  }
  list<tuple<string, string>> file_names;
  char line[BUFSIZ], linecp[BUFSIZ];
  while (fgets(line, BUFSIZ, pinput) != NULL) {
    bool fail = false;
    memcpy(linecp, line, BUFSIZ);
    string ifname, ofname;
    char *token;

    token = strtok(linecp, " ");
    if (token == NULL) fail = true;
    ifname = token;

    token = strtok(NULL, "\n");
    if (token == NULL) fail = true;
    ofname = token;

    if (fail) {
      fprintf(stderr, "Could not parse line \"\%s\"\n", line);
      exit(1);
    } else {
      file_names.push_back(make_tuple(ifname, ofname));
    }
  }

  // 3rd step: print back options
  puts("VecPotential");
  print_line();
  printf("extent: %g %g %g\n", ax, ay, az);
  printf("center: %g %g %g\n", cx, cy, cz);
  for (auto t : file_names) {
    cout << get<0>(t) << " " << get<1>(t) << endl;
  }
  print_line();

  // 4th step: initialize solver
  BoundingBox box{ax, ay, az, cx, cy, cz};
  Clock clock;
  cout << "Initializing solver..." << flush;
  clock.Tick();
  VecPotentialSolver<NCHEBY, NINTERP> solver(box);
#if CALC_ERROR
  solver.InitCurl();
#endif
  clock.Tock();
  cout << "done! (" << clock.Elapsed() << " s)" << endl << flush;

  // 5th step: solve and output the data
  clock.Tick();
  for (auto &pair : file_names) {
    VecPotentialSolver<NCHEBY, NINTERP>::MetaData md =
        solver.ReadVecField(get<0>(pair).c_str(), solver.B, "bcc1");
    if (FILTER) solver.Filter(solver.B);
    solver.Integrate(NQUAD);

    solver.DumpVecField(get<1>(pair).c_str(), solver.A, "avec", md.cycle,
                        md.time);

#if CALC_ERROR
    Vector B_new = solver.Curl * solver.A;
    Vector B_err = B_new - solver.B;
    Real err = B_err.lpNorm<Eigen::Infinity>();
    cout << get<0>(pair) << " error    : " << err << endl;
#else
    cout << get<0>(pair) << endl;
#endif

    clock.Tock();
    cout << "elapsed : " << clock.Elapsed() << " sec" << endl;

    print_line();
  }

  fclose(pinput);
}
