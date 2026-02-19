#include "clock.hpp"

#include <omp.h>

void Clock::Tick() { mtick = omp_get_wtime(); }

void Clock::Tock() { mtock = omp_get_wtime(); }

Real Clock::Elapsed() {
  return static_cast<Real>(mtock - mtick);
}
