#include "config.hpp"

class Clock {
public:
  void Tick();
  void Tock();
  Real Elapsed();

private:
  double mtick;
  double mtock;
};
