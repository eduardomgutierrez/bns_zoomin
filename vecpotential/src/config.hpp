#ifndef VECPOTENTIAL_MAIN_HPP_
#define VECPOTENTIAL_MAIN_HPP_

typedef double Real;

template<typename T>
inline T pow2(T x) { return x*x; }

template<typename T>
inline T pow3(T x) { return x*pow2(x); }

template<typename T>
inline T pow4(T x) { return x*pow3(x); }

#endif