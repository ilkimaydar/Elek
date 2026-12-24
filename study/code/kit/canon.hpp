// Definition of every descriptor: IEEE binary64, elements in ascending atomic number, no contraction.
#pragma once
#include <cstdint>
#include <vector>
enum Stat { WMEAN=0, WSTD, WCV, AVGDEV, MODE, WGMEAN, WENTROPY, WRANGE,     // depend on the amounts
            SMIN=8, SMAX, SRANGE, SMEAN, SGMEAN, SENTROPY, SSTD,             // depend on the element set only
            MIXENT=15, NELEM=16 };                                           // depend on the amounts only
constexpr int MAXM = 8, NZ = 128;
struct Cand { int m = 0; int Z[MAXM]; int w[MAXM]; };
struct Table { int np = 0; std::vector<double> v; double at(int p, int z) const { return v[size_t(p) * NZ + z]; } };
struct Con { int stat, prop; double lo, hi; };
void canon_sort(Cand& c);
double canon(const Table& t, int stat, int prop, const Cand& sorted);
bool canon_all(const Table& t, const Con* q, int k, const Cand& sorted);
