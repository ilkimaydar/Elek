#include "canon.hpp"
#include <cmath>
void canon_sort(Cand& c) {
  for (int i = 1; i < c.m; i++) for (int j = i; j > 0 && c.Z[j-1] > c.Z[j]; j--) {
    int z = c.Z[j]; c.Z[j] = c.Z[j-1]; c.Z[j-1] = z; int w = c.w[j]; c.w[j] = c.w[j-1]; c.w[j-1] = w; }
}
double canon(const Table& t, int stat, int prop, const Cand& c) {
  const int m = c.m; double y[MAXM], w[MAXM], W = 0;
  const bool ones = stat >= SMIN && stat <= SSTD;
  for (int i = 0; i < m; i++) { y[i] = prop >= 0 ? t.at(prop, c.Z[i]) : 0; w[i] = ones ? 1.0 : c.w[i]; W += w[i]; }
  switch (stat) {
    case WMEAN: case SMEAN: { double s = 0; for (int i = 0; i < m; i++) s += w[i]*y[i]; return s/W; }
    case WSTD: case SSTD: case WCV: case AVGDEV: {
      double s = 0; for (int i = 0; i < m; i++) s += w[i]*y[i]; double mu = s/W, v = 0;
      if (stat == AVGDEV) { for (int i = 0; i < m; i++) v += w[i]*std::fabs(y[i]-mu); return v/W; }
      for (int i = 0; i < m; i++) v += w[i]*(y[i]-mu)*(y[i]-mu);
      v = std::sqrt(v/W); return stat == WCV ? v/mu : v; }
    case MODE: { double mw = 0, r = INFINITY; for (int i = 0; i < m; i++) if (w[i] > mw) mw = w[i];
      for (int i = 0; i < m; i++) if (w[i] == mw && y[i] < r) r = y[i]; return r; }
    case WGMEAN: case SGMEAN: { double s = 0; for (int i = 0; i < m; i++) s += w[i]*std::log(y[i]); return std::exp(s/W); }
    case WENTROPY: case SENTROPY: { double s = 0, h = 0; for (int i = 0; i < m; i++) s += w[i]*y[i];
      for (int i = 0; i < m; i++) { double q = w[i]*y[i]/s; h -= q*std::log(q); } return h; }
    case WRANGE: { double a = w[0]*y[0], b = a; for (int i = 1; i < m; i++) { double x = w[i]*y[i]; if (x > a) a = x; if (x < b) b = x; } return (a-b)/W; }
    case SMIN: case SMAX: case SRANGE: { double a = y[0], b = a; for (int i = 1; i < m; i++) { if (y[i] > a) a = y[i]; if (y[i] < b) b = y[i]; }
      return stat == SMIN ? b : stat == SMAX ? a : a-b; }
    case MIXENT: { double h = 0; for (int i = 0; i < m; i++) { double p = w[i]/W; h -= p*std::log(p); } return h; }
    case NELEM: return m;
  }
  return NAN;
}
bool canon_all(const Table& t, const Con* q, int k, const Cand& c) {
  for (int i = 0; i < k; i++) { double v = canon(t, q[i].stat, q[i].prop, c); if (!(v >= q[i].lo && v <= q[i].hi)) return false; }
  return true;
}
