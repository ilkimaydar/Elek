// Enumeration and nested-loop engines. Vector tests run in binary32 with a proven-size error band; candidates inside the band are decided by canon() in binary64.
#include "engine.hpp"
#include "simd.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <stdexcept>
#include <thread>
#include <functional>
#include <type_traits>
#include <unordered_map>
namespace {
constexpr double EPS = 1.0 / (1 << 23); constexpr int CH = 1024; constexpr int NW = CH / VL; constexpr int MAXF = 16;
enum Kind { LIN, STD, CV, ADEV, ENT, WRNG };
struct Form { Kind k; bool ones; int ci; double W; float c = 0, r = 0, d = 0, h2 = 0, l2 = 0, fW = 0, fY0 = 0, iW = 0; double Y0 = 0, lo, hi; double y1[NZ] = {}, y2[NZ] = {}, yr[NZ] = {}; bool band = true; double cost = 1; double slo = 0, shi = 0; };
struct Msk { int stat; double lo, hi; double y[NZ]; int ci; };
struct Pre { double s1, s2; };                         // running sums (WRNG: max, min)
struct Plan {
  const Table* t; std::vector<Con> q; std::vector<Form> fs, fw; std::vector<Msk> ms, mode; std::vector<Con> pat; std::vector<double> qcost; // set forms, amount forms, set masks, mode masks, amount-only
};
void set_cr(Form& f, double lo, double hi) { f.c = float((lo+hi)/2); f.r = float((hi-lo)/2); f.d = float(f.d + 4*EPS*(std::fabs(f.c)+std::fabs(f.r))); }
Form make_form(const Table& t, const Con& c, int ci, const std::vector<int>& U, int m, double Wtot) {
  Form f; f.ci = ci; f.ones = c.stat >= SMIN; f.W = f.ones ? m : Wtot; f.fW = float(f.W); f.iW = float(1/f.W); f.lo = c.lo; f.hi = c.hi; const double W = f.W; double mn = INFINITY, mx = -INFINITY;
  const bool lg = c.stat == WGMEAN || c.stat == SGMEAN;
  for (int z : U) { double y = t.at(c.prop, z); if (!(y == y)) throw std::runtime_error("undefined property value in the element list"); if (lg || c.stat == WENTROPY || c.stat == SENTROPY || c.stat == WCV) if (y <= 0) throw std::runtime_error("statistic needs positive values"); if (lg) y = std::log(y); f.yr[z] = y; mn = std::min(mn, y); mx = std::max(mx, y); }
  const double R = mx-mn;
  switch (c.stat) {
    case WMEAN: case SMEAN: case WGMEAN: case SGMEAN: { f.k = LIN; f.cost = 1; double lo = c.lo, hi = c.hi; if (lg) { lo = lo > 0 ? std::log(lo) : -INFINITY; hi = hi > 0 ? std::log(hi) : -INFINITY; f.lo = lo; f.hi = hi; }
      bool integer = !lg; for (int z : U) integer &= f.yr[z] == std::floor(f.yr[z]) && std::fabs(f.yr[z])*W < (1 << 20);
      f.Y0 = integer ? std::floor((mn+mx)/2) : (mn+mx)/2; double M = 0; for (int z : U) { f.y1[z] = f.yr[z]-f.Y0; M = std::max(M, std::fabs(f.y1[z])); }
      if (integer) { double a = std::floor(mn*W)-2, b = std::ceil(mx*W)+2; if (lo > a/W) a = std::floor(lo*W)-2; if (hi < b/W) b = std::ceil(hi*W)+2; while (a/W < lo) a++; while (b/W > hi) b--; f.slo = a-.25; f.shi = b+.25; f.band = false; f.d = 0; a -= W*f.Y0; b -= W*f.Y0; f.c = float((a+b)/2); f.r = a > b ? -1.f : float((b-a)/2+.25); }
      else { f.slo = lo*W; f.shi = hi*W; double pad = 0.01*W*R+1e-3*W*(std::fabs(mn)+std::fabs(mx))+1e-30; double a = W*(mn-f.Y0)-pad, b = W*(mx-f.Y0)+pad; a = std::max(a, std::min(b, W*(lo-f.Y0))); b = std::min(b, std::max(a, W*(hi-f.Y0))); if (lo > mx+R*0.01 || hi < mn-R*0.01 || lo > hi) { f.c = 0; f.r = -1; f.band = false; f.d = 0; }
        else { f.d = float((m+4)*EPS*W*M*1.01); set_cr(f, a, b); } } break; }
    case WSTD: case SSTD: case WCV: { f.k = c.stat == WCV ? CV : STD; f.cost = 2; f.Y0 = (mn+mx)/2; double M = 1e-300; for (int z : U) { f.y1[z] = f.yr[z]-f.Y0; f.y2[z] = f.y1[z]*f.y1[z]; M = std::max(M, std::fabs(f.y1[z])); }
      const double B = W*W*M*M; f.d = float((2*m+10)*EPS*B); double lo = std::max(c.lo, 0.0), hi = std::max(c.hi, 0.0);
      if (c.stat == WCV) { f.cost = 2.5; f.fY0 = float(W*f.Y0); double S = W*(std::fabs(f.Y0)+M), cap = R/std::min(std::fabs(mn), std::fabs(mx))+1; hi = std::min(hi, cap); if (lo > cap) lo = cap; f.h2 = float(hi*hi*(1+1e-9)); f.l2 = float(lo*lo); if (c.lo <= 0) f.l2 = -1; f.d = float(f.d + 16*EPS*std::max(hi*hi, 1e-30)*S*S); if (c.hi < 0) f.h2 = -1; }
      else { double a = c.lo <= 0 ? -0.1*B : lo*lo*W*W, b = hi*hi*W*W; b = std::min(b, 1.1*B); if (c.hi < 0) { f.c = 0; f.r = -1; f.d = 0; f.band = false; } else { a = std::min(a, 1.2*B); if (a > b) { if (c.lo <= c.hi) b = a; } set_cr(f, a, b); if (c.lo > c.hi) { f.r = -1; f.d = 0; f.band = false; } } } break; }
    case AVGDEV: { f.k = ADEV; f.cost = 1+m; f.Y0 = (mn+mx)/2; double M = 0; for (int z : U) { f.y1[z] = f.yr[z]-f.Y0; M = std::max(M, std::fabs(f.y1[z])); } double pad = 0.01*W*M+1e-30, a = std::min(std::max(c.lo*W, -pad), 2*W*M+2*pad), b = std::min(c.hi*W, 2*W*M+pad); if (c.lo > c.hi || c.hi < 0) { f.r = -1; f.band = false; } else { f.d = float((4*m+12)*EPS*W*M*2); if (b < a) b = a; set_cr(f, a, b); } break; }
    case WENTROPY: case SENTROPY: { f.k = ENT; f.cost = 5; double ml = 0; for (int z : U) { double y = f.yr[z]/mx; f.y1[z] = y; f.y2[z] = y*std::log(y); ml = std::max(ml, std::fabs(std::log(y))); }
      double a = std::max(c.lo, -0.1), b = std::min(c.hi, std::log(double(m))+0.1); a = std::min(a, std::log(double(m))+0.2); if (c.lo > c.hi || b < 0) { f.r = -1; f.band = false; } else { f.d = float(2*(m+8)*EPS*(std::log(W)+ml+3)); if (b < a) b = a; set_cr(f, a, b); } break; }
    case WRANGE: { f.k = WRNG; f.cost = 1.2; double M = 0; for (int z : U) { f.y1[z] = f.yr[z]; M = std::max(M, std::fabs(f.yr[z])); } double pad = 0.01*W*M+1e-30, a = std::min(std::max(c.lo*W, -pad), 2*W*M+2*pad), b = std::min(c.hi*W, 2*W*M+pad); if (c.lo > c.hi || c.hi < 0) { f.r = -1; f.band = false; } else { f.d = float(8*EPS*W*M); if (b < a) b = a; set_cr(f, a, b); } break; }
  }
  return f;
}
static const std::array<double,256> NLN = [] { std::array<double,256> a{}; for (int i = 2; i < 256; i++) a[i] = i*std::log(double(i)); return a; }();
inline void pre0(const Form& f, Pre& p) { if (f.k == WRNG) { p.s1 = -INFINITY; p.s2 = INFINITY; } else p.s1 = p.s2 = 0; }
inline void addslot(const Form& f, const Pre& a, Pre& b, int z, int n) {
  switch (f.k) { case LIN: case ADEV: b.s1 = a.s1+n*f.y1[z]; b.s2 = 0; break; case STD: case CV: b.s1 = a.s1+n*f.y1[z]; b.s2 = a.s2+n*f.y2[z]; break;
    case ENT: b.s1 = a.s1+n*f.y1[z]; b.s2 = a.s2+n*f.y2[z]+NLN[n]*f.y1[z]; break; case WRNG: { double x = n*f.y1[z]; b.s1 = std::max(a.s1, x); b.s2 = std::min(a.s2, x); } } }
// values of the last slot over its element list
struct Last { alignas(64) float a[80], b[80], y[80]; float n; };
void make_last(const Form& f, const std::vector<int>& l, int n, Last& L) { memset(&L, 0, sizeof L); L.n = float(n); double ln = n > 1 ? n*std::log(double(n)) : 0;
  for (size_t i = 0; i < 80; i++) { int z = l[std::min(i, l.size()-1)]; L.a[i] = float(n*f.y1[z]); L.y[i] = float(f.y1[z]); L.b[i] = float(f.k == ENT ? n*f.y2[z]+ln*f.y1[z] : n*f.y2[z]); } }
inline void band(V v, const Form& f, unsigned& in, unsigned& am) { V x = vabs(sub(v, s1(f.c))); in = le(x, s1(f.r+f.d)); am = f.band ? gt(x, s1(f.r-f.d)) : 0; }
inline void cvtest(V s1_, V s2_, const Form& f, unsigned& in, unsigned& am) { V vv = fms_(s1(f.fW), s2_, mul(s1_, s1_)), S = add(s1_, s1(f.fY0)), T = mul(S, S); in = VALL; am = 0;
  { V h = sub(vv, mul(s1(f.h2), T)); in &= le(h, s1(f.d)); am |= gt(h, s1(-f.d)); } if (f.l2 >= 0) { V h = sub(mul(s1(f.l2), T), vv); in &= le(h, s1(f.d)); am |= gt(h, s1(-f.d)); } }
inline V stdval(V a, V b, const Form& f) { return fms_(s1(f.fW), b, mul(a, a)); }
// vector over the last slot's element list; returns surviving mask, adds uncertain ones to amb
u64 eval_last(const Form& f, const Last& L, const Pre& p, const int* Z, const int* w, int np, int n, u64 in, u64& amb) {
  u64 out = 0, am = 0; const V p1 = s1(float(p.s1)), p2 = s1(float(p.s2));
  for (int g = 0; g*VL < n; g++) { unsigned k = unsigned(in >> (g*VL)) & VALL; if (!k) continue; unsigned i, a; const V x = ld(L.a+g*VL);
    switch (f.k) {
      case LIN: band(add(x, p1), f, i, a); break;
      case STD: band(stdval(add(x, p1), add(ld(L.b+g*VL), p2), f), f, i, a); break;
      case CV: cvtest(add(x, p1), add(ld(L.b+g*VL), p2), f, i, a); break;
      case ENT: { V S = add(x, p1); band(sub(vlog(S), dv(add(ld(L.b+g*VL), p2), S)), f, i, a); break; }
      case WRNG: band(sub(vmx(x, p1), vmn(x, p2)), f, i, a); break;
      default: { V mu = mul(add(x, p1), s1(f.iW)), D = mul(s1(L.n), vabs(sub(ld(L.y+g*VL), mu))); for (int j = 0; j < np; j++) D = fma_(s1(float(w[j])), vabs(sub(s1(float(f.y1[Z[j]])), mu)), D); band(D, f, i, a); } }
    i &= k; out |= u64(i) << (g*VL); am |= u64(i & a) << (g*VL); }
  amb |= am; amb &= out; return out;
}
struct MRun { double mn = INFINITY, mx = -INFINITY; };
u64 mask_last(const Msk& c, const MRun& r, const std::vector<double>& y, u64 in) { u64 o = 0; const int n = y.size();
  for (int i = 0; i < n; i++) { double v = c.stat == SMIN || c.stat == MODE ? std::min(r.mn, y[i]) : c.stat == SMAX ? std::max(r.mx, y[i]) : std::max(r.mx, y[i])-std::min(r.mn, y[i]); o |= u64(v >= c.lo && v <= c.hi) << i; } return o & in; }

struct Out { u64 count = 0, sum = 0, xr = 0, recheck = 0, tested = 0; std::vector<u64> ids; int mode; bool trunc = false; void id(u64 x) { u64 h = mix64(x); sum += h; xr ^= h; if (mode == IDS) { if (ids.size() < 50000000) ids.push_back(x); else trunc = true; } } };

struct Bnd { double lo, hi; }; // bounds of the divisor-scaled statistic: compare with f.lo, f.hi
inline bool prune(const Form& f, Bnd b) { double s = 1e-9*(std::fabs(b.lo)+std::fabs(b.hi)+1e-300)+1e-12*std::fabs(f.Y0); return b.lo-s > f.hi || b.hi+s < f.lo; }
inline bool inside(const Form& f, Bnd b) { double s = 1e-9*(std::fabs(b.lo)+std::fabs(b.hi)+1e-300)+1e-12*std::fabs(f.Y0); return b.lo-s >= f.lo && b.hi+s <= f.hi; }
// all amounts of a fixed element set: every amount >= 1
Bnd set_bound(const Form& f, const int* Z, int m, int W) { double a = INFINITY, b = -INFINITY, s = 0; for (int i = 0; i < m; i++) { double y = f.yr[Z[i]]; a = std::min(a, y); b = std::max(b, y); s += y; } const double R = b-a, dW = W;
  switch (f.k) { case LIN: return {(s+(W-m)*a)/dW, (s+(W-m)*b)/dW}; case STD: return {R/std::sqrt(2*dW), R/2}; case ADEV: return {R/dW, R/2};
    case CV: { double lm = (s+(W-m)*a)/dW, hm = (s+(W-m)*b)/dW; return {R/std::sqrt(2*dW)/hm, R/2/lm}; } case ENT: return {0, std::log(double(m))}; default: return {0, std::max(0.0, (W-m+1)*b-a)/dW}; } }

// ---------------------------------------------------------------- grid spaces
struct GridRun {
  Grid& G; const Plan& P; int method; std::vector<int> el; bool perm; int L, m; u64 npat = 0; int nf, nset;
  std::vector<float> g[MAXM], gl[MAXM]; std::vector<char> nearp; std::vector<uint32_t> oi; std::vector<std::pair<u64,int>> grp; // pattern groups with equal set of largest amounts
  u64 push = ~0ull; std::vector<double> sufmin[MAXF], sufmax[MAXF]; std::vector<double> ssm[MAXF], ssM[MAXF]; std::vector<const Form*> bf; std::vector<std::vector<double>> my; std::vector<Last> sl; std::vector<double> modey; bool nl; bool dead = false; bool resid_pat;
  std::vector<double> msmin, msmax;
  GridRun(Grid& G_, const Plan& P_, int meth) : G(G_), P(P_), method(meth), el(G_.el), perm(false), L(G_.el.size()), m(G_.m) {
    nl = method != 0; nf = P.fw.size(); nset = P.fs.size(); resid_pat = !P.pat.empty() || !P.mode.empty();
    if (nl) { // push single-element conditions down and order the list by the property of the cheapest selective range condition
      std::vector<int> e2; for (int z : el) { bool ok = true; for (auto& c : P.ms) { if (c.stat == SMIN && c.y[z] < c.lo) ok = false; if (c.stat == SMAX && c.y[z] > c.hi) ok = false; } for (auto& c : P.mode) (void)c; if (ok) e2.push_back(z); } el = e2; L = el.size(); if (L < m) { dead = true; return; }
      const double* key = nullptr; double best = INFINITY; auto upd = [&](const double* y, int ci) { if (P.qcost[ci] < best) { best = P.qcost[ci]; key = y; } };
      for (auto& f : P.fs) if (f.k == LIN) upd(f.yr, f.ci); for (auto& f : P.fw) if (f.k == LIN) upd(f.yr, f.ci);
      if (!key) for (auto* v : {&P.fs, &P.fw}) for (auto& f : *v) if (f.k == STD || f.k == CV || f.k == ADEV) upd(f.yr, f.ci);
      if (!key) for (auto& c : P.ms) { key = c.y; break; }
      if (key) std::stable_sort(el.begin(), el.end(), [&](int a, int b) { return key[a] < key[b]; }); perm = true; }
    for (auto& f : P.fs) bf.push_back(&f); for (auto& f : P.fw) bf.push_back(&f);
    if (nl) for (size_t k = 0; k < bf.size(); k++) { auto& f = *bf[k]; sufmin[k].assign(L+1, INFINITY); sufmax[k].assign(L+1, -INFINITY); ssm[k].assign((L+1)*(m+1), INFINITY); ssM[k].assign((L+1)*(m+1), -INFINITY);
      for (int i = L; i >= 0; i--) { std::vector<double> v; for (int j = i; j < L; j++) v.push_back(f.yr[el[j]]); std::sort(v.begin(), v.end()); if (!v.empty()) { sufmin[k][i] = v[0]; sufmax[k][i] = v.back(); } double a = 0, b = 0; ssm[k][i*(m+1)] = ssM[k][i*(m+1)] = 0; for (int r = 1; r <= m && r <= (int)v.size(); r++) { a += v[r-1]; b += v[v.size()-r]; ssm[k][i*(m+1)+r] = a; ssM[k][i*(m+1)+r] = b; } } }
    for (auto& c : P.ms) { std::vector<double> y; for (int z : el) y.push_back(c.y[z]); my.push_back(y); }
    for (auto& f : P.fs) { sl.emplace_back(); make_last(f, el, 1, sl.back()); }
    build_pat();
  }
  void build_pat() { std::vector<uint32_t> keep; std::vector<int> am; const bool md = !P.mode.empty(), ent = std::any_of(P.fw.begin(), P.fw.end(), [](const Form& f) { return f.k == ENT; });
    keep.reserve(G.np); Cand c; c.m = m; for (int i = 0; i < m; i++) c.Z[i] = i+1;
    if (P.pat.empty()) for (u64 i = 0; i < G.np; i++) keep.push_back(i);
    else for (u64 i = 0; i < G.np; i++) { for (int j = 0; j < m; j++) c.w[j] = G.pat[j][i]; Cand d = c; bool ok = true; char nr = 0; for (auto& q : P.pat) { // mixing entropy: summed in slot order; the value near a limit is decided per candidate only through canon of sorted amounts
          double v = canon(*P.t, q.stat, -1, d); ok &= v >= q.lo-1e-12 && v <= q.hi+1e-12; nr |= std::fabs(v-q.lo) < 1e-12 || std::fabs(v-q.hi) < 1e-12; } if (ok) { keep.push_back(i); if (nr) { if (nearp.empty()) nearp.assign(G.np, 0); nearp[i] = 1; } } }
    if (md) { am.resize(keep.size()); std::vector<std::pair<int,uint32_t>> o; for (uint32_t i : keep) { int mx = 0, a = 0; for (int j = 0; j < m; j++) mx = std::max<int>(mx, G.pat[j][i]); for (int j = 0; j < m; j++) a |= (G.pat[j][i] == mx) << j; o.push_back({a, i}); } std::sort(o.begin(), o.end()); for (size_t i = 0; i < o.size(); i++) { keep[i] = o[i].second; if (!i || o[i].first != o[i-1].first) grp.push_back({i, o[i].first}); } }
    else grp.push_back({0, 0});
    npat = keep.size(); oi = keep; for (int j = 0; j < m; j++) { g[j].assign(npat+16, 0); if (ent) gl[j].assign(npat+16, 0); for (u64 i = 0; i < npat; i++) { int w = G.pat[j][keep[i]]; g[j][i] = w; if (ent) gl[j][i] = w > 1 ? float(w*std::log(double(w))) : 0.f; } } }
  struct Work { GridRun& R; Out o; int ix[MAXM], Z[MAXM]; Pre ps[MAXM+1][MAXF]; std::vector<MRun> mr[MAXM+1]; double sy[MAXM+1][MAXF], mn[MAXM+1][MAXF], mx[MAXM+1][MAXF];
    std::vector<float> cA[MAXF], cB[MAXF]; unsigned cvalid = 0; bool cache; std::vector<float> pa[MAXF], pb[MAXF]; double t1 = 0, t2 = 0;
    int pick = 0; int pilots = 0; std::vector<std::pair<std::array<int,MAXM>,unsigned>> pend; double pt[2] = {0, 0};
    Work(GridRun& r) : R(r) { for (auto& v : mr) v.resize(r.P.ms.size()); for (int k = 0; k < r.nset; k++) pre0(r.P.fs[k], ps[0][k]); cache = r.m >= 3 && r.npat <= 65536; for (int k = 0; k < r.nf; k++) { pa[k].resize(CH+16); pb[k].resize(CH+16); if (cache) { cA[k].resize(r.npat+16); cB[k].resize(r.npat+16); } else { cA[k].resize(CH+16); cB[k].resize(CH+16); } } }
    bool push(int lev, int i) { ix[lev] = i; Z[lev] = R.el[i]; const int z = Z[lev]; for (int k = 0; k < R.nset; k++) addslot(R.P.fs[k], ps[lev][k], ps[lev+1][k], z, 1); for (size_t k = 0; k < R.P.ms.size(); k++) { double y = R.P.ms[k].y[z]; mr[lev+1][k].mn = std::min(mr[lev][k].mn, y); mr[lev+1][k].mx = std::max(mr[lev][k].mx, y); }
      if (lev == R.m-3) cvalid = 0; if (!R.nl) return true;
      const int c = lev+1, rest = R.m-c, W = R.G.W; // bounds over every completion of the element set and every amount vector
      for (size_t k = 0; k < R.bf.size(); k++) { const Form& f = *R.bf[k]; double y = f.yr[z]; sy[c][k] = (lev ? sy[lev][k] : 0)+y; mn[c][k] = lev ? std::min(mn[lev][k], y) : y; mx[c][k] = lev ? std::max(mx[lev][k], y) : y; double a = std::min(mn[c][k], R.sufmin[k][i+1]), b = std::max(mx[c][k], R.sufmax[k][i+1]), Rg = mx[c][k]-mn[c][k], Rm = b-a, dW = f.W;
        if (f.k == LIN) { const int ex = f.ones ? 0 : W-R.m; Bnd bd{(sy[c][k]+R.ssm[k][(i+1)*(R.m+1)+rest]+ex*a)/dW, (sy[c][k]+R.ssM[k][(i+1)*(R.m+1)+rest]+ex*b)/dW}; if (prune(f, bd)) return false; }
        else if (f.k == STD) { if (prune(f, {Rg/std::sqrt(2*dW), Rm/2})) return false; } else if (f.k == ADEV) { if (prune(f, {Rg/dW, Rm/2})) return false; } else if (f.k == CV) { if (prune(f, {Rg/std::sqrt(2*dW)/b, Rm/2/a})) return false; } }
      for (size_t k = 0; k < R.P.ms.size(); k++) { auto& q = R.P.ms[k]; auto& r = mr[c][k]; if (q.stat == SRANGE && r.mx-r.mn > q.hi) return false; if (q.stat == SMIN && r.mn < q.lo) return false; if (q.stat == SMAX && r.mx > q.hi) return false; }
      return true; }
    struct Item { int zi; u64 mask; unsigned act; u64 base; }; std::vector<Item> items;
    void flush() { if (items.empty()) return; int me = R.method == 3 ? pick : R.method; bool anylin = false; for (auto& t : items) for (int k = 0; k < R.nf; k++) anylin |= (t.act >> k & 1) && R.P.fw[k].k == LIN; const bool pilot = R.method == 3 && !me && anylin; bool iv = pilot ? pilots & 1 : me == 2; auto t0 = std::chrono::steady_clock::now(); u64 n = 0; const int l = R.m-1;
      if (iv) for (auto& t : items) { Z[l-1] = t.zi; bool lin = false; for (int k = 0; k < R.nf; k++) lin |= (t.act >> k & 1) && R.P.fw[k].k == LIN; if (lin) for (u64 a = t.mask; a; a &= a-1) { interval(__builtin_ctzll(a), t.act); n++; } else process(t.mask, t.act, t.base); }
      else { for (size_t gi = 0; gi < R.grp.size(); gi++) { const u64 ga = R.grp[gi].first, gb = gi+1 < R.grp.size() ? R.grp[gi+1].first : R.npat; for (u64 g0 = ga; g0 < gb; g0 += CH) { cvalid = 0; for (auto& t : items) { Z[l-1] = t.zi; process(t.mask, t.act, t.base, gi, g0); } } } for (auto& t : items) n += __builtin_popcountll(t.mask); }
      cvalid = 0; items.clear(); if (pilot) { pt[iv] += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); pn[iv] += n; if (++pilots >= 8) pick = pt[1]/pn[1] < pt[0]/pn[0] ? 2 : 1; } }
    void rec(int lev, int from) { rec_(lev, from); if (!cache && lev == std::max(1, R.m-2)) flush(); }
    void rec_(int lev, int from) { if (lev == R.m-1) { leaf(); return; } for (int i = from; i <= R.L-(R.m-lev); i++) if (push(lev, i)) rec(lev+1, i+1); }
    void cand(int last, u64 gi, Cand& c) { c.m = R.m; for (int j = 0; j < R.m-1; j++) { c.Z[j] = Z[j]; c.w[j] = R.G.pat[j][gi]; } c.Z[R.m-1] = R.el[last]; c.w[R.m-1] = R.G.pat[R.m-1][gi]; }
    bool check(const Cand& c0) { o.recheck++; Cand c = c0; canon_sort(c); return canon_all(*R.P.t, R.P.q.data(), R.P.q.size(), c); }
    void leaf() { const int m = R.m, l = m-1, L = R.L, first = ix[l-1]+1; u64 mask = L == 64 ? ~0ull : (1ull << L)-1; mask &= first >= 64 ? 0 : ~0ull << first; o.tested += __builtin_popcountll(mask)*R.npat;
      for (size_t k = 0; k < R.P.ms.size() && mask; k++) mask = mask_last(R.P.ms[k], mr[l][k], R.my[k], mask);
      u64 amb = 0; int one[MAXM]; for (int& x : one) x = 1; for (int k = 0; k < R.nset && mask; k++) { mask = eval_last(R.P.fs[k], R.sl[k], ps[l][k], Z, one, l, L, mask, amb); }
      for (u64 a = amb & mask; a; a &= a-1) { int e = __builtin_ctzll(a); Cand c; cand(e, 0, c); canon_sort(c); o.recheck++; for (auto& f : R.P.fs) { auto& q = R.P.q[f.ci]; double v = canon(*R.P.t, q.stat, q.prop, c); if (!(v >= q.lo && v <= q.hi)) { mask &= ~(1ull << e); break; } } }
      if (!mask) return; u64 base = 0; if (!R.perm && o.mode) { int t[MAXM]; memcpy(t, ix, sizeof t); t[l] = first; base = Grid::comb_rank(L, m, t)-first; }
      if (!R.nl) { if (cache || !R.nf) process(mask, (1u << R.nf)-1, base); else items.push_back({Z[l-1], mask, (1u << R.nf)-1, base}); return; }
      // per last element: drop conditions that hold for every amount vector, skip sets that cannot match
      unsigned act[64]; u64 left = mask; for (u64 a = mask; a; a &= a-1) { int e = __builtin_ctzll(a); Z[l] = R.el[e]; act[e] = 0; bool ok = true; for (int k = 0; k < R.nf; k++) { Bnd b = set_bound(R.P.fw[k], Z, m, R.G.W); if (prune(R.P.fw[k], b)) { ok = false; break; } if (!inside(R.P.fw[k], b)) act[e] |= 1u << k; } if (!ok) left &= ~(1ull << e); }
      while (left) { int e = __builtin_ctzll(left); u64 grp = 0; for (u64 a = left; a; a &= a-1) { int x = __builtin_ctzll(a); if (act[x] == act[e]) grp |= 1ull << x; } left &= ~grp; dispatch(grp, act[e], base); } }
    void dispatch(u64 mask, unsigned act, u64 base) { bool lin = false; for (int k = 0; k < R.nf; k++) if (act >> k & 1 && R.P.fw[k].k == LIN) lin = true;
      int me = R.method; if (!cache && (act || !R.P.mode.empty() || !R.nearp.empty())) { items.push_back({Z[R.m-2], mask, act, base}); return; } if (me == 1 || !lin) { process(mask, act, base); return; } if (me == 2 || pick == 2) { for (; mask; mask &= mask-1) interval(__builtin_ctzll(mask), act); return; } if (pick == 1) { process(mask, act, base); return; }
      // pilot: the first sets are done by the two leaf methods in turn, timed per set
      auto t0 = std::chrono::steady_clock::now(); int n = __builtin_popcountll(mask); bool iv = pilots & 1; if (iv) for (u64 a = mask; a; a &= a-1) interval(__builtin_ctzll(a), act); else process(mask, act, base);
      pt[iv] += std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); pn[iv] += n; if (++pilots >= 64) pick = pt[1]/pn[1] < pt[0]/pn[0] ? 2 : 1; }
    double pn[2] = {0, 0};
    const float* fillA(int k, u64 g0, int n, bool) { const Form& f = R.P.fw[k]; const int l = R.m-1; float *A = pa[k].data(), *B = pb[k].data(); const bool two = f.k == STD || f.k == CV || f.k == ENT; 
      auto acc = [&](float* a, float* b, u64 g0, int n, int j0, int j1, bool init) { for (int j = j0; j < j1; j++) { const float* gj = R.g[j].data()+g0; const V y = s1(float(f.y1[Z[j]])), y2 = s1(float(f.y2[Z[j]])); const bool st0 = init && j == j0;
          if (f.k == WRNG) for (int i = 0; i < n; i += VL) { V x = mul(ld(gj+i), y); st(a+i, st0 ? x : vmx(ld(a+i), x)); st(b+i, st0 ? x : vmn(ld(b+i), x)); }
          else if (f.k == ENT) { const float* lj = R.gl[j].data()+g0; for (int i = 0; i < n; i += VL) { V w = ld(gj+i), x = mul(w, y), x2 = fma_(w, y2, mul(ld(lj+i), y)); st(a+i, st0 ? x : add(ld(a+i), x)); st(b+i, st0 ? x2 : add(ld(b+i), x2)); } }
          else for (int i = 0; i < n; i += VL) { V w = ld(gj+i); st(a+i, st0 ? mul(w, y) : fma_(w, y, ld(a+i))); if (two) st(b+i, st0 ? mul(w, y2) : fma_(w, y2, ld(b+i))); } } };
      if (cache) { if (!(cvalid >> k & 1)) { for (u64 q = 0; q < R.npat; q += CH) acc(cA[k].data()+q, cB[k].data()+q, q, std::min<u64>(CH, R.npat-q), 0, l-1, true); cvalid |= 1u << k; }
        memcpy(A, cA[k].data()+g0, n*4); if (two || f.k == WRNG) memcpy(B, cB[k].data()+g0, n*4); acc(A, B, g0, n, l-1, l, false); }
      else if (l >= 2) { if (!(cvalid >> k & 1)) { acc(cA[k].data(), cB[k].data(), g0, n, 0, l-1, true); cvalid |= 1u << k; } memcpy(A, cA[k].data(), n*4); if (two || f.k == WRNG) memcpy(B, cB[k].data(), n*4); acc(A, B, g0, n, l-1, l, false); }
      else acc(A, B, g0, n, 0, l, true); return A; }
    template<int K> bool kern(const Form& f, int k, u64 g0, int n, int z, uint16_t* in, uint16_t* am, bool first) { const int l = R.m-1; const float *gp = R.g[l].data()+g0, *lp = K == ENT ? R.gl[l].data()+g0 : nullptr, *A = pa[k].data(), *B = pb[k].data(); const V y = s1(float(f.y1[z])), y2 = s1(float(f.y2[z])), iW = s1(f.iW); unsigned any = 0; V yy[MAXM]; if (K == ADEV) for (int j = 0; j < l; j++) yy[j] = s1(float(f.y1[Z[j]]));
      for (int i = 0, w = 0; i < n; i += VL, w++) { if (!first && !in[w]) continue; unsigned q, a; const V g = ld(gp+i), s = K == WRNG ? mul(g, y) : fma_(g, y, ld(A+i));
        if (K == LIN) band(s, f, q, a); else if (K == STD) band(stdval(s, fma_(g, y2, ld(B+i)), f), f, q, a); else if (K == CV) cvtest(s, fma_(g, y2, ld(B+i)), f, q, a);
        else if (K == ENT) { V b = fma_(ld(lp+i), y, fma_(g, y2, ld(B+i))); band(sub(vlog(s), dv(b, s)), f, q, a); } else if (K == WRNG) band(sub(vmx(s, ld(A+i)), vmn(s, ld(B+i))), f, q, a);
        else { V mu = mul(s, iW), D = mul(g, vabs(sub(y, mu))); for (int j = 0; j < l; j++) D = fma_(ld(R.g[j].data()+g0+i), vabs(sub(yy[j], mu)), D); band(D, f, q, a); }
        if (first) { in[w] = q; am[w] = q & a; } else { in[w] &= q; am[w] = (am[w] | a) & in[w]; } any |= in[w]; }
      return any; }
    void process(u64 mask, unsigned act, u64 base, int only = -1, u64 og = 0) { const int m = R.m, l = m-1; const u64 np = R.npat; const bool pat = !R.nearp.empty();
      if (!act && R.P.mode.empty() && !pat) { o.count += __builtin_popcountll(mask)*np; if (o.mode) for (u64 a = mask; a; a &= a-1) { int e = __builtin_ctzll(a); for (u64 i = 0; i < np; i++) emit(e, i, base); } return; }
      int fl[MAXF], nfl = 0; for (int k = 0; k < R.nf; k++) if (act >> k & 1) fl[nfl++] = k; uint16_t in[NW+1], am[NW+1];
      for (size_t gi = only < 0 ? 0 : only; gi < (only < 0 ? R.grp.size() : only+1); gi++) { u64 ga = R.grp[gi].first, gb = gi+1 < R.grp.size() ? R.grp[gi+1].first : np; if (only >= 0) { ga = og; gb = std::min(gb, og+CH); } u64 mk = mask; if (!R.P.mode.empty()) { int as = R.grp[gi].second; for (auto& q : R.P.mode) { double pm = INFINITY; for (int j = 0; j < l; j++) if (as >> j & 1) pm = std::min(pm, q.y[Z[j]]); for (u64 a = mk; a; a &= a-1) { int e = __builtin_ctzll(a); double v = as >> l & 1 ? std::min(pm, q.y[R.el[e]]) : pm; if (!(v >= q.lo && v <= q.hi)) mk &= ~(1ull << e); } } if (!mk) continue; }
        for (u64 g0 = ga; g0 < gb; g0 += CH) { if (!cache && only < 0) cvalid = 0; const int n = std::min<u64>(CH, gb-g0), nw = (n+VL-1)/VL; const unsigned tail = n % VL ? (1u << (n % VL))-1 : VALL; unsigned have = 0;
          for (u64 a = mk; a; a &= a-1) { const int e = __builtin_ctzll(a), z = R.el[e]; bool any = true;
            for (int i = 0; i < nfl && any; i++) { const int k = fl[i]; const Form& f = R.P.fw[k]; if (!(have >> k & 1)) { fillA(k, g0, n, true); have |= 1u << k; }
              switch (f.k) { case LIN: any = kern<LIN>(f, k, g0, n, z, in, am, !i); break; case STD: any = kern<STD>(f, k, g0, n, z, in, am, !i); break; case CV: any = kern<CV>(f, k, g0, n, z, in, am, !i); break; case ADEV: any = kern<ADEV>(f, k, g0, n, z, in, am, !i); break; case ENT: any = kern<ENT>(f, k, g0, n, z, in, am, !i); break; case WRNG: any = kern<WRNG>(f, k, g0, n, z, in, am, !i); } 
              if (!i) { in[nw-1] &= tail; am[nw-1] &= tail; } }
            if (!nfl) { for (int w = 0; w < nw; w++) { in[w] = VALL; am[w] = 0; } in[nw-1] = tail; }
            if (!any) continue;
            if (pat) for (int w = 0; w < nw; w++) for (unsigned x = in[w]; x; x &= x-1) { int j = __builtin_ctz(x); if (R.nearp[R.oi[g0+w*VL+j]]) am[w] |= 1u << j; } // amount-only limits within 1e-12
            for (int w = 0; w < nw; w++) { unsigned b = in[w]; if (!b) continue; for (unsigned x = am[w]; x; x &= x-1) { int j = __builtin_ctz(x); Cand c; cand(e, R.oi[g0+w*VL+j], c); if (!check(c)) b &= ~(1u << j); } o.count += __builtin_popcount(b); if (o.mode) for (; b; b &= b-1) emit(e, g0+w*VL+__builtin_ctz(b), base); } } } } }
    void emit(int e, u64 g, u64 base) { if (!R.perm) o.id((base+e)*R.G.np+R.oi[g]); else { Cand c; cand(e, R.oi[g], c); o.id(R.G.rank(c)); } }
    // nested loops over the amounts with bounds; the last two amounts are solved as an interval
    struct IV { const Form* f; double rlo[MAXM+1], rhi[MAXM+1], rs[MAXM+1]; };
    IV iv[MAXF]; int niv, wv[MAXM]; unsigned iact = 0; bool need;
    void interval(int e, unsigned act) { const int m = R.m; iact = act; Z[m-1] = R.el[e]; niv = 0; need = R.resid_pat; for (int k = 0; k < R.nf; k++) if (act >> k & 1) { const Form& f = R.P.fw[k]; if (f.k != LIN) { need = true; continue; } IV& v = iv[niv++]; v.f = &f; v.rlo[m] = INFINITY; v.rhi[m] = -INFINITY; v.rs[m] = 0; for (int j = m-1; j >= 0; j--) { double y = f.yr[Z[j]]; v.rlo[j] = std::min(v.rlo[j+1], y); v.rhi[j] = std::max(v.rhi[j+1], y); v.rs[j] = v.rs[j+1]+y; } }
      double s[MAXF]; for (int i = 0; i < niv; i++) s[i] = 0; irec(0, R.G.W, s, (1u << niv)-1); }
    void irec(int lev, int rem, const double* s, unsigned on) { const int m = R.m, r = m-lev; const double W = R.G.W;
      if (lev) for (int i = 0; i < niv; i++) if (on >> i & 1) { IV& v = iv[i]; Bnd b{(s[i]+v.rs[lev]+(rem-r)*v.rlo[lev])/W, (s[i]+v.rs[lev]+(rem-r)*v.rhi[lev])/W}; if (prune(*v.f, b)) return; if (inside(*v.f, b)) on &= ~(1u << i); }
      if (!on && !need && !o.mode) { o.count += binom(rem-1, r-1); return; }
      if (r == 2) { solve(lev, rem, s, on); return; }
      double t[MAXF]; for (int w = 1; w <= rem-(r-1); w++) { wv[lev] = w; for (int i = 0; i < niv; i++) t[i] = s[i]+w*iv[i].f->yr[Z[lev]]; irec(lev+1, rem-w, t, on); } }
    void solve(int lev, int rem, const double* s, unsigned on) { int a = 1, b = rem-1; const double W = R.G.W; int sus[2*MAXF], ns = 0; bool all = false;
      for (int i = 0; i < niv; i++) if (on >> i & 1) { const Form& f = *iv[i].f; const double ya = f.yr[Z[lev]], yb = f.yr[Z[lev+1]], d = ya-yb, c0 = s[i]+rem*yb, tol = 1e-10*(W*(std::fabs(ya)+std::fabs(yb))+std::fabs(c0)); double lo = f.slo-c0, hi = f.shi-c0; // lo <= j d <= hi
          if (std::fabs(d)*rem <= tol) { if (lo > tol || hi < -tol) return; if (lo > -tol || hi < tol) all = true; continue; }
          double x0 = d > 0 ? lo/d : hi/d, x1 = d > 0 ? hi/d : lo/d, e = tol/std::fabs(d); if (x0 > b+1.0+e || x1 < a-1.0-e) return; 
          if (e > 0.25) { all = true; continue; }
          if (x0 > a-0.5) { double q = std::nearbyint(x0); if (std::fabs(q-x0) <= e) { sus[ns++] = int(q); a = std::max(a, int(q)); } else a = std::max(a, int(std::ceil(x0))); }
          if (x1 < b+0.5) { double q = std::nearbyint(x1); if (std::fabs(q-x1) <= e) { sus[ns++] = int(q); b = std::min(b, int(q)); } else b = std::min(b, int(std::floor(x1))); } if (a > b) return; }
      if (a > b) return; if (!need && !o.mode && !all) { o.count += b-a+1; std::sort(sus, sus+ns); ns = std::unique(sus, sus+ns)-sus; for (int i = 0; i < ns; i++) if (sus[i] >= a && sus[i] <= b) { Cand c; mk(lev, rem, sus[i], c); if (!check(c)) o.count--; } return; }
      for (int j = a; j <= b; j++) { bool chk = need || all; for (int i = 0; i < ns; i++) chk |= sus[i] == j; Cand c; mk(lev, rem, j, c); if (chk) { int v = need ? quick(c, iact) : 1; if (!v) continue; bool near = all; for (int i = 0; i < ns; i++) near |= sus[i] == j; if ((v < 0 || near) && !check(c)) continue; } o.count++; if (o.mode) o.id(R.G.rank(c)); } }
    // 1 yes, 0 no, -1 too close to a limit
    int quick(const Cand& c, unsigned act) { int r = 1; const int M = R.m;
      if (!R.P.mode.empty()) { int mw = 0; for (int i = 0; i < M; i++) mw = std::max(mw, c.w[i]); for (auto& q : R.P.mode) { double v = INFINITY; for (int i = 0; i < M; i++) if (c.w[i] == mw) v = std::min(v, q.y[c.Z[i]]); if (!(v >= q.lo && v <= q.hi)) return 0; } }
      if (!R.P.pat.empty()) { double h = 0; for (int i = 0; i < M; i++) h += NLN[c.w[i]]; h = std::log(double(R.G.W))-h/R.G.W; for (auto& q : R.P.pat) { if (h < q.lo-1e-11 || h > q.hi+1e-11) return 0; if (h < q.lo+1e-11 || h > q.hi-1e-11) r = -1; } }
       for (int k = 0; k < R.nf; k++) { const Form& f = R.P.fw[k]; if (!(act >> k & 1) || f.k == LIN) continue; double a = 0, b = 0, v, sc; const int m = R.m; const double W = R.G.W;
        if (f.k == WRNG) { a = -INFINITY; b = INFINITY; for (int i = 0; i < m; i++) { double x = c.w[i]*f.yr[c.Z[i]]; a = std::max(a, x); b = std::min(b, x); } v = (a-b)/W; sc = (std::fabs(a)+std::fabs(b))/W; }
        else if (f.k == ENT) { for (int i = 0; i < m; i++) { a += c.w[i]*f.y1[c.Z[i]]; b += c.w[i]*f.y2[c.Z[i]]+NLN[c.w[i]]*f.y1[c.Z[i]]; } v = std::log(a)-b/a; sc = 10; }
        else { for (int i = 0; i < m; i++) a += c.w[i]*f.y1[c.Z[i]]; const double mu = a/W; for (int i = 0; i < m; i++) { double d = f.y1[c.Z[i]]-mu; b += c.w[i]*(f.k == ADEV ? std::fabs(d) : d*d); } v = b/W; sc = std::fabs(mu)+std::fabs(f.Y0)+v; if (f.k != ADEV) { v = std::sqrt(v); if (f.k == CV) { v /= mu+f.Y0; sc = 1+v; } } }
        const double t = 1e-9*sc; if (v < f.lo-t || v > f.hi+t) return 0; if (v < f.lo+t || v > f.hi-t) r = -1; } return r; }
    void mk(int lev, int rem, int j, Cand& c) { c.m = R.m; for (int i = 0; i < R.m; i++) { c.Z[i] = Z[i]; c.w[i] = i < lev ? wv[i] : i == lev ? j : rem-j; } }
  };
  void run(int threads, Result& r) { if (dead || !npat) return; std::vector<std::array<int,2>> tasks; const bool two = m >= 3; for (int i = 0; i <= L-m; i++) if (two) for (int j = i+1; j <= L-m+1; j++) tasks.push_back({i, j}); else tasks.push_back({i, 0}); std::atomic<size_t> nx{0}; std::vector<Out> os(threads); std::atomic<int> picks{0};
    auto work = [&](int id) { Work w(*this); w.o.mode = r.xr; for (size_t t; (t = nx++) < tasks.size();) { if (!w.push(0, tasks[t][0])) continue; if (two) { if (w.push(1, tasks[t][1])) w.rec(2, tasks[t][1]+1); } else w.rec(1, tasks[t][0]+1); w.flush(); } if (w.pick == 2) picks++; os[id] = std::move(w.o); };
    std::vector<std::thread> th; for (int i = 1; i < threads; i++) th.emplace_back(work, i); work(0); for (auto& t : th) t.join(); r.xr = 0; for (auto& o : os) { r.count += o.count; r.sum += o.sum; r.xr ^= o.xr; r.recheck += o.recheck; r.tested += o.tested; r.truncated |= o.trunc; r.ids.insert(r.ids.end(), o.ids.begin(), o.ids.end()); } if (method == 3) snprintf(r.note, sizeof r.note, "leaf=%s", picks ? "interval" : "vector"); }
};

// ---------------------------------------------------------------- templates
// The last two sites form a table of element pairs per amount vector. A prefix of the other sites selects the charge-neutral pairs (bit set, cached per
// oxidation-state class of the prefix) and is combined with the whole table in vector steps. With bounds on, the table is sorted by the
// contribution to one range condition, so a binary search gives the window that can match.
typedef std::conditional<VL == 16, uint16_t, uint8_t>::type MW;
struct TemplRun {
  Templ& T; const Plan& P; bool nl; int s, npre; std::vector<Form> F; std::vector<u64> allow; int key = -1; std::vector<Msk> ex; // ex: exact set conditions as bit sets
  TemplRun(Templ& t, const Plan& p, int method) : T(t), P(p), nl(method != 0), s(t.s), npre(t.s-2) { allow.assign(s, ~0ull);
    for (auto& f : P.fs) F.push_back(f); for (auto& f : P.fw) F.push_back(f); std::vector<Msk> rg; for (auto& c : P.ms) if (c.stat == SRANGE) F.push_back(range_form(c)); else ex.push_back(c);
    std::stable_sort(F.begin(), F.end(), [&](const Form& a, const Form& b) { return P.qcost[a.ci]*1.0 < P.qcost[b.ci]; });
    if (nl) { for (size_t k = 0; k < F.size() && key < 0; k++) if (F[k].k == LIN) key = k; for (int i = 0; i < s; i++) for (size_t e = 0; e < T.list[i].size(); e++) for (auto& c : P.ms) { double y = c.y[T.list[i][e]]; if ((c.stat == SMIN && y < c.lo) || (c.stat == SMAX && y > c.hi)) allow[i] &= ~(1ull << e); } } }
  Form range_form(const Msk& c) { Form f; f.k = WRNG; f.ones = true; f.W = 1; f.fW = f.iW = 1; f.lo = c.lo; f.hi = c.hi; f.ci = c.ci; double M = 0; bool in = true; for (int z : T.univ) { f.y1[z] = f.yr[z] = c.y[z]; M = std::max(M, std::fabs(c.y[z])); in &= c.y[z] == std::floor(c.y[z]) && std::fabs(c.y[z]) < (1 << 20); }
    double a = std::min(std::max(c.lo, -1-M), 3*M+2), b = std::min(c.hi, 3*M+2); if (c.lo > c.hi || c.hi < 0) { f.r = -1; f.band = false; } else if (in) { a = std::ceil(a); b = std::floor(b); f.band = false; f.c = float((a+b)/2); f.r = a > b ? -1.f : float((b-a)/2+.25); } else { f.d = float(8*EPS*M); if (b < a) b = a; set_cr(f, a, b); } return f; }
  struct Work { TemplRun& R; Out o; int p = -1; const int* a; int ix[MAXM], Z[MAXM]; int amax; bool dead; int n = 0, nw = 0; std::vector<int> i5, i6; std::vector<std::vector<float>> A, B; std::vector<float> Y5, Y6; std::vector<std::vector<float>> Ya, Yb; std::vector<double> ks;
    std::vector<std::vector<u64>> bad, good, mbad, mgood, gt5, gt6; std::vector<std::vector<u64>> has5; std::vector<std::vector<u64>> byq; /* pairs by reachable charge */ std::unordered_map<u64, std::pair<std::vector<u64>, int>> cache;
    Pre ps[MAXM+1][MAXF]; double by[MAXM+1][MAXF], slo[MAXF][MAXM+1], shi[MAXF][MAXM+1], s2lo[MAXF][MAXM+1], s2hi[MAXF][MAXM+1]; unsigned on[MAXM+1]; uint8_t st[MAXM+1][2*MAXF]; std::vector<int> cl0;
    Work(TemplRun& r) : R(r) { for (size_t k = 0; k < r.F.size(); k++) { pre0(r.F[k], ps[0][k]); by[0][k] = 0; } on[0] = (1u << r.F.size())-1; memset(st, 0, sizeof st); }
    static int code(const Msk& q, double y) { // MIN and MODE: value below lo spoils, value inside satisfies; MAX: mirrored. 1 = spoils, 2 = satisfies
      if (q.stat == SMAX) return y > q.hi ? 1 : y >= q.lo ? 2 : 0; return y < q.lo ? 1 : y <= q.hi ? 2 : 0; }
    void pattern(int q) { p = q; a = R.T.pats[q].data(); dead = false; cache.clear(); const int s = R.s; auto &L5 = R.T.list[s-2], &L6 = R.T.list[s-1]; int mx = 0; amax = 0; for (int i = 0; i < s; i++) mx = std::max(mx, a[i]); for (int i = 0; i < s; i++) amax |= (a[i] == mx) << i;
      std::vector<std::pair<double,std::pair<int,int>>> pr; for (int i = 0; i < (int)L5.size(); i++) for (int j = 0; j < (int)L6.size(); j++) { if (L5[i] == L6[j] || (R.T.prev[s-1] == s-2 && j <= i) || !(R.allow[s-2] >> i & 1) || !(R.allow[s-1] >> j & 1)) continue; double v = 0; if (R.key >= 0) { auto& f = R.F[R.key]; v = (f.ones ? 1 : a[s-2])*f.y1[L5[i]]+(f.ones ? 1 : a[s-1])*f.y1[L6[j]]; } pr.push_back({v, {i, j}}); }
      if (R.key >= 0) std::sort(pr.begin(), pr.end()); n = pr.size(); if (!n) { dead = true; return; } nw = (n+63)/64; i5.resize(n); i6.resize(n); ks.resize(n); for (int i = 0; i < n; i++) { ks[i] = pr[i].first; i5[i] = pr[i].second.first; i6[i] = pr[i].second.second; }
      const int nf = R.F.size(); A.assign(nf, {}); B.assign(nf, {}); Ya.assign(nf, {}); Yb.assign(nf, {});
      for (int k = 0; k < nf; k++) { const Form& f = R.F[k]; A[k].assign(n+16, 1); B[k].assign(n+16, 1); if (f.k == ADEV) { Ya[k].assign(n+16, 0); Yb[k].assign(n+16, 0); } Pre z; pre0(f, z); const int n5 = f.ones ? 1 : a[s-2], n6 = f.ones ? 1 : a[s-1]; for (int i = 0; i < n; i++) { Pre u, v; addslot(f, z, u, L5[i5[i]], n5); addslot(f, u, v, L6[i6[i]], n6); A[k][i] = float(v.s1); B[k][i] = float(v.s2); if (f.k == ADEV) { Ya[k][i] = float(f.y1[L5[i5[i]]]); Yb[k][i] = float(f.y1[L6[i6[i]]]); } }
        slo[k][s-2] = s2lo[k][s-2] = INFINITY; shi[k][s-2] = s2hi[k][s-2] = -INFINITY; for (int i = 0; i < n; i++) { double x = n5*f.yr[L5[i5[i]]]+n6*f.yr[L6[i6[i]]], y1 = n5*f.y1[L5[i5[i]]]+n6*f.y1[L6[i6[i]]], y2 = n5*f.y2[L5[i5[i]]]+n6*f.y2[L6[i6[i]]]; if (f.k != LIN) x = y1; slo[k][s-2] = std::min(slo[k][s-2], x); shi[k][s-2] = std::max(shi[k][s-2], x); s2lo[k][s-2] = std::min(s2lo[k][s-2], y2); s2hi[k][s-2] = std::max(s2hi[k][s-2], y2); } }
      auto bits = [&](std::vector<std::vector<u64>>& v, size_t m) { v.assign(m, std::vector<u64>(nw, 0)); }; const size_t ne = R.ex.size(), nm = R.P.mode.size(); bits(bad, ne); bits(good, ne); bits(mbad, nm); bits(mgood, nm);
      for (int i = 0; i < n; i++) { const u64 b = 1ull << (i & 63); const int w = i >> 6; for (size_t k = 0; k < ne; k++) { int c = code(R.ex[k], R.ex[k].y[L5[i5[i]]]) | code(R.ex[k], R.ex[k].y[L6[i6[i]]]); if (c & 1) bad[k][w] |= b; if (c & 2) good[k][w] |= b; }
        for (size_t k = 0; k < nm; k++) { int c = 0; if (amax >> (s-2) & 1) c |= code(R.P.mode[k], R.P.mode[k].y[L5[i5[i]]]); if (amax >> (s-1) & 1) c |= code(R.P.mode[k], R.P.mode[k].y[L6[i6[i]]]); if (c & 1) mbad[k][w] |= b; if (c & 2) mgood[k][w] |= b; } }
      has5.assign(NZ, {}); for (int i = 0; i < n; i++) for (int z : {L5[i5[i]], L6[i6[i]]}) { if (has5[z].empty()) has5[z].assign(nw, 0); has5[z][i >> 6] |= 1ull << (i & 63); }
      gt5.clear(); gt6.clear(); if (R.T.prev[s-2] >= 0) { bits(gt5, 64); for (int i = 0; i < n; i++) for (int k = 0; k < i5[i]; k++) gt5[k][i >> 6] |= 1ull << (i & 63); } if (R.T.prev[s-1] >= 0 && R.T.prev[s-1] != s-2) { bits(gt6, 64); for (int i = 0; i < n; i++) for (int k = 0; k < i6[i]; k++) gt6[k][i >> 6] |= 1ull << (i & 63); }
      byq.assign(NCH, {}); if (R.T.neutral) for (int i = 0; i < n; i++) for (int q5 : R.T.ox[L5[i5[i]]]) for (int q6 : R.T.ox[L6[i6[i]]]) { auto& v = byq[CH0+q5*a[s-2]+q6*a[s-1]]; if (v.empty()) v.assign(nw, 0); v[i >> 6] |= 1ull << (i & 63); }
      if (!R.nl) return; for (int k = 0; k < nf; k++) { const Form& f = R.F[k]; if (f.k != LIN && f.k != STD && f.k != CV) continue; for (int i = s-3; i >= 0; i--) { double l = INFINITY, h = -INFINITY, l2 = INFINITY, h2 = -INFINITY; const int c = f.ones ? 1 : a[i]; const auto& li = R.T.list[i]; for (size_t e = 0; e < li.size(); e++) if (R.allow[i] >> e & 1) { double y = f.k == LIN ? f.yr[li[e]] : f.y1[li[e]]; l = std::min(l, c*y); h = std::max(h, c*y); l2 = std::min(l2, c*y*y); h2 = std::max(h2, c*y*y); } if (l > h) { dead = true; return; } slo[k][i] = slo[k][i+1]+l; shi[k][i] = shi[k][i+1]+h; s2lo[k][i] = s2lo[k][i+1]+l2; s2hi[k][i] = s2hi[k][i+1]+h2; } } }
    const std::pair<std::vector<u64>, int>& valid() { u64 key = 0; for (int i = 0; i < R.npre; i++) key = key*64+(R.T.neutral ? R.T.cls[i][ix[i]] : 0); auto it = cache.find(key); if (it != cache.end()) return it->second; auto& e = cache[key]; e.first.assign(nw, 0); e.second = 0;
      Chg c; c[CH0] = 1; if (R.T.neutral) for (int i = 0; i < R.npre; i++) c = R.T.extend(c, i, R.T.cls[i][ix[i]], a[i]); if (!R.T.neutral) { for (int i = 0; i < n; i++) e.first[i >> 6] |= 1ull << (i & 63); e.second = n; return e; }
      for (int t = c._Find_first(); t < NCH; t = c._Find_next(t)) { const int u = 2*CH0-t; if (u >= 0 && u < NCH && !byq[u].empty()) for (int w = 0; w < nw; w++) e.first[w] |= byq[u][w]; } for (u64 x : e.first) e.second += __builtin_popcountll(x); return e; }
    bool push(int lev, int e) { if (!(R.allow[lev] >> e & 1)) return false; ix[lev] = e; if (!R.T.okprefix(ix, lev)) return false; const int z = Z[lev] = R.T.list[lev][e];
      const int ne = R.ex.size(), nm = R.P.mode.size(); for (int k = 0; k < ne; k++) st[lev+1][k] = st[lev][k] | code(R.ex[k], R.ex[k].y[z]); for (int k = 0; k < nm; k++) st[lev+1][MAXF+k] = st[lev][MAXF+k] | (amax >> lev & 1 ? code(R.P.mode[k], R.P.mode[k].y[z]) : 0);
      if (R.nl) { for (int k = 0; k < ne; k++) if (st[lev+1][k] & 1) return false; for (int k = 0; k < nm; k++) if (st[lev+1][MAXF+k] & 1) return false; }
      unsigned q = on[lev]; for (size_t k = 0; k < R.F.size(); k++) { const Form& f = R.F[k]; const int c = f.ones ? 1 : a[lev]; addslot(f, ps[lev][k], ps[lev+1][k], z, c); if (!R.nl || !(q >> k & 1)) continue;
        if (f.k == LIN) { by[lev+1][k] = by[lev][k]+c*f.yr[z]; Bnd b{(by[lev+1][k]+slo[k][lev+1])/f.W, (by[lev+1][k]+shi[k][lev+1])/f.W}; if (prune(f, b)) return false; if (inside(f, b)) q &= ~(1u << k); }
        else if (f.k == STD || f.k == CV) { double l = (ps[lev+1][k].s1+slo[k][lev+1])/f.W, h = (ps[lev+1][k].s1+shi[k][lev+1])/f.W, m2 = l > 0 ? l*l : h < 0 ? h*h : 0, M2 = std::max(l*l, h*h), vl = std::max(0.0, (ps[lev+1][k].s2+s2lo[k][lev+1])/f.W-M2), vh = std::max(0.0, (ps[lev+1][k].s2+s2hi[k][lev+1])/f.W-m2); Bnd b{std::sqrt(vl)*(1-1e-7), std::sqrt(vh)*(1+1e-7)+1e-9*std::fabs(f.Y0)}; if (f.k == CV) { b.lo /= h+f.Y0; b.hi /= l+f.Y0; } if (vl < 1e-9*(M2+1e-300)) b.lo = 0; if (prune(f, b)) return false; }
        else if (f.k == WRNG && f.ones) { if (ps[lev+1][k].s1-ps[lev+1][k].s2 > f.hi) return false; } }
      on[lev+1] = q; return true; }
    void rec(int lev) { if (lev == R.npre) { leaf(); return; } for (int e = 0; e < (int)R.T.list[lev].size(); e++) if (push(lev, e)) rec(lev+1); }
    template<int K> bool kern(const Form& f, int k, const Pre& q, int w0, int w1, MW* in, MW* am) { const V p1 = s1(float(q.s1)), p2 = s1(float(q.s2)); const float *pa = A[k].data(), *pb = B[k].data(); unsigned any = 0; V yy[MAXM], nn[MAXM]; const int np = R.npre; if (K == ADEV) for (int j = 0; j < np; j++) { yy[j] = s1(float(f.y1[Z[j]])); nn[j] = s1(f.ones ? 1.f : float(a[j])); } const V n5 = s1(f.ones ? 1.f : float(a[R.s-2])), n6 = s1(f.ones ? 1.f : float(a[R.s-1]));
      for (int g = w0; g < w1; g++) { if (!in[g]) continue; unsigned i, u; const V x = ld(pa+g*VL);
        if (K == LIN) band(add(x, p1), f, i, u); else if (K == STD) band(stdval(add(x, p1), add(ld(pb+g*VL), p2), f), f, i, u); else if (K == CV) cvtest(add(x, p1), add(ld(pb+g*VL), p2), f, i, u);
        else if (K == ENT) { V S = add(x, p1); band(sub(vlog(S), dv(add(ld(pb+g*VL), p2), S)), f, i, u); } else if (K == WRNG) band(sub(vmx(x, p1), vmn(ld(pb+g*VL), p2)), f, i, u);
        else { V mu = mul(add(x, p1), s1(f.iW)), D = fma_(n5, vabs(sub(ld(Ya[k].data()+g*VL), mu)), mul(n6, vabs(sub(ld(Yb[k].data()+g*VL), mu)))); for (int j = 0; j < np; j++) D = fma_(nn[j], vabs(sub(yy[j], mu)), D); band(D, f, i, u); }
        in[g] &= i; am[g] = (am[g] | u) & in[g]; any |= in[g]; } return any; }
    void leaf() { const int lp = R.npre; auto& v = valid(); alignas(64) u64 in[64+2], am[64+2]; const u64* vb = v.first.data(); int tested = v.second; int a0 = 0, a1 = n;
      if (R.key >= 0 && on[lp] >> R.key & 1) { const Form& f = R.F[R.key]; double x = ps[lp][R.key].s1, w = double(f.r)+double(f.d)+4*EPS*(std::fabs(x)+std::fabs(f.c)+std::fabs(f.r)); a0 = std::lower_bound(ks.begin(), ks.end(), f.c-w-x)-ks.begin(); a1 = std::upper_bound(ks.begin()+a0, ks.end(), f.c+w-x)-ks.begin(); if (a0 >= a1) { o.tested += tested; return; } }
      const int q0 = a0 >> 6, q1 = (a1+63) >> 6; for (int w = q0; w < q1; w++) in[w] = vb[w]; if (a0 & 63) in[q0] &= ~0ull << (a0 & 63); if (a1 & 63) in[q1-1] &= ~0ull >> (64-(a1 & 63));
      if (R.T.prev[R.s-2] >= 0) { auto& g = gt5[ix[R.T.prev[R.s-2]]]; for (int w = q0; w < q1; w++) in[w] &= g[w]; tested = -1; } if (!gt6.empty()) { auto& g = gt6[ix[R.T.prev[R.s-1]]]; for (int w = q0; w < q1; w++) in[w] &= g[w]; tested = -1; }
      for (int j = 0; j < lp; j++) if (!has5[Z[j]].empty()) { auto& h = has5[Z[j]]; for (int w = q0; w < q1; w++) in[w] &= ~h[w]; tested = -1; } if (tested < 0) { tested = 0; for (int w = q0; w < q1; w++) tested += __builtin_popcountll(in[w]); } o.tested += tested;
      for (size_t k = 0; k < R.ex.size(); k++) { const int c = st[lp][k]; if (c & 1) return; for (int w = q0; w < q1; w++) in[w] &= ~bad[k][w] & (c & 2 ? ~0ull : good[k][w]); } for (size_t k = 0; k < R.P.mode.size(); k++) { const int c = st[lp][MAXF+k]; if (c & 1) return; for (int w = q0; w < q1; w++) in[w] &= ~mbad[k][w] & (c & 2 ? ~0ull : mgood[k][w]); }
      memset(am+q0, 0, (q1-q0)*8); MW *mi = (MW*)in, *ma = (MW*)am; const int w0 = q0*64/VL, w1 = q1*64/VL; bool any = true;
      for (size_t k = 0; k < R.F.size() && any; k++) if (on[lp] >> k & 1) { const Form& f = R.F[k]; const Pre& q = ps[lp][k]; switch (f.k) { case LIN: any = kern<LIN>(f, k, q, w0, w1, mi, ma); break; case STD: any = kern<STD>(f, k, q, w0, w1, mi, ma); break; case CV: any = kern<CV>(f, k, q, w0, w1, mi, ma); break; case ADEV: any = kern<ADEV>(f, k, q, w0, w1, mi, ma); break; case ENT: any = kern<ENT>(f, k, q, w0, w1, mi, ma); break; case WRNG: any = kern<WRNG>(f, k, q, w0, w1, mi, ma); } }
      if (!any) return; if (R.nearlim[p]) for (int w = q0; w < q1; w++) am[w] = in[w]; for (int w = q0; w < q1; w++) { u64 b = in[w]; for (u64 x = am[w] & b; x; x &= x-1) { int j = __builtin_ctzll(x); Cand c; mk(w*64+j, c); canon_sort(c); o.recheck++; if (!canon_all(*R.P.t, R.P.q.data(), R.P.q.size(), c)) b &= ~(1ull << j); } o.count += __builtin_popcountll(b); if (o.mode) for (; b; b &= b-1) { Cand c; mk(w*64+__builtin_ctzll(b), c); o.id(R.T.rank(c)); } } }
    void mk(int e, Cand& c) { c.m = R.s; for (int i = 0; i < R.npre; i++) { c.Z[i] = Z[i]; c.w[i] = a[i]; } c.Z[R.s-2] = R.T.list[R.s-2][i5[e]]; c.Z[R.s-1] = R.T.list[R.s-1][i6[e]]; c.w[R.s-2] = a[R.s-2]; c.w[R.s-1] = a[R.s-1]; } };
  std::vector<char> nearlim;
  void run(int threads, Result& r) { if (r.xr) T.build(); nearlim.assign(T.pats.size(), 0); std::vector<std::array<int,3>> tasks; for (size_t p = 0; p < T.pats.size(); p++) { Cand c; c.m = s; for (int i = 0; i < s; i++) { c.Z[i] = i+1; c.w[i] = T.pats[p][i]; } bool ok = true; for (auto& q : P.pat) { double v = canon(*P.t, q.stat, -1, c); ok &= v >= q.lo-1e-12 && v <= q.hi+1e-12; if (std::fabs(v-q.lo) < 1e-12 || std::fabs(v-q.hi) < 1e-12) nearlim[p] = 1; } if (!ok) continue; if (npre < 1 || T.pats.size() >= size_t(8*threads)) tasks.push_back({int(p), -1, -1}); else for (size_t i = 0; i < T.list[0].size(); i++) if (npre >= 2) for (size_t j = 0; j < T.list[1].size(); j++) tasks.push_back({int(p), int(i), int(j)}); else tasks.push_back({int(p), int(i), -1}); }
    std::atomic<size_t> nx{0}; std::vector<Out> os(threads); auto work = [&](int id) { Work w(*this); w.o.mode = r.xr; for (size_t t; (t = nx++) < tasks.size();) { auto& k = tasks[t]; if (k[0] != w.p) w.pattern(k[0]); if (w.dead) continue; if (k[1] >= 0 && !w.push(0, k[1])) continue; if (k[2] >= 0 && !w.push(1, k[2])) continue; w.rec((k[1] >= 0)+(k[2] >= 0)); } os[id] = std::move(w.o); };
    std::vector<std::thread> th; for (int i = 1; i < threads; i++) th.emplace_back(work, i); work(0); for (auto& t : th) t.join(); r.xr = 0; for (auto& o : os) { r.count += o.count; r.sum += o.sum; r.xr ^= o.xr; r.recheck += o.recheck; r.tested += o.tested; r.truncated |= o.trunc; r.ids.insert(r.ids.end(), o.ids.begin(), o.ids.end()); } }
};
} // namespace

Result run_query(Space& sp, const Table& t, const std::vector<Con>& q0, int method, int mode, int threads) {
  Result r; if (q0.size() > MAXF) throw std::runtime_error("too many constraints"); Plan P; P.t = &t; P.q = q0; const int k = q0.size(); P.qcost.assign(k, 0);
  // order by cost / (1 - pass rate), pass rate from 1,024 random candidates
  int m = sp.grid() ? static_cast<Grid&>(sp).m : static_cast<Templ&>(sp).s; double W = sp.grid() ? static_cast<Grid&>(sp).W : 0; std::mt19937_64 rng(12345); std::vector<double> pass(k, 0); const int NS = 1024;
  for (int i = 0; i < NS; i++) { Cand c; if (sp.grid()) sp.unrank(rng() % sp.count(), c); else { auto& T = static_cast<Templ&>(sp); auto& a = T.pats[rng() % T.pats.size()]; c.m = m; for (int j = 0; j < m; j++) { c.Z[j] = T.list[j][rng() % T.list[j].size()]; c.w[j] = a[j]; } } canon_sort(c); for (int j = 0; j < k; j++) { double v = canon(t, q0[j].stat, q0[j].prop, c); pass[j] += v >= q0[j].lo && v <= q0[j].hi; } }
  std::vector<std::pair<double,int>> ord; static const double cost[17] = {1, 2, 2.5, 6, .5, 1, 5, 1.2, .3, .3, .5, 1, 1, 5, 2, .1, .1}; for (int j = 0; j < k; j++) { P.qcost[j] = cost[q0[j].stat]/(1.0005-pass[j]/NS); ord.push_back({P.qcost[j], j}); } std::sort(ord.begin(), ord.end());
  if (!sp.grid()) { auto& T = static_cast<Templ&>(sp); for (auto& a : T.pats) { int w = 0; for (int i = 0; i < m; i++) w += a[i]; if (W == 0) W = w; else if (W != w) throw std::runtime_error("all amount vectors of a template must have one sum"); } }
  for (auto& o : ord) { int j = o.second; const Con& c = q0[j]; if (c.stat == NELEM) { if (!(m >= c.lo && m <= c.hi)) return r; continue; } if (c.stat == MIXENT) { P.pat.push_back(c); continue; }
    if (c.stat == SMIN || c.stat == SMAX || c.stat == SRANGE || c.stat == MODE) { Msk x; x.stat = c.stat; x.lo = c.lo; x.hi = c.hi; x.ci = j; for (int z = 0; z < NZ; z++) x.y[z] = t.at(c.prop, z); (c.stat == MODE ? P.mode : P.ms).push_back(x); continue; }
    Form f = make_form(t, c, j, sp.univ, m, W); (f.ones ? P.fs : P.fw).push_back(f); }
  r.xr = mode; if (sp.grid()) { GridRun R(static_cast<Grid&>(sp), P, method); R.run(threads, r); } else { TemplRun R(static_cast<Templ&>(sp), P, method); R.run(threads, r); }
  if (r.xr == (u64)mode && r.count == 0) r.xr = 0; return r;
}
