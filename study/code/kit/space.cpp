#include "space.hpp"
#include <algorithm>
#include <map>
#include <stdexcept>
#include <thread>
#include <atomic>
u64 binom(int n, int k) { if (k < 0 || k > n) return 0; static u64 T[260][12]; static bool ok = [] { for (int i = 0; i < 260; i++) { T[i][0] = 1; for (int j = 1; j < 12; j++) T[i][j] = i ? T[i-1][j-1] + T[i-1][j] : 0; } return true; }(); (void)ok; return k < 12 ? T[n][k] : 0; }
u64 Grid::comb_rank(int n, int k, const int* ix) { u64 r = 0; int p = -1; for (int i = 0; i < k; i++) { // lexicographic: subtract the tails
    r += binom(n-p-1, k-i) - binom(n-ix[i], k-i); p = ix[i]; } return r; }
void Grid::comb_unrank(int n, int k, u64 r, int* ix) { int v = 0; for (int i = 0; i < k; i++, v++) { for (;; v++) { u64 c = binom(n-v-1, k-i-1); if (r < c) break; r -= c; } ix[i] = v; } }
Grid::Grid(std::vector<int> e, int m_, int W_) : el(e), m(m_), W(W_) {
  if (m < 2 || m > MAXM || W > 250 || W < m || el.size() > 64 || (int)el.size() < m) throw std::runtime_error("bad grid space");
  univ = el; for (int& p : pos) p = -1; for (size_t i = 0; i < el.size(); i++) pos[el[i]] = i;
  np = binom(W-1, m-1); for (int i = 0; i < m; i++) pat[i].resize(np);
  std::vector<int> c(m-1); for (int i = 0; i < m-1; i++) c[i] = i; // partial sums = combination of {1..W-1}, lexicographic
  for (u64 g = 0; g < np; g++) { int a = 0; for (int i = 0; i < m-1; i++) { pat[i][g] = c[i]+1-a; a = c[i]+1; } pat[m-1][g] = W-a;
    int i = m-2; while (i >= 0 && c[i] == W-1-(m-1)+i) i--; if (i < 0) break; c[i]++; for (int j = i+1; j < m-1; j++) c[j] = c[j-1]+1; }
}
void Grid::unrank(u64 id, Cand& c) { int ix[MAXM]; comb_unrank(el.size(), m, id / np, ix); u64 g = id % np; c.m = m; for (int i = 0; i < m; i++) { c.Z[i] = el[ix[i]]; c.w[i] = pat[i][g]; } }
u64 Grid::rank(const Cand& c0) { int p[MAXM], w[MAXM]; for (int i = 0; i < m; i++) { p[i] = pos[c0.Z[i]]; w[i] = c0.w[i]; for (int j = i; j > 0 && p[j-1] > p[j]; j--) { std::swap(p[j], p[j-1]); std::swap(w[j], w[j-1]); } }
  int q[MAXM], a = 0; for (int i = 0; i < m-1; i++) { a += w[i]; q[i] = a-1; } return comb_rank(el.size(), m, p) * np + comb_rank(W-1, m-1, q); }

Templ::Templ(std::vector<std::vector<int>> l, std::vector<int> pr, std::vector<std::array<int,MAXM>> p, bool neu, const std::vector<int>* oxs) : s(l.size()), list(l), prev(pr), pats(p), neutral(neu) {
  if (s < 2 || s > MAXM) throw std::runtime_error("bad template"); for (int z = 0; z < NZ; z++) ox[z] = oxs[z];
  bool in[NZ] = {}; cls.resize(s); ncls.resize(s); clsox.resize(s);
  for (int i = 0; i < s; i++) { if (list[i].size() > 64 || list[i].empty()) throw std::runtime_error("slot list must have 1 to 64 elements");
    std::map<std::vector<int>, int> mp; for (int z : list[i]) { if (!in[z]) { in[z] = true; univ.push_back(z); } auto it = mp.find(ox[z]); if (it == mp.end()) { it = mp.emplace(ox[z], (int)mp.size()).first; clsox[i].push_back(ox[z]); } cls[i].push_back(it->second); } ncls[i] = mp.size(); }
  for (auto& a : pats) { int lo = 0, hi = 0; for (int i = 0; i < s; i++) { if (a[i] < 1) throw std::runtime_error("amounts must be >= 1"); int mn = 0, mx = 0; for (int z : list[i]) for (int q : ox[z]) { mn = std::min(mn, q); mx = std::max(mx, q); } lo += a[i]*mn; hi += a[i]*mx; } if (neutral && (lo < -CH0 || hi >= NCH-CH0)) throw std::runtime_error("amounts too large for the charge set"); }
  for (int i = 0; i < s; i++) for (size_t a = 0; a < list[i].size(); a++) for (int j = 0; j < s; j++) { same[i][a][j] = -1; for (size_t b = 0; b < list[j].size(); b++) if (list[j][b] == list[i][a]) same[i][a][j] = b; }
}
Chg Templ::extend(const Chg& c, int sl, int cl, int amt) const { Chg r; for (int q : clsox[sl][cl]) { int d = q*amt; r |= d >= 0 ? c << d : c >> -d; } return r; }
u64 Templ::clsmask(const Chg& c, int amt) const { u64 r = 0; for (int k = 0; k < ncls[s-1]; k++) for (int q : clsox[s-1][k]) { int t = CH0 - q*amt; if (t >= 0 && t < NCH && c[t]) { r |= 1ull << k; break; } } return r; } // class mask
void Templ::penmasks(const Chg& c, const int* amt, u64* out) const {
  const int n = list[s-1].size(); const u64 all = n == 64 ? ~0ull : (1ull << n)-1;
  for (int k = 0; k < ncls[s-2]; k++) { if (!neutral) { out[k] = all; continue; } u64 cm = clsmask(extend(c, s-2, k, amt[s-2]), amt[s-1]), r = 0; for (int e = 0; e < n; e++) r |= u64(cm >> cls[s-1][e] & 1) << e; out[k] = r; } }
bool Templ::okprefix(const int* ix, int L) const { if (prev[L] >= 0 && ix[L] <= ix[prev[L]]) return false; for (int j = 0; j < L; j++) if (same[L][ix[L]][j] == ix[j]) return false; return true; }
u64 Templ::distinct_mask(const int* ix) const { u64 r = ~0ull; const int l = s-1; if (prev[l] >= 0) { int a = ix[prev[l]]; r = a == 63 ? 0 : ~0ull << (a+1); } for (int j = 0; j < l; j++) { int b = same[j][ix[j]][l]; if (b >= 0) r &= ~(1ull << b); } return r; }
void Templ::build() {
  if (!patcum.empty()) return; u64 nr = 1; for (int i = 0; i + 2 < s; i++) nr *= list[i].size();
  cum.assign(pats.size(), {}); std::vector<u64> tot(pats.size()); std::atomic<size_t> nx{0};
  auto work = [&] { for (size_t p; (p = nx++) < pats.size();) { auto& cu = cum[p]; cu.assign(nr+1, 0); u64 t = 0; const int* a = pats[p].data(); int ix[MAXM]; Chg ch[MAXM+1]; ch[0][CH0] = 1; u64 pm[64];
      int cached[MAXM]; for (int& x : cached) x = -1; int valid = 0;
      for (u64 r = 0; r < nr; r++) { u64 q = r; int jx[MAXM]; for (int i = s-3; i >= 0; i--) { jx[i] = q % list[i].size(); q /= list[i].size(); }
        int L = 0; while (L < valid && jx[L] == ix[L]) L++; bool ok = true; for (; L < s-2; L++) { ix[L] = jx[L]; if (!okprefix(ix, L)) { ok = false; break; } if (neutral) ch[L+1] = extend(ch[L], L, cls[L][ix[L]], a[L]); } valid = L;
        cu[r] = t; if (!ok) continue; penmasks(ch[s-2], a, pm);
        for (ix[s-2] = 0; ix[s-2] < (int)list[s-2].size(); ix[s-2]++) if (okprefix(ix, s-2)) t += __builtin_popcountll(pm[cls[s-2][ix[s-2]]] & distinct_mask(ix)); if (t >> 32) throw std::runtime_error("pattern too large"); }
      cu[nr] = t; tot[p] = t; } };
  std::vector<std::thread> th; for (unsigned i = 0; i < std::max(1u, std::thread::hardware_concurrency()); i++) th.emplace_back(work); for (auto& t : th) t.join();
  patcum.assign(1, 0); for (u64 t : tot) patcum.push_back(patcum.back() + t);
}
u64 Templ::count() { build(); return patcum.back(); }
void Templ::unrank(u64 id, Cand& c) { build(); size_t p = std::upper_bound(patcum.begin(), patcum.end(), id) - patcum.begin() - 1; id -= patcum[p]; const int* a = pats[p].data();
  auto& cu = cum[p]; u64 r = std::upper_bound(cu.begin(), cu.end(), id) - cu.begin() - 1; id -= cu[r]; int ix[MAXM]; u64 q = r; for (int i = s-3; i >= 0; i--) { ix[i] = q % list[i].size(); q /= list[i].size(); }
  Chg ch; ch[CH0] = 1; if (neutral) for (int i = 0; i + 2 < s; i++) ch = extend(ch, i, cls[i][ix[i]], a[i]); u64 pm[64]; penmasks(ch, a, pm);
  for (ix[s-2] = 0; ix[s-2] < (int)list[s-2].size(); ix[s-2]++) if (okprefix(ix, s-2)) { u64 mk = pm[cls[s-2][ix[s-2]]] & distinct_mask(ix); u64 n = __builtin_popcountll(mk); if (id < n) { while (id--) mk &= mk-1; ix[s-1] = __builtin_ctzll(mk); break; } id -= n; }
  c.m = s; for (int i = 0; i < s; i++) { c.Z[i] = list[i][ix[i]]; c.w[i] = a[i]; } }
u64 Templ::rank(const Cand& c) { build(); size_t p = 0; for (; p < pats.size(); p++) { bool e = true; for (int i = 0; i < s; i++) e &= pats[p][i] == c.w[i]; if (e) break; }
  if (p == pats.size()) return ~0ull; const int* a = pats[p].data(); int ix[MAXM]; for (int i = 0; i < s; i++) { auto it = std::find(list[i].begin(), list[i].end(), c.Z[i]); if (it == list[i].end()) return ~0ull; ix[i] = it - list[i].begin(); if (!okprefix(ix, i)) return ~0ull; }
  Chg ch; ch[CH0] = 1; if (neutral) for (int i = 0; i + 2 < s; i++) ch = extend(ch, i, cls[i][ix[i]], a[i]); u64 pm[64]; penmasks(ch, a, pm); u64 id = patcum[p] + cum[p][raw(ix)]; int pen = ix[s-2];
  for (ix[s-2] = 0; ix[s-2] < pen; ix[s-2]++) if (okprefix(ix, s-2)) id += __builtin_popcountll(pm[cls[s-2][ix[s-2]]] & distinct_mask(ix));
  u64 mk = pm[cls[s-2][pen]] & distinct_mask(ix); if (!(mk >> ix[s-1] & 1)) return ~0ull; return id + __builtin_popcountll(mk & ((1ull << ix[s-1])-1)); }
