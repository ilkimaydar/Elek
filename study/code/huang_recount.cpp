// huang_recount.cpp: every count behind Fig. 5 and the paragraphs on two tables of radii (Sections 6.5 and S7) once more, by a program that shares no code and no bound with the search (the writing step, 2026-12-25).
// Library of Huang et al.: six of 15 metals, each from 5 to 35 percent in steps of one percent. Every alloy is computed; nothing is left out. Rule: Omega >= 1.1 with the pair enthalpies as published, mismatch <= 6.6 percent.
// For each alloy that passes the limit on Omega: the largest whole number D of 0.1 pm for which the limit on the mismatch still holds when every radius is made smaller by D (negative: larger by -D). By Theorem 1 the alloy passes for every table within eps
// exactly if D >= eps sqrt(1 + t^2) / t, and for some table exactly if D >= -eps sqrt(1 + t^2) / t. Both tables of radii (Miracle et al., Guo and Liu) at once, with and without the limit on the electron count (below 6.87).
// argv: file (per metal: r of Miracle * 10, r of Guo and Liu * 10, T * 100, electron count; then H * 10), threads, parts, part
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long long ll; const int E = 15, N = 100, LO = 5, HI = 35, B = 1000; // bins from -1000 to 1000
int main(int c, char** v) { ifstream f(v[1]); double P[E][4], H[E][E]; for (auto& r : P) for (double& x : r) f >> x; for (auto& r : H) for (double& x : r) f >> x; if (!f) return 2; const int th = atoi(v[2]), parts = atoi(v[3]), part = atoi(v[4]);
  double p[N + 1] = {0}; for (int n = 1; n < N; n++) p[n] = -(double)n / N * log((double)n / N); const double K = 8.314462618 / (100.0 * N) * (10.0 * N * N) / 4400, t = 0.066;
  vector<array<int, 6>> S; ll z = 0; for (int m = 0; m < (1 << E); m++) if (__builtin_popcount(m) == 6 && z++ % parts == part) { array<int, 6> a; int k = 0; for (int i = 0; i < E; i++) if (m >> i & 1) a[k++] = i; S.push_back(a); }
  vector<ll> G(2 * 2 * 2 * (2 * B + 1), 0); ll lib = 0, om = 0, close = 0; // table, electron count below 6.87, passes with the other table, bin
  #pragma omp parallel num_threads(th) reduction(+ : lib, om, close)
  { vector<ll> h(G.size(), 0); alignas(64) int kM[64], kG[64], ok[64], bc[64];
    #pragma omp for schedule(dynamic, 1)
    for (size_t u = 0; u < S.size(); u++) { const auto s = S[u]; double M[6], g[6], T[6], C[6], Q[6][6]; for (int i = 0; i < 6; i++) { M[i] = P[s[i]][0]; g[i] = P[s[i]][1]; T[i] = P[s[i]][2]; C[i] = P[s[i]][3]; for (int j = 0; j < 6; j++) Q[i][j] = H[s[i]][s[j]]; }
      for (int a = LO; a <= HI; a++) for (int b = LO; b <= HI; b++) for (int d = LO; d <= HI; d++) { if (a + b + d > N - 3 * LO) break; for (int e = LO; e <= HI; e++) { const int Z = N - a - b - d - e; if (Z < 2 * LO) break; if (Z > 2 * HI) continue; const int w0 = max(LO, Z - HI), w1 = min(HI, Z - LO), n = w1 - w0 + 1; lib += n;
        const double x[4] = {(double)a, (double)b, (double)d, (double)e}; double m1 = 0, m2 = 0, g1 = 0, g2 = 0, tt = 0, cc = 0, q0 = 0, q4 = 0, q5 = 0, s0 = p[a] + p[b] + p[d] + p[e]; for (int i = 0; i < 4; i++) { m1 += x[i] * M[i]; m2 += x[i] * M[i] * M[i]; g1 += x[i] * g[i]; g2 += x[i] * g[i] * g[i]; tt += x[i] * T[i]; cc += x[i] * C[i]; q4 += x[i] * Q[i][4]; q5 += x[i] * Q[i][5]; for (int j = 0; j < i; j++) q0 += x[i] * x[j] * Q[i][j]; }
        int no = 0, nc = 0;
        #pragma omp simd reduction(+ : no, nc)
        for (int k = 0; k < n; k++) { const double y = w0 + k, w = Z - w0 - k, L = (tt + y * T[4] + w * T[5]) * (s0 + p[w0 + k] + p[Z - w0 - k]) * K, q = fabs(q0 + q4 * y + q5 * w + Q[4][5] * y * w); ok[k] = L >= q; no += ok[k]; nc += fabs(L - q) <= 1e-10 * q; bc[k] = cc + y * C[4] + w * C[5] < 687;
          const double S1 = m1 + y * M[4] + w * M[5], V = N * (m2 + y * M[4] * M[4] + w * M[5] * M[5]) - S1 * S1, R1 = g1 + y * g[4] + w * g[5], W = N * (g2 + y * g[4] * g[4] + w * g[5] * g[5]) - R1 * R1;
          // floor of the exact border, then set right with whole numbers: 1e6 V <= 66^2 (S1 - N D)^2, all below 2^53
          double D = floor((S1 - sqrt(V) / t) / N); D += (S1 - N * (D + 1) >= 0) & (1e6 * V <= 4356.0 * (S1 - N * (D + 1)) * (S1 - N * (D + 1))); D -= !((S1 - N * D >= 0) & (1e6 * V <= 4356.0 * (S1 - N * D) * (S1 - N * D))); kM[k] = (int)min(max(D, -(double)B), (double)B);
          double F = floor((R1 - sqrt(W) / t) / N); F += (R1 - N * (F + 1) >= 0) & (1e6 * W <= 4356.0 * (R1 - N * (F + 1)) * (R1 - N * (F + 1))); F -= !((R1 - N * F >= 0) & (1e6 * W <= 4356.0 * (R1 - N * F) * (R1 - N * F))); kG[k] = (int)min(max(F, -(double)B), (double)B); }
        om += no; close += nc; if (!no) continue;
        for (int k = 0; k < n; k++) if (ok[k]) { const int o = bc[k] * 2 * (2 * B + 1); h[o + (kG[k] >= 0) * (2 * B + 1) + kM[k] + B]++; h[4 * (2 * B + 1) + o + (kM[k] >= 0) * (2 * B + 1) + kG[k] + B]++; } } } }
    #pragma omp critical
    for (size_t i = 0; i < G.size(); i++) G[i] += h[i]; }
  printf("{\"library\":%lld,\"omega\":%lld,\"close\":%lld,\"sets\":%zu,\"bins\":[", lib, om, close, S.size()); bool first = true; for (size_t i = 0; i < G.size(); i++) if (G[i]) { printf("%s[%zu,%lld]", first ? "" : ",", i, G[i]); first = false; } printf("]}\n"); return 0; }
