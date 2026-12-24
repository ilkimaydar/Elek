// the proof check: own recount of "Omega >= 1.1 and size mismatch <= 6.6 %" (and of "light bcc") with ordinary logarithms, every alloy visited, no code of the engine.
// Physical formulas: S = -sum c ln c, Tm = sum c T, dH = sum 4 H_ij c_i c_j, Omega = Tm R S / (1000 |dH|); mismatch^2 = N sum n r^2 / (sum n r)^2 - 1, compared as 250000 V <= 1089 S1^2 in whole numbers.
// Every alloy whose Omega lies within a relative 1e-11 of 1.1 is decided again with 113-bit numbers (libquadmath) and printed with its distance.
// argv: file (E, then per metal: name r T*100 col chi*100 mass*1000 vol*1000 hhi, then H*10), N, divisor of T (1: 0.01 K; 10: 0.1 K after rounding), threads, question (0 omega rule, 1 light bcc)
#include <bits/stdc++.h>
#include <quadmath.h>
#include <omp.h>
using namespace std; typedef long long ll; typedef __float128 qd;
int main(int c, char** v) {
  ifstream f(v[1]); int E; f >> E; vector<string> nm(E); vector<ll> r(E), T(E), g(E), chi(E), ms(E), vo(E), hh(E); for (int i = 0; i < E; i++) f >> nm[i] >> r[i] >> T[i] >> g[i] >> chi[i] >> ms[i] >> vo[i] >> hh[i];
  vector<ll> H(E * E); for (auto& x : H) f >> x;
  const int N = atoi(v[2]), div = atoi(v[3]), th = atoi(v[4]), qu = atoi(v[5]); if (div > 1) for (auto& t : T) t = llround((double)t / div);                         // table rounded to 0.1 K
  vector<double> ph(N + 1, 0); for (int n = 1; n < N; n++) ph[n] = -(double)n / N * log((double)n / N);
  const double K = 8.314462618 * div / (100.0 * N) * (10.0 * N * N) / (1.1 * 1000 * 4);                                                                       // K T S >= |Q|, T in table units
  const qd Kq = strtoflt128("8.314462618", 0) * div / (qd)(100 * N) * (qd)(10 * N * N) / (qd)4400;
  vector<array<int, 5>> sets; for (int a = 0; a < E; a++) for (int b = a + 1; b < E; b++) for (int d = b + 1; d < E; d++) for (int e = d + 1; e < E; e++) for (int h = e + 1; h < E; h++) sets.push_back({a, b, d, e, h});
  ll total = 0, lib = 0, nearT = 0; double closest = 1;
  #pragma omp parallel for schedule(dynamic, 1) num_threads(th) reduction(+ : total, lib, nearT)
  for (size_t z = 0; z < sets.size(); z++) {
    auto e = sets[z]; double R_[5], T_[5], h[5][5]; for (int i = 0; i < 5; i++) { R_[i] = r[e[i]]; T_[i] = T[e[i]]; for (int j = 0; j < 5; j++) h[i][j] = H[e[i] * E + e[j]]; }
    vector<unsigned char> ok(N + 1), am(N + 1);
    for (int n1 = 1; n1 <= N - 4; n1++) for (int n2 = 1; n1 + n2 <= N - 3; n2++) for (int n3 = 1; n1 + n2 + n3 <= N - 2; n3++) {
      const int Z = N - n1 - n2 - n3; lib += Z - 1; const double a1 = n1 * R_[0] + n2 * R_[1] + n3 * R_[2], a2 = n1 * R_[0] * R_[0] + n2 * R_[1] * R_[1] + n3 * R_[2] * R_[2], t = n1 * T_[0] + n2 * T_[1] + n3 * T_[2], s = ph[n1] + ph[n2] + ph[n3];
      const double q0 = h[0][1] * n1 * n2 + h[0][2] * n1 * n3 + h[1][2] * n2 * n3, q3 = h[0][3] * n1 + h[1][3] * n2 + h[2][3] * n3, q4 = h[0][4] * n1 + h[1][4] * n2 + h[2][4] * n3; const double* P = ph.data(); int cnt = 0, amb = 0; unsigned char *o = ok.data(), *m = am.data();
      #pragma omp simd reduction(+ : cnt, amb)
      for (int x = 1; x < Z; x++) { const double n4 = x, n5 = Z - x, S1 = a1 + n4 * R_[3] + n5 * R_[4], S2 = a2 + n4 * R_[3] * R_[3] + n5 * R_[4] * R_[4], V = N * S2 - S1 * S1, L = (t + n4 * T_[3] + n5 * T_[4]) * (s + P[x] + P[Z - x]) * K, Q = fabs(q0 + q3 * n4 + q4 * n5 + h[3][4] * n4 * n5);
        const int size = 250000.0 * V <= 1089.0 * S1 * S1, yes = L >= Q, nr = fabs(L - Q) <= 1e-11 * Q; o[x] = size & yes; m[x] = size & nr; cnt += size & yes; amb += size & nr; }
      if (qu == 1 && cnt + amb) { cnt = amb = 0; for (int x = 1; x < Z; x++) if (o[x] | m[x]) { int n[5] = {n1, n2, n3, x, Z - x}; ll G = 0, X = 0, X2 = 0, M = 0, Vv = 0, Tm = 0, S1 = 0, S2 = 0; double S = 0, Q = 0; for (int i = 0; i < 5; i++) { G += g[e[i]] * n[i]; X += chi[e[i]] * n[i]; X2 += chi[e[i]] * chi[e[i]] * n[i]; M += ms[e[i]] * n[i]; Vv += vo[e[i]] * n[i]; Tm += T[e[i]] * n[i]; S1 += r[e[i]] * n[i]; S2 += r[e[i]] * r[e[i]] * n[i]; S += ph[n[i]]; for (int j = i + 1; j < 5; j++) Q += h[i][j] * n[i] * n[j]; }
        // entropy >= 1.35 R, mismatch < 6.6 %, spread of electronegativity relative to its mean < 10 %, enthalpy -15 to 5, density <= 6.5, electron count < 6.87, melting >= 1800 K
        bool a = S >= 1.35 && 250000 * (N * S2 - S1 * S1) < 1089 * S1 * S1 && 100 * (N * X2 - X * X) < X * X && 4 * Q >= -15.0 * 10 * N * N && 4 * Q <= 5.0 * 10 * N * N && 2 * M <= 13 * Vv && 100 * G < 687 * N && div * Tm >= 180000LL * N; o[x] &= a; m[x] &= a; cnt += o[x]; amb += m[x]; if (a && fabs(S - 1.35) < 1e-12) { printf("entropy too close to 1.35\n"); } } }
      if (amb) for (int x = 1; x < Z; x++) if (m[x]) { int n[5] = {n1, n2, n3, x, Z - x}; qd S = 0; ll Q = 0, Tt = 0; for (int i = 0; i < 5; i++) { qd y = (qd)n[i] / N; S -= y * logq(y); Tt += T[e[i]] * n[i]; for (int j = i + 1; j < 5; j++) Q += H[e[i] * E + e[j]] * n[i] * n[j]; } qd l = Kq * Tt * S, q = Q < 0 ? -Q : Q; bool a = l >= q; cnt += (int)a - (int)o[x]; nearT++;
          #pragma omp critical
          { double gp = Q ? (double)fabsq(l / q - 1) : 1; if (gp < closest) closest = gp; } }
      total += cnt; } }
  printf("metals %d N %d table step %s question %d: library %lld answers %lld, decided with 113 bits %lld, closest %.3g\n", E, N, div == 1 ? "0.01 K" : "0.1 K", qu, lib, total, nearT, closest); return 0; }
