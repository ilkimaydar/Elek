// The designer's query counted on the whole main library by a program that shares no code, no table format and no idea with the search: every set of five metals, every amount, physical formulas in doubles.
// Omega >= 1.1, mismatch <= 6.6 %, electron count < 6.87, density < 9 g/cm3, melting temperature >= 2273 K, supply index <= 4500 averaged over the mass.
// From the recount of the independent reader (recounts/mat5_masses.cpp): same formulas; new are the threads, the share of the work, and the count of alloys that lie too close to a limit with a logarithm.
// Sums are whole numbers below 2^53, so doubles hold them exactly. Alloys are left out only where one weighted sum alone rules them out: with the first amounts fixed, the rest of the atoms cannot bring the sum to the right side of its limit even if all of them were the most favourable metal. SKIP=0 switches this off, so that every alloy is computed.
// argv: file (E, per metal: name r T*100 col mass*1e8 vol*1e8 hhi; then H*10), N, threads, parts, part, seconds
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long long ll;
int main(int c, char** v) { ifstream f(v[1]); int E; f >> E; vector<string> nm(E); vector<array<double, 6>> P(E); for (int i = 0; i < E; i++) { f >> nm[i]; for (auto& x : P[i]) f >> x; } vector<double> H(E * E); for (auto& x : H) f >> x;
  const int N = atoi(v[2]), th = atoi(v[3]), parts = atoi(v[4]), part = atoi(v[5]); const double limit = atof(v[6]); const bool skip = !getenv("SKIP") || atoi(getenv("SKIP"));
  vector<double> ph(N + 1, 0); for (int n = 1; n < N; n++) ph[n] = -(double)n / N * log((double)n / N); const double K = 8.314462618 / (100.0 * N) * (10.0 * N * N) / 4400; const double* p = ph.data();
  vector<array<int, 5>> sets; ll z = 0; for (int a = 0; a < E; a++) for (int b = a + 1; b < E; b++) for (int d = b + 1; d < E; d++) for (int e = d + 1; e < E; e++) for (int h = e + 1; h < E; h++) if (z++ % parts == part) sets.push_back({a, b, d, e, h});
  ll A = 0, lib = 0, computed = 0, close = 0, done = 0, setsum = 0; double nearest = 1; const double t0 = omp_get_wtime();
  #pragma omp parallel for schedule(dynamic, 4) num_threads(th) reduction(+ : A, lib, computed, close, done, setsum) reduction(min : nearest)
  for (size_t u = 0; u < sets.size(); u++) { if (omp_get_wtime() - t0 > limit) continue; const auto s = sets[u]; double W[5][5], R[5], M[5][5];
    for (int i = 0; i < 5; i++) { auto& q = P[s[i]]; R[i] = q[0]; W[0][i] = 100 * q[2] - 687; W[1][i] = q[1] - 227300; W[2][i] = q[3] - 9 * q[4]; W[3][i] = q[3] * ((q[5] - 4500) / 100); W[4][i] = q[1]; for (int j = 0; j < 5; j++) M[i][j] = H[s[i] * E + s[j]]; }
    double mn[5][6], mx[5][6]; for (int k = 0; k < 4; k++) { mn[k][5] = 1e300; mx[k][5] = -1e300; for (int j = 4; j >= 0; j--) { mn[k][j] = min(mn[k][j + 1], W[k][j]); mx[k][j] = max(mx[k][j + 1], W[k][j]); } }
    // w: sums of the fixed part, r: atoms that are left for the metals j, ..., 4
    auto out = [&](const double* w, int r, int j) { return skip && (w[0] + r * mn[0][j] >= 0 || w[1] + r * mx[1][j] < 0 || w[2] + r * mn[2][j] >= 0 || w[3] + r * mn[3][j] > 0); };
    auto ways = [](ll r, int k) { ll b = 1; for (int i = 0; i < k - 1; i++) b = b * (r - 1 - i) / (i + 1); return r < k ? 0 : b; }; // amounts of k metals that add to r
    ll a0 = 0; const double none[5] = {0, 0, 0, 0, 0}; if (out(none, N, 0)) { lib += ways(N, 5); done++; continue; }
    for (int x = 1; x <= N - 4; x++) { double wx[5]; for (int k = 0; k < 5; k++) wx[k] = x * W[k][0]; if (out(wx, N - x, 1)) { lib += ways(N - x, 4); continue; }
    for (int y = 1; x + y <= N - 3; y++) { double wy[5]; for (int k = 0; k < 5; k++) wy[k] = wx[k] + y * W[k][1]; if (out(wy, N - x - y, 2)) { lib += ways(N - x - y, 3); continue; }
    for (int z = 1; x + y + z <= N - 2; z++) { const int Z = N - x - y - z; lib += Z - 1; double w0[5]; for (int k = 0; k < 5; k++) w0[k] = wy[k] + z * W[k][2]; if (out(w0, Z, 3)) continue;
      computed += Z - 1; const double a1 = x * R[0] + y * R[1] + z * R[2], a2 = x * R[0] * R[0] + y * R[1] * R[1] + z * R[2] * R[2], S0 = p[x] + p[y] + p[z], q0 = M[0][1] * x * y + M[0][2] * x * z + M[1][2] * y * z, q3 = M[0][3] * x + M[1][3] * y + M[2][3] * z, q4 = M[0][4] * x + M[1][4] * y + M[2][4] * z; int c1 = 0, nr = 0;
      #pragma omp simd reduction(+ : c1, nr)
      for (int w = 1; w < Z; w++) { const double n4 = w, n5 = Z - w, S1 = a1 + n4 * R[3] + n5 * R[4], S2 = a2 + n4 * R[3] * R[3] + n5 * R[4] * R[4], V = N * S2 - S1 * S1, L = (w0[4] + n4 * W[4][3] + n5 * W[4][4]) * (S0 + p[w] + p[Z - w]) * K, Q = fabs(q0 + q3 * n4 + q4 * n5 + M[3][4] * n4 * n5);
        const int k = (w0[0] + n4 * W[0][3] + n5 * W[0][4] < 0) & (w0[1] + n4 * W[1][3] + n5 * W[1][4] >= 0) & (w0[2] + n4 * W[2][3] + n5 * W[2][4] < 0) & (w0[3] + n4 * W[3][3] + n5 * W[3][4] <= 0) & (250000.0 * V <= 1089.0 * S1 * S1); c1 += k & (L >= Q); nr += k & (fabs(L - Q) <= 1e-10 * Q); }
      a0 += c1; close += nr; } } }
    A += a0; setsum += a0 * (ll)(u + 1); done++; }
  printf("{\"metals\":%d,\"N\":%d,\"parts\":%d,\"part\":%d,\"sets\":%zu,\"sets_done\":%lld,\"library\":%lld,\"computed\":%lld,\"answers\":%lld,\"closer_than_1e-10_to_the_limit_on_omega\":%lld,\"seconds\":%.1f,\"threads\":%d}\n", E, N, parts, part, sets.size(), done, lib, computed, A, close, omp_get_wtime() - t0, th); return 0; }
