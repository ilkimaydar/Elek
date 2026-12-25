// certain_recount.cpp: the answers and the certain and possible answers of the four selective counts on the whole main library, by a program that shares no code, no table format and no bound with the search (the writing step, 2026-12-25).
// Frame: the recount of the independent reader (full_recount.cpp): every set of five metals, every amount, physical formulas in doubles. An amount is left out only where one weighted sum alone (electron count, melting temperature, density, supply index)
// rules it out, which errors of radii and enthalpies do not touch. SKIP=0 switches this off, so that every alloy is computed.
// New: four queries, and for each up to seven tables: the nominal one, and all or some tables whose radii are off by eps (root mean square over the atoms) and whose pair enthalpies are off by eta each, in the closed form of Theorem 1 for the single alloy:
// spread <= t * mean holds for all tables exactly when it holds with all radii less D, for some exactly when it holds with all radii plus D, D = eps sqrt(1 + t^2) / t; the enthalpy changes by at most eta * P.
// D is counted twice: rounded up to whole quarters of a picometre, as the search does it on the main library (UNIT: parts of a picometre on other libraries), and with all digits.
// argv: file of full_tables.py (E, per metal: name r T*100 col mass*1e8 vol*1e8 hhi; then H*10), file with chi*100 per metal, query 0..3, N, threads, parts, part, seconds
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long long ll;
// limits: electron count lo <= . < hi (or <=), melting temperature, density, supply; mismatch t in percent; entropy; enthalpy window; Omega; spread of the electronegativity
struct Query { const char* name; double vLo, vHi; bool vHiClosed; double tm, rho; bool rhoClosed; double hhi; double t10; bool tClosed; double ent; double hLo, hHi; bool omega; int chi; }; // t10: ten times the mismatch in percent; chi: 0 none, 1 relative spread below 10 percent, 2 spread at most 0.2
static const Query QQ[4] = {
    {"running question", -1e9, 687, false, 227300, 9, false, 4500, 66, true, 0, -1e18, 1e18, true, 0},
    {"light bcc", -1e9, 687, false, 180000, 6.5, true, -1, 66, false, 1.35, -15, 5, true, 1},
    {"light fcc", 800, 1e9, true, -1, 7, true, -1, 66, true, 1.35, -15, 5, true, 0},
    {"narrow refractory", 430, 460, true, 230000, 8, true, -1, 50, true, 1.35, -5, 5, false, 2}};
struct Tab { int kind; double eps, eta; }; // kind 0 nominal, 1 all, -1 some
static const Tab TT[7] = {{0, 0, 0}, {1, 1, 2}, {1, 2, 5}, {1, 6, 5}, {-1, 1, 2}, {-1, 2, 5}, {-1, 6, 5}}; const int NTAB = 7; // the nominal table and the errors that leave fewer answers come first with ROWS=4
int main(int c, char** v) {
  ifstream f(v[1]); int E; f >> E; vector<string> nm(E); vector<array<double, 6>> P(E); for (int i = 0; i < E; i++) { f >> nm[i]; for (auto& x : P[i]) f >> x; } vector<double> H(E * E); for (auto& x : H) f >> x;
  ifstream g(v[2]); vector<double> chi(E); for (auto& x : chi) g >> x; const Query q = QQ[atoi(v[3])];
  const int N = atoi(v[4]), th = atoi(v[5]), parts = atoi(v[6]), part = atoi(v[7]); const double limit = atof(v[8]); const bool skip = !getenv("SKIP") || atoi(getenv("SKIP"));
  vector<double> ph(N + 1, 0); for (int n = 1; n < N; n++) ph[n] = -(double)n / N * log((double)n / N); const double* p = ph.data();
  const double K = 8.314462618 / (100.0 * N) * (10.0 * N * N) / 4400; // Omega >= 1.1: T S K >= |Q|, T the sum of n * 100 T_i, Q the sum of 10 H_ij n_i n_j
  const double tr = q.t10 / 1000, t2 = q.t10 * q.t10, r1 = sqrt(1 + tr * tr) / tr; // V <= t^2 S^2 as 1e6 V <= t10^2 S^2
  const double unit = getenv("UNIT") ? atof(getenv("UNIT")) : 4; double DR[NTAB], DX[NTAB], ET[NTAB]; for (int k = 0; k < NTAB; k++) { const double d = TT[k].eps * r1; DR[k] = TT[k].kind * ceil(unit * d - 1e-12) / unit * N; DX[k] = TT[k].kind * d * N; ET[k] = TT[k].kind * TT[k].eta * 10; } // taken from the sum of the radii; added to |Q| per pair
  const double qLo = q.hLo * 10 * N * N / 4, qHi = q.hHi * 10 * N * N / 4;
  // the most lenient table: largest addition to the radii (LS), largest gain in the enthalpy (LE); rows that a query does not need are left out with ROWS
  const int NT = getenv("ROWS") ? min(NTAB, atoi(getenv("ROWS"))) : NTAB; const int noOm = !q.omega; int LS = 0, LE = 0; for (int k = 1; k < NT; k++) { if (min(DR[k], DX[k]) < min(DR[LS], DX[LS])) LS = k; if (ET[k] < ET[LE]) LE = k; }
  vector<array<int, 5>> sets; ll z = 0; for (int a = 0; a < E; a++) for (int b = a + 1; b < E; b++) for (int d = b + 1; d < E; d++) for (int e = d + 1; e < E; e++) for (int h = e + 1; h < E; h++) if (z++ % parts == part) sets.push_back({a, b, d, e, h});
  ll A[NTAB] = {0}, X[NTAB] = {0}, lib = 0, computed = 0, done = 0, close = 0; const double t0 = omp_get_wtime();
  #pragma omp parallel for schedule(dynamic, 4) num_threads(th) reduction(+ : A, X, lib, computed, done, close)
  for (size_t u = 0; u < sets.size(); u++) { if (omp_get_wtime() - t0 > limit) continue; const auto s = sets[u]; double R[5], C[5], W[5][5], M[5][5];
    // W0 electron count above its upper limit, W1 below its lower limit, W2 melting temperature below, W3 density above, W4 supply above; an alloy meets a limit when the sum is < 0 or, where the limit is closed, <= 0
    for (int i = 0; i < 5; i++) { auto& a = P[s[i]]; R[i] = a[0]; C[i] = chi[s[i]]; W[0][i] = q.vHi > 1e8 ? -1 : 100 * a[2] - q.vHi; W[1][i] = q.vLo < 0 ? -1 : q.vLo - 100 * a[2]; W[2][i] = q.tm < 0 ? -1 : q.tm - a[1]; W[3][i] = 2 * a[3] - 2 * q.rho * a[4]; W[4][i] = q.hhi < 0 ? -1 : a[3] * ((a[5] - q.hhi) / 100); for (int j = 0; j < 5; j++) M[i][j] = H[s[i] * E + s[j]]; }
    const bool cl[5] = {q.vHiClosed, true, true, q.rhoClosed, true}; double T[5]; for (int i = 0; i < 5; i++) T[i] = P[s[i]][1];
    double mn[5][6]; for (int k = 0; k < 5; k++) { mn[k][5] = 1e300; for (int j = 4; j >= 0; j--) mn[k][j] = min(mn[k][j + 1], W[k][j]); }
    auto out = [&](const double* w, int r, int j) { if (!skip) return false; for (int k = 0; k < 5; k++) { const double x = w[k] + r * mn[k][j]; if (cl[k] ? x > 0 : x >= 0) return true; } return false; };
    auto ways = [](ll r, int k) { ll b = 1; for (int i = 0; i < k - 1; i++) b = b * (r - 1 - i) / (i + 1); return r < k ? 0 : b; };
    const double none[5] = {0, 0, 0, 0, 0}; if (out(none, N, 0)) { lib += ways(N, 5); done++; continue; }
    for (int x = 1; x <= N - 4; x++) { double wx[5]; for (int k = 0; k < 5; k++) wx[k] = x * W[k][0]; if (out(wx, N - x, 1)) { lib += ways(N - x, 4); continue; }
    for (int y = 1; x + y <= N - 3; y++) { double wy[5]; for (int k = 0; k < 5; k++) wy[k] = wx[k] + y * W[k][1]; if (out(wy, N - x - y, 2)) { lib += ways(N - x - y, 3); continue; }
    for (int z = 1; x + y + z <= N - 2; z++) { const int Z = N - x - y - z; lib += Z - 1; double w0[5]; for (int k = 0; k < 5; k++) w0[k] = wy[k] + z * W[k][2]; if (out(w0, Z, 3)) continue;
      computed += Z - 1; const double a1 = x * R[0] + y * R[1] + z * R[2], a2 = x * R[0] * R[0] + y * R[1] * R[1] + z * R[2] * R[2], b1 = x * C[0] + y * C[1] + z * C[2], b2 = x * C[0] * C[0] + y * C[1] * C[1] + z * C[2] * C[2], S0 = p[x] + p[y] + p[z], q0 = M[0][1] * x * y + M[0][2] * x * z + M[1][2] * y * z, q3 = M[0][3] * x + M[1][3] * y + M[2][3] * z, q4 = M[0][4] * x + M[1][4] * y + M[2][4] * z, tt = x * T[0] + y * T[1] + z * T[2], n2 = x * x + y * y + z * z;
      // first pass, without storing anything: is there an alloy on this line that meets the limits for the most lenient table? Second pass only then
      const double tp0 = ET[LE], dr0 = min(DR[LS], DX[LS]), cv = 1e6; int any = 0;
      #pragma omp simd reduction(+ : any)
      for (int w = 1; w < Z; w++) { const double n4 = w, n5 = Z - w, S1 = a1 + n4 * R[3] + n5 * R[4], S2 = a2 + n4 * R[3] * R[3] + n5 * R[4] * R[4], V = N * S2 - S1 * S1, L = (tt + n4 * T[3] + n5 * T[4]) * (S0 + p[w] + p[Z - w]) * K, Pn = 0.5 * ((double)N * N - n2 - n4 * n4 - n5 * n5), Qa = fabs(q0 + q3 * n4 + q4 * n5 + M[3][4] * n4 * n5) + tp0 * Pn, sr = S1 - dr0;
        any += (w0[0] + n4 * W[0][3] + n5 * W[0][4] <= 0) & (w0[1] + n4 * W[1][3] + n5 * W[1][4] <= 0) & (w0[2] + n4 * W[2][3] + n5 * W[2][4] <= 0) & (w0[3] + n4 * W[3][3] + n5 * W[3][4] <= 0) & (w0[4] + n4 * W[4][3] + n5 * W[4][4] <= 0) & (cv * V <= t2 * sr * sr) & ((L >= Qa * (1 - 1e-9)) | noOm); }
      if (!any) continue;
      int cA[NTAB] = {0}, cX[NTAB] = {0}; alignas(64) double sV[256], sS[256], sL[256], sQ[256], sP[256]; alignas(64) int ok[256]; int nr = 0; any = 0;
      #pragma omp simd reduction(+ : any, nr)
      for (int w = 1; w < Z; w++) { const double n4 = w, n5 = Z - w, S1 = a1 + n4 * R[3] + n5 * R[4], S2 = a2 + n4 * R[3] * R[3] + n5 * R[4] * R[4], B1 = b1 + n4 * C[3] + n5 * C[4], B2 = b2 + n4 * C[3] * C[3] + n5 * C[4] * C[4], Sn = S0 + p[w] + p[Z - w], VB = N * B2 - B1 * B1;
        sV[w] = N * S2 - S1 * S1; sS[w] = S1; sL[w] = (tt + n4 * T[3] + n5 * T[4]) * Sn * K; sQ[w] = q0 + q3 * n4 + q4 * n5 + M[3][4] * n4 * n5; sP[w] = 0.5 * ((double)N * N - n2 - n4 * n4 - n5 * n5);
        const double u0 = w0[0] + n4 * W[0][3] + n5 * W[0][4], u1 = w0[1] + n4 * W[1][3] + n5 * W[1][4], u2 = w0[2] + n4 * W[2][3] + n5 * W[2][4], u3 = w0[3] + n4 * W[3][3] + n5 * W[3][4], u4 = w0[4] + n4 * W[4][3] + n5 * W[4][4];
        const int k = (q.vHiClosed ? u0 <= 0 : u0 < 0) & (u1 <= 0) & (u2 <= 0) & (q.rhoClosed ? u3 <= 0 : u3 < 0) & (u4 <= 0) & (q.chi == 0 ? 1 : q.chi == 1 ? 100 * VB < B1 * B1 : VB <= 400.0 * N * N); ok[w] = k & (Sn >= q.ent); any += ok[w]; nr += k & (fabs(Sn - q.ent) <= 1e-10); } // nr: alloys so close to a limit with a logarithm that the digits of a double could matter
      close += nr; if (!any) continue;
      for (int e = 0; e < NT; e++) { const double dr = DR[e], dx = DX[e], et = ET[e]; int n1 = 0, n2_ = 0, n3 = 0;
        #pragma omp simd reduction(+ : n1, n2_, n3)
        for (int w = 1; w < Z; w++) { const double tp = et * sP[w], aq = fabs(sQ[w]) + tp, sr = sS[w] - dr, sx = sS[w] - dx; const int h0 = ok[w] & (sQ[w] + tp <= qHi) & (sQ[w] - tp >= qLo), h = h0 & (noOm | (sL[w] >= aq));
          n1 += h & (sr >= 0) & (q.tClosed ? 1e6 * sV[w] <= t2 * sr * sr : 1e6 * sV[w] < t2 * sr * sr); n2_ += h & (sx >= 0) & (q.tClosed ? 1e6 * sV[w] <= t2 * sx * sx : 1e6 * sV[w] < t2 * sx * sx); n3 += h0 & !noOm & (fabs(sL[w] - aq) <= 1e-10 * sL[w]); }
        cA[e] = n1; cX[e] = n2_; close += n3; }
      for (int e = 0; e < NT; e++) { A[e] += cA[e]; X[e] += cX[e]; } } } }
    done++; }
  printf("{\"query\":\"%s\",\"metals\":%d,\"N\":%d,\"parts\":%d,\"part\":%d,\"sets\":%zu,\"sets_done\":%lld,\"library\":%lld,\"computed\":%lld,\"close\":%lld,\"rows\":[", q.name, E, N, parts, part, sets.size(), done, lib, computed, close);
  for (int e = 0; e < NT; e++) printf("%s{\"kind\":\"%s\",\"eps\":%g,\"eta\":%g,\"answers\":%lld,\"answers_shift_not_rounded\":%lld}", e ? "," : "", TT[e].kind ? (TT[e].kind > 0 ? "all" : "some") : "nominal", TT[e].eps, TT[e].eta, A[e], X[e]);
  printf("],\"seconds\":%.1f,\"threads\":%d}\n", omp_get_wtime() - t0, th); return 0; }
