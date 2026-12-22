// Exact test of p(X) >= 0 on all integer X >= 0 with total <= N that satisfy (i) (X covers every colouring), (iii) and (iv) (pair counting)
// (SPEC43, 3.6 and section 6).  Every X with total <= N is visited; (i), (iii), (iv) are only looked at where p could be negative.
// stdin:  h N exch nmon threads K s b, then nmon lines:  deg c_1..c_deg P Q     (P exact integer coefficient, Q lower bound, both G-invariant),
//         then the number of conditions (iv) and for each its coefficients w_0..w_{nc-1} and its bound r (computed by check43.py, all < 2^40)
// The caller guarantees  Q_k * 2^e <= P_k,  sum |Q_k| N^deg_k < 2^62,  sum |P_k| N^deg_k < 2^126  (N >= 1).
// Monomials are >= 0 on X >= 0, so Q(X) >= 0 implies P(X) >= 0; when Q(X) < 0 and X covers, P(X) is evaluated exactly.
// Overflow: a coefficient of a partially substituted Q, and every Horner partial sum, is a sum of terms Q_k * (product of at most
// deg_k numbers <= N) with distinct k, hence bounded by sum |Q_k| N^deg_k < 2^62.
// stdout: "OK visited"  or  "NEG x_0 .. x_{nc-1}"
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
using namespace std;
typedef int64_t I;
typedef __int128 L;

// Polynomials of degree <= 4 in n variables, graded order; inside degree d: blocks by the exponent a = 0..d of the first variable,
// each block being the degree d-a part of the order for n-1 variables.
constexpr int cnt(int n, int d) { if (d == 0) return 1; if (n == 0) return 0; int r = 1; for (int i = 1; i <= d; i++) r = r * (n + i - 1) / i; return r; }
constexpr int off(int n, int d) { int s = 0; for (int e = 0; e < d; e++) s += cnt(n, e); return s; }
constexpr int blk(int n, int d, int a) { int s = 0; for (int b = 0; b < a; b++) s += cnt(n - 1, d - b); return s; }

struct Mon { vector<int> c; L p; I q; };
int h, N, exch, nc, order_[16], cap_[16];
vector<Mon> mons;
vector<char> covers;
struct Pair { I w[16]; I r; };         // (iii), (iv): sum_c w[c] X[c] <= r
vector<Pair> pairs;
atomic<long long> ticket{0};
atomic<bool> stop{false};
int bad[16];
atomic<int> nbad{0};

struct Worker {
  int x[16]; long long visited = 0, seen = 0, mine = -1; int split;

  void suspect() {               // Q < 0 at x
    int X[16], sup = 0;
    for (int i = 0; i < nc; i++) { X[order_[i]] = x[i]; if (x[i]) sup |= 1 << order_[i]; }
    if (!covers[sup]) return;
    for (auto &g : pairs) { I t = 0; for (int c = 0; c < nc; c++) t += g.w[c] * X[c]; if (t > g.r) return; }
    L s = 0;
    for (auto &m : mons) { L t = m.p; for (int c : m.c) t *= X[c]; s += t; }
    if (s >= 0) return;
    if (nbad.fetch_add(1) == 0) { for (int i = 0; i < nc; i++) bad[i] = X[i]; }
    stop = true;
  }

  template <int n> void rec(const I *P, int rem) {
    const int lev = nc - n;
    if (lev == split) {          // one unit of parallel work
      long long id = seen++;
      if (mine < 0) mine = ticket.fetch_add(1);
      if (id != mine) return;
      mine = -1;
    }
    if (stop) return;
    const int top = cap_[lev] >= 0 && x[cap_[lev]] < rem ? x[cap_[lev]] : rem;
    if constexpr (n == 1) {
      I worst = 0;
      for (I t = 0; t <= top; t++) { I r = (((P[4] * t + P[3]) * t + P[2]) * t + P[1]) * t + P[0]; worst |= r; }
      visited += top + 1;
      if (worst < 0)             // sign bit set iff some value is negative
        for (I t = 0; t <= top; t++) { I r = (((P[4] * t + P[3]) * t + P[2]) * t + P[1]) * t + P[0]; if (r < 0) { x[lev] = (int)t; suspect(); } }
    } else {
      I Q[off(n - 1, 5)];
      for (int t = 0; t <= top; t++) {
        sub<n, 0>(P, Q, t); sub<n, 1>(P, Q, t); sub<n, 2>(P, Q, t); sub<n, 3>(P, Q, t); sub<n, 4>(P, Q, t);
        x[lev] = t;
        rec<n - 1>(Q, rem - t);
      }
    }
  }
  template <int n, int d> static inline void sub(const I *P, I *Q, I t) {   // degree d part of P(t, .)
    constexpr int k = cnt(n - 1, d);
    I *q = Q + off(n - 1, d);
    constexpr int A = 4 - d;
    const I *p[5];
    for (int a = 0; a <= A; a++) p[a] = P + off(n, d + a) + blk(n, d + a, a);
    for (int j = 0; j < k; j++) { I r = p[A][j]; for (int a = A - 1; a >= 0; a--) r = r * t + p[a][j]; q[j] = r; }
  }
};

int index_of(const int *e, int n) {   // position of the monomial with exponents e[0..n-1]
  int d = 0; for (int i = 0; i < n; i++) d += e[i];
  int pos = off(n, d);
  for (int i = 0; i < n; i++) { pos += blk(n - i, d, e[i]); d -= e[i]; }
  return pos;
}

L parse(const string &s) { L r = 0; size_t i = s[0] == '-'; for (; i < s.size(); i++) r = r * 10 + (s[i] - '0'); return s[0] == '-' ? -r : r; }

template <int n> int run(int nt) {
  vector<I> P(off(n, 5), 0);
  int where[16];
  for (int i = 0; i < nc; i++) where[order_[i]] = i;
  for (auto &m : mons) { int e[16] = {0}; for (int c : m.c) e[where[c]]++; P[index_of(e, n)] += m.q; }
  vector<Worker> w(nt);
  vector<thread> th;
  for (auto &k : w) { k.split = h == 3 ? 5 : 2; th.emplace_back([&] { k.template rec<n>(P.data(), N); }); }
  for (auto &t : th) t.join();
  if (nbad) { printf("NEG"); for (int i = 0; i < nc; i++) printf(" %d", bad[i]); printf("\n"); return 0; }
  long long s = 0; for (auto &k : w) s += k.visited;
  printf("OK %lld\n", s);
  return 0;
}

int main() {
  int nm, nt, K, s, b;
  if (!(cin >> h >> N >> exch >> nm >> nt >> K >> s >> b) || h < 1 || h > 3 || N < 1 || nt < 1 || K < 1 || s < 1 || b < 1) return 2;
  for (int i = 0; i < nm; i++) {
    int d; if (!(cin >> d) || d < 0 || d > 4) return 2;
    Mon m; m.c.resize(d);
    for (int &c : m.c) if (!(cin >> c) || c < 0 || c >= 2 << h) return 2;
    string a, b; if (!(cin >> a >> b)) return 2;
    m.p = parse(a); m.q = (I)parse(b); mons.push_back(m);
  }
  nc = 2 << h;
  const int H = 1 << h;
  covers.assign(1 << nc, 0);
  for (int sup = 0; sup < 1 << nc; sup++) {
    bool all = true;
    for (int A = 0; A < H && all; A++) {
      bool one = false;
      for (int U = 0; U < H; U++) one |= ((U & ~A) == 0 && (sup >> U & 1)) || ((U & A) == 0 && (sup >> (H + U) & 1));
      all = one;
    }
    covers[sup] = all;
  }
  for (int A = 0; A < H; A++) for (int B = 0; B < H; B++) {
    if (A & B) continue;         // A = free vertices coloured red, B = blue, the rest uncoloured
    Pair g{}; g.r = 6 * K - (s + __builtin_popcount(A)) * (b + __builtin_popcount(B));
    for (int U = 0; U < H; U++) {
      int a = __builtin_popcount(U & A), c = __builtin_popcount(U & B), o = 5 - __builtin_popcount(U);
      g.w[U] = 6 - (o + a) * c; g.w[H + U] = 6 - a * (o + c);
    }
    pairs.push_back(g);
  }
  int ne; if (!(cin >> ne) || ne < 0) return 2;
  for (; ne; ne--) { Pair g{}; for (int c = 0; c < nc; c++) if (!(cin >> g.w[c]) || g.w[c] < 0) return 2; if (!(cin >> g.r)) return 2; pairs.push_back(g); }
  // red classes of single free vertices first (decreasing), then the two classes of the empty set (decreasing if colours may be exchanged)
  int k = 0;
  for (int i = 0; i < nc; i++) cap_[i] = -1;
  for (int t = 0; t < h; t++) { if (t) cap_[k] = k - 1; order_[k++] = 1 << t; }
  order_[k++] = 0;
  if (exch) cap_[k] = k - 1;
  order_[k++] = H;
  for (int c = 0; c < nc; c++) { bool in = false; for (int i = 0; i < k; i++) in |= order_[i] == c; if (!in) order_[k++] = c; }
  return h == 1 ? run<4>(nt) : h == 2 ? run<8>(nt) : run<16>(nt);
}
