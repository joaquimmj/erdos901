// The integers of SPEC43.md 4.7: for every ordered 4-type m (with orbit o) and every word (u_1..u_k) of regions, the weight
// prod_t (current m_{u_t}) is added to A[p,q,o], p = [|e0∩e1|, (u_t mod 4)], q = [|e2∩e3|, (u_t div 4)], if p <= q and both keys are listed.
// A key [i, d_1..d_k] is coded as i + 6 (d_1 4^{k-1} + ... + d_k).
// stdin (text): k ntypes nkeys, the listed key codes, then ntypes lines: m_0 .. m_15 o.      stdout (binary): records of 4 int64: p q o A
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <unordered_map>
#include <vector>
using namespace std;
int k, m[16], I, J, listed[6 * 256];
int64_t orbit_;
unordered_map<uint64_t, int64_t> A;

void place(int t, int64_t w, int a, int b) {
  if (t == k) {
    int p = I + 6 * a, q = J + 6 * b;
    if (p <= q && listed[p] && listed[q]) A[((uint64_t)(p * 1536 + q) << 32) | orbit_] += w;
    return;
  }
  for (int u = 0; u < 16; u++) if (m[u] > 0) {
    int c = m[u]--;
    place(t + 1, w * c, 4 * a + u % 4, 4 * b + u / 4);
    m[u]++;
  }
}

int main() {
  int n, nk, x;
  if (scanf("%d %d %d", &k, &n, &nk) != 3 || k < 1 || k > 4) return 2;
  while (nk--) { if (scanf("%d", &x) != 1 || x < 0 || x >= 6 * (1 << 2 * k)) return 2; listed[x] = 1; }
  while (n--) {
    for (int u = 0; u < 16; u++) if (scanf("%d", m + u) != 1 || m[u] < 0 || m[u] > 100) return 2;
    if (scanf("%d", &x) != 1 || x < 0) return 2;
    orbit_ = x; I = m[3] + m[7] + m[11] + m[15]; J = m[12] + m[13] + m[14] + m[15];
    place(0, 1, 0, 0);
  }
  for (auto &e : A) { int64_t r[4] = {(int64_t)(e.first >> 32) / 1536, (int64_t)(e.first >> 32) % 1536, (int64_t)(e.first & 0xffffffff), e.second}; fwrite(r, 8, 4, stdout); }
  return ferror(stdout) || fflush(stdout) ? 2 : 0;
}
