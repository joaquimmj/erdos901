"""Two quick floating-point checks for NOTES.md.
(1) Near-regular hypergraphs: max(balanced-colouring bound, two-witness bound with the forced overlap
    weight beta_eff = lambda*2^lambda), minimised over lambda = n(n-1)/v; compared to CK's sqrt(n/ln n).
(2) Upper bound: smallest k for which the first moment over balanced colourings can succeed for iid edges
    (Proposition 6): k_min(v) = ln C(v,v/2) / (-ln(1-qbar(v))), minimised over v; compared to (e ln2/4) n^2 2^n.
"""
import math

def log_qbar(n, v):
    # qbar = 2 C(v/2,n)/C(v,n) for even v, in log
    h = v // 2
    if h < n: return -math.inf
    return math.log(2) + sum(math.log((h - i) / (v - i)) for i in range(n))

def part1(n):
    worst = (math.inf, None)
    for i in range(1, 400):
        lam = i * 0.05
        v = 2 * round(n * (n - 1) / lam / 2)
        lq = log_qbar(n, v)
        t_bal = math.exp(-lq) / 2 ** n            # k < 1/qbar
        beta = max(0.5, lam * 2 ** lam)
        t_two = math.sqrt(n / (8 + 2 * math.log(2 * beta)))
        best = max(t_bal, t_two)
        if best < worst[0]: worst = (best, lam)
    return worst

def part2(n):
    best = (math.inf, None)
    v = 2 * n
    while v < 8 * n * n:
        lq = log_qbar(n, v)
        if lq > -math.inf:
            q = math.exp(lq)
            lc = math.lgamma(v + 1) - 2 * math.lgamma(v // 2 + 1)
            k = lc / (-math.log1p(-q))
            if k < best[0]: best = (k, v)
        v += 2
    return best

for n in [10, 20, 50, 100, 200, 500, 1000]:
    w, lam = part1(n)
    print(f"n={n}: regular worst t={w:.3f} at lambda={lam:.2f}; t/sqrt(n/ln n)={w/math.sqrt(n/math.log(n)):.3f}")
for n in [5, 6, 7, 10, 20, 50, 100]:
    k, v = part2(n)
    print(f"n={n}: iid first moment needs k >= {k:.4g} (best v={v}); ratio to (e ln2/4) n^2 2^n = {k/(math.e*math.log(2)/4*n*n*2**n):.3f}")
