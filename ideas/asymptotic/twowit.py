"""Numerical evaluation (floating point) of the Cherkashin-Kozik failure bound and of the
two-witness refinement (Lemma 3 of NOTES.md).  Everything is computed in log scale.

B_CK(k,p)  = 2 k a^n + P1 * int_a^b x^{n-1} (1-x)^{n-1} dx
B_2 (k,p)  = 2 k a^n + P1 * int_a^b x^{n-1} Q(x) dx,
   Q(x) = (n-1) int_x^1 (1-y)^{n-2} min(1, D y^{n-1}) dy
with a=(1-p)/2, b=(1+p)/2, P1 <= min(k^2, n k Delta), D = overlap-weighted degree bound.
Usage: python3 twowit.py n beta   (Delta = D = beta*k/n)
"""
import sys
import numpy as np

def logsumexp(v):
    m = np.max(v)
    return m + np.log(np.sum(np.exp(v - m)))

def log_int(logf, lo, hi, m=4000):
    # trapezoid-like integral of exp(logf) over [lo,hi], in log scale
    if hi <= lo:
        return -np.inf
    ys = np.linspace(lo, hi, m)
    w = np.full(m, (hi - lo) / (m - 1)); w[0] *= 0.5; w[-1] *= 0.5
    return logsumexp(logf(ys) + np.log(w))

def logQ(x, n, logD):
    # log of (n-1) int_x^1 (1-y)^{n-2} min(1, D y^{n-1}) dy
    ystar = min(1.0, np.exp(-logD / (n - 1))) if logD > 0 else 1.0
    f = lambda y: (n - 2) * np.log1p(-np.minimum(y, 1 - 1e-300)) + np.minimum(0.0, logD + (n - 1) * np.log(y))
    hi = min(1.0 - 1e-12, max(x, ystar) + 80.0 / n)
    return np.log(n - 1) + log_int(f, x, hi, 6000)

def bounds(n, logk, logDelta, p, xs=200):
    a, b = (1 - p) / 2, (1 + p) / 2
    logA = np.log(2) + logk + n * np.log(a)
    logP1 = min(2 * logk, np.log(n) + logk + logDelta)
    X = np.linspace(a, b, xs)
    w = np.full(xs, (b - a) / (xs - 1)); w[0] *= .5; w[-1] *= .5
    lck = logsumexp((n - 1) * np.log(X) + (n - 1) * np.log1p(-X) + np.log(w))
    l2 = logsumexp(np.array([(n - 1) * np.log(x) + logQ(x, n, logDelta) for x in X]) + np.log(w))
    return np.exp(logA), np.exp(logP1 + lck), np.exp(logP1 + l2)

def best(n, logk, logDelta, which):
    # minimise the bound over p (coarse scan then refine)
    best = (np.inf, None)
    for p in np.linspace(0.2 / n, 12 * np.log(n) / n, 40):
        A, C, T = bounds(n, logk, logDelta, p, 60)
        v = A + (C if which == 'ck' else T)
        if v < best[0]:
            best = (v, p)
    return best

def maxt(n, beta, which):
    # largest t = k/2^n with bound < 1, Delta = beta*k/n (bisection on log t)
    lo, hi = -3.0, np.log(n) + 3
    for _ in range(30):
        mid = (lo + hi) / 2
        logk = n * np.log(2) + mid
        logDelta = np.log(beta) + logk - np.log(n)
        v, _ = best(n, logk, logDelta, which)
        if v < 1: lo = mid
        else: hi = mid
    return np.exp(lo)

if __name__ == '__main__':
    beta = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    for n in [int(s) for s in sys.argv[1].split(',')]:
        tck = maxt(n, beta, 'ck'); t2 = maxt(n, beta, 'two')
        print(f"n={n} beta={beta}: t_CK={tck:.4f} (t/sqrt(n/ln n)={tck/np.sqrt(n/np.log(n)):.3f})"
              f"  t_2={t2:.4f} (t/sqrt n={t2/np.sqrt(n):.3f})  ratio={t2/tck:.3f}", flush=True)
