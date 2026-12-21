"""Adversarial checks of NOTES.md (floating point unless stated).
part A: Prop. 6 with odd v, and with the correct first-moment criterion E[#proper] < 2 (proper colourings
        come in complementary pairs).
part B: uniform random hypergraph (iid edges) on v = n(n-1)/lambda vertices: expected CK bound and expected
        Prop. 3 bound with the EXACT hypergeometric counts of the pairs |g & e1| = 1, e2 & g = {u}, u1 not in e2.
        E min(1,S) <= min(1, E S), so these are upper bounds on P(greedy fails) over (H, weights).
        Refutes the conjecture of NOTES.md 3.1, by hand: E[P1] = k^2 n C(v-n,n-1)/C(v,n) = (1+o(1)) k^2 lam e^{-lam}
        (error exponent O(n^3/v^2) = O(lam^2/n)). With lam = ln n, t = C sqrt(n/ln n), pn = 2 ln t:
        P(fail) <= 2/t + 4 t^2 p (1+o(1)) (ln n)/n = O(1/t + C^2 (ln n)/n) -> 0.
part C: beta_eff(true) = (n/k) E sum over e2 in W(g,u) of 2^{|e1&e2|} for the same model, versus lam 2^lam.
"""
import math, sys
import numpy as np
lg = math.lgamma
def lc(a, b): return lg(a+1)-lg(b+1)-lg(a-b+1) if 0 <= b <= a else -math.inf

def kmin(n, v, pairs):
    h = v//2
    t = [lc(h, n), lc(v-h, n)]
    s = sum(math.exp(x-lc(v, n)) for x in t if x > -math.inf)
    if s <= 0: return math.inf
    return (lc(v, h)-(math.log(2) if pairs else 0))/(-math.log1p(-s))

def partA():
    for n in (5, 6, 7, 10, 20):
        c = math.e*math.log(2)/4*n*n*2**n
        for name, vs, pr in (("even,E<1", range(2*n, 8*n*n, 2), 0), ("all v,E<1", range(2*n-1, 8*n*n), 0),
                             ("all v,E<2", range(2*n-1, 8*n*n), 1)):
            k, v = min((kmin(n, v, pr), v) for v in vs)
            print(f"A n={n} {name}: k>={k:.3f} at v={v} ratio {k/c:.4f}")

def lse(a):
    m = np.max(a); return m+math.log(np.sum(np.exp(a-m))) if m > -np.inf else -np.inf
def lint(f, lo, hi, m):
    ys = np.linspace(lo, hi, m); w = np.full(m, (hi-lo)/(m-1)); w[0] /= 2; w[-1] /= 2
    return lse(f(ys)+np.log(w))

def bounds(n, v, lt, p, xs=50, ym=700):
    lk = n*math.log(2)+lt
    a, b = (1-p)/2, (1+p)/2
    first = math.exp(math.log(2)+lk+n*math.log(a))
    lP1 = 2*lk+math.log(n)+lc(v-n, n-1)-lc(v, n)            # pairs meeting in exactly one vertex
    js = np.arange(0, n)
    lj = np.array([lc(n-1, j)+lc(v-2*n+1, n-1-j) for j in js])-lc(v, n)+lk
    keep = lj+js*math.log(2.3) > lse(lj+js*math.log(2.3))-45
    js, lj = js[keep], lj[keep]
    def S(y):
        A = lj[None, :]+np.outer(np.log(y), n-1-js); m = A.max(1)
        return m+np.log(np.exp(A-m[:, None]).sum(1))
    X = np.linspace(a, b, xs); w = np.full(xs, (b-a)/(xs-1)); w[0] /= 2; w[-1] /= 2
    ck = lse((n-1)*(np.log(X)+np.log1p(-X))+np.log(w))+lP1
    f = lambda y: (n-2)*np.log1p(-y)+np.minimum(0, S(y))
    two = lse(np.array([(n-1)*math.log(x)+math.log(n-1)+lint(f, x, min(1-1e-9, x+60/n), ym) for x in X])+np.log(w))+lP1
    return first+math.exp(min(ck, 50)), first+math.exp(min(two, 50))

def tmax(n, v, i):
    lo, hi = -2.0, 2*math.log(n)+3
    for _ in range(14):
        m = (lo+hi)/2
        if min(bounds(n, v, m, c/n, 25, 250)[i] for c in np.linspace(.3, 3*math.log(n)+2, 14)) < 1: lo = m
        else: hi = m
    return math.exp(lo)

def partB():
    for n in (50, 200, 1000):
        for lam in (.25, .5, 1, 2, 3, math.log(n)):
            v = round(n*(n-1)/lam)
            t1, t2 = tmax(n, v, 0), tmax(n, v, 1)
            print(f"B n={n} lam={lam:.2f}: t_CK={t1:.2f} t_two={t2:.2f}  /sqrt n: {t1/n**.5:.3f} {t2/n**.5:.3f}"
                  f"  t_two/sqrt(n/ln n)={t2/math.sqrt(n/math.log(n)):.3f}  balanced={math.exp(lam/2)/2:.2f}", flush=True)
    # conjecture of 3.1: v = n^2/ln n, k = C 2^n sqrt(n/ln n), C = 1, 3
    for n in (100, 1000, 5000):
        v = round(n*n/math.log(n))
        for C in (1, 3):
            t = C*math.sqrt(n/math.log(n))
            z = min(bounds(n, v, math.log(t), c/n, 25, 50)[0] for c in np.linspace(1, 4*math.log(n), 30))
            print(f"B conjecture n={n} C={C} t={t:.2f}: P(greedy fails) <= {z:.4f}", flush=True)
def partC():
    for n in (100, 1000, 5000):
        lam = math.log(n); v = round(n*(n-1)/lam)
        b = n*math.exp(lse(np.array([lc(n-1, j)+lc(v-2*n+1, n-1-j)+j*math.log(2) for j in range(n)])-lc(v, n)))
        q1 = math.exp(math.log(n)+lc(v-n, n-1)-lc(v, n))
        print(f"C n={n} lam=ln n={lam:.2f}: beta_eff={b:.2f}, NOTES value lam 2^lam={lam*2**lam:.0f}, P1/k^2={q1:.5f}")
{"A": partA, "B": partB, "C": partC}[sys.argv[1]]()
