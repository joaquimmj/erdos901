from ref import *
seed, secs = int(sys.argv[1]), float(sys.argv[2]); rng = random.Random(seed)
EX = {k: exe_of(v) for k, v in MUT.items()}
det = collections.Counter(); stat = collections.Counter()
def invariants(h, exch):   # linear and quadratic G-invariants as lists of monomials
    G = group(h, exch); n = 2 << h
    o1 = {frozenset(g[c] for g in G) for c in range(n)}; o2 = {frozenset(tuple(sorted((g[a], g[b]))) for g in G) for a in range(n) for b in range(a, n)}
    return [[(c,) for c in o] for o in o1], [list(o) for o in o2]
def sq(ms, t):  # (sum ms - t)^2
    return [(a + b, 1) for a in ms for b in ms] + [(a, -2 * t) for a in ms] + [((), t * t)]
def ev(ms, x): return sum(int(np.prod([x[c] for c in m])) for m in ms)
t0 = time.time()
while time.time() - t0 < secs:
    h = rng.choice([1, 1, 2, 2, 3]); K = rng.randint(4, {1: 20, 2: 14, 3: 12}[h]); s = rng.randint(1, 9); b = s if rng.random() < .4 else rng.randint(1, 9)
    N = bigN(K, s, b)
    if not 1 <= N <= {1: 14, 2: 8, 3: 5}[h]: continue
    exch = s == b; X = compositions(2 << h, N); cov, iii = conditions(h, K, s, b, X); allc = np.logical_and.reduce(list(iii.values())); adm = cov & allc
    viol = sum((~m).astype(int) for m in iii.values())
    kind = rng.choice(["one", "one", "tight", "tight", "adm", "nocover", "random", "random", "lin"])
    L, Q = invariants(h, exch)
    if kind in ("one", "tight", "adm", "nocover"):
        if kind == "one":      # violates exactly one inequality up to symmetry
            orb = lambda col: min(min("".join(q) for q in itertools.permutations(col)), min("".join(q) for q in itertools.permutations([{"r": "b", "b": "r", "u": "u"}[z] for z in col])) if exch else "z" * 9)
            cl = collections.defaultdict(lambda: np.zeros(len(X), bool))
            for col, m in iii.items(): cl[orb(col)] |= ~m
            k = rng.choice(list(cl)); sel = cov & cl[k] & (sum(z.astype(int) for z in cl.values()) == 1)
        elif kind == "tight":
            col = rng.choice(list(iii)); w = np.array([6 - r * l for r, l in [(sum((col[x] if type(x) is int else x) == "r" for x in e), sum((col[x] if type(x) is int else x) == "b" for x in e)) for e in edges(h)]])
            sel = adm & (X @ w == 6 * K - (s + col.count("r")) * (b + col.count("b")))
        else: sel = adm if kind == "adm" else ~cov & allc
        idx = np.flatnonzero(sel)
        if not len(idx): stat["none:" + kind] += 1; continue
        x = X[rng.choice(idx)]; p = [z for m in L + Q for z in sq(m, ev(m, x))]; d = collections.Counter()
        for k, c in p: d[tuple(sorted(k))] += 2 * c
        d[()] -= 1; p = [(tuple(rng.sample(k, len(k))), c) for k, c in d.items() if c]
        if rng.random() < .3: p = [(k, c * 10 ** 14 + 0) for k, c in p]      # 64-bit lower bound needed
    elif kind == "lin":        # thresholds along one of the inequalities, shifted by a random constant
        col = rng.choice(list(iii)); w = [6 - r * l for r, l in [(sum((col[x] if type(x) is int else x) == "r" for x in e), sum((col[x] if type(x) is int else x) == "b" for x in e)) for e in edges(h)]]
        p = [((c,), -z) for c, z in enumerate(w)] + [((), 6 * K - (s + col.count("r")) * (b + col.count("b")) - rng.choice([0, 0, 0, 1, 2]))]
    else:
        p = [(tuple(rng.choices(range(2 << h), k=rng.randint(1, 4))), rng.randint(-20, 30)) for _ in range(rng.randint(1, 12))]
        v = values(h, exch, p, X); G = len(group(h, exch)); p = [(k, c * G) for k, c in p]
        pick = rng.choice([v[adm].min() if adm.any() else 0, v[cov].min() if cov.any() else 0, v.min()]); p.append(((), -int(pick) - rng.choice([0, 0, 1])))
    v = values(h, exch, p, X); want = bool((v[adm] < 0).any())
    got = ask(h, N, exch, p, K, s, b)
    assert (got is not None) == want, (h, K, s, b, p, got)
    if got is not None:
        i = np.flatnonzero((X == np.array(got)).all(1)); assert len(i) == 1 and adm[i[0]] and v[i[0]] < 0, got
    stat["%s h=%d %s %s" % (kind, h, "s=b" if exch else "s!=b", "refuse" if want else "ACCEPT")] += 1
    if not want and (v[cov] < 0).any(): stat["accepted only thanks to (iii)"] += 1
    if not want and (v[allc] < 0).any(): stat["accepted only thanks to (i)"] += 1
    stat["total"] += 1
    if stat["total"] % 4 == 0:
        for k, e in EX.items():
            try: g = ask(h, N, exch, p, K, s, b, e) is not None
            except C.Reject: g = "R"
            if g != want: det[k, "wrongly accepts" if want else "wrongly refuses"] += 1
for k in sorted(stat): print(k, stat[k])
print("mutants:"); [print("  %-26s" % k, {w: n for (a, w), n in det.items() if a == k}) for k in MUT]
