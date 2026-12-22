# every orbit is visited (cover42 instrumented to print each X with p<0, p = -1); sanitizer build; huge coefficients
from ref import *
src = SRC.replace("if (nbad.fetch_add(1) == 0) { for (int i = 0; i < nc; i++) bad[i] = X[i]; }\n    stop = true;", "{ string o = \"X\"; for (int i = 0; i < nc; i++) o += \" \" + to_string(X[i]); o += \"\\n\"; fputs(o.c_str(), stdout); }")
assert src != SRC; e = exe_of(src); tot = 0
for h, K, s, b in [(1, 12, 3, 5), (1, 12, 5, 5), (2, 10, 3, 4), (2, 10, 4, 4), (2, 14, 6, 6), (3, 8, 2, 7), (3, 8, 4, 4), (3, 9, 5, 5), (3, 42, 14, 15), (3, 40, 15, 15)]:
    N = bigN(K, s, b); X = compositions(2 << h, N) if N <= 8 else None
    if X is None: continue
    cov, iii = conditions(h, K, s, b, X); adm = cov & np.logical_and.reduce(list(iii.values())); G = group(h, s == b)
    for th in (1, 3):
        out = subprocess.run([e], input="%d %d %d 1 %d %d %d %d\n0 -1 -1\n" % (h, N, s == b, th, K, s, b), capture_output=True, text=True).stdout.splitlines()
        seen = [tuple(map(int, l.split()[1:])) for l in out if l[0] == "X"]; orb = {tuple(x[g.index(c)] for c in range(2 << h)) for x in set(seen) for g in G}
        assert orb == set(map(tuple, X[adm].tolist())), (h, K, s, b); assert len(set(seen)) == len(seen)
    print("h=%d K=%d s=%d b=%d N=%d: %d X printed once each; their orbits = the %d admissible X" % (h, K, s, b, N, len(seen), adm.sum()))
d = tempfile.mkdtemp(dir="."); sane = []
for fl in ("address,undefined", "thread"):
    x = os.path.abspath(d + "/" + fl[0]); subprocess.run(["c++", "-O1", "-g", "-fno-sanitize-recover=undefined" if fl[0] == "a" else "-g", "-std=c++17", "-pthread", "-fsanitize=" + fl, CH + "/cover42.cpp", "-o", x], check=True, capture_output=True); sane.append(x)
rng = random.Random(9); cnt = collections.Counter(); C.THREADS = 4
for i in range(60):
    h = rng.choice([1, 2, 3]); K = rng.randint(6, 14); s = rng.randint(1, 8); b = rng.choice([s, rng.randint(1, 8)]); N = bigN(K, s, b)
    if not 1 <= N <= {1: 14, 2: 7, 3: 4}[h]: continue
    X = compositions(2 << h, N); cov, iii = conditions(h, K, s, b, X); adm = cov & np.logical_and.reduce(list(iii.values()))
    if not adm.any(): continue
    top = 2 ** 118 // (N ** 4 * 200); p = [(tuple(rng.choices(range(2 << h), k=rng.randint(1, 4))), rng.randint(-top, 2 * top)) for _ in range(rng.randint(2, 9))]
    v = values(h, s == b, p, X); g = len(group(h, s == b)); m = min(v[adm]); p = [(k, c * g) for k, c in p] + [((), -int(m) - rng.choice([0, 1]))]
    want = min(values(h, s == b, p, X)[adm]) < 0
    for x in [ORIG] + sane:
        assert (ask(h, N, s == b, p, K, s, b, x) is not None) == want, (h, K, s, b, p, x)
    cnt[want] += 1
print("coefficients up to 2^118, exact margin 0 or -1, plain + ASan/UBSan + TSan builds, 4 threads: refuse/accept", dict(cnt))
