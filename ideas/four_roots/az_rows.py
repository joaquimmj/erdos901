"""Rows of the published families (manuscript of J. Aziz, review/proof.md, sections 3-6), evaluated with OUR checker
ideas/veille/check41.py (the certificate JSON is read as data only), one key at a time, for any number of edges K.
Output: cache/az_{v}_{K}.npz with R (rows x 966 types, float, each row scaled to max |.| = 1), keys (json), scale.
usage: az_rows.py CERT_DIR v K [vcert]     (vcert: order whose certificate keys are used, default v)"""
import sys, os, json, time
from fractions import Fraction
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, H + "/../veille")
from check41 import Checker, ordered_patterns
from quadtypes import Types


def rows(cert_dir, v, K, vcert=None, keys=None, verbose=True):
    vc = vcert or v
    N, m, entries = json.load(open(f"{cert_dir}/cert-{vc}-40.json"))
    if keys is None: keys = [k for k, w in entries]
    T = Types(5, v); ix = {tuple(u): j for j, u in enumerate(T.U.tolist())}
    pats = []
    for c, a in ordered_patterns(v):
        u = tuple(x - y for x, y in zip(c, a)) + tuple(a); pats.append((ix[u], c, a))
    out = []; good = []; t0 = time.time()
    for q, key in enumerate(keys):
        try: ck = Checker(v, K, [(key, 1)])
        except AssertionError: continue
        s = np.zeros(len(T.U), dtype=object)
        for j, c, a in pats: s[j] = ck.score(c, a)
        r = T.sym(s[None, :].astype(object) if False else np.array([float(x) for x in s])[None, :])[0]
        # exact symmetrised values are kept as floats here; exact replay goes through check41 itself
        out.append(r); good.append(key)
        if verbose and q % 50 == 0: print(q, len(keys), f"{time.time()-t0:.0f}s", flush=True)
    return np.array(out), good


if __name__ == "__main__":
    d, v, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); vc = int(sys.argv[4]) if len(sys.argv) > 4 else v
    R, keys = rows(d, v, K, vc)
    os.makedirs(H + "/out", exist_ok=True)
    np.savez_compressed(H + f"/out/az_{v}_{K}_{vc}.npz", R=R, keys=json.dumps(keys))
    print("rows", R.shape)
