"""usage: mkcert.py v m out.json [hmax rounds]    manuscript squares (all isotypic blocks at the pair root) -> integer certificate"""
import sys; from run import *; from cert import *
v = int(sys.argv[1]); m = float(sys.argv[2]); m = int(m) if m == int(m) else m; hm = int(sys.argv[4]) if len(sys.argv) > 4 else 4; rd = int(sys.argv[5]) if len(sys.argv) > 5 else 3; P = len(sys.argv) > 6
ok = lambda k: (aziz(k) or (P and k[0] == 'P')) and (k[0] != 'H' or 2 * int(k.split()[1]) + int(k.split()[2]) == v)
M, paths, ty, B, Gr = solve(5, v, m, ok, 'PLOH' if v < 22 else 'PLOGH', '/tmp/claude-0/s/395482134853/scratchpad/f4/mk' if os.path.isdir('/tmp/claude-0') else '/tmp/mk', rounds=rd, hmax=hm, tol=1e-3)
assert M.tau > 0 and M.gap < .1 * M.tau, (M.tau, M.gap)
R = extract(M, B, 5, v, m); write(sys.argv[3], 5, v, m, R); print('rows', len(R), sorted(((k, round(w, 4)) for k, w in M.weights().items() if w > .003), key=lambda t: -t[1]))
