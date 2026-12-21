"""Primal-dual interior point (NT scaling, predictor-corrector) for
   min tau :  sum x = 1, x >= 0,  R x + tau >= 0 (rows),  Gram_k(x) + tau I >= 0 (blocks),  everything scaled by a reference point x0.
tau* > 0 : the rows and squares are contradictory; the dual (lam, X_k) is a combination that is <= -tau* on every type.  Floating point."""
import numpy as np, scipy.linalg as sl, time
class SDP:
    def __init__(s, T, x0):
        s.T = T; s.x0 = x0 / x0.sum(); s.w = s.x0; s.rows = []; s.keys = []; s.B = []; s.sc = []
    def add_rows(s, cols, keys, R):
        w = s.w[cols]; A = R * w; sc = np.abs(A).sum(1); ok = (sc > 1e-13 * np.abs(R).max(1).clip(1e-300)) & (sc > 0) & (R.min(1) < 0); s.rows.append((np.asarray(cols), A[ok] / sc[ok][:, None])); s.keys.append([k for k, o in zip(keys, ok) if o]); s.sc.append(sc[ok])
    def add_block(s, b):
        """b.A packed (T, N(N+1)/2)"""
        N = b.N; i, j = np.triu_indices(N); dg = np.where(i == j)[0]; D = np.abs(b.A[:, dg] * s.w[:, None]).sum(0); keep = np.where(D > 0)[0]
        if not len(keep): return
        if b.A.min() >= 0 and N == 1: return                       # a single nonnegative row says nothing
        F = b.full()[:, keep][:, :, keep] * s.w[:, None, None]; q = 1 / np.sqrt(D[keep]); F *= q[None, :, None] * q[None, None, :]; s.B.append((b.key, keep, q, F))
    def solve(s, tol=1e-6, maxit=60, verb=False, stop=None, cb=None):
        T = s.T; nr = [len(r[1]) for r in s.rows]; ML = sum(nr); y = np.ones(T); t0 = time.time()
        mv = lambda y: np.concatenate([r[1] @ y[r[0]] for r in s.rows] or [np.zeros(0)])
        def rm(l):
            o = np.zeros(T); k = 0
            for (c, A), n in zip(s.rows, nr): np.add.at(o, c, l[k:k+n] @ A); k += n
            return o
        Ay = lambda y: [np.tensordot(y, F, 1) for _, _, _, F in s.B]; w = s.w * T       # sum w y / T = 1 -> e.y = T-normalised
        e = s.w; tau = 1.; Z = Ay(y); lr = mv(y); lo = min([np.linalg.eigvalsh(M)[0] for M in Z] + [lr.min() if ML else 0]); tau = max(.1, -1.5 * lo + .1)
        nu_n = ML + T + sum(len(M) for M in Z); tau += 1; mu0 = 3 * tau / nu_n; S = [M + tau * np.eye(len(M)) for M in Z]; X = [mu0 * np.linalg.inv(M) for M in S]; r = lr + tau; l = mu0 / r; q = mu0 / y; nu = 0.; hist = []
        for it in range(maxit):
            rd = -rm(l) - q - nu * e
            for (_, _, _, F), M in zip(s.B, X): rd -= np.tensordot(F, M, ([1, 2], [0, 1]))
            rt = 1 - l.sum() - sum(np.trace(M) for M in X); gap = l @ r + q @ y + sum((M * N).sum() for M, N in zip(X, S)); mu = gap / nu_n; res = max(np.abs(rd).max(), abs(rt))
            if verb: print(it, 'tau %.4e gap %.1e res %.1e nu %.4e %.0fs' % (tau, gap, res, nu, time.time() - t0), flush=True)
            if cb and it % 6 == 5: hist.append(s.w * y)
            if res < 1e-7 and gap < tol * max(abs(tau), 1e-4 if stop is None else stop): break
            if stop is not None and res < 1e-8 and (tau < 0 or tau - gap > stop): break
            H = np.zeros((T + 1, T + 1)); Pi = []; La = []; Bl = []
            for (c, A), a, b in zip(s.rows, np.split(l, np.cumsum(nr)[:-1]), np.split(r, np.cumsum(nr)[:-1])):
                g = A * np.sqrt(a / b)[:, None]; H[np.ix_(c, c)] += g.T @ g; u = g.T @ np.sqrt(a / b); H[c, T] += u; H[T, c] += u
            H[T, T] += (l / r).sum()
            for (_, _, _, F), M, N in zip(s.B, S, X):
                L = np.linalg.cholesky(M); R = np.linalg.cholesky(N); U, d, Vt = np.linalg.svd(R.T @ L); Li = sl.solve_triangular(L, np.eye(len(d)), lower=True); P = np.sqrt(d)[:, None] * (Vt @ Li)      # P S P' = P^-T X P^-1 = diag d
                n = len(d); i, j = np.triu_indices(n); f = np.where(i == j, 1, 2 ** .5); G = np.matmul(np.matmul(P, F), P.T)[:, i, j] * f; I = (P @ P.T)[i, j] * f; Bl.append((G, I, i, j, f)); Pi.append(P); La.append(d)
                H[:T, :T] += G @ G.T; u = G @ I; H[:T, T] += u; H[T, :T] += u; H[T, T] += I @ I
            H[np.arange(T), np.arange(T)] += q / y
            dg = 1 / np.sqrt(np.diag(H)); H *= dg[:, None] * dg[None]; H[np.diag_indices(T + 1)] += 1e-14; c = 0
            while 1:
                try: cf = sl.cho_factor(H, lower=True, check_finite=False); break
                except sl.LinAlgError: c += 1; H[np.diag_indices(T + 1)] += 1e-13 * 10 ** c; assert c < 7
            def sv(b):
                b = b * dg; x = sl.cho_solve(cf, b, check_finite=False); x += sl.cho_solve(cf, b - H @ x, check_finite=False); return x * dg
            E = np.r_[e, 0]; he = sv(E)
            def step(cl, cq, CB):      # complementarity right-hand sides (already divided): dl + (l/r) dr = cl , dX~ + dS~ = CB
                b = np.r_[rm(cl) + cq, cl.sum()]
                for (G, I, i, j, f), C in zip(Bl, CB): v = C[i, j] * f; b[:T] += G @ v; b[T] += I @ v
                b -= np.r_[rd, rt]                 # A*(dX) = rd - dnu e
                u = sv(b); dn = (e @ (y + u[:T]) - 1) / he.dot(E) * 1.; u = u - he * dn; dy, dt = u[:T], u[T]; dr = mv(dy) + dt; dl = cl - l / r * dr; dq = cq - q / y * dy; dS = []; dX = []
                for (G, I, i, j, f), C, d in zip(Bl, CB, La):
                    v = (dy @ G + dt * I) / f; M = np.zeros((len(d),) * 2); M[i, j] = v; M[j, i] = v; dS.append(M); dX.append(C - M)
                return dy, dt, dr, dl, dq, dS, dX, dn
            al = lambda v, d: 1 / max(1e-12, (-d / v).max()) if len(v) else 1e9
            def amax(D):
                dy, dt, dr, dl, dq, dS, dX, dn = D; a = min(al(r, dr), al(y, dy)); b = min(al(l, dl), al(q, dq))
                for d, M, N in zip(La, dS, dX):
                    h = 1 / np.sqrt(d); hh = h[:, None] * h[None]; a = min(a, 1 / max(1e-12, -np.linalg.eigvalsh(M * hh)[0])); b = min(b, 1 / max(1e-12, -np.linalg.eigvalsh(N * hh)[0]))
                return a, b
            D = step(-l, -q, [np.diag(-d) for d in La]); a, b = amax(D); a, b = min(1, a), min(1, b); dy, dt, dr, dl, dq, dS, dX, dn = D
            g2 = (l + b * dl) @ (r + a * dr) + (q + b * dq) @ (y + a * dy) + sum(d @ d + a * (d * np.diag(M)).sum() + b * (d * np.diag(N)).sum() + a * b * (M * N).sum() for d, M, N in zip(La, dS, dX)); sg = min(1, max(1e-6, (g2 / gap))) ** 3
            CB = []
            for d, M, N in zip(La, dS, dX): C = np.diag(sg * mu - d * d) - .5 * (M @ N + N @ M); CB.append(2 * C / (d[:, None] + d[None]))
            D = step((sg * mu - dl * dr) / r - l, (sg * mu - dq * dy) / y - q, CB); a, b = amax(D); a, b = min(1, .97 * a), min(1, .97 * b); dy, dt, dr, dl, dq, dS, dX, dn = D
            y = y + a * dy; tau += a * dt; l = l + b * dl; q = q + b * dq; nu -= b * dn; r = mv(y) + tau; Z = Ay(y); S = [M + tau * np.eye(len(M)) for M in Z]
            for k, (P, N) in enumerate(zip(Pi, dX)): M = X[k] + b * (P.T @ N @ P); X[k] = (M + M.T) / 2
            if not (r > 0).all(): r = np.maximum(r, 1e-300)
        s.x = s.w * y; s.tau = tau; s.gap = gap; s.res = res; s.lam = l; s.X = X; s.hist = hist; s.it = it; s.r = r; s.S = S
        return tau
    def weights(s):
        """dual weight per block / row kind, in the scaled units (they sum to 1)"""
        out = {}
        for (k, _, _, _), M in zip(s.B, s.X): out[k] = np.trace(M)
        k = 0
        for ks in s.keys:
            for q in ks: out[q[0]] = out.get(q[0], 0) + s.lam[k]; k += 1
        return out
