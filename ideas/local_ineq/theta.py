#!/usr/bin/env python3
"""theta* for the rooted triple LP (rlp.RLP) with local 'all-blue edge' inequalities, as ONE linear program.

A family is a list of blocks (one block per pivot position i).  Block = inner LP  min_z (C t1).z  s.t.  A z >= lo  (z free),
t1 = (1,T).  Every feasible z gives a valid inequality  sum_blocks (C t1).z >= 1  for real hypergraphs.  By LP duality the
best such inequality at T equals  max { sum lo.lam : lam >= 0, A^T lam = C t1 }, so
     theta* = max theta  s.t.  T in the rooted polytope,  for each family: theta <= sum_blocks lo.lam_b,  A_b^T lam_b = C_b t1.
theta* < 1 (in floating point) means: no hypergraph with these parameters.  All numbers are floating point, NOT a proof."""
import sys, time
import numpy as np, highspy
from scipy.sparse import csr_matrix, coo_matrix, vstack, hstack, csc_matrix
from local import RLP, Place

class Theta:
    def __init__(s, n, v, K, d, w=0, D=None, d0=None, M=None):
        s.M = M or RLP(n, v, K, d, w, True, d0=d0, rootmax=D or d)
        R = s.M.R; a = np.abs(R[:, 1:]).max(1)
        s.zero = int((a == 0).sum()); assert (R[a == 0, 0] >= -1e-12).all(), "constant row < 0"
        s.small = int(((a > 0) & (a < 1e-11)).sum())          # rounding-noise level rows: dropped
        s.R = R[a >= 1e-11]; s.fams = []; s.sv = float(K * K)
    def add_family(s, blocks, name=""): s.fams.append((name, blocks))
    def build(s, slack=None):
        """slack: bound B on |z_j| * max|A[:,j]| (inner variables bounded); None = exact (unbounded z)"""
        N = s.M.N; sv = s.sv; R = s.R
        sc = np.maximum(np.abs(R[:, 1:]).max(1) * sv, np.abs(R[:, 0])); Rb = R / sc[:, None]
        E = np.array([e for _, e in s.M.eq]); se = np.maximum(np.abs(E[:, 1:]).max(1) * sv, np.abs(E[:, 0])); E = E / se[:, None]
        nl = sum(b[0].shape[0] + (2 * b[2].shape[0] if slack else 0) for _, bl in s.fams for b in bl); nv = N + 1 + nl
        lo = []; hi = []; mats = []; r0 = 0
        def add(mat_y, mat_th, mat_l, l_off, lo_, hi_):
            nonlocal r0
            m = len(lo_)
            if mat_y is not None: c = coo_matrix(mat_y); mats.append((c.row + r0, c.col, c.data))
            if mat_th is not None: mats.append((np.arange(m) + r0, np.full(m, N), np.asarray(mat_th, float)))
            if mat_l is not None: c = coo_matrix(mat_l); mats.append((c.row + r0, c.col + N + 1 + l_off, c.data))
            lo.append(lo_); hi.append(hi_); r0 += m
        A1 = Rb[:, 1:] * sv; A1[np.abs(A1) < 1e-13] = 0; add(A1, None, None, 0, -Rb[:, 0], np.full(len(Rb), np.inf))
        A2 = E[:, 1:] * sv; A2[np.abs(A2) < 1e-13] = 0; add(A2, None, None, 0, -E[:, 0], -E[:, 0])
        off = 0; s.loc = []; s.mrow = []
        for name, bl in s.fams:
            Lrow = np.zeros(nl)
            for (A, lo_b, C) in bl:
                A = csr_matrix(A); m = A.shape[0]; nz = C.shape[0]; At = A.T.tocsr()
                amax = np.abs(At).max(1).toarray().ravel(); cs = np.maximum(amax, np.abs(C[:, 1:]).max(1) * sv); cs[cs == 0] = 1
                L = At.multiply(1 / cs[:, None]).tocsr()
                if slack:
                    I = csr_matrix(np.eye(nz) / cs[:, None]); L = hstack([L, I, -I]).tocsr()
                    pen = slack / np.where(amax > 0, amax, 1.); Lrow[off + m:off + m + 2 * nz] = -np.r_[pen, pen]
                s.mrow.append((r0, cs)); add(-C[:, 1:] * sv / cs[:, None], None, L, off, C[:, 0] / cs, C[:, 0] / cs)
                Lrow[off:off + m] = lo_b; s.loc.append((off, m)); off += L.shape[1]
            s.mrow.append((r0, None)); add(None, [1.], -Lrow[None, :], 0, np.array([-np.inf]), np.array([0.]))
        r = np.concatenate([p[0] for p in mats]); c = np.concatenate([p[1] for p in mats]); x = np.concatenate([p[2] for p in mats])
        s.A = csc_matrix((x, (r, c)), shape=(r0, nv)); s.lo = np.concatenate(lo); s.hi = np.concatenate(hi); s.nv = nv; s.nl = nl
    def solve(s, solver="ipm", verb=False, tmax=None, slack=None):
        t0 = time.time(); s.build(slack); N = s.M.N; A = s.A
        h = highspy.Highs(); h.setOptionValue("output_flag", verb); h.setOptionValue("threads", 1)
        h.setOptionValue("solver", solver)
        if solver == "ipm": h.setOptionValue("run_crossover", "off")
        if tmax: h.setOptionValue("time_limit", float(tmax))
        lp = highspy.HighsLp(); lp.num_col_ = s.nv; lp.num_row_ = A.shape[0]
        cost = np.zeros(s.nv); cost[N] = -1.; lp.col_cost_ = cost
        cl = np.full(s.nv, -np.inf); cu = np.full(s.nv, np.inf); cl[N + 1:] = 0; cu[N] = 10.; lp.col_lower_ = cl; lp.col_upper_ = cu
        lp.row_lower_ = s.lo; lp.row_upper_ = s.hi
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise; lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data
        h.passModel(lp); h.run(); st = h.getModelStatus(); sol = h.getSolution(); x = np.array(sol.col_value)
        s.status = h.modelStatusToString(st); s.time = time.time() - t0; s.h = h
        if st == highspy.HighsModelStatus.kInfeasible: return -np.inf, None
        s.T = x[:N] * s.sv; s.x = x; s.rowdual = np.array(sol.row_dual)
        return x[N], s.T

def solve_cg(Th, solver="ipm", verb=False, maxit=40, nbase=800, tol=1e-9, step=7, slack=1e4):
    """Same optimum as Theta.solve (when the slack bound is not active), by row generation on the rooted rows and column
    generation on the local configurations.  Inner variables are bounded by slack/max|A[:,j]| so that restricted LPs are feasible."""
    t0 = time.time(); M = Th.M; N = M.N; sv = Th.sv; Rall = Th.R
    rs = np.maximum(np.abs(Rall[:, 1:]).max(1) * sv, np.abs(Rall[:, 0])); Rn = Rall / rs[:, None]
    ract = np.arange(0, len(Rall), max(1, len(Rall) // nbase))
    bl = [(f, b) for f, (_, B) in enumerate(Th.fams) for b in B]
    act = [np.arange(0, b[0].shape[0], step) for f, b in bl]
    for it in range(maxit):
        sub = Theta.__new__(Theta); sub.M = M; sub.sv = sv; sub.R = Rall[ract]; k = 0; fams = []
        for f, (name, B) in enumerate(Th.fams):
            nb = []
            for (A, lo, C) in B: a = act[k]; nb.append((A.tocsr()[a], lo[a], C)); k += 1
            fams.append((name, nb))
        sub.fams = fams; th, T = sub.solve(solver=solver, slack=slack)
        if T is None: return th, None, it
        pi = sub.rowdual; nadd = 0; worst = 0.; k = 0; mr = iter(sub.mrow)
        for f, (name, B) in enumerate(Th.fams):
            rows = [next(mr) for _ in B]; pth = pi[next(mr)[0]]
            for (o, cs), (A, lo, C) in zip(rows, B):
                z = -pi[o:o + C.shape[0]] / cs; rc = A.tocsr() @ z + lo * pth
                bad = np.setdiff1d(np.where(rc < -tol * max(1, abs(pth)))[0], act[k])
                if len(bad):
                    worst = min(worst, rc[bad].min()); bad = bad[np.argsort(rc[bad])[:3000]]; act[k] = np.union1d(act[k], bad); nadd += len(bad)
                k += 1
        val = Rn[:, 0] + Rn[:, 1:] @ T; vb = np.setdiff1d(np.where(val < -1e-9)[0], ract)
        if len(vb): ract = np.union1d(ract, vb[np.argsort(val[vb])[:600]])
        if verb: print("   cg", it, "theta %.6f" % th, sub.status, "cols added", nadd, "worst rc %.1e" % worst, "base viol", len(vb), "%.0fs" % (time.time() - t0), flush=True)
        if not nadd and not len(vb): break
    Th.T = T; Th.status = sub.status; Th.time = time.time() - t0; Th.ract = ract; Th.act = act; Th.sub = sub
    return th, T, it

class CG:
    """Persistent HiGHS model: rows = [eq][moment rows of each block][theta row of each family][rooted rows, added on demand],
    columns = [y][theta][slacks][lambda, added on demand].  Warm-started simplex."""
    def __init__(s, Th, slack=1e4, nbase=600, step=5, verb=False):
        s.Th = Th; M = Th.M; N = M.N; sv = Th.sv; s.N = N; s.verb = verb
        R = Th.R; rs = np.maximum(np.abs(R[:, 1:]).max(1) * sv, np.abs(R[:, 0])); s.Rn = R / rs[:, None]
        E = np.array([e for _, e in M.eq]); se = np.maximum(np.abs(E[:, 1:]).max(1) * sv, np.abs(E[:, 0])); E = E / se[:, None]
        h = s.h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
        inf = highspy.kHighsInf
        # columns y, theta
        h.addVars(N, np.full(N, -inf), np.full(N, inf)); h.addVar(-inf, 10.); h.changeColCost(N, -1.)
        def addrow(lo, hi, idx, val):
            idx = np.asarray(idx, np.int32); val = np.asarray(val, float); m = np.abs(val) > 1e-13
            h.addRow(lo, hi, int(m.sum()), idx[m], val[m])
        for e in E: addrow(-e[0], -e[0], np.arange(N), e[1:] * sv)
        s.blocks = []; nrow = len(E); s.fam_row = []
        for f, (name, B) in enumerate(Th.fams):
            for (A, lo, C) in B:
                A = csr_matrix(A); At = A.T.tocsr(); nz = C.shape[0]; amax = np.abs(At).max(1).toarray().ravel()
                cs = np.maximum(amax, np.abs(C[:, 1:]).max(1) * sv); cs[cs == 0] = 1
                for j in range(nz): addrow(C[j, 0] / cs[j], C[j, 0] / cs[j], np.arange(N), -C[j, 1:] * sv / cs[j])
                s.blocks.append(dict(f=f, A=A, lo=lo, C=C, cs=cs, r0=nrow, amax=amax, act=np.zeros(A.shape[0], bool))); nrow += nz
            s.fam_row.append(nrow); h.addRow(-inf, 0., 1, np.array([N], np.int32), np.array([1.])); nrow += 1
        s.nrow0 = nrow; s.ract = np.zeros(len(R), bool)
        # slacks
        for b in s.blocks:
            nz = b["C"].shape[0]; pen = slack / np.where(b["amax"] > 0, b["amax"], 1.)
            for sg in (1., -1.):
                for j in range(nz):
                    h.addCol(0., 0., inf, 2, np.array([b["r0"] + j, s.fam_row[b["f"]]], np.int32), np.array([sg / b["cs"][j], pen[j]]))
        for b in s.blocks: s.addcols(b, np.arange(0, b["A"].shape[0], step))
        s.addbase(np.arange(0, len(R), max(1, len(R) // nbase)))
    def addcols(s, b, idx):
        idx = idx[~b["act"][idx]]
        if not len(idx): return 0
        b["act"][idx] = True; A = b["A"][idx].tocsr(); fr = s.fam_row[b["f"]]
        st = []; ix = []; vl = []; k = 0
        for r in range(len(idx)):
            a, e = A.indptr[r], A.indptr[r + 1]; cols = A.indices[a:e]; vals = A.data[a:e] / b["cs"][cols]
            st.append(k); ix.extend(b["r0"] + cols); vl.extend(vals); k += len(cols)
            if b["lo"][idx[r]]: st_last = True; ix.append(fr); vl.append(-b["lo"][idx[r]]); k += 1
        s.h.addCols(len(idx), np.zeros(len(idx)), np.zeros(len(idx)), np.full(len(idx), highspy.kHighsInf), len(ix), np.array(st, np.int32), np.array(ix, np.int32), np.array(vl, float))
        return len(idx)
    def addbase(s, idx):
        idx = idx[~s.ract[idx]]
        if not len(idx): return 0
        s.ract[idx] = True; N = s.N; sv = s.Th.sv
        for j in idx:
            e = s.Rn[j]; val = e[1:] * sv; m = np.abs(val) > 1e-13
            s.h.addRow(-e[0], highspy.kHighsInf, int(m.sum()), np.arange(N, dtype=np.int32)[m], val[m])
        return len(idx)
    def run(s, maxit=200, tol=1e-9, maxadd=2000):
        t0 = time.time(); h = s.h; N = s.N
        for it in range(maxit):
            h.run(); st = h.getModelStatus()
            if st != highspy.HighsModelStatus.kOptimal:
                h.clearSolver(); h.setOptionValue("solver", "ipm"); h.run(); h.setOptionValue("solver", "simplex"); st = h.getModelStatus()
            sol = h.getSolution(); x = np.array(sol.col_value); pi = np.array(sol.row_dual); th = x[N]; T = x[:N] * s.Th.sv
            nadd = 0; worst = 0.
            for b in s.blocks:
                z = -pi[b["r0"]:b["r0"] + len(b["cs"])] / b["cs"]; rc = b["A"] @ z + b["lo"] * pi[s.fam_row[b["f"]]]
                bad = np.where((rc < -tol) & ~b["act"])[0]
                if len(bad): worst = min(worst, rc[bad].min()); nadd += s.addcols(b, bad[np.argsort(rc[bad])[:maxadd]])
            val = s.Rn[:, 0] + s.Rn[:, 1:] @ T; vb = np.where((val < -1e-10) & ~s.ract)[0]; nb = s.addbase(vb[np.argsort(val[vb])[:500]]) if len(vb) else 0
            if s.verb: print("   cg %d theta %.6f %s cols+%d (rc %.1e) rows+%d  lp %d x %d  %.0fs" % (it, th, h.modelStatusToString(st), nadd, worst, nb, h.getNumRow(), h.getNumCol(), time.time() - t0), flush=True)
            if not nadd and not nb: break
        s.T = T; s.th = th; s.x = x; s.pi = pi; s.time = time.time() - t0; s.status = h.modelStatusToString(st)
        sl = x[N + 1:N + 1 + 2 * sum(len(b["cs"]) for b in s.blocks)]; s.slackmax = np.abs(sl).max() if len(sl) else 0.
        return th, T

def solve_clarabel(Th, slack=None, verb=False, tol=1e-8):
    """Same LP as Theta.solve, with the sparse interior point solver Clarabel (direct KKT factorisation)."""
    import clarabel
    from scipy.sparse import vstack as svs, identity
    t0 = time.time(); Th.build(slack); N = Th.M.N; A = Th.A.tocsr(); lo, hi = Th.lo, Th.hi; nv = Th.nv
    eq = np.isfinite(lo) & np.isfinite(hi) & (lo == hi); ge = np.isfinite(lo) & ~eq; le = np.isfinite(hi) & ~eq
    blocks = [A[eq], -A[ge], A[le]]; b = [lo[eq], -lo[ge], hi[le]]
    # variable bounds: lambda >= 0, theta <= 10
    nl = nv - N - 1; Bl = csr_matrix((-np.ones(nl), (np.arange(nl), N + 1 + np.arange(nl))), shape=(nl, nv))
    Bt = csr_matrix(([1.], ([0], [N])), shape=(1, nv))
    Aall = svs(blocks + [Bl, Bt]).tocsc(); ball = np.concatenate(b + [np.zeros(nl), [10.]])
    q = np.zeros(nv); q[N] = -1.; P = csc_matrix((nv, nv))
    cones = [clarabel.ZeroConeT(int(eq.sum())), clarabel.NonnegativeConeT(int(ge.sum() + le.sum() + nl + 1))]
    st = clarabel.DefaultSettings(); st.verbose = verb; st.tol_gap_abs = tol; st.tol_gap_rel = tol; st.tol_feas = tol
    st.presolve_enable = True
    sol = clarabel.DefaultSolver(P, q, Aall, ball, cones, st).solve()
    x = np.array(sol.x); Th.status = str(sol.status); Th.time = time.time() - t0; Th.x = x; Th.T = x[:N] * Th.sv
    return x[N], Th.T
