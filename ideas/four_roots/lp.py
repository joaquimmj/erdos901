"""max t  s.t.  x >= 0 on the types, sum x = 1, every row r: R_r x >= t.   t* < 0 : a nonnegative combination of the rows is
negative on every type (contradiction, floating point).  Rows are scaled to max |.| = 1 (rows that are zero up to 1e-12 of
their scale before scaling are dropped); columns are scaled by colscale (positive, fixed for comparisons)."""
import numpy as np
import highspy


def clean(R, tol=1e-12):
    R = np.asarray(R, dtype=np.float64); m = np.abs(R).max(axis=1)
    keep = m > 0
    R = R[keep] / m[keep, None]
    R[np.abs(R) < tol] = 0.0
    keep2 = np.abs(R).max(axis=1) > 0
    return R[keep2], np.where(keep)[0][keep2]


def solve(R, colscale=None, verbose=False):
    R = np.asarray(R, dtype=np.float64)
    if colscale is not None: R = R / colscale[None, :]
    r, N = R.shape
    h = highspy.Highs(); h.setOptionValue("output_flag", verbose); h.setOptionValue("presolve", "on")
    inf = highspy.kHighsInf
    lp = highspy.HighsLp(); lp.num_col_ = N + 1; lp.num_row_ = r + 1
    lp.col_cost_ = np.r_[np.zeros(N), -1.0]; lp.col_lower_ = np.r_[np.zeros(N), -inf]; lp.col_upper_ = np.r_[np.full(N, inf), inf]
    A = np.vstack([np.c_[R, -np.ones(r)], np.r_[np.ones(N), 0.0][None, :]])
    lo = np.r_[np.zeros(r), 1.0]; hi = np.r_[np.full(r, inf), 1.0]
    lp.row_lower_ = lo; lp.row_upper_ = hi
    import scipy.sparse as sp
    M = sp.csc_matrix(A); lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = M.indptr; lp.a_matrix_.index_ = M.indices; lp.a_matrix_.value_ = M.data
    h.passModel(lp); h.run()
    sol = h.getSolution(); x = np.array(sol.col_value[:N]); t = sol.col_value[N]
    y = -np.array(sol.row_dual[:r])                      # multipliers of the rows (>= 0)
    return t, x, y, h.getModelStatus()
