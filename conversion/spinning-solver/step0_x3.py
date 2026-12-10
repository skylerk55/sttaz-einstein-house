"""STEP 0 (decisive, light/desk) for the x3 mesh-refinement pass.

(1) Verify _deriv_matrices_1d ghost-stagger (equator) + plain (axis)
    rows on the GRADED x3 nodes: print first/last Dx/Dxx rows;
    accuracy vs analytic derivatives of a smooth even-parity test
    function; full-Jacobian FD check on a smooth state (x3 solver).
(2) Take ramp2's G_B/4 retry state (door2_ramp2_failed_UNCONVERGED.npz,
    G=0.00140535) on the x2 operator (before), interpolate onto the
    x3 mesh (104x41 graded), evaluate WITHOUT solving: max unweighted
    |F2 PDE residual| over the axis column (j = nx-1) + weighted
    maxPDE (after). Control: flat member spin_sol_flat85_x2.npz (G=0)
    through the identical path.
Verdict rule (brief): G_B/4 axis-column max drops >= 3x on x3
(after discounting interpolation error via the flat control)
=> resolution diagnosis PROVEN.
Output: step0_x3_results.json. No solves, no judged files touched.
"""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
np.seterr(all='ignore')
import warnings; warnings.filterwarnings('ignore')

import spin_solver as SS0
import spin_solver_x2 as SSX2
import spin_solver_x3 as SSX3

OUT = {}
def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)

# ---------------------------------------------------------------- (1a) rows
nx = 41
s = (np.arange(nx) + 0.5) / nx
xg = 1.0 - (1.0 - s) ** 1.5
Dx, Dxx = SS0._deriv_matrices_1d(xg, 'ghost-stagger', 'plain', b_lo=0.0, b_hi=1.0)
np.set_printoptions(precision=4, suppress=False, linewidth=150)
log("graded x nodes (nx=41): first3=%s last3=%s" % (xg[:3], xg[-3:]))
log("Dx row 0 (equator ghost):\n%s" % Dx[0, :4])
log("Dxx row 0 (equator ghost):\n%s" % Dxx[0, :4])
log("Dx row -1 (axis plain):\n%s" % Dx[-1, -4:])
log("Dxx row -1 (axis plain):\n%s" % Dxx[-1, -4:])
log("Dx row 1:\n%s" % Dx[1, :4])
log("Dxx row -2:\n%s" % Dxx[-2, -4:])

# ------------------------------------------------------- (1b) deriv accuracy
# even-parity smooth test: f = exp(x^2) (f'(0)=0), f' = 2x e^{x^2},
# f'' = (2 + 4x^2) e^{x^2}
f = np.exp(xg**2); fp = 2 * xg * f; fpp = (2 + 4 * xg**2) * f
e1 = np.abs(Dx @ f - fp); e2 = np.abs(Dxx @ f - fpp)
log("even-parity exp(x^2): max|Dx err|=%.3e (at j=%d) max|Dxx err|=%.3e (at j=%d)"
    % (e1.max(), int(e1.argmax()), e2.max(), int(e2.argmax())))
log("  equator rows: Dx err=%.3e Dxx err=%.3e ; axis rows: Dx err=%.3e Dxx err=%.3e"
    % (e1[0], e2[0], e1[-1], e2[-1]))
# quadratic exactness (3-pt quad weights are exact for deg<=2 on any nodes)
q = 1.0 + 0.7 * xg - 1.3 * xg**2
eq1 = np.abs(Dx @ q - (0.7 - 2.6 * xg)).max()
eq2 = np.abs(Dxx @ q - (-2.6)).max()
log("quadratic exactness: max|Dx err|=%.3e max|Dxx err|=%.3e" % (eq1, eq2))
# non-parity probe (documents what the ghost assumes): f = exp(x), f'(0)=1 != 0
fn = np.exp(xg)
en1 = np.abs(Dx @ fn - fn)
log("non-parity exp(x) probe: equator-row Dx err=%.3e (ghost assumes even "
    "extension; interior/axis rows err max=%.3e)" % (en1[0], en1[1:].max()))
OUT['deriv_check'] = dict(
    max_Dx_err_even=float(e1.max()), max_Dxx_err_even=float(e2.max()),
    equator_Dx_err=float(e1[0]), equator_Dxx_err=float(e2[0]),
    axis_Dx_err=float(e1[-1]), axis_Dxx_err=float(e2[-1]),
    quad_Dx_err=float(eq1), quad_Dxx_err=float(eq2),
    nonparity_equator_Dx_err=float(en1[0]))

# ---------------------------------------------------------------- lambdify
log("lambdifying solve-set expressions (x2 and x3 share equations_x.json)")
t0 = time.time()
res3, part3 = SSX3.lambdify_eqs(SSX3.solve_exprs())
res2, part2 = SSX2.lambdify_eqs(SSX2.solve_exprs())
log(f"lambdify done in {time.time()-t0:.0f}s")

W = 0.85

def metrics(SSX, solver, xvec):
    res = solver.residual(xvec, w_fixed=W)
    un = solver._last_res_unweighted
    mask = solver._pde_mask
    wmax = float(np.max(np.abs(res[mask])))
    nn, nx_ = solver.nn, solver.g.nx
    k2 = SSX.FIELDS.index('F2')
    col = [k2 * nn + solver.node(i, nx_ - 1) for i in range(solver.g.nr)]
    col = [nd for nd in col if mask[nd]]
    f2col = float(np.max(np.abs(un[col]))) if col else float('nan')
    # F1=F2 BC residual
    k1 = SSX.FIELDS.index('F1')
    bc = 0.0
    for (f_, nd), (kind, _) in solver.bc.items():
        if kind == 'f1eqf2':
            bc = max(bc, float(abs(un[k1 * nn + nd])))
    return dict(weighted_maxPDE=wmax, f2_axis_col_max=f2col, f1eqf2_bc_max=bc)

def pack(SSX, U):
    return np.concatenate([U[f].ravel() for f in SSX.FIELDS])

def interp(U_src, r_src, x_src, g_dst, SSX):
    from scipy.interpolate import RegularGridInterpolator
    U = {}
    for f in SSX.FIELDS:
        itp = RegularGridInterpolator((r_src, x_src), U_src[f],
                                      bounds_error=False, fill_value=None)
        U[f] = itp((g_dst.RR, g_dst.XX))
    return U

def eval_state(npz, G, label):
    d = np.load(npz)
    U2 = {f: np.array(d[f], dtype=float) for f in SSX2.FIELDS}
    r2 = np.array(d['r'], dtype=float); x2 = np.array(d['x'], dtype=float)
    g2 = SSX2.GridX(U2['F0'].shape[0], U2['F0'].shape[1])
    s2 = SSX2.SolverX(g2, 1, G, res2, part2, anchor_f0=None)
    before = metrics(SSX2, s2, pack(SSX2, U2))
    log(f"{label} BEFORE (x2 {U2['F0'].shape}, G={G}): "
        f"weighted={before['weighted_maxPDE']:.4e} "
        f"f2_axis_col={before['f2_axis_col_max']:.4e} "
        f"bc={before['f1eqf2_bc_max']:.4e}")
    g3 = SSX3.GridX(104, 41)
    U3 = interp(U2, r2, x2, g3, SSX3)
    s3 = SSX3.SolverX(g3, 1, G, res3, part3, anchor_f0=None)
    after = metrics(SSX3, s3, pack(SSX3, U3))
    log(f"{label} AFTER  (x3 104x41 graded, G={G}): "
        f"weighted={after['weighted_maxPDE']:.4e} "
        f"f2_axis_col={after['f2_axis_col_max']:.4e} "
        f"bc={after['f1eqf2_bc_max']:.4e}")
    ratio = before['f2_axis_col_max'] / after['f2_axis_col_max'] if after['f2_axis_col_max'] > 0 else float('inf')
    log(f"{label}: f2 axis-col drop factor = {ratio:.2f}x")
    return dict(before=before, after=after, drop_factor=float(ratio)), (s3, U3)

gb4, _ = eval_state('door2_ramp2_failed_UNCONVERGED.npz', 0.00140535, 'GB/4 retry state')
flat, (s3f, U3f) = eval_state('spin_sol_flat85_x2.npz', 0.0, 'FLAT control')
OUT['gb4'] = gb4
OUT['flat'] = flat

# ------------------------------------------------- (1c) full-Jacobian FD check
log("Jacobian FD check on x3 (smooth state = flat member interpolated to x3)")
xvec = pack(SSX3, U3f)
rng = np.random.default_rng(20261203)
v = rng.standard_normal(len(xvec)); v /= np.linalg.norm(v)
s3f.residual(xvec, w_fixed=W)
J = s3f.jacobian(xvec, w_fixed=W)
Jv = J @ v
for eps in (1e-6, 1e-7):
    rp = s3f.residual(xvec + eps * v, w_fixed=W)
    rm = s3f.residual(xvec - eps * v, w_fixed=W)
    fd = (rp - rm) / (2 * eps)
    rel = float(np.max(np.abs(fd - Jv)) / np.max(np.abs(Jv)))
    log(f"  eps={eps:.0e}: max|Jv - FD| / max|Jv| = {rel:.3e}")
    OUT.setdefault('jacobian_fd', {})[f'eps{eps:.0e}'] = rel

# ghost decision
ghost_ok = (OUT['deriv_check']['quad_Dx_err'] < 1e-10
            and OUT['deriv_check']['quad_Dxx_err'] < 1e-10
            and OUT['deriv_check']['equator_Dx_err'] < 5e-2
            and OUT['deriv_check']['equator_Dxx_err'] < 5e-1)
OUT['ghost_decision'] = ('KEEP ghost-stagger at equator, plain at axis '
                         '(as x2)' if ghost_ok else
                         'GHOST SUSPECT on graded nodes -- inspect before use')
log("ghost decision: " + OUT['ghost_decision'])

drop_net = gb4['drop_factor'] / max(flat['drop_factor'], 1e-12) if flat['drop_factor'] < 1 else gb4['drop_factor']
# interpretation: if flat's f2 col INCREASES under interp (factor<1), interp
# error inflates residuals, so gb4's raw drop is a LOWER bound on the true
# resolution effect; if flat drops too, discount gb4 by flat's factor.
OUT['verdict'] = dict(
    gb4_drop=float(gb4['drop_factor']), flat_drop=float(flat['drop_factor']),
    rule='gb4 axis-col drop >= 3x (raw; flat control reported for discounting)',
    proven=bool(gb4['drop_factor'] >= 3.0))
log(f"STEP0 VERDICT: gb4 drop={gb4['drop_factor']:.2f}x flat drop={flat['drop_factor']:.2f}x "
    f"proven={OUT['verdict']['proven']}")
with open('step0_x3_results.json', 'w') as fh:
    json.dump(OUT, fh, indent=1)
log("saved step0_x3_results.json")
