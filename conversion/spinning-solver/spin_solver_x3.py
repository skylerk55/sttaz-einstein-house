"""
Axisymmetric ECF solver (Kleihaus-Kunz form) in (r, x = cos th)
coordinates -- spin_solver_x3: fork of spin_solver_x2.py for the MESH-REFINEMENT
pass (Dec 3, 2026). ONE functional change vs spin_solver_x2.py:
GridX x-node placement is GRADED toward the axis -- nx nodes
x_j = 1 - (1 - s_j)^1.5, s_j = (j+1/2)/nx (cell-centred staggered
as before). Axis end PLAIN, equator end ghost-stagger, inherited
from x2 (ghost construction verified on graded nodes by FD check
in step0_x3.py; see DIAGNOSIS/log in door2_x3 chain record). The fields are even in theta, hence
linear in (1-x) at the axis with u_x(axis) != 0, so the axis
ghost mirror (even-in-x) corrupted the j=nx-1 row.
System: equations_x.json from derive_system_x.py (sympy-derived
Einstein + KG system in jet symbols, programme normalisation).

Fields on a (r, x) grid, x in [0, 1] (equator 0, axis 1; even parity),
r in [0, RMAXG]:
  U = [F0, F1, F2, W, PH]  (+ optional global unknown w for anchor mode)
Differences from the (r, th) solver, by design:
  - jet suffixes _x/_xx/_rx replace _t/_tt/_rt; params (r, x, w, n, G);
  - x mesh uniform staggered (cell-centred); derivative matrices:
    ghost-stagger (even parity) at x=0 (equator, correct parity),
    plain one-sided 3-point at x=1 (axis) -- no node on the axis
    or equator, so the standard axis factors 1/(1-x^2) stay finite;
  - NO cos(th) clearing in solve_exprs: the removable 1/cos factors
    the clearing compensated for are absent from the (r, x) system;
  - axis regularity F1 = F2 imposed at the innermost x row nearest
    the axis (j = nx-1, x = 1 - dx/2);
  - anchor node (r=0, equator) is node(0, 0) (x smallest = equator).
Residual rows: per field one PDE (solve set) or a BC row.
Jacobian: analytic via sympy jet-partials x finite-difference stencils.
Newton / LM machinery inherited unchanged from spin_solver.py.
"""
import json, time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
import sympy as sp

FIELDS = ['F0', 'F1', 'F2', 'W', 'PH']
JETSUF = ['', '_r', '_x', '_rr', '_xx', '_rx']

def _load_equations():
    with open('equations_x.json') as fh:
        data = json.load(fh)
    syms = {}
    for f in FIELDS:
        for sfx in JETSUF:
            syms[f + sfx] = sp.Symbol(f + sfx)
    syms.update({'r': sp.Symbol('r'), 'x': sp.Symbol('x'),
                 'w': sp.Symbol('w'), 'n': sp.Symbol('n'), 'G': sp.Symbol('G')})
    eqs = {}
    for name, s in data['eqs'].items():
        eqs[name] = sp.sympify(s)
    return eqs, syms, data['principal']

EQS, SYMS, PRINCIPAL = _load_equations()
JETSYMS = [SYMS[f + sfx] for f in FIELDS for sfx in JETSUF]
PARAMSYMS = [SYMS['r'], SYMS['x'], SYMS['w'], SYMS['n'], SYMS['G']]

# Solve set: identical combinations to the (r, th) solver. In the x
# principal-part report the rr/xx split across E11/E22 differs
# (E11: F0_xx, F2_xx; E22: F0_rr, F2_rr) but E11 + E22 carries the
# same F0/F2 Laplacian pair; E00 (F1), E33 (F2), E03 (W), KG (PH)
# carry their fields' rr + xx parts as before.
SOLVE_SET = {'F0': [('E11', 1.0), ('E22', 1.0)],
             'F1': [('E00', 1.0)],
             'F2': [('E33', 1.0)],
             'W': [('E03', 1.0)],
             'PH': [('KG', 1.0)]}


def solve_exprs():
    out = {}
    for f, combo in SOLVE_SET.items():
        e = sum(c * EQS[nm] for nm, c in combo)
        out[f] = e
    # un-divided KG: PH * KG = Box Phi - V'(s) Phi (no 1/PH blow-up in tail)
    out['PH'] = SYMS['PH'] * out['PH']
    # no cos clearing: the (r, x) expressions carry no removable
    # 1/cos(th) factors (DESIGN-r-costheta-reformulation-2026-12-01.md)
    return out


def lambdify_eqs(names):
    """names: dict key -> sympy expr, or list of equation names (raw EQS).
    Return (residual fns, jet-partial fns) keyed the same way."""
    if isinstance(names, dict):
        items = names.items()
    else:
        items = [(nm, EQS[nm]) for nm in names]
    res_fns, part_fns = {}, {}
    for nm, e in items:
        args = JETSYMS + PARAMSYMS
        res_fns[nm] = sp.lambdify(args, e, 'numpy')
        part_fns[nm] = {}
        for js in JETSYMS + [SYMS['w']]:
            d = sp.diff(e, js)
            if d != 0:
                part_fns[nm][str(js)] = sp.lambdify(args, d, 'numpy')
    return res_fns, part_fns


# ---------------------------------------------------------------- grid / FD
from spin_solver import _deriv_matrices_1d, _quad_weights


def make_mesh_x(nr, nx, rmax=30.0, stretch=1.2):
    xi = np.linspace(0.0, 1.0, nr)
    r = rmax * xi**stretch
    r[0] = 0.0
    # staggered x, GRADED toward the axis (x3): s_j = (j+1/2)/nx,
    # x_j = 1 - (1 - s_j)^1.5 -- no node on axis (x=1) or equator
    # (x=0), so the axis factors 1/(1-x^2) stay finite. Equator
    # spacing grows ~1.5x vs uniform at the same nx (first interval
    # 0.0361 at nx=41 vs 0.0244 uniform); the axis-adjacent node at
    # nx=41 sits at x = 0.99865 (vs 0.98276 on the x2 nx=29 uniform
    # mesh) and the last interval is 0.00565 -- 6.1x finer than the
    # x2 mesh's uniform 0.03448 spacing.
    s = (np.arange(nx) + 0.5) / nx
    x = 1.0 - (1.0 - s) ** 1.5
    return r, x


class GridX:
    def __init__(self, nr, nx, rmax=30.0):
        self.nr, self.nx = nr, nx
        self.r, self.x = make_mesh_x(nr, nx, rmax)
        # r direction: plain one-sided at both ends (BC rows replace PDE
        # at r=0 and r=R nodes anyway); x: ghost (Neumann) both ends.
        Dr, Drr = _deriv_matrices_1d(self.r, 'plain', 'plain')
        Dx, Dxx = _deriv_matrices_1d(self.x, 'ghost-stagger', 'plain',
                                     b_lo=0.0, b_hi=1.0)
        I_r = np.eye(nr); I_x = np.eye(nx)
        # field layout: U[f] is (nr, nx), flattened row-major (r major)
        self.D = {}
        self.D['r'] = sps.csr_matrix(np.kron(Dr, I_x))
        self.D['rr'] = sps.csr_matrix(np.kron(Drr, I_x))
        self.D['x'] = sps.csr_matrix(np.kron(I_r, Dx))
        self.D['xx'] = sps.csr_matrix(np.kron(I_r, Dxx))
        self.D['rx'] = self.D['r'] @ self.D['x']
        self.nn = nr * nx
        self.RR, self.XX = np.meshgrid(self.r, self.x, indexing='ij')

    def jets(self, U):
        """U: dict field->flat array. Returns dict of jet arrays (flat)."""
        J = {}
        for f in FIELDS:
            u = U[f]
            J[f] = u
            J[f + '_r'] = self.D['r'] @ u
            J[f + '_x'] = self.D['x'] @ u
            J[f + '_rr'] = self.D['rr'] @ u
            J[f + '_xx'] = self.D['xx'] @ u
            J[f + '_rx'] = self.D['rx'] @ u
        return J


# ---------------------------------------------------------------- solver
class SolverX:
    def __init__(self, grid, n, G, res_fns, part_fns, anchor_f0=None):
        self.g = grid
        self.n, self.G = n, G
        self.res_fns, self.part_fns = res_fns, part_fns
        self.anchor_f0 = anchor_f0    # if set, w is an unknown, PH(0,eq)=f0
        self.nn = grid.nn
        self.nunk = 5 * self.nn + (1 if anchor_f0 is not None else 0)
        self._bc_rows()
        # row equilibration (inherited): PDE rows near the origin carry
        # 1/r, 1/r^2 coefficients. BC rows keep weight 1.
        rw = np.ones(self.nunk)
        wnode = (grid.r**2/(grid.r**2 + 0.12)).repeat(grid.nx)
        for k in range(5):
            rw[k*self.nn:(k+1)*self.nn] = wnode
        for (f, nd) in self.bc:
            rw[FIELDS.index(f)*self.nn + nd] = 1.0
        self.row_w = rw

    # node helpers
    def node(self, i, j):
        return i * self.g.nx + j

    def _bc_rows(self):
        """Returns dict (field, node) -> bc kind for rows replacing the PDE."""
        nr, nx = self.g.nr, self.g.nx
        bc = {}
        for j in range(nx):
            # outer boundary r = R: Dirichlet all zero
            nd = self.node(nr - 1, j)
            for f in FIELDS:
                bc[(f, nd)] = ('dir', 0.0)
            # origin r = 0
            nd0 = self.node(0, j)
            for f in ['F0', 'F1', 'F2', 'W']:
                bc[(f, nd0)] = ('neu_r', None)
            bc[('PH', nd0)] = ('dir', 0.0) if self.n >= 1 else ('neu_r', None)
        for i in range(1, nr - 1):
            # axis regularity F1 = F2 imposed at the innermost x row
            # (x = 1 - dx/2; converges to the axis condition at O(dx^2))
            bc[('F1', self.node(i, nx - 1))] = ('f1eqf2', None)
        self.bc = bc

    def _bc_residual(self, kind, f, nd, U, w):
        if kind == 'dir':
            return U[f][nd] - 0.0
        if kind == 'neu_r':
            j = nd % self.g.nx
            wts, _ = _quad_weights(self.g.r[[0, 1, 2]], self.g.r[0])
            return sum(wts[q]*U[f][self.node(q, j)] for q in range(3))
        if kind == 'f1eqf2':
            return U['F1'][nd] - U['F2'][nd]
        raise ValueError(kind)

    def residual(self, x, w_fixed=None):
        g = self.g
        U = {f: x[k*self.nn:(k+1)*self.nn] for k, f in enumerate(FIELDS)}
        w = x[-1] if self.anchor_f0 is not None else w_fixed
        J = g.jets(U)
        args = [J[f + sfx] for f in FIELDS for sfx in JETSUF]
        args += [g.RR.ravel(), g.XX.ravel(),
                 np.full(self.nn, w), np.full(self.nn, float(self.n)),
                 np.full(self.nn, self.G)]
        res = np.zeros(self.nunk)
        self._pde_mask = np.ones(self.nunk, dtype=bool)
        for k, f in enumerate(FIELDS):
            vals = np.asarray(self.res_fns[f](*args), dtype=float)
            if vals.ndim == 0:
                vals = np.full(self.nn, float(vals))
            res[k*self.nn:(k+1)*self.nn] = vals.ravel()
        # BC rows
        for (f, nd), (kind, _) in self.bc.items():
            k = FIELDS.index(f)
            res[k*self.nn + nd] = self._bc_residual(kind, f, nd, U, w)
            self._pde_mask[k*self.nn + nd] = False
        if self.anchor_f0 is not None:
            ndeq = self.node(0, 0)     # r=0, equator (x smallest)
            res[-1] = U['PH'][ndeq] - self.anchor_f0
            self._pde_mask[-1] = False
        self._last_args = args
        self._last_res_unweighted = res.copy()
        return res * self.row_w

    def jacobian(self, x, w_fixed=None):
        g = self.g
        U = {f: x[k*self.nn:(k+1)*self.nn] for k, f in enumerate(FIELDS)}
        w = x[-1] if self.anchor_f0 is not None else w_fixed
        args = self._last_args
        nn = self.nn
        blocks = []
        I = sps.identity(nn, format='csr')
        sten = {'': I, '_r': g.D['r'], '_x': g.D['x'], '_rr': g.D['rr'],
                '_xx': g.D['xx'], '_rx': g.D['rx']}
        for k, f in enumerate(FIELDS):
            pf = self.part_fns[f]
            row_blocks = []
            for k2, f2 in enumerate(FIELDS):
                M = None
                for sfx in JETSUF:
                    key = f2 + sfx
                    if key in pf:
                        dv = np.asarray(pf[key](*args), dtype=float)
                        if dv.ndim == 0:
                            dv = np.full(nn, float(dv))
                        term = sps.diags(dv.ravel()) @ sten[sfx]
                        M = term if M is None else M + term
                row_blocks.append(M if M is not None else sps.csr_matrix((nn, nn)))
            blocks.append(row_blocks)
        J = sps.bmat(blocks, format='csr')
        # BC row replacements
        J = J.tolil()
        for (f, nd), (kind, _) in self.bc.items():
            k = FIELDS.index(f)
            row = k*nn + nd
            J[row, :] = 0.0
            if kind == 'dir':
                J[row, k*nn + nd] = 1.0
            elif kind == 'neu_r':
                jj = nd % g.nx
                wts, _ = _quad_weights(g.r[[0, 1, 2]], g.r[0])
                for q in range(3):
                    J[row, k*nn + self.node(q, jj)] = wts[q]
            elif kind == 'f1eqf2':
                J[row, FIELDS.index('F1')*nn + nd] = 1.0
                J[row, FIELDS.index('F2')*nn + nd] = -1.0
        if self.anchor_f0 is not None:
            # w column
            col = np.zeros(self.nunk)
            for k, f in enumerate(FIELDS):
                if 'w' in self.part_fns[f]:
                    dv = np.asarray(self.part_fns[f]['w'](*args), dtype=float)
                    if dv.ndim == 0:
                        dv = np.full(nn, float(dv))
                    col[k*nn:(k+1)*nn] = dv.ravel()
            for (f, nd) in self.bc:
                col[FIELDS.index(f)*nn + nd] = 0.0
            J_ext = sps.vstack([J.tocsr(),
                                sps.csr_matrix((1, J.shape[1]))], format='csr')
            J = sps.hstack([J_ext, col.reshape(-1, 1)], format='lil')
            # anchor row
            J[-1, :] = 0.0
            ndeq = self.node(0, 0)
            J[-1, FIELDS.index('PH')*nn + ndeq] = 1.0
        return (sps.diags(self.row_w) @ J.tocsr()).tocsr()

    def solve(self, x0, w_fixed=None, tol=1e-9, maxit=40, log=print):
        x = x0.copy()
        res = self.residual(x, w_fixed)
        pde = self._pde_mask
        cur = np.max(np.abs(res[pde]))
        log(f"PROGRESS newton it=0 maxPDE={cur:.3e}")
        for it in range(1, maxit + 1):
            J = self.jacobian(x, w_fixed)
            try:
                dx = spla.spsolve(J, -res)
            except Exception as e:
                log(f"PROGRESS newton it={it} spsolve failed: {e}")
                return x, False
            if not np.all(np.isfinite(dx)):
                log(f"PROGRESS newton it={it} nonfinite step")
                return x, False
            lam = 1.0
            ok = False
            for _ in range(12):
                xn = x + lam * dx
                rn = self.residual(xn, w_fixed)
                cn = np.max(np.abs(rn[pde]))
                if np.isfinite(cn) and cn < cur:
                    ok = True
                    break
                lam *= 0.5
            if not ok:
                log(f"PROGRESS newton it={it} line search failed (maxPDE={cur:.3e})")
                return x, False
            x, res, cur = xn, rn, cn
            log(f"PROGRESS newton it={it} lam={lam:.3f} maxPDE={cur:.3e}")
            if cur < tol:
                log(f"PROGRESS newton converged it={it} maxPDE={cur:.3e}")
                return x, True
        return x, cur < tol

    def solve_lm(self, x0, w_fixed=None, tol=1e-6, maxit=80, log=print):
        """Levenberg-damped Newton (inherited from spin_solver.Solver)."""
        import scipy.sparse.linalg as spla
        x = x0.copy()
        res = self.residual(x, w_fixed)
        pde = self._pde_mask
        cur = np.max(np.abs(res[pde]))
        log(f"PROGRESS lm it=0 maxPDE={cur:.3e}")
        damp = 1e-2
        for it in range(1, maxit + 1):
            J = self.jacobian(x, w_fixed)
            try:
                dx = spla.lsqr(J, -res, damp=damp, iter_lim=400,
                               atol=1e-11, btol=1e-11)[0]
            except Exception as e:
                log(f"PROGRESS lm it={it} lsqr failed: {e}")
                return x, False
            if not np.all(np.isfinite(dx)):
                damp *= 8; continue
            lam, ok = 1.0, False
            for _ in range(10):
                xn = x + lam * dx
                rn = self.residual(xn, w_fixed)
                cn = np.max(np.abs(rn[pde]))
                if np.isfinite(cn) and cn < cur:
                    ok = True; break
                lam *= 0.5
            if not ok:
                damp *= 8
                log(f"PROGRESS lm it={it} step rejected, damp->{damp:.1e} "
                    f"(maxPDE={cur:.3e})")
                if damp > 1e4:
                    return x, False
                continue
            x, res, cur = xn, rn, cn
            damp = max(damp * 0.3, 1e-7)
            log(f"PROGRESS lm it={it} lam={lam:.3f} damp={damp:.1e} "
                f"maxPDE={cur:.3e}")
            if cur < tol:
                log(f"PROGRESS lm converged it={it} maxPDE={cur:.3e}")
                return x, True
        return x, cur < tol
