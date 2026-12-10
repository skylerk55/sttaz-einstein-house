"""
Pre-gate system check for the (r, x = cos th) x3 fork (spin_solver_x3,
axis end plain per DIAGNOSIS-f2-corner-2026-12-03.md)
(DESIGN-r-costheta-reformulation-2026-12-01.md, build step 2).
Transform FL-631's judged anchor A profile (Schwarzschild gauge,
fl631-build/anchorA_base.npz) to the KK isotropic gauge and evaluate
ALL derived (r, x) equation residuals (equations_x.json) on the solver
grid. On a true solution every residual must sit at the finite-
difference truncation level (the (r, th) system's licensing baseline,
RESULTS-spinning-conversion-2026-11-29.md Sec.1: E-eqs 1.4e-2 body,
KG 3.4e-2 body, E12/E21 ~1e-15, E03/E30 identically 0). A single O(1)
component = a derivation/transcription error in that component.
Dec 1, 2026. x-grid: GRADED staggered (cell-centred) nodes in [0,1],
x_j = 1 - (1 - s_j)^1.5 (spin_solver_x3 grading, exponent 1.5);
derivative matrices ghost-stagger (even-parity) at x=0 (equator)
and PLAIN one-sided at x=1 (axis) -- the spin_solver_x3 operator.
NOTE: this script builds its own local GridX (it does not import
spin_solver_x), so the x2 axis fix is applied at its local
deriv-matrix call, and the x3 GRADED node placement (mirroring
spin_solver_x3.GridX exactly: x_j = 1 - (1 - s_j)^1.5,
s_j = (j+1/2)/nx) is applied to its local node construction.
"""
import json, time
import numpy as np
import sympy as sp
import spin_solver as SS   # only for _deriv_matrices_1d / mesh machinery

t0 = time.time()
def log(msg):
    print(f"[{time.time()-t0:7.1f}s] PROGRESS {msg}", flush=True)

FIELDS = SS.FIELDS
JETSUF_X = ['', '_r', '_x', '_rr', '_xx', '_rx']

with open('equations_x.json') as fh:
    XDATA = json.load(fh)
XSYMS = {}
for f in FIELDS:
    for sfx in JETSUF_X:
        XSYMS[f + sfx] = sp.Symbol(f + sfx)
XSYMS.update({'r': sp.Symbol('r'), 'x': sp.Symbol('x'),
              'w': sp.Symbol('w'), 'n': sp.Symbol('n'), 'G': sp.Symbol('G')})
XEQS = {nm: sp.sympify(s) for nm, s in XDATA['eqs'].items()}
XJETSYMS = [XSYMS[f + sfx] for f in FIELDS for sfx in JETSUF_X]
XPARAMSYMS = [XSYMS['r'], XSYMS['x'], XSYMS['w'], XSYMS['n'], XSYMS['G']]

def lambdify_residuals(names):
    fns = {}
    for nm in names:
        fns[nm] = sp.lambdify(XJETSYMS + XPARAMSYMS, XEQS[nm], 'numpy')
    return fns


class GridX:
    """(r, x) grid mirroring spin_solver.Grid conventions."""
    def __init__(self, nr, nx, rmax=30.0):
        self.nr, self.nx = nr, nx
        xi = np.linspace(0.0, 1.0, nr)
        self.r = rmax * xi**1.2
        self.r[0] = 0.0
        s = (np.arange(nx) + 0.5) / nx
        self.x = 1.0 - (1.0 - s) ** 1.5   # graded toward axis (x3); staggered: no node at 0 or 1
        Dr, Drr = SS._deriv_matrices_1d(self.r, 'plain', 'plain')
        Dx, Dxx = SS._deriv_matrices_1d(self.x, 'ghost-stagger',
                                        'plain', b_lo=0.0, b_hi=1.0)
        I_r = np.eye(nr); I_x = np.eye(nx)
        import scipy.sparse as sps
        self.D = {}
        self.D['r'] = sps.csr_matrix(np.kron(Dr, I_x))
        self.D['rr'] = sps.csr_matrix(np.kron(Drr, I_x))
        self.D['x'] = sps.csr_matrix(np.kron(I_r, Dx))
        self.D['xx'] = sps.csr_matrix(np.kron(I_r, Dxx))
        self.D['rx'] = self.D['r'] @ self.D['x']
        self.nn = nr * nx
        self.RR, self.XX = np.meshgrid(self.r, self.x, indexing='ij')

    def jets(self, U):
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


def main():
    d = np.load('../fl631-build/anchorA_base.npz')
    R, f, m, nu = d['r'], d['f'], d['m'], d['nu']
    w_phys = float(d['w']); G = 0.0090293
    print(f"anchor A: w_phys={w_phys:.8f} M={m[-1]:.5f} f0={f[0]:.4f}",
          flush=True)

    # isotropic transform: dF/dR = 1/R - 1/(R sqrt(1-2m/R)), F(RMAX)=0
    den = np.sqrt(np.maximum(1 - 2*m/np.maximum(R, 1e-9), 1e-12))
    integrand = 1.0/R - 1.0/(R*den)
    F = np.zeros_like(R)
    for i in range(len(R)-2, -1, -1):
        F[i] = F[i+1] - 0.5*(integrand[i] + integrand[i+1])*(R[i+1]-R[i])
    r_iso = R*np.exp(-F)
    print(f"isotropic range: r_iso [{r_iso[0]:.4f}, {r_iso[-1]:.2f}]",
          flush=True)

    def profile_on_grid(g):
        Fg = np.interp(g.RR, r_iso, F)
        R_of = g.RR*np.exp(Fg)
        U = {}
        U['F0'] = np.interp(R_of, R, nu).reshape(g.RR.shape)
        U['F1'] = Fg.reshape(g.RR.shape)
        U['F2'] = Fg.reshape(g.RR.shape)
        U['W'] = np.zeros_like(g.RR)
        U['PH'] = np.interp(R_of, R, f).reshape(g.RR.shape)
        return {k: v.ravel() for k, v in U.items()}

    names = list(XEQS.keys())
    log("lambdifying (r,x) residuals")
    res_fns = lambdify_residuals(names)
    log("lambdify done")
    g = GridX(72, 29)
    U = profile_on_grid(g)
    J = g.jets(U)
    args = [J[f + sfx] for f in FIELDS for sfx in JETSUF_X]
    args += [g.RR.ravel(), g.XX.ravel(), np.full(g.nn, w_phys),
             np.zeros(g.nn), np.full(g.nn, G)]
    Fg_full = np.interp(g.RR, r_iso, F)
    Rareal = g.RR*np.exp(Fg_full)
    body = (Rareal > 0.3) & (Rareal < 12.0)
    print("equation residuals on transformed judged profile (max |.|):",
          flush=True)
    results = {}
    for nm in names:
        vals = np.asarray(res_fns[nm](*args), dtype=complex)
        if vals.ndim == 0:
            vals = np.full(g.nn, complex(vals))
        v = np.abs(vals.real).reshape(g.nr, g.nx)
        if nm == 'KG':
            v = v * np.abs(U['PH']).reshape(g.nr, g.nx)  # un-divided form
        bmax = float(np.max(v[body])); amax = float(np.max(v))
        results[nm] = {'body': bmax, 'all': amax}
        line = f"  {nm}: body={bmax:.3e}  all={amax:.3e}"
        if bmax > 0.1:
            ib = np.unravel_index(np.argmax(np.where(body, v, 0.0)), v.shape)
            line += (f"  <-- O(1) BODY COMPONENT at (r={g.r[ib[0]]:.3f}, "
                     f"x={g.x[ib[1]]:.4f})")
        print(line, flush=True)
    print("principal parts (equations_x.json):", flush=True)
    for nm, pp in XDATA['principal'].items():
        print(f"  {nm}: {pp}", flush=True)
    with open('check_x3_results.json', 'w') as fh:
        json.dump({'grid': [72, 29], 'w_phys': w_phys, 'G': G,
                   'residuals': results}, fh, indent=1)
    log("saved check_x3_results.json")


if __name__ == '__main__':
    main()
