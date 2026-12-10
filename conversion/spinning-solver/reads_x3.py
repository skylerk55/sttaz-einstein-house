"""
Reads for the axisymmetric ECF solver in (r, x = cos th) coordinates --
reads_x3: fork of reads_x.py for the spin_solver_x3 operator
(DIAGNOSIS-f2-corner-2026-12-03.md, Dec 3, 2026). Functionally
identical to reads_x.py: reads_x contains no x derivative-matrix
construction of its own (grid D matrices come from the caller's
grid; its one internal deriv call is the r-direction plain/plain
Misner-Sharp slice, unaffected by the axis fix). It is used here
only with spin_solver_x3.GridX grids. Changes from the (r, th) reads, all from x = cos th,
dx = -sin(th) dth:
  kin/rho: PH_th^2 / r^2 -> (1 - x^2) PH_x^2 / r^2 ;
           n^2 PH^2 e^{-2F2} / (r^2 sin^2 th) -> / (r^2 (1 - x^2)) ;
  sqrt(-g) = e^{F0 + 2F1 + F2} r^2   (the sin th of the th form is
           exactly cancelled by the dth/dx Jacobian);
  angular integrals: int F sin(th) dth over the quarter domain
           -> int F dx over [0, 1];
  sphere averages: sin(th)-weighted -> uniform in x;
  Misner-Sharp equatorial slice: th = pi/2 -> x = 0 (j = 0).
Functionals otherwise identical (programme normalisation).
"""
import numpy as np
from scipy.integrate import simpson


def V_of(s):
    return s - s**2 + 0.5 * s**3


def _trap2_x(F, r, x):
    """Integrate F(r, x) over the quarter domain (x in [0,1]) and
    double for the full sphere (even parity). x nodes are staggered
    (no node on equator or axis): extend with nearest-node values --
    the same endpoint treatment as the (r, th) _trap2."""
    xext = np.concatenate([[0.0], x, [1.0]])
    Fext = np.zeros((F.shape[0], F.shape[1] + 2))
    Fext[:, 1:-1] = F
    Fext[:, 0] = F[:, 0]
    Fext[:, -1] = F[:, -1]
    return 2.0 * simpson(simpson(Fext, x=xext, axis=1), x=r)


def volume_reads(g, U, w, n, G):
    """U: dict field -> (nr, nx) arrays. Returns Q, J_vol, rho diag."""
    F0, F1, F2, W, PH = (U[k] for k in ['F0', 'F1', 'F2', 'W', 'PH'])
    r, x = g.r, g.x
    RR, XX = np.meshgrid(r, x, indexing='ij')
    s2 = 1.0 - XX**2                     # sin^2(th)
    PHr = (g.D['r'] @ PH.ravel()).reshape(PH.shape)
    PHx = (g.D['x'] @ PH.ravel()).reshape(PH.shape)
    eF0 = np.exp(-2 * F0)
    with np.errstate(divide='ignore', invalid='ignore'):
        azterm = np.where(RR**2 * s2 > 1e-12,
                          n**2 * PH**2 * np.exp(-2 * F2) / np.maximum(RR**2 * s2, 1e-300),
                          0.0)
    grad = np.exp(-2 * F1) * (PHr**2 + s2 * PHx**2 / np.maximum(RR, 1e-300)**2)
    kin = -eF0 * (w - n * W)**2 * PH**2 + grad + azterm
    rho = eF0 * (w**2 - n**2 * W**2) * PH**2 + grad + azterm + V_of(PH**2)
    jt = 2 * (w - n * W) * eF0 * PH**2
    Ttph = n * jt
    sqg = np.exp(F0 + 2 * F1 + F2) * RR**2
    Q = 2 * np.pi * _trap2_x(jt * sqg, r, x)
    Jv = 2 * np.pi * _trap2_x(Ttph * sqg, r, x)
    return dict(Q=float(Q), J_vol=float(Jv), rho=rho)


def asymp_reads(g, U, G, rfit=(14.0, 24.0)):
    """M_ADM from -r*F0 monopole fit; cross-checks from F1, F2; J from W."""
    F0, F1, F2, W = (U[k] for k in ['F0', 'F1', 'F2', 'W'])
    r = g.r
    sel = (r >= rfit[0]) & (r <= rfit[1])
    rr = r[sel]
    # monopole: x-average (the dx measure IS the sphere average measure)
    F0m = F0[sel].mean(axis=1)
    F1m = F1[sel].mean(axis=1)
    F2m = F2[sel].mean(axis=1)
    A = np.vstack([np.ones_like(rr), 1.0 / rr, 1.0 / rr**2]).T
    b0 = np.linalg.lstsq(A, F0m, rcond=None)[0][1]
    b1 = np.linalg.lstsq(A, F1m, rcond=None)[0][1]
    b2 = np.linalg.lstsq(A, F2m, rcond=None)[0][1]
    # J: W ~ 2 G J / r^3 ; x-average excluding end columns
    Wsel = W[sel][:, 1:-1]
    Jest = Wsel * rr[:, None]**3 / (2 * G)
    return dict(M_ADM=float(-b0), M_F1=float(b1), M_F2=float(b2),
                J_asym=float(np.median(Jest)), J_asym_scatter=float(np.std(Jest)))


def misner_sharp_eq(g, U):
    """Equatorial Misner-Sharp mass profile and areal radius (n=0 exact).
    Equator is x = 0 -> j = 0."""
    F1, F2 = U['F1'], U['F2']
    r = g.r
    jeq = 0
    Req = r * np.exp(F2[:, jeq])
    import spin_solver as _SS
    D1r, _ = _SS._deriv_matrices_1d(r, 'plain', 'plain')
    dR = D1r @ Req
    ms = 0.5 * Req * (1.0 - np.exp(-2 * F1[:, jeq]) * dR**2)
    for _ in range(2):
        pad = np.pad(ms, 2, mode='edge')
        ms = np.convolve(pad, np.ones(5) / 5.0, mode='valid')
    return Req, ms


def r99_from_ms(Req, ms, M_ADM):
    if ms[-1] < 0.99 * M_ADM:
        return float('nan')
    return float(np.interp(0.99 * M_ADM, ms, Req))
