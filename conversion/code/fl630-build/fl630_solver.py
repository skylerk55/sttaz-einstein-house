"""
FL-630 ECF (Einstein-Converted Fabric) solver module.
Nov 25, 2026. LABELLED VARIANT machinery; the frozen home model is
never modified. System: Einstein's equations G_mn = 8 pi G_E T_mn[phi]
with the frozen field as matter (complex scalar, m=1, lam=1,
gamma_sextic=0.5, V(s) = s - s^2 + 0.5 s^3, s = f^2), static spherical
metric ds^2 = -e^{2 nu} dt^2 + dr^2/(1 - 2m/r) + r^2 dOm^2.
Conventions identical to the programme's Family-2 C0 system
(fork4-build/f41_coupled_charge.py, arch-checked there to 4.4e-16):
  kap = 16 pi G ; T components carry the programme's 1/2 normalisation,
  so m' = 4 pi G r^2 rho with rho the full density below.
State y = (f, fp, m, nu); nu solved with nu(r0)=0 and shifted at the
end so nu(inf)=0; physical tone w_phys = w_sol * exp(-nu(inf)).
Modes: A) f(0) fixed, omega eigenvalue (FL-525/Fork 4 anchor mode);
       B) omega fixed, f(0) eigenvalue (ladder mode).
"""
import numpy as np
from scipy.integrate import solve_bvp, simpson, cumulative_trapezoid

R0 = 1e-4
RMAX = 40.0
F0_ANCHOR = 1.0633
W_ANCHOR = 0.85


def V_of(s):
    return s - s**2 + 0.5 * s**3


def Vp_of(s):
    return 1.0 - 2.0 * s + 1.5 * s**2


def rhs_factory(Gv, wv):
    def rhs(x, y):
        f, fp, m, nu = y
        xs = np.maximum(x, R0)
        den = 1.0 - 2.0 * m / xs
        e2nu = np.exp(-2.0 * nu)
        s = f**2
        rho = wv**2 * e2nu * f**2 + den * fp**2 + V_of(s)
        pr = wv**2 * e2nu * f**2 + den * fp**2 - V_of(s)
        mp = 4.0 * np.pi * Gv * xs**2 * rho
        nup = (m / xs**2 + 4.0 * np.pi * Gv * xs * pr) / den
        lamp = (mp / xs - m / xs**2) / den
        fpp = -(2.0 / xs + nup - lamp) * fp - (wv**2 * e2nu - Vp_of(s)) * f / den
        return np.vstack((fp, fpp, mp, nup))
    return rhs


def _package(sol, w_sol, rmax):
    xs = np.linspace(R0, rmax, 20001)
    fv, fpv, mv, nuv = sol.sol(xs)
    nu_inf = float(nuv[-1])
    w_phys = float(w_sol) * float(np.exp(-nu_inf))
    nu_phys = nuv - nu_inf
    return dict(r=xs, f=fv, fp=fpv, m=mv, nu=nu_phys, w_sol=float(w_sol),
                w_phys=w_phys, M_ADM=float(mv[-1]),
                max2mr=float(np.max(2.0 * mv[1:] / xs[1:])),
                resid=float(sol.rms_residuals.max()),
                guess=(sol.x, sol.y, sol.p),
                f0=float(fv[0]))


def solve_modeA(Gv, f0=F0_ANCHOR, guess=None, nmesh=500, rmax=RMAX, tol=1e-8):
    """f(0) fixed, omega eigenvalue. Returns solution dict or None."""
    if guess is None:
        xg = np.linspace(R0, rmax, nmesh)
        yg = np.vstack((f0 * np.exp(-(xg / 4.0)**2), np.zeros_like(xg),
                        np.zeros_like(xg), np.zeros_like(xg)))
        pg = [W_ANCHOR]
    else:
        xg, yg, pg = guess

    def rhs(x, y, p):
        return rhs_factory(Gv, p[0])(x, y)

    def bc(ya, yb, p):
        return np.array([ya[0] - f0, ya[1], ya[2], ya[3], yb[0]])

    sol = solve_bvp(rhs, bc, xg, yg, p=pg, tol=tol, max_nodes=60000)
    if not sol.success:
        return None
    return _package(sol, float(sol.p[0]), rmax)


def solve_modeB(Gv, w_target, pkg=None, tol=1e-8, rmax=RMAX):
    """omega fixed, f(0) eigenvalue. pkg = a modeA/modeB package dict
    used as the continuation guess (its mesh, profile and f0)."""
    if pkg is None:
        return None
    xg, yg, _ = pkg['guess']

    def rhs(x, y, p):
        return rhs_factory(Gv, w_target)(x, y)

    def bc(ya, yb, p):
        return np.array([ya[0] - p[0], ya[1], ya[2], ya[3], yb[0]])

    # The RHS tone is in the nu(0)=0 gauge; the physical tone is
    # w_gauge * exp(-nu(inf)). Iterate the gauge tone so the PHYSICAL
    # tone lands on w_target.
    w_gauge = w_target
    out = None
    for _ in range(8):
        def rhs2(x, y, p, _wg=w_gauge):
            return rhs_factory(Gv, _wg)(x, y)
        sol = solve_bvp(rhs2, bc, xg, yg, p=[pkg['f0']], tol=tol,
                        max_nodes=60000)
        if not sol.success:
            return None
        out = _package(sol, w_gauge, rmax)
        out['f0'] = float(sol.p[0])
        if abs(out['w_phys'] - w_target) < 1e-7:
            break
        w_gauge *= w_target / out['w_phys']
        xg, yg, _ = out['guess']
        pkg = dict(pkg, f0=out['f0'])
    return out


def flat_reads(r, f, fp, w):
    """Flat-space judged functionals on a profile (FL-294 family)."""
    Vv = V_of(f**2)
    eps = w * w * f**2 + fp**2 + Vv
    E = float(4 * np.pi * simpson(eps * r**2, x=r))
    Q = float(8 * np.pi * w * simpson(f**2 * r**2, x=r))
    return dict(E=E, Q=Q)


def deficit_read(r, f, fp, w):
    """Full FL-294 deficit read (gate instrument, copied from f41)."""
    Vv = V_of(f**2)
    eps = w * w * f**2 + fp**2 + Vv
    delta = 2.0 * w * f**2 - eps
    E_read = float(4 * np.pi * simpson(eps * r**2, x=r))
    Q_read = float(8 * np.pi * w * simpson(f**2 * r**2, x=r))
    D = 4 * np.pi * cumulative_trapezoid(delta * r**2, r, initial=0.0)
    integrand = np.zeros_like(D)
    np.divide(D, r**2, out=integrand, where=(r > 1e-12))
    I_D = float(simpson(integrand, x=r)) + float(D[-1] / r[-1])
    A = I_D / E_read
    imax = int(np.argmax(D))
    return dict(A=float(A), gamma=float(1.0 / (1.0 + A)), E_read=E_read,
                Q_read=Q_read, D_inf=float(D[-1]), D_max=float(D[imax]),
                r_Dmax=float(r[imax]), I_D=I_D)
