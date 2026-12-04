"""
FL-675 ECF-T (tilted Einstein-Converted Fabric) solver module.
Nov 29, 2026. Stage B build under DESIGN-fl675-einstein-house-coupling.

System: FL-630/631 ECF (Einstein equations, frozen field as matter,
V(s) = s - s^2 + 0.5 s^3) extended with register P-04 Form A reduced
to a classical prescribed density: a static matter ball with proper
density rho_m(r) = rho0 * w(r) (Woods-Saxon, radius Rm, skin a) that
(a) gravitates (its density enters m'), and (b) tilts the scalar's
potential: V_eff(s; r) = V(s) - A(r) s, A(r) = alpha * rho_m(r).
alpha = 0 or rho0 = 0 returns the FL-630 system identically.

Conventions identical to fl630_solver.py (imported nowhere; this is a
new module re-implementing its RHS with the two extra terms, so the
reduction is term-by-term visible):
  metric ds^2 = -e^{2nu} dt^2 + dr^2/(1-2m/r) + r^2 dOm^2
  kap = 16 pi G ; m' = 4 pi G r^2 rho_tot
  state y = (f, fp, m, nu); nu solved with nu(r0)=0, shifted at the
  end so nu(inf)=0; w_phys = w_sol * exp(-nu(inf)).
Modes: A) f(0) fixed, omega eigenvalue (gate / anchors)
       B) omega fixed, f(0) eigenvalue (knot cells)
       L) omega = 0, f(0) eigenvalue (ambient-level cells)
"""
import numpy as np
from scipy.integrate import solve_bvp, simpson

R0 = 1e-4
RMAX = 40.0


def V_of(s):
    return s - s**2 + 0.5 * s**3


def Vp_of(s):
    return 1.0 - 2.0 * s + 1.5 * s**2


def s_plus(A):
    """Desk equilibrium branch of the tilted potential (A > 1/3)."""
    return (2.0 + np.sqrt(6.0 * A - 2.0)) / 3.0


def w_profile(x, Rm, skin):
    """Woods-Saxon ball shape, 1 inside, 0 outside."""
    z = (x - Rm) / skin
    return 1.0 / (1.0 + np.exp(np.clip(z, -60.0, 60.0)))


def rhs_factory(Gv, wv, rho0=0.0, Rm=12.0, skin=0.5, alpha=0.0):
    def rhs(x, y):
        f, fp, m, nu = y
        xs = np.maximum(x, R0)
        den = 1.0 - 2.0 * m / xs
        e2nu = np.exp(-2.0 * nu)
        s = f**2
        rm = rho0 * w_profile(xs, Rm, skin) if rho0 > 0.0 else 0.0
        A = alpha * rm
        Veff = V_of(s) - A * s
        rho = wv**2 * e2nu * f**2 + den * fp**2 + Veff + rm
        pr = wv**2 * e2nu * f**2 + den * fp**2 - Veff
        mp = 4.0 * np.pi * Gv * xs**2 * rho
        nup = (m / xs**2 + 4.0 * np.pi * Gv * xs * pr) / den
        lamp = (mp / xs - m / xs**2) / den
        fpp = -(2.0 / xs + nup - lamp) * fp \
            - (wv**2 * e2nu - (Vp_of(s) - A)) * f / den
        return np.vstack((fp, fpp, mp, nup))
    return rhs


def reads(r, f, fp, m, nu, w_phys, Gv, rho0, Rm, skin, alpha):
    """Reads + mass ledger on a packaged solution (nu in inf gauge)."""
    den = np.maximum(1.0 - 2.0 * m / np.maximum(r, R0), 1e-12)
    s = f**2
    rm = rho0 * w_profile(r, Rm, skin) if rho0 > 0.0 else np.zeros_like(r)
    A = alpha * rm
    e2nu = np.exp(-2.0 * nu)
    # charge: Q = 8 pi \int w e^{-nu} f^2 r^2 / sqrt(1-2m/r) dr
    Q = float(8.0 * np.pi * w_phys
              * simpson(np.exp(-nu) * f**2 * r**2 / np.sqrt(den), x=r)) \
        if w_phys > 0 else 0.0
    # mass ledger: M_ADM = 4 pi G \int rho_tot r^2 dr, split by term
    terms = dict(
        kin=w_phys**2 * e2nu * f**2,
        grad=den * fp**2,
        pot=V_of(s),
        tilt=-A * s,
        matter=rm,
    )
    ledger = {k: float(4.0 * np.pi * Gv * simpson(v * r**2, x=r))
              for k, v in terms.items()}
    ledger_sum = float(sum(ledger.values()))
    # interior plateau of s (ambient-level read): median over the
    # ball's deep interior
    inner = (r >= 0.3) & (r <= max(Rm - 1.5 * skin - 0.5, 0.4))
    plateau = float(np.median(s[inner])) if np.any(inner) else float('nan')
    return dict(Q=Q, ledger=ledger, ledger_sum=ledger_sum,
                plateau_s=plateau,
                s_core=float(s[0]), f0=float(f[0]),
                max2mr=float(np.max(2.0 * m[1:] / r[1:])))


def _package(sol, w_sol, rmax, Gv, rho0, Rm, skin, alpha):
    xs = np.linspace(R0, rmax, 20001)
    fv, fpv, mv, nuv = sol.sol(xs)
    nu_inf = float(nuv[-1])
    w_phys = float(w_sol) * float(np.exp(-nu_inf))
    nu_phys = nuv - nu_inf
    rd = reads(xs, fv, fpv, mv, nu_phys, w_phys, Gv, rho0, Rm, skin, alpha)
    return dict(r=xs, f=fv, fp=fpv, m=mv, nu=nu_phys, w_sol=float(w_sol),
                w_phys=w_phys, M_ADM=float(mv[-1]),
                resid=float(sol.rms_residuals.max()),
                guess=(sol.x, sol.y, sol.p), **rd)


def _bc_modeA(f0):
    def bc(ya, yb, p):
        return np.array([ya[0] - f0, ya[1], ya[2], ya[3], yb[0]])
    return bc


def _bc_eig(ya, yb, p):
    return np.array([ya[0] - p[0], ya[1], ya[2], ya[3], yb[0]])


def solve_modeA(Gv, f0, guess=None, nmesh=500, rmax=RMAX, tol=1e-8,
                rho0=0.0, Rm=12.0, skin=0.5, alpha=0.0, w_guess=0.85):
    if guess is None:
        xg = np.linspace(R0, rmax, nmesh)
        yg = np.vstack((f0 * np.exp(-(xg / 4.0)**2), np.zeros_like(xg),
                        np.zeros_like(xg), np.zeros_like(xg)))
        pg = [w_guess]
    else:
        xg, yg, pg = guess

    def rhs(x, y, p):
        return rhs_factory(Gv, p[0], rho0, Rm, skin, alpha)(x, y)

    sol = solve_bvp(rhs, _bc_modeA(f0), xg, yg, p=pg, tol=tol,
                    max_nodes=60000)
    if not sol.success:
        return None
    return _package(sol, float(sol.p[0]), rmax, Gv, rho0, Rm, skin, alpha)


def solve_modeB(Gv, w_target, pkg=None, tol=1e-8, rmax=RMAX,
                rho0=0.0, Rm=12.0, skin=0.5, alpha=0.0):
    """omega (physical) fixed, f(0) eigenvalue. pkg = guess package."""
    if pkg is None:
        return None
    xg, yg, _ = pkg['guess']
    w_gauge = w_target
    out = None
    for _ in range(8):
        def rhs2(x, y, p, _wg=w_gauge):
            return rhs_factory(Gv, _wg, rho0, Rm, skin, alpha)(x, y)
        sol = solve_bvp(rhs2, _bc_eig, xg, yg, p=[pkg['f0']], tol=tol,
                        max_nodes=60000)
        if not sol.success:
            return None
        out = _package(sol, w_gauge, rmax, Gv, rho0, Rm, skin, alpha)
        out['f0'] = float(sol.p[0])
        if abs(out['w_phys'] - w_target) < 1e-7:
            break
        w_gauge *= w_target / out['w_phys']
        xg, yg, _ = out['guess']
        pkg = dict(pkg, f0=out['f0'])
    return out


def solve_modeL(Gv, f0_guess, guess=None, nmesh=800, rmax=RMAX, tol=1e-8,
                rho0=0.0, Rm=12.0, skin=0.5, alpha=0.0):
    """omega = 0 ambient-level cell: f(0) eigenvalue on the level branch."""
    if guess is None:
        xg = np.linspace(R0, rmax, nmesh)
        f_guess = f0_guess * w_profile(xg, Rm, skin) \
            + f0_guess * np.exp(-np.maximum(xg - Rm, 0.0))
        yg = np.vstack((f_guess, np.zeros_like(xg),
                        np.zeros_like(xg), np.zeros_like(xg)))
        pg = [f0_guess]
    else:
        xg, yg, pg = guess

    def rhs(x, y, p):
        return rhs_factory(Gv, 0.0, rho0, Rm, skin, alpha)(x, y)

    sol = solve_bvp(rhs, _bc_eig, xg, yg, p=pg, tol=tol, max_nodes=60000)
    if not sol.success:
        return None
    out = _package(sol, 0.0, rmax, Gv, rho0, Rm, skin, alpha)
    out['f0'] = float(sol.p[0])
    return out
