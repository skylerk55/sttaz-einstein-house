"""
FL-631 reads module: benchmark instruments for the ECF conversion,
round 2. Operates on solution packages from fl630_solver (imported,
never modified) or on npz archives of the same profiles.
Metric: ds^2 = -e^{2 nu} dt^2 + dr^2/(1 - 2m/r) + r^2 dOm^2.
All reads carry an analytic-Schwarzschild control at the same
M_ADM through the identical pipeline (instrument calibration).
"""
import numpy as np
from scipy.integrate import solve_ivp, simpson

RMAX = 40.0


def stations_mask(r, f):
    """Exterior stations: smallest r >= 10 with f^2 < 1e-7, to r=38."""
    ok = np.where((r >= 10.0) & (f**2 < 1e-7))[0]
    rs = float(r[ok[0]]) if len(ok) else 10.0
    return (r >= rs) & (r <= 38.0), rs


def potential_fits(r, m, nu, mask):
    """Fit Phi_t = -nu = a_t/r + b_t/r^2 ; Phi_s = m/r = a_s/r + b_s/r^2
    over stations. Returns dict with a_t, a_s, beta_conv, tail p."""
    x = r[mask]
    A = np.vstack((1.0 / x, 1.0 / x**2)).T
    ct, *_ = np.linalg.lstsq(A, -nu[mask], rcond=None)
    cs, *_ = np.linalg.lstsq(A, m[mask] / x, rcond=None)
    a_t, a_s = float(ct[0]), float(cs[0])
    # tail exponent: power fit of Phi_t over stations
    lx, ly = np.log(x), np.log(-nu[mask])
    slope = float(np.polyfit(lx, ly, 1)[0])
    return dict(a_t=a_t, b_t=float(ct[1]), a_s=a_s, b_s=float(cs[1]),
                beta_conv=a_s / a_t, tail_p=-slope)


def schwarzschild_arrays(M, r):
    """Analytic Schwarzschild m, nu on grid r (exterior use only)."""
    m = np.full_like(r, M)
    nu = 0.5 * np.log(np.maximum(1.0 - 2.0 * M / r, 1e-12))
    return m, nu


class Metric:
    """Interpolated metric from a package, Schwarzschild tail beyond
    the solved domain at M_ADM. Interpolation uses a subsampled
    grid (every 5th point, dr = 0.01) for integrator speed."""

    def __init__(self, r, m, nu, M):
        sl = slice(None, None, 5)
        self.r, self.m, self.nu = r[sl], m[sl], nu[sl]
        self.M = float(M)

    def m_of(self, rr):
        rr = np.asarray(rr, dtype=float)
        out = np.interp(rr, self.r, self.m)
        return np.where(rr > self.r[-1], self.M, out)

    def nu_of(self, rr):
        rr = np.asarray(rr, dtype=float)
        base = np.interp(rr, self.r, self.nu)
        tail = 0.5 * np.log(1.0 - 2.0 * self.M / np.maximum(rr, 2.0 * self.M + 1e-9))
        return np.where(rr > self.r[-1], tail, base)


def _orbit_rhs(F):
    """u'' = F'(u)/2 system for (du/dphi)^2 = F(u); F' by central diff."""
    def rhs(phi, y):
        u, v = y
        h = 1e-6 * max(abs(u), 1e-3)
        Fp = (F(u + h) - F(u - h)) / (2.0 * h)
        return [v, 0.5 * Fp]
    return rhs


def deflection(met, b, tol=1e-10):
    """Null deflection at impact parameter b, integrated from r=40
    in and back out. Returns alpha (rad)."""
    M = met.M

    def F(u):
        r = 1.0 / u
        return (1.0 - 2.0 * met.m_of(r) * u) * (np.exp(-2.0 * met.nu_of(r)) / b**2 - u**2)

    u0 = 1.0 / RMAX
    v0 = float(np.sqrt(max(F(u0), 0.0)))  # incoming: u increasing
    sol = solve_ivp(_orbit_rhs(F), (0.0, 12.0), [u0, v0], rtol=tol,
                    atol=tol * 0.01, dense_output=True, max_step=0.05)

    def g(phi):
        return sol.sol(phi)[0] - u0
    # find return crossing after perihelion: scan
    phis = np.linspace(0.1, 12.0, 4000)
    vals = sol.sol(phis)[0] - u0
    idx = np.where((vals[:-1] > 0) & (vals[1:] <= 0))[0]
    if len(idx) == 0:
        return None
    lo, hi = phis[idx[0]], phis[idx[0] + 1]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    dphi = 0.5 * (lo + hi)
    return float(dphi - 2.0 * np.arccos(b / RMAX))


def precession(met, r_p, r_a, tol=1e-10):
    """Timelike perihelion advance per orbit between turning radii
    r_p, r_a. Returns delta_varpi (rad/orbit) or None."""
    u_p, u_a = 1.0 / r_p, 1.0 / r_a

    def coeffs(u):
        r = 1.0 / u
        return (1.0 - 2.0 * met.m_of(r) * u), np.exp(-2.0 * met.nu_of(r))

    # turning conditions: e^{-2nu} A - B = u^2 at u_p and u_a,
    # A = (eps/h)^2, B = 1/h^2
    _, e_p = coeffs(u_p)
    _, e_a = coeffs(u_a)
    Mtx = np.array([[e_p, -1.0], [e_a, -1.0]])
    A, B = np.linalg.solve(Mtx, np.array([u_p**2, u_a**2]))
    if B <= 0:
        return None

    def G(u):
        c, e = coeffs(u)
        return c * (e * A - u**2 - B)

    sol = solve_ivp(_orbit_rhs(G), (0.0, 15.0), [u_p, 0.0], rtol=tol,
                    atol=tol * 0.01, dense_output=True, max_step=0.05)
    phis = np.linspace(0.05, 15.0, 12000)
    u = sol.sol(phis)[0]
    # perihelia = local maxima of u above midpoint
    mid = 0.5 * (u_p + u_a)
    peaks = []
    for i in range(1, len(phis) - 1):
        if u[i] > mid and u[i] >= u[i - 1] and u[i] >= u[i + 1]:
            peaks.append(phis[i])
    if len(peaks) < 2:
        return None
    return float((peaks[1] - peaks[0]) - 2.0 * np.pi)


def shapiro_excess(met, r1=12.0, r2=38.0):
    """Radial null excess coordinate time, one way, r1 -> r2."""
    r = met.r
    sel = (r >= r1) & (r <= r2)
    integrand = np.exp(-met.nu[sel]) / np.sqrt(1.0 - 2.0 * met.m[sel] / r[sel]) - 1.0
    return float(simpson(integrand, x=r[sel]))


def control_metric(M):
    r = np.linspace(1e-4, RMAX, 20001)
    m, nu = schwarzschild_arrays(M, r)
    return Metric(r, m, nu, M), r, m, nu
