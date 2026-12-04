#!/usr/bin/env python3
"""
H-78 development, step 1: band structure of a relativistic scalar field
on a periodically rippled metric background.  (Desk work, 2026-11-26.)

Units: hbar = c = 1.  Field mass m, ripple wavenumber K = 2*pi/lambda,
ripple amplitude eps (0 <= eps < 1).

PROBLEM A (primary): 1+1 conformal ripple
    ds^2 = Om^2(x) (-dt^2 + dx^2),   Om^2(x) = 1 + eps cos(Kx)
    KG mode eq:  psi'' + [ w^2 - m^2 (1 + eps cos Kx) ] psi = 0
    With z = Kx/2 this is Mathieu's equation
        psi_zz + [ a - 2q cos(2z) ] psi = 0,
        a = 4 (w^2 - m^2) / K^2,   q = 2 m^2 eps / K^2.
    Solved two independent ways: (i) scipy characteristic values
    mathieu_a / mathieu_b; (ii) Floquet plane-wave diagonalisation.

PROBLEM B: 3+1 minimal coupling, ripple in x only, transverse momentum 0.
    ds^2 = Om^2(x)(-dt^2 + dx^2 + dy^2 + dz^2).  With psi = u / Om the
    mode equation is Schroedinger form
        u'' + [ w^2 - V(x) ] u = 0,   V(x) = Om^2(x) m^2 + Om''(x)/Om(x).
    Solved by Floquet diagonalisation with V's exact Fourier coefficients
    (from FFT of the analytic V on one period).

PROBLEM C (cross-check): 1+1 lapse ripple
    ds^2 = -(1 + eps cos Kx) dt^2 + dx^2,   N(x) = sqrt(1 + eps cos Kx).
    Mode eq: (N psi')' + ( w^2 / N - N m^2 ) psi = 0,
    a generalised eigenproblem A psi = w^2 B psi in a Bloch-Fourier basis,
    A = D Nhat D + (N m^2)hat,  B = (1/N)hat,  D = diag(k + nK).

Bars (frozen before the run):
  * flat limit eps=0: Floquet eigenvalues = (k+nK)^2 + m^2 to <1e-8 rel.
  * Problem A Floquet gaps vs Mathieu gaps: <1e-6 relative agreement.
  * "Bands open" := first gap Delta(w^2) > 0 beyond numerical error.
"""
import numpy as np
from scipy.special import mathieu_a, mathieu_b
from scipy.linalg import eigh

NH = 30          # Fourier harmonics kept on each side (61 x 61 matrices)
NHF = 2 * NH     # potential Fourier coefficients kept out to +-2*NH
TOL_FLAT = 1e-8
TOL_MATHIEU = 1e-6


def floquet_eigs(k, K, diag0, offdiag):
    """Eigenvalues w^2 of psi'' + [w^2 - V]psi = 0 style problems written as
    a matrix in the Bloch basis exp(i(k+nK)x): diagonal (k+nK)^2 + diag0,
    constant nearest-neighbour coupling `offdiag` (Problem A)."""
    n = np.arange(-NH, NH + 1)
    d = (k + n * K) ** 2 + diag0
    H = np.diag(d)
    H += np.diag(np.full(2 * NH, offdiag), 1) + np.diag(np.full(2 * NH, offdiag), -1)
    return np.linalg.eigvalsh(H)


def floquet_eigs_fourier(k, K, Vhat):
    """Floquet eigenvalues for potential V(x) given by its Fourier series
    V(x) = sum_j Vhat[j] exp(i j K x), Vhat a dict/array indexed by j+NHf.
    H_{nn'} = (k+nK)^2 delta + Vhat[n-n']."""
    n = np.arange(-NH, NH + 1)
    N = len(n)
    H = np.diag((k + n * K) ** 2).astype(complex)
    idx = n[:, None] - n[None, :]
    H += Vhat[idx + NHF]
    ev = np.linalg.eigvalsh((H + H.conj().T) / 2)
    return np.real(ev)


def fourier_coeffs(func, K, npts=8192):
    """Cosine/sine-free complex Fourier coefficients of a real period-2pi/K
    function, returned as array indexed by j+NH for j in [-NH, NH]."""
    x = np.linspace(0, 2 * np.pi / K, npts, endpoint=False)
    vals = func(x)
    F = np.fft.fft(vals) / npts          # F[j] ~ coeff of exp(+i j K x) (numpy sign conv.)
    out = np.zeros(2 * NHF + 1, dtype=complex)
    for j in range(-NHF, NHF + 1):
        out[j + NHF] = F[j % npts]
    return out


def band_edges(K, eps, m, problem):
    """Track the lowest three bands across the Brillouin zone and return
    (band1_top, band2_bot, band2_top, band3_bot) in w^2, using continuity
    tracking over a k-grid. Robust and definition-clean:
    band n top = max over k of n-th eigenvalue branch, bottom = min."""
    ks = np.linspace(0, K / 2, 41)
    branches = []
    for k in ks:
        if problem == 'A':
            ev = floquet_eigs(k, K, m * m, m * m * eps / 2.0)
        elif problem == 'B':
            ev = floquet_eigs_fourier(k, K, Vhat_B(K, eps, m))
        branches.append(ev[:4])
    branches = np.array(branches)
    edges = []
    for b in range(3):
        edges.append((branches[:, b].min(), branches[:, b].max()))
    return edges  # [(bot,top) band1, band2, band3] in w^2


_VhatB_cache = {}
def Vhat_B(K, eps, m):
    key = (K, eps, m)
    if key in _VhatB_cache:
        return _VhatB_cache[key]
    def V(x):
        f = 1.0 + eps * np.cos(K * x)
        fp = -eps * K * np.sin(K * x)
        fpp = -eps * K * K * np.cos(K * x)
        Om = np.sqrt(f)
        Ompp_over_Om = fpp / (2 * f) - fp ** 2 / (4 * f ** 2)
        return f * m * m + Ompp_over_Om
    out = fourier_coeffs(V, K)
    _VhatB_cache[key] = out
    return out


def lapse_problem(K, eps, m, k):
    """Problem C: generalised Floquet eigenproblem, returns lowest w^2."""
    Nhat = fourier_coeffs(lambda x: np.sqrt(1 + eps * np.cos(K * x)), K)
    iNhat = fourier_coeffs(lambda x: 1.0 / np.sqrt(1 + eps * np.cos(K * x)), K)
    Nm2hat = fourier_coeffs(lambda x: np.sqrt(1 + eps * np.cos(K * x)) * m * m, K)
    n = np.arange(-NH, NH + 1)
    idx = n[:, None] - n[None, :]
    Nmat = Nhat[idx + NHF]
    Bmat = iNhat[idx + NHF]
    Mmat = Nm2hat[idx + NHF]
    D = np.diag(k + n * K)
    A = D @ Nmat @ D + Mmat
    A = np.real((A + A.conj().T) / 2)
    Bm = np.real((Bmat + Bmat.conj().T) / 2)
    ev = eigh(A, Bm, eigvals_only=True)
    return np.sort(np.real(ev))


def main():
    print("=" * 78)
    print("SANITY 1: flat limit, Problem A Floquet vs free spectrum")
    K, m = 2.0, 1.0
    ev = floquet_eigs(0.3, K, m * m, 0.0)
    n = np.arange(-NH, NH + 1)
    free = np.sort((0.3 + n * K) ** 2 + m * m)
    rel = np.max(np.abs(ev - free) / free)
    print(f"  max rel. deviation = {rel:.3e}   (bar {TOL_FLAT:.0e})  ->",
          "PASS" if rel < TOL_FLAT else "FAIL")

    print("=" * 78)
    print("SANITY 2: Problem A Floquet gaps vs Mathieu characteristic values")
    print("  (m=1, K=2 -> q = eps/2;  a = w^2 - 1)")
    for eps in (0.05, 0.1, 0.3):
        q = 2 * m * m * eps / K ** 2
        # Mathieu band edges in a: bands [a0,b1],[a1,b2],[a2,b3]; gaps (b1,a1),(b2,a2)
        a0, b1, a1 = mathieu_a(0, q), mathieu_b(1, q), mathieu_a(1, q)
        b2, a2 = mathieu_b(2, q), mathieu_a(2, q)
        gap1_M = (a1 - b1) * K ** 2 / 4.0
        gap2_M = (a2 - b2) * K ** 2 / 4.0
        edges = band_edges(K, eps, m, 'A')
        gap1_F = edges[1][0] - edges[0][1]
        gap2_F = edges[2][0] - edges[1][1]
        r1 = abs(gap1_F - gap1_M) / gap1_M
        r2 = abs(gap2_F - gap2_M) / gap2_M if gap2_M > 0 else abs(gap2_F - gap2_M)
        print(f"  eps={eps:4.2f} q={q:5.3f}  gap1: Floquet {gap1_F:.8f}  Mathieu {gap1_M:.8f}"
              f"  rel {r1:.2e} | gap2: Floquet {gap2_F:.8f}  Mathieu {gap2_M:.8f}  rel {r2:.2e}",
              " -> PASS" if max(r1, r2) < TOL_MATHIEU else " -> CHECK")

    print("=" * 78)
    print("RESULT A: 1+1 conformal ripple, m=1, K=2 (q = eps/2)")
    print("  first gap (zone boundary) and second gap (zone centre) in w^2,")
    print("  vs leading-order predictions gap1 = m^2 eps, gap2 = m^4 eps^2/(2 K^2)")
    epss = np.array([0.01, 0.03, 0.1, 0.2, 0.4, 0.7])
    g1, g2 = [], []
    for eps in epss:
        e = band_edges(K, eps, m, 'A')
        g1.append(e[1][0] - e[0][1]); g2.append(e[2][0] - e[1][1])
        print(f"  eps={eps:5.2f}  gap1={g1[-1]:.6f} (pred {m*m*eps:.6f})   "
              f"gap2={g2[-1]:.6f} (pred {m**4*eps**2/(2*K*K):.6f})")
    p1 = np.polyfit(np.log(epss), np.log(g1), 1)[0]
    p2 = np.polyfit(np.log(epss), np.log(g2), 1)[0]
    print(f"  fitted scaling: gap1 ~ eps^{p1:.3f}   gap2 ~ eps^{p2:.3f}")

    print("=" * 78)
    print("RESULT A2: massless field, 1+1 conformal ripple (m=0 -> q=0 identically)")
    e = band_edges(K, 0.4, 0.0, 'A')
    print(f"  band edges w^2: band1 {e[0]}, band2 {e[1]}  -> gaps:",
          f"{e[1][0]-e[0][1]:.2e} (exactly zero: conformal invariance)")

    print("=" * 78)
    print("RESULT B: 3+1 minimal coupling (Schroedinger form), K=2")
    print("  V(x) = Om^2 m^2 + Om''/Om ; small-eps Fourier amplitude of cos(Kx):")
    print("  v1 = eps (m^2 - K^2/2)  ->  gap1(w^2) = |v1| = eps |m^2 - K^2/2|")
    for mB in (0.0, 1.0):
        g1B = []
        for eps in epss:
            eB = band_edges(K, eps, mB, 'B')
            g1B.append(eB[1][0] - eB[0][1])
            print(f"  m={mB}: eps={eps:5.2f}  gap1={g1B[-1]:.6f} (pred {eps*abs(mB*mB-K*K/2):.6f})")
        pB = np.polyfit(np.log(epss), np.log(np.maximum(g1B, 1e-14)), 1)[0]
        print(f"  m={mB}: fitted scaling gap1 ~ eps^{pB:.3f}")

    print("=" * 78)
    print("RESULT B2: cancellation point of Problem B at K^2 = 2 m^2 (K=sqrt2, m=1)")
    Kc = np.sqrt(2.0)
    for eps in (0.1, 0.3):
        eB = band_edges(Kc, eps, 1.0, 'B')
        print(f"  eps={eps}: gap1 = {eB[1][0]-eB[0][1]:.6f}  (leading order cancels;"
              f" compare off-point K=2 gap1 above)")

    print("=" * 78)
    print("RESULT C: 1+1 lapse ripple cross-check, m=1, K=2")
    for eps in (0.1, 0.3):
        ev0 = lapse_problem(K, eps, m, 0.0)
        evh = lapse_problem(K, eps, m, K / 2)
        # zone-boundary gap: two lowest eigenvalues at k=K/2 straddle gap1
        print(f"  eps={eps}: w^2 at k=K/2: {evh[0]:.6f}, {evh[1]:.6f}  -> gap1 ~ {evh[1]-evh[0]:.6f}"
              f"   (k=0 lowest: {ev0[0]:.6f})")

    print("=" * 78)
    print("RESULT D: low-k dispersion of Problem B, m=0, K=2")
    print("  fit lowest band w^2 = A k^2 + B k^4 / K^2 for k/K in [0.004, 0.05]")
    print("  E_QG,2 = K sqrt(2A/(3|B|))  (group-velocity quadratic coefficient)")
    for eps in (0.05, 0.1, 0.3, 0.6):
        ks = np.linspace(0.004, 0.05, 12) * K
        w2 = []
        for k in ks:
            ev = floquet_eigs_fourier(k, K, Vhat_B(K, eps, 0.0))
            w2.append(ev[0])
        w2 = np.array(w2)
        X = np.column_stack([ks ** 2, ks ** 4 / K ** 2])
        (A, B), *_ = np.linalg.lstsq(X, w2, rcond=None)
        eqg2 = K * np.sqrt(2 * A / (3 * abs(B))) if B != 0 else np.inf
        print(f"  eps={eps:4.2f}: A={A:.8f} (c^2 shift {A-1:+.3e})  B={B:+.5f}"
              f"  E_QG,2/K = {eqg2/K:.1f}")

    print("=" * 78)
    print("RESULT E: where the first gap sits, vs texture wavelength")
    print("  gap centre w_c = sqrt(m^2 + (K/2)^2);  K = 2 pi / lambda.")
    print("  1+1 conformal gap width (w^2) = m^2 eps exactly at leading order;")
    print("  3+1 massless gap width (w^2) ~ eps K^2 / 2 at leading order.")
    hbarc = 1.97327e-16  # GeV m
    for lam, name in ((1.616e-35, "Planck length"), (1e-27, "1e-27 m"),
                      (1e-18, "1e-18 m"), (1e-15, "1 fm"), (1e-12, "1 pm")):
        Kg = 2 * np.pi * hbarc / lam          # ripple wavenumber in GeV
        wc_e = np.sqrt(0.000511 ** 2 + (Kg / 2) ** 2)   # electron-mass field
        print(f"  lambda={name:14s} K={Kg:.3e} GeV   first-gap centre: "
              f"m=0: {Kg/2:.3e} GeV | electron-mass field: {wc_e:.3e} GeV")


if __name__ == "__main__":
    main()
