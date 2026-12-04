#!/usr/bin/env python3
"""
Fix 1 verification (Nov 26, 2026): numerical checks of the analytic
perturbation-theory derivations for Problem B of bands.py.

Claims under test (derived by hand from V(x) = Om^2 m^2 + Om''/Om,
Om^2 = 1 + eps cos(Kx)):

(1) Fourier expansion of V (theta = Kx):
    V = m^2 + eps (m^2 - K^2/2) cos(theta)
        + eps^2 K^2 [ 1/8 + (3/8) cos(2 theta) ]          (m=0 part)
        + eps^3 K^2 [ -(1/4)(cos(theta) + cos(3 theta)) ] (m=0 part)
        + O(eps^4)
    i.e. V_0 = m^2 + eps^2 K^2/8 + O(eps^4),
         V_{+-1} = eps (m^2 - K^2/2)/2 - eps^3 K^2/8 + O(eps^5),
         V_{+-2} = 3 eps^2 K^2/16 + O(eps^4)   (m=0 part; fm^2 adds nothing
                                                  beyond first order).

(2) Dispersion (m=0): second-order Rayleigh-Schroedinger perturbation
    theory in V about the free Bloch states gives
        A = 1 - (4/K^4) sum_{n!=0} |V_n|^2 / n^4 + O(V^3)
          = 1 - eps^2/2 + O(eps^4)     (odd powers excluded: eps -> -eps
                                        is a half-period shift),
        B = -2 eps^2 + O(eps^4),
    hence E_QG,2 = K sqrt(2A/(3|B|)) -> K/(sqrt(3) eps) as eps -> 0,
    i.e. the fitted constant 0.58 is 1/sqrt(3) = 0.57735 in the limit.

(3) Cancellation point K^2 = 2 m^2: V/m^2 = 1 + eps^2[1/4 + (3/4)cos(2th)]
    + eps^3 [-(cos th + cos 3th)/2] + O(eps^4).  The first harmonic is
    absent through O(eps^2) and V_{+-1} = -eps^3 m^2/4 + O(eps^5), so
        gap1(w^2) = 2|V_1| = (m^2/2) eps^3 + O(eps^5).
"""
import numpy as np
import bands

KAPPA = 2.0

def V_of_x(x, K, eps, m):
    f = 1.0 + eps * np.cos(K * x)
    fp = -eps * K * np.sin(K * x)
    fpp = -eps * K * K * np.cos(K * x)
    Ompp = fpp / (2 * f) - fp**2 / (4 * f**2)
    return f * m * m + Ompp

def fourier_num(K, eps, m, nmax=4, npts=1 << 16):
    x = np.linspace(0, 2 * np.pi / K, npts, endpoint=False)
    v = V_of_x(x, K, eps, m)
    F = np.fft.fft(v) / npts
    return {j: F[j % npts] for j in range(-nmax, nmax + 1)}

print("=" * 78)
print("CHECK 1: Fourier coefficients of V, m=0, K=2, eps=0.1")
fc = fourier_num(KAPPA, 0.1, 0.0)
eps = 0.1
pred = {0: eps**2 * 4 / 8, 1: eps * (-KAPPA**2 / 2) / 2 - eps**3 * KAPPA**2 / 8,
        2: 3 * eps**2 * KAPPA**2 / 16, 3: -eps**3 * KAPPA**2 / 8}
for j in (0, 1, 2, 3):
    print(f"  V_{j}: numeric {fc[j].real:+.8e}   predicted {pred[j]:+.8e}")

print("=" * 78)
print("CHECK 2: dispersion coefficients at small eps (m=0, K=2), Floquet")
print("  (A-1)/eps^2 -> -1/2 ;  B/eps^2 -> -2 ;  eps*E_QG,2/K -> 1/sqrt3")
for eps in (0.02, 0.05, 0.10, 0.20):
    ks = np.linspace(0.004, 0.05, 12) * KAPPA
    Vh = bands.Vhat_B(KAPPA, eps, 0.0)
    w2 = np.array([bands.floquet_eigs_fourier(k, KAPPA, Vh)[0] for k in ks])
    X = np.column_stack([ks**2, ks**4 / KAPPA**2])
    (A, B), *_ = np.linalg.lstsq(X, w2, rcond=None)
    eqg = KAPPA * np.sqrt(2 * A / (3 * abs(B)))
    print(f"  eps={eps:4.2f}: A={A:.8f} (A-1)/eps^2={(A-1)/eps**2:+.4f}   "
          f"B={B:+.6f} B/eps^2={B/eps**2:+.4f}   eps*EQG2/K={eps*eqg/KAPPA:.4f}"
          f"  (1/sqrt3={1/np.sqrt(3):.4f})")

print("=" * 78)
print("CHECK 3: cancellation point K^2=2m^2 (K=sqrt2, m=1): gap / ((m^2/2) eps^3) -> 1")
Kc = np.sqrt(2.0)
for eps in (0.03, 0.05, 0.10, 0.20, 0.30):
    eB = bands.band_edges(Kc, eps, 1.0, 'B')
    gap = eB[1][0] - eB[0][1]
    print(f"  eps={eps:4.2f}: gap={gap:.6e}   (m^2/2)eps^3={0.5*eps**3:.6e}   "
          f"ratio={gap/(0.5*eps**3):.4f}")

print("=" * 78)
print("CHECK 4: Fourier coefficients at the cancellation point (K=sqrt2, m=1, eps=0.1)")
fc = fourier_num(Kc, 0.1, 1.0)
eps = 0.1
print(f"  V_0 numeric {fc[0].real:+.8e}  pred 1 + eps^2/4 = {1 + eps**2/4:+.8e}")
print(f"  V_1 numeric {fc[1].real:+.8e}  pred -eps^3 m^2/4 = {-eps**3/4:+.8e}")
print(f"  V_2 numeric {fc[2].real:+.8e}  pred 3 eps^2 m^2/8 = {3*eps**2/8:+.8e}")
print(f"  V_3 numeric {fc[3].real:+.8e}  pred -eps^3 m^2/4 = {-eps**3/4:+.8e}")
