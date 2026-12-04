#!/usr/bin/env python3
"""
Fix 1, supplementary check: evaluate the second-order perturbation-theory
formulae for A and B directly from the numerically exact Fourier
coefficients of V (m=0, K=2), and compare with the Floquet fits.

    A_PT = 1 - (4/K^4) sum_{n!=0} |V_n|^2 / n^4
    B_PT = -(16/K^4) sum_{n!=0} |V_n|^2 / n^6
(errors O(eps^4) in both: V_1 has no eps^2 component, so |V_1|^2 has no
eps^3 cross term; third-order terms at eps^3 cancel by the eps -> -eps
half-period-shift symmetry.)
Also: three-term Floquet fit (A k^2 + B k^4/K^2 + C k^6/K^4) on a narrower
window, to show the two-term fit's ~1.3% bias in B is a fit artefact.
"""
import numpy as np
import bands

K = 2.0

def fourier_num(K, eps, m, nmax=8, npts=1 << 16):
    x = np.linspace(0, 2 * np.pi / K, npts, endpoint=False)
    f = 1.0 + eps * np.cos(K * x)
    fp = -eps * K * np.sin(K * x)
    fpp = -eps * K * K * np.cos(K * x)
    v = f * m * m + fpp / (2 * f) - fp**2 / (4 * f**2)
    F = np.fft.fft(v) / npts
    return {j: F[j % npts] for j in range(-nmax, nmax + 1)}

print("eps     A_PT        (A_PT-1)/eps^2   B_PT        B_PT/eps^2")
for eps in (0.02, 0.05, 0.10, 0.20):
    fc = fourier_num(K, eps, 0.0)
    s4 = sum(abs(fc[n])**2 / n**4 for n in range(-8, 9) if n != 0)
    s6 = sum(abs(fc[n])**2 / n**6 for n in range(-8, 9) if n != 0)
    A_PT = 1 - (4 / K**4) * s4
    B_PT = -(16 / K**4) * s6
    print(f"{eps:4.2f}  {A_PT:.8f}   {(A_PT-1)/eps**2:+.4f}        {B_PT:+.6f}   {B_PT/eps**2:+.4f}")

print()
print("Three-term Floquet fit, k/K in [0.004, 0.03]:")
for eps in (0.05, 0.10):
    ks = np.linspace(0.004, 0.03, 16) * K
    Vh = bands.Vhat_B(K, eps, 0.0)
    w2 = np.array([bands.floquet_eigs_fourier(k, K, Vh)[0] for k in ks])
    X = np.column_stack([ks**2, ks**4 / K**2, ks**6 / K**4])
    (A, B, C), *_ = np.linalg.lstsq(X, w2, rcond=None)
    print(f"  eps={eps:4.2f}: A={A:.8f} (A-1)/eps^2={(A-1)/eps**2:+.4f}   "
          f"B={B:+.6f} B/eps^2={B/eps**2:+.4f}   C={C:+.4f}")
