#!/usr/bin/env python3
"""
Fix 2 (Nov 26, 2026): grid-refinement / convergence study for Problem B
(3+1 minimal coupling) of bands.py.

The production runs use a Floquet (Bloch-Fourier) basis truncated at
NH = 30 harmonics on each side (61 x 61 matrices), with the Fourier
coefficients of V(x) = Om^2 m^2 + Om''/Om obtained from an 8192-point FFT
of the analytic potential on one period.  This study recomputes the
headline Problem B quantities at NH = 6, 10, 14, 20, 30, 45, 60 and
tabulates the change relative to the finest grid, NH = 60.  It also
checks the two auxiliary discretisations: the FFT sampling (npts) used
for V's coefficients, and the k-grid (41 points) used to locate band
edges.
"""
import numpy as np
import bands

_orig_fourier_coeffs = bands.fourier_coeffs

def set_nh(nh, npts=None):
    bands.NH = nh
    bands.NHF = 2 * nh
    bands._VhatB_cache.clear()
    if npts is None:
        bands.fourier_coeffs = _orig_fourier_coeffs
    else:
        bands.fourier_coeffs = lambda func, K, _n=npts: _orig_fourier_coeffs(func, K, npts=_n)
    bands._VhatB_cache.clear()

def band_edges_B(K, eps, m, nk=41):
    ks = np.linspace(0, K / 2, nk)
    Vh = bands.Vhat_B(K, eps, m)
    branches = np.array([bands.floquet_eigs_fourier(k, K, Vh)[:4] for k in ks])
    return [(branches[:, b].min(), branches[:, b].max()) for b in range(3)]

def gap1(K, eps, m, nk=41):
    e = band_edges_B(K, eps, m, nk)
    return e[1][0] - e[0][1]

def dispersion(K, eps):
    ks = np.linspace(0.004, 0.05, 12) * K
    Vh = bands.Vhat_B(K, eps, 0.0)
    w2 = np.array([bands.floquet_eigs_fourier(k, K, Vh)[0] for k in ks])
    X = np.column_stack([ks**2, ks**4 / K**2])
    (A, B), *_ = np.linalg.lstsq(X, w2, rcond=None)
    eqg = K * np.sqrt(2 * A / (3 * abs(B)))
    return A, B, eqg / K

CASES = [
    ("gap1 m=0 K=2 eps=0.10", lambda: gap1(2.0, 0.10, 0.0)),
    ("gap1 m=0 K=2 eps=0.70", lambda: gap1(2.0, 0.70, 0.0)),
    ("gap1 m=1 K=2 eps=0.10", lambda: gap1(2.0, 0.10, 1.0)),
    ("gap1 canc. K=sqrt2 m=1 eps=0.10", lambda: gap1(np.sqrt(2.0), 0.10, 1.0)),
    ("gap1 canc. K=sqrt2 m=1 eps=0.30", lambda: gap1(np.sqrt(2.0), 0.30, 1.0)),
]
NHS = [6, 10, 14, 20, 30, 45, 60]

print("=" * 100)
print("CONVERGENCE IN NH (Floquet basis truncation); reference = NH=60")
results = {}
for name, fn in CASES:
    vals = {}
    for nh in NHS:
        set_nh(nh)
        vals[nh] = fn()
    results[name] = vals
    ref = vals[60]
    row = "  ".join(f"NH{nh}:{vals[nh]:.8g}" for nh in NHS)
    print(f"{name}\n  {row}")
    rel = {nh: abs(vals[nh] - ref) / abs(ref) for nh in NHS}
    print("  rel. dev. vs NH=60: " + "  ".join(f"NH{nh}:{rel[nh]:.1e}" for nh in NHS))

print("=" * 100)
print("DISPERSION (m=0, K=2, eps=0.10) vs NH")
for nh in NHS:
    set_nh(nh)
    A, B, r = dispersion(2.0, 0.10)
    print(f"  NH={nh:2d}: A={A:.10f}  B={B:+.8f}  E_QG,2/K={r:.4f}")

print("=" * 100)
print("AUX 1: FFT sampling npts for V coefficients (NH=30), gap1 m=0 eps=0.70")
for npts in (1024, 2048, 8192, 32768):
    set_nh(30, npts=npts)
    print(f"  npts={npts:6d}: gap1={gap1(2.0, 0.70, 0.0):.10f}")
set_nh(30)

print("=" * 100)
print("AUX 2: k-grid density for band edges (NH=30), gap1 m=0 eps=0.10")
for nk in (11, 21, 41, 161):
    print(f"  nk={nk:4d}: gap1={gap1(2.0, 0.10, 0.0, nk=nk):.10f}")
set_nh(30)
