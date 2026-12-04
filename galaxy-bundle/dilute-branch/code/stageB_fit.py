#!/usr/bin/env python3
"""FL-668-S Stage B: shared-anchor SPARC fit.
Design: DESIGN-fl668s-dilute-branch-anchor-scan-2026-11-30.md SS5 (frozen).
One global mu grid; per-galaxy mu FORBIDDEN. Models: NFW, Burkert,
his dilute core (Stage-A shape, M_c from the branch relation) + NFW env.
Checkpoint: stageB_scan.json rewritten atomically after every mu.
Heartbeat PROGRESS lines throughout."""
import json, math, os, re, sys, time
import numpy as np
from scipy.optimize import least_squares

D = "/home/hatch/workspace/research/sttaz-v2/fl668s-build/"
DATA = "/home/hatch/workspace/research/sttaz-v2/fl-galaxy-rotation-build/data/"
G_KPC = 4.30091727e-6            # kpc (km/s)^2 / Msun
MPL2 = 1.2209e28 ** 2
EV_PER_MSUN = 1.1157e66
EV_PER_PC = 3.0857e16 / 1.97327e-7

def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)

# ---------- data ----------
def parse_sample():
    # token-based: the .mrt's stated byte offsets do not match the file's
    # actual spacing (verified Nov 30, 2026 on DDO154/CamB lines);
    # tokens: [name, T, D, e_D, f_D, Inc, e_Inc, ..., Vflat, e_Vflat, Q, Ref]
    out = {}
    with open(DATA + "SPARC_Lelli2016c.mrt") as f:
        for line in f:
            t = line.split()
            if len(t) < 18: continue
            try:
                inc = float(t[5]); einc = float(t[6]); q = int(t[17])
                int(t[1])
            except ValueError:
                continue
            if t[0] not in out:
                out[t[0]] = dict(inc=inc, einc=einc, Q=q)
    return out

def parse_massmodels():
    rows = {}
    with open(DATA + "MassModels_Lelli2016c.mrt") as f:
        for line in f:
            p = line.split()
            if len(p) == 10 and re.match(r"^[A-Za-z]", p[0]):
                try: vals = [float(x) for x in p[1:]]
                except ValueError: continue
                rows.setdefault(p[0], []).append(vals)
    return {k: np.array(v) for k, v in rows.items()}

# ---------- halo models ----------
def m_nfw(r, rho_s, r_s):
    x = r / r_s
    return 4 * np.pi * rho_s * r_s**3 * (np.log1p(x) - x / (1 + x))

def m_burkert(r, rho0, r0):
    x = r / r0
    return 2 * np.pi * rho0 * r0**3 * (0.5 * np.log((1 + x)**2 * (1 + x**2))
                                       - np.arctan(x))

SH = np.load(D + "core_shape.npz")
UU, SFULL = SH["uu"], SH["Sfull"]
def m_core(r, M_c, R_c):
    return M_c * np.interp(r / R_c, UU, SFULL, left=0.0, right=1.0)

def main():
    C0 = float(json.load(open(D + "stageA.json"))["reads"]["C0"])
    sample = parse_sample()
    mm = parse_massmodels()
    gals = []
    for name, a in mm.items():
        s = sample.get(name)
        if s is None: continue
        if s["inc"] < 30 or s["Q"] > 2 or len(a) < 6: continue
        R, Vobs, eV = a[:, 1], a[:, 2], a[:, 3]
        Vgas, Vdisk, Vbul = a[:, 4], a[:, 5], a[:, 6]
        cot = 1.0 / np.tan(np.radians(s["inc"]))
        sig = np.sqrt(eV**2 + (Vobs * cot * np.radians(s["einc"]))**2)
        gals.append(dict(name=name, R=R, Vobs=Vobs, Vgas=Vgas,
                         Vdisk=Vdisk, Vbul=Vbul, sig=np.maximum(sig, 0.5)))
    log(f"PROGRESS stageB sample: {len(gals)} galaxies after frozen cuts")
    limit = int(os.environ.get("FL668S_LIMIT", "0"))
    if limit: gals = gals[:limit]

    def vbar2(g, Ud, Ub):
        return (g["Vgas"] * np.abs(g["Vgas"]) + Ud * g["Vdisk"]**2
                + Ub * g["Vbul"]**2)

    def fit_model(g, kind, mu=None, seed_env=None):
        n = len(g["R"]); R = g["R"]
        def resid(p):
            Ud, Ub = p[0], p[1]
            if kind == "nfw":
                mh = m_nfw(R, 10**p[2], p[3])
            elif kind == "burkert":
                mh = m_burkert(R, 10**p[2], p[3])
            else:
                Rc = 10**p[4]                                   # kpc
                Mc = C0 * MPL2 / mu**2 / (Rc * 1e3 * EV_PER_PC) / EV_PER_MSUN
                mh = m_core(R, Mc, Rc) + m_nfw(R, 10**p[2], p[3])
            v2 = vbar2(g, Ud, Ub) + G_KPC * mh / np.maximum(R, 1e-9)
            return (np.sqrt(np.maximum(v2, 0.0)) - g["Vobs"]) / g["sig"]
        if kind == "nfw":
            p0 = [0.5, 0.5, 7.0, 10.0]; lo = [0.3, 0.3, 4, 0.5]; hi = [1.0, 1.0, 11, 200]
        elif kind == "burkert":
            p0 = [0.5, 0.5, 7.0, 5.0]; lo = [0.3, 0.3, 4, 0.3]; hi = [1.0, 1.0, 10, 100]
        else:
            e = seed_env if seed_env is not None else (7.0, 10.0)
            p0 = [0.5, 0.5, e[0], e[1], -0.5]
            lo = [0.3, 0.3, 4, 0.5, -1.52]; hi = [1.0, 1.0, 11, 200, 1.48]
        try:
            sol = least_squares(resid, p0, bounds=(lo, hi), method="trf",
                                xtol=1e-11, ftol=1e-11)
        except Exception:
            return None
        k = len(p0)
        chi2r = float(np.sum(sol.fun**2) / max(n - k, 1))
        out = dict(chi2r=chi2r, p=[float(x) for x in sol.x])
        if kind == "his":
            Rc = 10**sol.x[4]
            Mc = C0 * MPL2 / mu**2 / (Rc * 1e3 * EV_PER_PC) / EV_PER_MSUN
            out.update(Rc_kpc=float(Rc), Mc_Msun=float(Mc),
                       in_window=bool(0.1 <= Rc <= 3.0 and 1e7 <= Mc <= 1e10))
        return out

    results = {"C0": C0, "n_sample": len(gals), "galaxies": [g["name"] for g in gals],
               "nfw": {}, "burkert": {}, "scan": []}
    # competitors once per galaxy
    for g in gals:
        fn = fit_model(g, "nfw"); fb = fit_model(g, "burkert")
        results["nfw"][g["name"]] = fn; results["burkert"][g["name"]] = fb
        g["seed_env"] = (fn["p"][2], fn["p"][3]) if fn else None
    med = lambda d: float(np.median([v["chi2r"] for v in d.values() if v]))
    results["median_nfw"] = med(results["nfw"])
    results["median_burkert"] = med(results["burkert"])
    log(f"PROGRESS stageB competitors: median NFW={results['median_nfw']:.4f} "
        f"Burkert={results['median_burkert']:.4f}")

    def scan_mu(mu):
        per, fails = {}, 0
        for g in gals:
            fh = fit_model(g, "his", mu=mu, seed_env=g["seed_env"])
            if fh is None: fails += 1
            else: per[g["name"]] = fh
        chis = np.array([v["chi2r"] for v in per.values()])
        row = dict(mu=float(mu), median_chi2r=float(np.median(chis)),
                   frac_le2=float(np.mean(chis <= 2.0)),
                   frac_in_window=float(np.mean([v["in_window"] for v in per.values()])),
                   fails=fails, per=per)
        log(f"PROGRESS mu={mu:.4e}: median_chi2r={row['median_chi2r']:.4f} "
            f"frac<=2={row['frac_le2']:.3f} in_window={row['frac_in_window']:.3f} "
            f"fails={fails}")
        return row

    mus1 = list(np.logspace(-23, -20, 25))
    best = None
    for mu in mus1:
        row = scan_mu(mu)
        results["scan"].append(row)
        if best is None or row["median_chi2r"] < best["median_chi2r"]: best = row
        tmp = D + "stageB_scan.json.tmp"
        json.dump(results, open(tmp, "w"), indent=1); os.replace(tmp, D + "stageB_scan.json")
    log(f"PROGRESS stageB pass1 best mu={best['mu']:.4e} median={best['median_chi2r']:.4f}")
    # pass 2 refinement
    c = math.log10(best["mu"])
    for dmu in np.arange(-0.12, 0.121, 0.03):
        mu = 10 ** (c + dmu)
        if any(abs(math.log10(r["mu"]) - math.log10(mu)) < 1e-9 for r in results["scan"]): continue
        row = scan_mu(mu)
        results["scan"].append(row)
        tmp = D + "stageB_scan.json.tmp"
        json.dump(results, open(tmp, "w"), indent=1); os.replace(tmp, D + "stageB_scan.json")
    results["scan"].sort(key=lambda r: r["mu"])
    json.dump(results, open(D + "stageB_scan.json", "w"), indent=1)
    log("PROGRESS stageB COMPLETE")

if __name__ == "__main__":
    main()
