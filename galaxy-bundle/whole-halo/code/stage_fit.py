#!/usr/bin/env python3
"""FL-679: one dilute lump as the WHOLE halo — shared-mu SPARC fit, 4 arms.
Design: DESIGN-fl679-whole-halo-2026-11-30.md (frozen).
Machinery inherited from FL-668-S stageB_fit.py (parsers, halo functions,
sample cuts, baryon convention) — the envelope term is REMOVED: his model
is the Stage-A dilute profile alone, M_c forced by M_c*Rc = C0*Mpl^2/mu^2.
One global mu grid per arm; per-galaxy mu FORBIDDEN.
Arms: 1 (PRIMARY) Upsilon fitted, sigma full | 2 Upsilon fitted, sigma=eVobs
      3 Upsilon fixed 0.5/0.7, sigma full    | 4 Upsilon fixed, sigma=eVobs
Checkpoint: fl679_scan.json rewritten atomically after every (arm, mu);
resumes by skipping completed rows. Heartbeat PROGRESS lines throughout."""
import json, math, os, re, sys, time
import numpy as np
from scipy.optimize import least_squares

D = "/home/hatch/workspace/research/sttaz-v2/fl679-build/"
SRC = "/home/hatch/workspace/research/sttaz-v2/fl668s-build/"
DATA = "/home/hatch/workspace/research/sttaz-v2/fl-galaxy-rotation-build/data/"
G_KPC = 4.30091727e-6            # kpc (km/s)^2 / Msun
MPL2 = 1.2209e28 ** 2
EV_PER_MSUN = 1.1157e66
EV_PER_PC = 3.0857e16 / 1.97327e-7

def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)

# ---------- data (FL-668-S parsers, verbatim) ----------
def parse_sample():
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

# ---------- halo models (FL-668-S, verbatim) ----------
def m_nfw(r, rho_s, r_s):
    x = r / r_s
    return 4 * np.pi * rho_s * r_s**3 * (np.log1p(x) - x / (1 + x))

def m_burkert(r, rho0, r0):
    x = r / r0
    return 2 * np.pi * rho0 * r0**3 * (0.5 * np.log((1 + x)**2 * (1 + x**2))
                                       - np.arctan(x))

SH = np.load(SRC + "core_shape.npz")
UU, SFULL = SH["uu"], SH["Sfull"]
def m_core(r, M_c, R_c):
    return M_c * np.interp(r / R_c, UU, SFULL, left=0.0, right=1.0)

ARMS = {
    1: dict(ups="fit",   err="full"),
    2: dict(ups="fit",   err="evobs"),
    3: dict(ups="fixed", err="full"),
    4: dict(ups="fixed", err="evobs"),
}

def main():
    C0 = float(json.load(open(SRC + "stageA.json"))["reads"]["C0"])
    sample = parse_sample()
    mm = parse_massmodels()
    base = []
    for name, a in mm.items():
        s = sample.get(name)
        if s is None: continue
        if s["inc"] < 30 or s["Q"] > 2 or len(a) < 6: continue
        R, Vobs, eV = a[:, 1], a[:, 2], a[:, 3]
        Vgas, Vdisk, Vbul = a[:, 4], a[:, 5], a[:, 6]
        cot = 1.0 / np.tan(np.radians(s["inc"]))
        sig_full = np.sqrt(eV**2 + (Vobs * cot * np.radians(s["einc"]))**2)
        base.append(dict(name=name, R=R, Vobs=Vobs, Vgas=Vgas, Vdisk=Vdisk,
                         Vbul=Vbul, sig_full=np.maximum(sig_full, 0.5),
                         sig_evobs=np.maximum(eV, 0.5)))
    log(f"PROGRESS fl679 sample: {len(base)} galaxies after frozen cuts")

    def run_arm(arm_id):
        arm = ARMS[arm_id]
        fit_ups = arm["ups"] == "fit"
        gals = []
        for g0 in base:
            g = dict(g0); g["sig"] = g0["sig_full"] if arm["err"] == "full" else g0["sig_evobs"]
            gals.append(g)

        def vbar2(g, Ud, Ub):
            return (g["Vgas"] * np.abs(g["Vgas"]) + Ud * g["Vdisk"]**2
                    + Ub * g["Vbul"]**2)

        def fit_model(g, kind, mu=None):
            n = len(g["R"]); R = g["R"]
            def unpack(p):
                if fit_ups: return p[0], p[1], p[2:]
                return 0.5, 0.7, p
            def resid(p):
                Ud, Ub, hp = unpack(p)
                if kind == "nfw":
                    mh = m_nfw(R, 10**hp[0], hp[1])
                elif kind == "burkert":
                    mh = m_burkert(R, 10**hp[0], hp[1])
                else:
                    Rc = 10**hp[0]                                # kpc
                    Mc = C0 * MPL2 / mu**2 / (Rc * 1e3 * EV_PER_PC) / EV_PER_MSUN
                    mh = m_core(R, Mc, Rc)
                v2 = vbar2(g, Ud, Ub) + G_KPC * mh / np.maximum(R, 1e-9)
                return (np.sqrt(np.maximum(v2, 0.0)) - g["Vobs"]) / g["sig"]
            if kind in ("nfw", "burkert"):
                hp0 = [7.0, 10.0] if kind == "nfw" else [7.0, 5.0]
                hlo = [4, 0.5] if kind == "nfw" else [4, 0.3]
                hhi = [11, 200] if kind == "nfw" else [10, 100]
                starts = [hp0]
            else:
                hlo, hhi = [-1.0], [2.0]
                starts = [[0.5], [1.5]]          # two starts, better kept
            best = None
            for hp0 in starts:
                p0 = ([0.5, 0.5] + hp0) if fit_ups else list(hp0)
                lo = ([0.3, 0.3] + hlo) if fit_ups else list(hlo)
                hi = ([1.0, 1.0] + hhi) if fit_ups else list(hhi)
                try:
                    sol = least_squares(resid, p0, bounds=(lo, hi), method="trf",
                                        xtol=1e-11, ftol=1e-11)
                except Exception:
                    continue
                ss = float(np.sum(sol.fun**2))
                if best is None or ss < best[0]:
                    best = (ss, sol)
            if best is None: return None
            ss, sol = best
            k = len(sol.x)
            out = dict(chi2r=ss / max(n - k, 1), p=[float(x) for x in sol.x])
            if kind == "his":
                Ud, Ub, hp = unpack(sol.x)
                Rc = 10**hp[0]
                Mc = C0 * MPL2 / mu**2 / (Rc * 1e3 * EV_PER_PC) / EV_PER_MSUN
                out.update(Rc_kpc=float(Rc), Mc_Msun=float(Mc),
                           in_window=bool(3.0 <= Rc <= 100.0 and 1e9 <= Mc <= 1e13))
            return out

        res = {"arm": arm_id, "convention": arm, "nfw": {}, "burkert": {}, "scan": []}
        for g in gals:
            res["nfw"][g["name"]] = fit_model(g, "nfw")
            res["burkert"][g["name"]] = fit_model(g, "burkert")
        med = lambda d: float(np.median([v["chi2r"] for v in d.values() if v]))
        res["median_nfw"] = med(res["nfw"]); res["median_burkert"] = med(res["burkert"])
        log(f"PROGRESS arm{arm_id} competitors: median NFW={res['median_nfw']:.4f} "
            f"Burkert={res['median_burkert']:.4f}")

        def scan_mu(mu):
            per, fails = {}, 0
            for g in gals:
                fh = fit_model(g, "his", mu=mu)
                if fh is None: fails += 1
                else: per[g["name"]] = fh
            chis = np.array([v["chi2r"] for v in per.values()])
            row = dict(mu=float(mu), median_chi2r=float(np.median(chis)),
                       frac_le2=float(np.mean(chis <= 2.0)),
                       frac_in_window=float(np.mean([v["in_window"] for v in per.values()])),
                       fails=fails, per=per)
            log(f"PROGRESS arm{arm_id} mu={mu:.4e}: median_chi2r={row['median_chi2r']:.4f} "
                f"frac<=2={row['frac_le2']:.3f} in_window={row['frac_in_window']:.3f} "
                f"fails={fails}")
            return row

        done = {round(math.log10(r["mu"]), 9) for r in res_existing.get(arm_id, [])}
        rows = list(res_existing.get(arm_id, []))
        mus1 = list(10 ** np.linspace(-25.5, -21.5, 25))
        best = None
        for mu in mus1:
            if round(math.log10(mu), 9) in done:
                row = next(r for r in rows if round(math.log10(r["mu"]), 9) == round(math.log10(mu), 9))
            else:
                row = scan_mu(mu); rows.append(row); save_partial(arm_id, res, rows)
            if best is None or row["median_chi2r"] < best["median_chi2r"]: best = row
        log(f"PROGRESS arm{arm_id} pass1 best mu={best['mu']:.4e} median={best['median_chi2r']:.4f}")
        c = math.log10(best["mu"])
        for dmu in np.arange(-0.12, 0.121, 0.03):
            mu = 10 ** (c + dmu)
            if any(abs(math.log10(r["mu"]) - math.log10(mu)) < 1e-9 for r in rows): continue
            row = scan_mu(mu); rows.append(row); save_partial(arm_id, res, rows)
        rows.sort(key=lambda r: r["mu"])
        res["scan"] = rows
        return res

    # resume support: load any existing partial scan
    global res_existing
    res_existing = {}
    out_path = D + "fl679_scan.json"
    results = {"C0": C0, "n_sample": len(base),
               "galaxies": [g["name"] for g in base], "arms": {}}
    if os.path.exists(out_path):
        old = json.load(open(out_path))
        for aid, ares in old.get("arms", {}).items():
            res_existing[int(aid)] = ares.get("scan", [])
            results["arms"][aid] = ares
        if res_existing:
            log(f"PROGRESS fl679 resume: arms present {sorted(res_existing)}")

    def save_partial(arm_id, res, rows):
        r2 = dict(res); r2["scan"] = sorted(rows, key=lambda r: r["mu"])
        results["arms"][str(arm_id)] = r2
        tmp = out_path + ".tmp"
        json.dump(results, open(tmp, "w"), indent=1); os.replace(tmp, out_path)

    for arm_id in (1, 2, 3, 4):
        if str(arm_id) in results["arms"] and results["arms"][str(arm_id)].get("scan"):
            # arm already fully scanned in a previous incarnation if it has >=25 rows incl refinement
            if len(results["arms"][str(arm_id)]["scan"]) >= 30:
                log(f"PROGRESS arm{arm_id} already complete, skipped")
                continue
        res = run_arm(arm_id)
        results["arms"][str(arm_id)] = res
        tmp = out_path + ".tmp"
        json.dump(results, open(tmp, "w"), indent=1); os.replace(tmp, out_path)
        log(f"PROGRESS arm{arm_id} COMPLETE")
    log("PROGRESS fl679 COMPLETE")

if __name__ == "__main__":
    main()
