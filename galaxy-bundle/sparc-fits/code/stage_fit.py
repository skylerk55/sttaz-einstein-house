#!/usr/bin/env python3
"""FL-682 Stage 1 (Gate 4): can his members BE the stuff of a halo?
Design: DESIGN-fl682-gate4-formation-2026-11-30.md (frozen).
Arrangement fits are mu-independent; mu enters only via the member-
feasibility scan (population / packing / grain clauses). Geometries:
SPH (Burkert-form arrangement), RING (toroidal band, sigma=0.30 Ra),
DISK (exponential, h=0.20 Ra) — angle-averaged enclosed-mass shapes
precomputed at build time and archived in shapes.npz (build gate §5.1).
Baryon/error arms 1-4 inherited verbatim from FL-679. Competitor medians
are NOT refitted here; judge.py imports them from the judged FL-679 scan.
Checkpoint: fl682_scan.json rewritten atomically after every
(arm, geometry); resumes by skipping completed blocks. PROGRESS lines
throughout. FL682_SMOKE=1 -> first 10 galaxies, SPH only (build smoke).
"""
import json, math, os, re, sys, time
import numpy as np
from scipy.optimize import least_squares

D = "/home/hatch/workspace/research/sttaz-v2/fl682-build/"
SRC679 = "/home/hatch/workspace/research/sttaz-v2/fl679-build/"
DATA = "/home/hatch/workspace/research/sttaz-v2/fl-galaxy-rotation-build/data/"
G_KPC = 4.30091727e-6            # kpc (km/s)^2 / Msun
MPL2 = 1.2209e28 ** 2
EV_PER_MSUN = 1.1157e66
EV_PER_PC = 3.0857e16 / 1.97327e-7
M_HAT = 0.003997206663848661     # deepest dilute rung (core_shape.npz)
R_HAT = 2487.7362177910404
C0 = 9.944148399272768
C0_LO, C0_HI = 9.94399578765201, 9.944301010893525
SMOKE = os.environ.get("FL682_SMOKE") == "1"

def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)

# ---------- data (FL-679 parsers, verbatim) ----------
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

def m_burkert(r, rho0, r0):
    x = r / r0
    return 2 * np.pi * rho0 * r0**3 * (0.5 * np.log((1 + x)**2 * (1 + x**2))
                                       - np.arctan(x))

# ---------- arrangement shapes (build gate: monotone, normalised) ----------
def angle_averaged_shape(kind, u_max, n_s=900, n_th=240):
    """Returns (u_grid, S(u) enclosed fraction, rho_peak_coeff) for the
    dimensionless arrangement (Ra = 1, total mass = 1): rho(r) =
    rho_bar(u) / Ra^3 per unit total mass; rho_peak_coeff = max rho_bar."""
    s = np.linspace(0.0, u_max, n_s)
    th = np.linspace(0.0, np.pi, n_th)
    S_, T_ = np.meshgrid(s, th, indexing="ij")
    Rc = S_ * np.sin(T_); Z = S_ * np.cos(T_)
    if kind == "ring":
        rho = np.exp(-(((Rc - 1.0) ** 2 + Z ** 2) / (2 * 0.30 ** 2)))
    elif kind == "disk":
        rho = np.exp(-Rc) * np.exp(-np.abs(Z) / 0.20)
    else:
        raise ValueError(kind)
    rho_bar = 0.5 * np.trapz(rho * np.sin(T_), th, axis=1)
    integrand = 4 * np.pi * rho_bar * s ** 2
    M = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1])
                                         * np.diff(s))])
    total = M[-1]
    S = M / total
    rho_bar_n = rho_bar / total
    assert np.all(np.diff(S) >= -1e-12), f"{kind} shape not monotone"
    assert abs(S[-1] - 1.0) < 1e-9
    log(f"PROGRESS shape {kind}: umax={u_max} total(dimensionless)={total:.4f} "
        f"rho_peak_coeff={rho_bar_n.max():.4f} monotone OK")
    return s, S, float(rho_bar_n.max())

SHAPES = {}
def build_shapes():
    if os.path.exists(D + "shapes.npz"):
        z = np.load(D + "shapes.npz")
        for kind in ("ring", "disk"):
            SHAPES[kind] = (z[kind + "_u"], z[kind + "_S"],
                            float(z[kind + "_peak"]))
        log("PROGRESS shapes loaded from shapes.npz")
        return
    out = {}
    for kind, um in (("ring", 5.0), ("disk", 8.0)):
        u, S, pk = angle_averaged_shape(kind, um)
        SHAPES[kind] = (u, S, pk)
        out[kind + "_u"], out[kind + "_S"], out[kind + "_peak"] = u, S, pk
    np.savez(D + "shapes.npz", **out)
    log("PROGRESS shapes archived to shapes.npz")

def m_shape(r, M_a, R_a, kind):
    u, S, _ = SHAPES[kind]
    return M_a * np.interp(r / R_a, u, S, left=0.0, right=1.0)

ARMS = {1: dict(ups="fit", err="full"), 2: dict(ups="fit", err="evobs"),
        3: dict(ups="fixed", err="full"), 4: dict(ups="fixed", err="evobs")}
GEOMS = ["sph", "ring", "disk"] if not SMOKE else ["sph"]

def main():
    build_shapes()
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
    if SMOKE:
        base = base[:10]
    log(f"PROGRESS fl682 sample: {len(base)} galaxies after frozen cuts"
        + (" (SMOKE)" if SMOKE else ""))

    out_path = D + ("fl682_smoke.json" if SMOKE else "fl682_scan.json")
    results = {"n_sample": len(base), "galaxies": [g["name"] for g in base],
               "member": {"M_hat": M_HAT, "R_hat": R_HAT, "C0": C0},
               "blocks": {}}
    if os.path.exists(out_path) and not SMOKE:
        results = json.load(open(out_path))
        log(f"PROGRESS fl682 resume: blocks present {sorted(results['blocks'])}")

    def save():
        tmp = out_path + ".tmp"
        json.dump(results, open(tmp, "w"), indent=1); os.replace(tmp, out_path)

    def run_block(arm_id, geom):
        arm = ARMS[arm_id]
        fit_ups = arm["ups"] == "fit"
        per, fails = {}, 0
        for g0 in base:
            g = dict(g0)
            g["sig"] = g0["sig_full"] if arm["err"] == "full" else g0["sig_evobs"]
            n = len(g["R"]); R = g["R"]
            def vbar2(Ud, Ub):
                return (g["Vgas"] * np.abs(g["Vgas"]) + Ud * g["Vdisk"]**2
                        + Ub * g["Vbul"]**2)
            def resid(p):
                if fit_ups: Ud, Ub, hp = p[0], p[1], p[2:]
                else: Ud, Ub, hp = 0.5, 0.7, p
                if geom == "sph":
                    mh = m_burkert(R, 10**hp[0], hp[1])
                else:
                    mh = m_shape(R, 10**hp[0], hp[1], geom)
                v2 = vbar2(Ud, Ub) + G_KPC * mh / np.maximum(R, 1e-9)
                return (np.sqrt(np.maximum(v2, 0.0)) - g["Vobs"]) / g["sig"]
            if geom == "sph":
                starts = [[7.0, 5.0]]; hlo, hhi = [4, 0.3], [10, 100]
            else:
                starts = [[10.5, 8.0], [11.5, 20.0]]; hlo, hhi = [7, 0.3], [14, 300]
            best = None
            for hp0 in starts:
                p0 = ([0.5, 0.5] + hp0) if fit_ups else list(hp0)
                lo = ([0.3, 0.3] + hlo) if fit_ups else list(hlo)
                hi = ([1.0, 1.0] + hhi) if fit_ups else list(hhi)
                try:
                    sol = least_squares(resid, p0, bounds=(lo, hi),
                                        method="trf", xtol=1e-11, ftol=1e-11)
                except Exception:
                    continue
                ss = float(np.sum(sol.fun**2))
                if best is None or ss < best[0]:
                    best = (ss, sol)
            if best is None:
                fails += 1; continue
            ss, sol = best
            hp = sol.x[2:] if fit_ups else sol.x
            if geom == "sph":
                rho0, r0 = 10**hp[0], hp[1]
                Ma = float(m_burkert(np.array([R[-1]]), rho0, r0)[0])
                Ra, rho_peak = float(r0), float(rho0)
            else:
                Ma, Ra = 10**hp[0], float(hp[1])
                rho_peak = float(Ma * SHAPES[geom][2] / Ra**3)
            per[g["name"]] = dict(chi2r=ss / max(n - len(sol.x), 1),
                                  Ma_Msun=float(Ma), Ra_kpc=float(Ra),
                                  rho_peak=float(rho_peak))
        chis = np.array([v["chi2r"] for v in per.values()])
        block = dict(arm=arm_id, geom=geom, per=per, fails=fails,
                     median_chi2r=float(np.median(chis)),
                     frac_le2=float(np.mean(chis <= 2.0)))
        log(f"PROGRESS arm{arm_id} {geom}: median_chi2r={block['median_chi2r']:.4f} "
            f"frac<=2={block['frac_le2']:.3f} fails={fails}")
        return block

    def feasibility(block, m_scale=1.0):
        """mu scan (arithmetic): fraction of galaxies passing population
        (vi), packing (vii), grain (viii) clauses at each mu."""
        mus = 10 ** np.linspace(-25.5, -14.0, 47)
        rows = []
        per = block["per"]
        for mu in mus:
            M_m = M_HAT * m_scale * MPL2 / mu / EV_PER_MSUN          # Msun
            R_m = R_HAT / mu / EV_PER_PC / 1e3                        # kpc
            rho_mbar = M_m / ((4 * np.pi / 3) * R_m ** 3)             # Msun/kpc^3 (rho_peak units)
            ok = 0
            for v in per.values():
                if (v["Ma_Msun"] / M_m >= 1e3
                        and R_m <= 0.1 * v["Ra_kpc"]
                        and v["rho_peak"] <= rho_mbar):
                    ok += 1
            rows.append(dict(mu=float(mu), frac=ok / max(len(per), 1),
                             M_m_Msun=float(M_m), R_m_kpc=float(R_m)))
        return rows

    for arm_id in (1, 2, 3, 4):
        for geom in GEOMS:
            key = f"a{arm_id}_{geom}"
            if key in results["blocks"]:
                log(f"PROGRESS {key} already complete, skipped")
                continue
            block = run_block(arm_id, geom)
            block["feasibility"] = feasibility(block)
            if arm_id == 1:
                block["feasibility_c0lo"] = feasibility(block, C0_LO / C0)
                block["feasibility_c0hi"] = feasibility(block, C0_HI / C0)
            results["blocks"][key] = block
            save()
            log(f"PROGRESS {key} COMPLETE + checkpoint saved")
    log("PROGRESS fl682 COMPLETE")

if __name__ == "__main__":
    main()
