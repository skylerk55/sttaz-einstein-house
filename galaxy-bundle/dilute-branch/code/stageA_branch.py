#!/usr/bin/env python3
"""FL-668-S Stage A: dilute-branch construction.
Design: DESIGN-fl668s-dilute-branch-anchor-scan-2026-11-30.md (frozen).
Continuation of the gated FL-675 solver (imported, unmodified) at
alpha=0, rho0=0 from the judged FL-631 anchors, descending f0.
Guards frozen in the design SS4. Outputs: stageA.json, branch_profiles.npz
Heartbeat PROGRESS per rung; JSON rewritten after every rung."""
import sys, json, time
import numpy as np
sys.path.insert(0, "/home/hatch/workspace/research/sttaz-v2/fl675-build")
import coupled_solver as cs

D = "/home/hatch/workspace/research/sttaz-v2/fl668s-build/"
R0 = 1e-4
G = {"B": 0.0056214, "A": 0.0090293}
F0_GRID = [1.0633, 1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2,
           0.18, 0.16, 0.14, 0.12, 0.10, 0.09, 0.08, 0.07, 0.06, 0.05,
           0.04, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 5e-4, 2e-4,
           1e-4, 5e-5, 2e-5, 1e-5]
MPL2 = 1.2209e28 ** 2                      # eV^2
EV_PER_MSUN = 1.1157e66
EV_PER_PC = 3.0857e16 / 1.97327e-7         # 1 pc in eV^-1

def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)

def r99(r, m):
    return float(r[np.argmax(m >= 0.99 * m[-1])]), float(m[-1])

def guards(pkg, f0):
    if pkg is None: return False
    r, f, m = pkg["r"], pkg["f"], pkg["m"]
    i85 = int(0.85 * len(r))
    R99, M = r99(r, m)
    return (0.5 < pkg["w_phys"] < 1.0 and R99 < 0.5 * r[-1]
            and (m[-1] - m[i85] < 0.001 * m[-1])
            and abs(f[i85]) < 1e-3 * f0 and pkg["resid"] <= 1e-7)

def rescaled_guess(prev, f0_new, w_new):
    r, f, m = prev["r"], prev["f"], prev["m"]
    R99_est = prev["R99"] * (prev["f0"] / f0_new) ** 0.5
    rmax = float(min(max(6.0 * R99_est, 80.0), 40000.0))
    xg = np.linspace(R0, rmax, 1200)
    st = prev["R99"] / R99_est
    f_new = np.interp(xg * st, r, f) * (f0_new / prev["f0"])
    yg = np.vstack((f_new, np.gradient(f_new, xg),
                    np.interp(xg * st, r, m) * (f0_new / prev["f0"]),
                    np.zeros_like(xg)))
    return (xg, yg, [w_new]), rmax

def run_variant(name, Gv, store):
    rows, profiles = [], {}
    prev = None; w_prev = None; guess = None
    for f0 in F0_GRID:
        pkg = None
        # try 1: plain continuation
        try:
            pkg = cs.solve_modeA(Gv, f0, guess=guess)
        except Exception as e:
            log(f"PROGRESS {name} f0={f0}: cont EXC {type(e).__name__}")
            pkg = None
        if not guards(pkg, f0):
            pkg = None
            # try 2: rescaled guess from previous accepted rung
            if prev is not None:
                g2, rmax = rescaled_guess(prev, f0, min(w_prev + 0.002, 0.99995))
                try:
                    pkg = cs.solve_modeA(Gv, f0, guess=g2, rmax=rmax)
                except Exception as e:
                    log(f"PROGRESS {name} f0={f0}: resc EXC {type(e).__name__}")
                    pkg = None
                if not guards(pkg, f0):
                    pkg = None
        if pkg is None:
            log(f"PROGRESS {name} f0={f0}: GUARDED-OUT")
            rows.append(dict(f0=f0, converged=False))
            store["variants"][name] = rows
            with open(D + "stageA.json", "w") as fh: json.dump(store, fh, indent=2)
            continue
        R99, M = r99(pkg["r"], pkg["m"])
        row = dict(f0=f0, w_phys=pkg["w_phys"], M_ADM=M, R99=R99,
                   max2mr=pkg["max2mr"], Q=pkg["Q"], MR=M * R99,
                   resid=pkg["resid"], converged=True)
        rows.append(row)
        profiles[f"{name}_{f0}"] = np.vstack([pkg["r"], pkg["f"], pkg["m"]])
        prev = dict(r=pkg["r"], f=pkg["f"], m=pkg["m"], f0=f0, R99=R99, M=M)
        w_prev = pkg["w_phys"]; guess = pkg["guess"]
        log(f"PROGRESS {name} f0={f0}: w={row['w_phys']:.6f} M={M:.6f} "
            f"R99={R99:.1f} max2mr={row['max2mr']:.3e} MR={row['MR']:.4f} "
            f"resid={row['resid']:.1e}")
        store["variants"][name] = rows
        with open(D + "stageA.json", "w") as fh: json.dump(store, fh, indent=2)
        np.savez(D + "branch_profiles.npz", **profiles)
    return rows

def main():
    store = {"variants": {}}
    tables = {}
    for name in ["B", "A"]:
        log(f"PROGRESS stageA start variant {name}")
        tables[name] = run_variant(name, G[name], store)
        log(f"PROGRESS stageA done variant {name}")
    # ---- Stage-A reads ----
    B = {r["f0"]: r for r in tables["B"] if r["converged"]}
    A = {r["f0"]: r for r in tables["A"] if r["converged"]}
    deep_B = min(B); deep_A = min(A)
    # variant agreement at matched f0 <= 1e-3
    agree = []
    for f0 in sorted(set(B) & set(A)):
        if f0 <= 1e-3:
            agree.append(abs(B[f0]["MR"] - A[f0]["MR"]) /
                         (0.5 * (B[f0]["MR"] + A[f0]["MR"])))
    # C0 from deepest B rung; band from last-decade drift, geometric decay
    f_deep = deep_B
    mr_deep = B[f_deep]["MR"]
    decade = [f for f in sorted(B) if f_deep <= f <= f_deep * 100]
    mrs = [B[f]["MR"] for f in decade]
    d_last = abs(mrs[-1] - mrs[-2]) if len(mrs) >= 2 else float("nan")
    # drift over the deepest decade vs the decade above it
    lo = [f for f in sorted(B) if f_deep <= f < f_deep * 10]
    hi = [f for f in sorted(B) if f_deep * 10 <= f < f_deep * 100]
    d_lo = abs(B[max(lo)]["MR"] - B[min(lo)]["MR"]) if len(lo) >= 2 else float("nan")
    d_hi = abs(B[max(hi)]["MR"] - B[min(hi)]["MR"]) if len(hi) >= 2 else float("nan")
    ratio = min(d_lo / d_hi, 1.0) if d_hi and d_hi == d_hi else 1.0
    band = d_lo * ratio / (1.0 - ratio) if ratio < 1.0 else d_lo
    C0 = mr_deep + band  # centre of the remaining-drift interval
    C0_lo, C0_hi = mr_deep, mr_deep + 2 * band
    # window (0.5 dex slack inside every bound)
    s = 10 ** 0.5
    Rlo, Rhi = 100 * s, 3000 / s            # pc
    Mlo, Mhi = 1e7 * s, 1e10 / s            # Msun
    Klo = Mlo * Rlo * EV_PER_MSUN * EV_PER_PC   # eV, M*R box range
    Khi = Mhi * Rhi * EV_PER_MSUN * EV_PER_PC
    mu_hi = np.sqrt(C0 * MPL2 / Klo)   # small K -> large mu
    mu_lo = np.sqrt(C0 * MPL2 / Khi)
    store["reads"] = dict(
        deepest_B=deep_B, deepest_A=deep_A,
        MR_at_deepest_B=mr_deep, max2mr_at_deepest_B=B[deep_B]["max2mr"],
        variant_agreement_max_rel=float(max(agree)) if agree else None,
        C0=C0, C0_band_lo=C0_lo, C0_band_hi=C0_hi,
        C0_band_rel_width=float((C0_hi - C0_lo) / C0),
        window_mu_interval_eV=[float(mu_lo), float(mu_hi)],
        window_open=bool(mu_lo < mu_hi))
    with open(D + "stageA.json", "w") as fh: json.dump(store, fh, indent=2)
    log(f"PROGRESS stageA reads: C0={C0:.4f} band=[{C0_lo:.4f},{C0_hi:.4f}] "
        f"agree={store['reads']['variant_agreement_max_rel']} "
        f"window_mu=[{mu_lo:.3e},{mu_hi:.3e}] open={store['reads']['window_open']}")
    log("PROGRESS stageA COMPLETE")

if __name__ == "__main__":
    main()
