#!/usr/bin/env python3
"""FL-682 Stage-1 judge — applies the FROZEN verdict grammar of
DESIGN-fl682-gate4-formation-2026-11-30.md §6 to fl682_scan.json.
Competitor medians imported from the judged FL-679 scan (per arm).
Reads only the scan files; recomputes nothing about the fits.
"""
import json, math
import numpy as np

D = "/home/hatch/workspace/research/sttaz-v2/fl682-build/"
SCAN = json.load(open(D + "fl682_scan.json"))
S679 = json.load(open("/home/hatch/workspace/research/sttaz-v2/fl679-build/fl679_scan.json"))
N = SCAN["n_sample"]
P11_WINDOWS = [(6e-13, 2e-11, "stellar-BH"), (1e-19, 1e-16, "SMBH-class")]

def feasible_window(feas):
    """Maximal contiguous mu intervals with frac >= 0.50."""
    ok = [r for r in feas if r["frac"] >= 0.50]
    if not ok:
        return []
    wins, start, prev = [], ok[0]["mu"], ok[0]["mu"]
    mus = [r["mu"] for r in feas]
    idx = {m: i for i, m in enumerate(mus)}
    for r in ok[1:]:
        if idx[r["mu"]] == idx[prev] + 1:
            prev = r["mu"]
        else:
            wins.append((start, prev)); start = prev = r["mu"]
    wins.append((start, prev))
    return wins

def p11_check(wins):
    """Clause (ix): FAILS if the ENTIRE feasible window lies inside an
    excluded band. Returns (pass, detail)."""
    if not wins:
        return False, "no feasible window"
    for lo, hi, name in P11_WINDOWS:
        if all(a >= lo and b <= hi for a, b in wins):
            return False, f"entire feasible window inside {name} band [{lo:.0e},{hi:.0e}]"
    margins = []
    for a, b in wins:
        for lo, hi, name in P11_WINDOWS:
            if b < lo:
                margins.append((math.log10(lo) - math.log10(b), name))
            elif a > hi:
                margins.append((math.log10(a) - math.log10(hi), name))
            else:
                margins.append((0.0, name + " OVERLAP"))
    margins.sort()
    return True, f"nearest band edge margin {margins[0][0]:.2f} dex ({margins[0][1]})"

def judge_block(key):
    b = SCAN["blocks"][key]
    arm = str(b["arm"])
    med_nfw = S679["arms"][arm]["median_nfw"]
    med_burk = S679["arms"][arm]["median_burkert"]
    med = b["median_chi2r"]
    per = b["per"]
    ras = np.array([v["Ra_kpc"] for v in per.values()])
    mas = np.array([v["Ma_Msun"] for v in per.values()])
    frac_win = float(np.mean([(0.3 <= r <= 300) and (1e8 <= m <= 1e14)
                              for r, m in zip(ras, mas)]))
    wins = feasible_window(b["feasibility"])
    ok11, det11 = p11_check(wins)
    clauses = {
        "i_beats_nfw_20pct": (med <= 0.80 * med_nfw, med, 0.80 * med_nfw),
        "ii_within10_burkert": (med / med_burk <= 1.10, med / med_burk, 1.10),
        "iii_frac_le2_ge60": (b["frac_le2"] >= 0.60, b["frac_le2"], 0.60),
        "iv_sanity_window_ge50": (frac_win >= 0.50, frac_win, 0.50),
        "v_feasible_window_nonempty": (len(wins) > 0, wins, ">=1 interval"),
        "ix_p11": (ok11, det11, "window not entirely inside an excluded band"),
    }
    cant_sep = (abs(med - med_nfw) / med_nfw <= 0.05) and (abs(med - med_burk) / med_burk <= 0.05)
    allpass = all(v[0] for v in clauses.values())
    cls = "PASS" if allpass else ("CANT-SEPARATE" if cant_sep else "FAIL")
    out = {"convention": S679["arms"][arm]["convention"],
           "median_his": med, "median_nfw": med_nfw, "median_burkert": med_burk,
           "frac_le2": b["frac_le2"], "frac_sanity_window": frac_win,
           "fails": b["fails"], "fails_frac": b["fails"] / N,
           "feasible_windows_mu_eV": wins, "p11": det11,
           "median_Ra_kpc": float(np.median(ras)),
           "median_Ma_Msun": float(np.median(mas)),
           "clauses": {k: {"pass": bool(v[0]), "value": v[1], "bar": v[2]}
                       for k, v in clauses.items()},
           "cant_separate_within5": bool(cant_sep), "class": cls}
    if b["arm"] == 1:
        # C0-band robustness on the feasibility window (design §6)
        flips = []
        for tag in ("feasibility_c0lo", "feasibility_c0hi"):
            w2 = feasible_window(b[tag])
            if (len(w2) > 0) != (len(wins) > 0):
                flips.append(tag)
        out["c0_band_window_flips"] = flips
    return out

out = {"n_sample": N, "geometries": {}}
for geom in ("sph", "ring", "disk"):
    blocks = {}
    for arm in (1, 2, 3, 4):
        blocks[str(arm)] = judge_block(f"a{arm}_{geom}")
    classes = [blocks[str(a)]["class"] for a in (1, 2, 3, 4)]
    primary = blocks["1"]
    if primary["fails_frac"] > 0.05:
        headline = "WITHHELD (machinery failure)"
    elif primary.get("c0_band_window_flips"):
        headline = "CANT-SEPARATE"
    elif len(set(classes)) == 1:
        headline = classes[0]
    else:
        headline = "CANT-SEPARATE (convention-split)"
    out["geometries"][geom] = {"arms": blocks, "arm_classes": classes,
                               "headline": headline}
    print(f"GEOM {geom}: headline={headline} classes={classes}")
    for a in (1, 2, 3, 4):
        r = blocks[str(a)]
        print(f"  arm{a}: median={r['median_his']:.4f} NFW={r['median_nfw']:.4f} "
              f"Burk={r['median_burkert']:.4f} frac<=2={r['frac_le2']:.3f} "
              f"wins={r['feasible_windows_mu_eV']} class={r['class']}")
json.dump(out, open(D + "judge_results.json", "w"), indent=1)
print("judge_results.json written")
