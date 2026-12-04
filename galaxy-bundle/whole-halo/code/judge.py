#!/usr/bin/env python3
"""FL-679 judge — applies the FROZEN verdict grammar of
DESIGN-fl679-whole-halo-2026-11-30.md §5/§6/§7 to fl679_scan.json.
Reads only the scan file; recomputes nothing about the fits themselves.
Outputs judge_results.json and prints the clause tables with margins.
"""
import json, math
import numpy as np

SCAN = json.load(open('fl679_scan.json'))
GAL = SCAN['galaxies']; N = len(GAL)
MU_LO, MU_HI = 9.2e-26, 5.3e-23          # §2 whole-halo mu window
C0 = SCAN['C0']; C0_LO, C0_HI = 9.94400, 9.94430
# P-11 excluded windows (design §7): stellar BH, SMBH class
P11_WINDOWS = [(6e-13, 2e-11, 'stellar-BH'), (1e-19, 1e-16, 'SMBH-class')]

def p11(mu):
    """Returns (passes, margin_dex_to_nearest_window, nearest_name)."""
    lmu = math.log10(mu); best = None
    for lo, hi, name in P11_WINDOWS:
        if lo <= mu <= hi:
            return False, 0.0, name + ' (INSIDE)'
        d = min(abs(lmu - math.log10(lo)), abs(lmu - math.log10(hi)))
        if best is None or d < best[0]:
            best = (d, name)
    return True, best[0], best[1]

def judge_arm(a):
    scan = a['scan']
    med_nfw, med_burk = a['median_nfw'], a['median_burkert']
    best = min(scan, key=lambda e: e['median_chi2r'])
    mu, med = best['mu'], best['median_chi2r']
    per = best['per']
    rcs = np.array([per[g]['Rc_kpc'] for g in GAL])
    mcs = np.array([per[g]['Mc_Msun'] for g in GAL])
    ok11, marg11, name11 = p11(mu)
    clauses = {
        'i_beats_nfw_20pct':   (med <= 0.80 * med_nfw, med, 0.80 * med_nfw),
        'ii_within10_burkert': (med / med_burk <= 1.10, med / med_burk, 1.10),
        'iii_frac_le2_ge60':   (best['frac_le2'] >= 0.60, best['frac_le2'], 0.60),
        'iv_in_window_ge50':   (best['frac_in_window'] >= 0.50, best['frac_in_window'], 0.50),
        'v_mu_in_window':      (MU_LO <= mu <= MU_HI, mu, (MU_LO, MU_HI)),
        'vi_p11':              (ok11, marg11, name11),
    }
    cant_sep = (abs(med - med_nfw) / med_nfw <= 0.05) and (abs(med - med_burk) / med_burk <= 0.05)
    allpass = all(v[0] for v in clauses.values())
    cls = 'PASS' if allpass else ('CANT-SEPARATE' if cant_sep else 'FAIL')
    # C0-band robustness: C0 -> C0*f is exactly mu -> mu*sqrt(f) on the scan
    # curve (Mc ~ C0/mu^2); the argmin entry is unchanged, only its mu moves.
    flips = []
    for f, tag in [(C0_LO / C0, 'C0_lo'), (C0_HI / C0, 'C0_hi')]:
        mu_s = mu * math.sqrt(f)
        ok11s, _, _ = p11(mu_s)
        allpass_s = all(v[0] for k, v in clauses.items() if k not in ('v_mu_in_window', 'vi_p11')) \
            and (MU_LO <= mu_s <= MU_HI) and ok11s
        cls_s = 'PASS' if allpass_s else ('CANT-SEPARATE' if cant_sep else 'FAIL')
        if cls_s != cls:
            flips.append(tag)
    return {
        'convention': a['convention'], 'median_nfw': med_nfw, 'median_burkert': med_burk,
        'best_mu': mu, 'best_median': med, 'frac_le2': best['frac_le2'],
        'frac_in_window': best['frac_in_window'], 'fails_at_best': best['fails'],
        'max_fails_frac': max(e['fails'] for e in scan) / N,
        'median_Rc_kpc': float(np.median(rcs)), 'median_Mc_Msun': float(np.median(mcs)),
        'clauses': {k: {'pass': bool(v[0]), 'value': v[1], 'bar': v[2]} for k, v in clauses.items()},
        'cant_separate_within5': bool(cant_sep), 'class': cls, 'c0_band_flips': flips,
    }

out = {'arms': {}, 'n_sample': N}
for arm_id in ['1', '2', '3', '4']:
    out['arms'][arm_id] = judge_arm(SCAN['arms'][arm_id])

# Per-galaxy best-mu diagnostic, PRIMARY arm (design §6 FAIL diagnostics).
a1 = SCAN['arms']['1']; mus = np.array([e['mu'] for e in a1['scan']])
logmus = np.log10(mus)
best_lmu, edge_lo, edge_hi = [], 0, 0
for g in GAL:
    chis = np.array([e['per'][g]['chi2r'] for e in a1['scan']])
    j = int(np.argmin(chis)); best_lmu.append(logmus[j])
    if j == 0: edge_lo += 1
    if j == len(mus) - 1: edge_hi += 1
best_lmu = np.array(best_lmu)
out['per_galaxy_best_mu_primary'] = {
    'median_log10mu': float(np.median(best_lmu)),
    'iqr_dex': float(np.percentile(best_lmu, 75) - np.percentile(best_lmu, 25)),
    'full_spread_dex': float(best_lmu.max() - best_lmu.min()),
    'frac_at_grid_low_edge': edge_lo / N, 'frac_at_grid_high_edge': edge_hi / N,
}

classes = [out['arms'][k]['class'] for k in ['1', '2', '3', '4']]
primary = out['arms']['1']
if primary['max_fails_frac'] > 0.05:
    headline = 'WITHHELD (machinery failure)'
elif len(set(classes)) == 1:
    headline = classes[0]
else:
    headline = 'CANT-SEPARATE (convention-split)'
out['arm_classes'] = classes
out['headline'] = headline
out['anchor_frozen'] = (headline == 'PASS')
if out['anchor_frozen']:
    out['anchor_mu_eV'] = primary['best_mu']

json.dump(out, open('judge_results.json', 'w'), indent=1)
for k in ['1', '2', '3', '4']:
    r = out['arms'][k]
    print(f"ARM {k} {r['convention']}: best_mu={r['best_mu']:.4e} median={r['best_median']:.4f} "
          f"NFW={r['median_nfw']:.4f} Burk={r['median_burkert']:.4f} class={r['class']} "
          f"medRc={r['median_Rc_kpc']:.1f}kpc medMc={r['median_Mc_Msun']:.3e} flips={r['c0_band_flips']}")
    for ck, cv in r['clauses'].items():
        print(f"   {ck}: pass={cv['pass']} value={cv['value']} bar={cv['bar']}")
print('per-galaxy best-mu (primary):', out['per_galaxy_best_mu_primary'])
print('HEADLINE:', headline, '| anchor frozen:', out['anchor_frozen'])
