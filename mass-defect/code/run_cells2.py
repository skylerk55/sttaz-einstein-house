"""
FL-676 Stage C cells — v2 protocols. Nov 29, 2026.
v1 (run_cells.py) hit the eigenvalue-BVP trivial-branch trap
(modeL/modeB slid to f = 0; diagnosed: fl630's own modeB collapses
identically on archive-fabricated guesses). v2 protocols:
  KNOTS: f0-scan with modeA (f0 is a hard boundary condition; the
         trivial branch is excluded by construction), secant
         refinement onto target tones. This is FL-630's f0-scan
         method that actually built the FL-631 ladder.
  AMBIENT: G-continuation. Seed = the home gradient-flow level
         profile at G = 0 (same algorithm as envlevel.py), then
         modeL BVP stepped G: 0 -> G_B with adaptive halving.
         A continuation failure localises the wall in G.
Cells land in cells2/ (v1's cells/ stays as the instrument record).
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, '../fl675-build')
import coupled_solver as cs

G_B = 0.0056214
OUT = 'cells2'
os.makedirs(OUT, exist_ok=True)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def save_json(name, rec):
    tmp = os.path.join(OUT, name + '.json.tmp')
    with open(tmp, 'w') as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, os.path.join(OUT, name + '.json'))


# ------------------------------------------------------------------
# home gradient flow seed (envlevel.py algorithm, inlined)
# ------------------------------------------------------------------
def flow_seed(A0, Rm, skin, dr=0.02):
    rmax = Rm + 8.0
    r = np.arange(0.0, rmax + 0.5 * dr, dr)
    n = len(r)
    w = 1.0 / (1.0 + np.exp(np.clip((r - Rm) / skin, -60, 60)))
    A_r = A0 * w
    sp = float(cs.s_plus(A0))
    f = np.zeros(n)
    f[w > 0.5] = np.sqrt(sp)
    mid = (w <= 0.5) & (w > 0.01)
    f[mid] = np.sqrt(sp) * w[mid]
    dtau = 0.18 * dr * dr
    for step in range(1, 1500001):
        s = f * f
        rhs = 2.0 * f * (cs.Vp_of(s) - A_r)
        lap = np.empty(n)
        fp = (f[2:] - f[:-2]) / (2 * dr)
        fpp = (f[2:] - 2 * f[1:-1] + f[:-2]) / dr**2
        lap[1:-1] = fpp + (2.0 / r[1:-1]) * fp
        lap[0] = 6.0 * (f[1] - f[0]) / dr**2
        lap[-1] = 0.0
        df = dtau * (lap - rhs)
        df[-1] = 0.0
        f = np.maximum(f + df, 0.0)
        if step % 20000 == 0 and float(np.max(np.abs(df))) / dtau < 1e-7:
            break
    return r, f


def ambient_cell(name, A0, rho0, Rm, skin):
    alpha = A0 / rho0
    log(f"PROGRESS {name}: flow seed A0={A0} Rm={Rm}")
    r, f = flow_seed(A0, Rm, skin)
    plateau0 = float(np.median((f[(r >= 0.3) & (r <= max(Rm - 1.0, 0.4))])**2))
    log(f"PROGRESS {name}: G=0 seed plateau={plateau0:.5f} "
        f"s_max={float(np.max(f*f)):.5f} (desk {cs.s_plus(A0):.5f})")
    # build BVP guess from the seed, EXTENDED to the solver domain
    # [R0, RMAX]: tail points carry the exponential decay, m = nu = 0.
    # (v2 first attempt spanned only the flow domain — solve_bvp takes
    # its domain from the guess mesh, so the solves were mis-domained.)
    fp_full = np.gradient(f, r)
    r_ext = np.concatenate((r, np.linspace(r[-1] + 0.5, cs.RMAX, 60)))
    f_ext = np.concatenate((f, f[-1] * np.exp(-(r_ext[len(r):] - r[-1]))))
    fp_ext = np.concatenate((fp_full,
                             -f[-1] * np.exp(-(r_ext[len(r):] - r[-1]))))
    sl = slice(None, None, 10)
    xg = np.maximum(r_ext[sl], cs.R0)
    yg = np.vstack((f_ext[sl], fp_ext[sl], np.zeros_like(xg),
                    np.zeros_like(xg)))
    guess = (xg, yg, [float(f[0])])
    out = None
    gfrac = 0.0
    target_steps = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 1.0]
    failed_at = None
    for tgt in target_steps:
        step_ok = False
        cur_tgt = tgt
        for _attempt in range(4):
            cand = cs.solve_modeL(G_B * cur_tgt, float(f[0]), guess=guess,
                                  rho0=rho0, Rm=Rm, skin=skin, alpha=alpha)
            if cand is not None and cand['f0'] > 0.1:
                out = cand
                guess = out['guess']
                gfrac = cur_tgt
                step_ok = True
                break
            cur_tgt = gfrac + (cur_tgt - gfrac) / 2.0
            if cur_tgt - gfrac < 0.01:
                break
        log(f"PROGRESS {name}: G continuation -> {gfrac:.3f} "
            f"{'ok' if step_ok else 'FAILED'}")
        if not step_ok:
            failed_at = tgt
            break
    rec = dict(name=name, kind='ambient-v2', A0=A0, rho0=rho0, alpha=alpha,
               Rm=Rm, skin=skin, s_plus_desk=float(cs.s_plus(A0)),
               alpha_splus=float(alpha * cs.s_plus(A0)),
               seed_plateau_G0=plateau0, gfrac_reached=gfrac,
               failed_at_gfrac=failed_at)
    if out is not None and gfrac >= 0.999:
        rec.update(converged=True, plateau_s=out['plateau_s'],
                   s_core=out['s_core'], f0=out['f0'], M_ADM=out['M_ADM'],
                   max2mr=out['max2mr'], resid=out['resid'],
                   ledger={k: float(v) for k, v in out['ledger'].items()},
                   ledger_sum=out['ledger_sum'],
                   closure_dev=abs(out['ledger_sum'] - out['M_ADM'])
                   / max(abs(out['M_ADM']), 1e-30))
        np.savez(os.path.join(OUT, name + '.npz'), r=out['r'], f=out['f'],
                 fp=out['fp'], m=out['m'], nu=out['nu'])
        log(f"CELL {name}: DONE plateau={out['plateau_s']:.5f} "
            f"M={out['M_ADM']:.4f} max2mr={out['max2mr']:.3f}")
    else:
        rec.update(converged=False)
        log(f"CELL {name}: NO SOLUTION at full G (reached {gfrac:.3f})")
    save_json(name, rec)
    return rec


# ------------------------------------------------------------------
# knot f0-scan (modeA)
# ------------------------------------------------------------------
def knot_scan(name, rho0, Rm, skin, alpha):
    log(f"PROGRESS {name}: f0-scan rho0={rho0} alpha={alpha} Rm={Rm}")
    pts = []
    guess = None
    for f0 in np.arange(0.70, 2.301, 0.05):
        out = cs.solve_modeA(G_B, float(f0), guess=guess, rho0=rho0,
                             Rm=Rm, skin=skin, alpha=alpha, w_guess=0.8)
        if out is None:
            pts.append(dict(f0=float(f0), converged=False))
            guess = None
            continue
        guess = out['guess']
        pts.append(dict(f0=float(f0), converged=True, w_phys=out['w_phys'],
                        M_ADM=out['M_ADM'], Q=out['Q'],
                        max2mr=out['max2mr'], resid=out['resid']))
    conv = [p for p in pts if p['converged']]
    fold = min((p['w_phys'] for p in conv), default=None)
    rec = dict(name=name, kind='knot-scan', rho0=rho0, alpha=alpha,
               Rm=Rm, skin=skin, A0=alpha * rho0, scan=pts,
               fold_w_scan=fold)
    # secant refinement onto target tones
    rungs = {}
    for wt in (0.75, 0.70, 0.65, 0.60):
        hit = None
        for a, b in zip(conv, conv[1:]):
            if (a['w_phys'] - wt) * (b['w_phys'] - wt) <= 0 \
                    and a['w_phys'] != b['w_phys']:
                hit = (a, b)
                break
        if hit is None:
            rungs[str(wt)] = dict(converged=False,
                                  reason='tone not bracketed by scan')
            continue
        a, b = hit
        best = None
        for _ in range(5):
            fa_, fb_ = a['f0'], b['f0']
            fnew = fa_ + (fb_ - fa_) * (a['w_phys'] - wt) \
                / (a['w_phys'] - b['w_phys'])
            out = cs.solve_modeA(G_B, float(fnew), guess=None, rho0=rho0,
                                 Rm=Rm, skin=skin, alpha=alpha,
                                 w_guess=wt)
            if out is None:
                break
            best = out
            if abs(out['w_phys'] - wt) < 0.004:
                break
            if (out['w_phys'] - wt) * (a['w_phys'] - wt) > 0:
                a = dict(f0=float(fnew), w_phys=out['w_phys'])
            else:
                b = dict(f0=float(fnew), w_phys=out['w_phys'])
        if best is not None:
            rungs[str(wt)] = dict(converged=True, w_phys=best['w_phys'],
                                  f0=best['f0'], M_ADM=best['M_ADM'],
                                  Q=best['Q'], s_core=best['s_core'],
                                  max2mr=best['max2mr'],
                                  nu0=float(best['nu'][0]),
                                  resid=best['resid'],
                                  ledger={k: float(v) for k, v in
                                          best['ledger'].items()},
                                  ledger_sum=best['ledger_sum'])
            np.savez(os.path.join(OUT, f"{name}_w{int(wt*100)}.npz"),
                     r=best['r'], f=best['f'], fp=best['fp'],
                     m=best['m'], nu=best['nu'])
            log(f"CELL {name} w={wt}: DONE f0={best['f0']:.4f} "
                f"M={best['M_ADM']:.4f} Q={best['Q']:.2f} "
                f"s_core={best['s_core']:.4f}")
        else:
            rungs[str(wt)] = dict(converged=False,
                                  reason='secant refinement failed')
    rec['rungs'] = rungs
    log(f"CELL {name}: scan fold_w={fold}")
    save_json(name, rec)
    return rec


def main():
    log("FL-676 STAGE C CELLS V2 START")
    ambient_cell('L1', A0=1.00, rho0=1.333, Rm=3.0, skin=0.5)
    ambient_cell('L1b', A0=1.00, rho0=1.333, Rm=3.5, skin=0.5)
    ambient_cell('L2', A0=2.00, rho0=3.441, Rm=1.8, skin=0.30)
    ambient_cell('L4', A0=1.00, rho0=1.333, Rm=1.5, skin=0.25)
    ambient_cell('L5', A0=4.00, rho0=8.92, Rm=1.2, skin=0.20)
    ambient_cell('L6', A0=8.00, rho0=23.4, Rm=0.8, skin=0.133)
    ambient_cell('C2', A0=1.00, rho0=2.0, Rm=3.0, skin=0.5)
    ambient_cell('L3', A0=0.60, rho0=0.653, Rm=12.0, skin=0.5)
    ambient_cell('C3', A0=1.00, rho0=3.0, Rm=3.0, skin=0.5)
    ambient_cell('C4', A0=1.00, rho0=4.5, Rm=3.0, skin=0.5)
    knot_scan('Kv', rho0=0.0, Rm=8.0, skin=0.5, alpha=0.0)
    knot_scan('K0', rho0=0.25, Rm=8.0, skin=0.5, alpha=0.0)
    knot_scan('K1', rho0=0.25, Rm=8.0, skin=0.5, alpha=1.0)
    log("FL-676 STAGE C CELLS V2 DONE")


if __name__ == '__main__':
    main()
