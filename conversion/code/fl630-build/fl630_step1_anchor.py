"""
FL-630 STEP 1 - gates, twin check, anchor landscape, G_E determination.
Nov 25, 2026. Checkpointed (atomic JSON rewrite after every solve).
PROGRESS lines throughout (standing heartbeat rule).
"""
import json, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fl630_solver import (solve_modeA, solve_modeB, deficit_read, flat_reads,
                          F0_ANCHOR, W_ANCHOR, RMAX)

BASE = '/home/hatch/workspace/research/sttaz-v2'
OUT = f'{BASE}/fl630-build'
STATE = f'{OUT}/step1_state.json'
E_ANCHOR_JUDGED = 336.7395  # FL-294 family, G=0 profile, gate-verified below


def log(msg):
    print(f'PROGRESS [{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def save(state):
    tmp = STATE + '.tmp'
    json.dump(state, open(tmp, 'w'), indent=1)
    os.replace(tmp, STATE)


state = json.load(open(STATE)) if os.path.exists(STATE) else {}
log('step1 start; state keys: %s' % list(state.keys()))

# ------------------------------------------------------------------ GATE 1
if 'gate1' not in state:
    z = np.load(f'{BASE}/fl294-build/profiles/step9_G0.0000000.npz')
    g = deficit_read(z['r'], z['f'], z['fp'], 0.85)
    ok = abs(g['A'] - 0.059186) / 0.059186 < 0.035 and abs(g['E_read'] - E_ANCHOR_JUDGED) < 0.5
    state['gate1'] = dict(A=g['A'], gamma=g['gamma'], E=g['E_read'],
                          D_inf=g['D_inf'], D_max=g['D_max'], PASS=bool(ok))
    save(state)
    log(f"GATE1 archived-profile read: A={g['A']:.6f} E={g['E_read']:.4f} "
        f"D_inf={g['D_inf']:.3f} -> {'PASS' if ok else 'FAIL'}")
assert state['gate1']['PASS']

# ------------------------------------------------------------------ GATE 2
# mode A flat limit + F4-1 reproduction point
if 'gate2' not in state:
    s_flat = solve_modeA(1e-6, F0_ANCHOR)
    s_f41 = solve_modeA(5e-4, F0_ANCHOR, guess=s_flat['guess'] and
                        (s_flat['guess'][0], s_flat['guess'][1], s_flat['guess'][2]))
    rd = flat_reads(s_flat['r'], s_flat['f'], s_flat['fp'], s_flat['w_phys'])
    ok = (abs(s_flat['w_phys'] - 0.85) < 2e-3 and abs(rd['E'] - E_ANCHOR_JUDGED) / E_ANCHOR_JUDGED < 0.01
          and abs(s_f41['w_phys'] - 0.845973) < 2e-3
          and abs(s_f41['M_ADM'] - 0.115781) / 0.115781 < 0.01)
    state['gate2'] = dict(
        flat_w=s_flat['w_phys'], flat_E=rd['E'],
        f41_w=s_f41['w_phys'], f41_M=s_f41['M_ADM'],
        f41_M_target=0.115781, f41_w_target=0.845973, PASS=bool(ok))
    save(state)
    log(f"GATE2 solver: flat w={s_flat['w_phys']:.6f} E={rd['E']:.3f}; "
        f"F4-1 point w={s_f41['w_phys']:.6f} (tgt 0.845973) M={s_f41['M_ADM']:.6f} "
        f"(tgt 0.115781) -> {'PASS' if ok else 'FAIL'}")
assert state['gate2']['PASS']

# ------------------------------------------------------------------ TWIN
# Path B: IVP shooting, secant on omega at fixed f0, G=5e-4.
if 'twin' not in state:
    Gv = 5e-4

    def shoot(w):
        def rhs(r, y):
            f, fp, m, nu = y
            rr = max(r, 1e-4)
            den = 1.0 - 2.0 * m / rr
            e2nu = np.exp(-2.0 * nu)
            s = f * f
            V = s - s * s + 0.5 * s**3
            Vp = 1.0 - 2.0 * s + 1.5 * s * s
            rho = w * w * e2nu * f * f + den * fp * fp + V
            pr = w * w * e2nu * f * f + den * fp * fp - V
            mp = 4.0 * np.pi * Gv * rr * rr * rho
            nup = (m / rr**2 + 4.0 * np.pi * Gv * rr * pr) / den
            lamp = (mp / rr - m / rr**2) / den
            fpp = -(2.0 / rr + nup - lamp) * fp - (w * w * e2nu - Vp) * f / den
            return [fp, fpp, mp, nup]
        sol = solve_ivp(rhs, (1e-4, RMAX), [F0_ANCHOR, 0.0, 0.0, 0.0],
                        rtol=1e-9, atol=1e-11, dense_output=False,
                        max_step=0.25)
        return sol

    def f_at_rmax(w):
        sol = shoot(w)
        return sol.y[0, -1], sol

    flo, _ = f_at_rmax(0.80)
    fhi, _ = f_at_rmax(0.90)
    log(f'TWIN shooting bracket: f(RMAX; w=0.80)={flo:+.3e} f(RMAX; w=0.90)={fhi:+.3e}')
    w_root = brentq(lambda w: f_at_rmax(w)[0], 0.80, 0.90, xtol=1e-10)
    _, solB = f_at_rmax(w_root)
    nu_inf = float(solB.y[3, -1])
    w_phys_B = float(w_root * np.exp(-nu_inf))
    M_B = float(solB.y[2, -1])
    ok = (abs(w_phys_B - state['gate2']['f41_w']) < 2e-3
          and abs(M_B - state['gate2']['f41_M']) / state['gate2']['f41_M'] < 0.01)
    state['twin'] = dict(w_phys_B=w_phys_B, M_ADM_B=M_B,
                         w_phys_A=state['gate2']['f41_w'],
                         M_ADM_A=state['gate2']['f41_M'], PASS=bool(ok))
    save(state)
    log(f"TWIN path B (shooting): w={w_phys_B:.6f} M={M_B:.6f} vs path A "
        f"w={state['gate2']['f41_w']:.6f} M={state['gate2']['f41_M']:.6f} "
        f"-> {'PASS' if ok else 'FAIL'}")
assert state['twin']['PASS']
log('GATE PASS - all step-1 gates green (archived read, solver flat limit, '
    'F4-1 reproduction, twin path A/B agreement)')

# ------------------------------------------------------- LANDSCAPE mode A
# Anchor branch as FL-525/Fork 4 parametrise it: f(0)=1.0633, omega eig.
scanA = state.setdefault('scanA', {})
Gs = [1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 5.6e-3, 7e-3, 0.01,
      0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0]
guess = None
for Gv in Gs:
    k = str(Gv)
    if k in scanA and scanA[k].get('done'):
        if scanA[k].get('ok'):
            guess = None  # mesh guess not persisted; continuation rebuilt below
        continue
    s = solve_modeA(Gv, F0_ANCHOR, guess=guess)
    if s is None:
        scanA[k] = dict(G=Gv, done=True, ok=False)
        save(state)
        log(f'scanA G={Gv}: SOLVER FAILURE (recorded)')
        guess = None
        continue
    guess = s['guess']
    rd = flat_reads(s['r'], s['f'], s['fp'], s['w_phys'])
    scanA[k] = dict(G=Gv, done=True, ok=True, w_phys=s['w_phys'],
                    M_ADM=s['M_ADM'], E_ADM=s['M_ADM'] / Gv,
                    E_judged_onsol=rd['E'], max2mr=s['max2mr'],
                    resid=s['resid'])
    save(state)
    log(f"scanA G={Gv}: w={s['w_phys']:.4f} M_ADM={s['M_ADM']:.4f} "
        f"E_ADM={s['M_ADM']/Gv:.2f} max2m/r={s['max2mr']:.3f}")
    np.savez_compressed(f'{OUT}/scanA_G{Gv}.npz', r=s['r'], f=s['f'],
                        fp=s['fp'], m=s['m'], nu=s['nu'], w=s['w_phys'])

# ------------------------------------------------------- LANDSCAPE mode B
# Fixed physical tone w=0.85, f(0) eigenvalue; continuation from mode A pkgs.
scanB = state.setdefault('scanB', {})
for Gv in [5e-4, 1e-3, 2e-3, 5e-3, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]:
    k = str(Gv)
    if k in scanB and scanB[k].get('done'):
        continue
    # seed: nearest mode A archive at same G if present, else smallest above
    seed = None
    for cand in [Gv, 5e-4, 1e-3, 2e-3, 5e-3, 0.01, 0.02, 0.05, 0.1]:
        p = f'{OUT}/scanA_G{cand}.npz'
        if os.path.exists(p):
            z = np.load(p)
            xs = np.linspace(1e-4, RMAX, 500)
            yg = np.vstack([np.interp(xs, z['r'], z['f']),
                            np.interp(xs, z['r'], z['fp']),
                            np.interp(xs, z['r'], z['m']),
                            np.interp(xs, z['r'], z['nu'])])
            seed = dict(guess=(xs, yg, [0.85]), f0=float(z['f'][0]))
            break
    s = solve_modeB(Gv, W_ANCHOR, pkg=seed) if seed else None
    if s is None:
        scanB[k] = dict(G=Gv, done=True, ok=False)
        save(state)
        log(f'scanB G={Gv}: SOLVER FAILURE (recorded)')
        continue
    rd = flat_reads(s['r'], s['f'], s['fp'], s['w_phys'])
    scanB[k] = dict(G=Gv, done=True, ok=True, w_phys=s['w_phys'], f0=s['f0'],
                    M_ADM=s['M_ADM'], E_ADM=s['M_ADM'] / Gv,
                    E_judged_onsol=rd['E'], max2mr=s['max2mr'],
                    resid=s['resid'])
    save(state)
    log(f"scanB G={Gv}: f0={s['f0']:.4f} w={s['w_phys']:.6f} "
        f"M_ADM={s['M_ADM']:.4f} E_ADM={s['M_ADM']/Gv:.2f} "
        f"max2m/r={s['max2mr']:.3f}")
    np.savez_compressed(f'{OUT}/scanB_G{Gv}.npz', r=s['r'], f=s['f'],
                        fp=s['fp'], m=s['m'], nu=s['nu'], w=s['w_phys'])

log('step1 landscape complete')
print(json.dumps({k: state[k] for k in ('gate1', 'gate2', 'twin')}, indent=1))
