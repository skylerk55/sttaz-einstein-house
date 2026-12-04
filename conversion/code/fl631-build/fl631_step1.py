"""
FL-631 STEP 1 - gates (FL-630's own, re-run fail-closed), variant
anchors, Variant A compactness root-find.
Nov 26, 2026. Checkpointed (atomic JSON after every solve).
PROGRESS heartbeat lines throughout. Imports fl630_solver
(validated, unmodified) from the FL-630 build directory.
"""
import json, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

BASE = '/home/hatch/workspace/research/sttaz-v2'
sys.path.insert(0, f'{BASE}/fl630-build')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fl630_solver import (solve_modeA, deficit_read, flat_reads,
                          F0_ANCHOR, RMAX)

OUT = f'{BASE}/fl631-build'
STATE = f'{OUT}/step1_state.json'
E_ANCHOR_JUDGED = 336.7395
G_STAR = 0.0056214
C_TARGET = 0.20


def log(msg):
    print(f'PROGRESS [{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def save(state):
    tmp = STATE + '.tmp'
    json.dump(state, open(tmp, 'w'), indent=1)
    os.replace(tmp, STATE)


def compactness(pkg):
    r, m = pkg['r'], pkg['m']
    M = pkg['M_ADM']
    i99 = int(np.searchsorted(m, 0.99 * M))
    R99 = float(r[min(i99, len(r) - 1)])
    return 2.0 * M / R99, R99


def solve_pair(Gv, tag, guess=None):
    """Base (nmesh 500, tol 1e-8) + fine (nmesh 1000, tol 3e-9,
    fresh guess) mode A pair. (Design P-631 named tol 1e-10 for
    FINE; that tolerance and 1e-9 fail in solve_bvp for this
    system at every mesh/guess tried - 3e-9 is the tightest
    reachable and is used, recorded here and in RESULTS.)"""
    b = solve_modeA(Gv, F0_ANCHOR, guess=guess, nmesh=500, tol=1e-8)
    if b is None:
        return None, None
    f = solve_modeA(Gv, F0_ANCHOR, guess=None, nmesh=1000, tol=3e-9)
    for pkg, cfg in ((b, 'base'), (f, 'fine')):
        if pkg is not None:
            np.savez_compressed(f'{OUT}/{tag}_{cfg}.npz', r=pkg['r'],
                                f=pkg['f'], fp=pkg['fp'], m=pkg['m'],
                                nu=pkg['nu'], w=pkg['w_phys'])
    return b, f


def pair_record(b, f):
    def rec(p):
        if p is None:
            return None
        C, R99 = compactness(p)
        return dict(w_phys=p['w_phys'], M_ADM=p['M_ADM'], C=C, R99=R99,
                    max2mr=p['max2mr'], resid=p['resid'], f0=p['f0'])
    return dict(base=rec(b), fine=rec(f))


state = json.load(open(STATE)) if os.path.exists(STATE) else {}
log('step1 start; state keys: %s' % list(state.keys()))

# ------------------------------------------------------------------ GATE 1
if 'gate1' not in state:
    z = np.load(f'{BASE}/fl294-build/profiles/step9_G0.0000000.npz')
    g = deficit_read(z['r'], z['f'], z['fp'], 0.85)
    ok = abs(g['A'] - 0.059186) / 0.059186 < 0.035 and abs(g['E_read'] - E_ANCHOR_JUDGED) < 0.5
    state['gate1'] = dict(A=g['A'], gamma=g['gamma'], E=g['E_read'], PASS=bool(ok))
    save(state)
    log(f"GATE1 archived-profile read: A={g['A']:.6f} E={g['E_read']:.4f} -> {'PASS' if ok else 'FAIL'}")
assert state['gate1']['PASS']

# ------------------------------------------------------------------ GATE 2
if 'gate2' not in state:
    s_flat = solve_modeA(1e-6, F0_ANCHOR)
    s_f41 = solve_modeA(5e-4, F0_ANCHOR, guess=s_flat['guess'])
    rd = flat_reads(s_flat['r'], s_flat['f'], s_flat['fp'], s_flat['w_phys'])
    ok = (abs(s_flat['w_phys'] - 0.85) < 2e-3 and abs(rd['E'] - E_ANCHOR_JUDGED) / E_ANCHOR_JUDGED < 0.01
          and abs(s_f41['w_phys'] - 0.845973) < 2e-3
          and abs(s_f41['M_ADM'] - 0.115781) / 0.115781 < 0.01)
    state['gate2'] = dict(flat_w=s_flat['w_phys'], flat_E=rd['E'],
                          f41_w=s_f41['w_phys'], f41_M=s_f41['M_ADM'], PASS=bool(ok))
    save(state)
    log(f"GATE2 solver: flat w={s_flat['w_phys']:.6f} E={rd['E']:.3f}; F4-1 w={s_f41['w_phys']:.6f} "
        f"M={s_f41['M_ADM']:.6f} -> {'PASS' if ok else 'FAIL'}")
assert state['gate2']['PASS']

# ------------------------------------------------------------------ TWIN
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
        return solve_ivp(rhs, (1e-4, RMAX), [F0_ANCHOR, 0.0, 0.0, 0.0],
                         rtol=1e-9, atol=1e-11, max_step=0.25)

    def f_at_rmax(w):
        sol = shoot(w)
        return sol.y[0, -1], sol

    w_root = brentq(lambda w: f_at_rmax(w)[0], 0.80, 0.90, xtol=1e-10)
    _, solB = f_at_rmax(w_root)
    w_phys_B = float(w_root * np.exp(-float(solB.y[3, -1])))
    M_B = float(solB.y[2, -1])
    ok = (abs(w_phys_B - state['gate2']['f41_w']) < 2e-3
          and abs(M_B - state['gate2']['f41_M']) / state['gate2']['f41_M'] < 0.01)
    state['twin'] = dict(w_phys_B=w_phys_B, M_ADM_B=M_B, PASS=bool(ok))
    save(state)
    log(f"TWIN path B: w={w_phys_B:.6f} M={M_B:.6f} vs path A w={state['gate2']['f41_w']:.6f} "
        f"M={state['gate2']['f41_M']:.6f} -> {'PASS' if ok else 'FAIL'}")
assert state['twin']['PASS']
log('GATE PASS - all FL-631 step-1 gates green (archived read, solver flat '
    'limit, F4-1 reproduction, twin path A/B agreement)')

# ------------------------------------------------------- VARIANT B ANCHOR
if not state.get('anchorB', {}).get('ok'):
    b, f = solve_pair(G_STAR, 'anchorB')
    state['anchorB'] = dict(G=G_STAR, pair=pair_record(b, f),
                           ok=bool(b is not None and f is not None))
    save(state)
    if b:
        log(f"anchorB G={G_STAR}: base w={b['w_phys']:.4f} M={b['M_ADM']:.4f} "
            f"C={compactness(b)[0]:.4f} max2mr={b['max2mr']:.3f}; fine ok={f is not None}")
    else:
        log('anchorB: SOLVER FAILURE (recorded)')

# ------------------------------------------------------- VARIANT A ROOT-FIND
if not state.get('anchorA', {}).get('ok'):
    cache = {}

    def C_of_G(Gv):
        if Gv not in cache:
            s = solve_modeA(Gv, F0_ANCHOR, guess=cache.get('guess'))
            if s is None:
                cache[Gv] = None
            else:
                cache['guess'] = s['guess']
                cache[Gv] = compactness(s)[0]
            log(f"C(G={Gv:.5f}) = {cache[Gv]}")
        return cache[Gv]

    lo, hi = 0.007, 0.010
    Clo, Chi = C_of_G(lo), C_of_G(hi)
    assert Clo is not None and Chi is not None and Clo < C_TARGET < Chi, (Clo, Chi)
    G_A = brentq(lambda g: C_of_G(g) - C_TARGET, lo, hi, xtol=2e-5)
    b, f = solve_pair(G_A, 'anchorA')
    state['anchorA'] = dict(G=float(G_A), pair=pair_record(b, f),
                            ok=bool(b is not None and f is not None))
    save(state)
    if b:
        log(f"anchorA G_A={G_A:.5f}: base w={b['w_phys']:.4f} M={b['M_ADM']:.4f} "
            f"C={compactness(b)[0]:.4f} max2mr={b['max2mr']:.3f}; fine ok={f is not None}")
    else:
        log('anchorA: SOLVER FAILURE (recorded)')

log('step1 complete')
print(json.dumps({k: state[k] for k in ('gate1', 'gate2', 'twin', 'anchorA', 'anchorB')}, indent=1))
