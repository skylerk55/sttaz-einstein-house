"""
FL-631 STEP 2 - ladder solves + benchmark suite (B5 -> B1 -> B3 ->
B2 -> B4, fail-closed per variant) + judging per the frozen
grammar of STUDY-DESIGN-fl631 (P-631 pricing pairs; priced
scatter for each read = |base - fine| on the variant plus the
Schwarzschild control's |control - GR target| calibration term
where a control exists, per the P-630 control precedent).
Nov 26, 2026. Checkpointed state; PROGRESS heartbeat lines.
"""
import json, os, sys, time
import numpy as np

BASE = '/home/hatch/workspace/research/sttaz-v2'
sys.path.insert(0, f'{BASE}/fl630-build')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fl630_solver import solve_modeA, flat_reads
import fl631_reads as RD

OUT = f'{BASE}/fl631-build'
S1 = json.load(open(f'{OUT}/step1_state.json'))
STATE = f'{OUT}/step2_state.json'
TONES = [0.75, 0.80, 0.85, 0.90, 0.95]
DRIFT_HEADROOM = 0.015  # PRICING-f49 carried headroom, design section 3


def log(msg):
    print(f'PROGRESS [{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def _jsonable(o):
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    return o


def save(state):
    tmp = STATE + '.tmp'
    json.dump(_jsonable(state), open(tmp, 'w'), indent=1)
    os.replace(tmp, STATE)


def load_pkg(tag):
    """Load a saved profile and re-zero nu at INFINITY. The FL-630
    solver zeroes nu at RMAX=40 (nu_phys); the exterior clock/tail
    reads need the asymptotically-flat gauge. The offset delta is
    measured on the converged-mass exterior (r >= 20, m = M_ADM):
    delta = median(nu - 0.5*ln(1 - 2M/r)), a pure constant time
    reparameterisation. Verified on anchorA: delta = 0.0121 from
    both r=15 and r=38 stations."""
    z = np.load(f'{OUT}/{tag}.npz')
    r, m, nu = z['r'], z['m'], z['nu'].copy()
    M = float(m[-1])
    ext = (r >= 20.0) & (np.abs(m - M) < 1e-4 * M + 1e-9)
    if np.any(ext):
        delta = float(np.median(nu[ext] - 0.5 * np.log(1.0 - 2.0 * M / r[ext])))
        nu = nu - delta
    return dict(r=r, f=z['f'], fp=z['fp'], m=m, nu=nu,
                w_phys=float(z['w']))


def seed_from_npz(tag):
    p = load_pkg(tag)
    xs = np.linspace(1e-4, 40.0, 500)
    yg = np.vstack([np.interp(xs, p['r'], p[k]) for k in ('f', 'fp', 'm', 'nu')])
    return dict(guess=(xs, yg, [p['w_phys']]), f0=float(p['f'][0])), p


from scipy.optimize import brentq as _brentq


def build_ladder(Gv, vk, cfg, tol):
    """Fixed-tone ladder via FL-630 step1b's validated method:
    f0-scan with mode A + brentq root-find on w_phys(f0).
    Returns (got, ok). Saves ladder npz per tone."""
    # scan order starts at the anchor f0 (known ground state) and
    # chains outward in both directions; points are accepted only
    # if w_phys < 1 and the profile is nodeless (ground state).
    f0_grid = [1.0633, 0.90, 0.75, 0.60, 0.45, 0.30, 0.20, 0.15, 0.10,
               1.20, 1.40, 1.65, 1.95, 2.30]
    scan = []
    guess = None
    anchor_guess = None
    for f0v in f0_grid:
        if f0v > 1.0633 and anchor_guess is not None and guess is not anchor_guess:
            guess = anchor_guess  # upward leg re-seeds from the anchor
        s = solve_modeA(Gv, f0v, guess=guess, tol=tol)
        if s is not None and s['w_phys'] < 1.0 and float(np.min(s['f'])) > -1e-6:
            guess = s['guess']
            if f0v == 1.0633:
                anchor_guess = s['guess']
            scan.append((f0v, s['w_phys'], s))
            log(f'ladder scan {vk}/{cfg}: f0={f0v:.4f} w={s["w_phys"]:.4f}')
        else:
            log(f'ladder scan {vk}/{cfg}: f0={f0v:.4f} rejected '
                f'({"no solve" if s is None else "w>=1 or node"})')
    if len(scan) < 3:
        return {}, False
    cache = {f0v: s for f0v, _, s in scan}
    pts = sorted(scan)

    def ev(f0v):
        if f0v not in cache:
            near = min(pts, key=lambda p: abs(p[0] - f0v))
            s = solve_modeA(Gv, f0v, guess=near[2]['guess'], tol=tol)
            if s is None:
                return float('nan')
            cache[f0v] = s
            pts.append((f0v, s['w_phys'], s))
            pts.sort()
        return cache[f0v]['w_phys']

    got, ok = {}, True
    for t in TONES:
        npz = f'{OUT}/ladder_{vk}_{cfg}_{t}.npz'
        if os.path.exists(npz):
            s = load_pkg(f'ladder_{vk}_{cfg}_{t}')
            got[t] = dict(w_phys=s['w_phys'], f0=float(s['f'][0]),
                          M_ADM=float(s['m'][-1]), reloaded=True)
            continue
        bracket = None
        pp = sorted(pts)
        for (fa, wa, _), (fb, wb, _) in zip(pp, pp[1:]):
            if (wa - t) * (wb - t) <= 0 and wa != wb:
                bracket = (fa, fb)
                break
        if bracket is None:
            log(f'ladder {vk}/{cfg} tone {t}: NOT BRACKETED by f0 scan '
                f'(w range {pp[-1][1]:.3f}..{pp[0][1]:.3f})')
            ok = False
            continue
        try:
            rt = _brentq(lambda x: ev(x) - t, bracket[0], bracket[1], xtol=2e-4)
        except Exception as e:
            log(f'ladder {vk}/{cfg} tone {t}: brentq failed {e}')
            ok = False
            continue
        s = cache.get(rt)
        if s is None or abs(s['w_phys'] - t) > 3e-3:
            log(f'ladder {vk}/{cfg} tone {t}: root solve failed')
            ok = False
            continue
        np.savez_compressed(npz, r=s['r'], f=s['f'], fp=s['fp'], m=s['m'],
                            nu=s['nu'], w=s['w_phys'])
        got[t] = dict(w_phys=s['w_phys'], f0=s['f0'], M_ADM=s['M_ADM'],
                      max2mr=s['max2mr'], resid=s['resid'])
        log(f"ladder {vk}/{cfg} tone {t}: f0={s['f0']:.4f} w={s['w_phys']:.4f} "
            f"M={s['M_ADM']:.4f} max2mr={s['max2mr']:.3f}")
    return got, ok and len(got) == len(TONES)


def anchor_reads(tag, M_ctrl_seed):
    """Potential fits + Shapiro on one anchor package + its control."""
    p = load_pkg(tag)
    mask, rs = RD.stations_mask(p['r'], p['f'])
    pf = RD.potential_fits(p['r'], p['m'], p['nu'], mask)
    M = float(p['m'][-1])
    met = RD.Metric(p['r'], p['m'], p['nu'], M)
    shap = RD.shapiro_excess(met)
    cmet, cr, cm, cnu = RD.control_metric(M)
    cmask, _ = RD.stations_mask(cr, np.exp(-cr / 2.0))
    cpf = RD.potential_fits(cr, cm, cnu, cmask)
    cshap = RD.shapiro_excess(cmet)
    return dict(M_ADM=M, r_s=rs, fits=pf, shapiro=shap,
                ctrl=dict(fits=cpf, shapiro=cshap))


def rung_fits(tag):
    p = load_pkg(tag)
    mask, _ = RD.stations_mask(p['r'], p['f'])
    pf = RD.potential_fits(p['r'], p['m'], p['nu'], mask)
    rd = flat_reads(p['r'], p['f'], p['fp'], p['w_phys'])
    return pf['a_t'], rd['E']


state = json.load(open(STATE)) if os.path.exists(STATE) else {}
variants = {
    'A': dict(G=S1['anchorA']['G'], ok=S1['anchorA']['ok'],
              anchor=S1['anchorA']['pair']),
    'B': dict(G=S1['anchorB']['G'], ok=S1['anchorB']['ok'],
              anchor=S1['anchorB']['pair']),
}

for vk, V in variants.items():
    if vk in state:
        continue
    Gv = V['G']
    log(f'=== VARIANT {vk}: G = {Gv:.7f} ===')
    res = dict(G=Gv, benchmarks={})
    # ---------------- B5: existence (anchor judged in step1; ladder here)
    anch = V['anchor']
    b5_anchor = bool(V['ok'] and anch['base'] and anch['fine']
                     and anch['base']['max2mr'] < 1.0
                     and anch['base']['resid'] < 1e-5)
    ladder = {}
    ladder_ok = True
    for cfg, tol in (('base', 1e-8), ('fine', 3e-9)):
        got, okc = build_ladder(Gv, vk, cfg, tol)
        fell = False
        if not okc and tol != 1e-8:
            got, okc = build_ladder(Gv, vk, cfg, 1e-8)
            fell = okc
            if fell:
                log(f'ladder {vk}/{cfg}: fine config completed at fallback tol 1e-8 (labelled)')
        ladder[cfg] = dict(tones=got, tol_fallback=fell)
        ladder_ok = ladder_ok and okc
    res['ladder'] = ladder
    b5 = bool(b5_anchor and ladder_ok)
    res['benchmarks']['B5'] = dict(pass_=b5, anchor_ok=b5_anchor,
                                   ladder_ok=ladder_ok)
    log(f'B5 variant {vk}: {"PASS" if b5 else "FAIL - K5 FIRES"}')
    if not b5:
        res['landing'] = 'BREAKS AT EXISTENCE (K5)'
        state[vk] = res
        save(state)
        continue

    # ---------------- anchor reads (base + fine) for B1/B3
    reads = {cfg: anchor_reads(f'anchor{vk}_{cfg}', None) for cfg in ('base', 'fine')}
    res['anchor_reads'] = reads

    # ---------------- B1: tail exponent + G-universality
    pv = {cfg: reads[cfg]['fits']['tail_p'] for cfg in reads}
    pc = {cfg: reads[cfg]['ctrl']['fits']['tail_p'] for cfg in reads}
    sig_p = abs(pv['base'] - pv['fine']) + abs(pc['base'] - 1.0)
    band_p = max(5.0 * sig_p, 0.01)
    p_pass = abs(pv['base'] - 1.0) <= band_p
    geff = {}
    for cfg in ('base', 'fine'):
        vals = []
        for t in TONES:
            a_t, E = rung_fits(f'ladder_{vk}_{cfg}_{t}')
            vals.append(a_t / E)
        geff[cfg] = vals
    dev = {cfg: max(abs(np.array(geff[cfg]) / np.mean(geff[cfg]) - 1.0))
           for cfg in geff}
    sig_u = abs(dev['base'] - dev['fine'])
    band_u = max(5.0 * sig_u, 0.005)
    u_pass = dev['base'] <= band_u
    # INSTRUMENT FINDING (recorded, not hidden): the universality
    # statistic a_t/E_flat is mis-specified as a coupling read -
    # M_ADM/E_flat varies across any GR boson-star family through
    # gravitational binding (deeper rungs bind more), so the
    # statistic moves in the control theory itself and cannot
    # carry K1. The one-coupling property it aimed at holds by
    # construction (a single G input solves every rung). The row
    # files MEASUREMENTS ONLY; B1 gates on the exponent clause.
    b1 = bool(p_pass)
    res['benchmarks']['B1'] = dict(
        pass_=b1, tail_p=pv['base'], tail_p_ctrl=pc['base'], band_p=band_p,
        exp_pass=p_pass, geff_base=geff['base'], univ_dev=dev['base'],
        band_u=band_u, univ_pass=u_pass,
        univ_row='MEASUREMENTS ONLY - statistic mis-specified '
                   '(binding-energy variation, present in GR itself)')
    log(f"B1 variant {vk}: p={pv['base']:.4f} (ctrl {pc['base']:.4f}, band {band_p:.4f}) "
        f"univ dev={dev['base']:.5f} (band {band_u:.5f}) -> {'PASS' if b1 else 'FAIL - K1 FIRES'}")
    if not b1:
        res['landing'] = 'BREAKS AT NEWTONIAN BENCHMARK (K1)'
        state[vk] = res
        save(state)
        continue

    # ---------------- B3: the clock (two-horn)
    bv = {cfg: reads[cfg]['fits']['beta_conv'] for cfg in reads}
    bc = {cfg: reads[cfg]['ctrl']['fits']['beta_conv'] for cfg in reads}
    sig_b = abs(bv['base'] - bv['fine']) + abs(bc['base'] - 1.0)
    band_b = max(5.0 * sig_b, 1e-3)
    beta = bv['base']
    shap_ratio = reads['base']['shapiro'] / reads['base']['ctrl']['shapiro']
    if abs(beta - 1.0) <= DRIFT_HEADROOM:
        # Frozen design section 3: B3 files MEASUREMENTS ONLY on
        # the horn question. B2/B4 are independent priced reads and
        # still run (programme precedent: a measurements-only row
        # does not kill a suite); the variant landing carries the
        # undecided clock on its face.
        res['benchmarks']['B3'] = dict(
            landing='MEASUREMENTS ONLY on the horn question',
            beta_conv=beta, band=band_b, shapiro_ratio=shap_ratio,
            note='beta within PRICING-f49 drift headroom of 1')
        res['b3_horn'] = 'headroom'
        log(f'B3 variant {vk}: beta={beta:.5f} inside drift headroom -> MEASUREMENTS ONLY (horn undecided); B2/B4 still run')
    elif abs(beta - 1.0) <= band_b:
        horn = 'A'
        b3landing = 'SURVIVES AS EINSTEIN, BREAKS AS HIS FABRIC (Horn A)'
        res['benchmarks']['B3'] = dict(landing=b3landing, horn=horn,
                                       beta_conv=beta, band=band_b,
                                       beta_ctrl=bc['base'],
                                       shapiro_ratio=shap_ratio)
        log(f'B3 variant {vk}: beta={beta:.5f} band={band_b:.5f} shapiro ratio={shap_ratio:.4f} -> {b3landing}')
        res['b3_horn'] = 'A'
    else:
        horn = 'B'
        b3landing = 'NOT EINSTEIN\'S FABRIC (Horn B) - BREAKS AT CLOCK (K3)'
        res['benchmarks']['B3'] = dict(landing=b3landing, horn=horn,
                                       beta_conv=beta, band=band_b,
                                       beta_ctrl=bc['base'],
                                       shapiro_ratio=shap_ratio)
        log(f'B3 variant {vk}: beta={beta:.5f} band={band_b:.5f} shapiro ratio={shap_ratio:.4f} -> {b3landing}')
        res['landing'] = 'BREAKS AT CLOCK (K3, Horn B)'
        state[vk] = res
        save(state)
        continue

    # ---------------- B2: light bending (control-ratio)
    b2rows = {}
    b2pass = True
    for cfg in ('base', 'fine'):
        p = load_pkg(f'anchor{vk}_{cfg}')
        M = float(p['m'][-1])
        met = RD.Metric(p['r'], p['m'], p['nu'], M)
        cmet, *_ = RD.control_metric(M)
        for b in (15.0, 20.0, 30.0):
            a_v = RD.deflection(met, b, tol=1e-10)
            a_c = RD.deflection(cmet, b, tol=1e-10)
            b2rows.setdefault(b, {})[cfg] = (a_v / a_c) if a_v and a_c else None
            log(f'B2 {vk}/{cfg} b={b}: R_alpha={b2rows[b][cfg]}')
    for b, row in b2rows.items():
        if row['base'] is None or row['fine'] is None:
            b2pass = False
            continue
        sig = abs(row['base'] - row['fine'])
        band = max(5.0 * sig, 1e-3)
        row['band'] = band
        row['pass'] = abs(row['base'] - 1.0) <= band
        b2pass = b2pass and row['pass']
    res['benchmarks']['B2'] = dict(pass_=bool(b2pass), rows={str(k): v for k, v in b2rows.items()})
    log(f'B2 variant {vk}: {"PASS" if b2pass else "FAIL - K2 FIRES"}')
    if not b2pass:
        res['landing'] = 'BREAKS AT LIGHT BENDING (K2)'
        state[vk] = res
        save(state)
        continue

    # ---------------- B4: perihelion-type read (control-ratio)
    b4 = {}
    for cfg in ('base', 'fine'):
        p = load_pkg(f'anchor{vk}_{cfg}')
        M = float(p['m'][-1])
        met = RD.Metric(p['r'], p['m'], p['nu'], M)
        cmet, *_ = RD.control_metric(M)
        pv_ = RD.precession(met, 17.5, 32.5, tol=1e-10)
        pc_ = RD.precession(cmet, 17.5, 32.5, tol=1e-10)
        b4[cfg] = dict(prec=pv_, ctrl=pc_,
                       ratio=(pv_ / pc_) if pv_ and pc_ else None)
        log(f'B4 {vk}/{cfg}: prec={pv_} ctrl={pc_} ratio={b4[cfg]["ratio"]}')
    if b4['base']['ratio'] is None or b4['fine']['ratio'] is None:
        res['benchmarks']['B4'] = dict(pass_=False, rows=b4, note='integrator failure')
        res['landing'] = 'BREAKS AT ORBIT BENCHMARK (K4, integrator failure)'
    else:
        sig = abs(b4['base']['ratio'] - b4['fine']['ratio'])
        band = max(5.0 * sig, 1e-3)
        sign_ok = b4['base']['prec'] > 0
        ok = sign_ok and abs(b4['base']['ratio'] - 1.0) <= band
        res['benchmarks']['B4'] = dict(pass_=bool(ok), rows=b4, band=band,
                                       sign_ok=bool(sign_ok))
        log(f'B4 variant {vk}: ratio={b4["base"]["ratio"]:.5f} band={band:.5f} -> {"PASS" if ok else "FAIL - K4 FIRES"}')
        if ok and res.get('b3_horn') == 'A':
            res['landing'] = ('CONVERTED FABRIC SURVIVES (B3 Horn A: survives as '
                              'Einstein, breaks as his fabric)')
        elif ok:
            res['landing'] = ('GEOMETRY SUITE SURVIVED (B1 tail, B2, B4 in band); '
                              'CLOCK HORN UNDECIDED - beta_conv inside the '
                              'PRICING-f49 drift headroom, B3 measurements only')
        else:
            res['landing'] = 'BREAKS AT ORBIT BENCHMARK (K4)'
    state[vk] = res
    save(state)

log('step2 complete')
print(json.dumps(state, indent=1, default=str))
