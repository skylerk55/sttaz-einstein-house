"""Door-2 PARAMETER-CONTINUATION ramp, RAMP2 (Gate 2).

Copy of run_door2_ramp_x3.py with ONLY the stage-gate logic
changed (see STAGE GATE below) and the output files renamed
(door2_ramp2_*) so the first ramp's record stays intact.


Per DIAGNOSIS-x2-wall-2026-12-03.md: every G_B state descended from
the old operator's lineage carries a genuine near-axis kink in
F0/F1/F2 baked in by the defective operator; polishing such a seed
on the correct (x2) operator crawls and produces read-garbage.
Cure attempted here for the first time on the correct operator:
grow the gravitating member from the CLEAN flat member
(spin_sol_flat85_x3.npz, the fork's own flat member) in small
coupling steps G_k = G_B * k/8, k = 1..8, polishing each stage
from the previous stage's clean solution so no kink ever forms.

Engine per stage: scipy.optimize.least_squares, method='trf',
x_scale='jac', tr_solver='lsmr', analytic Jacobian -- the wrapper
pattern of run_door2_trfcont_x.py adapted to spin_solver_x3
(residual wrapper pins w_fixed=0.85, weighted maxPDE over
_pde_mask, atomic checkpoint door2_ramp3_ckpt.npz on every
improvement, heartbeat >= 60 s to door2_x3_x.log),
max_nfev=1500 per stage.

STAGE GATE (fail-closed; RECALIBRATED 2026-12-03 per
DIAGNOSIS-kink-metric-2026-12-03.md): a stage ADVANCES only if
weighted maxPDE < 5e-3 AND axis health is clean:
  (i)   max unweighted |F2 PDE residual| over the j = nx-1 column
        < 3e-2;
  (ii)  max |F1 = F2 axis BC residual| (f1eqf2 rows) < 5e-3.
The slope-ratio kink metric of the first ramp is DECERTIFIED as a
gate: measured on known states it does not separate clean from
kinked (KNOWN CLEAN flat member 2.2554 -- the highest value in the
table; clean continuation states 2.03 / 2.14; KNOWN KINKED seed
1.9904, fork-polished descendant 1.9547), while the equation-level
quantities above separate by ~14-44x (f2_axis) and ~4-17x (BC).
The kink metric is still computed and recorded per stage as a
MEASUREMENT only.
If a stage ends in [5e-3, 1.5e-2) or fails axis health: retry ONCE
with a halved step (midpoint G polished to the same gate from the
last clean stage, then the original stage retried from the
midpoint solution). If a stage ends > 1.5e-2 or the retry fails:
STOP, status BLOCKED, failed state saved as
door2_ramp3_failed_UNCONVERGED.npz.

FINAL STAGE: after stage 8 lands clean, TRF continues from the
stage-8 state with max_nfev=4000 toward weighted maxPDE < 1e-3
(stall rule <2% over trailing 500 evals after eval 1000).
< 1e-3 -> spin_sol_gb85_x3_CONVERGED.npz. A stall in (1e-3, 5e-3]
with axis health clean -> spin_sol_gb85_x3_BEST.npz, status
LANDED-ABOVE-BAR (not called converged). READS (only for a saved
CONVERGED / LANDED-ABOVE-BAR G_B state): base-grid (72x29) TRF
solve seeded by restriction from the fine state (max_nfev=1500,
same 5e-3 stage gate; failure -> reads PRICING-FAILED), then
subprocess door2_reads_x3.py mirroring run_door2_x2_chain.py
step 6 (this is the x3 chain's Step 5). Pricing base CHOICE
(stated): nr=72, nx=29 graded, exponent 1.5 -- the coarser
member of the same x3 grading family as the 104x41 fine grid.

Results: door2_ramp3_results.json, updated at every stage
transition with the full stage table. No verdicts issued here.
omega = 0.85, n = 1, G_B only. Existing files are NOT modified.
"""
import gc
import json
import os
import subprocess
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings('ignore')
np.seterr(all='ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)

import spin_solver_x3 as SSX   # class is SolverX (checked in source)

G_B = 0.0056214
W_FIXED = 0.85
N_SPIN = 1
FINE = (104, 41)
BASE = (72, 29)
NSTAGE = 8
STAGE_GATE = 5e-3
RETRY_BAND_HI = 1.5e-2
BAR = 1e-3
STAGE_MAX_NFEV = 1500
FINAL_MAX_NFEV = 4000
BC_MAX = 5e-3
F2J_MAX = 3e-2
STALL_MIN_EVAL = 1000
STALL_WINDOW = 500
STALL_MIN_IMPROVE = 0.02
PY = os.path.expanduser('~/workspace/research/sttaz-v2/venv/bin/python')
LOG = os.path.join(HERE, 'door2_x3_x.log')
RESULTS = os.path.join(HERE, 'door2_ramp3_results.json')
CKPT = os.path.join(HERE, 'door2_ramp3_ckpt.npz')
SEED = os.path.join(HERE, 'spin_sol_flat85_x3.npz')
FAILED_NAME = 'door2_ramp3_failed_UNCONVERGED.npz'
LASTCLEAN_NAME = 'door2_ramp3_lastclean.npz'

RESULTS_OBJ = {'ramp': dict(driver='run_door2_ramp_x3.py',
                            method='parameter continuation from clean '
                                   'flat member, G_k = G_B*k/8',
                            G_B=G_B, w=W_FIXED, n=N_SPIN, grid='104x41',
                            base_grid='72x29 graded, exponent 1.5 (coarser member of the x3 grading family; Step-5 pricing choice, stated)',
                            stage_gate=STAGE_GATE, bar=BAR,
                            bc_max=BC_MAX, f2_axis_col_max=F2J_MAX,
                            kink_metric='measurement-only (decertified as a gate, DIAGNOSIS-kink-metric-2026-12-03.md)',
                            started=time.strftime('%Y-%m-%d %H:%M:%S')),
               'stages': [], 'status': 'running'}


class _StallStop(Exception):
    pass


class _TargetStop(Exception):
    pass


def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, 'a') as fh:
        fh.write(line + '\n')


def save_results():
    tmp = RESULTS + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(RESULTS_OBJ, fh, indent=1)
    os.replace(tmp, RESULTS)


def atomic_npz(path, **kw):
    tmp = path + '.tmp.npz'
    np.savez(tmp, **kw)
    os.replace(tmp, path)


def pack(U):
    return np.concatenate([U[f].ravel() for f in SSX.FIELDS])


def unpack(solver, x):
    nn = solver.nn
    return {f: x[k * nn:(k + 1) * nn].reshape(solver.g.nr, solver.g.nx)
            for k, f in enumerate(SSX.FIELDS)}


def maxpde(solver, x):
    res = solver.residual(x, w_fixed=W_FIXED)
    return float(np.max(np.abs(res[solver._pde_mask])))


def checkpoint(solver, x, tag):
    U = unpack(solver, x)
    atomic_npz(CKPT, r=solver.g.r, x=solver.g.x, w=np.array(W_FIXED),
               G=np.array(solver.G), **U)
    log(f"PROGRESS {tag}: checkpoint door2_ramp3_ckpt.npz "
        f"(G={solver.G:.7f})")


def save_state(solver, x, name):
    U = unpack(solver, x)
    path = os.path.join(HERE, name)
    atomic_npz(path, r=solver.g.r, x=solver.g.x, w=np.array(W_FIXED),
               G=np.array(solver.G), **U)
    return path


# ---------------------------------------------------------------- axis health
def axis_health(solver, x):
    """(i) max unweighted |F2 PDE residual| over j = nx-1 column;
    (ii) max |F1=F2 axis BC residual| over the f1eqf2 rows;
    (iii) kink metric at the r-ring nearest r ~ 2.7: max over
    F0/F1/F2 of |last x-interval slope| / |previous interval slope|
    -- MEASUREMENT ONLY (decertified as a gate,
    DIAGNOSIS-kink-metric-2026-12-03.md). 'clean' = the evidenced
    gate set: f2_axis < 3e-2 AND f1eqf2 BC < 5e-3 (with weighted
    maxPDE < 5e-3 applied in stage_clean).
    """
    solver.residual(x, w_fixed=W_FIXED)
    un = solver._last_res_unweighted
    mask = solver._pde_mask
    nn, nx = solver.nn, solver.g.nx
    k2 = SSX.FIELDS.index('F2')
    col = [k2 * nn + solver.node(i, nx - 1) for i in range(solver.g.nr)]
    col = [nd for nd in col if mask[nd]]
    f2j = float(np.max(np.abs(un[col]))) if col else float('nan')
    bc_max = 0.0
    k1 = SSX.FIELDS.index('F1')
    for (f, nd), (kind, _) in solver.bc.items():
        if kind == 'f1eqf2':
            bc_max = max(bc_max, float(abs(un[k1 * nn + nd])))
    U = unpack(solver, x)
    i_ring = int(np.argmin(np.abs(solver.g.r - 2.7)))
    xx = solver.g.x
    kink = {}
    for f in ('F0', 'F1', 'F2'):
        v = U[f][i_ring]
        s_prev = (v[-2] - v[-3]) / (xx[-2] - xx[-3])
        s_last = (v[-1] - v[-2]) / (xx[-1] - xx[-2])
        kink[f] = (float(abs(s_last) / abs(s_prev))
                   if s_prev != 0 else float('inf'))
    health = dict(f2_axis_col_max=f2j, f1eqf2_bc_max=bc_max,
                  kink_by_field=kink,
                  kink_metric=float(max(kink.values())),
                  kink_ring_i=i_ring, kink_ring_r=float(solver.g.r[i_ring]))
    health['clean'] = bool(f2j < F2J_MAX and bc_max < BC_MAX)
    return health


def health_str(h):
    return (f"f2_axis={h['f2_axis_col_max']:.3e} "
            f"f1eqf2_bc={h['f1eqf2_bc_max']:.3e} "
            f"kink={h['kink_metric']:.3f} "
            f"(F0={h['kink_by_field']['F0']:.3f} "
            f"F1={h['kink_by_field']['F1']:.3f} "
            f"F2={h['kink_by_field']['F2']:.3f}) clean={h['clean']}")


# ---------------------------------------------------------------- TRF engine
def trf_run(solver, x0, tag, target, max_nfev, stall=False):
    """Wrapper pattern of run_door2_trfcont_x.py on SolverX3's
    SolverX: checkpoint every improvement, heartbeat >= 60 s,
    early stop on crossing `target`, optional final-polish stall
    rule. Returns (x_best, best, nfev, stop_reason)."""
    from scipy.optimize import least_squares
    state = dict(best=maxpde(solver, x0), x_best=x0.copy(), nfev=0,
                 last_log=time.time(), hit=False)
    best_hist = []
    if state['best'] < target:
        log(f"PROGRESS {tag}: seed already below target "
            f"({state['best']:.4e} < {target:.0e}); no TRF evals")
        return x0.copy(), state['best'], 0, 'seed_under_target'

    def fun(xv):
        res = solver.residual(xv, w_fixed=W_FIXED)
        mp = float(np.max(np.abs(res[solver._pde_mask])))
        state['nfev'] += 1
        if mp < state['best']:
            state['best'] = mp
            state['x_best'] = xv.copy()
            checkpoint(solver, xv, tag)
            log(f"PROGRESS {tag}: TRF eval={state['nfev']} "
                f"maxPDE={mp:.4e} (new best, checkpointed)")
            if mp < target:
                state['hit'] = True
        elif time.time() - state['last_log'] >= 60:
            log(f"PROGRESS {tag}: TRF heartbeat eval={state['nfev']} "
                f"maxPDE={mp:.4e} best={state['best']:.4e}")
            state['last_log'] = time.time()
        best_hist.append(state['best'])
        if state['hit']:
            raise _TargetStop()
        if stall:
            n = state['nfev']
            if n > STALL_MIN_EVAL:
                then = best_hist[n - 1 - STALL_WINDOW]
                now = best_hist[n - 1]
                if then > 0 and (then - now) < STALL_MIN_IMPROVE * then:
                    log(f"PROGRESS {tag}: STALL RULE fired at "
                        f"eval={n}: best improved "
                        f"{(then - now) / then * 100:.2f}% over "
                        f"trailing {STALL_WINDOW} evals "
                        f"({then:.4e} -> {now:.4e}); stopping cleanly")
                    raise _StallStop()
        return res

    def jac(xv):
        solver.residual(xv, w_fixed=W_FIXED)
        return solver.jacobian(xv, w_fixed=W_FIXED)

    log(f"PROGRESS {tag}: TRF start G={solver.G:.7f} "
        f"maxPDE={state['best']:.4e} target={target:.0e} "
        f"max_nfev={max_nfev}")
    stop_reason = 'solver_returned'
    out = None
    try:
        out = least_squares(fun, x0, jac=jac, method='trf',
                            x_scale='jac', tr_solver='lsmr',
                            ftol=1e-12, xtol=1e-12, gtol=1e-12,
                            max_nfev=max_nfev, verbose=0)
    except _StallStop:
        stop_reason = 'stall_rule'
    except _TargetStop:
        stop_reason = 'target_stop'
    gc.collect()
    nfev = int(state['nfev'])
    if out is not None:
        cur = maxpde(solver, out.x)
        if cur < state['best']:
            state['best'] = cur
            state['x_best'] = out.x.copy()
            checkpoint(solver, out.x, tag)
        nfev = int(out.nfev)
    log(f"PROGRESS {tag}: TRF done stop={stop_reason} nfev={nfev} "
        f"best={state['best']:.4e}")
    return state['x_best'], state['best'], nfev, stop_reason


def stage_clean(best, health):
    return bool(best < STAGE_GATE and health['clean'])


def record_stage(entry):
    RESULTS_OBJ['stages'].append(entry)
    save_results()
    log(f"PROGRESS stage_table: stage={entry.get('stage')} "
        f"attempt={entry.get('attempt')} G={entry.get('G'):.7f} "
        f"nfev={entry.get('nfev')} best={entry.get('best_maxPDE'):.4e} "
        f"verdict={entry.get('verdict')}")


def interp_state(U_src, r_src, x_src, g_dst):
    from scipy.interpolate import RegularGridInterpolator
    U = {}
    for f in SSX.FIELDS:
        itp = RegularGridInterpolator((r_src, x_src), U_src[f],
                                      bounds_error=False, fill_value=None)
        U[f] = itp((g_dst.RR, g_dst.XX))
    return U


# ---------------------------------------------------------------- reads
def run_reads(fine_path, res_fns, part_fns):
    log("PROGRESS reads: base-grid (72x29) TRF solve on x3 seeded "
        "by restriction from the fine G_B state")
    g_b = SSX.GridX(*BASE)
    solver_b = SSX.SolverX(g_b, N_SPIN, G_B, res_fns, part_fns,
                           anchor_f0=None)
    d = np.load(fine_path)
    Ub = interp_state({f: np.array(d[f], dtype=float) for f in SSX.FIELDS},
                      np.array(d['r'], dtype=float),
                      np.array(d['x'], dtype=float), g_b)
    xb0 = pack(Ub)
    mp0 = maxpde(solver_b, xb0)
    log(f"PROGRESS reads: base seed weighted maxPDE={mp0:.4e}")
    if mp0 < STAGE_GATE:
        xb, bestb, nfevb, srb = xb0, mp0, 0, 'seed_under_gate'
    else:
        xb, bestb, nfevb, srb = trf_run(solver_b, xb0, 'reads_base',
                                        STAGE_GATE, STAGE_MAX_NFEV)
    hb = axis_health(solver_b, xb)
    log(f"PROGRESS reads: base best={bestb:.4e} axis {health_str(hb)}")
    if not stage_clean(bestb, hb):
        name = 'spin_sol_gb85_x3_base_UNCONVERGED.npz'
        if os.path.exists(os.path.join(HERE, name)):
            name = 'spin_sol_gb85_x3_ramp_base_UNCONVERGED.npz'
        save_state(solver_b, xb, name)
        RESULTS_OBJ['reads'] = dict(status='PRICING-FAILED',
                                    base_maxPDE=float(bestb),
                                    base_axis_health=hb,
                                    base_saved=name)
        RESULTS_OBJ['status'] = RESULTS_OBJ.get('status', '') + \
            '+PRICING-FAILED' if RESULTS_OBJ.get('status') else 'PRICING-FAILED'
        save_results()
        log("PROGRESS reads: PRICING-FAILED (base solve did not "
            "meet the 5e-3 stage gate); reads not run")
        del solver_b
        gc.collect()
        return
    base_name = 'spin_sol_gb85_x3_base.npz'
    if os.path.exists(os.path.join(HERE, base_name)):
        base_name = 'spin_sol_gb85_x3_ramp_base.npz'
    base_path = save_state(solver_b, xb, base_name)
    del solver_b
    gc.collect()
    log(f"PROGRESS reads: base clean maxPDE={bestb:.4e}; running "
        f"door2_reads_x3.py")
    out_path = os.path.join(HERE, 'door2_reads_results.json')
    cmd = [PY, os.path.join(HERE, 'door2_reads_x3.py'),
           '--fine', fine_path,
           '--base', base_path,
           '--out', out_path,
           '--current-out', os.path.join(HERE,
                                         'spin_sol_gb85_x_current.npz'),
           '--G', repr(G_B)]
    with open(os.path.join(HERE, 'door2_ramp3_reads_stdout.log'),
              'a') as fh:
        rc = subprocess.call(cmd, stdout=fh, stderr=fh)
    rec = dict(script='door2_reads_x3.py', rc=int(rc),
               base=base_name, base_maxPDE=float(bestb),
               base_axis_health=hb, out='door2_reads_results.json',
               current='spin_sol_gb85_x_current.npz')
    if os.path.exists(out_path):
        try:
            rd = json.load(open(out_path))
            rec['reads_status'] = rd.get('status')
            if rd.get('status') == 'OK':
                gf = rd['grids']['fine']
                rec['headline'] = dict(
                    Q=gf['Q'], J_vol=gf['J_vol'], J_asym=gf['J_asym'],
                    M_MS_plateau=gf['M_MS_plateau'],
                    M_ADM_fit=gf['M_ADM_fit'])
        except Exception as e:
            rec['reads_parse_error'] = str(e)
    RESULTS_OBJ['reads'] = rec
    save_results()
    log(f"PROGRESS reads: door2_reads_x3.py rc={rc} "
        f"status={rec.get('reads_status')}")


# ---------------------------------------------------------------- main
def main():
    log("PROGRESS door2_ramp3_x3 start: parameter continuation on "
        "SolverX (spin_solver_x3), seed spin_sol_flat85_x3.npz, "
        "G_k = G_B*k/8, w=0.85, n=1, fine grid 104x41")
    log("PROGRESS ramp: lambdifying solve-set expressions")
    t0 = time.time()
    res_fns, part_fns = SSX.lambdify_eqs(SSX.solve_exprs())
    log(f"PROGRESS ramp: lambdify done in {time.time() - t0:.0f}s")
    save_results()

    g_fine = SSX.GridX(*FINE)

    def make_solver(G):
        return SSX.SolverX(g_fine, N_SPIN, G, res_fns, part_fns,
                           anchor_f0=None)

    # ---- stage 0: clean flat member at G = 0
    d = np.load(SEED)
    U_seed = {f: np.array(d[f], dtype=float) for f in SSX.FIELDS}
    if U_seed['F0'].shape != (FINE[0], FINE[1]):
        log("PROGRESS stage0: seed shape mismatch; BLOCKED")
        RESULTS_OBJ.update(status='BLOCKED',
                           blocked_reason='flat seed shape mismatch')
        save_results()
        return 0
    solver0 = make_solver(0.0)
    x_clean = pack(U_seed)
    mp0 = maxpde(solver0, x_clean)
    h0 = axis_health(solver0, x_clean)
    log(f"PROGRESS stage0: flat seed at G=0 weighted "
        f"maxPDE={mp0:.4e} (expect ~6.3e-3); axis {health_str(h0)}")
    record_stage(dict(stage=0, attempt='seed', G=0.0, nfev=0,
                      best_maxPDE=float(mp0), axis_health=h0,
                      verdict='seed'))
    del solver0
    gc.collect()
    G_prev = 0.0

    # ---- stages 1..8
    blocked = False
    for k in range(1, NSTAGE + 1):
        Gk = G_B * k / NSTAGE
        tag = f'stage{k}'
        solver = make_solver(Gk)
        xb, best, nfev, sr = trf_run(solver, x_clean, tag,
                                     STAGE_GATE, STAGE_MAX_NFEV)
        hb = axis_health(solver, xb)
        log(f"PROGRESS {tag}: G={Gk:.7f} best={best:.4e} "
            f"axis {health_str(hb)}")
        if stage_clean(best, hb):
            record_stage(dict(stage=k, attempt='primary', G=Gk,
                              nfev=nfev, best_maxPDE=float(best),
                              axis_health=hb, stop_reason=sr,
                              verdict='advance'))
            x_clean, G_prev = xb, Gk
            del solver
            gc.collect()
            continue
        if best > RETRY_BAND_HI:
            record_stage(dict(stage=k, attempt='primary', G=Gk,
                              nfev=nfev, best_maxPDE=float(best),
                              axis_health=hb, stop_reason=sr,
                              verdict='blocked-above-retry-band'))
            save_state(solver, xb, FAILED_NAME)
            save_state(make_solver(G_prev), x_clean, LASTCLEAN_NAME)
            RESULTS_OBJ.update(
                status='BLOCKED',
                blocked_reason=f'stage {k} ended at {best:.4e} > '
                               f'{RETRY_BAND_HI:.0e} at G={Gk:.7f}',
                failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
                failed_G=Gk)
            save_results()
            log(f"PROGRESS BLOCKED: stage {k} best={best:.4e} > "
                f"{RETRY_BAND_HI:.0e}; saved {FAILED_NAME}")
            blocked = True
            del solver
            gc.collect()
            break
        # retryable failure: halved step, once
        record_stage(dict(stage=k, attempt='primary', G=Gk,
                          nfev=nfev, best_maxPDE=float(best),
                          axis_health=hb, stop_reason=sr,
                          verdict='retry-halved'))
        del solver
        gc.collect()
        Gm = 0.5 * (G_prev + Gk)
        log(f"PROGRESS {tag}: retry with halved step via midpoint "
            f"G={Gm:.7f}")
        solver_m = make_solver(Gm)
        xm, bestm, nfevm, srm = trf_run(solver_m, x_clean,
                                        tag + '_mid', STAGE_GATE,
                                        STAGE_MAX_NFEV)
        hm = axis_health(solver_m, xm)
        log(f"PROGRESS {tag}_mid: G={Gm:.7f} best={bestm:.4e} "
            f"axis {health_str(hm)}")
        mid_clean = stage_clean(bestm, hm)
        record_stage(dict(stage=k, attempt='midpoint', G=Gm,
                          nfev=nfevm, best_maxPDE=float(bestm),
                          axis_health=hm, stop_reason=srm,
                          verdict='advance' if mid_clean
                                  else 'blocked-midpoint-failed'))
        del solver_m
        gc.collect()
        if not mid_clean:
            RESULTS_OBJ.update(
                status='BLOCKED',
                blocked_reason=f'stage {k} halved-step midpoint '
                               f'G={Gm:.7f} failed its gate '
                               f'(best={bestm:.4e})',
                failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
                failed_G=Gm)
            save_results()
            # failed state = midpoint attempt; last clean preserved
            sm = make_solver(Gm)
            save_state(sm, xm, FAILED_NAME)
            save_state(sm, x_clean, LASTCLEAN_NAME)
            del sm
            log(f"PROGRESS BLOCKED: stage {k} midpoint failed; "
                f"saved {FAILED_NAME}")
            blocked = True
            break
        solver_r = make_solver(Gk)
        xr, bestr, nfevr, srr = trf_run(solver_r, xm, tag + '_retry',
                                        STAGE_GATE, STAGE_MAX_NFEV)
        hr = axis_health(solver_r, xr)
        log(f"PROGRESS {tag}_retry: G={Gk:.7f} best={bestr:.4e} "
            f"axis {health_str(hr)}")
        ok_r = stage_clean(bestr, hr)
        record_stage(dict(stage=k, attempt='retry', G=Gk,
                          nfev=nfevr, best_maxPDE=float(bestr),
                          axis_health=hr, stop_reason=srr,
                          verdict='advance' if ok_r else 'blocked'))
        if not ok_r:
            save_state(solver_r, xr, FAILED_NAME)
            save_state(make_solver(Gm), xm, LASTCLEAN_NAME)
            RESULTS_OBJ.update(
                status='BLOCKED',
                blocked_reason=f'stage {k} retry from midpoint '
                               f'failed its gate (best={bestr:.4e}) '
                               f'at G={Gk:.7f}',
                failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
                failed_G=Gk)
            save_results()
            log(f"PROGRESS BLOCKED: stage {k} retry failed; saved "
                f"{FAILED_NAME}")
            blocked = True
            del solver_r
            gc.collect()
            break
        x_clean, G_prev = xr, Gk
        del solver_r
        gc.collect()
    if blocked:
        log("DOOR2_RAMP3_X3 COMPLETE (BLOCKED)")
        return 0

    # ---- final polish at G_B toward 1e-3
    solver_f = make_solver(G_B)
    xf, bestf, nfevf, srf = trf_run(solver_f, x_clean, 'final_GB',
                                    BAR, FINAL_MAX_NFEV, stall=True)
    hf = axis_health(solver_f, xf)
    log(f"PROGRESS final_GB: best={bestf:.4e} stop={srf} "
        f"axis {health_str(hf)}")
    RESULTS_OBJ['final'] = dict(G=G_B, nfev=nfevf,
                                best_maxPDE=float(bestf),
                                stop_reason=srf, axis_health=hf)
    save_results()
    fine_path = None
    if bestf < BAR:
        name = 'spin_sol_gb85_x3_CONVERGED.npz'
        if os.path.exists(os.path.join(HERE, name)):
            name = 'spin_sol_gb85_x3_ramp_CONVERGED.npz'
            RESULTS_OBJ['final']['converged_note'] = (
                'spin_sol_gb85_x3_CONVERGED.npz already existed at '
                'write time; not overwritten')
        fine_path = save_state(solver_f, xf, name)
        RESULTS_OBJ.update(status='CONVERGED', converged_file=name,
                           converged_maxPDE=float(bestf))
        save_results()
        log(f"PROGRESS CONVERGED: weighted maxPDE={bestf:.4e} < "
            f"{BAR:.0e}; saved {name}")
    elif bestf <= STAGE_GATE and hf['clean']:
        name = 'spin_sol_gb85_x3_BEST.npz'
        if os.path.exists(os.path.join(HERE, name)):
            name = 'spin_sol_gb85_x3_ramp_BEST.npz'
            RESULTS_OBJ['final']['best_note'] = (
                'spin_sol_gb85_x3_BEST.npz already existed at write '
                'time; not overwritten')
        fine_path = save_state(solver_f, xf, name)
        RESULTS_OBJ.update(status='LANDED-ABOVE-BAR', best_file=name,
                           best_maxPDE=float(bestf))
        save_results()
        log(f"PROGRESS LANDED-ABOVE-BAR: final polish ended at "
            f"{bestf:.4e} in (1e-3, 5e-3] with axis health clean; "
            f"saved {name} (NOT called converged)")
    else:
        save_state(solver_f, xf, FAILED_NAME)
        save_state(solver_f, x_clean, LASTCLEAN_NAME)
        RESULTS_OBJ.update(
            status='BLOCKED',
            blocked_reason=f'final polish ended at {bestf:.4e} '
                           f'(axis clean={hf["clean"]}); outside '
                           f'the landed-above-bar conditions',
            failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
            failed_G=G_B)
        save_results()
        log(f"PROGRESS BLOCKED: final polish best={bestf:.4e} axis "
            f"clean={hf['clean']}; saved {FAILED_NAME}")
        del solver_f
        gc.collect()
        log("DOOR2_RAMP3_X3 COMPLETE (BLOCKED)")
        return 0
    del solver_f
    gc.collect()

    # ---- reads (CONVERGED or LANDED-ABOVE-BAR only)
    run_reads(fine_path, res_fns, part_fns)
    log("DOOR2_RAMP3_X3 COMPLETE")
    return 0


if __name__ == '__main__':
    sys.exit(main())
