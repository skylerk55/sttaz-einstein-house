#!/usr/bin/env python
"""RAMP6 -- NEWTON-LED CONTINUATION, STAGES 3->8 -- Gate 2 spinning
conversion, Door-2 commission, STTAZ programme.

Starting fact: stage 2 (G_B/4) has LANDED -- door2_stage2_assault_PASS.npz
passes all three stage gates on unweighted residuals (maxPDE 4.9268e-3,
f2_axis 2.5109e-2, bc 4.4032e-3), produced by damped Newton (splu,
backtracking on worst-gate-margin) in 7 steps. Ramp6 rides that engine
up the rest of the ladder.

LADDER: stages k=3..8, G_k = G_B*k/8 (G_B=0.0056214), seeded
stage-to-stage; stage 3's seed = door2_stage2_assault_PASS.npz.
Stage gate UNCHANGED (true unweighted residuals):
  weighted maxPDE < 5e-3 AND f2_axis < 3e-2 AND f1eqf2_bc < 5e-3.

STAGE POLISH (in order; end state = best worst-gate-margin across
all legs):
 (1) NEWTON: the assault driver's damped-Newton implementation
     (splu per step, alpha backtracking {1,.5,.25,.1,.03,.01}
     accepting only worst-gate-margin improvement, <=30 steps);
 (2) if the stage hasn't passed: TRF 800 evals with ramp5's BCx50
     weighted objective;
 (3) NEWTON again (<=30 steps) from the better of the two.
Halved-step retry once per stage (midpoint gets the same 3-leg
polish), exactly as the earlier ramps' logic (retry band: stage best
maxPDE <= 1.5e-2; above the band the stage blocks immediately).

FINAL (stage 8 passed): continue polishing at G_B toward the
convergence bar -- Newton (<=60 steps) then TRF (max_nfev=4000,
BC-weighted) then Newton (<=60); end state by worst margin against
the FINAL bar set (maxPDE priced against 1e-3):
  CONVERGED if weighted maxPDE < 1e-3
      -> spin_sol_gb85_x3_CONVERGED.npz
  else if maxPDE in (1e-3, 5e-3] with f2_axis < 3e-2 and bc < 5e-3
      -> spin_sol_gb85_x3_BEST.npz + status LANDED-ABOVE-BAR
  else best state -> spin_sol_gb85_x3_UNCONVERGED.npz + BLOCKED.

READS (only on CONVERGED or LANDED-ABOVE-BAR): base-grid (72x29
graded) pricing solve seeded by restriction from the fine state --
polish legs Newton (<=30) then TRF (1500, BC-weighted) then Newton
(<=30); stage gate (all three, maxPDE < 5e-3) -- fail =>
PRICING-FAILED, stop; then subprocess door2_reads_x3.py.

Outputs: door2_ramp6_results.json (stage table with per-leg metrics
+ engine attribution), log door2_ramp6_x.log, ckpt
door2_ramp6_ckpt.npz (checkpoint EVERY margin improvement in every
leg, atomic). w=0.85, n=1. Judgement metrics always unweighted;
judged files never overwritten.
"""
import os, sys, time, json, gc, subprocess, warnings
warnings.filterwarnings('ignore')
import numpy as np
import scipy.sparse as _sps
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
import spin_solver_x3 as SSX

G_B = 0.0056214
W_FIXED = 0.85
N_SPIN = 1
FINE = (104, 41)
BASE = (72, 29)
NSTAGE = 8
MP_GATE = 5e-3
BAR = 1e-3
BC_MAX = 5e-3
F2J_MAX = 3e-2
BC_WEIGHT = 50.0
RETRY_BAND_HI = 1.5e-2
ALPHAS = [1.0, 0.5, 0.25, 0.1, 0.03, 0.01]
STAGE_NEWTON_STEPS = 30
STAGE_TRF_NFEV = 800
FINAL_NEWTON_STEPS = 60
FINAL_TRF_NFEV = 4000
BASE_NEWTON_STEPS = 30
BASE_TRF_NFEV = 1500
PY = os.path.expanduser('~/workspace/research/sttaz-v2/venv/bin/python')

LOG = os.path.join(HERE, 'door2_ramp6_x.log')
RESULTS = os.path.join(HERE, 'door2_ramp6_results.json')
CKPT = os.path.join(HERE, 'door2_ramp6_ckpt.npz')
SEED_STAGE2 = os.path.join(HERE, 'door2_stage2_assault_PASS.npz')
FAILED_NAME = 'door2_ramp6_failed_UNCONVERGED.npz'
LASTCLEAN_NAME = 'door2_ramp6_lastclean.npz'

RESULTS_OBJ = {
    'driver': 'run_door2_ramp6_x3.py',
    'ramp': 'RAMP6 Newton-led continuation stages 3->8',
    'target': dict(G_B=G_B, w=W_FIXED, n=N_SPIN, grid='104x41',
                   base_grid='72x29',
                   gates=dict(weighted_maxPDE=MP_GATE,
                              f2_axis_col_max=F2J_MAX,
                              f1eqf2_bc_max=BC_MAX),
                   final_bar=dict(weighted_maxPDE=BAR)),
    'method': ('per-stage polish: (1) damped Newton (splu, assault '
               'implementation verbatim) <=30 steps; (2) if not passed, '
               'TRF 800 evals, ramp5 BCx50 weighted objective; (3) Newton '
               '<=30 steps from the better of the two; end state = best '
               'worst-gate-margin across all legs; halved-step retry '
               'once per stage (midpoint, same 3-leg polish)'),
    'seed_stage3': 'door2_stage2_assault_PASS.npz',
    'stages': [],
    'status': 'running',
    'started': time.strftime('%Y-%m-%d %H:%M:%S'),
}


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


def save_state(solver, x, path):
    U = unpack(solver, x)
    atomic_npz(path, r=solver.g.r, x=solver.g.x, w=np.array(W_FIXED),
               G=np.array(solver.G), **U)
    return path


# ------------------------------------------------------------- metrics
def metrics(solver, x, mp_gate=MP_GATE):
    """Verbatim assault/ramp5 definitions: weighted maxPDE over PDE
    rows; unweighted f2 axis column and f1eqf2 BC from
    _last_res_unweighted. margin = worst-gate-margin with the PDE
    gate priced at mp_gate (5e-3 stage gate; 1e-3 final bar)."""
    res = solver.residual(x, w_fixed=W_FIXED)
    mp = float(np.max(np.abs(res[solver._pde_mask])))
    un = solver._last_res_unweighted
    mask = solver._pde_mask
    nn, nx = solver.nn, solver.g.nx
    k2 = SSX.FIELDS.index('F2')
    col = [k2 * nn + solver.node(i, nx - 1) for i in range(solver.g.nr)]
    col = [nd for nd in col if mask[nd]]
    f2j = float(np.max(np.abs(un[col]))) if col else float('nan')
    bc = 0.0
    k1 = SSX.FIELDS.index('F1')
    for (f, nd), (kind, _) in solver.bc.items():
        if kind == 'f1eqf2':
            bc = max(bc, float(abs(un[k1 * nn + nd])))

    def ratio(gate, val):
        if val is None or not np.isfinite(val):
            return 0.0
        return gate / val if val > 0 else float('inf')
    margin = float(min(ratio(mp_gate, mp), ratio(F2J_MAX, f2j),
                       ratio(BC_MAX, bc)))
    return dict(maxPDE=mp, f2_axis=f2j, bc=bc, margin=margin,
                passed=bool(mp < mp_gate and f2j < F2J_MAX and bc < BC_MAX))


def mstr(m):
    return (f"maxPDE={m['maxPDE']:.4e} f2_axis={m['f2_axis']:.4e} "
            f"bc={m['bc']:.4e} margin={m['margin']:.4f} "
            f"passed={m['passed']}")


# ------------------------------------------- checkpoint on improvement
_CKPT_BEST = {}


def maybe_checkpoint(solver, x, m, tag):
    """Checkpoint EVERY margin improvement in every leg (atomic).
    Keyed by (G, grid shape) so improvements are tracked within the
    current solve context."""
    key = (round(float(solver.G), 10), solver.nn)
    cur = _CKPT_BEST.get(key, -1.0)
    if m['margin'] > cur:
        _CKPT_BEST[key] = m['margin']
        save_state(solver, x, CKPT)
        log(f"PROGRESS {tag}: checkpoint door2_ramp6_ckpt.npz "
            f"(G={solver.G:.7f}, {mstr(m)})")
        return True
    return False


# ------------------------------------------------------- Engine: Newton
# Damped Newton lifted verbatim from run_door2_assault_x3.py
# (engine_newton), parameterised only in max_steps / mp_gate / the
# feasibility bookkeeping (splu feasibility already proven: nnz
# 402,210, ~0.5 s per factorisation).
def engine_newton(solver, x0, tag, max_steps=STAGE_NEWTON_STEPS,
                  mp_gate=MP_GATE):
    x = x0.copy()
    m = metrics(solver, x, mp_gate)
    log(f"PROGRESS {tag}: seed metrics {mstr(m)}")
    maybe_checkpoint(solver, x, m, tag + ':seed')
    traj = [dict(step=0, alpha=None, **m)]
    if m['passed']:
        return x, m, traj, 'passed_at_seed'
    for step in range(1, max_steps + 1):
        res = solver.residual(x, w_fixed=W_FIXED)   # sets _last_args
        J = solver.jacobian(x, w_fixed=W_FIXED)
        log(f"PROGRESS {tag}: step {step} factorising (nnz={J.nnz}) ...")
        t0 = time.time()
        try:
            lu = spla.splu(J.tocsc())
        except MemoryError as e:
            log(f"PROGRESS {tag}: splu MemoryError -- Newton infeasible")
            return x, m, traj, 'splu_memory_error'
        except Exception as e:
            log(f"PROGRESS {tag}: splu failed: {type(e).__name__}: {e}")
            return x, m, traj, f'splu_error:{type(e).__name__}'
        dt = time.time() - t0
        log(f"PROGRESS {tag}: step {step} factorised in {dt:.1f}s "
            f"(L+U nnz={lu.L.nnz + lu.U.nnz})")
        try:
            dx = lu.solve(-res)
        except Exception as e:
            log(f"PROGRESS {tag}: lu.solve failed: {e}")
            return x, m, traj, 'lu_solve_error'
        del lu, J
        gc.collect()
        if not np.all(np.isfinite(dx)):
            log(f"PROGRESS {tag}: step {step} nonfinite Newton step; stop")
            traj.append(dict(step=step, alpha=None, stop='nonfinite_dx'))
            return x, m, traj, 'nonfinite_dx'
        accepted = None
        for alpha in ALPHAS:
            xn = x + alpha * dx
            mn = metrics(solver, xn, mp_gate)
            if np.isfinite(mn['margin']) and mn['margin'] > m['margin']:
                accepted = (alpha, xn, mn)
                break
        if accepted is None:
            log(f"PROGRESS {tag}: step {step} no alpha improved margin "
                f"({mstr(m)}); stop")
            traj.append(dict(step=step, alpha=None,
                             stop='no_alpha_improves', **m))
            return x, m, traj, 'no_alpha_improves'
        alpha, x, m = accepted
        log(f"PROGRESS {tag}: step {step} alpha={alpha} {mstr(m)}")
        traj.append(dict(step=step, alpha=alpha, **m))
        maybe_checkpoint(solver, x, m, f"{tag}:step{step}")
        if m['passed']:
            return x, m, traj, 'passed'
    return x, m, traj, 'max_steps'


# ---------------------------------------------------------- Engine: TRF
def bc_row_indices(solver):
    return np.array(sorted(
        SSX.FIELDS.index(f) * solver.nn + nd
        for (f, nd), (kind, _) in solver.bc.items()
        if kind == 'f1eqf2'), dtype=int)


_BC_IDX_CACHE = {}


def _bc_idx(solver):
    key = (solver.nn, solver.g.nr, solver.g.nx)
    if key not in _BC_IDX_CACHE:
        _BC_IDX_CACHE[key] = bc_row_indices(solver)
    return _BC_IDX_CACHE[key]


class _TargetStop(Exception):
    pass


def engine_trf(solver, x0, tag, max_nfev, mp_gate=MP_GATE):
    """Ramp5's TRF wrapper pattern with its BCx50 weighted objective
    (BC rows x50 in the residual/Jacobian handed to TRF ONLY; all
    tracked metrics on true unweighted residuals). Tracks the best
    state by worst-gate-margin, checkpointing every improvement,
    heartbeat >= 60 s, early stop when the gate set (priced at
    mp_gate) is passed."""
    from scipy.optimize import least_squares
    bc_idx = _bc_idx(solver)
    x_best = x0.copy()
    m_best = metrics(solver, x_best, mp_gate)
    maybe_checkpoint(solver, x_best, m_best, tag + ':seed')
    state = dict(nfev=0, last_log=time.time())
    holder = dict(x=x_best, m=m_best)

    def fun(xv):
        res = solver.residual(xv, w_fixed=W_FIXED)
        state['nfev'] += 1
        mm = metrics(solver, xv, mp_gate)
        if mm['margin'] > holder['m']['margin']:
            holder['x'] = xv.copy()
            holder['m'] = mm
            maybe_checkpoint(solver, xv, mm,
                             f"{tag}:eval{state['nfev']}")
        elif time.time() - state['last_log'] >= 60:
            log(f"PROGRESS {tag}: TRF heartbeat eval={state['nfev']} "
                f"{mstr(mm)} best_margin={holder['m']['margin']:.4f}")
            state['last_log'] = time.time()
        if holder['m']['passed']:
            raise _TargetStop()
        out = np.array(res, dtype=float, copy=True)
        out[bc_idx] *= BC_WEIGHT
        return out

    def jac(xv):
        solver.residual(xv, w_fixed=W_FIXED)
        J = solver.jacobian(xv, w_fixed=W_FIXED)
        scale = np.ones(J.shape[0])
        scale[bc_idx] = BC_WEIGHT
        return (_sps.diags(scale) @ J).tocsr()

    log(f"PROGRESS {tag}: TRF start max_nfev={max_nfev} "
        f"BC_WEIGHT={BC_WEIGHT} {mstr(m_best)}")
    stop = 'solver_returned'
    try:
        out = least_squares(fun, x0, jac=jac, method='trf',
                            x_scale='jac', tr_solver='lsmr',
                            ftol=1e-12, xtol=1e-12, gtol=1e-12,
                            max_nfev=max_nfev, verbose=0)
        nfev = int(out.nfev)
        mm = metrics(solver, out.x, mp_gate)
        if mm['margin'] > holder['m']['margin']:
            holder['x'] = out.x.copy()
            holder['m'] = mm
            maybe_checkpoint(solver, out.x, mm, tag + ':final')
    except _TargetStop:
        stop = 'passed'
        nfev = int(state['nfev'])
    except Exception as e:
        stop = f'trf_error:{type(e).__name__}'
        nfev = int(state['nfev'])
        log(f"PROGRESS {tag}: TRF raised {type(e).__name__}: {e}")
    gc.collect()
    log(f"PROGRESS {tag}: TRF done stop={stop} nfev={nfev} "
        f"{mstr(holder['m'])}")
    return holder['x'], holder['m'], nfev, stop


# --------------------------------------------------------- stage polish
def stage_polish(solver, x0, tag, mp_gate=MP_GATE,
                 newton_steps=STAGE_NEWTON_STEPS,
                 trf_nfev=STAGE_TRF_NFEV):
    """Ramp6 3-leg polish: (1) Newton; (2) TRF if not passed;
    (3) Newton from the better of the two. End state = best
    worst-gate-margin across all legs. Returns (x, m, info)."""
    legs = []
    x1, m1, traj1, stop1 = engine_newton(solver, x0, tag + '/newton1',
                                         max_steps=newton_steps,
                                         mp_gate=mp_gate)
    legs.append(dict(engine='newton', leg=1, stop=stop1,
                     n_steps=len([t for t in traj1
                                  if t.get('alpha') is not None]),
                     trajectory=traj1, final=m1))
    log(f"PROGRESS {tag}: leg1 NEWTON end stop={stop1} {mstr(m1)}")
    x_best, m_best, chosen = x1, m1, 'newton1'
    if not m1['passed']:
        x2, m2, nfev2, stop2 = engine_trf(solver, x1, tag + '/trf',
                                          trf_nfev, mp_gate=mp_gate)
        legs.append(dict(engine='trf', leg=2, stop=stop2, nfev=nfev2,
                         final=m2))
        log(f"PROGRESS {tag}: leg2 TRF end stop={stop2} {mstr(m2)}")
        if m2['margin'] > m_best['margin']:
            x_best, m_best, chosen = x2, m2, 'trf'
        x3, m3, traj3, stop3 = engine_newton(
            solver, x_best, tag + '/newton2', max_steps=newton_steps,
            mp_gate=mp_gate)
        legs.append(dict(engine='newton', leg=3, stop=stop3,
                         n_steps=len([t for t in traj3
                                      if t.get('alpha') is not None]),
                         trajectory=traj3, final=m3))
        log(f"PROGRESS {tag}: leg3 NEWTON end stop={stop3} {mstr(m3)}")
        if m3['margin'] > m_best['margin']:
            x_best, m_best, chosen = x3, m3, 'newton2'
    info = dict(legs=legs, engine_chosen=chosen, final=m_best)
    log(f"PROGRESS {tag}: polish end state from {chosen.upper()} "
        f"{mstr(m_best)}")
    return x_best, m_best, info


def record_stage(entry):
    RESULTS_OBJ['stages'].append(entry)
    save_results()
    log(f"PROGRESS stage_table: stage={entry.get('stage')} "
        f"attempt={entry.get('attempt')} G={entry.get('G'):.7f} "
        f"best_maxPDE={entry.get('best', {}).get('maxPDE'):.4e} "
        f"engine={entry.get('engine_chosen')} "
        f"verdict={entry.get('verdict')}")


def load_state(path):
    d = np.load(path)
    U = {f: np.array(d[f], dtype=float) for f in SSX.FIELDS}
    return pack(U)


def interp_state(U_src, r_src, x_src, g_dst):
    from scipy.interpolate import RegularGridInterpolator
    U = {}
    for f in SSX.FIELDS:
        itp = RegularGridInterpolator((r_src, x_src), U_src[f],
                                      bounds_error=False, fill_value=None)
        U[f] = itp((g_dst.RR, g_dst.XX))
    return U


# ---------------------------------------------------------------- reads
def run_reads(fine_path, res_fns, part_fns, fine_solver):
    log("PROGRESS reads: base-grid (72x29) pricing solve seeded by "
        "restriction from the fine G_B state; legs Newton<=30, "
        "TRF 1500 (BC-weighted), Newton<=30")
    g_b = SSX.GridX(*BASE)
    solver_b = SSX.SolverX(g_b, N_SPIN, G_B, res_fns, part_fns,
                           anchor_f0=None)
    d = np.load(fine_path)
    Ub = interp_state({f: np.array(d[f], dtype=float) for f in SSX.FIELDS},
                      np.array(d['r'], dtype=float),
                      np.array(d['x'], dtype=float), g_b)
    xb0 = pack(Ub)
    m0 = metrics(solver_b, xb0)
    log(f"PROGRESS reads: base seed {mstr(m0)}")
    xb, mb, infob = stage_polish(solver_b, xb0, 'reads_base',
                                 mp_gate=MP_GATE,
                                 newton_steps=BASE_NEWTON_STEPS,
                                 trf_nfev=BASE_TRF_NFEV)
    log(f"PROGRESS reads: base end {mstr(mb)}")
    if not mb['passed']:
        name = 'spin_sol_gb85_x3_ramp6_base_UNCONVERGED.npz'
        save_state(solver_b, xb, os.path.join(HERE, name))
        RESULTS_OBJ['reads'] = dict(status='PRICING-FAILED',
                                    base_metrics=mb, base_engines=infob,
                                    base_saved=name)
        RESULTS_OBJ['status'] = str(RESULTS_OBJ.get('status', '')) + \
            '+PRICING-FAILED'
        save_results()
        log("PROGRESS reads: PRICING-FAILED (base solve did not meet "
            "the 5e-3 stage gate); reads not run")
        del solver_b
        gc.collect()
        return
    base_name = 'spin_sol_gb85_x3_base.npz'
    base_path = os.path.join(HERE, base_name)
    save_state(solver_b, xb, base_path)
    del solver_b
    gc.collect()
    log(f"PROGRESS reads: base clean {mstr(mb)}; running "
        f"door2_reads_x3.py")
    out_path = os.path.join(HERE, 'door2_reads_results.json')
    cmd = [PY, os.path.join(HERE, 'door2_reads_x3.py'),
           '--fine', fine_path,
           '--base', base_path,
           '--out', out_path,
           '--current-out', os.path.join(
               HERE, 'spin_sol_gb85_x_current.npz'),
           '--G', repr(G_B)]
    with open(os.path.join(HERE, 'door2_ramp6_reads_stdout.log'),
              'a') as fh:
        rc = subprocess.call(cmd, stdout=fh, stderr=fh)
    rec = dict(script='door2_reads_x3.py', rc=int(rc), base=base_name,
               base_metrics=mb, base_engines=infob,
               out='door2_reads_results.json',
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


# ----------------------------------------------------------------- main
def main():
    log("PROGRESS door2_ramp6 start: NEWTON-LED continuation stages "
        "3..8, G_k = G_B*k/8 (G_B=0.0056214), w=0.85, n=1, grid "
        "104x41; stage gate weighted maxPDE<5e-3, f2<3e-2, bc<5e-3 "
        "(true unweighted residuals); seed = "
        "door2_stage2_assault_PASS.npz")
    t0 = time.time()
    res_fns, part_fns = SSX.lambdify_eqs(SSX.solve_exprs())
    log(f"PROGRESS ramp6: lambdify done in {time.time() - t0:.0f}s")
    save_results()
    g_fine = SSX.GridX(*FINE)

    def make_solver(G):
        return SSX.SolverX(g_fine, N_SPIN, G, res_fns, part_fns,
                           anchor_f0=None)

    x_clean = load_state(SEED_STAGE2)
    solver2 = make_solver(G_B * 2 / NSTAGE)
    m_seed = metrics(solver2, x_clean)
    del solver2
    gc.collect()
    log(f"PROGRESS stage2 (seed record): G={G_B * 2 / NSTAGE:.7f} "
        f"{mstr(m_seed)}")
    record_stage(dict(stage=2, attempt='seed-record',
                      G=G_B * 2 / NSTAGE, best=m_seed,
                      engine_chosen='newton(assault)',
                      verdict='advance'))
    G_prev = G_B * 2 / NSTAGE

    blocked = False
    for k in range(3, NSTAGE + 1):
        Gk = G_B * k / NSTAGE
        tag = f'stage{k}'
        solver = make_solver(Gk)
        xb, mb, info = stage_polish(solver, x_clean, tag)
        log(f"PROGRESS {tag}: G={Gk:.7f} end {mstr(mb)} "
            f"engine={info['engine_chosen']}")
        if mb['passed']:
            record_stage(dict(stage=k, attempt='primary', G=Gk,
                              best=mb, engines=info,
                              engine_chosen=info['engine_chosen'],
                              verdict='advance'))
            x_clean, G_prev = xb, Gk
            del solver
            gc.collect()
            continue
        if mb['maxPDE'] > RETRY_BAND_HI:
            record_stage(dict(stage=k, attempt='primary', G=Gk,
                              best=mb, engines=info,
                              engine_chosen=info['engine_chosen'],
                              verdict='blocked-above-retry-band'))
            save_state(solver, xb, os.path.join(HERE, FAILED_NAME))
            save_state(make_solver(G_prev), x_clean,
                       os.path.join(HERE, LASTCLEAN_NAME))
            RESULTS_OBJ.update(
                status='BLOCKED',
                blocked_reason=f'stage {k} ended at maxPDE '
                               f'{mb["maxPDE"]:.4e} > '
                               f'{RETRY_BAND_HI:.0e} at G={Gk:.7f}',
                failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
                failed_G=Gk, final_metrics=mb)
            save_results()
            log(f"PROGRESS BLOCKED: stage {k} maxPDE={mb['maxPDE']:.4e} "
                f"> {RETRY_BAND_HI:.0e}; saved {FAILED_NAME}")
            blocked = True
            del solver
            gc.collect()
            break
        # retryable failure: halved step, once
        record_stage(dict(stage=k, attempt='primary', G=Gk, best=mb,
                          engines=info,
                          engine_chosen=info['engine_chosen'],
                          verdict='retry-halved'))
        del solver
        gc.collect()
        Gm = 0.5 * (G_prev + Gk)
        log(f"PROGRESS {tag}: retry with halved step via midpoint "
            f"G={Gm:.7f}")
        solver_m = make_solver(Gm)
        xm, mm, infom = stage_polish(solver_m, x_clean, tag + '_mid')
        log(f"PROGRESS {tag}_mid: G={Gm:.7f} end {mstr(mm)} "
            f"engine={infom['engine_chosen']}")
        mid_ok = mm['passed']
        record_stage(dict(stage=k, attempt='midpoint', G=Gm, best=mm,
                          engines=infom,
                          engine_chosen=infom['engine_chosen'],
                          verdict='advance' if mid_ok
                                  else 'blocked-midpoint-failed'))
        del solver_m
        gc.collect()
        if not mid_ok:
            sm = make_solver(Gm)
            save_state(sm, xm, os.path.join(HERE, FAILED_NAME))
            save_state(sm, x_clean, os.path.join(HERE, LASTCLEAN_NAME))
            del sm
            RESULTS_OBJ.update(
                status='BLOCKED',
                blocked_reason=f'stage {k} halved-step midpoint '
                               f'G={Gm:.7f} failed its gate '
                               f'(maxPDE={mm["maxPDE"]:.4e})',
                failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
                failed_G=Gm, final_metrics=mm)
            save_results()
            log(f"PROGRESS BLOCKED: stage {k} midpoint failed; saved "
                f"{FAILED_NAME}")
            blocked = True
            break
        solver_r = make_solver(Gk)
        xr, mr, infor = stage_polish(solver_r, xm, tag + '_retry')
        log(f"PROGRESS {tag}_retry: G={Gk:.7f} end {mstr(mr)} "
            f"engine={infor['engine_chosen']}")
        ok_r = mr['passed']
        record_stage(dict(stage=k, attempt='retry', G=Gk, best=mr,
                          engines=infor,
                          engine_chosen=infor['engine_chosen'],
                          verdict='advance' if ok_r else 'blocked'))
        if not ok_r:
            save_state(solver_r, xr, os.path.join(HERE, FAILED_NAME))
            save_state(make_solver(Gm), xm,
                       os.path.join(HERE, LASTCLEAN_NAME))
            RESULTS_OBJ.update(
                status='BLOCKED',
                blocked_reason=f'stage {k} retry from midpoint failed '
                               f'its gate (maxPDE={mr["maxPDE"]:.4e}) '
                               f'at G={Gk:.7f}',
                failed_saved=FAILED_NAME, lastclean_saved=LASTCLEAN_NAME,
                failed_G=Gk, final_metrics=mr)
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
        log("DOOR2_RAMP6 COMPLETE (BLOCKED)")
        return 0

    # ---- FINAL polish at G_B toward the 1e-3 bar:
    # Newton (<=60) then TRF (4000, BC-weighted) then Newton (<=60);
    # end state by worst margin against the FINAL bar set.
    solver_f = make_solver(G_B)
    xf, mf, infof = stage_polish(solver_f, x_clean, 'final_GB',
                                 mp_gate=BAR,
                                 newton_steps=FINAL_NEWTON_STEPS,
                                 trf_nfev=FINAL_TRF_NFEV)
    log(f"PROGRESS final_GB: end {mstr(mf)} "
        f"engine={infof['engine_chosen']}")
    RESULTS_OBJ['final'] = dict(G=G_B, metrics=mf, engines=infof,
                                engine_chosen=infof['engine_chosen'])
    save_results()
    fine_path = None
    if mf['maxPDE'] < BAR:
        name = 'spin_sol_gb85_x3_CONVERGED.npz'
        fine_path = os.path.join(HERE, name)
        if os.path.exists(fine_path):
            log(f"PROGRESS CONVERGED: {name} already exists (landed "
                f"by the earlier ramp6 run); NOT overwritten, "
                f"reused for reads")
            RESULTS_OBJ['final']['converged_reuse_note'] = (
                'existing spin_sol_gb85_x3_CONVERGED.npz reused, '
                'not overwritten')
        else:
            save_state(solver_f, xf, fine_path)
        RESULTS_OBJ.update(status='CONVERGED', converged_file=name,
                           final_metrics=mf)
        save_results()
        log(f"PROGRESS CONVERGED: weighted maxPDE={mf['maxPDE']:.4e} "
            f"< {BAR:.0e}; saved {name}")
    elif mf['maxPDE'] <= MP_GATE and mf['f2_axis'] < F2J_MAX \
            and mf['bc'] < BC_MAX:
        name = 'spin_sol_gb85_x3_BEST.npz'
        fine_path = os.path.join(HERE, name)
        if not os.path.exists(fine_path):
            save_state(solver_f, xf, fine_path)
        RESULTS_OBJ.update(status='LANDED-ABOVE-BAR', best_file=name,
                           final_metrics=mf)
        save_results()
        log(f"PROGRESS LANDED-ABOVE-BAR: final polish ended at "
            f"maxPDE={mf['maxPDE']:.4e} in (1e-3, 5e-3] with f2_axis "
            f"and bc inside their gates; saved {name} (NOT called "
            f"converged)")
    else:
        name = 'spin_sol_gb85_x3_UNCONVERGED.npz'
        save_state(solver_f, xf, os.path.join(HERE, name))
        save_state(solver_f, x_clean, os.path.join(HERE, LASTCLEAN_NAME))
        RESULTS_OBJ.update(
            status='BLOCKED',
            blocked_reason='final polish end state outside the '
                           'CONVERGED and LANDED-ABOVE-BAR conditions',
            unconverged_file=name, lastclean_saved=LASTCLEAN_NAME,
            failed_G=G_B, final_metrics=mf)
        save_results()
        log(f"PROGRESS BLOCKED: final polish end {mstr(mf)}; saved "
            f"{name}")
        del solver_f
        gc.collect()
        log("DOOR2_RAMP6 COMPLETE (BLOCKED)")
        return 0
    del solver_f
    gc.collect()

    # ---- reads (CONVERGED or LANDED-ABOVE-BAR only)
    run_reads(fine_path, res_fns, part_fns, None)
    log("DOOR2_RAMP6 COMPLETE")
    return 0


if __name__ == '__main__':
    sys.exit(main())
