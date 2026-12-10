#!/usr/bin/env python
"""STAGE-2 ASSAULT -- Gate 2 spinning conversion, Door-2 commission, STTAZ.
Target: ONE state at G = 0.00140535 (G_B/4, stage 2) on SolverX3
(spin_solver_x3, grid 104x41, w=0.85, n=1) passing ALL THREE stage gates
on TRUE residuals (metric definitions copied verbatim from
run_door2_ramp5_x3.py):
  weighted maxPDE (SolverX.residual row_w-weighted, PDE rows) < 5e-3
  f2_axis_col_max (unweighted F2 PDE residual, axis column)   < 3e-2
  f1eqf2_bc_max   (unweighted F1=F2 axis BC rows)             < 5e-3
Selection metric everywhere: worst-gate-margin = min(gate/value).

ENGINE A -- DAMPED NEWTON (Yang-Mills T2 transfer,
CROSSMINE-ym-for-door2-2026-12-03.md): analytic sparse Jacobian from
SolverX.jacobian (row_w-weighted, same operator as the residual),
scipy.sparse.linalg.splu direct solve, refactorised every step,
backtracking alpha in {1,.5,.25,.1,.03,.01} accepting the first alpha
that improves the TRUE worst-gate-margin; <=30 steps per seed; stop a
seed when no alpha improves.

ENGINE B -- IRLS-TRF (only for seeds where A failed/infeasible):
scipy least_squares TRF passes of 250 evals (ramp5 wrapper pattern:
x_scale='jac', tr_solver='lsmr', ftol/xtol/gtol=1e-12). Between passes
per-row multipliers are rebuilt from the current state's UNWEIGHTED
residuals: mult_row = clip(|r_row| / target_row, 1, 100), and the
residual/Jacobian handed to TRF is solver.residual/solver.jacobian
(row_w-weighted, as ramp5) with BC (f1eqf2) rows additionally x50 base
and every row x mult_row.
IRLS TARGET MAPPING (stated per spec): a PDE row i contributes
row_w_i * |r_i| to the weighted maxPDE, so its unweighted-residual
target for the 5e-3 gate is target_i = 5e-3 / row_w_i. F2 axis-column
PDE rows (j = nx-1, PDE-masked) use their own gate: target_i =
3e-2 / row_w_i. f1eqf2 BC rows have row_w = 1 and gate 5e-3:
target = 5e-3. All other BC rows (dir/neu_r, row_w = 1): target 5e-3.
<= 8 passes per seed.

SEEDS (all field configurations loaded and run at G = G_B/4):
 (a) door2_x3diag_best.npz (f2 1.17e-2 / bc 7.7e-3, masked maxPDE
     6.0e-3 -- its UNMASKED weighted maxPDE is dominated by the
     PH/KG corner row (i=1,j=40) the diagnostic masked out).
 (b) door2_ramp5_ckpt.npz fields. NOTE: ramp5's stage-2 primary best
     state was never saved to a dedicated file (its checkpoint was
     overwritten by the stage2_mid attempt that died in the runtime
     restart); the surviving ramp5 ckpt holds the midpoint fields
     (G=0.0010540125, margin 0.659 at that G). Used as seed fields at
     G_B/4, metrics re-evaluated at the target G.
 (c) door2_ramp3_ckpt_RUN1-stage2best.npz (maxPDE 6.06e-3; three
     metrics evaluated first here).

Checkpoints: door2_assault_ckpt.npz (atomic) on every global margin
improvement. PASS -> door2_stage2_assault_PASS.npz and stop.
No PASS -> best state door2_assault_best_UNPASSED.npz + full table in
door2_assault_results.json. Gates unchanged; no verdicts beyond
PASS/not per the stage gate. Judged files never overwritten.
"""
import os, sys, time, json, gc, warnings
warnings.filterwarnings('ignore')
import numpy as np
import scipy.sparse as _sps
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
import spin_solver_x3 as SSX

G_B = 0.0056214
G_TARGET = 0.00140535            # G_B/4 exactly as recorded
W_FIXED = 0.85
N_SPIN = 1
FINE = (104, 41)
MP_GATE = 5e-3
BC_MAX = 5e-3
F2J_MAX = 3e-2
BC_WEIGHT = 50.0
ALPHAS = [1.0, 0.5, 0.25, 0.1, 0.03, 0.01]
NEWTON_MAX_STEPS = 30
IRLS_PASSES = 8
IRLS_NFEV = 250

LOG = os.path.join(HERE, 'door2_assault_x.log')
RESULTS = os.path.join(HERE, 'door2_assault_results.json')
CKPT = os.path.join(HERE, 'door2_assault_ckpt.npz')
PASS_NAME = 'door2_stage2_assault_PASS.npz'
UNPASSED_NAME = 'door2_assault_best_UNPASSED.npz'

SEEDS = [
    ('a_x3diag', 'door2_x3diag_best.npz'),
    ('b_ramp5ckpt', 'door2_ramp5_ckpt.npz'),
    ('c_ramp3run1', 'door2_ramp3_ckpt_RUN1-stage2best.npz'),
]

RESULTS_OBJ = {
    'driver': 'run_door2_assault_x3.py',
    'target': dict(G=G_TARGET, G_B=G_B, w=W_FIXED, n=N_SPIN,
                   grid='104x41',
                   gates=dict(weighted_maxPDE=MP_GATE,
                              f2_axis_col_max=F2J_MAX,
                              f1eqf2_bc_max=BC_MAX)),
    'seed_b_note': ("ramp5 stage-2 primary best state was not saved to a "
                    "dedicated file (checkpoint overwritten by stage2_mid); "
                    "seed (b) = surviving ramp5 ckpt fields (midpoint, "
                    "G=0.0010540125) run at G_B/4"),
    'irls_target_mapping': ("PDE row i: target=gate/row_w_i (gate 5e-3; "
                            "F2 axis-column PDE rows gate 3e-2); f1eqf2 BC "
                            "rows and other BC rows: target 5e-3 (row_w=1); "
                            "mult=clip(|r_unweighted|/target,1,100); BC rows "
                            "additionally x50 base, as ramp5"),
    'splu_feasibility': None,
    'seeds': [],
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


# ------------------------------------------------------------- metrics
def metrics(solver, x):
    """Verbatim ramp5 definitions: weighted maxPDE over PDE rows;
    unweighted f2 axis column and f1eqf2 BC from _last_res_unweighted."""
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
    margin = float(min(ratio(MP_GATE, mp), ratio(F2J_MAX, f2j),
                       ratio(BC_MAX, bc)))
    return dict(maxPDE=mp, f2_axis=f2j, bc=bc, margin=margin,
                passed=bool(mp < MP_GATE and f2j < F2J_MAX and bc < BC_MAX))


def mstr(m):
    return (f"maxPDE={m['maxPDE']:.4e} f2_axis={m['f2_axis']:.4e} "
            f"bc={m['bc']:.4e} margin={m['margin']:.4f} "
            f"passed={m['passed']}")


GLOBAL = dict(margin=-1.0, x=None, tag=None)


def maybe_checkpoint(solver, x, m, tag):
    if m['margin'] > GLOBAL['margin']:
        GLOBAL.update(margin=m['margin'], x=x.copy(), tag=tag)
        save_state(solver, x, CKPT)
        log(f"PROGRESS {tag}: checkpoint door2_assault_ckpt.npz "
            f"({mstr(m)})")
        return True
    return False


def mem_available_mb():
    try:
        with open('/proc/meminfo') as fh:
            for line in fh:
                if line.startswith('MemAvailable'):
                    return int(line.split()[1]) / 1024.0
    except Exception:
        pass
    return -1.0


# ------------------------------------------------------- Engine A: Newton
def engine_newton(solver, x0, seed_name, feas):
    tag = f"{seed_name}/newton"
    x = x0.copy()
    m = metrics(solver, x)
    log(f"PROGRESS {tag}: seed metrics {mstr(m)}")
    maybe_checkpoint(solver, x, m, tag + ':seed')
    traj = [dict(step=0, alpha=None, **m)]
    if m['passed']:
        return x, m, traj, 'passed_at_seed'
    for step in range(1, NEWTON_MAX_STEPS + 1):
        res = solver.residual(x, w_fixed=W_FIXED)   # sets _last_args
        J = solver.jacobian(x, w_fixed=W_FIXED)
        if step == 1 and feas['nnz'] is None:
            feas['nnz'] = int(J.nnz)
            feas['mem_avail_MB_before_first_splu'] = mem_available_mb()
            log(f"PROGRESS {tag}: JACOBIAN nnz={J.nnz} shape={J.shape} "
                f"MemAvailable={feas['mem_avail_MB_before_first_splu']:.0f} MB "
                f"before first factorisation")
            save_results()
        log(f"PROGRESS {tag}: step {step} factorising (nnz={J.nnz}) ...")
        t0 = time.time()
        try:
            lu = spla.splu(J.tocsc())
        except MemoryError as e:
            feas['feasible'] = False
            feas['error'] = f"MemoryError: {e}"
            log(f"PROGRESS {tag}: splu MemoryError -- Engine A infeasible")
            return x, m, traj, 'splu_memory_error'
        except Exception as e:
            log(f"PROGRESS {tag}: splu failed: {type(e).__name__}: {e}")
            return x, m, traj, f'splu_error:{type(e).__name__}'
        dt = time.time() - t0
        if step == 1:
            feas['feasible'] = True
            feas['first_splu_s'] = dt
            feas['L_nnz'] = int(lu.L.nnz)
            feas['U_nnz'] = int(lu.U.nnz)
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
            log(f"PROGRESS {tag}: step {step} nonfinite Newton step; stop seed")
            traj.append(dict(step=step, alpha=None, stop='nonfinite_dx'))
            return x, m, traj, 'nonfinite_dx'
        accepted = None
        for alpha in ALPHAS:
            xn = x + alpha * dx
            mn = metrics(solver, xn)
            if np.isfinite(mn['margin']) and mn['margin'] > m['margin']:
                accepted = (alpha, xn, mn)
                break
        if accepted is None:
            log(f"PROGRESS {tag}: step {step} no alpha improved margin "
                f"({mstr(m)}); stop seed")
            traj.append(dict(step=step, alpha=None, stop='no_alpha_improves',
                             **m))
            return x, m, traj, 'no_alpha_improves'
        alpha, x, m = accepted
        log(f"PROGRESS {tag}: step {step} alpha={alpha} {mstr(m)}")
        traj.append(dict(step=step, alpha=alpha, **m))
        maybe_checkpoint(solver, x, m, f"{tag}:step{step}")
        save_results()
        if m['passed']:
            return x, m, traj, 'passed'
    return x, m, traj, 'max_steps'


# --------------------------------------------------------- Engine B: IRLS
def bc_row_indices(solver):
    return np.array(sorted(
        SSX.FIELDS.index(f) * solver.nn + nd
        for (f, nd), (kind, _) in solver.bc.items()
        if kind == 'f1eqf2'), dtype=int)


def row_targets(solver):
    """Per-row unweighted-residual targets per the header mapping."""
    solver.residual(np.zeros(solver.nunk), w_fixed=W_FIXED)  # set mask
    mask = solver._pde_mask.copy()
    rw = solver.row_w
    tgt = np.full(solver.nunk, BC_MAX)
    pde = np.where(mask)[0]
    tgt[pde] = MP_GATE / rw[pde]
    nn, nx = solver.nn, solver.g.nx
    k2 = SSX.FIELDS.index('F2')
    for i in range(solver.g.nr):
        nd = k2 * nn + solver.node(i, nx - 1)
        if mask[nd]:
            tgt[nd] = F2J_MAX / rw[nd]
    return tgt


def engine_irls(solver, x0, seed_name):
    from scipy.optimize import least_squares
    tag = f"{seed_name}/irls"
    bc_idx = bc_row_indices(solver)
    tgt = row_targets(solver)
    x_best = x0.copy()
    m_best = metrics(solver, x_best)
    maybe_checkpoint(solver, x_best, m_best, tag + ':seed')
    passes = []
    mult = np.ones(solver.nunk)
    for p in range(1, IRLS_PASSES + 1):
        # rebuild multipliers from current best state's unweighted res
        solver.residual(x_best, w_fixed=W_FIXED)
        un = np.abs(solver._last_res_unweighted)
        mult = np.clip(un / tgt, 1.0, 100.0)
        base = np.ones(solver.nunk)
        base[bc_idx] = BC_WEIGHT
        tot = base * mult
        state = dict(nfev=0, last_log=time.time())

        def fun(xv):
            res = solver.residual(xv, w_fixed=W_FIXED)
            state['nfev'] += 1
            mm = metrics(solver, xv)
            if mm['margin'] > m_best_holder[0]['margin']:
                m_best_holder[0] = mm
                x_best_holder[0] = xv.copy()
                maybe_checkpoint(solver, xv, mm,
                                 f"{tag}:pass{p}:eval{state['nfev']}")
            elif time.time() - state['last_log'] >= 60:
                log(f"PROGRESS {tag}: pass {p} heartbeat "
                    f"eval={state['nfev']} {mstr(mm)}")
                state['last_log'] = time.time()
            return res * tot

        def jac(xv):
            solver.residual(xv, w_fixed=W_FIXED)
            J = solver.jacobian(xv, w_fixed=W_FIXED)
            return (_sps.diags(tot) @ J).tocsr()

        m_best_holder = [m_best]
        x_best_holder = [x_best]
        log(f"PROGRESS {tag}: pass {p}/{IRLS_PASSES} TRF start "
            f"max_nfev={IRLS_NFEV} mult_max={mult.max():.1f} {mstr(m_best)}")
        try:
            out = least_squares(fun, x_best, jac=jac, method='trf',
                                x_scale='jac', tr_solver='lsmr',
                                ftol=1e-12, xtol=1e-12, gtol=1e-12,
                                max_nfev=IRLS_NFEV, verbose=0)
            nfev = int(out.nfev)
        except Exception as e:
            log(f"PROGRESS {tag}: pass {p} TRF raised "
                f"{type(e).__name__}: {e}")
            nfev = state['nfev']
        x_best, m_best = x_best_holder[0], m_best_holder[0]
        passes.append(dict(pass_=p, nfev=nfev, mult_max=float(mult.max()),
                           **m_best))
        log(f"PROGRESS {tag}: pass {p} done nfev={nfev} {mstr(m_best)}")
        save_results()
        if m_best['passed']:
            return x_best, m_best, passes, 'passed'
    return x_best, m_best, passes, 'max_passes'


def load_seed(fname):
    d = np.load(os.path.join(HERE, fname))
    U = {f: np.array(d[f], dtype=float) for f in SSX.FIELDS}
    return pack(U)


def main():
    log("PROGRESS door2_assault start: Engine A damped Newton (splu) + "
        "Engine B IRLS-TRF fallback; G=0.00140535 (G_B/4), w=0.85, n=1, "
        "grid 104x41; gates weighted maxPDE<5e-3, f2<3e-2, bc<5e-3")
    t0 = time.time()
    res_fns, part_fns = SSX.lambdify_eqs(SSX.solve_exprs())
    log(f"PROGRESS assault: lambdify done in {time.time() - t0:.0f}s")
    g = SSX.GridX(*FINE)
    solver = SSX.SolverX(g, N_SPIN, G_TARGET, res_fns, part_fns,
                         anchor_f0=None)
    feas = dict(nnz=None, feasible=None)
    RESULTS_OBJ['splu_feasibility'] = feas
    save_results()

    # PHASE ORDER (revised in-run, run1 evidence filed in
    # door2_assault_results_run1.json / door2_assault_x_run1.log):
    # Engine A costs ~1 s/step while Engine B costs ~5 s/eval, and
    # run1's IRLS on seed (a) crawled (maxPDE 5.83 -> 3.18 in 62 evals)
    # while blocking the fast Newton tests of seeds (b)/(c). So:
    # Engine A on ALL seeds first (in seed order), then Engine B as
    # fallback for the seeds where A failed (in seed order, each
    # starting from that seed's Newton end state). Engines, gates,
    # budgets and PASS rule unchanged.
    RESULTS_OBJ['phase_order_note'] = (
        "Run2: Engine A on all seeds first, then Engine B per failed "
        "seed (run1 did A+B per seed; its IRLS-a crawl blocked the "
        "fast Newton tests of seeds b/c). Run1 record preserved in "
        "door2_assault_results_run1.json and door2_assault_x_run1.log.")
    passed = None
    pending_b = []
    for seed_name, fname in SEEDS:
        x0 = load_seed(fname)
        entry = dict(seed=seed_name, file=fname, engines={})
        RESULTS_OBJ['seeds'].append(entry)
        m0 = metrics(solver, x0)
        entry['seed_metrics'] = m0
        log(f"PROGRESS {seed_name}: seed {fname} at G={G_TARGET}: "
            f"{mstr(m0)}")
        maybe_checkpoint(solver, x0, m0, seed_name + ':seed')
        # ---- Engine A
        if feas['feasible'] is not False:
            xa, ma, traj, stopa = engine_newton(solver, x0, seed_name, feas)
            entry['engines']['newton'] = dict(stop=stopa, trajectory=traj,
                                              final=ma)
            save_results()
            if ma['passed']:
                passed = (seed_name, 'newton', xa, ma)
                break
        else:
            entry['engines']['newton'] = dict(stop='skipped_infeasible')
            xa, ma = x0, m0
        pending_b.append((seed_name, entry, xa))
    if not passed:
        for seed_name, entry, xa in pending_b:
            # ---- Engine B (seeds where A failed)
            xb, mb, passes, stopb = engine_irls(solver, xa, seed_name)
            entry['engines']['irls'] = dict(stop=stopb, passes=passes,
                                            final=mb)
            save_results()
            if mb['passed']:
                passed = (seed_name, 'irls', xb, mb)
                break

    if passed:
        seed_name, eng, xp, mp_ = passed
        save_state(solver, xp, os.path.join(HERE, PASS_NAME))
        RESULTS_OBJ.update(status='PASS', passed=dict(
            seed=seed_name, engine=eng, file=PASS_NAME, metrics=mp_))
        log(f"PROGRESS assault: PASS seed={seed_name} engine={eng} "
            f"{mstr(mp_)} -> {PASS_NAME}")
    else:
        if GLOBAL['x'] is not None:
            save_state(solver, GLOBAL['x'],
                       os.path.join(HERE, UNPASSED_NAME))
        RESULTS_OBJ.update(status='not_passed',
                           best=dict(tag=GLOBAL['tag'],
                                     margin=GLOBAL['margin'],
                                     file=UNPASSED_NAME))
        log(f"PROGRESS assault: NO PASS; best margin={GLOBAL['margin']:.4f} "
            f"({GLOBAL['tag']}) -> {UNPASSED_NAME}")
    save_results()
    log("PROGRESS assault: done")
    return 0


if __name__ == '__main__':
    sys.exit(main())
