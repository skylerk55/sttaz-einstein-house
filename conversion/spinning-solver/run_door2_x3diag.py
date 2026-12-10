"""X3 POLISH DIAGNOSTIC -- Gate 2 spinning conversion, Door-2, STTAZ.

DIAGNOSTIC ONLY: the x3 fork is NOT gate-licensed; no number from
this pass counts as licensed science. It decides whether the full
x3 licence chain is worth building.

Question (from DIAGNOSIS-x3-mesh-2026-12-03.md caveat): Step 0's
interpolation test could not distinguish
  (i)  a coarse-mesh discrete artefact (true branch smooth; the
       coarse solve's axis column is simply wrong), from
  (ii) a genuine sub-grid continuum layer.
The distinguishing experiment is an actual SOLVE on x3. This driver
seeds from ramp2's G_B/4 state interpolated onto x3 (step0_x3.py's
interpolation, replicated) and runs a TRF polish on SolverX3 at
G = G_B/4 = 0.00140535, w = 0.85 pinned, n = 1.

CORNER MASK (diagnostic ONLY, stated in every output): the PH/KG
row at the inner axis corner (i=1, j=40) -- where 1/(r^2(1-x^2))
amplifies interpolation error ~2.8e4x -- is masked out of the
weighted maxPDE AND out of the TRF objective (its residual and
Jacobian rows are zeroed), so the polish does not chase the known
interpolation artifact. The F2/E33 column metrics are unaffected
by this mask (different field / rows).

Decision readings (reported, no verdicts beyond them):
  axis-col F2 max < 1e-2 AND masked maxPDE < 5e-3  -> case (i)
  axis-col F2 max stalls in 3-4.5e-2 while the rest polishes
                                                   -> case (ii)

Engine: scipy least_squares method='trf', x_scale='jac',
tr_solver='lsmr', analytic Jacobian (wrapper pattern replicated
from run_door2_trfcont_x.py, adapted to spin_solver_x3),
max_nfev=800. Checkpoint (atomic) to door2_x3diag_ckpt.npz on
every improvement of the corner-masked weighted maxPDE;
heartbeat >=60 s to door2_x3diag.log; trajectory in
door2_x3diag_results.json; final best in door2_x3diag_best.npz.
"""
import gc, json, os, sys, time, warnings
import numpy as np
warnings.filterwarnings('ignore'); np.seterr(all='ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); os.chdir(HERE)
import spin_solver_x3 as SSX
import spin_solver_x2 as SSX2

G = 0.00140535; W_FIXED = 0.85; N_SPIN = 1; MAX_NFEV = 800
LOG = os.path.join(HERE, 'door2_x3diag.log')
RESULTS = os.path.join(HERE, 'door2_x3diag_results.json')
CKPT = os.path.join(HERE, 'door2_x3diag_ckpt.npz')
SEED_OUT = os.path.join(HERE, 'door2_x3diag_seed.npz')
BEST_OUT = os.path.join(HERE, 'door2_x3diag_best.npz')
SRC = os.path.join(HERE, 'door2_ramp2_failed_UNCONVERGED.npz')
MASK_NOTE = ("CORNER MASK (diagnostic only): PH/KG row at (i=1,j=40) "
             "masked out of weighted maxPDE and TRF objective")

def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, 'a') as fh: fh.write(line + '\n')

def atomic_json(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh: json.dump(obj, fh, indent=1)
    os.replace(tmp, path)

def atomic_npz(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)

def pack(U): return np.concatenate([U[f].ravel() for f in SSX.FIELDS])
def unpack(solver, x):
    nn = solver.nn
    return {f: x[k*nn:(k+1)*nn].reshape(solver.g.nr, solver.g.nx)
            for k, f in enumerate(SSX.FIELDS)}

# corner-masked row index (PH field, node(1,40)), set after solver build
MASK_IDX = None

def metrics(solver, x):
    """Compute (from a fresh residual eval): corner-masked weighted
    maxPDE, F2 axis-col (j=40) max, F2 next-col (j=39) max, F1=F2 BC max.
    All F2 metrics unweighted, PDE rows only."""
    res = solver.residual(x, w_fixed=W_FIXED)
    un = solver._last_res_unweighted
    mask = solver._pde_mask.copy()
    if MASK_IDX is not None: mask[MASK_IDX] = False
    wmax = float(np.max(np.abs(res[mask])))
    nn, nx_ = solver.nn, solver.g.nx
    k2 = SSX.FIELDS.index('F2')
    out = dict(weighted_maxPDE_masked=wmax)
    for jj, key in ((nx_-1, 'f2_axis_col_j40'), (nx_-2, 'f2_next_col_j39')):
        col = [k2*nn + solver.node(i, jj) for i in range(solver.g.nr)]
        col = [nd for nd in col if solver._pde_mask[nd]]
        out[key] = float(np.max(np.abs(un[col]))) if col else float('nan')
    k1 = SSX.FIELDS.index('F1'); bc = 0.0
    for (f_, nd), (kind, _) in solver.bc.items():
        if kind == 'f1eqf2':
            bc = max(bc, float(abs(un[k1*nn + nd])))
    out['f1eqf2_bc_max'] = bc
    return out

def main():
    global MASK_IDX
    log("PROGRESS x3diag start: DIAGNOSTIC ONLY (x3 not gate-licensed); "
        f"TRF polish on SolverX3 104x41 at G={G} (G_B/4), w={W_FIXED}, n=1, "
        f"max_nfev={MAX_NFEV}; {MASK_NOTE}")
    t0 = time.time()
    res_fns, part_fns = SSX.lambdify_eqs(SSX.solve_exprs())
    log(f"PROGRESS x3diag: lambdify done in {time.time()-t0:.0f}s")
    g3 = SSX.GridX(104, 41)
    solver = SSX.SolverX(g3, N_SPIN, G, res_fns, part_fns, anchor_f0=None)
    MASK_IDX = SSX.FIELDS.index('PH')*solver.nn + solver.node(1, 40)
    log(f"PROGRESS x3diag: corner mask row index={MASK_IDX} "
        f"(PH, i=1, j=40, r={g3.r[1]:.4f}, x={g3.x[40]:.5f}); {MASK_NOTE}")

    # ---- seed: replicate step0_x3.py interpolation
    from scipy.interpolate import RegularGridInterpolator
    d = np.load(SRC)
    U2 = {f: np.array(d[f], dtype=float) for f in SSX2.FIELDS}
    r2 = np.array(d['r'], dtype=float); x2 = np.array(d['x'], dtype=float)
    U3 = {}
    for f in SSX.FIELDS:
        itp = RegularGridInterpolator((r2, x2), U2[f], bounds_error=False, fill_value=None)
        U3[f] = itp((g3.RR, g3.XX))
    atomic_npz(SEED_OUT, r=g3.r, x=g3.x, w=np.array(W_FIXED), G=np.array(G), **U3)
    x_seed = pack(U3)
    m0 = metrics(solver, x_seed)
    log(f"PROGRESS x3diag SEED saved door2_x3diag_seed.npz: "
        f"masked_maxPDE={m0['weighted_maxPDE_masked']:.4e} "
        f"f2_axis_j40={m0['f2_axis_col_j40']:.4e} "
        f"f2_next_j39={m0['f2_next_col_j39']:.4e} "
        f"bc={m0['f1eqf2_bc_max']:.4e}; {MASK_NOTE}")
    results = dict(diagnostic_only=True, licensed=False,
                   note="x3 fork NOT gate-licensed; diagnostic only. " + MASK_NOTE,
                   G=G, w=W_FIXED, n=N_SPIN, grid=[104, 41], max_nfev=MAX_NFEV,
                   seed_file='door2_x3diag_seed.npz', seed_metrics=m0,
                   started=time.strftime('%Y-%m-%d %H:%M:%S'), trajectory=[])
    atomic_json(RESULTS, results)

    # ---- TRF polish (wrapper pattern from run_door2_trfcont_x.py)
    from scipy.optimize import least_squares
    state = dict(best=m0['weighted_maxPDE_masked'], x_best=x_seed.copy(),
                 nfev=0, last_log=time.time())
    traj = [dict(eval=0, **m0)]; results['trajectory'] = traj
    atomic_json(RESULTS, results)

    def checkpoint(xv, tag):
        U = unpack(solver, xv)
        atomic_npz(CKPT, r=g3.r, x=g3.x, w=np.array(W_FIXED), G=np.array(G), **U)
        log(f"PROGRESS {tag}: checkpoint door2_x3diag_ckpt.npz; {MASK_NOTE}")

    def fun(xv):
        res = solver.residual(xv, w_fixed=W_FIXED)
        un = solver._last_res_unweighted; pmask = solver._pde_mask
        mmask = pmask.copy(); mmask[MASK_IDX] = False
        mp = float(np.max(np.abs(res[mmask])))
        state['nfev'] += 1
        if mp < state['best']:
            # full metrics need a fresh eval bookkeeping; reuse current un/mask
            nn, nx_ = solver.nn, solver.g.nx; k2 = SSX.FIELDS.index('F2')
            met = dict(weighted_maxPDE_masked=mp)
            for jj, key in ((nx_-1, 'f2_axis_col_j40'), (nx_-2, 'f2_next_col_j39')):
                col = [k2*nn + solver.node(i, jj) for i in range(solver.g.nr)]
                col = [nd for nd in col if pmask[nd]]
                met[key] = float(np.max(np.abs(un[col]))) if col else float('nan')
            k1 = SSX.FIELDS.index('F1'); bc = 0.0
            for (f_, nd), (kind, _) in solver.bc.items():
                if kind == 'f1eqf2': bc = max(bc, float(abs(un[k1*nn+nd])))
            met['f1eqf2_bc_max'] = bc
            state['best'] = mp; state['x_best'] = xv.copy()
            checkpoint(xv, 'x3diag')
            log(f"PROGRESS x3diag: TRF eval={state['nfev']} masked_maxPDE={mp:.4e} "
                f"f2_axis_j40={met['f2_axis_col_j40']:.4e} f2_next_j39={met['f2_next_col_j39']:.4e} "
                f"bc={met['f1eqf2_bc_max']:.4e} (new best, checkpointed); {MASK_NOTE}")
            traj.append(dict(eval=int(state['nfev']), **met))
            results['trajectory'] = traj; results['best'] = dict(met)
            atomic_json(RESULTS, results)
            state['last_log'] = time.time()
        elif time.time() - state['last_log'] >= 60:
            log(f"PROGRESS x3diag: TRF heartbeat eval={state['nfev']} "
                f"masked_maxPDE={mp:.4e} best={state['best']:.4e}; {MASK_NOTE}")
            state['last_log'] = time.time()
            results['nfev'] = int(state['nfev']); atomic_json(RESULTS, results)
        out = res.copy(); out[MASK_IDX] = 0.0
        return out

    def jac(xv):
        solver.residual(xv, w_fixed=W_FIXED)
        J = solver.jacobian(xv, w_fixed=W_FIXED).tolil()
        J[MASK_IDX, :] = 0.0
        return J.tocsr()

    log(f"PROGRESS x3diag: TRF start masked_maxPDE={state['best']:.4e}; {MASK_NOTE}")
    out = None; stop = 'solver_returned'
    try:
        out = least_squares(fun, x_seed, jac=jac, method='trf', x_scale='jac',
                            tr_solver='lsmr', ftol=1e-12, xtol=1e-12, gtol=1e-12,
                            max_nfev=MAX_NFEV, verbose=0)
    except Exception as e:
        stop = f'exception: {type(e).__name__}: {e}'
        log(f"PROGRESS x3diag: TRF raised {stop}")
    gc.collect()
    # final metrics on best
    mb = metrics(solver, state['x_best'])
    U = unpack(solver, state['x_best'])
    atomic_npz(BEST_OUT, r=g3.r, x=g3.x, w=np.array(W_FIXED), G=np.array(G), **U)
    case = 'undetermined'
    if mb['f2_axis_col_j40'] < 1e-2 and mb['weighted_maxPDE_masked'] < 5e-3:
        case = '(i) resolution was the wall; fine operator can represent branch; x3 licence chain justified'
    elif 3e-2 <= mb['f2_axis_col_j40'] <= 4.5e-2:
        case = '(ii) axis column stalled in 3-4.5e-2 band; genuine sub-grid layer indicated (blocker real) -- check trajectory for whether rest polished'
    results.update(status='COMPLETE', stop_reason=stop,
                   nfev=int(state['nfev']) if out is None else int(out.nfev),
                   solver_status=(str(out.status) if out is not None else None),
                   solver_message=(str(out.message) if out is not None else None),
                   best_metrics=mb, best_file='door2_x3diag_best.npz',
                   decision_reading=case,
                   finished=time.strftime('%Y-%m-%d %H:%M:%S'))
    atomic_json(RESULTS, results)
    log(f"PROGRESS x3diag DONE stop={stop} nfev={results['nfev']} "
        f"masked_maxPDE={mb['weighted_maxPDE_masked']:.4e} "
        f"f2_axis_j40={mb['f2_axis_col_j40']:.4e} f2_next_j39={mb['f2_next_col_j39']:.4e} "
        f"bc={mb['f1eqf2_bc_max']:.4e}; decision_reading={case}; {MASK_NOTE}")
    log("X3DIAG COMPLETE (DIAGNOSTIC ONLY)")
    return 0

if __name__ == '__main__':
    sys.exit(main())
