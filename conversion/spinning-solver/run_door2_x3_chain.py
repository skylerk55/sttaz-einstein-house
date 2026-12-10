"""Door-2 x3 LICENCE chain (Gate 2 spinning conversion, STTAZ).

Replicates run_door2_x2_chain.py's structure on the spin_solver_x3
fork (graded x mesh, exponent 1.5; DIAGNOSIS-x3-mesh-2026-12-03.md
+ the bounded x3 TRF polish in door2_x3diag_results.json: axis-
column F2 max 3.885e-2 -> 1.170e-2, next column 8.19e-3, masked
maxPDE 6.02e-3 still descending at the cap -- the fine operator
CAN represent the branch). Fail-closed between steps:

  STEP 1 PRE-GATE: subprocess check_transform_x3.py; anchor-A
          residuals must sit at truncation level; any body
          residual > 0.1 (the script's O(1) flag) or non-finite
          => STOP.
  STEP 2 REDUCTION GATE: subprocess run_gate_x3.py (identical
          anchors/grammar to the x2 gate; grids base 72x29 /
          fine 104x41, the coarser/finer members of the x3
          grading family) -> gate_results_x3.json. PASS required.
  STEP 3 FLAT RE-CHECK: judged theta flat member
          (spin_sol_flat85.npz) interpolated onto the x3 fine
          grid (104x41); reads Q (target 996.75), J = nQ; polish
          chain LM -> block-Krylov -> Newton as in the x2 chain;
          save spin_sol_flat85_x3.npz; weighted maxPDE reported
          honestly (x2's floor was 6.2764e-3). Identity band 2%.
  STEP 4 RAMP: run_door2_ramp_x3.main() -- clean ramp on x3 from
          the Step-3 flat member, ladder G_B*k/8, per-stage TRF
          max_nfev=1500, stage gate weighted maxPDE < 5e-3 AND
          f2_axis_col_max (j = nx-1) < 3e-2 AND f1eqf2_bc_max
          < 5e-3, halved-step retry once per stage, final G_B
          polish max_nfev=4000 toward < 1e-3. NO corner masking.
  STEP 5 READS (only on a saved G_B state; executed inside the
          ramp module's run_reads, mirrored here): base-grid
          pricing solve ON X3 at nr=72, nx=29 graded, exponent
          1.5 (the coarser member of the same grading family --
          stated choice), seeded by restriction from the fine
          state, TRF max_nfev=1500, stage gate 5e-3 (fail =>
          PRICING-FAILED); then subprocess door2_reads_x3.py
          --fine <state> --base <base> --out
          door2_reads_results.json --current-out
          spin_sol_gb85_x_current.npz --G 0.0056214. NOTE: the
          current-export file is keyed by module -- the x3 fork
          writes the same spin_sol_gb85_x_current.npz name as
          the x/x2 forks; whichever system ran last owns it.

Log: door2_x3_x.log (timestamped PROGRESS lines; the ramp
module logs into the same file). Results: door2_x3_results.json,
updated per step. No verdicts beyond the section-5 gate grammar
and the flat re-check's identity reads. omega = 0.85, n = 1,
G_B only.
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

PY = os.path.expanduser('~/workspace/research/sttaz-v2/venv/bin/python')
LOG = os.path.join(HERE, 'door2_x3_x.log')
RESULTS = os.path.join(HERE, 'door2_x3_results.json')

G_B = 0.0056214
W_FIXED = 0.85
N_SPIN = 1
FLAT_FLAG = 1e-4
FINE = (104, 41)
Q_TARGET = 996.75
IDENT_BAND = 2e-2


class ChainStop(Exception):
    """Fail-closed stop of the whole chain at the current step."""


def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, 'a') as fh:
        fh.write(line + '\n')


RESULTS_OBJ = {}


def save_results():
    tmp = RESULTS + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(RESULTS_OBJ, fh, indent=1)
    os.replace(tmp, RESULTS)


def atomic_npz(path, **kw):
    tmp = path + '.tmp.npz'
    np.savez(tmp, **kw)
    os.replace(tmp, path)


def run_subprocess(tag, script, stdout_name):
    log(f"PROGRESS {tag}: launching {script}")
    out_path = os.path.join(HERE, stdout_name)
    with open(out_path, 'a') as fh:
        rc = subprocess.call([PY, os.path.join(HERE, script)],
                             stdout=fh, stderr=fh)
    log(f"PROGRESS {tag}: {script} rc={rc} (output in {stdout_name})")
    return rc


# ------------------------------------------------------------------ step 1
def step1():
    chk = os.path.join(HERE, 'check_x3_results.json')
    if os.path.exists(chk):
        os.remove(chk)
    rc = run_subprocess('step1_pregate', 'check_transform_x3.py',
                        'door2_x3_check_stdout.log')
    if rc != 0 or not os.path.exists(chk):
        RESULTS_OBJ['step1_pregate'] = dict(
            status='FAILED', rc=int(rc),
            reason='check_transform_x3.py failed or wrote no results')
        save_results()
        raise ChainStop('step1: check_transform_x3.py failed')
    data = json.load(open(chk))
    res = data['residuals']
    bad = {}
    for nm, v in res.items():
        b = v['body']
        if (not np.isfinite(b)) or b > 0.1:
            bad[nm] = b
    RESULTS_OBJ['step1_pregate'] = dict(
        status='PASS' if not bad else 'FAILED-O1-COMPONENT',
        grid=data['grid'], residuals=res, o1_components=bad)
    save_results()
    summ = ' '.join(f"{nm}={v['body']:.3e}" for nm, v in res.items())
    log(f"PROGRESS step1_pregate: body residuals {summ}")
    if bad:
        raise ChainStop(f'step1: O(1) body component(s) {bad}; chain stopped')
    log("PROGRESS step1_pregate PASS: all residuals at FD-truncation level")


# ------------------------------------------------------------------ step 2
def step2():
    rc = run_subprocess('step2_gate', 'run_gate_x3.py',
                        'gate_x3_stdout.log')
    path = os.path.join(HERE, 'gate_results_x3.json')
    if not os.path.exists(path):
        RESULTS_OBJ['step2_gate'] = dict(status='FAILED', rc=int(rc),
                                         reason='no gate_results_x3.json')
        save_results()
        raise ChainStop('step2: run_gate_x3.py wrote no results')
    data = json.load(open(path))
    verdict = data.get('verdict', {})
    gate = verdict.get('GATE')
    RESULTS_OBJ['step2_gate'] = dict(status=gate, rc=int(rc),
                                     verdict=verdict,
                                     cells={k: data[k] for k in data
                                            if '/' in k})
    save_results()
    for anchor in ('A', 'B'):
        for read, v in verdict.get(anchor, {}).items():
            log(f"PROGRESS step2_gate {anchor} {read}: fine={v['fine']:.6f} "
                f"standard={v['judged']} dev={v['dev']:.2e} "
                f"band={v['band']:.2e} pass={v['pass_']}")
    log(f"PROGRESS step2_gate VERDICT: {gate}")
    if gate != 'PASS':
        raise ChainStop('step2: reduction gate FAIL on the x3 fork; '
                        'no spinning number from the fork counts')


# ------------------------------------------------------- shared solve helpers
import spin_solver_x3 as SSX
import reads_x3 as RDX

RES_FNS = None
PART_FNS = None


def pack(U):
    return np.concatenate([U[f].ravel() for f in SSX.FIELDS])


def unpack(solver, x):
    nn = solver.nn
    return {f: x[k * nn:(k + 1) * nn].reshape(solver.g.nr, solver.g.nx)
            for k, f in enumerate(SSX.FIELDS)}


def maxpde(solver, x):
    res = solver.residual(x, w_fixed=W_FIXED)
    return float(np.max(np.abs(res[solver._pde_mask])))


# ------------------------------------------------------------------ step 3
def step3():
    log("PROGRESS step3_flat: interpolating judged theta flat member "
        "spin_sol_flat85.npz onto the x3 fine grid (104x41 graded)")
    g = SSX.GridX(*FINE)
    solver = SSX.SolverX(g, N_SPIN, 0.0, RES_FNS, PART_FNS,
                         anchor_f0=None)
    d = np.load(os.path.join(HERE, 'spin_sol_flat85.npz'))
    th_of_x = np.arccos(g.x)
    RR, TT = np.meshgrid(g.r, th_of_x, indexing='ij')
    from scipy.interpolate import RegularGridInterpolator
    U0 = {}
    for f in SSX.FIELDS:
        itp = RegularGridInterpolator((d['r'], d['th']), d[f],
                                      bounds_error=False,
                                      fill_value=None)
        U0[f] = itp((RR, TT))
    x0 = pack(U0)
    mp0 = maxpde(solver, x0)
    vr0 = RDX.volume_reads(g, U0, W_FIXED, N_SPIN, 0.0)
    log(f"PROGRESS step3_flat: initial weighted maxPDE={mp0:.4e} "
        f"Q={vr0['Q']:.4f} J_vol={vr0['J_vol']:.4f} "
        f"(targets Q={Q_TARGET}, J=nQ)")

    # polish chain replicated from run_spin_x.py polish() (as in
    # the x2 chain): LM (tol 3e-6) -> Krylov -> Newton, stopping
    # below the 1e-4 flag
    trace = [('start', mp0)]
    x, mp = x0, mp0
    if mp >= FLAT_FLAG:
        x, _ = solver.solve_lm(x, w_fixed=W_FIXED, tol=3e-6, maxit=60,
                               log=lambda m: log('step3_flat ' + m))
        mp = maxpde(solver, x)
        trace.append(('lm', mp))
        log(f"PROGRESS step3_flat: after LM maxPDE={mp:.4e}")
    if mp >= FLAT_FLAG:
        from scipy.optimize import root

        def fun(xx):
            return solver.residual(xx, w_fixed=W_FIXED)

        def jac(xx):
            solver.residual(xx, w_fixed=W_FIXED)
            return solver.jacobian(xx, w_fixed=W_FIXED)

        st = {'it': 0}

        def cb(xk, f):
            st['it'] += 1
            if st['it'] % 10 == 0:
                log(f"PROGRESS step3_flat: krylov it={st['it']} "
                    f"maxres={np.max(np.abs(f)):.3e}")

        sol = root(fun, x, jac=jac, method='krylov', callback=cb,
                   options=dict(maxiter=250, inner_maxiter=200,
                                inner_tol=1e-5))
        x = sol.x
        mp = maxpde(solver, x)
        trace.append(('krylov', mp))
        log(f"PROGRESS step3_flat: after Krylov maxPDE={mp:.4e} "
            f"success={sol.success}")
    if mp >= FLAT_FLAG:
        x, _ = solver.solve(x, w_fixed=W_FIXED, tol=1e-9, maxit=40,
                            log=lambda m: log('step3_flat ' + m))
        mp = maxpde(solver, x)
        trace.append(('newton', mp))
        log(f"PROGRESS step3_flat: after Newton maxPDE={mp:.4e}")

    U = unpack(solver, x)
    atomic_npz(os.path.join(HERE, 'spin_sol_flat85_x3.npz'),
               r=g.r, x=g.x, w=np.array(W_FIXED), **U)
    vr = RDX.volume_reads(g, U, W_FIXED, N_SPIN, 0.0)
    Q, J = float(vr['Q']), float(vr['J_vol'])
    dev_Q = abs(Q - Q_TARGET) / Q_TARGET
    dev_J = abs(J - N_SPIN * Q) / Q
    ident_ok = bool(dev_Q <= IDENT_BAND and dev_J <= IDENT_BAND)
    rec = dict(status='PASS' if ident_ok else 'FAILED-IDENTITY',
               grid='fine 104x41 graded', G=0.0, w=W_FIXED,
               initial_maxPDE_weighted=float(mp0),
               final_maxPDE_weighted=float(mp),
               flag_1e_4_met=bool(mp < FLAT_FLAG),
               x2_floor_reference=6.2764e-3,
               method_trace=[(m, float(v)) for m, v in trace],
               Q=Q, J_vol=J, Q_target=Q_TARGET, dev_Q=float(dev_Q),
               dev_J_over_Q=float(dev_J), identity_band=IDENT_BAND,
               pre_polish_Q=float(vr0['Q']),
               pre_polish_J_vol=float(vr0['J_vol']))
    RESULTS_OBJ['step3_flat'] = rec
    save_results()
    log(f"PROGRESS step3_flat DONE: maxPDE={mp:.4e} "
        f"(1e-4 flag met: {mp < FLAT_FLAG}; x2 floor was 6.2764e-3) "
        f"Q={Q:.4f} dev_Q={dev_Q:.2e} J_vol={J:.4f} "
        f"dev_J/Q={dev_J:.2e} identity={'PASS' if ident_ok else 'FAIL'}")
    if not ident_ok:
        raise ChainStop('step3: flat member identity reads failed on '
                        'the x3 fork; chain stopped')
    del solver
    gc.collect()


# ------------------------------------------------------------------ step 4+5
def step4_5():
    log("PROGRESS step4_ramp: CROSSMINE-ym-for-door2-2026-12-03.md "
        "applicable notes (Dec 3 cross-solve rule): T3 continuation "
        "as a guess chain from one known-good anchor with halved "
        "steps near a stall -- already this ramp's design (halved-"
        "step retry once per stage); T4 'solver reach' filed as a "
        "distinct outcome from 'no solution' -- a BLOCKED ramp "
        "files as solver-reach, not a branch claim; T6 judge on "
        "the solve operator's own residual -- the ramp's stage "
        "gates use SolverX3's own residual/axis rows, no separate "
        "diagnostic operator; T2 damped-Newton cross-check leg "
        "exists in the Step-3 flat polish chain (LM/Krylov/Newton).")
    import run_door2_ramp_x3 as RAMP
    rc = RAMP.main()
    ramp_path = os.path.join(HERE, 'door2_ramp3_results.json')
    ramp = {}
    if os.path.exists(ramp_path):
        ramp = json.load(open(ramp_path))
    status = ramp.get('status', 'UNKNOWN')
    RESULTS_OBJ['step4_ramp'] = dict(
        status=status, rc=int(rc), ramp_results='door2_ramp3_results.json',
        stages=ramp.get('stages'), final=ramp.get('final'),
        blocked_reason=ramp.get('blocked_reason'),
        converged_file=ramp.get('converged_file'),
        best_file=ramp.get('best_file'))
    save_results()
    log(f"PROGRESS step4_ramp DONE: ramp status={status}")
    # ---- step 5 mirror (reads executed by the ramp module only
    # when a G_B state was saved; fail-closed there)
    if 'reads' in ramp:
        rec = dict(ramp['reads'])
        rp = os.path.join(HERE, 'door2_reads_results.json')
        if os.path.exists(rp):
            try:
                rd = json.load(open(rp))
                rec['reads_file_status'] = rd.get('status')
                rec['current_validation_pass'] = \
                    rd.get('current_validation_pass')
                if rd.get('status') == 'OK':
                    gf = rd['grids']['fine']
                    rec['headline'] = dict(
                        Q=gf['Q'], J_vol=gf['J_vol'],
                        J_asym=gf['J_asym'],
                        M_MS_plateau=gf['M_MS_plateau'],
                        M_ADM_fit=gf['M_ADM_fit'],
                        B6_band=rd['B6_pricing']['band'],
                        B6_sigma_JQ=rd['B6_pricing']['sigma_JQ'],
                        timelike_margin_fine=rd['timelike_pricing']
                        ['margin_fine'],
                        timelike_ratio=rd['timelike_pricing']
                        ['ratio_margin_over_5sigma'])
            except Exception as e:
                rec['reads_parse_error'] = str(e)
        rec['pricing_base_choice'] = ('nr=72, nx=29 graded, exponent '
                                      '1.5 -- coarser member of the '
                                      'x3 grading family (stated)')
        rec['current_export_note'] = ('spin_sol_gb85_x_current.npz is '
                                      'keyed by module: the x3 reads '
                                      'fork wrote it this run; whichever '
                                      'system runs last owns the name')
        RESULTS_OBJ['step5_reads'] = rec
        save_results()
        log(f"PROGRESS step5_reads: mirrored from ramp reads: "
            f"{rec.get('status', rec.get('reads_status'))} "
            f"headline={rec.get('headline')}")
    else:
        RESULTS_OBJ['step5_reads'] = dict(
            status='NOT-RUN', reason='no saved G_B state (ramp did '
                                      'not land); reads fail-closed')
        save_results()
        log("PROGRESS step5_reads: NOT RUN (no saved G_B state)")
    RESULTS_OBJ['status'] = status
    save_results()


# ------------------------------------------------------------------ main
def main():
    global RES_FNS, PART_FNS
    if os.path.exists(RESULTS):
        try:
            RESULTS_OBJ.update(json.load(open(RESULTS)))
        except Exception:
            pass
    RESULTS_OBJ.update(
        chain='door2_x3_licence', G_B=G_B, w=W_FIXED, n=N_SPIN,
        fine_grid='104x41 graded exponent 1.5',
        started=time.strftime('%Y-%m-%d %H:%M:%S'))
    save_results()
    log("PROGRESS door2_x3 chain start: Steps 1-5 on spin_solver_x3 "
        "(graded x mesh), fail-closed at every step")
    try:
        step1()
        RESULTS_OBJ['status'] = 'step1-pass'
        save_results()
        step2()
        RESULTS_OBJ['status'] = 'step2-gate-pass'
        save_results()
        log("PROGRESS chain: lambdifying x3 solve-set expressions")
        t0 = time.time()
        RES_FNS, PART_FNS = SSX.lambdify_eqs(SSX.solve_exprs())
        log(f"PROGRESS chain: lambdify done in {time.time() - t0:.0f}s")
        step3()
        RESULTS_OBJ['status'] = 'step3-flat-pass'
        save_results()
        step4_5()
        log("DOOR2_X3 CHAIN COMPLETE")
        return 0
    except ChainStop as e:
        RESULTS_OBJ['status'] = 'STOPPED'
        RESULTS_OBJ['stopped_reason'] = str(e)
        save_results()
        log(f"CHAIN STOPPED (fail-closed): {e}")
        log("DOOR2_X3 CHAIN COMPLETE (STOPPED)")
        return 0


if __name__ == '__main__':
    sys.exit(main())
