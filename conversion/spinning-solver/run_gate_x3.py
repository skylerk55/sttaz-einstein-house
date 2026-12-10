"""n=0 REDUCTION GATE for the (r, x = cos th) reformulation
(DESIGN-r-costheta-reformulation-2026-12-01.md build step 3; frozen
design section 5, UNCHANGED). Fork of run_gate_x.py for spin_solver_x3 (graded mesh,
exponent 1.5; DIAGNOSIS-x3-mesh-2026-12-03.md + x3diag polish).
Grids: base (72, 29), fine (104, 41) -- coarser/finer members
of the x3 grading family.

For each judged anchor (A, B) and each grid (base, fine): solve the
2-D (r, x) system at n=0 in anchor mode (phi(0) = 1.0633 fixed, omega
eigenvalue) from the transformed FL-631 profile as initial guess;
read omega_phys, M_ADM, R_99, Q; price sigma_pair from the base/fine
scatter; verdict per read: |solved - judged| / judged <=
max(5 sigma_pair, 2e-2). PASS requires every read at both anchors
inside its band. Fail-closed: any FAIL files the reformulation as
failed with the failing component named; no bar moves.

Comparison standards follow run_gate.py exactly: w, Q and the
MS-plateau mass compare against the judged values directly (their
estimator reads reproduce the judged profiles); R99 compares against
the estimator-matched judged-profile read, priced on the (r, x)
estimator in judged_profile_reads_x3.json (computed on first run from
the transformed judged profiles, base grid). Results checkpointed per
cell (atomic write); completed cells skipped on relaunch.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
import spin_solver_x3 as SSX
import reads_x3 as RDX
import profile_transform as PT

OUT = os.path.join(HERE, 'gate_results_x3.json')
LOG = os.path.join(HERE, 'gate_x3.log')
REFS_X = os.path.join(HERE, 'judged_profile_reads_x3.json')

ANCHORS = {
    'A': dict(G=0.0090293, w=0.7474770, M=0.478327, R99=4.784, Q=55.5855),
    'B': dict(G=0.0056214, w=0.7731199, M=0.441225, R99=5.344, Q=83.3120),
}
GRIDS = {'base': (72, 29), 'fine': (104, 41)}
F0_ANCHOR = 1.0633


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, 'a') as fh:
        fh.write(line + '\n')


def atomic_json(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


RES_FNS = None
PART_FNS = None


def price_refs_x3():
    """Estimator-matched reads of the judged profiles on the (r, x)
    base grid -- the x counterpart of judged_profile_reads.json."""
    g = SSX.GridX(*GRIDS['base'])
    refs = {}
    for anchor, ref in ANCHORS.items():
        U, w, _ = PT.to_grid(g, anchor)
        vr = RDX.volume_reads(g, U, w, 0, ref['G'])
        ar = RDX.asymp_reads(g, U, ref['G'])
        Req, ms = RDX.misner_sharp_eq(g, U)
        plateau = (Req >= 10.0) & (Req <= 20.0)
        M_plateau = float(np.median(ms[plateau]))
        refs[anchor] = dict(
            M_ADM_fit=ar['M_ADM'], Q=vr['Q'], M_plateau=M_plateau,
            R99=RDX.r99_from_ms(Req, ms, M_plateau),
            judged=dict(w=ref['w'], M=ref['M'], R99=ref['R99'], Q=ref['Q']))
        log(f"PROGRESS refs_x3 {anchor}: Q={vr['Q']:.4f} (judged {ref['Q']}) "
            f"M_plateau={M_plateau:.5f} (judged {ref['M']}) "
            f"R99={refs[anchor]['R99']:.4f} (judged {ref['R99']}) "
            f"M_ADM_fit={ar['M_ADM']:.5f}")
    atomic_json(REFS_X, refs)
    return refs


def prolongate(g, solfile):
    from scipy.interpolate import RegularGridInterpolator
    d = np.load(solfile)
    U = {}
    for f in SSX.FIELDS:
        itp = RegularGridInterpolator((d['r'], d['x']), d[f],
                                      bounds_error=False, fill_value=None)
        U[f] = itp((g.RR, g.XX))
    return U, float(d['w'])


def solve_cell(anchor, gname):
    nr, nx = GRIDS[gname]
    g = SSX.GridX(nr, nx)
    base_sol = os.path.join(HERE, f'gate_sol_{anchor}_base_x3.npz')
    if gname == 'fine' and os.path.exists(base_sol):
        U0, w0 = prolongate(g, base_sol)
        srcname = 'prolongated base solution'
    else:
        U0, w0, _ = PT.to_grid(g, anchor)
        srcname = 'transformed FL-631 guess'
    solver = SSX.SolverX(g, 0, ANCHORS[anchor]['G'], RES_FNS, PART_FNS,
                         anchor_f0=F0_ANCHOR)
    x0 = np.concatenate([U0[f].ravel() for f in SSX.FIELDS] + [[w0]])
    log(f"PROGRESS gate_x3 cell {anchor}/{gname}: LM from {srcname} "
        f"(w0={w0:.5f})")
    x, ok = solver.solve_lm(x0, tol=3e-6, maxit=120,
                            log=lambda m: log(f"  {anchor}/{gname} {m}"))
    w = float(x[-1])
    resw = solver.residual(x)
    resu = solver._last_res_unweighted
    info = dict(converged=bool(ok),
                final_maxPDE_weighted=float(np.max(np.abs(resw[solver._pde_mask]))),
                final_maxPDE_unweighted=float(np.max(np.abs(resu[solver._pde_mask]))))
    U2 = {f: x[k*g.nn:(k+1)*g.nn].reshape(nr, nx)
          for k, f in enumerate(SSX.FIELDS)}
    vr = RDX.volume_reads(g, U2, w, 0, ANCHORS[anchor]['G'])
    ar = RDX.asymp_reads(g, U2, ANCHORS[anchor]['G'])
    Req, ms = RDX.misner_sharp_eq(g, U2)
    plateau = (Req >= 10.0) & (Req <= 20.0)
    M_plateau = float(np.median(ms[plateau]))
    cell = dict(anchor=anchor, grid=gname, nr=nr, nx=nx,
                w=float(w), M_ADM=ar['M_ADM'], M_F1=ar['M_F1'], M_F2=ar['M_F2'],
                M_MS_plateau=M_plateau,
                R99=RDX.r99_from_ms(Req, ms, M_plateau),
                Q=vr['Q'], J_vol=vr['J_vol'], J_asym=ar['J_asym'],
                max_compact=float(np.max(ms)), newton=info)
    np.savez(os.path.join(HERE, f'gate_sol_{anchor}_{gname}_x3.npz'),
             r=g.r, x=g.x, w=w, **{f: U2[f] for f in SSX.FIELDS})
    log(f"PROGRESS gate_x3 cell {anchor}/{gname} done: w={w:.6f} "
        f"M={ar['M_ADM']:.5f} R99={cell['R99']:.4f} Q={vr['Q']:.4f}")
    return cell


def main():
    global RES_FNS, PART_FNS
    log("PROGRESS lambdifying (r,x) solve-set expressions")
    RES_FNS, PART_FNS = SSX.lambdify_eqs(SSX.solve_exprs())
    log("PROGRESS lambdify done")
    if os.path.exists(REFS_X):
        refs = json.load(open(REFS_X))
    else:
        refs = price_refs_x3()
    results = {}
    if os.path.exists(OUT):
        results = json.load(open(OUT))
    for anchor in ['A', 'B']:
        for gname in ['base', 'fine']:
            key = f"{anchor}/{gname}"
            if key in results:
                log(f"PROGRESS gate_x3 cell {key} already done (checkpoint)")
                continue
            results[key] = solve_cell(anchor, gname)
            atomic_json(OUT, results)
    verdict = {}
    allpass = True
    for anchor, ref in ANCHORS.items():
        b = results[f"{anchor}/base"]; fn = results[f"{anchor}/fine"]
        verdict[anchor] = {}
        cmp_reads = [('w', 'w', ref['w']),
                     ('M_MS_plateau', 'M', ref['M']),
                     ('R99', 'R99', refs[anchor]['R99']),
                     ('Q', 'Q', ref['Q'])]
        for read, jkey, jval in cmp_reads:
            vb, vf = b[read], fn[read]
            sig = abs(vb - vf)/abs(0.5*(vb + vf)) if vb != vf else 0.0
            band = max(5*sig, 2e-2)
            dev = abs(vf - jval)/abs(jval)
            ok = bool(dev <= band)
            allpass &= ok
            verdict[anchor][read] = dict(base=vb, fine=vf, judged=jval,
                                         sigma_pair=sig, band=band, dev=dev,
                                         pass_=ok)
            log(f"GATE_X3 {anchor} {read}: fine={vf:.6f} standard={jval} "
                f"dev={dev:.2e} band={band:.2e} -> {'PASS' if ok else 'FAIL'}")
        log(f"GATE_X3 {anchor} M_ADM(F0 fit, cross-check): fine={fn['M_ADM']:.6f} "
            f"judged={ref['M']} (fit reads judged profile at "
            f"{refs[anchor]['M_ADM_fit']:.6f})")
    verdict['GATE'] = 'PASS' if allpass else 'FAIL'
    results['verdict'] = verdict
    atomic_json(OUT, results)
    log(f"GATE_X3 VERDICT: {verdict['GATE']}")


if __name__ == '__main__':
    main()
