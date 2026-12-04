"""
FL-675 Stage B reduction gate. Nov 29, 2026.
With alpha = 0, rho0 = 0 the coupled solver must reproduce the
FL-631 judged anchors inside the spinning reduction gate's bands
(omega, M: 2e-2 relative floor; Q: 3.9e-2 relative floor).
Fail-closed: no coupled number counts until this prints GATE PASS.
Guesses are the judged FL-631 anchor profiles themselves (the gate
asks whether the NEW rhs, solved fresh, lands on the judged values).
"""
import json
import sys
import time

import numpy as np

sys.path.insert(0, '.')
import coupled_solver as cs

JUDGED = {
    'A': dict(G=0.0090293, w=0.7474770, M=0.478327, Q=55.5855,
              npz='../fl631-build/anchorA_base.npz'),
    'B': dict(G=0.0056214, w=0.7731199, M=0.441225, Q=83.3120,
              npz='../fl631-build/anchorB_base.npz'),
}
BANDS = dict(w=2e-2, M=2e-2, Q=3.9e-2)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def main():
    results = {}
    all_ok = True
    for name, J in JUDGED.items():
        d = np.load(J['npz'])
        r, f, fp, m, nu = d['r'], d['f'], d['fp'], d['m'], d['nu']
        f0 = float(f[0])
        # subsample the judged profile as the BVP guess mesh; the
        # solver works in nu(0)=0 gauge, so shift nu accordingly
        sl = slice(None, None, 40)
        xg = np.maximum(r[sl], cs.R0)
        yg = np.vstack((f[sl], fp[sl], m[sl], nu[sl] - nu[0]))
        guess = (xg, yg, [float(d['w'])])
        log(f"PROGRESS gate anchor {name}: solving modeA f0={f0:.4f} "
            f"G={J['G']} (alpha=0, rho0=0)")
        out = cs.solve_modeA(J['G'], f0, guess=guess)
        if out is None:
            log(f"GATE anchor {name}: SOLVE FAILED")
            results[name] = dict(ok=False, reason='solve failed')
            all_ok = False
            continue
        devs = {}
        ok = True
        for key, got, want in (('w', out['w_phys'], J['w']),
                               ('M', out['M_ADM'], J['M']),
                               ('Q', out['Q'], J['Q'])):
            dev = abs(got - want) / abs(want)
            devs[key] = dev
            passed = dev <= BANDS[key]
            ok = ok and passed
            log(f"GATE anchor {name}: {key} got={got:.6f} "
                f"judged={want:.6f} dev={dev:.2e} "
                f"band={BANDS[key]:.1e} -> {'PASS' if passed else 'FAIL'}")
        log(f"GATE anchor {name}: resid={out['resid']:.2e} "
            f"ledger_sum={out['ledger_sum']:.6f} M_ADM={out['M_ADM']:.6f} "
            f"closure_dev={abs(out['ledger_sum']-out['M_ADM'])/out['M_ADM']:.2e}")
        results[name] = dict(ok=bool(ok), devs=devs,
                             w=out['w_phys'], M=out['M_ADM'], Q=out['Q'],
                             resid=out['resid'])
        all_ok = all_ok and ok
    log(f"FL-675 STAGE B GATE: {'PASS' if all_ok else 'FAIL'}")
    with open('gate_results.json', 'w') as fh:
        json.dump(dict(gate_pass=bool(all_ok), anchors=results), fh,
                  indent=1)
    return 0 if all_ok else 1


if __name__ == '__main__':
    sys.exit(main())
