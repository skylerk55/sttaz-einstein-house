"""
FL-630 STEP 1b - f0-scan at fixed G (mode A), to extract the fixed-tone
branch w=0.85 by interpolation and to map E_ADM / M_ADM around the
anchor branch. Checkpointed. Nov 25, 2026.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fl630_solver import solve_modeA, flat_reads

OUT = '/home/hatch/workspace/research/sttaz-v2/fl630-build'
STATE = f'{OUT}/step1b_state.json'
E_ANCHOR = 336.7395


def log(msg):
    print(f'PROGRESS [{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def save(state):
    tmp = STATE + '.tmp'
    json.dump(state, open(tmp, 'w'), indent=1)
    os.replace(tmp, STATE)


state = json.load(open(STATE)) if os.path.exists(STATE) else {}
rows = state.setdefault('rows', {})

for Gv in [0.001, 0.005, 0.01, 0.02, 0.03]:
    guess = None
    for f0 in [0.5, 0.7, 0.85, 0.95, 1.0633, 1.2, 1.45, 1.8, 2.3, 3.0]:
        k = f'{Gv}|{f0}'
        if k in rows and rows[k].get('done'):
            continue
        s = solve_modeA(Gv, f0, guess=guess)
        if s is None:
            rows[k] = dict(G=Gv, f0=f0, done=True, ok=False)
            save(state)
            log(f'f0scan G={Gv} f0={f0}: SOLVER FAILURE (recorded)')
            continue
        guess = s['guess']
        rd = flat_reads(s['r'], s['f'], s['fp'], s['w_phys'])
        rows[k] = dict(G=Gv, f0=f0, done=True, ok=True, w_phys=s['w_phys'],
                       M_ADM=s['M_ADM'], E_ADM=s['M_ADM'] / Gv,
                       E_judged_onsol=rd['E'], max2mr=s['max2mr'])
        save(state)
        log(f"f0scan G={Gv} f0={f0}: w={s['w_phys']:.4f} "
            f"M_ADM={s['M_ADM']:.4f} E_ADM={s['M_ADM']/Gv:.2f} "
            f"max2m/r={s['max2mr']:.3f}")

# extract the fixed-tone w=0.85 branch per G by interpolation in f0
branch = {}
for Gv in [0.001, 0.005, 0.01, 0.02, 0.03]:
    pts = [(v['f0'], v) for v in rows.values()
           if v.get('ok') and v['G'] == Gv]
    pts.sort()
    ws = np.array([v['w_phys'] for _, v in pts])
    if len(pts) >= 2 and ws.min() < 0.85 < ws.max():
        def interp(key):
            return float(np.interp(0.85, ws[::-1],
                                   np.array([v[key] for _, v in pts])[::-1]))
        branch[str(Gv)] = dict(G=Gv, f0_at_085=interp('f0'),
                               M_ADM_at_085=interp('M_ADM'),
                               E_ADM_at_085=interp('E_ADM'),
                               max2mr_at_085=interp('max2mr'))
        log(f"branch w=0.85 at G={Gv}: f0={branch[str(Gv)]['f0_at_085']:.4f} "
            f"M_ADM={branch[str(Gv)]['M_ADM_at_085']:.4f} "
            f"E_ADM={branch[str(Gv)]['E_ADM_at_085']:.2f}")
    else:
        branch[str(Gv)] = dict(G=Gv, bracket=False,
                               w_range=[float(ws.min()), float(ws.max())] if len(ws) else None)
        log(f'branch w=0.85 at G={Gv}: NOT BRACKETED (w range '
            f'{branch[str(Gv)]["w_range"]})')
state['branch085'] = branch
save(state)
log('step1b complete')
