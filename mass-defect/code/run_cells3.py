"""
FL-676 Stage C — shooting protocol for L1b and L2. Nov 29, 2026.
The G-continuation's modeL Newton slid off the level branch for the
two near-critical cells (A0 = 1, R = 3.5 and A0 = 2, R = 1.8) even
from converged G = 0 seeds. Shooting: integrate the omega = 0 system
from the centre with f(0) = c and secant on the decaying-tail
condition at r_end = Rm + 5; polish with the modeL BVP from the
shot profile. Cells land in cells3/.
"""
import json
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, '../fl675-build')
import coupled_solver as cs

G_B = 0.0056214
OUT = 'cells3'
os.makedirs(OUT, exist_ok=True)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def shoot(c, rho0, Rm, skin, alpha):
    r_end = Rm + 5.0
    rhs = cs.rhs_factory(G_B, 0.0, rho0, Rm, skin, alpha)

    def f_ivp(x, y):
        return rhs(np.array([x]), y.reshape(4, 1))[:, 0]

    def hit_wall(x, y):
        return 1.0 - 2.0 * y[2] / max(x, cs.R0) - 0.02
    hit_wall.terminal = True
    hit_wall.direction = -1

    sol = solve_ivp(f_ivp, (cs.R0, r_end), [c, 0.0, 0.0, 0.0],
                    method='LSODA', rtol=1e-9, atol=1e-11,
                    dense_output=True, events=hit_wall)
    if sol.t_events[0].size:
        return None, 1e6
    f_end = sol.y[0, -1]
    fp_end = sol.y[1, -1]
    if abs(f_end) < 1e-12:
        return sol, 0.0
    g = fp_end / f_end + 1.0 + 1.0 / r_end
    return sol, g


def shoot_cell(name, A0, rho0, Rm, skin, c_seed):
    alpha = A0 / rho0
    log(f"PROGRESS {name}: shooting A0={A0} Rm={Rm} c_seed={c_seed:.4f}")
    c0, c1 = c_seed * 0.97, c_seed * 1.03
    s0, g0 = shoot(c0, rho0, Rm, skin, alpha)
    s1, g1 = shoot(c1, rho0, Rm, skin, alpha)
    log(f"PROGRESS {name}: g({c0:.4f})={g0:.4f} g({c1:.4f})={g1:.4f}")
    sol_best, c_best = (s1, c1) if abs(g1) < abs(g0) else (s0, c0)
    for it in range(14):
        if abs(g1) < 0.02:
            sol_best, c_best = s1, c1
            break
        if g1 == g0:
            break
        c2 = c1 - g1 * (c1 - c0) / (g1 - g0)
        s2, g2 = shoot(c2, rho0, Rm, skin, alpha)
        log(f"PROGRESS {name}: iter {it} c={c2:.5f} g={g2:.5f}")
        if s2 is None:
            break
        c0, g0, s0 = c1, g1, s1
        c1, g1, s1 = c2, g2, s2
        if abs(g1) < abs(g0):
            sol_best, c_best = s1, c1
    rec = dict(name=name, kind='ambient-shooting', A0=A0, rho0=rho0,
               alpha=alpha, Rm=Rm, skin=skin,
               s_plus_desk=float(cs.s_plus(A0)),
               alpha_splus=float(alpha * cs.s_plus(A0)),
               c_best=float(c_best), g_best=float(g1))
    if sol_best is not None:
        r = np.linspace(cs.R0, cs.RMAX, 20001)
        # shot covers to Rm+5; beyond, attach the decaying tail
        r_shot = np.linspace(cs.R0, Rm + 5.0, 4001)
        y = sol_best.sol(r_shot)
        f_t = y[0, -1] * np.exp(-(r[r > Rm + 5.0] - (Rm + 5.0))) \
            * (Rm + 5.0) / r[r > Rm + 5.0]
        f_full = np.concatenate((y[0], f_t))
        fp_full = np.gradient(f_full, r)
        m_full = np.concatenate((y[2], np.full(len(r) - len(r_shot),
                                               y[2, -1])))
        nu_full = np.concatenate((y[3], np.full(len(r) - len(r_shot),
                                                y[3, -1])))
        nu_full = nu_full - nu_full[-1]
        rd = cs.reads(r, f_full, fp_full, m_full, nu_full, 0.0, G_B,
                      rho0, Rm, skin, alpha)
        rec.update(converged_shooting=True, plateau_s=rd['plateau_s'],
                   s_core=rd['s_core'], f0=rd['f0'],
                   M_ADM=float(m_full[-1]), max2mr=rd['max2mr'],
                   ledger=rd['ledger'], ledger_sum=rd['ledger_sum'],
                   closure_dev=abs(rd['ledger_sum'] - float(m_full[-1]))
                   / max(abs(float(m_full[-1])), 1e-30))
        np.savez(os.path.join(OUT, name + '.npz'), r=r, f=f_full,
                 fp=fp_full, m=m_full, nu=nu_full)
        log(f"CELL {name}: SHOOTING DONE plateau={rd['plateau_s']:.5f} "
            f"s_core={rd['s_core']:.5f} M={m_full[-1]:.4f} "
            f"max2mr={rd['max2mr']:.3f}")
        # BVP polish from the shot profile
        sl = slice(None, None, 40)
        guess = (r[sl], np.vstack((f_full[sl], fp_full[sl], m_full[sl],
                                   nu_full[sl] - nu_full[0])),
                 [float(f_full[0])])
        out = cs.solve_modeL(G_B, float(f_full[0]), guess=guess,
                             rho0=rho0, Rm=Rm, skin=skin, alpha=alpha)
        if out is not None and out['f0'] > 0.1:
            rec.update(bvp_polish=True, plateau_s_bvp=out['plateau_s'],
                       s_core_bvp=out['s_core'], M_ADM_bvp=out['M_ADM'],
                       max2mr_bvp=out['max2mr'], resid_bvp=out['resid'])
            log(f"CELL {name}: BVP polish ok plateau={out['plateau_s']:.5f}")
        else:
            rec.update(bvp_polish=False)
            log(f"CELL {name}: BVP polish failed (shooting stands)")
    else:
        rec.update(converged_shooting=False)
        log(f"CELL {name}: SHOOTING FAILED")
    tmp = os.path.join(OUT, name + '.json.tmp')
    with open(tmp, 'w') as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, os.path.join(OUT, name + '.json'))
    return rec


def main():
    log("FL-676 STAGE C SHOOTING START")
    shoot_cell('L1b', A0=1.00, rho0=1.333, Rm=3.5, skin=0.5,
               c_seed=float(np.sqrt(1.32635)))
    shoot_cell('L2', A0=2.00, rho0=3.441, Rm=1.8, skin=0.30,
               c_seed=float(np.sqrt(1.69194)))
    log("FL-676 STAGE C SHOOTING DONE")


if __name__ == '__main__':
    main()
