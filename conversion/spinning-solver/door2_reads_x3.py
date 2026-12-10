"""Door-2 reads for a converged G_B spinning member in (r, x) --
door2_reads_x3: fork of door2_reads_x2.py for spin_solver_x3.
Import swap reads_x2 -> reads_x3, spin_solver_x2 ->
spin_solver_x3. This file's local SimpleGrid builds its deriv
matrices from the stored node positions (position-based
3-point weights), so the x3 GRADED nodes are carried exactly;
the axis fix (equator ghost, axis plain) is unchanged.
NOTE (current-export keying): the --current-out file is keyed
by whichever reads module ran last; the x3 fork writes the
same spin_sol_gb85_x_current.npz name as the x/x2 forks.

Separate reads script for run_door2_attack_x.py Phase 4. Produces
MEASUREMENTS + priced bands only -- no B5'/B6/B7 verdicts (judgement
is the coordinator's, per the attack brief).

Reads (per grid, via reads_x3 machinery): Q, M_MS_plateau,
M_ADM (F0 fit), J_vol, J_asym; B6 statistic |J - nQ|/Q for both J
extractions on both grids; sigma_JQ priced from the two extractions'
disagreement across the base/fine pair (pooled scatter of the four
J/Q estimates, components printed); band = 5*sigma_JQ (no control
term exists for the spinning pipeline in this pass -- stated, not
invented). B5' regularity measurements: max 2m/r on the equatorial
Misner-Sharp slice, max PDE residual. Ergoregion census:
measurements only (max g_tt, any g_tt > 0).

Door-2 Noether current. Ansatz Phi = PH(r,x) e^{i(w t - n phi)},
PH real, KK metric
  ds^2 = -e^{2F0} dt^2 + e^{2F1}(dr^2 + r^2 dx^2/(1-x^2))
         + e^{2F2} r^2 (1-x^2) (dphi - W dt)^2 .
With A_mu = d_mu(arg Phi) = (w, 0, 0, -n), the U(1) current in the
programme normalisation (the one whose j^t reproduces reads_x3's jt)
is  j^mu = i(Phi d^mu Phi* - Phi* d^mu Phi) = -2 PH^2 g^{mu nu} A_nu.
Inverse metric (t-phi block det = -e^{2F0} e^{2F2} r^2 (1-x^2)):
  g^tt = -e^{-2F0};  g^tphi = -W e^{-2F0};
  g^phiphi = e^{-2F2}/(r^2 (1-x^2)) - W^2 e^{-2F0};
  g^rr = e^{-2F1};    g^xx = e^{-2F1} (1-x^2)/r^2.
Hence
  j^t   = 2 PH^2 e^{-2F0} (w - n W)            [= reads_x3 jt]
  j^r   = j^x = 0                               [A_r = A_x = 0, PH real]
  j^phi = 2 PH^2 [ e^{-2F0} W (w - n W)
                   + n e^{-2F2} / (r^2 (1-x^2)) ] .
VALIDATION (fail-closed): the volume integral of j^t must reproduce
reads_x's Q to <1e-3 relative, and the angular-momentum density
integral must reproduce J_vol: reads_x3 uses T^t_phi = n j^t
identically, so J density = n j^t and its integral is checked
against J_vol to <1e-3 relative. If either fails, the reads are
filed FAILED-VALIDATION with the numbers, unmodified.

Timelike check: s = j^mu j_mu (signature -,+,+,+; timelike iff
s < 0) over the knot support, support = nodes with
PH^2 >= frac * max(PH^2), frac = 0.01 primary (0.001 / 0.10 also
reported). Margin statistic = -max(s over support) (positive iff
every support node is timelike); sigma priced from the base/fine
scatter of that statistic (half the pair difference); ratio
margin/(5 sigma) reported.

Conservation check: max |div_mu j^mu| over the support, with
div_mu j^mu = (1/sqrt-g) [d_r(sqrt-g j^r) + d_x(sqrt-g j^x)]
for a stationary axisymmetric field (t/phi derivatives vanish).
j^r = j^x = 0 identically for this ansatz, so this is an analytic
identity evaluated numerically on the FD matrices -- reported
plainly as computed. The stationary solve set contains NO
dampener term; this number is the ledger-caveat evidence.
"""
import argparse
import json
import os
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings('ignore')
np.seterr(all='ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)

import spin_solver as SS0
import spin_solver_x3 as SSX
import reads_x3 as RDX

G_B = 0.0056214
N_SPIN = 1


def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)


def atomic_json(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


def atomic_npz(path, **kw):
    tmp = path + '.tmp.npz'
    np.savez(tmp, **kw)
    os.replace(tmp, path)


class SimpleGrid:
    """GridX-compatible grid built from stored (r, x) arrays, so
    variant meshes (Phase 3) read through the identical machinery."""

    def __init__(self, r, x):
        self.r = np.asarray(r, dtype=float)
        self.x = np.asarray(x, dtype=float)
        self.nr, self.nx = len(self.r), len(self.x)
        import scipy.sparse as sps
        Dr, Drr = SS0._deriv_matrices_1d(self.r, 'plain', 'plain')
        Dx, Dxx = SS0._deriv_matrices_1d(self.x, 'ghost-stagger',
                                         'plain',
                                         b_lo=0.0, b_hi=1.0)
        I_r = np.eye(self.nr)
        I_x = np.eye(self.nx)
        self.D = {'r': sps.csr_matrix(np.kron(Dr, I_x)),
                  'rr': sps.csr_matrix(np.kron(Drr, I_x)),
                  'x': sps.csr_matrix(np.kron(I_r, Dx)),
                  'xx': sps.csr_matrix(np.kron(I_r, Dxx))}
        self.D['rx'] = self.D['r'] @ self.D['x']
        self.nn = self.nr * self.nx
        self.RR, self.XX = np.meshgrid(self.r, self.x, indexing='ij')

    def jets(self, U):
        J = {}
        for f in SSX.FIELDS:
            u = U[f]
            J[f] = u
            J[f + '_r'] = self.D['r'] @ u
            J[f + '_x'] = self.D['x'] @ u
            J[f + '_rr'] = self.D['rr'] @ u
            J[f + '_xx'] = self.D['xx'] @ u
            J[f + '_rx'] = self.D['rx'] @ u
        return J


def current_field(g, U, w, n):
    """Returns dict of (nr, nx) arrays: jt, jr, jx, jphi, j_t, j_phi, s."""
    F0, F1, F2, W, PH = (U[k] for k in ['F0', 'F1', 'F2', 'W', 'PH'])
    RR, XX = g.RR, g.XX
    s2 = 1.0 - XX**2
    e2F0 = np.exp(-2 * F0)
    ph2 = PH**2
    jt = 2 * ph2 * e2F0 * (w - n * W)
    jr = np.zeros_like(PH)
    jx = np.zeros_like(PH)
    with np.errstate(divide='ignore', invalid='ignore'):
        az = np.where(RR**2 * s2 > 1e-12,
                      n * np.exp(-2 * F2) / np.maximum(RR**2 * s2, 1e-300),
                      0.0)
    jphi = 2 * ph2 * (e2F0 * W * (w - n * W) + az)
    # covariant components + s = j^mu j_mu
    E = np.exp(2 * F2) * RR**2 * s2
    g_tt = -np.exp(2 * F0) + E * W**2
    g_tphi = -E * W
    g_phiphi = E
    j_t = g_tt * jt + g_tphi * jphi
    j_phi = g_tphi * jt + g_phiphi * jphi
    s = jt * j_t + jphi * j_phi  # jr = jx = 0
    return dict(jt=jt, jr=jr, jx=jx, jphi=jphi, j_t=j_t, j_phi=j_phi,
                s=s, g_tt=g_tt)


def per_grid_reads(g, U, w, G, solver):
    vr = RDX.volume_reads(g, U, w, N_SPIN, G)
    ar = RDX.asymp_reads(g, U, G)
    Req, ms = RDX.misner_sharp_eq(g, U)
    plateau = (Req >= 10.0) & (Req <= 20.0)
    m_ms = float(np.median(ms[plateau])) if np.any(plateau) else float('nan')
    with np.errstate(divide='ignore', invalid='ignore'):
        two_m_r = np.where(Req > 1e-12, 2.0 * ms / np.maximum(Req, 1e-300),
                           0.0)
    xvec = np.concatenate([U[f].ravel() for f in SSX.FIELDS])
    res = solver.residual(xvec, w_fixed=w)
    maxpde = float(np.max(np.abs(res[solver._pde_mask])))
    cur = current_field(g, U, w, N_SPIN)
    # validation integrals through reads_x3's own quadrature
    sqg = np.exp(U['F0'] + 2 * U['F1'] + U['F2']) * g.RR**2
    q_from_jt = float(2 * np.pi * RDX._trap2_x(cur['jt'] * sqg, g.r, g.x))
    j_from_jt = float(2 * np.pi *
                      RDX._trap2_x(N_SPIN * cur['jt'] * sqg, g.r, g.x))
    ph2 = U['PH']**2
    sup = {}
    for frac in (0.001, 0.01, 0.10):
        m = ph2 >= frac * np.max(ph2)
        sup[f'{frac:g}'] = dict(
            n_nodes=int(np.sum(m)),
            max_s=float(np.max(cur['s'][m])),
            margin=float(-np.max(cur['s'][m])),
            all_timelike=bool(np.max(cur['s'][m]) < 0))
    # conservation: FD divergence of the spatial current (t/phi
    # derivatives vanish by stationarity/axisymmetry)
    div = ((g.D['r'] @ (sqg * cur['jr']).ravel())
           + (g.D['x'] @ (sqg * cur['jx']).ravel())).reshape(U['PH'].shape)
    with np.errstate(divide='ignore', invalid='ignore'):
        div = np.where(sqg > 1e-300, div / np.maximum(sqg, 1e-300), 0.0)
    m01 = ph2 >= 0.01 * np.max(ph2)
    out = dict(
        Q=vr['Q'], J_vol=vr['J_vol'], J_asym=ar['J_asym'],
        J_asym_scatter=ar['J_asym_scatter'], M_ADM_fit=ar['M_ADM'],
        M_F1=ar['M_F1'], M_F2=ar['M_F2'], M_MS_plateau=m_ms,
        max_2m_over_r_eq=float(np.max(two_m_r)),
        maxPDE_weighted=maxpde,
        B6_stat_vol=float(abs(vr['J_vol'] - N_SPIN * vr['Q']) / vr['Q']),
        B6_stat_asym=float(abs(ar['J_asym'] - N_SPIN * vr['Q']) / vr['Q']),
        ergoregion_any_gtt_pos=bool(np.max(cur['g_tt']) > 0),
        ergoregion_max_gtt=float(np.max(cur['g_tt'])),
        ergoregion_n_nodes=int(np.sum(cur['g_tt'] > 0)),
        Q_from_jt=q_from_jt,
        Q_validation_rel=float(abs(q_from_jt - vr['Q']) / abs(vr['Q'])),
        J_from_njt=j_from_jt,
        J_validation_rel=float(abs(j_from_jt - vr['J_vol']) /
                               abs(vr['J_vol'])),
        support=sup,
        conservation_max_abs_div_support=float(np.max(np.abs(div[m01]))),
        conservation_max_abs_div_all=float(np.max(np.abs(div))),
        PH_peak=float(np.max(U['PH'])))
    return out, cur


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--fine', required=True)
    ap.add_argument('--base', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--current-out', default=None)
    ap.add_argument('--G', type=float, default=G_B)
    a = ap.parse_args()
    G = a.G
    log("PROGRESS door2_reads: lambdifying for PDE-residual reads")
    res_fns, part_fns = SSX.lambdify_eqs(SSX.solve_exprs())
    grids = {}
    curs = {}
    results = dict(G=G, n=N_SPIN, w=0.85,
                   note="measurements + priced bands only; no verdicts")
    for tag, path in (('fine', a.fine), ('base', a.base)):
        d = np.load(path)
        g = SimpleGrid(d['r'], d['x'])
        U = {f: np.array(d[f], dtype=float) for f in SSX.FIELDS}
        w = float(d['w'])
        solver = SSX.SolverX(g, N_SPIN, G, res_fns, part_fns,
                             anchor_f0=None)
        rd, cur = per_grid_reads(g, U, w, G, solver)
        rd['source_file'] = os.path.basename(path)
        rd['grid'] = [int(g.nr), int(g.nx)]
        grids[tag] = rd
        curs[tag] = (g, U, cur)
        log(f"PROGRESS door2_reads {tag}: Q={rd['Q']:.4f} "
            f"J_vol={rd['J_vol']:.4f} J_asym={rd['J_asym']:.4f} "
            f"M_MS={rd['M_MS_plateau']:.4f} M_ADM={rd['M_ADM_fit']:.4f} "
            f"max2m/r={rd['max_2m_over_r_eq']:.4f} "
            f"maxPDE={rd['maxPDE_weighted']:.3e} "
            f"max_s_sup01={rd['support']['0.01']['max_s']:.4e} "
            f"Qval={rd['Q_validation_rel']:.2e} "
            f"Jval={rd['J_validation_rel']:.2e}")
    results['grids'] = grids
    # ---- validation gate (fail-closed)
    val_ok = all(grids[t]['Q_validation_rel'] < 1e-3
                 and grids[t]['J_validation_rel'] < 1e-3
                 for t in ('fine', 'base'))
    results['current_validation_pass'] = bool(val_ok)
    if not val_ok:
        results['status'] = 'FAILED-VALIDATION'
        atomic_json(a.out, results)
        log("FAILED-VALIDATION door2_reads: current integrals do not "
            "reproduce reads_x Q / J_vol to <1e-3; filed as-is")
        return 3
    results['status'] = 'OK'
    # ---- B6 pricing: pooled scatter of the four J/Q estimates
    ratios = []
    for t in ('fine', 'base'):
        ratios.append(grids[t]['J_vol'] / grids[t]['Q'])
        ratios.append(grids[t]['J_asym'] / grids[t]['Q'])
    ratios = np.array(ratios)
    sigma_jq = float(np.std(ratios, ddof=1))
    results['B6_pricing'] = dict(
        J_over_Q_estimates=dict(
            fine_vol=float(ratios[0]), fine_asym=float(ratios[1]),
            base_vol=float(ratios[2]), base_asym=float(ratios[3])),
        extraction_disagreement_fine=float(
            abs(grids['fine']['J_vol'] - grids['fine']['J_asym'])
            / grids['fine']['Q']),
        extraction_disagreement_base=float(
            abs(grids['base']['J_vol'] - grids['base']['J_asym'])
            / grids['base']['Q']),
        sigma_JQ=sigma_jq, band_5sigma=float(5 * sigma_jq),
        control_term=None,
        control_term_note="no control term exists for the spinning "
                          "pipeline in this pass; band = 5*sigma_JQ "
                          "alone, labelled as such",
        band=float(5 * sigma_jq))
    # ---- timelike pricing: base/fine scatter of the margin statistic
    mf = grids['fine']['support']['0.01']['margin']
    mb = grids['base']['support']['0.01']['margin']
    sigma_s = float(abs(mf - mb) / 2.0)
    results['timelike_pricing'] = dict(
        statistic="margin = -max(s over support, PH^2 >= 0.01 max)",
        margin_fine=float(mf), margin_base=float(mb),
        sigma_from_pair_scatter=sigma_s,
        ratio_margin_over_5sigma=(float(mf / (5 * sigma_s))
                                  if sigma_s > 0 else None),
        sigma_zero_note=None if sigma_s > 0 else
        "base/fine margins identical; ratio undefined (infinite)")
    # ---- save the current field (fine grid, primary)
    if a.current_out:
        g, U, cur = curs['fine']
        atomic_npz(a.current_out, r=g.r, x=g.x, w=np.array(0.85),
                   jt=cur['jt'], jr=cur['jr'], jx=cur['jx'],
                   jphi=cur['jphi'], s_field=cur['s'],
                   g_tt=cur['g_tt'], **U)
        results['current_file'] = os.path.basename(a.current_out)
        log(f"PROGRESS door2_reads: current field saved "
            f"{os.path.basename(a.current_out)}")
    atomic_json(a.out, results)
    log(f"DOOR2_READS COMPLETE B6 band={results['B6_pricing']['band']:.3e} "
        f"sigma_JQ={sigma_jq:.3e} timelike margin fine={mf:.4e} "
        f"ratio={results['timelike_pricing']['ratio_margin_over_5sigma']}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
