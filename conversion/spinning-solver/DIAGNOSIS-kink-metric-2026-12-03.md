# DIAGNOSIS — the ramp's slope-ratio kink metric, measured on known states

Date: 2026-12-03. Desk measurement, LIGHT work only: residual
evaluations on saved states, no solves. Script:
`diag_kink_metric.py` (imports `axis_health` / `maxpde` / `pack`
from `run_door2_ramp_x2.py` itself — the metric is the driver's own
code, not a re-implementation). Raw output:
`kink_metric_measurements.json`.

Metric under test (ramp stage gate (iii)): at the r-ring nearest
r ≈ 2.7 (i = 14, r = 2.7357), for F0/F1/F2 the ratio |slope of the
last x-interval| / |slope of the previous x-interval|; metric =
max over the three fields. Gate threshold was 1.5, set from a
single number in `DIAGNOSIS-x2-wall-2026-12-03.md` (the kinked
seed's F0 d1 ratio 1.86 at i = 14) without ever measuring the
metric on a known-clean state.

Equation-level quantities measured alongside, on SolverX2 at each
state's own stored G: max unweighted |F2 PDE residual| over the
j = 28 (nx−1) column, and max |F1 = F2 axis BC residual| (the
f1eqf2 rows). Both are also the driver's own `axis_health` outputs.

## Replication check (the measurement code is the driver's code)

- Diagnosis 2 reported the seed's F0 d1 ratio at i = 14 as
  0.06442 / 0.03389 = **1.901**; this measurement gives F0 kink
  **1.9010** for `door2_trfcont_ckpt.npz`.
- Diagnosis 2 reported the x2-wall state's F0 d1 ratio as
  0.05425 / 0.02921 = **1.86**; this measurement gives F0 kink
  **1.8573** for `door2_x2_ckpt.npz`.
- The flat seed reproduces the ramp log's stage-0 line exactly
  (weighted maxPDE 6.2764e-03, kink 2.255, f2_j28 6.456e-03,
  bc 2.876e-03), and the midpoint state reproduces the ramp's
  stage-1-midpoint line exactly (4.0198e-03, kink 2.139,
  f2_j28 4.097e-03, bc 4.239e-04).

## The table

| state | identity | G (eval) | weighted maxPDE | kink metric (max F0/F1/F2) | kink F0 / F1 / F2 | f2_j28 max (unw.) | f1eqf2 BC max |
|---|---|---|---|---|---|---|---|
| `spin_sol_flat85_x2.npz` | **KNOWN CLEAN** — fork's flat member (a) | 0 (no G stored; ramp stage-0 convention) | 6.2764e-03 | **2.2554** | 2.2554 / 1.0730 / 2.0449 | 6.4559e-03 | 2.8756e-03 |
| `door2_trfcont_ckpt.npz` | **KNOWN KINKED** — diagnosis-2 seed (b); grid arrays identical to the x2 grid (verified elementwise) | 0.0056214 (G_B) | 6.5348e-02 | **1.9904** | 1.9010 / 1.9904 / 1.8981 | **1.3583e-01** | **6.3802e-03** |
| `door2_x2_ckpt.npz` | kinked lineage, fork-polished descendant (b+) | 0.0056214 (G_B) | 1.9386e-02 | **1.9547** | 1.8573 / 1.9547 / 1.8542 | **1.8141e-01** | **7.1353e-03** |
| `door2_ramp_failed_UNCONVERGED.npz` | ramp stage-1 midpoint state (c) — the blocked state | 0.0003513375 (G_B/16) | 4.0198e-03 | **2.1388** | 2.1299 / 2.1285 / 2.1388 | 4.0968e-03 | 4.2394e-04 |
| `door2_ramp_ckpt.npz` | ramp last checkpoint — **byte-identical to the failed file** (same md5 c04a8b214a14…); it IS the midpoint state | 0.0003513375 | 4.0198e-03 | 2.1388 | (same) | 4.0968e-03 | 4.2394e-04 |
| `door2_ramp_lastclean.npz` | flat-seed fields re-saved by the ramp (fields identical to (a); stored G is the midpoint's, so its weighted maxPDE at that G, 1.4854e-02, is an artefact of evaluating G = 0 fields at G > 0 — kink and BC are field-only and match (a) exactly) | 0.0003513375 | 1.4854e-02 | 2.2554 | 2.2554 / 1.0730 / 2.0449 | 6.8200e-03 | 2.8756e-03 |
| ramp stage-1 primary (from `door2_ramp_results.json` / `door2_ramp_x.log`; the state itself was not preserved — the checkpoint was overwritten by the midpoint run) | clean continuation, 24 TRF evals from the flat member | 0.000702675 (G_B/8) | 4.9442e-03 | **2.0295** | 2.0039 / 2.0295 / 2.0217 | 9.6000e-03 | 1.4972e-03 |

## Finding — the slope-ratio metric is DECERTIFIED as a gate

**The kink metric does not separate the known-clean states from
the known-kinked states. Its ordering is inverted.** The verified-
clean flat member scores **2.2554** — the highest value in the
table, above both kinked states (1.9904 and 1.9547). The clean
continuation states score 2.03 (stage-1 primary) and 2.14
(midpoint), also above both kinked states. Every state in the
table, clean and kinked alike, sits in the narrow band
1.95–2.26, and the 1.5 threshold rejects all of them — including
the seed the ramp was ordered to start from. A 2-eval perturbation
of the flat member did not manufacture a kink; the metric reads
≈ 2.1 on the unperturbed member itself. The ≈ 2 ratio is a
property of the smooth near-axis field shape on this mesh (the
last x-interval is the narrow approach to the axis row), not of
the diagnosis-2 kink.

**The equation-level quantities DO separate, by orders of
magnitude where it matters:**

- f2_j28 (max unweighted |F2 PDE residual|, j = 28 column):
  kinked states **1.36e-01 / 1.81e-01** vs clean states
  **4.1e-03 – 9.6e-03** — a factor of **~14–44×** (kinked seed vs
  midpoint: 33×). The proposed gate line 3e-2 sits between the
  populations with ~3–7× headroom on the clean side and ~4.5–6×
  margin on the kinked side.
- f1eqf2 BC max: kinked states **6.38e-03 / 7.14e-03** vs the
  clean continuation states **1.50e-03 / 4.24e-04** (4–17×). The
  flat member itself sits at 2.88e-03 — below the kinked pair,
  above the continuation states. The proposed gate line 5e-3
  passes every clean state measured and fails both kinked states.
- Weighted maxPDE also separates at the states' own G (kinked
  1.94e-02 / 6.53e-02 vs continuation 4.02e-03 / 4.94e-03), and
  the 5e-3 stage gate is unchanged.

## Disposition

The slope-ratio kink metric is removed as a stage gate in
`run_door2_ramp2_x2.py`. It is still computed and recorded per
stage as a measurement (its ≈ 2 band on all states is itself the
record of this recalibration). The binding stage gate is the
evidenced set: weighted maxPDE < 5e-3 AND f2_j28 max < 3e-2 AND
f1eqf2 BC max < 5e-3 — each line measured above on both known
populations before being adopted. No verdicts are issued here.
