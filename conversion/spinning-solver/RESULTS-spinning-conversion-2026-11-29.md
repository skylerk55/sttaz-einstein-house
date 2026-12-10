# RESULTS — Einstein-house spinning conversion (Gate-2 build)
### Nov 29, 2026 · Build dir: `~/workspace/research/sttaz-v2/fl-spin-build/`
### Governing design: `~/workspace/research/sttaz-v2/DESIGN-spinning-conversion-FROZEN-2026-11-29.md`

## 1. Reduction gate (frozen §5) — **PASS**

Solver: 2-D axisymmetric (cohomogeneity-2) FD Newton/LM/Krylov solver for
Φ = φ(r,θ) e^{i(ωt−nϕ)} in the Kleihaus–Kunz gauge, ECF system in the FL-630
normalisation, V(s) = s − s² + ½s³, G_μν = 8πG T_μν. System derived with
sympy (`derive_system.py` → `equations.json`); derivation independently
verified by transforming FL-631's judged anchor-A profile to the solver gauge
and evaluating every equation: body residuals at FD-truncation level
(E-eqs 1.4e-2, KG 3.4e-2, constraints E12/E21 ~1e-15, E03/E30 identically 0).
Jacobians FD-verified (rel. err ~1e-8–1e-10). Two derivation/build defects
were found and fixed on the record: (i) the KG quadratic form initially lost
its (ω−nW)² terms to a summation-index typo in the derivation script
(diagnosed from the residual pattern, fixed, KG re-derived alone);
(ii) FD weight matrices transposed in the first derivative-operator build.

Gate run (definitive; `gate_results.json`, `gate.log`): n=0, anchor mode
(φ(0)=1.0633, ω eigenvalue), grids base (72×21) / fine (104×29), Levenberg–
Marquardt solves from the transformed judged profiles (fine cells polished
from prolongated base solutions). Read pipeline priced on the judged profiles
themselves before the run (`judged_profile_reads.json`): the MS-plateau mass
and Q reads reproduce the judged profiles exactly (M 0.47833/0.44123,
Q 55.581/83.310); R99 carries a +3.4–3.8% estimator bias on this grid, so R99
is compared against the estimator-matched judged-profile read; the F0-fit
M_ADM reads +1.2% high even on the judged profile and is kept as cross-check
only. Final weighted max-PDE residuals: 6.7e-4 – 2.6e-3 (LM tolerance not
fully reached; reads converged well inside their priced bands).

| anchor | read | fine | standard | dev | band (max(5σ_pair, 2%)) | verdict |
|---|---|---|---|---|---|---|
| A (G=0.0090293) | ω_phys | 0.748255 | 0.747477 (judged) | 1.0e-3 | 2.0e-2 | PASS |
| A | M (MS plateau) | 0.478471 | 0.478327 (judged) | 3.0e-4 | 2.0e-2 | PASS |
| A | R99 | 4.6340 | 4.9636 (est.-matched) | 6.6e-2 | 1.36e-1 | PASS |
| A | Q | 55.260 | 55.5855 (judged-derived) | 5.9e-3 | 3.93e-2 | PASS |
| B (G=0.0056214) | ω_phys | 0.773546 | 0.773120 (judged) | 5.5e-4 | 2.0e-2 | PASS |
| B | M (MS plateau) | 0.440125 | 0.441225 (judged) | 2.5e-3 | 2.0e-2 | PASS |
| B | R99 | 5.3823 | 5.5238 (est.-matched) | 2.6e-2 | 1.71e-1 | PASS |
| B | Q | 82.908 | 83.312 (judged-derived) | 4.9e-3 | 2.36e-2 | PASS |

Cross-check (not gated): F0-fit M_ADM — A fine 0.49895 vs judged-profile fit
0.48405; B fine 0.36373 vs judged-profile fit 0.44609 (the B fit is unstable
in the [14,24] window; the MS-plateau mass is the reliable n=0 mass read).
R99 is the least precise read (base/fine scatter 2.7–3.4%); its bands are the
priced scatter, not the 2% floor. Two earlier gate attempts failed on
instrument defects since fixed (wrong-gauge initial guess via a sign error
in the isotropic transform; boundary-layer contamination of the asymptotic
fits and of ms[-1]) — both recorded in `gate.log` history and §1 notes of
this file's build record. **The gate verdict is PASS: spinning numbers may
be produced by this instrument.**

## 2. Arm 1 flat-space member (G = 0, n = 1, ω = 0.85) — **CONVERGED**

Newton–Krylov solve of the KG at frozen flat metric, fine grid:
**max PDE residual 5.4e-6** (`spin_sol_flat85.npz`, registered in
`spin_results.json`). Toroidal solution: φ peak 1.0024 at r = 4.20
(equator), φ = 0 on axis and at centre as required.
**Q = 996.75, J_vol = 996.75** — the J = nQ identity holds numerically to
the printed precision. This is an existence result for the spinning member
in flat space at ω = 0.85 (statics only; no stability claim — frozen §7).

## 3. Arm 1 gravitating members (G_B, G_A) — **NOT CONVERGED — no verdicts**

Fail-closed per the frozen design: no B5′/B6/B7 or arm-comparison numbers
are issued. Best verified coupled state: G_B, ω = 0.85, block-Krylov from
the converged flat solution, max PDE residual **7.8e-2 after 4 rounds and
still descending slowly** (0.183 → 0.152 → 0.093 → 0.088 → 0.078 with the
cosθ clearing below). Stall diagnosis, from per-field argmax residuals at
the stalled states: the matter (PH) rows are nearly satisfied (max 0.032);
the metric rows stall, worst the W (E03) row at equator-adjacent nodes and
F0/F1 rows at axis/equator-adjacent nodes in the inner region. The
Einstein expressions carry removable 1/cosθ (equator) factors in the
W-coupling terms (e.g. W·W_t·sin³θ/cosθ in E33) whose cancellation error at
the equator-adjacent node (cosθ ≈ 0.027) sets the stall floor. Fixes
attempted, in order: plain Newton (line-search stall at ~1.6e-2 already at
n=0 — cured there by LM + row equilibration + 2nd-order origin BC);
Levenberg–Marquardt (condition number ~1.4e9, F0-tail near-null mode);
block Gauss–Seidel Newton; full Newton–Krylov; block Newton–Krylov;
spherical-metric initialisation (worse: plateau 0.29); cosθ clearing of the
F0/F1/F2 solve equations (helped: plateau 0.17 → descent to 0.078, still
descending at ~0.01/round when stopped). Named successor routes, in order
of expected value: (1) continue block-Krylov rounds from the saved
attempt state with the cosθ-cleared system — descent is real but slow,
needs an order of magnitude more rounds or a multigrid/preconditioned
inner solve; (2) reformulate in (r, x = cosθ) coordinates, where the
equator removable singularities are manifestly regular (the KK-standard
cure); (3) compactified radial coordinate for the F0 tail mode.
Unconverged solution files are renamed `*_UNCONVERGED.npz` and must not be
read as solutions.

## 4. Arm comparison (E/Q) — measurements only, no overlap

Arm 0 charges derived from the stored FL-631 ladder profiles (same
functional as the anchor charges; `arm0_ladder_Q.json`):
variant A: Q = 46.1–55.3 over ω = 0.95–0.75, M/Q = 0.00862–0.00892;
variant B: Q = 59.6–91.0, M/Q = 0.00521–0.00559.
Arm 1's only converged member (flat, ω = 0.85) has Q = 996.75 — an order of
magnitude above Arm 0's entire charge range at either coupling, and it is a
flat-space member (no M_ADM). Per frozen §6 the matched-charge E/Q
comparison is filed **measurements-only**: no overlap exists at the rungs
computed; Arm 1 rungs at ω → 1 (where Q → 0) are the named route to an
overlap, behind the §3 convergence blocker. No cheaper-seat claim is made
either way.

## 5. Ergoregion census / B1′ tails / Q5
Not issuable — all Arm-1 gravitating reads wait on §3 convergence. The flat
member has W ≡ 0, hence no ergoregion (recorded, trivially).

## 6. QC deaths on this path
None. Every item built passed its QC three-way check at freeze time
(frozen design §3). The B3′ spinning-clock row remains struck per the
Gate-2 ruling.

## 7. Environment note
FL-655 (fl655.service) was active and undisturbed through the gate and
flat solves. At ~03:20 UTC Nov 30, 2026 its RSS log stops
(last entry 03:19:48 UTC, pid 11018, ~4.64 GB) and the service reads
inactive with no process present; last run-log physics output at t = 76.0.
This build did not touch it; flagged here for the checker lane.
