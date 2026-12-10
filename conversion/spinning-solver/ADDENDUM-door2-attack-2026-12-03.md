# ADDENDUM — Door-2 commission solver attack (Dec 2–3, 2026)

Parent record: `RESULTS-spinning-conversion-2026-11-29.md` + the
Dec 1–2 (r, cos θ) addenda. Commission: Skyler, Dec 2, 2026 — the
emergent-vector (Door 2) test was never run because Gate 2's
gravitating spinning member never converged; this commission owns
the gate. Build/gate states only until the reads land.

## Engines tried in this pass (all on SolverX, G_B, ω = 0.85, fine grid, bar weighted maxPDE < 1e-3)

1. **Block-Krylov (first run of this engine on the x system)** —
   Phase 1 (G-ramp resume at G_B/3): descended 6.019e-2 → best
   5.8599e-2, then oscillated; stall rule fired. Phase 2 (direct at
   G_B): 1.6505e-1 → best 1.5689e-1; stall rule fired; wall at
   r = 0.115 (F0/F2) + F1 at r = 5.75. Phase 3 (mesh variant,
   innermost ring moved to r = 0.015): flat at ~1.70e-1 — KILLED
   MID-PHASE by a runtime restart (~05:42 UTC Dec 3; the whole
   detached process tree died, lock left stale; owner verified dead
   and the lock cleared on the record before relaunch). The
   block-Krylov verdict stands for Phases 1–2: it descends where
   LM/Newton accept nothing, but asymptotes ~6e-2/1.6e-1.
   Logs: `door2_attack_x.log`, `door2_attack_results.json`.
2. **LM polish** (successor pass, seeded from the Phase-2
   checkpoint): dead — damping escalated to 1e3–1e4, every step
   rejected, 1.5689e-1 → 1.5683e-1 in 50 iterations. LM is not a
   viable engine on gravitating spinning states in this system.
3. **Trust-region Newton (scipy least_squares 'trf', analytic
   Jacobian)** — the breakthrough engine. From the same seed:
   1.5689e-1 → 2.3106e-2 at its 300-eval cap, still descending.
   Continuation (max_nfev 6000): → **9.6139e-3 at eval 1285**,
   still descending, when the coordinator stopped it on the
   diagnosis below. At the polish's best state the per-field
   unweighted walls were F0 0.0066 / F1 0.0045 / W 0.0065 /
   PH 0.0053 (truncation class) with a single holdout:
   **F2 = 0.1237 at (r = 0.115, x = 0.983)**.
   Logs: `door2_polish_x.log`, `door2_trfcont_x.log`; best states
   `door2_polish_best_UNCONVERGED.npz`, `door2_trfcont_ckpt.npz`.

## Root cause (DIAGNOSIS-f2-corner-2026-12-03.md)

The holdout is one column, not one node: SolverX's x derivative
matrices at the axis row (j = 28) are built with a ghost-stagger
mirror imposing even-in-x parity, but the fields are even in θ —
**linear in (1−x) at the axis with u_x(axis) ≠ 0**. The mirror
halves Dx and turns Dxx into −u_x/h at that row (measured: solver
Dxx −60.56 vs independent 5-point +61.27 on F0 at i = 12; solver
Dx exactly half the fitted slope). Every PDE row in the axis
column was enforced with corrupted jets; the polish fitted the
state to a wrong discrete equation there (independent-stencil
E33 residual in the body: −4.8e-4 — the continuum state is
excellent). Contributing: E33's 1/(r²(x²−1)) amplification peaks
at the same corner (terms ±2.6e3 cancelling to 0.124) — it sets
where the wall peaks, not why it exists. The (r, θ) solver is
unaffected (θ-mirror parity is correct there); the n = 0 gate
was unaffected (spherical fields are x-independent, the mirror
exact) — which is how the defect hid behind a passing gate.

## Fix (in flight)

Fork `spin_solver_x2.py`: x derivative matrices built with the
axis end PLAIN (one-sided 3-point) instead of ghost-stagger;
equator ghost retained. Re-licence on the fork (§5 reduction
gate + flat-member re-check) before any spinning number counts,
then the G_B attack re-runs on the fork (TRF primary), seeded
from `door2_trfcont_ckpt.npz`. Record: `door2_x2_results.json`.

## Fix sequence outcome + Diagnosis 2 (Dec 3, 2026)

The fork **re-licensed cleanly**: pre-gate check PASS (body
residuals at the x baseline), §5 reduction gate **PASS** on both
anchors (all 8 reads inside frozen bands; `gate_results_x2.json`),
flat-member re-check **PASS on identity** (Q = 996.1510, dev
6.0e-4; J_vol = nQ exact; the 1e-4 maxPDE flag again not met —
6.2764e-3, the innermost-ring truncation floor, unchanged by the
axis fix as expected). The G_B attack on the fork, seeded from
`door2_trfcont_ckpt.npz` (6.53e-2 on the corrected operator),
descended under TRF to 1.9386e-2 (eval 867) and flattened.

**Diagnosis 2 (`DIAGNOSIS-x2-wall-2026-12-03.md`)**: the parity
defect is gone, but the seed lineage is poisoned — the old
operator's thousands of polish evals baked a **genuine near-axis
kink** into F0/F1/F2. On the corrected operator the axis column
carries a real continuum-level E33 violation (independent
5-point stencil confirms it: +1.85e-2 at (14,28), +2.25e-1 at
the corner), and the polished state's reads are not stable —
**M_MS_plateau = −0.986 (negative), J_asym = −145.94 vs
J_vol = 341.69** (note: J_vol ≡ nQ in reads_x2 is an identity,
T^t_φ = n·j^t, not an independent check; B6's real content is
J_asym vs J_vol). Off the axis column the state already sits at
gate-class levels (weighted p99 3.86e-3). Coordinator's call:
polishing a kinked seed is the wrong road — the TRF grind was
stopped at eval 867 (checkpoint preserved) and replaced by
**clean parameter continuation on the fork**: the fork's own
flat member ramped G = 0 → G_B in eighths, each stage
TRF-polished from the previous clean stage, with per-stage
axis-health gates (j=28 F2 max, F1=F2 BC residual, near-axis
slope-ratio kink metric) so no kink can form. Record:
`door2_ramp_results.json`.

**Ramp attempt 1 (Dec 3, 2026):** stage 1 (G_B/8) hit
4.9442e-3 in 24 evals and its midpoint (G_B/16) 4.0198e-3 in
2 evals — both under the 5e-3 stage gate with axis-equation
health at gate class (j28 F2 max 9.6e-3/4.1e-3; F1=F2 BC
1.5e-3/4.2e-4) — but the ramp self-blocked on the slope-ratio
kink metric (2.03/2.14 vs the 1.5 threshold). That threshold
was the coordinator's own heuristic, set from the kinked
seed's single d1 ratio (1.86) and never measured on a
known-clean state; a 2-eval perturbation of the verified-smooth
flat member cannot manufacture a genuine kink. Recalibration
ordered on evidence: the metric is being measured on the flat
member (known clean) vs the kinked lineage (known bad); if it
does not separate them it is decertified as a gate (kept as a
recorded measurement), and the ramp relaunches gated on the
equation-level quantities that do separate the states by
orders of magnitude (maxPDE, j28 F2 residual, F1=F2 BC
residual). Record: `DIAGNOSIS-kink-metric-2026-12-03.md`,
`door2_ramp2_results.json`.

**Kink-metric recalibration (Dec 3, 2026):** the slope-ratio
metric was measured on known states
(`DIAGNOSIS-kink-metric-2026-12-03.md`) and **decertified** —
the verified-clean flat member scores 2.2554, the HIGHEST in
the table, above both kinked states (1.99/1.95); the ≈2 ratio
is a property of the smooth near-axis field shape on this mesh.
The equation-level gates separate cleanly (f2_j28: kinked
1.36e-1/1.81e-1 vs clean 4.1e-3–9.6e-3, ~14–44×; F1=F2 BC:
kinked 6.4e-3/7.1e-3 vs clean ≤2.9e-3) and became the binding
stage gates for the relaunch (ramp2).

**Ramp attempt 2 (Dec 3, 2026) — BLOCKED at stage 2, with a
real signal:** stage 1 advanced clean (24 evals); stage 2
(G_B/4) reached maxPDE < 5e-3 on both its primary and its
halved retry, but the axis column's F2 residual grows
monotonically with G on the clean branch — 9.6e-3 (G_B/8) →
2.08e-2 (3G_B/16) → **4.08e-2 (primary) / 4.14e-2 (retry)**
at G_B/4, two independent paths agreeing — while the BC
residual stays ~2e-3. The 3e-2 axis gate (priced on the
seed-lineage separation) is crossed by the clean branch
itself between 3G_B/16 and G_B/4. Working diagnosis: the
branch's near-axis structure is under-resolved by the
uniform-in-x mesh. **x3 pass launched:** an axis-graded mesh
(nx 29→41, nodes clustered toward x=1), opening with the
decisive desk comparison — ramp2's G_B/4 state interpolated
onto x3 must show its axis-column residual drop ≥3× with no
solving, or the resolution diagnosis dies on the spot.
Record: `door2_ramp2_results.json`, `door2_x3_results.json`.

**x3 Step 0 (Dec 3, 2026) — resolution proof FAILED as
pre-registered:** ramp2's G_B/4 state interpolated onto the
axis-graded x3 mesh (last x-interval 6.1× finer; operator
verified — graded ghost correct, Jacobian FD 3.78e-10) shows
its F2 axis-column max at 3.885e-2 vs 4.139e-2 on x2 — a 1.07×
drop, far under the ≥3× proof bar
(`DIAGNOSIS-x3-mesh-2026-12-03.md`). No re-licence was spent.
Filed caveat, which the coordinator accepts as substantive:
interpolation inherits the coarse state's grid-scale structure
and cannot inject unresolved layer structure, so Step 0 cannot
separate a coarse-mesh discrete artefact from a genuine
sub-grid continuum layer. The separating experiment is an
actual bounded SOLVE on x3 (TRF from the interpolated G_B/4
state, diagnostic only — x3 is unlicensed, its numbers decide
whether the licence chain is worth building): column falls
below 1e-2 ⇒ artefact, licence justified; column stalls in
the 3–4.5e-2 band ⇒ the layer is real on both meshes and the
blocker gets named. Record: `door2_x3diag_results.json`.

**x3 polish diagnostic (Dec 3, 2026) — the wall was
substantially the coarse mesh:** TRF on x3 from the
interpolated G_B/4 state (800 evals, diagnostic only) pulled
the axis-column F2 max 3.885e-2 → **1.170e-2**, next column
8.19e-3 (ratio 1.43 — a normal truncation profile, not a
spike), masked maxPDE 6.02e-3, still descending at the cap
(`door2_x3diag_results.json`). The fine operator can represent
the branch. **x3 licence chain launched** (pre-gate → §5 gate
→ flat re-check → clean ramp → reads), record
`door2_x3_results.json`. One watch item carried forward: the
F1=F2 BC residual ROSE during the diagnostic polish
(2.0e-3 → 7.7e-3) — the ramp's stage gate holds it at 5e-3,
so any recurrence will show as a stage block, on the record.

**Cross-solve rule applied (Skyler, Dec 3, 2026):** under the
both-teams cross-solve rule, a desk mine of the Yang–Mills
team's record for transferable solver tools was commissioned
in parallel with the x3 chain; its memo lands at
`CROSSMINE-ym-for-door2-2026-12-03.md` and any transfer will
be recorded here and on the YM face.

**Cross-mine outcome (Dec 3, 2026):** the YM record (889
files searched) is thin on BVP solver numerics and rich on
instrument discipline. Evidenced NULLS for: Krylov/TRF rescue,
homotopy, mesh grading, pole-coordinate regularisation — the
x3 path has no YM precedent and none was needed. Transfers
taken onto this face: **T9** (price a statistic's own noise
before barring it — governs how the axis residual and the
reads are judged at landing), **T10** (the max-residual is the
most placement-sensitive read; the frozen §5 grammar judges
READS against scatter-priced bands, and the build's residual
bars stay build criteria, not verdicts), **T2 held in
reserve** (YM-validated damped-Newton/splu as a second-engine
cross-check if the x3 ramp stalls — agreement/disagreement of
two engines localises a wall), **T12 noted** (mesh-tied
parameter audit on refinement; no pathology seen — the x3
flat floor improved 6.4× over x2). The YM-side annotation of
this transfer is the parent session's to file (per the memo).

**x3 chain landings (Dec 3, 2026):** pre-gate PASS; **§5
reduction gate PASS on x3** (second licensed system);
flat re-check — maxPDE **9.8757e-4** (x2 floor was 6.2764e-3;
the graded mesh is a better discretisation of this problem,
independently of the axis question), Q = 996.0190 (dev
7.33e-4), J_vol = nQ exact. Ramp in flight from the x3 flat
member. Record: `door2_x3_results.json`, `gate_results_x3.json`.

**Runtime-restart event (Dec 3, 2026):** the first x3 chain
instance died between 11:36 (ramp stage 2 at eval 979, best
6.0647e-3) and 12:05 UTC — the known detached-process kill —
and a fresh instance relaunched at 12:05:03 UTC, re-passing
steps 1–2 with digit-identical gate numbers and proceeding
into the ramp. Run 1's stage-2 best state is preserved as
`door2_ramp3_ckpt_RUN1-stage2best.npz`; the relaunched ramp
re-derives its stages from the flat member by design.

**x3 ramp outcome (Dec 3, 2026) — BLOCKED at stage 2, on the
BC row alone:** stage-2 primary (TRF, 1500 evals) ended
marginal on all three gates (maxPDE 5.9593e-3, f2_axis
3.24e-2, bc 5.21e-3); the midpoint passed maxPDE (4.9866e-3)
and f2_axis (1.04e-2) but failed **bc = 5.503e-3 vs the
5e-3 gate**. The pattern is engine-shaped: TRF is an L2
engine and the ~104 F1=F2 BC rows are a negligible fraction
of ~21k rows, so TRF trades them away — bc sits at
5.2–7.7e-3 in every TRF-polished state tonight — while the
LM→Krylov-polished flat members reached bc 5.54e-4 (x3).
Coordinator's call: fix the engine, not the ruler — the
gates are unchanged. **Ramp4 launched:** identical ladder
and gates, each stage's polish now TRF followed by a
block-Krylov finish (the routine that produced the x3 flat
member's numbers), the stage end state chosen by
worst-gate-margin across both engines. Record:
`door2_ramp4_results.json`.

**Ramp4 outcome + BC anatomy (Dec 3, 2026):** the Krylov
finish did NOT rescue stage 2 — on the gravitating state it
plateaued at the TRF end values (primary margin stuck at
0.8390; midpoint Krylov pinned at maxres 5.503e-3). The
anatomy of that BC residual
(`DIAGNOSIS-bc-anatomy-2026-12-03.md`) shows a **broad smooth
plateau** (rings i=8–11, r≈1.4–1.9; argmax/neighbour 1.0003),
not a spike and not a discrete inconsistency: zeroing it via
F2 at the argmax ring costs the adjacent E33 row only
+2.9e-5 — the BC row does not fight the PDE rows. Both L2
engines simply under-price ~102 BC rows among ~21k. Ramp4
was stopped by the coordinator on this diagnosed plateau
(its remaining path had no route to G_B — the plateau grows
with G). **Ramp5 launched:** identical ladder, gates,
engines — the ONLY change is the objective: BC rows weighted
×50 in the TRF and Krylov residual/Jacobian. Weighting steers
the path, not the solution set; all gates are still
evaluated on the true unweighted residuals. Record:
`door2_ramp5_results.json`.

**Ramp5 outcome (Dec 3, 2026):** the BC upweight worked
exactly as the anatomy predicted at stage 1 (bc 4.110e-5,
81× inside) and at stage 2 the BC gate collapsed to 2.3e-4 —
but the weighted objective let the other two gates slip
(maxPDE 7.10e-3, f2_axis 7.13e-2); the midpoint then
flatlined in its Krylov finish (weighted maxres 7.848e-3,
rounds 7–10 unmoved) and the run died in a runtime restart
before printing its block. Three L2 attempts have now each
landed a different PAIR of the three stage gates at G_B/4.
**Stage-2 assault launched:** the untried lever is a
root-finding engine with no objective to trade with —
**damped Newton with direct sparse solve (splu) +
backtracking** (the Yang–Mills T2 transfer), tried from
three seeds (x3diag best / ramp5 stage-2 best / ramp3 run-1
stage-2 best), with an IRLS-TRF fallback. PASS = one state
holding all three gates at once. Record:
`door2_assault_results.json`.

**STAGE 2 LANDED (Dec 3, 2026) — via the cross-solve
transfer:** the damped-Newton assault (YM transfer T2:
splu direct solve + backtracking on worst-gate-margin)
took the ramp3 run-1 stage-2 seed and in 7 steps landed
**maxPDE 4.9268e-3, f2_axis 2.5109e-2, bc 4.4032e-3 —
all three stage gates held at once** (margin 1.0149),
saved as `door2_stage2_assault_PASS.npz`. splu is cheap
on this system (Jacobian nnz 402,210; ~0.5 s per
factorisation), so Newton is now the lead engine.
**Ramp6 launched:** stages 3→8 with Newton-led stage
polish (Newton → weighted TRF → Newton), then the final
G_B polish and the reads. Record:
`door2_assault_results.json`, `door2_ramp6_results.json`.
(The YM-side annotation of the T2 transfer is the parent
session's to file, per the cross-mine memo.)

## FINAL — the member landed and the reads are judged
## (Dec 3, 2026)

**Ramp6 (Newton-led) ran the ladder in minutes:** stages
3–8 each advanced on the Newton leg alone (stage maxPDEs
1.57e-3 / 9.14e-4 / 1.04e-3 / 2.67e-3 / 1.35e-3 / 2.97e-3),
and the final polish at G_B (Newton → TRF) landed
**CONVERGED: weighted maxPDE 2.119e-4** (bar 1e-3),
f2_axis 2.126e-3, bc 3.46e-6 — `spin_sol_gb85_x3_CONVERGED.npz`.
Base-grid (72×29) pricing state landed clean (4.84e-3) and
the Door-2 reads ran (rc=0): **`door2_reads_results.json`**.

Judged (Verdict Box, Dec 3, 2026):
- **VB-R380** — Gate 2 spinning conversion CONVERGED;
  identity reads: Q = 175.99/176.84, M_MS = 0.9463/0.9332,
  M_ADM = 0.8092/0.7404 (fine/base); B5′ regular (max 2m/r
  = 0.312); no ergoregion; B6 statistic 0.291 inside its
  priced band 0.844 (σ_JQ = 0.169; the asym extraction's
  grid-stable 0.71 ratio filed as the open texture).
- **VB-R381** — Door 2's owed reads: the j^μ
  characterisation on the converted member is complete
  (∇_μ j^μ = 0 exactly, the ansatz identity evaluated
  numerically; current exported to
  `spin_sol_gb85_x_current.npz`), and **kill condition
  (iii) FIRES**: margin −1.2359e-3/−1.2245e-3 at
  margin/(5σ) = −43.4 — j^μ is spacelike on a connected
  inner-core patch (17.9%/18.0% of support nodes,
  fine/base; `DIAGNOSIS-timelike-anatomy-2026-12-03.md`).
  The sharp j^μ-form foliation candidacy is dead; the
  FL-701 texture form is unaffected. The candidacy input
  is filed as a dated cross-reference addendum on the
  FL-701 record, mirrored on FL-701's Flush line; the
  FL-596 design face carries the Dec 3 closing addendum.

The commission is complete: the solver is diagnosed,
fixed, licensed on two successive forks, and converged;
the owed reads are landed and judged; FL-583 was verified
CLOSED (VB-R225/VB-R229) at the commission's start.
Bookkeeping: commitments register C-065 → DONE. *[Renumber note, Dec 3, 2026, fix-all-valid pass: that register entry was renumbered C-122 — the C-065 number belongs to the Dec 2 NQ-3 ruling entry; this commission's entry is now C-122 in the register's DONE section.]*

## C-110 axis-regularisation audit (Dec 3, 2026) — OA cancellation NOT the driver; fix does not apply cleanly

Desk audit of `spin_solver_x2.py` / `equations_x.json` (F2 solve row =
E33 alone), LIGHT work only — residual evaluations on saved
clean-branch states, no solves; the heavy slot was held throughout by
the in-flight x3 diagnostic (below). Scripts: `diag_c110_audit.py`,
`diag_c110_geo.py`.

**x3 diagnostic status at audit time (not landed):** still running
(started Dec 3 03:49 CST, heavy lock `DOOR2-X3DIAG`); at eval 772
(10:32 UTC) f2_axis_j40 = 1.1753e-2, masked maxPDE 6.0187e-3, still
descending slowly. That is in **neither** pre-registered band — above
the <1e-2 artefact threshold, well below the 3–4.5e-2 genuine-layer
band — so the artefact-vs-layer sequencing question stays open until
it lands or stalls.

**Structural finding.** E33's stored factored form is already
pre-cancelled by the sympy derivation: the entire geometry group
carries an explicit overall (x²−1) prefactor that the row's
1/(4r²(x²−1)) denominator removes exactly, and 4 of the 5 matter
groups are likewise divisible by (x²−1) (verified symbolically,
remainder 0). The numerator's remainder mod (x²−1) is exactly
32πG·PH²n²·exp(−2F2) ≠ 0 — i.e. **the one genuine un-regularised
axis division in the F2 row is the azimuthal matter term
T2 ∝ n²·PH²/(x²−1)**, regular analytically only because
PH ∝ (1−x²)^{n/2} at the axis (n = 1: PH² ∝ (1−x²)). There is no
(X−Y)/(x²−1) metric-combination division of the Ontañón–Alcubierre
λ=(A−H)/ρ² form anywhere in the row.

**Numerical finding — T2 is not the driver.** Group decomposition of
E33 at the axis-column argmax node (i=1, j=28, r=0.1153) on the clean
branch (group sums reproduce the solver residual exactly):
3G_B/16 state (`door2_ramp2_lastclean.npz`): net +2.0833e-2 =
geometry +2.3367e-2, T2 −3.7547e-3, T5 (PH gradients) +1.2193e-3,
rest ≤2e-6. G_B/4 state (`door2_ramp2_failed_UNCONVERGED.npz`):
net +4.1393e-2 = geometry +4.4641e-2, T2 −4.8108e-3, T5 +1.5623e-3.
Promoting PH²/(1−x²) to a regular variable could move the column by
at most ~5e-3, not cure 4.14e-2. (For the record: the candidate
regular field Φ̂ = PH/√(1−x²) does show a ~15% last-node deviation
from its smooth near-axis trend on both clean states — a real but
~1.5e-3-class error contribution inside T2, not the blocker.)

**The geometry group is a large-ratio analytic cancellation — but
evaluation-exact, so the OA fix has nothing to bite on.** Inside the
geometry group at the corner, O(2) terms cancel 219× (Σ|terms| 9.78
vs net 4.46e-2; 1809× at (12,28)): chiefly the pairs
F0_xx(1−x²)e^{−2F1}/r² (−2.2690 / +2.1914) and
F1_xx(1−x²)e^{−2F1}/r² (+1.9295 / −1.8636). Each pair shares a
single jet, so the cancellation is algebraic in the factored
evaluation, not a floating-point significance loss. Decisive check:
re-evaluating E33 on the G_B/4 clean state with independent 5-point
Lagrange x-jets (no solver stencils) gives +3.2924e-2 at the corner
node vs the solver-jet +4.1393e-2 — same sign, same order. The
axis-column residual is a genuine discrete-state E33 violation at
the corner, not an evaluation artefact; a λ-promotion targeting
evaluation cancellation would not be expected to move it.

**Disposition.** Cancellation in OA's form: **not present as the
driver** (one minor un-regularised matter division, measured and
bounded above). Regularisation-variable fix: **not implemented** —
it does not apply cleanly, for the reasons above; no fork was built
and no smoke solve was run (also barred by the occupied heavy slot).
What the column growth on the clean branch actually is remains the
in-flight x3 diagnostic's question (artefact vs genuine layer); if
it lands "genuine", the next lever is the corner row's conditioning
(219–1809× cancellation demanding ~0.05% jet identity at the
least-accurate axis-adjacent Dxx row), not mesh grading and not a
λ variable.


---

**Literature note — Dec 3, 2026 (outside-literature unstick sweep, Skyler's order):**
The published record contains this exact failure. Ontañón & Alcubierre,
"Rotating Boson Stars Using Finite Differences and Global Newton
Methods", arXiv:2103.13993 [gr-qc] (2021) — same architecture (2-D
finite differences, global Newton): the analytically-cancelling axis
combination λ=(A−H)/ρ² loses significance numerically; the failure
worsens as resolution *increases* and as field amplitude grows, and
"without regularisation our solver cannot converge at high amplitudes
precisely for this reason." Their fix: promote λ to a sixth
independent variable with its own regularised elliptic equation.
Corroborating: Grandclément, Somé & Gourgoulhon, arXiv:1405.4837 —
Lai's code "suffered from regularity issues at the rotation axis" and
returned a wrong M_max; their Kadath code solves for
multiplied-through regular combinations and parity bases instead of
evaluating the cancellations naively. Consequence for the live
blocker: the x3 graded-mesh non-result (1.07× vs the ≥3× proof bar)
is *predicted* by this diagnosis — refinement is expected not to cure
a cancellation defect — and is not evidence for a genuine axis
boundary layer. Licensed next step (registered as commitments C-110):
audit the F2 axis column for a hidden (X−Y)/sin²θ-type cancellation;
if present, implement the regularisation variable rather than further
mesh refinement, and run the Ontañón–Alcubierre diagnostic (promoted
variable vs naive divided form, their Fig. IX.10 test). Sweep record:
`~/workspace/your_files/literature-unstick-sweep-2026-12-03.md`.

---

**RELAUNCH after VM-restart kill — Dec 3, 2026, 12:05 UTC (06:05 CST), get-everything-moving pass (Skyler's order):**
The x3 licence chain (launcher PID 9650, chain PID 9656) was killed by the
~11:36 UTC VM restart; its own log ends at stage2 TRF eval=979
(maxPDE 6.0647e-03, checkpointed 11:36:23 UTC). The heavy lock it held
(`~/workspace/.heavy-lock`, owner `DOOR2-X3 9650`) was stale — owner PID
dead, no venv python running, and no other lane had relaunched it (the
only monitor present was a one-shot status sleeper that does not
relaunch). Actions taken: (1) the killed run's final checkpoint was
preserved byte-identical as `door2_ramp3_ckpt_killed-2026-12-03-1136UTC.npz`
(173,872 B) before any overwrite; (2) the checkpoint itself was verified
under the programme venv — loads clean, keys {r, x, w, G, F0, F1, F2, W,
PH} on the 104x41 grid, all fields finite; (3) the stale lock was
removed and the chain was relaunched via its existing launcher
(`launch_door2_x3.sh`, new launcher PID 4721, chain PID 4727, heavy slot
acquired 12:05:03 UTC). Driver semantics, stated plainly: the ramp
driver's checkpoint is a best-state save (write-only in the driver);
the chain's designed restart re-runs steps 1-3 and re-enters the ramp
from the flat seed — stages 0-1 are cheap (stage 1: 25 evals) and
stage 2's TRF restarts from the stage-1 clean state, so eval numbering
restarts. RELAUNCH VERIFIED from the chain's own log: fresh PROGRESS
from 12:05 UTC (step1 pregate PASS, step2 reduction gate, step3 flat
polish), and by 12:16-12:17 UTC stage2 TRF was running again
(eval=37-38, maxPDE improving, checkpointing to door2_ramp3_ckpt.npz).
No duplicate was started (single chain process confirmed by ps).
