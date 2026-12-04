# DESIGN — THE SPINNING CONVERSION (FROZEN)

## STATUS — FROZEN DESIGN, BUILD AUTHORISED

**Frozen Nov 29, 2026**, on Skyler's Gate-2 ruling (voice call,
~20:33 CST: "launch it right now go"), accepting the recommendation
package put to him that evening in full:

1. **The design is FROZEN** as scoped in the Nov 28, 2026 desk study
   (`STUDY-DESIGN-spinning-conversion-einstein-house-2026-11-28.md`),
   which this document supersedes as the governing design. Where this
   document and the study differ, this document governs.
2. **The B3′ spinning-clock row is STRUCK** (see §4).
3. **The 2-D axisymmetric solver build is AUTHORISED** and launched,
   fail-closed on the n = 0 reduction gate (§5) before any spinning
   number counts.

**Expansion ruling (same call, ~20:35 CST)** — recorded here because
it changes the build plan:

- **BOTH-ARMS RULE:** the dark-sector path carries both members of
  his field through every gate as parallel arms. **Arm 0** = the
  non-spinning member, already converted and judged in FL-631
  (VB-R262 / VB-R268). Arm 0 is NOT rebuilt and NOT re-judged; its
  judged numbers are the comparison standard. **Arm 1** = the
  spinning member — this build. Every gate read is produced for both
  arms where the gate applies.
- **DEVELOP-EVERYTHING AUTHORISATION:** everything the path needs
  beyond the solver itself (reduction-gate harness, B6 read, B7
  read, arm-comparison read, pricing/instrument work) is authorised
  to be developed, sequenced under standing discipline.
- **QC FILTER (Skyler's explicit instruction):** before building any
  test on this path, run the three-way QC check (published
  literature / Skyler's own judged record / in-programme duplicates)
  and record the outcome on the item's face. A test that fails QC is
  not built; its QC death is recorded in the PATH file
  (`PATH-dark-sector-einstein-house-2026-11-29.md`). The QC record
  for every item in this design is in §3.

Fences, inherited verbatim from FL-630/FL-631 and the Nov 28 study:
this is the LABELLED VARIANT (ECF) line — the frozen home model
(m = 1, λ = 1, γ_sextic = 0.5, V(s) = s − s² + ½s³, s = f²) is NEVER
modified. Hypothesis-only: every statement is in-model; no units
anchor exists (FL-520 §6); no real-world claim is made. The home
model is paused under the Nov 28, 2026 order — this is
Einstein-house work only; FL-633 is not touched. Lane: home/desk
statics, one heavy job at a time, FL-655's supervised run
(fl655.service) not disturbed.

Path filing: `PATH-dark-sector-einstein-house-2026-11-29.md`,
Gate 2.

---

## 1. SCOPE (frozen)

- **System:** Einstein's equations with his frozen field as matter
  (ECF), the exact normalisation of `fl630-build/fl630_solver.py`
  (action density R/(16πG) − (∂Φ*·∂Φ) − V(|Φ|²); G_μν = 8πG T_μν;
  the spherical reduction of the build's system must be that
  solver's ODE system identically — enforced by the §5 gate).
- **Couplings inherited, not re-derived:** Variant A at
  **G_A = 0.0090293**; Variant B at **G_B = G* = 0.0056214**. No new
  anchor rule. Non-existence at a judged coupling is a verdict about
  the conversion, not a licence to re-anchor.
- **Member:** Φ = φ(r,θ)·e^{i(ωt − nφ)}, **n = 1, even parity only**,
  stationary axisymmetric metric in the Kleihaus–Kunz form (four
  functions of (r,θ), dragging function W with g_tφ ≠ 0). n = 2 and
  negative parity are out of scope.
- **Statics only.** Dynamical stability is fenced out as
  undecidable by statics (§7).

## 2. THE TWO ARMS AND THE JUDGED BASELINE (Arm 0)

Arm 0's judged anchors (FL-631, VB-R262; verified from the archived
profiles `fl631-build/anchor{A,B}_base.npz` at freeze time — the
stored profiles satisfy the FL-630 ODE system in the stored gauge
to ~6×10⁻⁷, the numeric-derivative floor; stored ν is the
infinity gauge, so the stored tone is ω_phys):

| | G | f(0) | ω_phys | M_ADM | R_99 | max 2m/r |
|---|---|---|---|---|---|---|
| Variant A | 0.0090293 | 1.0633 | 0.74748 | 0.47833 | 4.784 | 0.3030 |
| Variant B | 0.0056214 | 1.0633 | 0.77312 | 0.44123 | 5.344 | 0.2409 |

Arm-0 anchor charges (NOT in FL-631's filed reads; derived at freeze
time from the archived anchor profiles via the Noether functional
Q = 8π∫ ω e^{−ν+λ} f² r² dr, e^{λ} = (1−2m/r)^{−1/2} — a read of
judged output files, not a re-run and not a re-judgement):

| | Q | M_ADM/Q |
|---|---|---|
| Variant A | 55.5855 | 0.0086052 |
| Variant B | 83.3120 | 0.0052961 |

These are the comparison standard for the §6 arm-comparison read.

## 3. QC THREE-WAY CHECK — ON THE FACE, PER ITEM

**(a) The spinning conversion (the design as a whole).**
Literature: rotating boson stars with the solitonic potential are a
worked published family (Kleihaus–Kunz–List, PRD 72 (2005) 064002;
Kleihaus–Kunz, PRD 77 (2008) 064025; review arXiv:2204.06374;
Siemonsen & East, arXiv:2011.08247) — the family is covered; his
member at his two judged couplings, with his coefficient set, under
FL-631's inherited benchmark grammar, is not in print. Own record:
FL-631 judged the spherical member (VB-R262/VB-R268); the home spin
record (FL-564 J = m·Q; FL-598; C-6) is a different house, used
read-only for comparison (Q5). Duplicates: none in-programme —
FL-633 is the home C-6 ensemble, untouched. **Outcome: GENUINELY
NEW** (as filed Nov 28, 2026, Einstein-house Thread 3).

**(b) The n = 0 reduction gate (§5).** Literature: standard
practice (a new solver is licensed against known solutions).
Own record: the gate PATTERN is **already covered** — FL-631's own
gates (archived-profile read, flat limit, Fork-4 coupled point
reproduced exactly, twin-path ≤10⁻⁶). Duplicates: none.
**Outcome: GENUINE RESIDUE** — shrunk to exactly what's missing:
the two judged anchors of §2 reproduced by THIS solver. Nothing
else is gated here.

**(c) B6 — J vs nQ (§6).** Literature: J = nQ is an analytic
identity of the ansatz in print (KK 2005). Own record: the home
house verified J = m·Q (FL-564) — different system, not a
substitute. Duplicates: none. **Outcome: GENUINELY NEW** for his
converted member; the bar is an instrument licence, not a discovery
claim (a FAIL is an instrument verdict, fail-closed).

**(d) B7 — no-slow-rotation branch structure (§6).** Literature:
the family law is stated in print ("there are no (infinitesimally)
slowly rotating Q-balls", KK 2008). Own record: home shape is the
same (C-6, adopted Nov 27, 2026) — again a different house.
Duplicates: none. **Outcome: GENUINELY NEW** for his member at his
anchors.

**(e) Ergoregion census (§6).** Literature: ergoregions mapped on
the published branches at other couplings (KK 2008). Own record:
none. Duplicates: none. **Outcome: GENUINE RESIDUE** — shrunk to a
measurements-only census at his two anchors. No bar; the Friedman
instability expectation is labelled implication, never a verdict.

**(f) Arm-comparison read — E/Q at matched charge (§6).**
Literature: M and Q are reported for both families in print, but
no published read prices his two converted members against each
other at matched Q and judged G. Own record: Arm-0 side is
**already answered** at the anchors for M_ADM (VB-R262) and derived
for Q (§2); Arm-1 side does not exist. Duplicates: none.
**Outcome: GENUINE RESIDUE** — the comparison itself, at matched
charge, at G_A and G_B. If Arm 1's charge range at a variant does
not reach Arm 0's anchor charge, the read files measurements-only
with both ranges stated; no extrapolation.

**(g) B1′ tails (asymptotic cross-checks, §6).** Literature/own
record: the pipeline grammar is **already covered** by FL-631's B1
(same tail-fit pattern, control through the identical pipeline).
**Outcome: GENUINE RESIDUE** in a cross-check role only — M_ADM and
J from asymptotics vs volume integrals, agreement reported, no
independent bar.

**(h) B2′ / B4′ rotating light-bending and orbit reads (study §7).**
Literature: prograde/retrograde reads on rotating boson-star
backgrounds exist generically; for his member, **genuinely new**.
**Sequencing decision (not a QC death):** NOT built in this pass.
They are licensed only after B6 licenses the solver's reads, and
the governing brief for this pass scopes the first spinning solves
to existence + B6 + B7 + the arm comparison. They remain frozen
draft bars of the study, available to a successor pass.

**(i) Q5 flat-limit tie (study §5).** **Genuinely new** as a
comparison (converted flat limit vs home FL-564's judged reads,
read-only). **Sequenced later:** it needs G→0 branch-following of
the axisymmetric solver, which is a successor tranche after the
anchor branches exist.

**QC deaths on this path so far:** none. (The B3′ row's removal is
Skyler's freeze ruling, §4 — not a QC death.)

## 4. B3′ — STRUCK

The study's draft B3′ row (rotating clock statistic) is **struck
from this design** by the freeze ruling. Stated reason: the
non-spinning clock is already judged in FL-631 (VB-R268: the
converted clock is Einstein's, β_conv = 1.00110 (A) / 1.00081 (B));
the spinning clock statistic is to be defined only after the
solver passes its §5 reduction gate, in a successor amendment that
prices its own instrument first (Amendment-1 rule: no imported
headroom, bands from the instrument's measured scatter). No clock
read is taken in this design.

## 5. THE REDUCTION GATE (fail-closed, before all bars)

Before any n = 1 number counts, the axisymmetric solver at n = 0
must reproduce BOTH Arm-0 anchors of §2, using the anchor
construction mirrored from FL-631: φ(0) = f(0) = 1.0633 fixed,
ω_phys the eigenvalue, at G_A and at G_B.

- **Reads:** ω_phys, M_ADM, R_99, per anchor, on a base/fine grid
  pair of the new solver.
- **Pricing rule (frozen here, before any gate number exists):**
  for each read, σ_pair = the relative base/fine scatter of that
  read in the gate run itself; the gate band is
  **max(5σ_pair, 2×10⁻² relative)** against the judged value.
  (Basis: FL-631's own anchors were priced by base/fine pairs; a
  first cohomogeneity-2 instrument is licensed at its own measured
  noise with a 2% floor, stated in advance — not imported headroom:
  if the solver's own scatter is worse than the floor, the scatter
  governs.)
- **GATE PASS** = every read at both anchors inside its band.
  **GATE FAIL** = stop. Instrument verdict; diagnose; no n = 1
  read is taken with an unlicensed solver. The failure and the
  numbers are filed either way.
- Constraint residuals (the Einstein components not used in the
  solve) are printed in the gate log as an independent check.

## 6. FROZEN BARS — ARM 1 (after the gate)

Grammar inherited from FL-631: fail-closed, control through the
identical pipeline, bands priced from the instrument before any
verdict is read. σ values are measured in the build's pricing
pass and printed beside each bar in the results file.

- **B5′ — EXISTENCE (per variant):** a regular n = 1, even-parity
  family solves at the variant's judged G over a stated ω-interval:
  regularity = max 2m/r < 1 on the equatorial plane (areal form),
  residuals under the priced bar, φ = 0 on the axis and at the
  centre (torus regularity). Landing: EXISTS / DOES NOT EXIST at
  this anchor.
- **B6 — J vs nQ (instrument licence):** |J − nQ| / Q ≤ band,
  band = max(5σ_JQ, control term), σ_JQ priced from the two
  independent J extractions' (volume integral; asymptotic dragging
  coefficient) disagreement across the base/fine grid pair.
  PASS licenses every other Arm-1 read; FAIL voids the run's reads
  (fail-closed).
- **B7 — NO-SLOW-ROTATION (branch structure):** the n = 1 branch,
  followed to its weak-field endpoint at fixed G, keeps J/Q = 1
  (within B6's band) at every rung and does not connect to the
  spherical family: the endpoint is a branch endpoint (turning
  point or ω-boundary), not a J → 0 limit. Landing:
  BORN-NOT-TAUGHT STRUCTURE CONFIRMED / BRANCH CONNECTS (the
  latter contradicts print and triggers a why-diagnostic,
  instrument first).
- **ARM-COMPARISON READ (both arms, per the both-arms rule):**
  E/Q ≡ M_ADM/Q of Arm 1 vs Arm 0 at matched charge and coupling,
  per variant, against the §2 baseline (Arm-0 anchor M/Q:
  0.0086052 (A), 0.0052961 (B); matched-charge Arm-0 values off
  the anchor are read from FL-631's archived ladder profiles /
  the validated FL-630 solver through the identical Noether
  functional — baseline reads, not re-judgements). First-class
  output: which member is the cheaper seat, and by how much,
  with the pricing scatter printed.
- **B1′ — TAILS (cross-check role, §3g):** M_ADM from metric
  falloff and J from the dragging coefficient vs the volume
  values; agreement reported with the pair scatter.
- **ERGOREGION CENSUS — MEASUREMENTS ONLY (no bar):** per rung,
  whether g_tt > 0 anywhere, and the ω/compactness of first onset
  per variant.

## 7. FENCES

- **Dynamical stability is OUT.** Statics cannot decide it (the
  m = 1 non-axisymmetric instability question, Siemonsen & East
  arXiv:2011.08247, is potential-dependent and needs 3+1
  evolution). An EXISTS landing is existence + branch structure
  only; no viability claim is filed.
- **Ergoregion ≠ instability verdict** (census is measurements;
  Friedman is labelled implication).
- **Far-field reads pass near-by-construction** once Einstein's
  equations are solved correctly (FL-631 §6 lesson): the teeth of
  this design are B5′, B7, and the arm comparison.
- Tone labels carry the gauge note (ω_phys, infinity gauge, only).
- No units anchor; no real-world claim; hypothesis-only,
  in-model language throughout.

## 8. BUILD DISCIPLINE (standing, restated for this build)

- Interpreter: `~/workspace/research/sttaz-v2/venv/bin/python`.
- Every run emits own-log GATE / PROGRESS heartbeat lines from the
  start; runs longer than ~15 min checkpoint (atomic temp-file +
  rename) and resume from checkpoint on relaunch.
- One heavy job at a time on this VM; FL-655 (fl655.service) is
  running under supervision and is not disturbed; heavy phases
  are sequenced and state-checked before starting.
- Verdicts only from real output files; bars frozen before
  numbers are read (this document); no observational/real-data
  claims — solver + statics only.

---

*Frozen Nov 29, 2026. Governing study:
`STUDY-DESIGN-spinning-conversion-einstein-house-2026-11-28.md`.
Parent record: FL-631 / VB-R262 / VB-R268; path filing:
`PATH-dark-sector-einstein-house-2026-11-29.md` (Gate 2).
Literature: Kleihaus–Kunz–List PRD 72 (2005) 064002;
Kleihaus–Kunz arXiv:0712.3742; Boson Stars review
arXiv:2204.06374; Siemonsen & East arXiv:2011.08247 — all open
sources.*
