# RESULTS — FL-630: CONVERT THE FIELD INTO AN EINSTEIN FABRIC, THEN TRY TO BREAK IT

## PHYSICS / STTAZ — LABELLED VARIANT (ECF). The frozen home model
## (m = 1, λ = 1, γ_sextic = 0.5, V(s) = s − s² + ½s³) was never
## modified. Hypothesis-only fence stands: every sentence below is
## an in-model statement; no units anchor exists (FL-520 §6) and no
## real-world claim is made anywhere in this file.
## Design: STUDY-DESIGN-fl630-einstein-conversion-break-test-2026-11-25.md
## (frozen Nov 25, 2026). Execution authorised by Skyler, voice call
## Nov 25, 2026 ~23:31 CST ("get it all done and get it launched") —
## a one-item exception to the physics pause, for this item only.
## Build + runs: fl630-build/ (fl630_solver.py, fl630_step1_anchor.py,
## fl630_step1b_f0scan.py; logs step1_run.log, step1_run2.log,
## step1b_run.log; state step1_state.json, step1b_state.json).

---

## VERDICT: BREAKS AT EXISTENCE — KILL K5 FIRES AT B5

**No coupling G_E > 0 satisfies the design §2 matching condition
at the anchor, so the converted fabric (ECF) cannot be anchored
and does not exist as the design defines it. Per the frozen
execution order (B5 first, fail-closed), B1–B4 did not run.
K1–K4 never fired; the K3 two-horn clock kill was never reached —
neither horn lands, because there is no converted system for the
clock benchmark to read.**

The matching condition (§2): G_E fixed once at the anchor rung
(ω = 0.85, f(0) = 1.0633 as in FL-525/Fork 4) by "the converted
lump's ADM mass equals the frozen lump's judged energy
E = 336.7395" (gate-verified below), then frozen. It fails under
BOTH readings the programme's conventions offer:

- **Geometric reading — M_ADM = m(∞) = 336.7395.** Across the
  whole mapped (G, f0) plane the largest ADM mass found is
  **0.7051** (G = 0.005, f0 = 1.45, ω = 0.576); on the anchor
  branch it peaks at **0.4812** (G = 0.01). Shortfall at the
  anchor tone: a factor ~475. Worse, the target is unreachable
  in principle for ANY regular member of this family: the
  field's tail decays at rate √(1−ω²) = 0.527 at ω = 0.85
  (scale 1.90 — the FL-238 screening length), so essentially
  all mass sits inside r = 25, and regularity (2m(r)/r < 1)
  caps M_ADM < 12.5. The target 336.74 is ~27× above that
  ceiling: reaching it would put a horizon at lump scale —
  K5's pre-registered shape, verbatim.
- **Programme reading — E_ADM := M_ADM/G_E = 336.7395** (the
  F4-1 convention: E_ADM is "the curved-space analogue of the
  flat energy integral", the charge Fork 4's N4 tracking
  compares against E). E_ADM equals 336.7395 only in the limit
  G_E → 0 — i.e. only for the un-converted model. At every
  G_E > 0 it falls short, monotonically, on both anchor
  parametrisations (tables below): 299.2 already at
  G_E = 10⁻⁴, 175.4 at 10⁻³ on the fixed-tone branch, 42.8
  at 10⁻². The matching equation's only root is the trivial
  one: no conversion.

**Design-gap note (recorded on the face, per fail-closed
discipline):** §2's matching condition as written admits no
non-trivial root — under the E_ADM convention it is satisfied
identically at G_E = 0 and nowhere else; under the geometric
convention its target sits above the family's regularity
ceiling. This is the mechanism of the K5 landing, not a
mid-run improvisation: K5 pre-registers "the ADM charge
failing to exist" as a break-at-existence shape, and that is
exactly what the anchor scan measures. Any re-anchoring of
G_E (e.g. by a compactness target, or by the record's own
crossing G* = 0.0056214) is a NEW design decision — named
here as the residue, not taken. See the labelled implication
section for what the literature does instead.

---

## 1. INSTRUMENT GATES (all PASS, from the runs' own logs)

Own-log line, step1_run.log:
"GATE PASS - all step-1 gates green (archived read, solver
flat limit, F4-1 reproduction, twin path A/B agreement)"

- **GATE 1 — archived-profile read.** deficit_read on the
  archived FL-294 G = 0 profile: A = 0.061215, γ = 0.942316,
  E = 336.7395, D_inf = 27.653, D_max = 48.017 — the judged
  anchor values; E_anchor = 336.7395 confirmed as the
  matching target.
- **GATE 2 — solver flat limit + F4-1 reproduction.** New
  solver, G = 10⁻⁶: ω_phys = 0.850172, flat E = 336.251
  (0.15% from judged 336.7395). At G = 5×10⁻⁴ it reproduces
  Fork 4's published coupled point **exactly**: ω_phys =
  0.845973 (target 0.845973), M_ADM = 0.115781 (target
  0.115781).
- **TWIN CHECK — path A (solve_bvp) vs path B (independent
  IVP shooting, brentq on ω).** At G = 5×10⁻⁴, f(0) = 1.0633:
  path B ω = 0.845973, M_ADM = 0.115781 — agreement with
  path A to all printed digits (≤10⁻⁶ relative). The
  converted-solver family passes its twin check.
- **P-630 pricing state for B5: PRICED.** Control = the
  flat-limit solve (recovers judged E to 0.15%, ω to
  2×10⁻⁴); mesh/twin scatter on M_ADM ≲ 10⁻⁶ relative.
  The measured shortfalls (factor ~475 in M_ADM at the
  anchor tone; 160–290 units in E_ADM) exceed the noise
  scale by five-plus orders of magnitude — the landing is
  a measurement, not an instrument artefact, and it
  survives the doubling/twin test that K5 names as its
  discriminator. B1–B4 bars were never frozen: the tranche
  for those rows is moot after K5 (they are NOT RUN, which
  the design's grammar distinguishes from measurements-only).

## 2. THE ANCHOR LANDSCAPE (the B5 evidence)

Mode A — anchor branch as FL-525/Fork 4 parametrise it
(f(0) = 1.0633 fixed, ω eigenvalue), continuation in G:

| G | ω_phys | M_ADM | E_ADM | max 2m/r |
|---|---|---|---|---|
| 1e-4 | 0.8509 | 0.0299 | 299.18 | 0.011 |
| 2.5e-4 | 0.8497 | 0.0665 | 266.04 | 0.025 |
| 5e-4 | 0.8460 | 0.1158 | 231.56 | 0.044 |
| 1e-3 | 0.8370 | 0.1903 | 190.26 | 0.077 |
| 3e-3 | 0.8042 | 0.3534 | 117.81 | 0.167 |
| 4e-3 | 0.7909 | 0.3969 | 99.23 | 0.199 |
| 5e-3 | 0.7794 | 0.4272 | 85.44 | 0.226 |
| 5.6e-3 | 0.7733 | 0.4408 | 78.71 | 0.240 |
| 7e-3 | 0.7611 | 0.4628 | 66.12 | 0.269 |
| 0.01 | 0.7425 | 0.4812 | 48.12 | 0.316 |
| 0.015 | 0.7285 | 0.4705 | 31.37 | 0.368 |
| 0.02 | 0.7295 | 0.4412 | 22.06 | 0.400 |
| 0.03 | 0.7599 | 0.3773 | 12.58 | 0.434 |

(G = 2e-3 failed once on a continuation step and is covered
by the f0-scan at neighbouring G; G ≥ 0.05 returned no
continuation solution — recorded as solver failure, NOT a
nonexistence claim, and immaterial: the E_ADM = M_ADM/G
bound there is ≤ 12.5/0.05 = 250 < 336.74 even at the
regularity ceiling.) M_ADM peaks at G ≈ 0.01 and turns
over — the branch's maximum-mass point. E_ADM decreases
monotonically from its G → 0 limit of 336.7395.

Fixed-tone branch (ω = 0.85 exactly, f(0) by interpolation
across the f0-scan, step1b):

| G | f(0) | M_ADM | E_ADM |
|---|---|---|---|
| 1e-3 | 1.0401 | 0.1754 | 175.35 |
| 5e-3 | 0.8962 | 0.3443 | 68.86 |
| 0.01 | 0.7138 | 0.4283 | 42.83 |

(G = 0.02, 0.03: ω = 0.85 not bracketed for f(0) ≥ 0.5 —
ω_max = 0.8498 / 0.8201 — and E_ADM on that side is ≲ 25.)

Full (G, f0) scan: 50 solves, f0 ∈ [0.5, 3.0],
G ∈ {0.001, 0.005, 0.01, 0.02, 0.03}; plane maximum
M_ADM = 0.7051. Converted solutions are regular everywhere
they were found (max 2m/r ≤ 0.495) — the branch is a
healthy boson-star family; it simply never carries the
anchor's judged energy in either charge.

## 3. BENCHMARK LEDGER (execution order, fail-closed)

- **B5 Existence / anchor: FAIL — K5 FIRES** (above).
- **B1 Newtonian tail / G-universality: NOT RUN** (K5
  upstream). K1 not fired.
- **B3 Clock/Shapiro β_conv: NOT RUN.** K3's horns: neither
  — the collision the design staged (β_conv = 1 vs his
  judged β ≈ 0.55) is never reached, because the system it
  was to be read on cannot be anchored. Stated plainly:
  the conversion does not survive long enough to be either
  Einstein's fabric or his.
- **B2 Light bending γ_metric: NOT RUN.** K2 not fired.
- **B4 Perihelion-type read: NOT RUN** (was expected to
  stay unpriced in any case). K4 not fired.
- **B6 Ripple sector:** untouched, as designed — the
  field's ripples stay massive (FL-493); no read taken.

**Suite landing: BREAKS AT EXISTENCE (B5).**

## 4. WHAT THIS DOES AND DOES NOT TOUCH

- FL-520's LIMIT FAILS stands exactly as filed — it judged
  the uncoupled model + readout; this item judged the
  conversion's anchoring, a different object, and FL-520
  is not re-judged here.
- Fork 4 is untouched: its question (the law behind his
  judged shapes) and its queue (F4-9 next) are unchanged.
  This build reuses its C0 machinery only as a gate
  (reproduction to all printed digits).
- The frozen model is untouched; every solve above is the
  labelled ECF variant.
- The stiffness read, H-77, and all other paused physics
  are untouched. This item was the one authorised idea.

---

## IMPLICATION — LABELLED, NOT PART OF THE VERDICT
## (literature dig, per standing rule; read as implication only)

- **The published construction never anchors G this way.**
  In the boson-star literature (Kaup 1968; Ruffini &
  Bonazzola 1969; Colpi, Shapiro & Wasserman 1986 for the
  solitonic branch; Liebling & Palenzuela 2012 review),
  G — equivalently the Planck scale in field-mass units —
  is the free dial that sets the star's geometric mass;
  nobody fixes it by demanding the ADM mass equal the
  uncoupled lump's flat-space energy. Solitonic stars do
  reach very large ADM masses, but they do it by growing
  in radius as they grow in mass, holding compactness
  2M/R at or below ~0.5. Skyler's anchor lump carries
  E = 336.7 inside a size-~5 object: at face value that is
  2M/R ~ 130, deep inside its own Schwarzschild radius.
  The K5 landing is therefore, in the literature's
  language, a statement about the *matching condition's
  scale*, not a discovery that his field misbehaves
  inside Einstein's equations — across the whole mapped
  branch the converted objects are ordinary, regular
  boson-star-family solutions.
- **The honest residue the literature points at:** a
  conversion anchored by a *dimensionless* condition
  (a compactness target, a tone-and-charge match, or his
  own record's crossing G*) would exist and could then
  face B1–B4 — but its far field would be Einstein's
  almost by construction (the design §6 weakness), and
  the B3 clock collision would remain the only sharp
  tooth. Choosing such an anchor is a design decision
  for Skyler; nothing in the published record chooses it
  for him.
- Nothing in this result bears on real-world
  scalar-tensor bounds (e.g. Cassini): no conversion was
  anchored, so no converted prediction exists to bound.

---

*Judged Nov 25, 2026 from the runs' own logs and state
files in fl630-build/. Verdict filed as VB-R260. FL-630's
Flush List face updated to JUDGED — BREAKS AT EXISTENCE
(K5). HOW-IT-WAS-DONE narration: HOW-IT-WAS-DONE-fl630-
2026-11-25.md alongside this file.*
