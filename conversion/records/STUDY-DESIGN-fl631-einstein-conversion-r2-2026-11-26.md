# STUDY + FROZEN DESIGN — FL-631: EINSTEIN CONVERSION, ROUND 2 —
# RE-ANCHOR BY DIMENSIONLESS RULES (RUN-ALL-PATHS, TWO VARIANTS)

## PHYSICS / STTAZ — LABELLED VARIANT (ECF), successor to FL-630.
## The frozen home model (m = 1, λ = 1, γ_sextic = 0.5,
## V(s) = s − s² + ½s³) is NEVER modified. Hypothesis-only fence
## stands: every statement is in-model; no units anchor exists
## (FL-520 §6); no real-world claim is made anywhere in this file.
## Commissioned: Skyler, Nov 26, 2026 ("Get to work" on the
## reality-first / work-inside-their-model line; FL-630's judged
## residue named the two re-anchor rules; his standing
## RUN-ALL-PATHS rule runs BOTH as parallel labelled variants).
## Parent design: STUDY-DESIGN-fl630-...-2026-11-25.md (frozen) —
## its §2 conversion (route (a), ECF), §4 benchmark grammar
## (B5 → B1 → B3 → B2 → B4, fail-closed) and §5 QC are inherited
## verbatim except where this file replaces the §2 matching
## condition. Verdict on the parent: VB-R260, BREAKS AT
## EXISTENCE (K5) — the mass-matching condition has no solution.

---

## 1. WHAT CHANGES, AND ONLY THAT

FL-630 fixed the new coupling G_E by demanding the converted
lump's ADM mass equal the frozen lump's judged energy
E = 336.7395. Judged impossible (VB-R260): M_ADM peaks at
0.4812 on the anchor branch; the target also sits ~27× above
the family's regularity ceiling. This successor replaces
ONLY the anchor rule, with the two dimensionless rules
VB-R260's residue named, run as parallel variants:

**VARIANT A — compactness anchor.** G_A is the smaller root of
  C(G) ≡ 2·M_ADM(G) / R_99(G) = C* = 0.20
on the anchor branch (mode A: f(0) = 1.0633, ω eigenvalue),
where R_99 is the radius enclosing 99% of the ADM mass.
Stated before solving, from the judged FL-630 landscape:
C rises monotonically on the branch from 0.0081 (G = 10⁻⁴)
through 0.1818 (G = 0.007) and 0.2065 (G = 0.01) to its
family maximum 0.2257 (G = 0.02), then falls (0.2016 at
G = 0.03). C* = 0.20 is ~89% of this family's own maximum
compactness — a strongly relativistic member, on the RISING
(stable) side of the turning point. The smaller root is
taken by the standard boson-star stability rule: the branch
before the maximum-mass/compactness turning point is the
stable branch (Colpi–Shapiro–Wasserman 1986; Liebling &
Palenzuela 2012 review). Expected G_A ≈ 0.0086 (interpolated;
the solve decides).

**VARIANT B — crossing anchor.** G_B = G* = 0.0056214 exactly
— his own record's crossing point (FL-294, VB-R73: the
deficit readout's γ crosses Einstein's value there,
γ = 0.99999931; independently reproduced FL-500, VB-R182).
From the FL-630 landscape at G = 0.0056: anchor solution
ω_phys = 0.7733, M_ADM = 0.4408, C = 0.1648, max 2m/r = 0.240.

Both variants then face the full FL-630 benchmark suite.
The variants are independent: a kill on one does not stop
the other (run-all-paths).

## 2. INSTRUMENTS (inherited, validated, unmodified)

fl630-build/fl630_solver.py is imported, never edited
(solve_modeA / solve_modeB / flat_reads / deficit_read).
Build gates re-run before any variant solve (fail-closed):
GATE 1 archived-profile read (E = 336.7395); GATE 2 flat
limit + F4-1 reproduction (ω = 0.845973, M_ADM = 0.115781);
TWIN path A/B agreement at G = 5×10⁻⁴. These are FL-630's
own gates with FL-630's own tolerances.

Reads (all on a variant's converted solutions; anchor =
mode A at (G_v, f(0) = 1.0633); ladder = mode B at
ω ∈ {0.75, 0.80, 0.85, 0.90, 0.95}, tone-continued):
- Exterior stations: r ∈ [r_s, 38], r_s = smallest r ≥ 10
  with f² < 10⁻⁷ on that solution.
- Clock depth Φ_t(r) ≡ −ν(r); space depth Φ_s(r) ≡ m(r)/r.
  Fits over stations: Φ_t = a_t/r + b_t/r², Φ_s = a_s/r +
  b_s/r² (least squares). For an exact Schwarzschild
  exterior a_t = a_s = M_ADM identically.
- **B1** tail exponent p: power fit Φ_t ≈ c·r^(−p) over
  stations; GR target p = 1. G-universality: per ladder
  rung, G_eff ≡ a_t / E_flat(rung) (E_flat = flat_reads E
  on the rung's own profile at its w_phys); read = max
  relative deviation of G_eff across the five rungs.
- **B3** clock: β_conv ≡ a_s / a_t. GR target 1; his judged
  record β ≈ 0.55 (FL-319) / 0.515 at depth (FL-614).
  K3 two-horn, inherited verbatim: β_conv = 1 in band →
  CONVERSION SURVIVES AS EINSTEIN, BREAKS AS HIS FABRIC
  (Horn A); β_conv ≠ 1 out of band → NOT EINSTEIN'S FABRIC
  (Horn B). Corroborating measurement (no kill of its own):
  radial Shapiro excess delay, r 12 → 38, variant vs
  same-integrator Schwarzschild control at M = M_ADM.
- **B2** light bending (GEOMETRY-ONLY): null-geodesic
  deflection α(b) at b ∈ {15, 20, 30} integrated in the
  converted metric (Schwarzschild tail beyond r = 40 at
  M_ADM), read as R_α = α / α_control, α_control = the
  same integrator on the analytic Schwarzschild metric at
  the same M_ADM and b, identically truncated. GR target
  R_α = 1.
- **B4** perihelion-type read: timelike orbit, perihelion
  r_p = 17.5, aphelion r_a = 32.5 (a = 25, e = 0.3) in the
  anchor metric; precession per orbit Δϖ vs the same-
  integrator Schwarzschild control at same M_ADM, r_p, r_a:
  R_ϖ = Δϖ / Δϖ_control. GR target 1. Sign checked first
  (K4's wrong-sign clause).

## 3. PRICING TRANCHE P-631 (executed BEFORE any bar freezes)

Per variant: anchor + all five ladder solves at BASE
(nmesh 500, tol 10⁻⁸) and FINE (nmesh 1500, tol 10⁻¹⁰,
mode B seeded from the fine anchor). Priced scatter for a
read = |base − fine| on that read (for G-universality: on
the max-deviation statistic; for R_α, R_ϖ: integrator
tolerance pair 10⁻⁹/10⁻¹¹ plus the Schwarzschild control's
own recovery of its analytic values where available).
Bars (frozen here as grammar; numbers land with P-631):
- dimensionless ratios (β_conv, R_α, R_ϖ): pass band =
  target ± max(5 × priced scatter, 10⁻³).
- tail exponent p: pass band = 1 ± max(5 × scatter, 0.01).
- G-universality: pass if max relative deviation ≤
  max(5 × priced scatter of the statistic, 0.005).
Any read whose pricing pair fails to produce a scatter
files CAN'T-PRICE → MEASUREMENTS ONLY for that row
(fail-closed: an unpriced row cannot pass). The carried
~1.5% finite-amplitude A-drift headroom (PRICING-f49
§2(iii), inherited from FL-630 §3) is printed beside the
B3 row: β_conv's band is also reported against that
headroom so the two-horn call is never made inside it
silently — if β_conv lands within the drift headroom of
1, the row files MEASUREMENTS ONLY on the horn question.
**[AMENDMENT MARKER, Nov 27, 2026: the sentence above is
SUPERSEDED IN PART for the B3 horn question by Amendment 1
at the end of this file (Skyler's ruling, Nov 27, 2026 —
RE-SCOPE). The original text stands unedited above; the
horn call is now governed by the re-scoped clause in
Amendment 1.]**

## 4. EXECUTION ORDER (per variant, fail-closed)

B5 existence (anchor regular: solve success, max 2m/r < 1,
residual < 10⁻⁵; AND all five ladder tones exist at G_v)
→ B1 → B3 → B2 → B4. First kill stops that variant's
suite; the other variant continues. Suite landings grammar
inherited from FL-630 §4 (SURVIVES with B3 horn named /
BREAKS AT <benchmark> / CAN'T-PRICE rows named /
CAN'T-BUILD). Cameras: full profiles (f, fp, m, nu) saved
per solve; ledgers per rung; checkpointed state (atomic
JSON) after every solve; PROGRESS heartbeat lines
throughout. Lane: home/desk statics (FL-630 precedent —
same solver family, small slot cost; no Kaggle required),
one heavy phase at a time.

## 5. THREE-WAY QC — on the face

**(A) Literature.** Boson-star practice never fixes G by
flat-energy matching (VB-R260 implication dig); G is the
free dial setting the star's geometric scale, and the
literature's own parametrisations are dimensionless:
central amplitude, compactness, and the maximum-mass
turning point (Kaup 1968; Ruffini & Bonazzola 1969;
Colpi, Shapiro & Wasserman 1986 — solitonic branch, the
class his sextic potential sits in; Liebling &
Palenzuela 2012). Solitonic stars hold 2M/R ≲ 0.5; the
rising branch before the turning point is the stable one.
Both variant rules are the literature's standard moves,
applied to his field. Nordström fence inherited: both
metric components are solved, so no lapse-only re-entry.

**(B) His own judged data.** VB-R260 (parent verdict; the
residue named exactly these two rules); FL-630 anchor
landscape (M_ADM peak 0.4812 @ G = 0.01; C = 2M/R_99 peak
0.2257 @ G = 0.02; at G* : M_ADM = 0.4408, C = 0.1648);
FL-294/FL-500 (G* crossing, γ = 0.99999931); FL-319
(β ≈ 0.55), FL-614 (β ≈ 0.515 at ω = 0.80), FL-505 (ratio
not constant) — the B3 collision course, unchanged;
FL-520 fenced to the uncoupled model, not re-judged;
FL-493 (ripples massive — B6 expectation inherited, no
read taken).

**(C) In-programme duplicates.** FL-630: same conversion,
dead anchor rule — this item is its registered successor,
not a duplicate (different anchor, benchmarks never ran).
Fork 4: different question (law behind his shapes, scored
P1–P10), untouched. FL-521: same benchmark names on the
readout substrate, untouched. No item has run ECF
benchmarks under any dimensionless anchor. **QC VERDICT:
PASS — genuine residue, shrunk to the two re-anchored
variants of the FL-630 suite.**

## 6. HONEST WEAKEST POINT (inherited, restated)

The far-field rows (B1, B2, B4) may pass nearly by
construction — a genuine Einstein coupling hands you a
Schwarzschild-like exterior almost by definition, and the
control-ratio reads measure solver fidelity as much as
physics. The suite's real teeth remain B5 (existence
under an honest anchor — now expected to pass, which is
itself the round-2 question) and B3, where his judged
split (β ≈ 0.55) collides with the converted metric's
construction (β_conv = 1 in any exact Einstein exterior):
Horn A is the visible likely landing, and it is a real
landing, not a rescue — it would say the conversion
survives as Einstein's fabric by ceasing to carry his
fabric's signature. No units anchor exists, so even full
survival earns an in-model sentence only.

*Design frozen Nov 26, 2026. Registered on the Master
Flush List as FL-631. Execution authorised by Skyler,
Nov 26, 2026 ("Get to work" — this line, this item).*

---

## AMENDMENT 1 — Nov 27, 2026: PRICING-f49 HEADROOM CLAUSE
## RE-SCOPED FOR THE B3 HORN QUESTION (Skyler's ruling)

**Ruling.** Skyler, Nov 27, 2026, voice call, on FL-631's
named residue (RESULTS §Residue item 1): **RE-SCOPE** the
§3 headroom clause — not retire it. The clause stays on the
books; its width for the B3 horn question is re-set from the
instrument's own measured scatter, per the programme's
FL-128 rule (noise measured first, bar frozen from it).

**Original clause (§3, frozen Nov 26, 2026 — intact above,
superseded in part by this amendment):** "The carried ~1.5%
finite-amplitude A-drift headroom (PRICING-f49 §2(iii),
inherited from FL-630 §3) is printed beside the B3 row:
β_conv's band is also reported against that headroom so the
two-horn call is never made inside it silently — if β_conv
lands within the drift headroom of 1, the row files
MEASUREMENTS ONLY on the horn question."

**Measured basis (from the executed P-631 pricing, RESULTS
file).** The B3 instrument priced its own scatter from the
Schwarzschild control term run through the identical fit
pipeline: control β = 1.00060 (Variant A) and 1.00051
(Variant B), i.e. measured scatter **σ_B3 = 0.0006 (A) /
0.0005 (B)** — σ ≈ 0.0005–0.0006, ~25× tighter than the
imported ±1.5% (0.015) headroom. The frozen §3 band grammar
already sets dimensionless-ratio bands at target ±
max(5 × priced scatter, 10⁻³); applied to σ_B3 that is
**±0.0030 (A) / ±0.0025 (B)** — the "own priced bands" the
RESULTS file reports.

**RE-SCOPED CLAUSE (governs the B3 horn question from this
amendment forward; replaces the veto in the original clause
for B3 only):** the no-call zone around β_conv = 1 for the
K3 two-horn call is the B3 instrument's own priced band,
±max(5σ_B3, 10⁻³), with σ_B3 the per-variant scatter
measured in that item's pricing tranche (here σ_B3 =
0.0006 / 0.0005 from the P-631 control term). A β_conv read
inside that band files **Horn A**; a read outside it files
**Horn B**. The imported ±1.5% PRICING-f49 drift headroom
remains printed beside the B3 row for the record, and
remains in force wherever else it was inherited — it no
longer vetoes the B3 horn call. Nothing else in §3 changes;
no other row's band is affected.

**Application to FL-631's harvested reads (no new runs; the
measurements stand as filed in VB-R262):**
- Variant A: β_conv = 1.00110; deviation from 1 = +0.00110
  = 1.8σ_B3, inside the ±0.0030 band → **HORN A**.
- Variant B: β_conv = 1.00081; deviation from 1 = +0.00081
  = 1.6σ_B3, inside the ±0.0025 band → **HORN A**.

**Formal horn call (K3 grammar, §2):** β_conv = 1 in band
on both variants → **CONVERSION SURVIVES AS EINSTEIN,
BREAKS AS HIS FABRIC (Horn A).** Scope, exactly as VB-R262
framed it: this is a call about the CONVERTED model's
clock — put into Einstein's equations under either
dimensionless anchor, the converted fabric's clock tracks
its space bend at Einstein's ratio (to ~0.1%, ~2σ_B3 of 1).
The home model's β ≈ 0.55 split (FL-319 / FL-614) does not
survive conversion; those home-model map reads are NOT
touched by this call and stand exactly as judged. Filed as
**VB-R268** (Verdict Box, Nov 27, 2026); VB-R262 is not
edited.
