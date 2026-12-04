# RESULTS — FL-631 Einstein Conversion Round 2 (re-anchored)
## Judged Nov 26, 2026 — verdict VB-R262
**POINTER (Nov 27, 2026): the B3 clock horn left formally
undecided below was CALLED by VB-R268 (Verdict Box, Nov 27,
2026) under Amendment 1 to the design (Skyler's Nov 27, 2026
ruling: RE-SCOPE the PRICING-f49 headroom clause from the
instrument's measured scatter). Horn call: HORN A on both
variants. This file is otherwise unedited; VB-R262 stands
exactly as filed.**

Design: `STUDY-DESIGN-fl631-einstein-conversion-r2-2026-11-26.md` (frozen
Nov 26, 2026). Build/run record: `fl631-build/` (step1_state.json,
step2_state.json, step1_run*.log, step2_run*.log, anchor/ladder npz
profiles). Instruments: FL-630's validated `fl630_solver.py` imported
unmodified; reads in `fl631-build/fl631_reads.py`. Lane: home/desk
statics. Physics = hypothesis only; in-model language throughout; no
identification claims.

## Verdict in one paragraph

FL-630 died at existence because its coupling rule (converted mass =
the lump's judged flat energy 336.7395) has no solution. FL-631
replaced ONLY that rule, twice, per VB-R260's named residue, and ran
both variants end to end. **At both re-anchors the conversion exists,
and its exterior is Einstein's:** the Newtonian tail exponent reads
1.02 (GR: 1), light bending matches same-mass Schwarzschild to ~1
part in 10^6, the perihelion-type advance matches to the same
precision, and the Shapiro delay ratio is 1.000000. **The clock
finally ran:** the converted space/time coefficient β_conv measures
**1.0011 (Variant A)** and **1.0008 (Variant B)** against Einstein's
1 — the converted fabric does NOT carry the home model's β ≈ 0.55
split. The formal two-horn call is NOT made: both reads sit inside
the pre-registered ±1.5% PRICING-f49 drift headroom, so under the
frozen design §3 the B3 row files MEASUREMENTS ONLY with the horn
undecided. Numerically both reads also sit inside β_conv's own
priced band (±0.0030 / ±0.0025) around 1 — the Horn-A side — but the
frozen headroom rule, not the number, governs the filing.

## Gates (FL-630's own, re-run fail-closed — all PASS)

- Archived-profile read: A = 0.061215, γ = 0.942316, E = 336.7395. PASS
- Solver flat limit: ω = 0.850172 at G→0, E = 336.251 (0.15% of the
  judged 336.7395); Fork-4 coupled point reproduced exactly
  (ω = 0.845973, M_ADM = 0.115781 at G = 5×10⁻⁴). PASS
- Twin path A/B (independent shooting integrator vs BVP solver) at
  G = 5×10⁻⁴: ω and M_ADM agree to ≤10⁻⁶ relative. PASS
- Own log line: "GATE PASS - all FL-631 step-1 gates green".

## Variant A — compactness anchor (target stated before solving)

Rule: G_A = smaller root of C(G) ≡ 2·M_ADM/R_99 = C* = 0.20 on the
anchor branch (mode A, f(0) = 1.0633). C* = 0.20 is ≈89% of the
family maximum (0.2257, from FL-630's judged landscape), rising /
stable side per Colpi–Shapiro–Wasserman / Liebling–Palenzuela.
Root-find (mode-A solves, brentq): C(0.007) = 0.1818, C(0.010) =
0.2065 → **G_A = 0.0090293**, C(G_A) = 0.19997.
Anchor: ω = 0.74748, M_ADM = 0.47833, R_99 = 4.784, max 2m/r =
0.3030, resid ≈ 1.0×10⁻⁸ (base) — base/fine pair agrees to ≥6
digits on every read.

## Variant B — crossing anchor

Rule: G_B = G* = 0.0056214 exactly (the record's own deficit
crossing, FL-294 / FL-500).
Anchor: ω = 0.77312, M_ADM = 0.44123, C = 0.16513, R_99 = 5.344,
max 2m/r = 0.2409, resid ≈ 1.0×10⁻⁸ base / 3.0×10⁻⁹ fine
(M_ADM base/fine agreement 1.4×10⁻⁸ relative).

## Benchmark suite (frozen order B5 → B1 → B3 → B2 → B4)

### B5 — existence: PASS (both variants)
Anchor regular (max 2m/r < 1, resid < 10⁻⁵) and the full
five-tone ladder ω ∈ {0.75, 0.80, 0.85, 0.90, 0.95} solves at each
variant's single G, in both pricing configurations.
Ladder (base config; f0 / M_ADM / max 2m/r):
- A: 0.75 → 1.0573 / 0.4763 / 0.300 · 0.80 → 0.9237 / 0.4396 / 0.249
  · 0.85 → 0.7469 / 0.4151 / 0.201 · 0.90 → 0.5094 / 0.4115 / 0.152
  · 0.95 → 0.2407 / 0.4111 / 0.093
- B: 0.75 → 1.1012 / 0.4738 / 0.264 · 0.80 → 1.0108 / 0.4070 / 0.215
  · 0.85 → 0.8749 / 0.3569 / 0.171 · 0.90 → 0.6572 / 0.3329 / 0.131
  · 0.95 → 0.3296 / 0.3460 / 0.085

### B1 — Newtonian tail: PASS on the exponent clause (both variants)
Tail exponent p of Φ_t = −ν over exterior stations [r_s, 38]
(power fit; Schwarzschild control through the identical pipeline
in brackets — the control itself reads 1.018–1.020 under this fit,
a finite-station fit bias priced into the band):
- A: p = 1.0246 (ctrl 1.0199), band ±0.0994 → PASS
- B: p = 1.0216 (ctrl 1.0183), band ±0.0914 → PASS
G-universality row: **MEASUREMENTS ONLY — the statistic as frozen
(a_t/E_flat per rung) is mis-specified.** It drifts monotonically
across the ladder (A: 0.01098 → 0.00962, max dev 6.9%; B: 0.006663
→ 0.005958, max dev 5.7%), which is the gravitational-binding
signature any GR boson-star family shows (deeper rungs bind more,
so M_ADM per unit flat energy falls) — the statistic moves in the
control theory itself and cannot carry the K1 kill. The
one-coupling property it aimed at holds by construction: a single
G input solves every rung of each variant. Recorded on the face,
not hidden; the row neither passes nor kills.

### B3 — the clock: MEASUREMENTS ONLY (horn undecided, both variants)
β_conv ≡ a_s/a_t from the two-potential fit at the anchor
(GR target 1; home record β ≈ 0.55, FL-319 / FL-614):
- A: **β_conv = 1.00110**, own priced band ±0.0030 (control β =
  1.00060); Shapiro radial excess-delay ratio vs control =
  1.000000 (delay 1.1575, both).
- B: **β_conv = 1.00081**, own priced band ±0.0025 (control β =
  1.00051); Shapiro ratio = 1.000000 (delay 1.0636, both).
Both reads are within their own priced bands of 1 AND within the
frozen ±1.5% PRICING-f49 drift headroom; the headroom clause
(design §3, frozen before any number existed) files the horn
question MEASUREMENTS ONLY. K3 neither lands Horn A nor Horn B
formally. What the measurement says, stated as a measurement: at
both anchor rules the converted fabric's clock tracks its space
bend at Einstein's ratio to ~0.1%, two orders of magnitude away
from the home model's ≈0.55 — the split does not survive
conversion; it belongs to the un-converted model's own reads
(FL-319 / FL-614 stand untouched, as map reads of the home model).

### B2 — light bending (geometry-only, control ratio): PASS (both)
R_α = α_variant/α_Schwarzschild (same integrator, same M_ADM):
- A: b=15 → 0.999998, b=20 → 0.999999, b=30 → 0.999999 (base;
  fine within 1.1×10⁻⁶), band ±0.001 → PASS
- B: b=15 → 1.000001, b=20 → 1.000000, b=30 → 1.000001 (base;
  fine within 2.3×10⁻⁶), band ±0.001 → PASS

### B4 — perihelion-type orbit read (control ratio): PASS (both)
Orbit r_p = 17.5, r_a = 32.5 (a = 25, e = 0.3), advance per orbit:
- A: Δϖ = 0.438646 rad, ratio vs control = 1.00000, band ±0.001,
  sign positive → PASS
- B: Δϖ = 0.401268 rad, ratio = 1.00000, band ±0.001 → PASS
(The orbit lives in the converged exterior, where the converted
metric is Schwarzschild to interpolation precision; the read
verifies that numerically rather than assuming it — the
discriminating benchmarks of this suite were always B5 and B3.)

## Landings (per variant, frozen grammar)

- **Variant A (G_A = 0.0090293):** GEOMETRY SUITE SURVIVED
  (B5, B1-tail, B2, B4 in band); CLOCK HORN UNDECIDED — β_conv =
  1.0011 inside the PRICING-f49 drift headroom, B3 measurements
  only; B1 universality row measurements only (mis-specified
  statistic).
- **Variant B (G_B = G* = 0.0056214):** same landing, β_conv =
  1.0008.

## Instrument findings recorded on the face (defects caught and handled, none hidden)

1. **ν gauge.** FL-630's solver zeroes ν at RMAX = 40, not at
   infinity. Read raw, the exterior tail is meaningless (first
   pass read p = 2.69, a_t ≈ 0.001 — a pure gauge artefact,
   caught by inspection against the profile, that pass voided).
   All exterior reads use ν re-zeroed at infinity by the measured
   offset δ = median(ν − ½ln(1−2M/r)) over the converged exterior
   (δ_A = 0.0121, consistent at r = 15 and r = 38). A constant
   time reparameterisation; no solver module was modified.
2. **FINE tolerance.** Design P-631 named tol 10⁻¹⁰ for the fine
   configuration; 10⁻¹⁰ and 10⁻⁹ fail in solve_bvp for this
   system at every mesh and guess tried. FINE was executed at the
   tightest reachable tolerance, 3×10⁻⁹ (nmesh 1000). The pricing
   pairs still price every read (base/fine scatter ≤ ~10⁻⁶ on the
   benchmark ratios; the bands above are dominated by the control
   calibration terms, as frozen).
3. **Mode B is not a working instrument.** The fixed-tone BVP
   (FL-630's `solve_modeB`) fails or collapses to the trivial
   solution from every seed tried — including FL-630's own
   archived scanB recipe, whose judged fixed-tone numbers in fact
   came from its step1b f0-scan. The FL-631 ladder was therefore
   built by that validated method (mode-A f0-scan + brentq on
   ω(f0)), with the scan chained outward from the anchor f0 in
   both directions and ground-state acceptance (ω < 1, nodeless).
4. **Tone labels** are solver-gauge ω (ν zeroed at RMAX); the
   infinity-gauge tones sit ≈1.2% lower. The solutions themselves
   are exact BVPs; only the label carries the gauge note.
5. Two run-level defects (a JSON serialisation crash at a state
   save; a service restart killing a run mid-B4) cost re-runs
   only — all profiles are checkpointed npz and every re-run
   reproduced the reads digit-for-digit (β_conv = 1.00110 in
   three independent executions).

## Residue (named, not taken)

1. The horn call itself: a successor whose B3 pricing retires or
   re-scopes the PRICING-f49 headroom clause — β_conv's own
   instrument has now priced itself (σ ≈ 0.0005–0.0006 from the
   control term), ~25× tighter than the imported headroom. That
   is a design ruling for Skyler or a frozen successor design,
   not something this run improvises after seeing the number.
2. A binding-aware replacement for the B1 universality statistic
   if the one-coupling question is ever re-asked in observable
   form.
3. Nothing here touches FL-520 (the un-converted model has no
   Newtonian limit — fenced, stands) or the home record's β ≈
   0.55 (FL-319 / FL-614): those are statements about the home
   model's own map. FL-631's statement is about the converted
   system only: put into Einstein's equations under either
   dimensionless anchor, his lump gravitates as Einstein's
   equations say — existence included, this time.

## Implication (labelled — NOT part of the verdict)

Published boson-star behaviour is exactly this: once a scalar
lump is coupled to Einstein's equations, its exterior is
Schwarzschild and the PPN-type coefficients are Einstein's
(Kaup 1968; Ruffini & Bonazzola 1969; the γ_PPN = β_PPN = 1
structure summarised in Will's PPN reviews). So the literature
reads FL-631 as a faithful-conversion certificate, not a surprise:
the interesting content was never whether Einstein's equations
behave like Einstein's equations, but whether his lump could be
anchored into them at all after FL-630's rule failed — it can,
under both dimensionless rules tried — and the fact that the
home model's signature space/time split (β ≈ 0.55) is a property
of the home model's own reading map, not something the lump
carries into Einstein's fabric with it. Any future claim about
the split has to be made inside the home model or not at all;
the conversion route will not transport it.
