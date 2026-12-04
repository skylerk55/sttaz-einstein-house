# DESIGN — FL-668-S: DILUTE-BRANCH SCAN + GATE-3 ANCHOR FIT (PHYSICS / STTAZ, Einstein-house line)

**Commissioned by Skyler's Gate-3 ruling, Nov 30, 2026, ~08:09 CST (voice call): Option 1 of FL-677 approved — "run the FL-668-S scan."** The anchor is priced by galaxy data, never picked by hand (Skyler's FL-666 commission, carried). Successor of FL-668 (VB-R298), whose named residue this is; register P-09. **Status: DESIGN FROZEN by this document (Nov 30, 2026), before any production computation.**

---

## 1. The claim under test, stated exactly

FL-668 closed the single-core form AT THE JUDGED ANCHORS: his family's M/R invariant there (1.7–2.1×10¹² M☉/pc) misses the observed galactic-core window by 4–8 dex. The named residue: a **dilute branch** of the same sextic family in Einstein's equations — members far down the branch toward ω → 1, where the Newtonian scaling M·R ≈ const·M_Pl²/μ² could in principle reach the core window (a 10⁹ M☉, 300 pc core would sit at μ ~ 10⁻²² eV class). That branch is **not in the judged record**: no dilute member of his family in Einstein's equations has ever been computed. This test (a) constructs the branch from the judged anchors with the gated solver, (b) measures its M–R relation and profile shape, and (c) holds ONE anchor μ against all quality-cut SPARC galaxies at once — his dilute core + NFW envelope vs NFW alone vs Burkert — and lets the rotation curves pick the anchor, or refuse to.

**What this test is NOT:** not a re-judgement of FL-631/FL-666/FL-667/FL-668 (all stand exactly as filed); not an identification claim (the identification gate stands — a PASS here is one ratio-class, halo cores, labelled as such); not a per-galaxy anchor fit (per-galaxy μ is FORBIDDEN — any code path that fits μ per galaxy voids the run); not the packed/aggregate/torus forms (dead, not re-walked).

## 2. Judged inputs (every number from a real file)

| Input | Value | Source |
|---|---|---|
| Converted knot, Variant A (G_A = 0.0090293) | f0 = 1.0633, ω = 0.747477, M̂_ADM = 0.47833, R̂_99 = 4.784, Q = 55.5855, max 2m/r = 0.3030 | FL-631, VB-R262; FL-675 gate log |
| Converted knot, Variant B (G_B = G* = 0.0056214) | f0 = 1.0633, ω = 0.773120, M̂_ADM = 0.44123, R̂_99 = 5.344, Q = 83.3120, max 2m/r = 0.2409 | FL-631, VB-R262; FL-675 gate log |
| Solver | FL-675 `coupled_solver.py` at α = 0, ρ₀ = 0 ≡ the FL-631 system term-by-term; Stage-B gate PASS Nov 29, 2026 (both anchors reproduced at devs ≤ 5.5×10⁻⁶) | `fl675-build/gate.log` |
| Scaling convention (DECLARED, inherited from FL-666 §4.2 / FL-668 §1) | M_phys = M̂·M_Pl²/μ, R_phys = R̂/μ, M_Pl = 1.2209×10²⁸ eV (unreduced) | FL-666 design (assumed on its face; judged verdicts scoped under it) |
| Observed core window (frozen by FL-668 §2, inherited) | R_c ∈ [100, 3000] pc, M_c ∈ [10⁷, 10¹⁰] M☉ | FL-668 design |
| SPARC data (in hand, hash-verified Nov 29, 2026) | `MassModels_Lelli2016c.mrt` (sha256 9108994b…), `SPARC_Lelli2016c.mrt` (sha256 5aa0501f…), 175 galaxies | FL-666 design §6 |

## 3. QC THREE-WAY CHECK (on the face, before freeze — standing law on this path)

**(A) Published literature for the exact question.**
- Solitonic cores from an ultralight scalar are published (Schive et al. 2014 class): cores obey M_c·R_c ≈ const·M_Pl²/μ² at fixed μ — the same scaling form this scan measures for HIS family, with HIS constant, never the borrowed one (FL-668's fence).
- Single-shared-mass fits on SPARC are the live discriminating form in print: Bar et al. (MNRAS 523:3393, 2023) found **no single boson mass fits all SPARC galaxies** for the free-field soliton — a single-anchor failure is a published, meaningful outcome, and it is the standing risk for this test too. Self-interacting fuzzy DM (Indjin et al., PRD 113:063512, 2026) passes the single-point test on 17 DM-dominated galaxies with soliton + NFW envelope — the core+envelope construction used here is the published one.
- Superradiance (register P-11): measured black-hole spins exclude boson-mass windows — the register's concrete example: 6×10⁻¹³ eV < μ_a < 2×10⁻¹¹ eV disfavoured for stellar black holes (Arvanitaki & Dubovsky 2011; Arvanitaki, Baryakhtar & Huang 2015). SMBH-sensitive bands sit ~10⁻¹⁹–10⁻¹⁶ eV class. The desk-expected μ (~10⁻²² eV) lies below all published superradiance windows; the check is nevertheless run and recorded for whatever μ lands (§6).
- Neighbouring fence, noted as context (not a bar): Lyman-α / structure-formation bounds on a *full* fuzzy-DM sector (μ ≳ 10⁻²¹ eV class) constrain the field-as-all-of-DM claim. This test's claim form is narrower — one core per galaxy inside an ordinary NFW envelope — and structure-formation viability is a Gate-4 (production) question. A PASS here does not assert it.

**(B) Skyler's own judged record.** FL-631's two anchors + the FL-675 gated solver are the branch's roots — the scan is a continuation of judged solutions, not a new family. FL-676's Kv control scan already walked part of this branch at G_B (through anchor B, fold at ω ≈ 0.5879) — the compact direction; the dilute direction (ω → 1) is uncomputed. FL-666/667/668/678 kills are scoped to their forms and do not touch this one (each shown on its own face). Gate 1 (lifetime, FL-671 in flight) and Gate 4 (production) remain open whatever this returns; candidacy stays UNDECIDED.

**(C) In-programme duplicates.** FL-668 Stage 2 (frozen there, never ran) was "SPARC soliton+envelope fits with the kept machinery" contingent on its Stage-1 window opening AT THE JUDGED ANCHORS — it did not open, and that design's core was the anchor member itself, not a dilute-branch member. FL-668-S is the registered successor with a different object (the dilute branch) and a different gate (Gate-3 ruling) — not a duplicate, and FL-668's verdict is not re-opened by it. FL-348 (home-line H-13) untouched. P-09 owns this question in the register.

**QC OUTCOME: GENUINE RESIDUE** — the dilute branch of his family has never been computed, and no single-anchor fit of HIS core profile exists. Proceeds to build.

## 4. Stage A — branch construction (desk, runs first, can kill the test)

**Method (frozen):** continuation of `coupled_solver.solve_modeA` (α = 0, ρ₀ = 0 — the judged system, solver module unmodified) at G_B (primary) and G_A (cross-check), descending f0 from the judged anchor f0 = 1.0633 on a frozen grid (1.0633, 1.0, 0.9, …, 0.02, then 0.01, 0.005, 0.002, 0.001, 5×10⁻⁴, 2×10⁻⁴, 1×10⁻⁴, 5×10⁻⁵, 2×10⁻⁵, 1×10⁻⁵), with rescaled-shape guesses (probe-validated Nov 30, 2026) and adaptive rmax ≥ 6×R̂_99.

**Rung acceptance guards (frozen):** a rung counts only if ω_phys ∈ (0.5, 1), R̂_99 < 0.5·rmax, mass beyond 0.85·rmax < 0.1% of M̂, |f| at 0.85·rmax < 10⁻³·f0, and solver residual ≤ 10⁻⁷. (These guards exist because the solver has a demonstrated failure mode — convergence onto a box-filling ω ≈ 0 solution at small f0 under naive continuation; guarded-out rungs are recorded, never silently dropped.)

**Stage-A reads:** per variant, the branch table (f0, ω, M̂, R̂_99, max 2m/r, M̂·R̂_99); the dilute-limit constant **C₀ = M̂·R̂_99 as f0 → 0**, priced as the value at the deepest accepted rung with a band = the remaining drift measured over the last decade of accepted rungs (f0 ∈ [10⁻⁴, 10⁻³] slope extended one decade, stated in the results); the core profile shape P(u), u = r/R̂_99, from the deepest accepted G_B rung, with a **shape-stability check**: the enclosed-mass shape S(u) = m̂(u·R̂_99)/M̂ from the deepest rung vs the f0 = 10⁻³ rung must agree to ≤ 2% in S at every u ∈ [0, 1] — else the shape is not licensed.

**Stage-A bars (frozen):**
- **BRANCH LICENSED** iff: accepted rungs reach f0 ≤ 10⁻⁴ at G_B with max 2m/r ≤ 10⁻³ (galactic cores sit at compactness ~10⁻⁷–10⁻⁵; the computed branch must reach the Newtonian regime, not gesture at it); the two variants' M̂·R̂_99 agree to ≤ 2% at matched f0 ≤ 10⁻³ (family consistency — the dilute limit must not depend on which judged anchor the continuation started from); C₀'s priced band ≤ 5% wide; shape-stability ≤ 2% as above.
- **WINDOW-OPEN** iff additionally the branch line M·R = C₀·M_Pl²/μ² passes through the observed core window (§2) for some μ with ≥ 0.5 dex slack inside every bound (FL-666/668 slack convention) — the μ-interval is computed and recorded.
- Any failure → the named outcome (**BRANCH-UNLICENSED** / **WINDOW-EMPTY**) is the Stage-A verdict, Stage B does NOT run, and the galaxy-priced anchor route closes with the killer named (dead-end rule). Fail-closed.

## 5. Stage B — SPARC anchor fit (contingent on Stage A WINDOW-OPEN; bars frozen here in advance)

- **Sample (frozen cuts, FL-666 §6 inherited):** SPARC galaxies with inclination ≥ 30°, quality flag Q ≤ 2, ≥ 6 velocity points. The surviving N is reported, not chosen.
- **Errors (frozen):** σ² = eVobs² + (Vobs·cot i·δi)², δi = e_Inc (sample table) in radians — bars priced from the data's own errors (FL-128 rule).
- **Baryons (frozen convention, applied identically to every model):** v²_bar = Vgas·|Vgas| + Υ_disk·Vdisk² + Υ_bul·Vbul² (signed-gas SPARC catalog convention), Υ_disk, Υ_bul ∈ [0.3, 1.0] fitted per galaxy.
- **Models (per galaxy):** (1) **NFW** (ρ_s, r_s); (2) **Burkert** (ρ₀, r₀); (3) **HIS core + NFW envelope**: densities ADD (the published soliton+envelope construction); the core's profile is Stage A's P(u); the core carries ONE fitted parameter, R_c, with M_c fixed by the branch relation at the shared μ: M_c = C₀·M_Pl²/(μ²·R_c). Envelope (ρ_s, r_s) free. Parameter counts: NFW 4, Burkert 4, his 5 (Υ_d, Υ_b, ρ_s, r_s, R_c); reduced χ² uses dof = n_pts − k per model.
- **Anchor discipline (the heart of the test):** μ scanned on ONE global grid for the whole sample — pass 1: log₁₀μ ∈ [−23, −20], 25 points; pass 2: ±0.125 dex around the pass-1 minimum at 0.03 dex steps. The sample statistic at each μ is the **median reduced χ²** across the sample. Per-galaxy μ is forbidden.
- **Frozen verdict grammar (fail-closed):**
  - **PASS (an anchor is picked by the data):** at the best shared μ — (i) his model's median reduced χ² beats NFW's by ≥ 20%; (ii) his median is within 10% of Burkert's; (iii) ≥ 60% of individual galaxies are fit at reduced χ² ≤ 2 by his model; (iv) ≥ 50% of the sample's fitted cores (M_c, R_c) lie inside the observed core window (§2); (v) the best μ lies inside Stage A's open window; (vi) **P-11 check passes at that μ** (§6). → the anchor is FROZEN at that μ (with its grid-priced uncertainty), recorded on the Gate-3 faces.
  - **FAIL (no single anchor works):** no shared μ satisfies the PASS clauses — in particular if, as in Bar et al.'s published case, different galaxies demand different μ (diagnostic reported: per-galaxy best-μ scatter; a spread > 1 dex with no common overlap is the named signature). The galaxy-priced anchor route is dead; recorded with its killer.
  - **CAN'T-SEPARATE:** his model at its best shared μ is within 5% of BOTH NFW's and Burkert's medians — the data cannot see his core at the priced noise; the named missing piece is stated.
  - **Robustness clause:** the verdict must be unchanged when C₀ is varied across its Stage-A priced band; if it flips, the landing is CAN'T-SEPARATE with the cause named (branch-constant uncertainty), not PASS.
  - Machinery failure (fit non-convergence > 5% of galaxies at any scanned μ) → verdict withheld, blocker named; no partial verdict.

## 6. P-11 superradiance check (frozen form)

For the best μ (and for the whole Stage-A open window): check against published excluded windows — (i) the register's stellar-black-hole window 6×10⁻¹³–2×10⁻¹¹ eV; (ii) the SMBH-sensitive excluded bands as published in Arvanitaki, Baryakhtar & Huang (2015), ~10⁻¹⁹–10⁻¹⁶ eV class. A best μ inside an excluded window fails PASS clause (vi) — that MASS is killed, not the family (P-11's own rule), and the landing is reported as FAIL (P-11) with the window named. Margins (distance in dex from the landed μ to the nearest excluded window) are reported either way.

## 7. Fences

- Einstein's house only; gravity-only coupling; the FL-675 coupling (α) plays no part here (α = 0 throughout).
- No judged verdict re-opened; FL-631's anchors are inputs, not re-judged. The solver module is imported, never modified.
- A PASS freezes an anchor for the Gate-3 faces; it does NOT promote dark-matter candidacy past UNDECIDED (Gates 1 and 4 stand), and it is one ratio-class (identification gate: two matched ratios required for any identity claim — none is made).
- One heavy local job at a time; heartbeat PROGRESS logging throughout; per-μ checkpointing in Stage B so a killed run resumes from its last completed μ.
- Estimates (ESTIMATE, labelled, with basis): Stage A — minutes (basis: probe runs Nov 30, 2026: full branch to f0 = 10⁻⁴ in ~4 s of solver time per variant; production grid + shape extraction is the same machinery). Stage B — tens of minutes local (basis: FL-666 machinery precedent; ~130 galaxies × ~33 μ values × one 5-parameter least-squares fit, NFW/Burkert fitted once per galaxy).

*Design frozen Nov 30, 2026. QC outcome: GENUINE RESIDUE, §3. Registered: master flush list FL-668-S line; PATH register Nov 30, 2026 addendum (P-09 ACTIVE, P-11 ARMED); GATE3 file RULING section.*
