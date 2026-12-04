# DESIGN — FL-679: ONE DILUTE LUMP AS THE WHOLE HALO (PHYSICS / STTAZ, Einstein-house line)

**Commissioned by Skyler, Nov 30, 2026, ~09:18 CST (voice call): "Get to work on those other halo paths."** This design executes the named residue of VB-R308 (FL-668-S): at μ ≈ 1.7×10⁻²³ eV his dilute branch member, fitted at halo scale with a nearly redundant envelope, reached Burkert-class fit quality across 147 SPARC galaxies. It is also Skyler's own picture, stated the same morning (~08:2x CST call): the field itself may be the halo — the halo is the binding well, not a dome above the galaxy. Successor of FL-668-S; register entry P-25. **Status: DESIGN FROZEN by this document (Nov 30, 2026), before any production computation.**

---

## 1. The claim under test, stated exactly

**One member of the dilute branch of his sextic family, at ONE single mass μ held across all quality-cut SPARC galaxies, IS each galaxy's entire dark halo.** The halo density is the Stage-A dilute profile P(u) alone — **no core-inside-halo, no NFW envelope, no second component.** Per galaxy the fit carries ONE halo parameter, the lump's size R_c; its mass is not free — it is forced by the measured branch relation at the shared μ: M_c·R_c = C₀·M_Pl²/μ², C₀ = 9.94415 (VB-R308, Stage A). Baryons enter per the arm conventions of §5. The rotation curves pick μ, or refuse to.

**What this test is NOT:** not a re-judgement of FL-666/667/668/678/668-S (all stand exactly as filed — FL-668-S killed the core+envelope form; this is a different claim form, named as a residue on VB-R308's own face and ordered by Skyler); not the torus shape (FL-678, dead — a bump-curve shape; the dilute profile is a monotone cored profile, a different shape, see §3C); not a population/packing form (FL-666/667, dead); not an identification claim (the identification gate stands); not a formation claim — **how one lump comes to be a whole galaxy's halo is Gate 4's open hole and is NOT answered, asserted, or priced by this test**; not per-galaxy μ (forbidden — any code path fitting μ per galaxy voids the run).

## 2. Judged inputs (every number from a real file)

| Input | Value | Source |
|---|---|---|
| Dilute branch constant | C₀ = M̂·R̂₉₉ = 9.94415, band [9.94400, 9.94430] | FL-668-S Stage A, VB-R308 |
| Dilute profile shape | P(u), enclosed-mass shape S(u), u = r/R̂₉₉, from the deepest G_B rung (f0 = 10⁻⁵); shape stability 4.2×10⁻⁴ vs the 2×10⁻² bar | `fl668s-build/core_shape.npz`, VB-R308 |
| Branch licence | both FL-631 variants, 34/34 rungs to f0 = 10⁻⁵, deepest compactness 4.49×10⁻⁶ (Newtonian regime reached) | VB-R308 Stage A |
| Scaling convention (DECLARED, inherited) | M_phys = M̂·M_Pl²/μ, R_phys = R̂/μ, M_Pl = 1.2209×10²⁸ eV (unreduced) | FL-666 §4.2 / FL-668-S §2 |
| SPARC data | `MassModels_Lelli2016c.mrt`, `SPARC_Lelli2016c.mrt` (hash-verified Nov 29, 2026), 175 galaxies | FL-666 §6 |
| Sample after frozen cuts | 147 galaxies (Inc ≥ 30°, Q ≤ 2, ≥ 6 points) | FL-668-S Stage B |
| Competitor medians (primary-arm conventions) | NFW 0.6906 · Burkert 0.3919 (reduced χ²) | FL-668-S Stage B |
| FL-668-S halo-scale measurement | at μ = 1.66×10⁻²³ eV, core+envelope median 0.4127; fitted members median R_c = 10.7 kpc, M_c = 2.9×10⁹ M☉, envelope nearly redundant | VB-R308 |

**Derived on this face (arithmetic from the judged inputs, shown):** the whole-halo size/mass window — a fitted lump counts as doing halo work iff **R_c ∈ [3, 100] kpc AND M_c ∈ [10⁹, 10¹³] M☉** (SPARC halo scales: data extents ~3–100 kpc; halo masses 10⁹–10¹³ M☉). The C₀ curve M·R = C₀·M_Pl²/μ² passes through that box for **μ ∈ [9.2×10⁻²⁶, 5.3×10⁻²³] eV** (corners: M·R minimal at 10⁹ M☉ × 3 kpc → μ = 5.3×10⁻²³; maximal at 10¹³ M☉ × 100 kpc → μ = 9.2×10⁻²⁶). This is the claim's own window, replacing FL-668-S's core window — the Stage-A window of FL-668-S was core-specific and does not bind this form.

## 3. QC THREE-WAY CHECK (on the face, before freeze — standing law on this path)

**(A) Published literature for the exact question.**
- Soliton-as-halo fits exist in print in the fuzzy-DM literature: the Schive et al. soliton profile is routinely fitted as core + NFW envelope; soliton-ONLY (whole-halo) fits are published mainly for dwarf systems whose data extent sits inside one core. A single-shared-mass whole-halo soliton fit across the full SPARC sample is not a published result — and the standing published risk is Bar et al. (MNRAS 523:3393, 2023): no single boson mass fits all SPARC galaxies even for core+envelope; the whole-halo form is strictly more exposed to that failure mode (no envelope to absorb the outer curve). A failure here is therefore a published-shape outcome, not a surprise.
- The lump's structural problem is known and is the test's real opponent: beyond R₉₉ the member's enclosed mass saturates, so its curve turns Keplerian (v ∝ r^−1/2) where SPARC curves stay flat — the fit can only fight this by pushing R_c beyond the data extent, which the window clause (§6, iv) is designed to catch honestly rather than reward.
- Structure-formation fence, noted as context (not a bar): free-field fuzzy-DM bounds (Lyman-α class, μ ≳ 10⁻²¹ eV for a full-DM sector) would bind a *free* field at this test's μ range. His member is a self-interacting sextic soliton, not a free field, and cosmological production/viability is Gate 4's question by the path's own fences — a PASS here is a rotation-curve statement only and asserts nothing cosmological. Recorded so the fence is on the face, not discovered later.

**(B) Skyler's own judged record.** The dilute branch exists and its constant and shape are measured (VB-R308 Stage A — judged inputs, not re-derived). VB-R308's Stage-B measurement is this claim's entire basis: at halo scale the envelope was nearly redundant, i.e. the data were already, in effect, fitting the lump alone. FL-678's dead-end guidance ("surviving galaxy forms are extended population distributions") is addressed, not ignored: the dilute lump is a single extended object whose profile is NOT one of the killed lump shapes — its S(u) is a monotone cored profile of Burkert class, which is exactly why it reached Burkert-class fits; the guidance killed *bump-curve* shapes (cap/aggregate/core/torus as *profile transfers*), and this claim's shape is none of those. Gate 1 (FL-671, running) and Gate 4 remain open whatever this returns; candidacy stays UNDECIDED.

**(C) In-programme duplicates.** FL-668-S differs on its face: core + NFW envelope, core window clause — the envelope is this design's deleted component and the window is this design's replaced clause; not a duplicate, and VB-R308 is not re-opened (its verdict was scoped to the core+envelope form on its own face). FL-666 (packing cap on a population), FL-667 (packed aggregate ball), FL-668 (core at judged anchors), FL-678 (torus shape) — each differs in object or shape, shown on their faces. P-09's core question is closed (VB-R298 + VB-R308); this entry is registered separately as P-25.

**QC OUTCOME: GENUINE RESIDUE** — the whole-halo form is named on a judged verdict's face as untested, is Skyler's own stated picture, and no judged item or published fit answers it. Proceeds to build.

## 4. Frozen construction

- **Sample (frozen, FL-668-S inherited):** SPARC galaxies with inclination ≥ 30°, quality flag Q ≤ 2, ≥ 6 velocity points → 147 galaxies. The surviving N is reported, not chosen.
- **Halo model (his):** enclosed mass m(r) = M_c·S(r/R_c), S from `core_shape.npz`; per galaxy ONE free halo parameter R_c, log₁₀R_c(kpc) ∈ [−1.0, 2.0]; M_c = C₀·M_Pl²/(μ²·R_c) at the shared μ. **No envelope term exists in the model.**
- **Competitors:** NFW (ρ_s, r_s), Burkert (ρ₀, r₀), fitted per galaxy under the same arm convention as his model.
- **Anchor discipline:** μ scanned on ONE global grid — pass 1: log₁₀μ ∈ [−25.5, −21.5], 25 points; pass 2: ±0.125 dex around the pass-1 minimum at 0.03-dex steps (FL-668-S precedent). Sample statistic at each μ: **median reduced χ²**. Per-galaxy μ forbidden.
- **Parameter counts (dof = n_pts − k):** his model k = 3 in fitted-Υ arms (Υ_d, Υ_b, log R_c), k = 1 in fixed-Υ arms; NFW/Burkert k = 4 / 2 respectively. His model carries FEWER parameters than both competitors in every arm — recorded on the face so a win is never a parameter-count artefact in his favour, and a loss is not excused by one either.

## 5. ALL-OPTIONS ARMS (Skyler's rule, Nov 30, 2026 — defensible forks are run, not picked)

Two defensible forks exist in the inherited machinery; both are run as parallel arms, every model refitted under each arm's own convention:

| Arm | Baryon convention | Error model |
|---|---|---|
| **1 (PRIMARY — FL-668-S-identical)** | Υ_disk, Υ_bul ∈ [0.3, 1.0] fitted per galaxy | σ² = eVobs² + (Vobs·cot i·δi)², δi = e_Inc |
| 2 | Υ fitted ∈ [0.3, 1.0] | σ = eVobs only |
| 3 | Υ fixed: disk 0.5, bulge 0.7 (Lelli et al. standard values) | σ² = eVobs² + (Vobs·cot i·δi)² |
| 4 | Υ fixed: disk 0.5, bulge 0.7 | σ = eVobs only |

Baryon velocity convention (all arms, FL-668-S inherited): v²_bar = Vgas·|Vgas| + Υ_disk·Vdisk² + Υ_bul·Vbul². σ floored at 0.5 km/s (machinery precedent).

**Arm grammar (frozen):** the §6 verdict grammar is applied to every arm independently. The headline landing is the PRIMARY arm's. **If any arm's landing class (PASS / FAIL / CAN'T-SEPARATE) differs from the primary arm's, the filed landing is CAN'T-SEPARATE (convention-split), with the split reported as the finding** — per the all-options rule: agreement means the convention did not matter; a split IS the result. An anchor is frozen only on a unanimous PASS, at the primary arm's best μ.

## 6. Frozen verdict grammar (fail-closed; applied per arm)

At the arm's best shared μ:
- **PASS (the data pick the whole-halo anchor):** (i) his median reduced χ² beats NFW's by ≥ 20%; (ii) his median is within 10% of Burkert's (ratio ≤ 1.10); (iii) ≥ 60% of galaxies at reduced χ² ≤ 2; (iv) ≥ 50% of fitted lumps inside the whole-halo window (R_c ∈ [3, 100] kpc AND M_c ∈ [10⁹, 10¹³] M☉); (v) the best μ lies inside the whole-halo window [9.2×10⁻²⁶, 5.3×10⁻²³] eV; (vi) **P-11 check passes at that μ** (§7). → (with arm unanimity, §5) the Gate-3 anchor is FROZEN at that μ under this claim form, recorded on the Gate-3 faces.
- **FAIL (no single whole-halo anchor works):** no shared μ satisfies the PASS clauses. Named diagnostics reported either way: per-galaxy best-μ scatter (a spread > 1 dex, or optima piled at a grid edge, is the Bar et al. signature and is named as such); fitted R_c / M_c medians at the best μ; the clause table with margins.
- **CAN'T-SEPARATE:** his median at its best shared μ is within 5% of BOTH NFW's and Burkert's medians; OR the arm-split of §5; OR the verdict flips when C₀ varies across its priced band [9.94400, 9.94430] (robustness clause, FL-668-S inherited — the band shifts the μ axis by ~10⁻⁵ dex, so a flip would itself be reported as an instrument-grade surprise).
- Machinery failure (fit non-convergence > 5% of galaxies at any scanned μ in the primary arm) → verdict withheld, blocker named; no partial verdict.

## 7. P-11 superradiance check (frozen form, inherited)

For the best μ of the primary arm: check against (i) the stellar-black-hole excluded window 6×10⁻¹³–2×10⁻¹¹ eV; (ii) the SMBH-sensitive excluded bands ~10⁻¹⁹–10⁻¹⁶ eV class (Arvanitaki, Baryakhtar & Huang 2015). A best μ inside an excluded window fails clause (vi) — that MASS is killed, not the family — and the landing is FAIL (P-11) with the window named. Margins (dex from the landed μ to the nearest excluded window) reported either way.

## 8. Fences

- Einstein's house only; gravity-only coupling; α = 0 throughout (the FL-675 coupling plays no part).
- No judged verdict re-opened; Stage-A branch products (C₀, S(u)) are judged inputs, imported, never recomputed or modified; the FL-675 solver is not touched by this test at all.
- A PASS freezes a Gate-3 anchor under THIS claim form; it does NOT promote dark-matter candidacy past UNDECIDED (Gates 1 and 4 stand), asserts no formation story, and is one ratio-class (identification gate: no identity claim is made).
- One heavy local job at a time; heartbeat PROGRESS logging throughout; per-(arm, μ) checkpointing so a killed run resumes from its last completed grid point.
- Estimates (ESTIMATE, labelled, with basis): build ~1 h desk (basis: FL-668-S Stage-B script adapted — model loses the envelope term, gains the 4-arm loop); run ~1–2 h local (basis: FL-668-S Stage B precedent, ~5.1k fits in tens of minutes; this run is ~20k smaller fits).

*Design frozen Nov 30, 2026. QC outcome: GENUINE RESIDUE, §3. Registered: master flush list FL-679; PATH register P-25. Commission: Skyler, Nov 30, 2026 ~09:18 CST — "Get to work on those other halo paths."*
