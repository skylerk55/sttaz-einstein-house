# DESIGN — FL-675: A MATTER COUPLING FOR THE CONVERTED FIELD (Einstein's house), Stage A + Stage B gate spec

**Date:** Nov 29, 2026 (late). **Authorisation:** Skyler, Nov 29, 2026 ~22:48 CST — "build it all correctly please now": the level/density work is to be built in **Einstein's house** (the FL-631 converted line), under the Nov 29 commissions (chase-all-paths; coupling development, desk-first; full pipeline). This file is **Stage A** (coupling development, desk + derivation) and the **Stage B** solver/gate specification. Stage C is FL-676. Ground truth for what exists: `WHERE-ARE-WE-MAP-2026-11-29.md`.

**The gap this closes (map §3):** in the converted record his field couples to ordinary matter **through gravity only**. "Field inside a ball of matter" cannot even be posed there until a coupling is developed. This design develops it.

---

## 1. The candidates, scoped against each other

### Candidate 1 (LEAD) — the density tilt, translated: P-04 Form A in Einstein's house
The home level line's coupling (`DESIGN-environment-level-math-2026-11-29.md` §4) is, in field-theory language, a **density coupling**: the scalar's potential acquires a term linear in the local matter density, `V_eff(s; x) = V(s) − α·ρ_m(x)·s`, where `ρ_m` is the matter's density and `s = |Φ|²`. That is exactly register **P-04's Form A** (`|Φ|²·ψ̄ψ` density coupling) reduced to a classical prescribed density. Translated into the converted line:

- Ordinary matter is present as a **real source in the Einstein equations** (its own stress-energy, alongside the field's).
- The scalar's potential in the coupled system is `V_eff(s; r) = V(s) − A(r)·s`, with `A(r) ≡ α·ρ_m(r)`, `ρ_m` the matter's proper energy density, `α ≥ 0` the one new constant of the variant.
- The frozen field is **not modified**: `V(s) = s − s² + ½s³`, `m = λ = 1`, `γ = 0.5` (FL-630/631 fence). The coupling is a labelled variant sector (ECF-T, "tilted"), exactly as the conversion itself is a labelled variant (ECF).
- **Reduction (exact):** `α = 0` **or** `ρ_m ≡ 0` returns the FL-631 system identically, term by term. This is what makes the Stage B gate possible.

**Why it leads (recorded per the commission):** (1) it is the *same form* that matched his shape at home and carries judged results (statics + FL-669 + FL-670) — the Einstein-house question is then about a tested object, not a new guess; (2) it is U(1)-safe (couples through `s` only — charge, knots, and the judged record survive structurally; FL-526 fence respected, no new field); (3) it needs **no gauge sector**, avoiding P-05's recorded warning (gauging re-earns everything; Coulomb repulsion killed slow capture in the published cousin); (4) it reduces exactly to the judged system, so every coupled number is gated against judged anchors before it counts; (5) it makes sharp, derived, falsifiable predictions (§3) — including predictions with no home analogue (P2, P5).

### Candidate 2 — P-03 Higgs portal, `λ_p |Φ|²|H|²`
Scoped, **not leading for this question**. The portal couples his field to the Higgs field's value, not to bulk matter density: inside an ordinary matter ball the Higgs vev is (to excellent approximation) its vacuum value, so the portal produces an almost *uniform* mass shift, not a density-selected level inside the ball. It answers a different question — "how could the dark sector ever be *detected*" (Higgs invisible width, direct detection via Higgs exchange) — and remains DESK for that purpose. It does not pose the level question. Recorded, not built here.

### Candidate 3 — P-04 full Yukawa form (fermions carrying his U(1) charge; Gell-Mann–Lévy pattern)
Scoped, **not leading**. It changes the knot's own identity (charge assignment, fermion back-reaction on the lump) — a strictly larger variant than the level question needs, and it re-opens existence/binding questions the density form does not. Its Form A *is* Candidate 1. The full form stays DESK, behind Form A's results.

### Candidate 4 — P-05 gauging
**Excluded from this build** on its own recorded warning (register P-05): gauging adds Coulomb repulsion that killed slow capture in the published cousin (Kinach & Choptuik 2024) and re-earns every judged result. Nothing in the level question needs a gauge sector.

---

## 2. The coupled system (derivation)

Metric (FL-630/631 gauge): `ds² = −e^{2ν}dt² + dr²/(1 − 2m/r) + r²dΩ²`. Field `Φ = f(r)·e^{iωt}`. Matter: a **prescribed static** proper density profile `ρ_m(r) = ρ₀·w(r)`, `w` a Woods–Saxon ball (radius `R_m`, skin `a = 0.5` — the home level line's profile shape), dust pressure `p_m = 0`.

> **Prescription fence (on the face):** the matter profile is *prescribed*, not dynamically equilibrated — pressureless dust cannot hold itself static in GR, and no support mechanism is modelled. This is exactly parallel to the home design's prescribed `ρ(x)`. A self-consistent fluid (TOV equilibrium including the coupling's force on the fluid) is the named v2 development; v1 measures the field's behaviour in a stated matter background that also gravitates. No v1 number may be quoted as a self-consistent star.

Stress-energy (programme normalisation of `fl630_solver.py`: `kap = 16πG`, the `1/2` convention, so `m′ = 4πG r² ρ_tot`):

```
V_eff(s; r)  = V(s) − A(r)·s ,        A(r) = α·ρ_m(r)
ρ_tot  = [ ω²e^{−2ν} f² + (1 − 2m/r) f′² + V_eff ]  +  ρ_m
p_r,tot = [ ω²e^{−2ν} f² + (1 − 2m/r) f′² − V_eff ]  +  0
m′   = 4πG r² ρ_tot
ν′   = ( m/r² + 4πG r p_r,tot ) / (1 − 2m/r)
f″   = −(2/r + ν′ − λ′) f′ − ( ω²e^{−2ν} − V_eff′(s) ) f / (1 − 2m/r),   V_eff′(s) = V′(s) − A(r)
```
with `λ′ = (m′/r − m/r²)/(1 − 2m/r)` as in the FL-630 solver. The interaction energy is counted **once**, inside `V_eff` in the scalar sector — the home ledger's split (potential / tilt terms separate) carried over. Charge `Q = 8π ∫ ω e^{−ν} f² r² / √(1−2m/r) dr` (the spherical reduction of the spinning build's volume read; the Stage B gate validates this read against the judged Q's).

**The two dials.** In Einstein's house `A₀ ≡ αρ₀` (the coupling the field feels) and `ρ₀` (the density gravity feels) are **separate** dials; `α = A₀/ρ₀` is derived. The home line could not separate them (no gravity). Three arms follow:
- **Tilt arm:** `α > 0`, `ρ₀ > 0` — the coupled system.
- **Gravity-only control:** `α = 0`, same `ρ₀` — prices what the matter's *gravity alone* does. Any level/window effect present in the tilt arm and absent here belongs to the coupling, not to Einstein.
- **Vacuum control:** `ρ₀ = 0` — the judged FL-631 system (the gate).

---

## 3. Derived predictions (desk, exact where stated)

**P1 — the ambient level survives conversion.** At `ω = 0`, bulk stationarity inside uniform matter is `V_eff′(s) = 0` — the metric does not enter the local algebraic condition. So for `A₀ > 1/2` the field's resting level inside the ball is predicted at the home branch **`s₊(A₀) = [2 + √(6A₀−2)]/3`**, foot exactly `s = 1` at `A₀ = 1/2`, with a wall at the matter edge and `s = 0` outside. Gravity dresses the wall and the mass, not the bulk level. *(Tested in FL-676.)*

**P2 — mass defect (no home analogue).** At the level, `V_eff(s₊) = s₊²(1 − s₊) < 0` for `A₀ > 1/2`. The coupled ball+field system must therefore weigh **less** than the gravity-only control at the same `ρ₀` profile, by approximately the interaction energy `ΔM ≈ −∫ α ρ_m s₊ dV_prop < 0` (sign definite; magnitude a desk estimate). A coupled ball that weighs *more*, or the same, kills the translation as implemented.

**P3 — the knot window shifts by the coupling, not by gravity.** Local tone window inside uniform density: `ω_loc² ∈ (1/2 − A₀, 1 − A₀)` (home §5c algebra, local frame). At `A₀ = 0.25` a bound lump is predicted at `ω = 0.60` — below the vacuum fold `ω_min = 1/√2 ≈ 0.70711` where **no** converted vacuum knot exists — with core level set by local stationarity `V′(s_c) − A₀ = ω_loc²`, `ω_loc = ω_phys·e^{−ν(0)}` read from the solution. The gravity-only control at the same `ρ₀` is predicted to have **no** `ω = 0.60` lump (gravity alone redshifts the local tone *up*, `ω_loc > ω_phys`, the wrong direction to open the window).

**P4 — knot death at `A₀ ≥ 1` (field-side breakdown).** The window `(1/2 − A, 1 − A)` is empty for `A ≥ 1`: no stationary knot exists inside such matter at any tone, and for `A > 1` the in-matter vacuum `s = 0` is locally unstable (`V_eff′(0) = 1 − A < 0`). Analytic; the numerical search protocol files "no solution found under the frozen search" — consistent-with, never proof.

**P5 — the gravitational wall (the Einstein-house breakdown the home model cannot state).** A static ball's compactness is capped: `2M/R < 8/9` (Buchdahl, for a self-consistent fluid; the prescribed-source model's practical wall is where `max(2m/r) → 1` and the BVP loses its static solution). Pushing the density dial up in Einstein's house therefore hits **gravity's own wall** — the ball wants to stop being a ball — at finite density, and *which* wall binds first (field-side `A = 1` for knots; compactness for balls) is a derived property of the `(A₀, ρ₀, R_m)` point. Combined with the level's critical radius `R_c(A)` (FL-670: boundary ∈ (8, 9] at `A = 0.60` in flat space, shrinking as `A` grows, `R_c ∝ 2σ/|V_eff(s₊)|`) and the tilt-sanity ratio (§4), the static level-holding configurations occupy a **bounded wedge** of parameter space. Stage C (FL-676) maps the wedge's edges; the wedge algebra is derived there from these three fences.

## 4. Sanity fence on the prescribed source (desk, checked per cell)

The tilt's interaction energy density at the level is `A·s₊(A)`; the matter's own density is `ρ_m = A/α`. Their ratio is `α·s₊(A)`. Where `α·s₊ ≫ 1` the "coupling" dwarfs the matter it couples to and the prescribed-source reading stops being sane. Every Stage C cell prints `α·s₊(A₀)`; cells with `α·s₊ > 1` are flagged **tilt-dominated** on their face (results still reported, interpretation fenced). This fence is a *reading* fence, not a solver constraint.

## 5. Kill conditions

- **K-EH1 (translation):** the coupled system at `α → 0` fails to return the FL-631 anchors inside the Stage B gate bands → the implementation is wrong; fix or the variant dies at the gate. (Not a physics kill — an instrument kill, fail-closed.)
- **K-EH2 (level):** P1 fails — converged in-matter plateaus sit off the `s₊(A₀)` branch beyond bar → the tilt does not translate; the level is a home-only object and the Einstein-house level line dies here with that reason.
- **K-EH3 (defect):** P2's sign fails (coupled system not lighter than its gravity-only control) → the coupling as implemented is not the home tilt; dies as implemented.
- **K-EH4 (window):** the `ω = 0.60` lump exists in the gravity-only control, or fails to exist in the tilt arm at `A₀ = 0.25` → the window shift is not the coupling's doing / does not survive conversion; the FL-669 analogue dies in Einstein's house.
- **K-EL3 (export, inherited):** any real-world statement still waits for Gate 3 + the lab fences (fifth-force, atomic clocks/spectroscopy, King-plot, EP). The tilt anti-screens; no export is attempted in FL-675/676.

## 6. QC three-way check (on the face)

1. **Published literature for the exact question:** scalar fields coupled to matter density in GR are a published class — chameleon/symmetron models are precisely `V_eff(φ; ρ)` constructions inside Einstein's equations (Khoury–Weltman; Hinterbichler–Khoury); boson stars in external matter / with matter sources are published (boson-fermion stars: Henriques–Liddle–Moorhouse lineage — a scalar lump coexisting with a fermion ball, gravity-only coupling); scalar-tensor matter couplings are the Jordan-frame standard. **Not found in print:** his specific frozen potential with the `−αρs` tilt solved as a converted Q-ball system in a matter ball — the combination is his, the machinery is published. The symmetron template was already sign-checked at home (wrong direction); the tilt's direction is the chameleon-family sign choice.
2. **His own judged data:** FL-631/VB-R262/R268 — the converted system this extends (anchors `G_A = 0.0090293`, `G_B = G* = 0.0056214` inherited unchanged; no re-anchoring). Home level line (statics, FL-669 VB-R301, FL-670 VB-R302) supplies the form and its measured noise. FL-526 fence (no second field) respected; the frozen potential untouched. VB-R268 fence: nothing here re-opens the converted clock — the coupled variant's clock is a *new* question for a *new* system, not asked in FL-675/676 v1 (statics only).
3. **In-programme duplicates:** NONE. The register's P-03/P-04/P-05 stay DESK as scoped in §1 (P-04 Form A is served by this core, as the home design served it); FL-674 (home extreme-density design) stays desk-only/unjudged per the map and Skyler's scope correction — this line **supersedes it as the live direction**, it does not duplicate it. The Gate-2 spinning build is a different system (axisymmetric, no matter) and is untouched.

**QC outcome: PASS to build** (Stages B and C as specified; statics only; model units only).

## 7. Stage B — solver build + reduction gate (specification)

- **Build:** `fl675-build/coupled_solver.py` — the FL-630 solver's system extended per §2 (new module; `fl630_solver.py` and `fl631-build/` are imported/never modified). Modes: A (f₀ fixed, ω eigenvalue), B (ω fixed, f₀ eigenvalue), L (ω = 0 ambient-level: f₀ eigenvalue on the level branch). Own-log PROGRESS lines; per-cell atomic checkpoint writes; energy/mass ledger per solution (field kinetic / gradient / potential / tilt / matter terms separately — cameras rule).
- **GATE (fail-closed, frozen before the run):** with `α = 0, ρ₀ = 0`, Mode A at both anchors must reproduce the FL-631 judged values inside the spinning reduction gate's band rule (band = max(5σ_pair, floor) as frozen there; floors: ω, M ≤ 2×10⁻² relative; Q ≤ 3.9×10⁻² relative):
  - Anchor A (`G_A`): ω = 0.7474770, M = 0.478327, Q = 55.5855.
  - Anchor B (`G_B`): ω = 0.7731199, M = 0.441225, Q = 83.3120.
  No coupled number counts until the gate passes **from the build's own log**.

## 8. Fences (all inherited, restated)

Einstein's house only; statics only; model units only (Gate 3 open — no physical density, atom, or black-hole claim); the prescribed-source fence (§2); the tilt-sanity flag (§4); judged verdicts untouched (VB-R262/R268, VB-R301/R302 stand); FL-655's lane untouched (this build is light BVP work, one job at a time); the home model is not modified and FL-674 is not run.

**Build outcome (Nov 29, 2026):** solver built as specified (`fl675-build/coupled_solver.py`); **Stage B GATE PASS** from the build's own log (`fl675-build/gate.log`) — anchor A devs ω 3.4e-07 / M 1.3e-06 / Q 5.5e-06, anchor B devs ω 1.1e-08 / M 3.6e-07 / Q 8.2e-08, ledger closure ≤ 2e-11. Stage C ran as FL-676 and is judged **VB-R303** (`RESULTS-fl676-2026-11-29.md`).
