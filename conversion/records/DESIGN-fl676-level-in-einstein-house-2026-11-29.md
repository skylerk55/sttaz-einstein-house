# DESIGN — FL-676: THE LEVEL QUESTION IN EINSTEIN'S HOUSE (Stage C) + Stage D scoping

**Date:** Nov 29, 2026 (late). **Parent design:** FL-675 (`DESIGN-fl675-einstein-house-coupling-2026-11-29.md`) — the ECF-T coupling, its predictions P1–P5, kill conditions K-EH1…K-EH4, and the Stage B gate this stage waits on. **No FL-676 number counts until the FL-675 gate passes from its build's own log.** System, arms, fences: as FL-675 §§2–4, 8. Anchor: `G_B = G* = 0.0056214` (all cells; `G_A` spot-check named, not run in v1).

---

## 1. The wedge (desk derivation — this decides the cells)

At home, the level line's winning configurations were big balls at moderate coupling (A = 0.60, R = 12). In Einstein's house three fences bound any static level-holding ball simultaneously:

1. **Level-holding:** `R_m > R_c(A)`, the critical radius (FL-670: measured boundary ∈ (8, 9] at A = 0.60; desk law `R_c = 2σ(A)/|V_eff(s₊(A))|`, `V_eff(s₊) = s₊²(1 − s₊)`, σ(1.00) = 0.6939 measured → `R_c(1) = 2.34`; `R_c` shrinks as A grows).
2. **Compactness:** a static ball needs `2M/R` below the static-existence wall (Buchdahl 8/9 as guide). Uniform-density estimate: `2M/R ≈ (8πG/3)·ρ₀·R_m²`. At `G_B`: `(8πG_B/3) = 0.04709`, so `ρ₀R_m² ≲ 18.9`.
3. **Tilt sanity (FL-675 §4):** `α·s₊(A₀) ≲ 1`, i.e. `ρ₀ ≳ A₀·s₊(A₀)`.

Applying all three at `G_B`:

| A₀ | s₊(A₀) | ρ₀ min (fence 3) | R_m max (fence 2) | R_c(A₀) | Wedge |
|---|---|---|---|---|---|
| 0.60 | 1.08830 | 0.653 | 5.38 | 8–9 (measured) | **EMPTY** |
| 1.00 | 1.33333 | 1.333 | 3.76 | 2.34 | R_m ∈ (2.34, 3.76) |
| 2.00 | 1.72076 | 3.441 | 2.34 | ~0.7–1.1 (desk est.) | R_m ∈ (~1, 2.34) |
| 4.00 | 2.23014 | 8.92 | 1.46 | ~0.25–0.4 (desk est.) | R_m ∈ (~0.4, 1.46) |
| 8.00 | 2.92744 | 23.4 | 0.90 | ~0.1–0.15 (desk est.) | R_m ∈ (~0.15, 0.90) |

**Desk headline, stated before any run:** the home line's winning configuration (A = 0.60, R = 12) **cannot exist as a static ball in Einstein's house** — at its own density the prescribed profile's `2m/r` reaches ≈ 4.4, i.e. the "ball" is inside its own Schwarzschild radius several times over. The level survives conversion, if at all, in a narrow wedge: **small, dense balls at A₀ ≳ 1**. And the wedge's far edge is gravity's wall, not the field's: pushing density up at fixed size exits static existence (fence 2) — in Einstein's house, "as dense as a black hole" is where static balls *stop*, and the rungs below map exactly where. (σ(A) beyond A = 1 is unmeasured; the R_c estimates at A ≥ 2 carry that uncertainty on their face — the cells measure the real boundaries.)

## 2. Cells (all G_B, Woods–Saxon skin 0.5, prescribed source per FL-675 §2 fence)

**Ambient level (Mode L, ω = 0):**
- **L1** — A₀ = 1.00, ρ₀ = 1.333 (α = 0.75), R_m = 3.0. Prediction: plateau s = 1.33333.
- **L2** — A₀ = 2.00, ρ₀ = 3.441 (α = 0.581), R_m = 1.8. Prediction: plateau 1.72076.
- **L3** — A₀ = 0.60, ρ₀ = 0.653 (α = 0.919), R_m = 12.0 (the home winner, transplanted). Prediction: **no static solution** — the RHS crosses `2m/r ≥ 1` inside the ball; solver failure WITH that diagnostic is the predicted physical reading (checked by the max2mr trace + a mesh-refinement retry before it is filed as breakdown rather than INCONCLUSIVE).
- **L4** — A₀ = 1.00, ρ₀ = 1.333, R_m = 1.5 (below desk R_c = 2.34 by >30%). Prediction: level collapses (plateau ≈ 0 / only the trivial branch).
- **L5** — A₀ = 4.00, ρ₀ = 8.92 (α = 0.448), R_m = 1.2. Prediction: plateau 2.23014.
- **L6** — A₀ = 8.00, ρ₀ = 23.4 (α = 0.342), R_m = 0.8. Prediction: plateau 2.92744. (Top rung: the densest static level-ball the wedge admits at G_B.)

**Compactness ladder (Mode L, A₀ = 1.00, R_m = 3.0, ρ₀ rising = α falling):**
- **C1** = L1 (ρ₀ = 1.333; uniform-est. 2M/R ≈ 0.565) — converge.
- **C2** — ρ₀ = 2.0 (α = 0.50; est. 0.848) — converge, near the wall.
- **C3** — ρ₀ = 3.0 (α = 0.333; est. 1.27) — **fail** (past the wall).
- **C4** — ρ₀ = 4.5 (α = 0.222; est. 1.91) — **fail**.
The wall's measured location between C2 and C3 is the gravitational breakdown density **at this size and coupling**, in model units.

**Knot in matter (Mode B, the FL-669 analogue):**
- **K1** — A₀ = 0.25, ρ₀ = 0.25 (α = 1.0), R_m = 8.0, ω = 0.60. Prediction (P3): a bound lump exists where no vacuum converted knot exists; core level from local stationarity `V′(s_c) − A₀ = ω_loc²`, `ω_loc = ω_phys·e^{−ν(0)}` (computed from the solution; desk expectation s_c ≈ 1.05–1.15). Tilt-sanity flag: α·s_c ≈ 1.1 — borderline, flagged on the cell's face per FL-675 §4.
- **K0 (gravity-only control)** — α = 0, ρ₀ = 0.25, R_m = 8.0, ω = 0.60, same search protocol. Prediction: **no lump** (gravity alone does not open the window).
- **Kv (vacuum control)** — ρ₀ = 0, ω = 0.60, same protocol. Prediction: no lump (the judged fold, ω_min = 0.70711).

**Search protocol for negative cells (frozen):** Mode B seeded from (i) the judged anchor-A profile rescaled to the cell's ball, (ii) the FL-669-style ladder continuation from ω = 0.75 downward in 0.05 steps. A cell files "no solution found" only after both seeds fail; that is consistency evidence for P3/P4, never proof (fail-closed grammar, FL-675 P4).

## 3. Bars (frozen; priced from the line's measured noise)

Noise basis: FL-675 gate devs (ω, M ≤ 2.5×10⁻³ class; Q ≤ 5.9×10⁻³); home statics plateaus ≤ 0.34% off desk; FL-669 core 0.04% off desk. Bars set ≥ 3× looser than the worst relevant scatter:

- **B-EH1 (gate, FL-675):** anchors inside ω/M ≤ 2×10⁻², Q ≤ 3.9×10⁻² relative. *(Gate file governs.)*
- **B-EH2 (level):** plateaus at L1, L2, L5, L6 within **±2%** of `s₊(A₀)`.
- **B-EH3 (defect):** `M(L1) < M(matter-only at the same profile)` with the defect tilt-driven (ledger: |tilt| ≥ |pot| + |grad| inside the system). Matter-only mass by quadrature of the same profile (f ≡ 0 is an exact solution of the coupled system at any A₀).
- **B-EH4 (knot):** K1 converges with E/Q-style bound read (M vs Q·ω̄ reported), core s within **±20%** of the local-stationarity desk value; K0 and Kv file no-solution under the frozen protocol.
- **B-EH5 (wedge):** L3 files no-static-solution with the `2m/r` diagnostic (not bare non-convergence); L4 collapses; L1/L2 converge. The wedge is demonstrated if the pattern matches on all three.
- **B-EH6 (wall):** the compactness ladder's converge/fail pattern matches §2 (C1, C2 converge; C3, C4 fail), with the last converged cell's measured `max(2m/r) ≥ 0.75`.

**Kill conditions:** FL-675 K-EH2/K-EH3/K-EH4 apply cell-for-cell. Any converged cell whose ledger fails to close (|ledger_sum − M_ADM| / M_ADM > 1%) is void as an instrument failure, not a result.

## 4. Stage D — the two scale ends, scoped honestly

**(i) Small end (atoms/nuclei) — PRICING RECORD ONLY.** Nothing in FL-675/676 is a statement about a real atom: every density here is a model density (Gate 3 open). What the coupled line *does* supply for the atom question: (a) the in-model statement that a level-holding host must exceed `R_c(A)` — a *size* threshold, which at any future anchor converts to a minimum host size for an in-atom level (a nucleus-sized host may simply be too small — the FL-670/VB-R302 implication, now with a GR wedge around it); (b) the coupling form whose strength Gate 3 + K-EL3 would price against fifth-force / atomic-clock / spectroscopy / King-plot / EP bounds. **What would make the atom question askable:** a frozen anchor (Gate 3) giving `α` and `ρ_m` physical values, then the K-EL3 pricing. Until then the atom end is a scoping record, and any sentence putting his knot inside a real atom goes beyond the files (map §4).

**(ii) Large end (black holes) — WHAT THE RUNGS DO AND DO NOT SAY.** The Stage C ladder's top rungs (L5, L6, and the C-ladder wall) are the honest in-model version of Skyler's density question: *as the matter density is pushed up, his field's level keeps rising on the `s₊(A)` branch — it does not saturate — and the thing that stops the experiment is gravity: the ball exits static existence at its compactness wall.* Stated on the record: **a GR black-hole interior is not a static matter ball** (inside a horizon nothing is static; the interior is a collapsing region, not a place a ball sits). The rungs therefore say nothing about a real black hole's interior or its singularity. What they do say, in-model: (1) the level mechanism itself has no field-side breakdown at any A (the branch is monotone — the home desk result, now to be confirmed under gravity); (2) in Einstein's house the extreme-density regime is fenced by static-existence, so a *static* "field at level ~1000 inside matter" configuration is not available at the judged anchors — reaching level 1000 would need `A ≈ 1.5×10⁶` (from `s₊ ≈ √(2A/3)`), at densities whose balls are deep past the compactness wall at any size above `R_c`. If his field is ever to matter at black-hole densities, the route on file is the other one (map §2, PATH P-10): the knot **is** the compact object (a boson star — horizonless, no singularity) — a Gate 1/Gate 4 question, not a level question.

## 5. Gate 3 — anchor pricing (desk item prepared for Skyler; FL-677)

Priced in `GATE3-anchor-pricing-2026-11-29.md`: the options (galaxy-data-priced via the surviving FL-668-S dilute branch; Gate-1/4-derived; named-scale choice), what each costs, what each unlocks (K-EL3 export pricing; the atom question; physical densities for this line), and a recommendation. **No anchor is invented in FL-675/676; Stages A–C run in model units and do not wait for it.**

## 6. Fences

Statics only; model units only; prescribed-source fence (FL-675 §2); tilt-sanity flags printed per cell; no judged verdict reopened (VB-R262/R268/R301/R302 stand); FL-674 not run; FL-655 untouched; one heavy job at a time (these are light BVP cells, run sequentially).

**Amendment 1 (Nov 29, 2026 — recorded before any Stage C cell ran):** the Woods–Saxon skin for cells with `R_m < 3` is `R_m/6` (L2: 0.30, L4: 0.25, L5: 0.20, L6: 0.133); cells with `R_m ≥ 3` keep the frozen 0.5. Reason: at skin 0.5 a ball of `R_m ≤ 1.2` is all skin (centre density only 0.83ρ₀ at R_m = 0.8), so the plateau could never see A₀ and B-EH2 would fail on profile shape, not physics. No bar, cell, or prediction changes.

**Stage B gate outcome (recorded Nov 29, 2026): PASS** — `fl675-build/gate.log`: anchor A devs ω 3.4e-07 / M 1.3e-06 / Q 5.5e-06; anchor B devs ω 1.1e-08 / M 3.6e-07 / Q 8.2e-08; all against bands 2e-2 / 3.9e-2; ledger closure ≤ 2e-11. The coupled instrument is licensed; Stage C proceeds.

**Amendment 2 (Nov 29, 2026 — recorded when the Stage C seed flows exposed it, before any judged read):** the §1 wedge table used the *desk* `R_c(1) = 2.34`. FL-670's measured thin-wall correction at A = 0.60 (true boundary (8, 9] vs desk 6.18 — factor 1.30–1.46) applied to A = 1 puts the true `R_c(1) ≈ 3.0–3.4`. L1 (R_m = 3.0) therefore sits at/below the critical radius, not inside the wedge; its G = 0 seed flow collapsed (plateau 0), consistent with that correction. **L1 is re-roled as the A₀ = 1 boundary probe, and L1b (R_m = 3.5, same ρ₀/α; compactness est. 0.769, inside fence 2) is added as the wedge-interior cell at A₀ = 1.** The wedge at A₀ = 1 is thereby measured to be a sliver at most — (R_c(1), 3.76) with R_c(1) ∈ (3.0, 3.5] if L1b holds — which sharpens, and does not rescue, the §1 headline. B-EH5 is read against L1b/L3/L4 accordingly. Two instrument defects in the v1/v2-first-attempt protocols (eigenvalue-BVP trivial-branch slide; a guess-domain truncation) were diagnosed and fixed on the record in `fl676-build/`; v1 cell files are retained as the instrument record and are **not** judged.
