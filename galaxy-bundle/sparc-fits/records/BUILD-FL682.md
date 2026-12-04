# BUILD RECORD — FL-682 Stage 1 (Gate 4 population pricing) — Nov 30, 2026

Design: `DESIGN-fl682-gate4-formation-2026-11-30.md` (frozen before build; QC GENUINE RESIDUE on its face). Commission: Skyler, Nov 30, 2026 afternoon voice call (Gate-4 picture + all-lanes identity ruling + shapes open).

## Built
- `stage_fit.py` — parsers/baryon arms inherited verbatim from FL-679; arrangement fits per (arm 1–4 × geometry SPH/RING/DISK); RING (torus band, σ=0.30·R_a) and DISK (exponential, h=0.20·R_a) angle-averaged enclosed-mass shapes precomputed at build time and archived in `shapes.npz` — build gate §5.1 PASSED (both shapes monotone non-decreasing, normalised to 1.0; peak-density coefficients recorded in the run log).
- `judge.py` — applies the design §6 grammar; competitor medians imported from the judged FL-679 scan (not refitted).
- Feasibility scan (design §4, derived range log₁₀μ ∈ [−25.5, −14.0], 47 points, arithmetic on the fitted arrangements): population (N ≥ 10³), packing (peak density ≤ member mean density), grain (R_m ≤ 0.1·R_a) clauses per galaxy; C₀-band robustness copies for the primary arm.

## Smoke (build gate §5.2)
10-galaxy smoke (SPH, all 4 arms): per-galaxy χ² reproduces FL-679's judged Burkert fits to ≤ 0.15% (9/10 exact to 4 decimals; CamB 3.0823 vs 3.0867); primary-arm median identical (0.5623 both). Machinery verified.

## Launch state
Full run launched Nov 30, 2026 21:47 UTC via the lock-queued launcher (`launcher.sh`) after the heavy lock released from the (failed) G_B continuation. Checkpointed per (arm, geometry) in `fl682_scan.json`; judge runs automatically at completion. Early PROGRESS at build-record time (NOT verdicts): a1_sph median 0.3919 (= Burkert's judged median — expected: the SPH arrangement is the Burkert form; the item's content rides on the feasibility clauses and the other geometries), a2_sph 0.7722, a2_ring 5.4426 (frac≤2 0.252 — the RING geometry fits poorly under arm-2 conventions so far). Verdict only when the scan completes and judge.py files it.

## Gates held
- SPINNING and MIX composition arms NOT run — gated on a judged gravitating spinning-member mass–size relation (design §4/§5.3; Gate 2 unconverged). No substitute relation invented.
- Stage 2 (formation dynamics) not built — gated on Stage-1 PASS per geometry/composition (design §7).
