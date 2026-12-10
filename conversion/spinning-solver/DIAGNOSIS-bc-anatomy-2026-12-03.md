# DIAGNOSIS — BC-row anatomy on the ramp midpoint state (2026-12-03)

Door-2 commission, STTAZ programme. **Anatomy only — no verdicts about the ramp.**
Light work only: residual evaluations on saved states + single Jacobian rows
extracted from jet-partials × stencils. No solves, no Newton steps, no full
Jacobian assembly; the concurrent ramp was not disturbed and no heavy lock taken.

- **State:** `/tmp/ramp4_ckpt_snapshot.npz` — x3 stage-2 midpoint, G = 0.0010540125
  (= 3G_B/16, G_B = 0.0056214), w = 0.85, n = 1, grid 104×41 graded (`SolverX`).
- **Script:** `diag_bc_anatomy.py` (this directory). Raw numbers: `/tmp/diag_bc_anatomy.json`.
- **Reproduction check:** one residual evaluation on the snapshot returns weighted
  maxPDE **4.986627e-3**, f2_axis_col_max **1.042690e-2**, f1eqf2_bc_max
  **5.503033e-3** — matching the stated TRF-best values (4.9866e-3 / 1.043e-2 /
  5.503e-3). The diagnosis below is of that state.

**How the BC rows are identified** (`spin_solver_x3.SolverX._bc_rows` /
`_bc_residual`, mirrored by `axis_health` in `run_door2_ramp_x3.py`): for
i = 1..nr−2 (102 rows), the F1 row at node (i, j = nx−1 = 40), x = 0.9986533, is
replaced by kind `f1eqf2`, residual = F1[i, 40] − F2[i, 40], row weight 1.
Cross-check: the solver's own unweighted residual on those rows agrees with the
direct F1−F2 profile to max abs diff **0.0**.

---

## Q1 — Where the F1=F2 axis BC residual lives (midpoint state)

Per-ring profile BC(i) = F1[i, 40] − F2[i, 40], i = 1..102:

| statistic | value |
|---|---|
| max \|BC\| | **5.503033e-3** |
| argmax ring | **i = 9, r = 1.609932** (signed BC = +5.503033e-3) |
| median \|BC\| | 3.565e-4 |
| mean \|BC\| | 9.514e-4 |
| RMS BC | 1.632e-3 |
| rings above the 5e-3 gate | 4 of 102 (i = 8, 9, 10, 11) |
| rings above 1e-3 | 31 of 102 |
| rings above half-max | 10 of 102 |

Top-5 rings (all signed positive):

| ring i | r | BC |
|---|---|---|
| 9 | 1.609932 | +5.503033e-3 |
| 10 | 1.826908 | +5.501170e-3 |
| 11 | 2.048273 | +5.250824e-3 |
| 8 | 1.397734 | +5.173804e-3 |
| 12 | 2.273705 | +4.826612e-3 |

**Shape: a broad plateau / smooth lobe, NOT a single-ring spike.** The argmax
exceeds its neighbour (i = 10) by a factor of only 1.0003. The profile rises
smoothly from −1.5e-4 at i = 1 through +4.448e-3 (i = 7) to the i = 8–11 plateau
(all four rings within 10 % of the max, all four above the 5e-3 gate), then falls
smoothly, crossing zero near i = 20–21, into a negative lobe (min ≈ −1.759e-3 at
i = 28) that decays monotonically toward the outer rings (|BC| < 1e-4 beyond
i ≈ 85). Neighbours of the argmax: i = 7: 4.448e-3, i = 8: 5.174e-3,
i = 9: 5.503e-3, i = 10: 5.501e-3, i = 11: 5.251e-3.

**Field values at the argmax ring (i = 9, axis column j = 40):**

- F1 = −0.07461621, F2 = −0.08011924, split F1 − F2 = +5.503033e-3.
- The split is **7.38 % of |F1|** and **6.87 % of |F2|** at that node — small
  relative to the fields, not a sign flip or an O(1) mismatch. Both fields are
  smooth into the axis there (last four x-columns at i = 9: F1 = −0.03321,
  −0.03967, −0.04986, −0.07462; F2 = −0.03707, −0.04417, −0.05503, −0.08012).

## Q2 — Is the BC argmax the same ring as the other maxima? No — three different rings

| quantity | field | (i, j) | r | x | value |
|---|---|---|---|---|---|
| f1eqf2 BC max | F1−F2 | i = 9, j = 40 | 1.609932 | 0.9986533 | 5.503033e-3 (unweighted, weight 1) |
| weighted maxPDE | F2 | **(18, 40)** | 3.698653 | 0.9986533 | weighted 4.986627e-3 (unweighted 5.030369e-3, row weight 0.991304) |
| f2_axis column max | F2 (E33) | **i = 1**, j = 40 | 0.115270 | 0.9986533 | 1.042690e-2 unweighted (weighted 1.039442e-3, row weight 0.099705) |

Per-field unweighted PDE maxima (over PDE rows only):

| field | max unweighted | (i, j) | r | x | signed |
|---|---|---|---|---|---|
| F0 | 2.403369e-3 | (20, 0) | 4.197132 | 0.0182368 | −2.403369e-3 |
| F1 | 3.162879e-3 | (20, 0) | 4.197132 | 0.0182368 | +3.162879e-3 |
| F2 | 1.042690e-2 | (1, 40) | 0.115270 | 0.9986533 | +1.042690e-2 |
| W | 3.094900e-4 | (1, 40) | 0.115270 | 0.9986533 | −3.094900e-4 |
| PH | 2.223745e-3 | (32, 0) | 7.377285 | 0.0182368 | −2.223745e-3 |

So: the BC max (ring 9), the weighted-maxPDE location (ring 18 — same axis
column, different ring), and the f2_axis column max (ring 1, the innermost PDE
ring) are **three distinct locations**. The F2 per-field unweighted maximum and
the f2_axis column maximum are the same entry (F2, i = 1, j = 40).

## Q3 — Sensitivity at the BC argmax ring (i = 9, j = 40, r = 1.609932)

**Required move.** The BC row at this node is exactly F1 − F2 with Jacobian
entries +1 (F1 node) / −1 (F2 node), weight 1. Zeroing it by moving F2 alone
requires

- ΔF2(9, 40) = **+5.503033e-3** (F2: −0.08011924 → −0.07461621), i.e. a 6.87 %
  change in that one nodal value. (The symmetric F1 move would be ΔF1 = −5.503033e-3.)

**What the adjacent PDE row says.** The F2 PDE row at the same node is the E33
row. Its current residual there: **+3.242494e-3 unweighted**
(+3.099015e-3 weighted, row weight 0.955750). Its Jacobian row (25 nonzeros),
extracted from jet-partials × stencils and **verified by finite differences**
(one extra residual evaluation per probe; FD and extracted values agree to all
printed digits, e.g. dE33/dF2(9,40): 5.2004e-3 both ways; dE33/dF1(9,40):
−131.026 both ways):

Dominant entries (unweighted ∂E33(9,40)/∂·):

| variable | value |
|---|---|
| F1 (9, 40) | −131.0263 |
| F0 (9, 40) | −127.5594 |
| F1 (9, 39) | +81.7142 |
| F0 (9, 39) | +77.5616 |
| F0 (10, 40) | +26.7540 |
| F1 (10, 40) | +26.5776 |
| F1 (8, 40) | +23.7776 |
| F0 (8, 40) | +23.5931 |
| F1 (9, 38) | −1.0547 |
| F0 (9, 38) | −0.3492 |
| **F2 (9, 40) — the BC variable itself** | **+0.00520035** |
| F2 (9, 39) | −1.5382e-6 |
| F2 (10, 40) (FD check) | +2.5194e-6 |

**Cost of the required move, through that row.** Moving F2(9, 40) by the
required +5.503033e-3 changes the E33 residual at (9, 40) by
0.00520035 × 5.503033e-3 = **+2.8618e-5** (first order): E33 would go from
+3.242494e-3 to a predicted +3.271112e-3 unweighted (+3.126366e-3 weighted) —
a 0.88 % change in that row, ~1000× below the 3e-2 f2_axis gate level. The
coupling of the E33 row to F2's own nodal values at this node is ~25,000×
weaker than its coupling to F1/F0 at the same and neighbouring nodes
(0.0052 vs 131.0 / 127.6); E33 at the axis node is, to the numbers above,
essentially indifferent to the F2 value the BC row constrains.

**Reading of the numbers (anatomy, not a ramp verdict).** At the argmax ring
the BC row is **not fighting the adjacent PDE row**: the one-variable move
that exactly zeroes the BC residual is nearly free for the E33 row at the
same node, so there is no discrete, localised inconsistency at ring 9. This
matches Q1's shape — the BC residual is a smooth, broad, signed lobe across
rings ~3–20 (peak plateau i = 8–11), i.e. the profile of a global F1/F2 axis
split the polish left behind, not a one-ring defect. Two scope caveats:
(a) this is a single-node linearisation — the effect of moving the *whole*
axis F2 column on *other* rows was not evaluated; (b) the decoupling is
one-directional — the reverse move (zeroing the BC by moving F1(9, 40) by
−5.503033e-3) would, through the same E33 row, change E33 by
(−131.0263) × (−5.503033e-3) ≈ **+0.721**, i.e. the BC row and E33 are
strongly coupled through F1, and almost uncoupled through F2.

## Q4 — Context: the x3 flat member's BC profile

`spin_sol_flat85_x3.npz` (G = 0), same per-ring profile F1[i, 40] − F2[i, 40]:

| statistic | flat member | midpoint (for contrast) |
|---|---|---|
| max \|BC\| | 5.540029e-4 | 5.503033e-3 |
| argmax ring | **i = 13, r = 2.502929** | i = 9, r = 1.609932 |
| median \|BC\| | 3.906e-9 | 3.565e-4 |
| mean \|BC\| | 7.074e-5 | 9.514e-4 |
| rings above half-max | 12 | 10 |

Top-5 flat rings: i = 13 (r = 2.502929, +5.540029e-4), i = 12 (r = 2.273705,
+5.519955e-4), i = 14 (r = 2.735711, +5.358744e-4), i = 11 (r = 2.048273,
+5.262629e-4), i = 15 (r = 2.971845, +5.010669e-4).

**Different ring:** the flat member's BC max sits at **i = 13**, not the
midpoint's i = 9 — but in the same neighbourhood and with the same shape: a
smooth plateau (i = 11–15 all within 10 % of its max; argmax/neighbour ratio
1.0036), over the same r ≈ 2.0–3.0 region where the midpoint's lobe sits
(r ≈ 1.4–2.3). Outside that lobe the flat member's BC residual is essentially
zero (median 3.9e-9, vs the midpoint's 3.6e-4 background).

---

*Method note:* all PDE/BC numbers come from a single `SolverX.residual`
evaluation per quantity on the saved snapshot (w_fixed = 0.85); the E33
Jacobian row was assembled entry-by-entry from `part_fns['F2']` jet-partials
times the sparse derivative-stencil rows (the same construction
`SolverX.jacobian` uses, restricted to one row) and independently verified
by finite differences. No existing file was edited; the only files written
are `diag_bc_anatomy.py` and this diagnosis.
