# DIAGNOSIS x3 — Step 0 decisive comparison, mesh-refinement pass

Date: 2026-12-03. Gate 2 spinning conversion, Door-2 commission, STTAZ.
Scripts: `spin_solver_x3.py` (fork of `spin_solver_x2.py`, graded x mesh
only), `step0_x3.py`; numbers in `step0_x3_results.json` plus a per-field
follow-up evaluation (same session, same machinery). LIGHT desk work
only: residual evaluations, no solves. No chain was built or launched.

## Verdict (up front)

**The resolution diagnosis is NOT proven. STOP per the brief's rule.**
The G_B/4 state's axis-column max unweighted F2 residual drops by only
**1.07×** on the x3 mesh (4.139e-2 → 3.885e-2), far short of the ≥3×
drop the brief set as proof. The flat control's same column *rises*
slightly (0.88× "drop"), so interpolation noise on that column is at
the ~1e-3 level for a smooth state and cannot explain the G_B/4
column's persistence at ~3.9e-2. Per the brief: the near-axis
sharpness is treated as a **continuum feature of the branch as
represented by this state**, and no re-licence on x3 is spent.
Steps 1–4 (pre-gate, gate re-licence, flat re-check, ramp) were
NOT executed.

## Step 0 numbers

Before = x2 operator (104×29 uniform, axis-adjacent node x = 0.98276)
on the stored state; after = the same state interpolated
(RegularGridInterpolator in (r, x)) onto the x3 mesh (104×41 graded,
axis-adjacent node x = 0.99865, last x-interval 0.00565 — 6.1× finer
than the x2 uniform spacing 0.03448), evaluated on the x3 operator
with NO solving.

| state | metric | before (x2) | after (x3) | factor |
|---|---|---|---|---|
| G_B/4 retry (`door2_ramp2_failed_UNCONVERGED.npz`, G = 0.00140535) | F2 axis-col max (unweighted) | **4.1393e-2** | **3.8846e-2** | **1.07× drop** |
| same | weighted maxPDE | 4.9731e-3 | 2.4773e+1 † | — |
| same | F1=F2 BC max | 2.0919e-3 | 1.9529e-3 | 1.07× |
| flat control (`spin_sol_flat85_x2.npz`, G = 0) | F2 axis-col max (unweighted) | 6.4559e-3 | 7.3550e-3 | 0.88× (rises) |
| same | weighted maxPDE | 6.2764e-3 | 2.5222e+1 † | — |
| same | F1=F2 BC max | 2.8756e-3 | 3.2587e-3 | 0.88× |

Before-values reproduce the ramp2 record exactly (retry best
4.9731e-3, f2_j28 4.139e-2, BC 2.092e-3; flat seed 6.276e-3 /
6.456e-3 / 2.876e-3) — the evaluation machinery is faithful.

† **The after-interpolation weighted maxPDE is an artifact, identified:**
in both states it is the PH (KG) row at the inner axis corner
(G_B/4: weighted 2.477e+1 at (i=3, j=40), r=0.431, x=0.9987,
unweighted 1.539e+2 at (i=1, j=40); flat: weighted 2.522e+1 at
(i=2, j=40), unweighted 1.593e+2 at (i=1, j=40)). The KG row's
azimuthal term carries 1/(r²(1−x²)); at (i=1, j=40) that factor is
~2.8e4, so ~5e-3-level interpolation error in PH near the corner is
amplified to O(1e2). The flat control — a smooth, judged-clean state —
shows the *same* blow-up at the *same* corner (1.59e2 vs 1.54e2), so
this number measures interpolation×operator amplification at the
corner, not either state's quality. It does not touch the decisive
metric: the F2 axis-column max is computed from E33 rows only.
Per-field x3 maxima for the G_B/4 state (weighted / unweighted):
F0 4.94e-2 / 6.68e-2, F1 9.12 / 9.51 (interp noise at j=39,
r→R and r→0 ends), F2 3.41e-2 / 4.83e-2 (unweighted argmax at
(i=1, j=36), not the axis column), W 2.15e-3 / 2.53e-3, PH as above.
For the flat control: F0 4.21e-3, F1 1.24e-2, F2 7.15e-3, W 1.37e-3
(weighted) — i.e. off the PH corner, the interpolated flat state sits
at its usual ~1e-2-or-below level on x3, while the G_B/4 state's F2
axis column stays at 3.9e-2.

## Caveat recorded with the verdict

Interpolation cannot inject structure the x2 state never contained:
the interpolant inherits the x2 state's own near-axis kink
(DIAGNOSIS-x2-wall Q3: the kink is in the field values themselves).
So this test's negative result reads precisely as: *the branch as
represented by the best G_B/4 state available still violates E33 at
~3.9e-2 in the axis column when its field is sampled on a 6× finer
near-axis mesh* — under the brief's pre-registered rule, that is the
continuum-feature branch of the fork, and the pass stops here.

## Graded-node operator verification (hazard check, for the record)

`_deriv_matrices_1d` builds its 3-point weights from the actual node
positions (`_quad_weights`), and the ghost mirror is
`xg = 2·b − x[0]` — both position-based, hence grading-aware.
Verified on the nx=41 graded nodes:

- General quadratic: Dx/Dxx errors at rows j ≥ 1 are 1e-13–1e-15
  (machine level); the ONLY large errors are at the ghost row j=0
  itself (Dx 3.48e-1, Dxx 1.93e+1) and ONLY for a test function that
  violates the even parity the ghost assumes.
- Even quadratic (the parity class the equator ghost is built for):
  max Dx err 2.6e-14, max Dxx err 4.0e-12 over ALL rows including
  the ghost row.
- Smooth even test f = exp(x²): equator-row errors Dx 4.8e-5,
  Dxx 1.3e-3 (truncation level); axis (plain) row Dx 6.9e-4,
  Dxx 3.4e-1 — the plain row's known O(h) second-derivative
  truncation, same character as on x2.
- Full Jacobian FD check on the x3 solver (smooth state = flat
  member interpolated to x3, random unit direction, central
  differences): max|J·v − FD| / max|J·v| = **3.78e-10** (ε=1e-6),
  **2.67e-9** (ε=1e-7) — programme standard met.

**Decision: the ghost-stagger equator / plain axis construction is
CORRECT on graded nodes; no 'plain at both ends' substitution is
needed.** (Note: `step0_x3.py`'s printed "GHOST SUSPECT" line came
from its own pre-set criterion, which wrongly demanded the ghost row
be exact for a *non-even* quadratic; the per-row analysis above
supersedes that line. The script and its JSON are left as-run, with
this file as the correction of record.)

Dx row 0 (ghost): [−13.9008, +13.9008, 0, 0]; Dxx row 0:
[−762.2405, +762.2405, 0, 0] (folded mirror — derivative of an even
extension at the first staggered node). Dx last row (plain):
[…, +51.1452, −301.0417, +249.8965]; Dxx last row:
[…, +18101.0632, −43915.2245, +25814.1613].

## Fork status

`spin_solver_x3.py` exists and is operator-verified (diff vs x2:
docstring + `make_mesh_x` grading only). The remaining x3 forks
(check_transform_x3, run_gate_x3, reads_x3, door2_reads_x3, ramp,
chain, launcher) were NOT built — Step 0's STOP rule fired first,
exactly as the brief ordered. Nothing judged was overwritten; the
heavy slot was never taken.
