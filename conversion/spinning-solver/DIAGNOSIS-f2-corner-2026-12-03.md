# DIAGNOSIS — the F2 corner wall, Gate 2 spinning conversion (x system)

Date: 2026-12-03. Desk diagnosis, LIGHT work only: residual evaluations
on the one saved state `door2_polish_best_UNCONVERGED.npz`
(G_B = 0.0056214, ω = 0.85, n = 1, SolverX fine grid 104×29).
No solves run; the live `run_door2_trfcont_x.py` run was not disturbed.
Diagnostic scripts: `diag_f2_terms.py`, `diag_f2_stencil.py`.

## Verdict

**(b) BC/stencil-row conflict — root cause. (a) removable-factor
amplification — contributing, sets where the wall peaks. (c) genuine
roughness — excluded.**

The axis-adjacent x row (j = 28, x = 0.98276) of SolverX's derivative
matrices is built with the wrong parity. The fields are even in θ,
hence **linear in (1−x) at the axis with u_x(axis) ≠ 0**; the
ghost-stagger mirror in x imposes even-in-x (u_x(1) = 0 in the fit).
Every PDE row in the j = 28 column is therefore enforced with corrupted
jets, conflicts with the correct interior rows, and cannot be polished
away. The corner node (i = 1, j = 28) is where that column's defect
meets E33's largest coefficient amplification (smallest r ring), so the
unweighted maximum lands there.

## The numbers

### Reproduction + the weighting question
- Weighted maxPDE reproduced exactly: **2.310647e-02**; unweighted
  maxPDE 1.236687e-01 = F2 at (i=1, j=28), r = 0.11527, x = 0.98276. ✓
- Row weight at the wall node: r²/(r²+0.12) = **0.099688**, so the
  corner's weighted value is only 1.233e-02. **The headline weighted
  maxPDE 2.3106e-02 is a different node**: F2 at (i=12, j=28),
  r = 2.2737, unweighted 2.364e-02, weight 0.9773. The top-8 weighted
  PDE rows are **all F2, all in the j = 28 column** (i = 9…16,
  unweighted 1.4e-02…2.4e-02). One disease, one column; the weight
  explains 0.124 → 0.0123 at the corner but the weighted wall is the
  same column in the body.
- F2 unweighted residual along i = 1 rises monotonically toward the
  axis (j = 24…28: 0.0451, 0.0505, 0.0590, 0.0750, 0.1237); along
  j = 28 it is elevated at every r (i = 2: 0.0204 vs 0.0122 at j = 27 —
  ratio ≈ 1.65, the same ratio at i = 1, 3, 4, 5).
- The wall node is a genuine PDE row: `('F2', node(1,28))` is **not**
  in the BC dict. Its neighbours are replaced rows: F2 at i = 0 is
  `neu_r`; **F1 at the same node (1,28) is replaced by the `f1eqf2`
  axis-regularity row** — so at the axis column the F1 PDE is absent
  while F1's (corrupted) jets still feed E33.

### (b) evidence — the axis-row stencil is the wrong operator
Derivative matrix rows on the x mesh (dx = 1/29 = 0.034483), from
`spin_solver._deriv_matrices_1d(..., 'ghost-stagger', b_hi=1.0)`:
- Dx row j = 28: **[−14.5, +14.5]** on (j=27, j=28) = (u₂₈−u₂₇)/(2h)
  — exactly **half** the slope of a smooth field (interior row j = 27
  is the correct centred [−14.5, 0, +14.5]).
- Dxx row j = 28: **[+841, −841]** = (u₂₇−u₂₈)/h² ≈ **−u_x/h** — a
  first-derivative operator, not a second derivative (interior:
  [841, −1682, 841]).
Measured on the saved state (near-axis fits u vs (1−x), j = 23…28, are
clean linear+quadratic with nonzero slope):
- F0 at i = 12: fit u_x(axis) = **+2.020**; solver Dx(j=28) = +1.044
  (≈ half); solver Dxx(j=28) = **−60.56** vs independent 5-point
  **+61.27** (sign-flipped; −u_x/h = −58.6 accounts for it).
- Same pattern everywhere checked: F1 i = 12 (Dx −1.061 vs fit −2.037;
  Dxx +61.53 vs −66.07), F2 i = 12 (Dx −1.045 vs −2.025; Dxx +60.63 vs
  −61.35), F0 i = 1 (Dxx +0.613 vs −0.453), W i = 1 (Dxx +3.466 vs
  −5.508). At j = 27 (interior stencil) solver and independent jets
  agree to ~3–4% (F0_xx at i = 12: 28.92 vs 27.73). The defect is
  confined to the boundary row.
- Independent-stencil E33 (5-point polynomial jets, no parity
  assumption): at (12,27) the continuum residual is **−4.8e-04**
  (the state is an excellent continuum solution in the body), but at
  j = 28 it is 2.5e-02…9.6e-02 down the whole column ((2,28): 9.59e-02,
  (12,28): 6.59e-02, (30,28): 2.51e-02 vs solver-jet 3.26e-03 there).
  The polish fitted the state to the **wrong discrete equation** at
  the axis row; the true equation is violated there, and the solver's
  own residual in that column stalls at 1e-2…1.2e-01 because the
  corrupted row conflicts with the interior rows + the F1=F2 BC.
- The equator end (j = 0) has the same ghost form but is **not**
  defective: even-in-x about x = 0 is the correct parity at the
  equator (u_x(0) = 0). No equator wall exists. Likewise the
  (r, θ) solver's ghost-stagger is in θ about θ = 0, where even parity
  is correct — its flat member converged (weighted maxPDE 5.4e-06).
  The x-fork transplanted a θ-mirror into x, where the parity is
  wrong. This is the defect's origin.

### (a) evidence — real amplification, not the root cause
F2's solve row is **E33 alone** (`SOLVE_SET['F2'] = [('E33', 1.0)]`).
E33 carries the overall factor exp(−4F0−4F1) / (4 r² (x²−1)).
Sympy-expanded into 73 additive terms and evaluated on the saved state
at the wall node: individual terms reach **±2.60e+03** (F0_xx monomial
triple −2596.6 / +1344.3 / +1253.9; F1_xx triple +2558.6 / −1324.6 /
−1235.5), Σ|terms| = **1.06e+04**, net = **+0.1237**. The monomial
triples are the pieces of numerators ∝ (1−x²)² split over the
(x²−1) denominator; each triple cancels to O(1) (F0_xx triple: +1.57;
F1_xx triple: −1.55; W_xx quadruple: −8e-05). At the control node
(30,14) Σ|terms| is only 9.97e-02. So the corner is doubly amplified:
1/(1−x²) = 29.2 and 1/r² = 75.3 coincide there, and post-cancellation
group coefficients are still (1−x²)/r² = 2.57 (F_xx groups) and
x/r² ≈ 74 (F_x groups) at i = 1.
But roundoff is **not** the blocker: the cancelling monomials share
the same jet, so they cancel algebraically at ~1e-12 in double
precision, and SolverX evaluates the factored (unexpanded) form
anyway. (a) explains why the wall *peaks* at the corner and why the
row is ill-conditioned; it does not explain why the column cannot
converge. (b) does.

### (c) excluded — the field is smooth at the corner
F2 values around the corner are O(1e-3) and monotone (i = 1,
j = 24…28: −0.000905, −0.000661, −0.000341, +0.000106, +0.000839);
F2 jets at (1,28) are O(0.01–0.6), same class as neighbours. Near-axis
fits of all four metric fields are clean linear+quadratic in (1−x).
No spike, no unresolved structure in the solution itself — the large
jets at (12,28) (F0_xx ~ ±61) are smooth body variation, and the
solver/indep disagreement there is the stencil's, not the field's.

### Comparison systems
- Flat x re-check (`spin_sol_flat85_x.npz`, G = 0, re-evaluated here):
  F2 unweighted max **1.603e-02 at (i=1, j=24)** — innermost ring, not
  the corner; F0 max 8.84e-03 at (1,28). That state was interpolated
  from the θ solution, never fitted to the defective operator, so its
  residuals stay truncation-class (≤1.6e-02) on the innermost ring.
  The G_B polish, fitted against the defective axis row, concentrated
  the irreducible conflict into that column and blew the corner up
  8× above the flat member's F2 level.
- (r, θ) system: no such wall — flat member converged at weighted
  5.4e-06 (see (b) evidence: θ-mirror parity is correct there).

## Minimal fix spec (NOT applied — no existing file changed)

New fork file: **`spin_solver_x2.py`** (copy of `spin_solver_x.py`),
one functional change in `GridX.__init__`:

- Build the x derivative matrices with the axis end **plain**
  (one-sided 3-point, as already used in r) instead of ghost-stagger:
  `Dx, Dxx = _deriv_matrices_1d(self.x, 'ghost-stagger', 'plain',
  b_lo=0.0, b_hi=1.0)` — equator ghost retained (correct parity
  there), axis mirror removed. Everything downstream (jets, Jacobian
  via `grid.D`, BC rows, row weights) is unchanged, since all of it
  reads the matrices generically. `D['rx'] = D['r'] @ D['x']`
  inherits the fix automatically.
- Acceptable alternative, if a centred axis row is preferred: a
  parity-correct ghost value u_ghost = 2·u₂₈ − u₂₇ (linear-in-(1−x)
  extrapolation, the correct near-axis behaviour) folded at the
  mirrored node x_g = 2 − x₂₈. The plain one-sided row is the smaller
  change and is recommended.
- Out of scope for the minimal fork: the E33 factored form. No
  expression change is required; optionally, a later fork could
  pre-cancel the (x²−1) factor in `solve_exprs` to reduce row
  conditioning, but that is not what blocks convergence.

## Re-licence requirement (state only — do NOT launch here)

No spinning number from the fork counts until, on the fork:
1. the **§5 reduction gate re-PASSes** — the `run_gate_x.py` gate
   sequence re-run against `spin_solver_x2` (n = 0 reduction, gate
   members A/B at base + fine grids, reproducing the FL-631 judged
   anchors within the gate's frozen bars, as recorded in
   `gate_results_x.json` for the current solver); and
2. the **flat-member re-check** (step 4: judged θ flat member
   interpolated to the x grid, Q / J = nQ reads) re-PASSes on the fork.
Only after both may a Door-2 polish/continuation be re-attempted on
the fork. Neither gate run was launched in this diagnosis (light-work
brief; the heavy lock is owned by the running TRF continuation).
