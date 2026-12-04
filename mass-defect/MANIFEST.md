# MANIFEST — mass-defect

**Paper:** A signed mass defect for matter hosting a density-coupled scalar level in Einstein's equations: a fenced, testable prediction
**DOI:** 10.5281/zenodo.24798426
**Producing work:** FL-675 (ECF-T coupling + Stage B reduction gate) and FL-676 (Stage C level cells), verdict VB-R303.
**Staged:** Dec 3, 2026. Staging only — nothing pushed to GitHub.

## Computation 1 — FL-675 coupling + gate, and FL-676 Stage C cells (the paper's numbers: level plateaus L5/L6, mass defect −9.7% / −15.2%, wedge, compactness ladder, knot scan)

Verification basis: RESULTS-fl676-2026-11-29.md states all numbers are from the builds' own logs and cell files (`fl675-build/gate.log`, `fl676-build/cells*/`); the judged cells rest on the v2 protocols in `run_cells2.py` (f0-scan + G-continuation) with `run_cells3.py` the shooting protocol for L1b/L2, both importing the gated FL-675 solver `coupled_solver.py`; the Stage B gate that licensed every coupled number was run by `run_gate.py` (gate PASS, anchor devs ≤ 5.5e-06).

| File | Bytes | SHA-256 |
|---|---|---|
| code/coupled_solver.py | 7029 | 22f724d3ed0c4ecb33f5e7769694ab76c03a1d963f045f74def12fb35a4f6eaf |
| code/run_gate.py | 3053 | 0b9d9687a510092d474bc34d71af63551056f03c764329ea573102c6be0a31bf |
| code/run_cells2.py | 10103 | f4f78c8e3b61c2a463abb47ca0fa6fa006da0ab797a1be939eb54859eb9c51cb |
| code/run_cells3.py | 5664 | 77f2e0223db8bc4794a72f25e118b7667b9a8634c4d8300bb17497209c992f8e |

Not staged: `fl676-build/run_cells.py` (v1 protocol — diagnosed trivial-branch instrument defect; its cell files are retained unjudged per the results face, so it did not produce the paper's judged numbers). Cell outputs (.json/.npz) and logs are run outputs, not code — excluded by the code+text-records-only staging rule.

## Records staged

| File | Bytes | SHA-256 |
|---|---|---|
| records/DESIGN-fl675-einstein-house-coupling-2026-11-29.md | 15333 | a68fc100ec4509e3bff73eeeee66a9f1b5c6b0c45e231c0067ddf3b6f571aac4 |
| records/DESIGN-fl676-level-in-einstein-house-2026-11-29.md | 11999 | 7be6e5af796fe5dbdb2a75b1692cc0623ad9b1df95f15837f52c7c2320046480 |
| records/RESULTS-fl676-2026-11-29.md | 12721 | 3681fe3ae1bdeece417362cadd992ed06af1a14522bf97174434fe55b54ac96e |
| records/VERDICT-VB-R303.md | 3934 | 3835b76623d7cc5798a71f9a063a35eec10e530197446bdb98cbd31d42f801ae |

## Run instructions (as stated on the faces / in the code)

- Environment: the STTAZ venv (`~/workspace/research/sttaz-v2/venv/bin/python`, numpy/scipy); one heavy job at a time; cells are light BVP runs executed sequentially.
- Gate first: run `run_gate.py` from `fl675-build/` — no coupled number counts until it prints GATE PASS (design fence).
- Stage C: run `run_cells2.py` from `fl676-build/` (writes `cells2/`), then `run_cells3.py` for the L1b/L2 shooting cells (writes `cells3/`). Both import `coupled_solver` from `../fl675-build`.
- Inputs not staged: the judged FL-631 anchor profiles (`fl631-build/anchorA_base.npz`, `anchorB_base.npz`) used as gate guesses — binary run inputs, outside this paper's staging scope.

## Secret scan

All staged files scanned for KEY/TOKEN/SECRET/PASSWORD/BEARER/credential patterns: no hits (only the Python variable name `key` in run_gate.py). Nothing excluded on secret grounds.
