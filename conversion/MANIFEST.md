# MANIFEST — Conversion paper (staged for GitHub push; NOT pushed)

**Title:** Conversion of a Sextic-Potential Complex Scalar Field into Einstein's Equations: Anchored Solutions, Benchmark Results, and Judged Follow-On Tests
**DOI:** 10.5281/zenodo.24692909 (Nov 30, 2026)
**Staged:** 2026-12-03. Staging only — nothing has been pushed to GitHub.

**Manuscript location (not staged):**
`~/workspace/your_files/zenodo-conversion-deposit-2026-11-30/conversion-deposit-2026-11-30.md`
(+ PDF and `VERIFICATION-LOG.md` / `zenodo-metadata-sheet.md` / `DOI.txt` in the same directory).
All code and faces below are copied unmodified from `~/workspace/research/sttaz-v2/`.

## Verification basis (per component)

- **FL-630 / FL-631 (the conversion itself, paper §2–§3):** `RESULTS-fl631…` states
  "Instruments: FL-630's validated `fl630_solver.py` imported unmodified; reads in
  `fl631-build/fl631_reads.py`", and its instrument finding #3 records the ladder was
  built by FL-630 step1b's f0-scan method. `fl631_step1.py` / `fl631_step2.py` import
  `fl630_solver` and `fl631_reads` and reproduce the paper's numbers (G_A = 0.0090293,
  β_conv = 1.00110 / 1.00081). The deposit's §6 likewise names "the programme's
  validated FL-630 solver, imported unmodified" as the conversion solver.
- **FL-675 / FL-676 (level in Einstein's house + mass defect, paper §4):**
  `DESIGN-fl675…` names the build explicitly: "`fl675-build/coupled_solver.py` — the
  FL-630 solver's system extended per §2"; `run_gate.py` is its Stage B reduction gate
  (GATE PASS in `fl675-build/gate.log`, cited on the FL-676 results face).
  For the FL-676 cells: `RESULTS-fl676…` cites `cells2.log` / `cells3.log` as the judged
  runs and states v1 cell files are "retained unjudged" — so `run_cells2.py` and
  `run_cells3.py` are staged and `run_cells.py` (v1, unjudged) is deliberately NOT staged.
- **FL-668-S (dilute branch + SPARC core fits, paper §4):** `RESULTS-fl668s…` names the
  build on its face: "`fl668s-build/` (`stageA_branch.py`, `stageB_fit.py`; solver =
  FL-675 `coupled_solver.py` imported unmodified at α = 0)". The probe scripts
  (`probe_branch*.py`) are not named as producing code and are NOT staged.
  Code only — no SPARC data files staged.
- **FL-679 (whole-halo fits, paper §4):** `RESULTS-fl679…` names on its face
  "Build/run/judge: `fl679-build/stage_fit.py`, … `fl679-build/judge.py`". Both staged.
  Code only — no galaxy data staged.
- **Spinning member (Gate 2, paper §4): UNMAPPED — code NOT staged.** `fl-spin-build/`
  holds three solver generations (plain, `_x`, `_x2`, `_x3`) plus dozens of diagnostic /
  assault / continuation scripts, and neither the spinning results face nor the frozen
  design names a single producing driver for the Gate 2 numbers the paper records.
  Staging any subset would be approximate, so only the spinning design/results faces
  are staged (in `records/`). The paper itself records the gravitating spinning members
  as not converged and unjudged.

**Yang–Mills fence:** no Yang–Mills code is staged. Every staged solver is the
STTAZ-side code in `~/workspace/research/sttaz-v2/`; the staged files were grepped
for Yang–Mills references — none. (The FL-630 solver header cites the programme's own
Family-2 conventions, not any Yang–Mills code.)

## Code files staged (`code/`, grouped by source build directory)

| File | Bytes | SHA-256 |
|---|---|---|
| fl630-build/fl630_solver.py | 5257 | 93c8b255de26dd07669c780c80ddc519bfdfdb75e28b69a221835c981f4f5720 |
| fl630-build/fl630_step1_anchor.py | 8287 | 8a45ed74c531309d0555a02bd24b7cd64a2b6df4b2927ffed704c1d06f9c425e |
| fl630-build/fl630_step1b_f0scan.py | 2985 | 8b0bc5fe82dc4be4afdf70884afdf84a331b80f0ad2b1183b83f86cf224187bc |
| fl631-build/fl631_step1.py | 7456 | e686d8f83a2bee95c2d79202c71ebf2d5289307fd57302ad0693b268a34b6097 |
| fl631-build/fl631_step2.py | 16053 | c3afe122cf0fcdb41b16c94a5c7639eea44ab4d484db8d401cb7d14b26037245 |
| fl631-build/fl631_reads.py | 5305 | 6e84fbb551bbdea794eb415fb44c812895cc9b397ec747f99fd07f3581957450 |
| fl675-build/coupled_solver.py | 7029 | 22f724d3ed0c4ecb33f5e7769694ab76c03a1d963f045f74def12fb35a4f6eaf |
| fl675-build/run_gate.py | 3053 | 0b9d9687a510092d474bc34d71af63551056f03c764329ea573102c6be0a31bf |
| fl676-build/run_cells2.py | 10103 | f4f78c8e3b61c2a463abb47ca0fa6fa006da0ab797a1be939eb54859eb9c51cb |
| fl676-build/run_cells3.py | 5664 | 77f2e0223db8bc4794a72f25e118b7667b9a8634c4d8300bb17497209c992f8e |
| fl668s-build/stageA_branch.py | 6866 | 23ed222642aa0a9ed876e0b0d7dde7c5cc313abe62850fd4cc5cef4f7ee0b45b |
| fl668s-build/stageB_fit.py | 7656 | 129313092e1e1ee87ee58a52f884ae6be39bc7e6469b555d018067e08c4b2b23 |
| fl679-build/stage_fit.py | 10339 | 86fa2c840d7ce65fb55b2d81bf64aaa8aacb6eaafe4158cfa52c283be705986f |
| fl679-build/judge.py | 5362 | 6db7fa19a15f18c91bc223223e49d7713db29596e1ea72f411100025cff71a2c |

## Records staged (`records/`)

| File | Bytes | SHA-256 |
|---|---|---|
| STUDY-DESIGN-fl630-einstein-conversion-break-test-2026-11-25.md | 22508 | 1e80bc74208e78402a2658a5af822535cf850c268f349f3ebbbd784d77451595 |
| RESULTS-fl630-einstein-conversion-2026-11-25.md | 10931 | 0a389e799f7b1ce0747f119da4c1fda1755cddfc1c0e0f7f21ac0694b8aea27a |
| HOW-IT-WAS-DONE-fl630-2026-11-25.md | 4118 | a665232b96906049907da7fd128e05aae50a22491ed6fcc4eae154474959d68a |
| STUDY-DESIGN-fl631-einstein-conversion-r2-2026-11-26.md | 13597 | 4214ea4766010a0c84f0a3aeb774f06426ffdee1b80390f8ce9db6ebc5991920 |
| RESULTS-fl631-einstein-conversion-r2-2026-11-26.md | 11712 | ff5f570a69c44b4f691916c18f7c8cd8ca9ea4ce6b408f5372605204f9c536c9 |
| HOW-IT-WAS-DONE-fl631-2026-11-26.md | 3736 | 16ddb9d0b7e13dd58e46922bf99031dfe8ae302a6fecd7e6dd82ea8b5ff196a0 |
| DESIGN-fl675-einstein-house-coupling-2026-11-29.md | 15333 | a68fc100ec4509e3bff73eeeee66a9f1b5c6b0c45e231c0067ddf3b6f571aac4 |
| DESIGN-fl676-level-in-einstein-house-2026-11-29.md | 11999 | 7be6e5af796fe5dbdb2a75b1692cc0623ad9b1df95f15837f52c7c2320046480 |
| RESULTS-fl676-2026-11-29.md | 12721 | 3681fe3ae1bdeece417362cadd992ed06af1a14522bf97174434fe55b54ac96e |
| DESIGN-fl668s-dilute-branch-anchor-scan-2026-11-30.md | 13688 | 76f4ec0c068a393d4afbfd8ac817eb8385c18094ab0960415978d94a7f51c828 |
| RESULTS-fl668s-2026-11-30.md | 6954 | 03df94d922596ddaa62909b893f86b105368a2bf7556cda164535a02cfb63a23 |
| DESIGN-fl679-whole-halo-2026-11-30.md | 13202 | bbe6afccd35885810f0c4d52f78c8b6b65a0b2f769c1828070eea0a56bc107e5 |
| RESULTS-fl679-2026-11-30.md | 8855 | c6ea0374f77f810973ab268adca8dc7dde6a1b1e6ddf3fb26363d1d2f338cce8 |
| DESIGN-spinning-conversion-FROZEN-2026-11-29.md | 14744 | 35d1d55ead8599a7a2f7080682369bb6829acafe274f1ff3510406f1193d2aad |
| STUDY-DESIGN-spinning-conversion-einstein-house-2026-11-28.md | 24376 | c46007170e66b366afbd0572f54340013736eaabc945333747aa92fb0b4b882c |
| RESULTS-spinning-conversion-2026-11-29.md | 679 | daeb507042b09fcef87d9c242f1070375e9986ddf0d9e4c1daa8270b96c46385 |

Not staged: all `.npz` profiles, `.json` run states, and run logs in the build
directories (data/outputs, excluded per staging rules); FL-676 v1 `run_cells.py`
(unjudged); FL-668-S probe scripts (not named as producing code); all spinning code
(UNMAPPED, above).

## Run instructions

No standalone run instructions are stated on the faces. The scripts are Python 3
(numpy/scipy), checkpointed, and emit PROGRESS heartbeat lines; several carry
hardcoded source-tree paths (`/home/hatch/workspace/research/sttaz-v2/…`) and
cross-imports exactly as grouped here (FL-631 imports `fl630_solver`; FL-668-S
imports FL-675's `coupled_solver`), so the build-directory grouping above must be
preserved / paths adjusted to re-run.

## Secret scan

Every staged file was scanned for KEY / TOKEN / SECRET / PASSWORD / private-key /
cloud-key patterns on 2026-12-03: **no hits**.

## GitHub layout note (added at push, Dec 3, 2026)
On GitHub, this folder carries the FL-630/FL-631 conversion code only. The conversion record's judged follow-on code lives with the papers that published it: FL-675/FL-676 code in `../mass-defect/`, FL-668-S code in `../galaxy-bundle/dilute-branch/`, FL-679 code in `../galaxy-bundle/whole-halo/`. The follow-on design/results faces remain in this folder's `records/`, as they are part of this paper's record.

## Addition (Dec 10, 2026) — the spinning solver

The `spinning-solver/` subfolder holds the Door-2 SolverX3 lineage that produced
this paper's converted spinning member (verdict VB-R380): solver, drivers, gate
and reads scripts and results, the converged member file, and the diagnosis
records for the earlier generations. See `spinning-solver/README.md`.
