# MANIFEST — galaxy-bundle

**Paper:** A sextic scalar family in Einstein's equations, measured against 147 SPARC galaxies…
**DOI:** 10.5281/zenodo.24798464
**Producing work:** FL-682 Stage 1 (SPARC population fits, VB-R311), FL-668-S (dilute branch + anchor fit, VB-R308), FL-679 (whole halo, VB-R309).
**Staged:** Dec 3, 2026. Staging only — nothing pushed to GitHub.
**Data fence:** no SPARC galaxy data catalogues staged. The fit codes read SPARC data from `fl-galaxy-rotation-build/data/` in the original tree; that data is NOT included here.

## Computation 1 — sparc-fits/ — FL-682 Stage 1 (population arrangement fits: SPH PASS / RING FAIL / DISK CAN'T-SEPARATE)

Verification basis: RESULTS-fl682-stage1-2026-11-30.md states it was judged from `fl682-build/fl682_scan.json` + `judge_results.json` ("judge.py applies the frozen §6 grammar"); BUILD-FL682.md names `stage_fit.py` as the fit code and `judge.py` as the judge, launched by `launcher.sh`. Output check: primary-arm SPH median χ²_red 0.3919 in the results face matches the scan the staged code produced.

| File | Bytes | SHA-256 |
|---|---|---|
| sparc-fits/code/stage_fit.py | 10832 | 8fce88f2fa6002ed696802656a24708a432c43410ac6ade4fd7f3b373e4e47ca |
| sparc-fits/code/judge.py | 5325 | 5ef18f9a6e2e1102eba404fd001ffa2b0bb304b1d7ba9eb4180bd4acf980ee34 |
| sparc-fits/code/launcher.sh | 878 | 29197a5ba2bbb379cb29176a0d241cf58be4f014a064685b8690e6288ee28546 |

Records: records/DESIGN-fl682-gate4-formation-2026-11-30.md (16882 B, sha256 3e2f99c910541580ec4e7bdd16fa61e5a47aacb1be5c4f21911c701c2fc73a41) · records/RESULTS-fl682-stage1-2026-11-30.md (5865 B, 31c90c63cc9f4f330d827d1567d9349dbf6b045577d941c35178bb27e4dcd851) · records/VERDICT-VB-R311.md (3434 B, 29de4ae3f8cda27016fe20c8d11413f517f74c685bff2c20b1adac45dac89083) · records/BUILD-FL682.md (2390 B, 78b380e02be7164c15e1b4e417eca33228ccbd9b46e1fe2cc105a34b68db4157)

Note: `stage_fit.py` loads `shapes.npz` if present and otherwise recomputes and re-archives it (`build_shapes()`), so the binary shape archive is a generated intermediate, not source — excluded under the no-.npz staging rule without losing reproducibility. `judge.py` also reads the FL-679 scan (`fl679-build/fl679_scan.json`) for competitor medians.

## Computation 2 — dilute-branch/ — FL-668-S (dilute branch construction, C₀ = 9.94415; Stage B shared-anchor SPARC fit, FAIL)

Verification basis: RESULTS-fl668s-2026-11-30.md names the build on its face: "`fl668s-build/` (`stageA_branch.py`, `stageB_fit.py`; solver = FL-675 `coupled_solver.py` imported unmodified at α = 0)". The staged `coupled_solver.py` copy is byte-identical to the mass-defect staging copy (same sha256).

| File | Bytes | SHA-256 |
|---|---|---|
| dilute-branch/code/stageA_branch.py | 6866 | 23ed222642aa0a9ed876e0b0d7dde7c5cc313abe62850fd4cc5cef4f7ee0b45b |
| dilute-branch/code/stageB_fit.py | 7656 | 129313092e1e1ee87ee58a52f884ae6be39bc7e6469b555d018067e08c4b2b23 |
| dilute-branch/code/coupled_solver.py | 7029 | 22f724d3ed0c4ecb33f5e7769694ab76c03a1d963f045f74def12fb35a4f6eaf |

Records: records/DESIGN-fl668s-dilute-branch-anchor-scan-2026-11-30.md (13688 B, 76f4ec0c068a393d4afbfd8ac817eb8385c18094ab0960415978d94a7f51c828) · records/RESULTS-fl668s-2026-11-30.md (6954 B, 03df94d922596ddaa62909b893f86b105368a2bf7556cda164535a02cfb63a23) · records/VERDICT-VB-R308.md (4512 B, a5b41c71b141e744ae38ec1e2f7fbe32fe189e33ff122a02b49ed250718b2e01)

Not staged: `probe_branch.py` … `probe_branch4.py` in fl668s-build (pre-design exploratory probes; the results face names only stageA/stageB as the build). Generated binary inputs `core_shape.npz` / `branch_profiles_B.npz` (deepest-rung profile shape, produced by the Stage A computation) are excluded under the no-.npz rule — a full rerun needs them regenerated from the Stage A run outputs.

## Computation 3 — whole-halo/ — FL-679 (one dilute lump as the whole halo, 4 ALL-OPTIONS arms, FAIL)

Verification basis: RESULTS-fl679-2026-11-30.md names the build on its face: "Build/run/judge: `fl679-build/stage_fit.py`, `fl679-build/fl679_scan.json`, `fl679-build/run.log`, `fl679-build/judge.py`, `fl679-build/judge_results.json`", and its machinery check (primary arm reproduces FL-668-S Stage B competitor medians exactly: NFW 0.6906, Burkert 0.3919) ties the code to the paper's numbers.

| File | Bytes | SHA-256 |
|---|---|---|
| whole-halo/code/stage_fit.py | 10339 | 86fa2c840d7ce65fb55b2d81bf64aaa8aacb6eaafe4158cfa52c283be705986f |
| whole-halo/code/judge.py | 5362 | 6db7fa19a15f18c91bc223223e49d7713db29596e1ea72f411100025cff71a2c |

Records: records/DESIGN-fl679-whole-halo-2026-11-30.md (13202 B, bbe6afccd35885810f0c4d52f78c8b6b65a0b2f769c1828070eea0a56bc107e5) · records/RESULTS-fl679-2026-11-30.md (8855 B, c6ea0374f77f810973ab268adca8dc7dde6a1b1e6ddf3fb26363d1d2f338cce8) · records/VERDICT-VB-R309.md (4957 B, 97fd332fdec179f35f8666e970fb9c55619fcf45036016841438e3e7d8429805)

Note: `stage_fit.py` inherits FL-668-S machinery and loads `core_shape.npz` + C₀ from `fl668s-build/` (see dilute-branch note above).

## Run instructions (as stated on the faces / in the code)

- Environment: the STTAZ venv (`~/workspace/research/sttaz-v2/venv/bin/python`, numpy/scipy).
- FL-668-S: run `stageA_branch.py` (Stage A branch, writes stageA.json), then `stageB_fit.py` (Stage B scan, checkpointed per μ).
- FL-679: run `stage_fit.py` (checkpointed per (arm, μ) into fl679_scan.json, ~5 min wall per the results face), then `judge.py`.
- FL-682: `launcher.sh` waits for the shared heavy lock, then runs `stage_fit.py` + `judge.py`. `FL682_SMOKE=1` runs the 10-galaxy SPH smoke.
- All SPARC fits require the SPARC data directory (not staged, per the data fence).

## Secret scan

All staged files scanned for KEY/TOKEN/SECRET/PASSWORD/BEARER/credential patterns: no credential hits — matches were only the Python variable name `key`, dict sort keys, and a "token-based parser" comment in stageB_fit.py. Nothing excluded on secret grounds.
