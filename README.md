# STTAZ — Einstein-house papers: production code

**Author:** Skyler Ian Karash Krieger (ORCID 0009-0008-5886-9872)

> **Dark-matter candidacy fence (standing, Dec 3, 2026):**
> Dark-matter candidacy is **UNDECIDED**. The lifetime test
> (FL-671) is still running. No physical mass scale has been
> frozen. The field is a member of the published Q-ball /
> solitonic boson star family. Nothing in this repository
> presents the field as established dark matter; measurement
> results are stated exactly as their papers state them, with
> their papers' own fences intact.

This repository holds the producing code and the design/results
records for the papers that solve the sextic scalar field inside
Einstein's equations, plus the spectral-band paper. Each folder is
one paper; its `MANIFEST.md` lists every file with size and SHA-256,
the verification basis for the mapping, and run instructions as
recorded on the design/results faces.

| Folder | Paper | DOI |
|---|---|---|
| `band-paper/` | Spectral Bands of a Scalar Field on a Periodically Rippled Spacetime, and an Observational Bound on the Ripple Scale | [10.5281/zenodo.24569096](https://doi.org/10.5281/zenodo.24569096) |
| `conversion/` | Conversion of a Sextic-Potential Complex Scalar Field into Einstein's Equations: Anchored Solutions, Benchmark Results, and Judged Follow-On Tests | [10.5281/zenodo.24692910](https://doi.org/10.5281/zenodo.24692910) |
| `mass-defect/` | A Signed Mass Defect for Matter Hosting a Density-Coupled Scalar Level in Einstein's Equations: a Fenced, Testable Prediction | [10.5281/zenodo.24798426](https://doi.org/10.5281/zenodo.24798426) |
| `galaxy-bundle/` | A Sextic Scalar Family in Einstein's Equations, Measured Against 147 SPARC Galaxies: a Dilute Branch with its Mass–Radius Constant, a Spherical Cored-Halo Feasibility Window, and the Failure of the Single-Lump Halo | [10.5281/zenodo.24798464](https://doi.org/10.5281/zenodo.24798464) |

Layout notes:

- `conversion/` carries the FL-630/FL-631 conversion code and the
  full record set of the conversion paper, including its judged
  follow-ons. The follow-ons' code lives with the papers that
  published it: FL-675/FL-676 in `mass-defect/`, FL-668-S in
  `galaxy-bundle/dilute-branch/`, FL-679 in
  `galaxy-bundle/whole-halo/`.
- `galaxy-bundle/` separates the three computations:
  `sparc-fits/` (FL-682), `dilute-branch/` (FL-668-S),
  `whole-halo/` (FL-679).
- Code and small text records only. No data files are included: the
  SPARC galaxy catalogues the fits read are third-party data and are
  not redistributed here, and generated profile inputs (`.npz`) are
  outputs of the staged computations, as the manifests describe.
- The author's postal address was withheld from the public copies of
  the band paper's package records; everything else is as recorded.

Companion repositories: `sttaz-qball-binding` (the November 4, 2026
papers) and `sttaz-nov21-notes` (the November 21, 2026 notes).

**Dec 10, 2026 addition:** the conversion paper's spinning solver (Door-2 SolverX3,
verdict VB-R380) is now included under `conversion/spinning-solver/` — see its README.
Code for the eight papers deposited Dec 6, 2026 lives in
[sttaz-dec06-papers](https://github.com/skylerk55/sttaz-dec06-papers), and for the
eight deposited Dec 10, 2026 in
[sttaz-dec10-papers](https://github.com/skylerk55/sttaz-dec10-papers).
