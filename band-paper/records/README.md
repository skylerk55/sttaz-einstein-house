# Physica Scripta submission package — README / portal checklist

**Manuscript:** "Spectral Bands of a Scalar Field on a Periodically Rippled Spacetime, and an Observational Bound on the Ripple Scale"
**Author:** Skyler Krieger, Independent researcher, El Reno, Oklahoma, USA — skylerk55@gmail.com — ORCID 0009-0008-5886-9872 — Postal address withheld from the public code copy. Original line: [postal address withheld from the public code copy]
**Journal:** Physica Scripta (IOP Publishing). **Article type: Research Paper.**
**Status: NOT SUBMITTED.** This package is built and verified; the portal submission is a separate step.

## Package contents

| File | What it is |
|---|---|
| `krieger-bands-physica-scripta.pdf` | The submission manuscript: single PDF, 18 pages, 12 pt, figures and tables embedded (the only file IOP requires for a new submission) |
| `krieger-bands-physica-scripta.tex` | Its LaTeX source (standard `article` class — see format note below) |
| `manuscript-source.md` | The same manuscript in Markdown (the venue-neutral master text, revised; identical content and reference numbering) |
| `fig1-band-diagram.pdf`, `fig2-gap-vs-eps.pdf` | The two figures, also embedded in the manuscript PDF |
| `cover-letter.pdf` / `cover-letter.tex` | Cover letter to the Physica Scripta editorial office (contribution, preprint disclosure, AI disclosure, subscription route) |
| `supplementary-code.zip` | Analysis code + full numerical outputs backing the Data Availability statement (contents also unpacked in `supplementary-code/`) |
| `README.md` | This file |

## Format note (verified on IOP's own author pages, 2026-11-26)

- For a **new** submission IOP requires only a **single PDF** with figures/tables embedded, reasonable font (≥ 12 pt); line numbers are added automatically at submission.
- The LaTeX `iopart` class is **optional** ("it is not essential to use this class file"); any common TeX variant is accepted as source. `iopart` is not installed on this machine, so the source uses the standard `article` class at 12 pt. If the editorial office later requests `iopart`, the conversion is mechanical.
- Abstract: 290 words (IOP guidance: "not normally more than 300 words"). Keywords (6): Klein–Gordon equation; curved spacetime; band structure; periodic spacetime; Lorentz invariance violation; gamma-ray bursts.
- Peer review: **single-anonymous** is recommended here — the work is already public under the author's name as a Zenodo preprint, so double-anonymous would be fragile. The submitted PDF carries the author's name and affiliation, as single-anonymous requires.
- Acknowledgements appear before References and carry the funding/conflict declaration and the AI disclosure, per IOP policy. A Data Availability statement is included in the article.

## What the portal will ask for (submission-step checklist)

1. **IOP / ScholarOne account — ACTION NEEDED FROM SKYLER.** No IOP/ScholarOne account exists on record. Account creation is a portal-step action for the author (name, e-mail skylerk55@gmail.com, ORCID 0009-0008-5886-9872). It was **not** created during package preparation.
2. Article type: **Research Paper**. Review model: **single-anonymous**.
3. Upload `krieger-bands-physica-scripta.pdf` as the manuscript file. Upload `supplementary-code.zip` in the supplementary-material slot if offered (the Data Availability statement points to it).
4. Title, abstract and keywords: copy from the manuscript (abstract = 290 words, within the 300-word guidance).
5. Preprint field: Zenodo, all-versions DOI **10.5281/zenodo.24568966**.
6. Publication route: **subscription (traditional)** — do **not** select open access; no APC.
7. Declarations: no funding; no competing interests; AI assistance as disclosed in the manuscript and cover letter.
8. Suggested referees (only if the portal requests them) — see list below. IOP pairs an author-suggested reviewer with a journal-chosen second reviewer, so suggestions are advisory.

## Zenodo preprint — licence check (done in this task)

- IOP permits preprints provided (i) no copyright ownership has been transferred and (ii) no exclusive licence has been granted.
- The existing Zenodo record for this paper is **CC BY 4.0** (the licence set when the record was created on 2026-11-26). CC BY 4.0 is by construction a **non-exclusive** licence with **copyright retained by the author**, so both IOP conditions are satisfied. Nothing about the record needs to change before submission.
- Caveat: a direct re-read of the Zenodo page during this check was blocked by the site (HTTP 403 to the fetching tool); the licence finding rests on the record as created plus the construction of CC BY 4.0. It can be eyeballed in 30 seconds at the portal step.
- **After acceptance:** update the Zenodo record to link the Version of Record DOI (standard practice; submission-step note, not done here).

## Optional strengthening step (portal phase, author's call)

The Data Availability statement points to the supplementary code zip, which satisfies IOP's research-data policy ("available on request" alone would not). Optionally, the same code can also be deposited as its own Zenodo record before submitting, and its DOI added to the statement — a reproducibility plus, not a requirement.

## Suggested referees (for the portal step — real researchers from the cited literature; no connection to the author)

Contact e-mails are deliberately **not** recorded here (do not invent them); take them from the referees' published papers or institutional pages at the portal step.

| Referee | Affiliation | Fit |
|---|---|---|
| Vlasios Vasileiou | Laboratoire Univers et Particules de Montpellier, Université de Montpellier, France | Fermi-LAT Lorentz-invariance analysis; first author of the work supplying the quadratic bound used in §6–§7 |
| Stefano Liberati | SISSA, Trieste, Italy | Lorentz-invariance phenomenology (author of the standard 2013 review) |
| Faizuddin Ahmed | University of Science & Technology Meghalaya, India | Klein–Gordon fields on curved backgrounds; publishes in this journal's stream |
| Abraham Lima | Instituto de Física, Universidad Nacional Autónoma de México | Band structure in an electromagnetic spacetime crystal (Phys. Scr. 99 (2024) 095253) — the closest in-journal analogue |
| Quentin G. Bailey | Embry-Riddle Aeronautical University, Prescott, AZ, USA | Standard-Model Extension, gravitational sector |
| Alberto Martín-Ruiz | Instituto de Ciencias Nucleares, Universidad Nacional Autónoma de México | Lorentz-violating field propagation (Phys. Scr. 98 (2023) 085527) |

## Journal expectations (from IOP's published metrics, for planning)

Desk rejection 57%; overall acceptance 27%; median first decision 5 days (desk) / 39 days (after review); median submission→acceptance 89 days. The desk stage is the main filter — the cover letter is written as the desk pitch.
