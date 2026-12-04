# MANIFEST — Band paper (staged for GitHub push; NOT pushed)

**Title:** Spectral Bands of a Scalar Field on a Periodically Rippled Spacetime, and an Observational Bound on the Ripple Scale
**DOI:** 10.5281/zenodo.24569096 (v2, Nov 26, 2026; v1: 10.5281/zenodo.24568967; all-versions: 10.5281/zenodo.24568966)
**Staged:** 2026-12-03. Staging only — nothing has been pushed to GitHub.

## Source of the staged files

The complete verified Physica Scripta package on disk:
`~/workspace/your_files/physica-scripta-submission-package-2026-11-26/`
Its `supplementary-code/` directory is the code the package itself ships as the
Data Availability backing for the article (see package `README.md`, staged in
`records/`). All code below is copied from there, unmodified.

## Verification basis

The manuscript (staged `records/manuscript-source.md`, Data Availability /
§6 statement) states the supplementary material contains "the Floquet/Mathieu
computation of §2–§3, the independent lapse-ripple computation of §4, the
perturbation-theory verification scripts of §3.2 and §6, and the convergence
study of §3.1, each with its recorded output" — exactly the four scripts and
four output files staged here. `bands.py`'s own header describes Problems
A/B/C matching §2–§4 (Mathieu/Floquet band solver + lapse-ripple cross-check).

## Code files staged (`code/`)

| File | Bytes | SHA-256 |
|---|---|---|
| bands.py | 10875 | fb56bc26710fb3a26ea4f838b3bb18cc5099c78110a85b8b5b1d5d244e679ab4 |
| fix1_verify.py | 3919 | c856e341653c8d7adc32f48795982da488e69be869d13eddb775514e5d9a8713 |
| fix1_verify_b.py | 1980 | e7129b5059f2bd653bf12aa4e45a4e4ecace97b5c4b5323973d905c09b78f4ee |
| fix2_convergence.py | 3299 | dbbfe7251c749c29061b4a69507c5529cf1b5d98ebb97cd85dca54162a3ecbd5 |

## Records staged (`records/`)

| File | Bytes | SHA-256 |
|---|---|---|
| README.md (package README / portal checklist) | 6887 | 12230c702f07ce5358c04ca3831419f81e76897f1ce834c85bcb7fd16209dd5b |
| manuscript-source.md (manuscript master text — small text source the package README lists as part of the package; staged on that basis) | 40451 | 0133ba19b3b89036bc26f6c39d67fd1682b36dd22ccbe688eece1e4697f1e6d1 |
| bands_output.txt | 4922 | d7e986e33ad0c0a54f4d9524a16c8302aab16f6603b442d3c31901fc87fd0fb3 |
| fix1_verify_output.txt | 1978 | f5194eeddfd049f50afe157c78ca349ffce255a229733d53e59c312b7692557b |
| fix1_verify_b_output.txt | 497 | 5eb5a629c349bb6b4e590426d408849ab93121e91cbcfc7e2b912d73768215b2 |
| fix2_convergence_output.txt | 2617 | 4897fef34b4e512717de54ffad0afd36d348421a1b1fdaf35ae9b67353c1d7d9 |

Not staged (in the source package only): the manuscript PDF and LaTeX
(`krieger-bands-physica-scripta.pdf` / `.tex`), figure PDFs, cover letter,
and `supplementary-code.zip` — all remain at the package path above.

## Run instructions

No separate run instructions are stated on a face. The scripts are plain
Python 3 (numpy/scipy; `bands.py` uses scipy Mathieu characteristic values and
Floquet diagonalisation, units ħ = c = 1 per its header) and each script's
recorded output is staged alongside it in `records/`.

## Secret scan

Every staged file was scanned for KEY / TOKEN / SECRET / PASSWORD / private-key
/ cloud-key patterns on 2026-12-03: **no hits**. Note for the pusher:
`records/README.md` is the submission-package README and contains the author's
own contact block (e-mail, ORCID, postal address) as printed in the package —
review before pushing if that should not go public.
