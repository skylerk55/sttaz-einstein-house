
---

**CONTINUATION ADDENDUM (Nov 30, 2026, evening):** Skyler green-lit the G_B continuation at the Nov 30 desk walk. Entry point re-verified (saved state intact; maxPDE 0.0753 reproduced from the saved state alone), continuation launched from the saved state under the heavy lock — and FAILED at iteration 28: the Newton iteration rebounded (0.0753 → 0.0975) and the damped retry diverged the same way; the stop rule fired; no verdicts; the saved state is untouched. Diagnosis and named next steps (parameter continuation / KK-standard reformulation / trust-region Newton — none launched): `fl-spin-build/ADDENDUM-gb-continuation-2026-11-30.md`. Gate 2 state unchanged.
