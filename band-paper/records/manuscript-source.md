# Spectral Bands of a Scalar Field on a Periodically Rippled Spacetime, and an Observational Bound on the Ripple Scale

**Skyler Krieger**
Independent researcher, El Reno, Oklahoma, USA
E-mail: skylerk55@gmail.com
ORCID: 0009-0008-5886-9872
Postal address: [postal address withheld from the public code copy]

---

## Abstract

Does a coherent, periodic microstructure of spacetime — a fine texture a coarse description would average away — leave a spectral signature in fields propagating on it? We compute the spectrum of a relativistic scalar field on a static, periodically rippled spacetime in three settings: a conformal ripple in 1+1 dimensions, a conformal ripple with minimal coupling in 3+1 dimensions, and a lapse ripple in 1+1 dimensions as an independent cross-check. In every setting the ripple opens forbidden bands. In 1+1 the mode equation is Mathieu's equation, the first gap in ω² is m²ε (ε the ripple amplitude), and computed gaps agree with Mathieu's characteristic values to 5.7×10⁻¹² relative, with the flat limit recovered exactly. In 3+1 the geometry contributes a second term to the effective potential: the first gap is ε|m² − K²/2| (K the ripple wavenumber), a massless field acquires gaps, and at K² = 2m² the two contributions cancel at leading order, leaving an analytically derived residue (m²/2)ε³. The low-energy footprint is likewise derived rather than fitted: the limiting speed is renormalised as A = 1 − ε²/2 and the leading dispersion is quadratic, with effective scale E_QG,2 = K/(√3 ε). A periodic ripple is not a power-law modified dispersion relation; how its bound does and does not map onto the standard E_QG framework is stated explicitly. Combined with the Fermi-LAT bound E_QG,2 > 1.3×10¹¹ GeV, the fractional width of any band of this family sitting at an accessible energy E_c obeys Δω/ω ≲ E_c/(1.1×10¹¹ GeV) — about 10⁻¹¹ at 1 GeV. A ripple strong enough for its bands to matter at accessible energies is therefore excluded; the surviving parameter region is one no experiment probes. The ripple scale is not derived; the bound is the result.

**Keywords:** Klein–Gordon equation; curved spacetime; band structure; periodic spacetime; Lorentz invariance violation; gamma-ray bursts

---

## 1. Introduction

Whether spacetime is smooth at the smallest scales, or carries structure that a coarse description averages away, is a question observation can in principle reach. Quantum-gravity phenomenology has built a substantial literature on how small-scale structure would imprint itself on propagating fields and particles [1, 2, 3, 4, 5, 6], and its sharpest tools are dispersion tests — energy-dependent arrival times from gamma-ray bursts and other transients, first proposed as a quantum-gravity signature in [7] and systematised in the Standard-Model Extension [8, 9, 10]. Those tests ask what structure does to a field's dispersion at energies far below the structure's own scale. This paper asks the complementary, spectral question: what does the field's spectrum look like at the structure's own scale — and what does the answer, carried back down, permit the structure's scale to be?

A smooth spacetime metric can, in principle, be an average. The one place general relativity proves this literally is Isaacson's high-frequency averaging: gravitational waves whose wavelength is much shorter than the background curvature scale average into a smooth background geometry plus an effective stress-energy carried by the waves themselves [11, 12]. The question taken up here is the simplest spectral version of the same idea. Suppose a spacetime carries, in addition to its smooth part, a static periodic ripple of small amplitude ε and wavenumber K — a "texture" that a coarse description would smooth over. What does a field propagating on that spacetime actually see?

The answer, for a scalar field, is band structure. A periodic background folds the field's spectrum into allowed and forbidden bands exactly as a periodic potential does in solid-state physics [13]. The mathematics of spectra in periodic media is classical [14, 15], and its photonic analogue is well developed: photonic crystals forbid ranges of frequency outright [16, 17, 18], and periodic modulation in time as well as space has become an active field in its own right [19]. For spacetime itself, the closest analogue of the present computation is the band structure of relativistic particles in an electromagnetic spacetime crystal — a field lattice periodic in space and time [20] — and periodic curved backgrounds have been studied as sources of induced gauge structure [21]. Scalar fields on structured curved backgrounds are a standard testbed in this journal's stream [22, 23, 24], as are Lorentz-violating deformations of field propagation [25, 26, 27]; the field-theoretic setting throughout is quantum field theory in curved spacetime [28, 29, 30, 31].

**Status of the background.** The rippled metric used here is a minimal effective parametrisation, not a solution of Einstein's equations, and it is not claimed to be one. It is a test-field background: the scalar field propagates on the ripple, and the ripple's own gravitational dynamics — including whether such a geometry, averaged, solves Einstein's equations with the texture appearing as effective stress-energy, the question Isaacson's construction answers for gravitational waves — is a separate problem, stated as such in §8. The computation should be read the way this journal's test-field literature reads its backgrounds (a Klein–Gordon field on a Bonnor–Melvin universe [22, 23], a scalar in a rainbow metric [24]): as the spectral theory of a specified periodic geometry, whose consequences — bands, a low-energy footprint, an observational bound — follow from the geometry as posed. The ripple is also deliberately the coherent, periodic member of the microstructure family: stochastic "spacetime foam" models, in which the structure is random rather than periodic, lead to different observational signatures [1] and are developed systematically in the stochastic-gravity programme [32]; §7.1 states precisely where the two pictures' bounds do and do not coincide.

Three questions are addressed. First, do the bands open, and how wide are they? Second, what is the texture's footprint at energies far below the band energies — the regime experiments actually reach? Third, what do existing experimental bounds then permit the texture's scale to be? The paper has two falsifiable outputs. (i) An exact spectral statement: for a conformal ripple in 3+1 dimensions the first gap is Δ(ω²) = ε|m² − K²/2| at leading order, with a cancellation point at K² = 2m² where the gap's residue is (m²/2)ε³ + O(ε⁵) — a sharp, checkable prediction for any realisation of this ripple family, analytic or numerical. (ii) An observational bound: combined with the published quadratic-dispersion bound, the fractional width of any band of this family sitting at an accessible energy E_c obeys Δω/ω ≲ E_c/(1.1×10¹¹ GeV) (§7). Either output can be killed by a computation or an observation that contradicts it; that is what they are for.

The computations are validated at each step rather than asserted: the 1+1 spectrum is checked against the known Mathieu characteristic values (agreement to ≤ 5.7×10⁻¹² relative), the flat limit ε → 0 is recovered exactly, the 3+1 numerics carry a convergence study (§3.1), the two low-energy coefficients of §6 are derived by perturbation theory and only then compared with the fits, and the lapse-ripple problem of §4 is an independent cross-check, with different numerics on a different metric ansatz.

The treatment is deliberately narrow, and its limits are stated rather than implied. The ripple is static; a travelling ripple is a Floquet problem in time and is not treated. A single Fourier harmonic is used. The field is a scalar; the gravitational sector's own modes are not computed. The texture is a posit: no principle is offered that fixes ε or K, and §7 shows that the computation itself restricts where they would have to lie. Nothing in what follows is a claim that spacetime has such a texture, and nothing in it bears on the origin of quantum behaviour — the quantum formalism is used, not derived. What is claimed is a computation and a bound: for this ripple family, the spectrum is what §2–§5 compute it to be, and the observational bound of §7 follows from those formulae and the published dispersion bounds.

Three ripple settings are computed, because the answer changes between them in one important way. Problem A (§2) is a conformal ripple in 1+1 dimensions, where the mode equation is Mathieu's equation and the known characteristic values provide an independent check on the numerics. Problem B (§3) is a conformal ripple in 3+1 dimensions with minimal coupling, where the geometry acts on the field directly and even a massless field feels the texture. Problem C (§4) is a lapse ripple in 1+1 dimensions, computed with independent numerics, which shows the band phenomenon is not an artefact of the conformal choice.

Units ℏ = c = 1 are used throughout.

## 2. Problem A: conformal ripple in 1+1 dimensions

Take the metric

ds² = Ω²(x)(−dt² + dx²),   Ω²(x) = 1 + ε cos(Kx),

and a scalar field of mass m satisfying (□ − m²)φ = 0. In two dimensions the d'Alembertian is conformally covariant, □φ = Ω⁻²(−∂_t² + ∂_x²)φ, so with φ = e^(−iωt)ψ(x) the mode equation is

ψ″ + [ ω² − m²(1 + ε cos Kx) ] ψ = 0.        (1)

With z = Kx/2 this is Mathieu's equation [33], ψ_zz + [a − 2q cos 2z]ψ = 0, with

a = 4(ω² − m²)/K²,   q = 2m²ε/K².        (2)

Two features are visible before any numerics. The ripple enters only through the mass term; and for a massless field q = 0 identically — in 1+1 dimensions a conformal ripple is exactly invisible to a massless scalar.

The band edges were computed by Floquet analysis [34] of (1) and independently from the Mathieu characteristic values a_n(q), b_n(q) [35] as implemented in standard special-function libraries; see also [36, 37]. The acceptance criteria were fixed before the computation: a gap counts as open only if its width exceeds numerical error at ε = 0.1; the flat limit ε → 0 must return the free spectrum to better than 10⁻⁸ relative; Floquet and Mathieu gap values must agree to better than 10⁻⁶ relative. All three criteria pass, the last two with wide margins: the flat limit is exact (maximum relative deviation 0.0, the Floquet matrix being exactly diagonal at ε = 0), and the two gap determinations agree to ≤ 5.7×10⁻¹² relative at every ε tested.

**Bands open.** Table 1 gives the first gap (at the Brillouin-zone boundary, Bloch momentum k = K/2) and the second gap (zone centre) in ω², for m = 1, K = 2. Figure 1 shows the corresponding band diagram at ε = 0.1.

**Table 1.** Gap widths in ω², Problem A (m = 1, K = 2).

| ε | gap 1 (computed) | m²ε | gap 2 (computed) | m⁴ε²/2K² |
|---|---|---|---|---|
| 0.01 | 0.010000 | 0.010000 | 0.000012 | 0.000013 |
| 0.03 | 0.030000 | 0.030000 | 0.000112 | 0.000112 |
| 0.10 | 0.099996 | 0.100000 | 0.001250 | 0.001250 |
| 0.20 | 0.199969 | 0.200000 | 0.004994 | 0.005000 |
| 0.40 | 0.399750 | 0.400000 | 0.019912 | 0.020000 |
| 0.70 | 0.698663 | 0.700000 | 0.060439 | 0.061250 |

![Figure 1](band-paper-fig1-band-diagram.png)

**Figure 1.** Band diagram of Problem A (m = 1, K = 2, ε = 0.1): the lowest bands ω(k) across the Brillouin zone, 0 ≤ k/K ≤ 1/2. The shaded interval is the first forbidden band, Δ(ω²) = 0.100, at the zone boundary.

Log–log fits give the scalings gap 1 ~ ε^1.000 and gap 2 ~ ε^1.998 — the standard Mathieu pattern, in which the n-th gap opens at order εⁿ — the generic behaviour of periodic spectral problems [38, 39]. The first gap's width in ω² is m²ε: set by the field's mass and the ripple's amplitude, notably **not** by the ripple's wavelength. The wavelength sets where the gap sits (§3.3); mass and amplitude set how wide it is.

## 3. Problem B: conformal ripple in 3+1 dimensions

### 3.1 The geometric term

Take ds² = Ω²(x)(−dt² + dx² + dy² + dz²) with the same Ω²(x), minimal coupling, and a mode with zero transverse momentum. Removing the first-derivative term with ψ = u/Ω gives

u″ + [ ω² − V(x) ] u = 0,   V(x) = Ω²(x)m² + Ω″(x)/Ω(x).        (3)

The second term in V is new: the geometry acts on the field directly, Ω″/Ω ≈ −(εK²/2)cos(Kx) to leading order. Its consequence is the headline difference from Problem A: **in 3+1 dimensions a massless field does feel the texture.** The first gap is

Δ(ω²) = ε | m² − K²/2 |        (4)

at leading order. For m = 0, K = 2 the computed gaps are 0.0200, 0.0600, 0.2006, 0.4048, 0.8405, 1.6500 at ε = 0.01, 0.03, 0.10, 0.20, 0.40, 0.70 — linear in ε as (4) requires (εK²/2 = 2ε), with superlinear corrections at large ε. For m = 1, K = 2 the computed first gap is Δ(ω²) ≈ ε at leading order (0.1008 at ε = 0.1), matching |1 − 2|ε from (4).

**Numerical convergence.** The Problem B values in this paper come from the Floquet diagonalisation of (3) in a Bloch–Fourier basis truncated at NH = 30 harmonics on each side (61 × 61 matrices), with the Fourier coefficients of V obtained from an 8192-point FFT of the analytic potential on one period. Table 2 reports the refinement study. Convergence is spectral, as expected for an analytic potential: at the worst case tested (m = 0, ε = 0.7) the relative deviation from the NH = 60 value falls from 1.3×10⁻⁶ at NH = 6 to 6×10⁻¹⁰ at NH = 10 and reaches the ~10⁻¹³ floating-point floor by NH = 14; at the production truncation NH = 30, all five headline gaps agree with NH = 60 to ≤ 10⁻⁹ relative (the worst case, 7.4×10⁻¹⁰, is the cancellation gap at ε = 0.1, whose absolute width is only 5×10⁻⁴), and the dispersion coefficients of §6 are equally stable (A at ε = 0.1 changes by less than 10⁻⁹ relative between NH = 6 and NH = 60). The gaps are also unchanged, to the digits shown, under FFT samplings of 1024–32768 points and k-grids of 11–161 points for locating the band edges.

**Table 2.** Problem B first gap Δ(ω²) under Floquet-basis refinement (NH = harmonics kept on each side).

| case | NH = 6 | NH = 10 | NH = 30 | NH = 60 |
|---|---|---|---|---|
| m = 0, K = 2, ε = 0.10 | 0.200596 | 0.200596 | 0.200596 | 0.200596 |
| m = 0, K = 2, ε = 0.70 | 1.649959 | 1.649956 | 1.649956 | 1.649956 |
| m = 1, K = 2, ε = 0.10 | 0.100812 | 0.100812 | 0.100812 | 0.100812 |
| cancellation, K² = 2m², ε = 0.10 | 0.000503 | 0.000503 | 0.000503 | 0.000503 |
| cancellation, K² = 2m², ε = 0.30 | 0.014137 | 0.014137 | 0.014137 | 0.014137 |

### 3.2 A cancellation point, and conformal blindness

Equation (4) vanishes at K² = 2m²: the mass term and the geometric term cancel at leading order. The cancellation is real in the numerics — at ε = 0.1 the computed gap is 0.0005 instead of 0.1008, a suppression by a factor of about 200 — and the residue can be derived, not only read off the computed points. At K² = 2m², writing f = 1 + ε cos Kx, the two terms of (3) combine into the single expression V = m²[1 + ε² cos²Kx/f − (ε²/2) sin²Kx/f²], whose Fourier expansion is

V/m² = 1 + ε²[ 1/4 + (3/4) cos 2Kx ] + ε³[ −(cos Kx + cos 3Kx)/2 ] + O(ε⁴).

There is **no first harmonic through order ε²**: the would-be leading term is absent identically, not merely small. Since the first gap at the zone boundary is twice the first Fourier coefficient of V, the leading term of the gap is the ε³ coefficient, and the next contribution enters only at O(ε⁵) (an effective first harmonic at lower order would have to be built from the ε² harmonics, which are even, coupled to the vanishing first-order term). Hence

Δ(ω²) = (m²/2) ε³ + O(ε⁵)        at K² = 2m².

The derivation reproduces the numerics: at ε = 0.1 it gives 0.0005 against the computed 0.000503, and at ε = 0.3 it gives 0.0135 against 0.0141, the difference being the O(ε⁵) term. A texture tuned to that relation would be nearly band-free for that field. Figure 2 collects the computed first-gap widths for Problems A and B, including the cancellation curve.

![Figure 2](band-paper-fig2-gap-vs-eps.png)

**Figure 2.** First gap Δ(ω²) versus ripple amplitude ε. Circles: Problem A (m = 1, K = 2). Squares: Problem B (m = 0, K = 2). Triangles: Problem B at the cancellation point (m = 1, K² = 2m²), where the leading-order gap vanishes and the computed gap is suppressed by about two orders of magnitude. Dashed line: the leading-order law ε|m² − K²/2| for m = 1, K = 2.

One blindness must be carried alongside these results. Maxwell's action in four dimensions is conformally invariant, so a *purely conformal* ripple is exactly invisible to light, and a conformally coupled scalar (ξ = 1/6) decouples the same way. The bands of this section exist for sectors that couple non-conformally — a minimally coupled scalar is one. A texture with non-conformal parts (a lapse ripple, §4) is not protected by this blindness. This caveat returns in §7, where the experimental bounds are applied only to sectors that feel the ripple at order ε.

### 3.3 Where the gaps sit

The first gap is centred at

ω_c = √(m² + K²/4),        (5)

so the ripple's wavelength, through K, sets the energy at which a field first meets the bands. Table 3 converts (5) for representative texture wavelengths.

**Table 3.** First-gap centre energy (massless field unless noted).

| texture wavelength λ | K (GeV) | first gap centre (GeV) |
|---|---|---|
| Planck length, 1.6×10⁻³⁵ m | 7.7×10¹⁹ | 3.8×10¹⁹ |
| 10⁻²⁷ m | 1.2×10¹² | 6.2×10¹¹ |
| 10⁻¹⁸ m | 1.2×10³ | 6.2×10² |
| 1 fm (10⁻¹⁵ m) | 1.24 | 0.62 |
| 1 pm (10⁻¹² m) | 1.2×10⁻³ | 8.0×10⁻⁴ (electron-mass field) |

## 4. Problem C: lapse ripple cross-check

As a control on the conformal choice, the metric ds² = −(1 + ε cos Kx)dt² + dx² was computed as an independent generalised eigenproblem, for m = 1, K = 2. The first gap is Δ(ω²) = 0.0999 at ε = 0.1 and 0.2977 at ε = 0.3 — the same size as the conformal case (0.1000 and ≈ 0.30 by Table 1's scaling). The band phenomenon is not an artefact of the conformal ripple.

## 5. What the band-edge states are

A mode whose energy falls inside a gap cannot propagate through the texture: its solution is evanescent and it reflects. Propagation exists only inside the bands. At each zone boundary the two band-edge states are standing waves — one piles its amplitude on the ripple's crests, the other in its valleys — and the gap Δ(ω²) is exactly the energy split between the crest-sitting and valley-sitting states [40, 41].

The limit of this picture is stated as plainly as the picture. Band states are Bloch states, delocalised over the whole texture. Nothing computed here confines a travelling particle to a valley or a crest; the crest/valley split is a property of the two standing waves at a band edge, not a localisation mechanism. (A single defect in an otherwise perfect texture would bind localised states inside a gap — a standard fact of Bloch theory, not computed here.)

## 6. The low-energy footprint

Experiments do not reach the band energies of Table 3 except at the longest wavelengths, so the texture's observable content at accessible energies is its effect on the lowest band's dispersion. Expanding the lowest band of Problem B (m = 0, K = 2) at small momentum,

ω² = A k² + B k⁴/K² + …,        (6)

the two coefficients can be derived. The Fourier coefficients of the potential V = Ω″/Ω (Ω² = 1 + ε cos Kx) are V_0 = ε²K²/8 + O(ε⁴), V_{±1} = −εK²/4 + O(ε³), V_{±2} = 3ε²K²/16 + O(ε⁴). Second-order perturbation theory in V about the free Bloch states — E(k) = k² + V_0 + Σ_{n≠0} |V_n|²/(k² − (k+nK)²) + … — then gives, on expanding the denominators at small k,

A = 1 − (4/K⁴) Σ_{n≠0} |V_n|²/n⁴ + … = **1 − ε²/2** + O(ε⁴),
B = −(16/K⁴) Σ_{n≠0} |V_n|²/n⁶ + … = **−2ε²** + O(ε⁴).

Only the n = ±1 harmonics contribute at this order. The absence of odd powers of ε is exact, not a fit artefact: ε → −ε is a translation of the ripple by half a period, under which the spectrum is invariant, so A and B are even functions of ε. The fits confirm the derivation: a fit over k/K ∈ [0.004, 0.05] gives, at ε = 0.05, 0.10, 0.30, 0.60,

- A − 1 = −1.25×10⁻³, −5.01×10⁻³, −4.61×10⁻², −2.00×10⁻¹ — the derived A = 1 − ε²/2 to the digits fitted: the texture renormalises the limiting speed of a field that feels it, at order ε², independently of energy. If that shift were identical in every sector it would be a redefinition of c and invisible; if it differed between sectors at order unity of itself, the gravitational-wave/electromagnetic comparison from GW170817 [42] (|δc/c| ≲ 10⁻¹⁵) would force ε ≲ 5×10⁻⁸. Which of these holds is **not** settled by the present computation — photons are conformally blind (§3.2) and the graviton sector was not computed — and the statement is therefore left as a conditional.
- **B = −2ε²** at leading order: subluminal *quadratic* dispersion, with effective quantum-gravity scale

E_QG,2 = K √(2A/(3|B|)) = K/(√3 ε) · (1 + O(ε²)) ≈ 0.58 K/ε,        (7)

the constant 0.58 being 1/√3, the ε → 0 limit of the derived coefficients. The ratios E_QG,2/K fitted at finite ε are 11.5, 5.7, 1.9, 0.9 at ε = 0.05, 0.10, 0.30, 0.60, against the leading-order values 1/(√3 ε) = 11.5, 5.8, 1.9, 1.0: the finite-ε ratios sit at or slightly below the leading-order line, by amounts consistent with the O(ε²) corrections (and a ~1% bias of the two-term fit, which a three-term fit removes).

A texture of this form produces **no linear dispersion at all**; its leading dispersive footprint is quadratic. That distinction decides which experimental bound applies. Fermi-LAT observations exclude linear, Planck-scale dispersion (E_QG,1 > 7.6 E_Pl) but bound the quadratic scale only at E_QG,2 > 1.3×10¹¹ GeV — some eight orders of magnitude below the Planck energy [43, 44]. The ripple family therefore lives in the one corner of the dispersion squeeze that remains open. §7 prices what that corner costs.

## 7. The observational bound

Demand two things at once: (a) the first band gap sits at an accessible energy E_c, so by (5) K ≈ 2E_c; (b) the Fermi quadratic bound holds, K/(√3 ε) ≈ 0.58 K/ε > 1.3×10¹¹ GeV — the leading-order coefficient of (7), which is the applicable one here, since the bound's own conclusion forces ε ≪ 1. Then ε < 8.9×10⁻¹² × E_c[GeV], and since a gap's fractional width at its centre is Δω/ω ≈ ε (Problem B),

**Δω/ω ≲ E_c / (1.1×10¹¹ GeV).**        (8)

At E_c = 1 GeV the widest permitted gap is ~10⁻¹¹ of the energy; at collider energies (100 GeV), ~10⁻⁹; at the electron scale, ~5×10⁻¹⁵. A gap that narrow does not steer, confine, or register in any spectrum. Conversely, wherever ε is large enough for the bands to matter (ε ≳ 10⁻², say), the bound forces K ≳ 2×10⁹ GeV and the gap centre sits above ~10⁹ GeV; at the natural end of that direction, a Planck-length texture with ε ~ 1 is consistent with every bound, with its bands at 3.8×10¹⁹ GeV — energies no particle reaches. The self-consistent region (K from ~10¹⁰ GeV to the Planck scale, ε up to order unity) violates nothing measured, because everything it does happens where nothing probes.

The caveat of §3.2 applies to this arithmetic: it governs sectors that feel the ripple at order ε. A purely conformal texture is invisible to light itself, so the Fermi bound reaches it only through its non-conformal parts or through other sectors.

The bound used above is the conservative end of a mature observational literature. Time-of-flight analyses of gamma-ray bursts have progressed from the first regression-based limits, which already allowed for intrinsic time lags at the source [45], and the single-burst Planck-scale linear limit from GRB 090510 [44], through the multi-burst likelihood analysis of [43] that supplies the quadratic bound used here, to dedicated searches for stochastic spectral irregularities — "spacetime fuzziness" — in the highest-energy photons [46] and likelihood analyses that model source-intrinsic spectral evolution explicitly [47]; the Fermi-LAT analysis of GRB 130427A remains a reference point for combined spectral-lag constraints [48]. The 2022 burst GRB 221009A, the brightest ever recorded, sharpened both sides of the question: its TeV transparency has been argued to favour a subluminal linear modification at E_QG ≲ 49 E_Pl [49], while time-of-flight limits extracted from the public LHAASO data on the same burst give the strongest bounds yet by that method, 5.9 E_Pl (linear, subluminal) and 5.8×10⁻⁸ E_Pl (quadratic) [50]. None of these results is used here beyond the single quadratic bound of [43]; they are recorded because they define the framework into which the ripple bound must be translated, which is the business of §7.1.

### 7.1 Relation to the standard dispersion framework

The standard framework parametrises Lorentz violation either as a power-series modification of the dispersion relation, ω² = k² + m² ± kⁿ⁺²/E_QG,nⁿ (n = 1, 2), or, in effective field theory, as the coefficient set of the Standard-Model Extension [8, 9, 10, 51]. A periodic ripple is not a member of that family, and the translation must be made with care. What the ripple produces (§6) is a band spectrum: at low energy the lowest band is analytic in k, with ω² = A k² + B k⁴/K² + …, where A ≠ 1 is an energy-independent renormalisation of the limiting speed and the k⁴ term — formally of the n = 2 form, with E_QG,2 = K/(√3 ε) — is the first dispersive correction. Three differences from the standard picture matter. First, the ripple's dispersion is exactly periodic in k and non-polynomial globally: the E_QG,2 description is a low-energy expansion, valid for k ≪ K, and fails by construction at the band energies, where the actual signature — forbidden bands — lives. Second, the A ≠ 1 term has no single-sector time-of-flight analogue: if it were universal across sectors it would be absorbed into the definition of c and be unobservable; if it differs between sectors it is constrained by inter-sector comparisons — limiting-speed comparisons of the GW170817 type [42] and threshold tests [52] — and for the present family the question is conditional, since photons are conformally blind (§3.2) and the graviton sector is not computed here. Third, the ripple is coherent and systematic: every wavelength sees the same periodic structure, so its signatures are those of a fixed background, not the random-walk broadening assumed in stochastic-foam analyses [46, 7]; bounds derived under stochastic assumptions therefore do not transfer automatically, and the time-of-flight bound used in §7 is applied only through the ripple's own derived low-energy dispersion, which is the conservative route. Subject to those three qualifications, the mapping is exact at the order used: at low energy this ripple family is indistinguishable from an n = 2, subluminal, E_QG,2 = K/(√3 ε) modification, and it inherits that framework's bounds — and no others.

Gravitational-wave propagation supplies an independent dispersion probe of the same formal type: the GW170817 speed comparison [42], modified-dispersion tests on the LIGO–Virgo catalogues [53, 54], Standard-Model-Extension analyses of gravitational-wave propagation [55], and the most recent catalogue-wide test [56] all find propagation consistent with general relativity. These bounds are not applied to the ripple here, for the reason already stated: the gravitational sector of this family has not been computed, and importing a graviton bound onto a scalar computation would overstate the result. They are noted because a completed version of this programme — the ripple's own tensor modes — would meet them first.

The conclusion is a bound, and it is the paper's second result. The scale of a texture of this family is not derived here and is not derivable from this computation; what the computation supplies is the bound itself. Any future texture model of this family must either place its texture at K ≳ 10¹⁰ GeV — surrendering all accessible consequences — or exhibit a coupling whose low-energy footprint is weaker than the quadratic footprint computed in §6, which this ripple family does not produce.

## 8. Limitations

1. **Static ripple.** A travelling ripple is a Floquet problem in time rather than in space; only the static member of the family is computed. Static periodic backgrounds are also the case treated by the existing analogues of this computation in the literature [57, 21].
2. **One harmonic.** A general periodic texture is a Fourier sum; higher harmonics open higher gaps at their own orders and do not change the first gap's leading behaviour, but they are not computed here.
3. **Scalar field only; fixed background.** The field does not back-react, and the texture's own gravitational dynamics — including whether a rippled geometry averages to a solution of Einstein's equations with the texture appearing as effective stress-energy, the question Isaacson's construction answers for gravitational waves — is not addressed. That averaging computation is the natural next step and is a separate problem.
4. **The posit is not derived.** ε and K are free parameters. §7 bounds them; nothing here predicts them, and the paper's claims are conditional on the posit throughout.
5. **No claim about quantum behaviour.** The computation modifies a spectrum inside the standard quantum formalism. It derives no quantisation, no interference statistics, and no measurement rule, and it should not be read as doing so.

## Methods and AI assistance

The computations reported here were carried out with an AI system as a research tool, under the author's direction. The author supplied the hypothesis — that a spacetime carrying a fine periodic texture would imprint band structure on a field propagating in it — and the questions to be answered. The AI system (Claude, Anthropic) translated that hypothesis into the formalism of quantum field theory on curved spacetime used in §2–§4, carried out the derivations, and wrote and ran the numerical code: Floquet analysis of the mode equations, cross-checked against the Mathieu characteristic values (§2); the Schrödinger-form computation of §3; an independent generalised-eigenproblem computation for the lapse ripple (§4); the perturbation-theory derivations of §3.2 and §6, checked against the dispersion fits; and the convergence study of §3.1. The AI system also assisted with the literature review. Every result was cross-checked by an independent method, as described in the text (in §2 the two gap determinations agree to ≤ 5.7×10⁻¹² relative), and the author reviewed and validated the derivations, the code output, and every number reported here.

## Acknowledgements

The author received no funding for this work and declares no competing interests.

During the preparation of this work, the author used Claude (Anthropic), operated through the author's research assistant system, to translate the author's hypothesis into the formalism of quantum field theory on curved spacetime; to carry out the derivation and the numerical computation reported here (including writing and running the analysis code, whose results were cross-checked by independent methods); to assist with the literature review; and to draft the manuscript text, figures and LaTeX source. The hypothesis, the research question and the direction of the work are the author's own. The author reviewed, validated and critically assessed all AI-produced material, edited the manuscript, and takes full responsibility for its content.

## Data availability

The analysis code and the full numerical outputs underlying this article are provided as supplementary material accompanying the article: the Floquet/Mathieu computation of §2–§3, the independent lapse-ripple computation of §4, the perturbation-theory verification scripts of §3.2 and §6, and the convergence study of §3.1, each with its recorded output. A preprint of this article is available at DOI: 10.5281/zenodo.24568966.

## References

[1] G. Amelino-Camelia, Living Rev. Relativ. **16** (2013) 5. DOI: https://doi.org/10.12942/lrr-2013-5

[2] A. Addazi *et al.*, Prog. Part. Nucl. Phys. **125** (2022) 103948. DOI: https://doi.org/10.1016/j.ppnp.2022.103948

[3] S. Liberati, Class. Quantum Grav. **30** (2013) 133001. DOI: https://doi.org/10.1088/0264-9381/30/13/133001

[4] D. Mattingly, Living Rev. Relativ. **8** (2005) 5. DOI: https://doi.org/10.12942/lrr-2005-5

[5] J. D. Tasson, Rep. Prog. Phys. **77** (2014) 062901. DOI: https://doi.org/10.1088/0034-4885/77/6/062901

[6] S. Hossenfelder, Living Rev. Relativ. **16** (2013) 2. DOI: https://doi.org/10.12942/lrr-2013-2

[7] G. Amelino-Camelia, J. Ellis, N. E. Mavromatos, D. V. Nanopoulos, and S. Sarkar, Nature **393** (1998) 763. DOI: https://doi.org/10.1038/31647

[8] D. Colladay and V. A. Kostelecký, Phys. Rev. D **58** (1998) 116002. DOI: https://doi.org/10.1103/PhysRevD.58.116002

[9] V. A. Kostelecký and N. Russell, Rev. Mod. Phys. **83** (2011) 11. DOI: https://doi.org/10.1103/RevModPhys.83.11

[10] A. Hees, Q. G. Bailey, A. Bourgoin, H. Pihan-Le Bars, C. Guerlin, and C. Le Poncin-Lafitte, Universe **2** (2016) 30. DOI: https://doi.org/10.3390/universe2040030

[11] R. A. Isaacson, Gravitational radiation in the limit of high frequency. I. The linear approximation and geometrical optics, Phys. Rev. **166** (1968) 1263. DOI: https://doi.org/10.1103/PhysRev.166.1263

[12] R. A. Isaacson, Gravitational radiation in the limit of high frequency. II. Nonlinear theory of gravitational waves, Phys. Rev. **166** (1968) 1272. DOI: https://doi.org/10.1103/PhysRev.166.1272

[13] F. Bloch, Über die Quantenmechanik der Elektronen in Kristallgittern, Z. Phys. **52** (1928) 555. DOI: https://doi.org/10.1007/BF01339455

[14] W. Kohn, Phys. Rev. **115** (1959) 809. DOI: https://doi.org/10.1103/PhysRev.115.809

[15] P. Kuchment, Bull. Amer. Math. Soc. **53** (2016) 343. DOI: https://doi.org/10.1090/bull/1528

[16] E. Yablonovitch, Phys. Rev. Lett. **58** (1987) 2059. DOI: https://doi.org/10.1103/PhysRevLett.58.2059

[17] S. John, Phys. Rev. Lett. **58** (1987) 2486. DOI: https://doi.org/10.1103/PhysRevLett.58.2486

[18] J. D. Joannopoulos, S. G. Johnson, J. N. Winn, and R. D. Meade, *Photonic Crystals: Molding the Flow of Light*, 2nd ed. (Princeton University Press, Princeton, 2008).

[19] K. Sacha and J. Zakrzewski, Rep. Prog. Phys. **81** (2018) 016401. DOI: https://doi.org/10.1088/1361-6633/aa8b38

[20] A. Lima and J. A. Reyes, Phys. Scr. **99** (2024) 095253. DOI: https://doi.org/10.1088/1402-4896/ad6d15

[21] P. Marra, Gauge fields induced by curved spacetime, Prog. Theor. Exp. Phys. **2025** (2025) 103B02. DOI: https://doi.org/10.1093/ptep/ptaf118

[22] F. Ahmed and A. Bouzenada, Phys. Scr. **99** (2024) 065033. DOI: https://doi.org/10.1088/1402-4896/ad4830

[23] L. G. Barbosa and C. C. Barros, Phys. Scr. **100** (2025) 035302. DOI: https://doi.org/10.1088/1402-4896/adadb3

[24] A. B. Bilim, O. Aydogdu, and M. Salti, Phys. Scr. **98** (2023) 095303. DOI: https://doi.org/10.1088/1402-4896/acec1c

[25] C. A. Escobar, A. Martín-Ruiz, M. Mondragón, and R. Jáuregui, Phys. Scr. **98** (2023) 085527. DOI: https://doi.org/10.1088/1402-4896/ace7fe

[26] F. Ahmed and A. Bouzenada, Phys. Scr. **100** (2025) 125306. DOI: https://doi.org/10.1088/1402-4896/ae26e7

[27] G. H. Bandeira, D. Bazeia, G. S. Santiago, and Ya. Shnir, Phys. Scr. **101** (2026) 115301.

[28] N. D. Birrell and P. C. W. Davies, *Quantum Fields in Curved Space* (Cambridge University Press, Cambridge, 1982).

[29] L. Parker and D. Toms, *Quantum Field Theory in Curved Spacetime* (Cambridge University Press, Cambridge, 2009).

[30] S. A. Fulling, *Aspects of Quantum Field Theory in Curved Space-Time* (Cambridge University Press, Cambridge, 1989).

[31] R. M. Wald, *Quantum Field Theory in Curved Spacetime and Black Hole Thermodynamics* (University of Chicago Press, Chicago, 1994).

[32] B. L. Hu and E. Verdaguer, Living Rev. Relativ. **7** (2004) 3. DOI: https://doi.org/10.12942/lrr-2004-3

[33] É. Mathieu, J. Math. Pures Appl. **13** (1868) 137.

[34] G. Floquet, Ann. Sci. Éc. Norm. Supér. **12** (1883) 47.

[35] W. Magnus and S. Winkler, *Hill's Equation* (Dover, New York, 2004).

[36] N. W. McLachlan, *Theory and Application of Mathieu Functions* (Oxford University Press, Oxford, 1947).

[37] E. T. Whittaker and G. N. Watson, *A Course of Modern Analysis*, 4th ed. (Cambridge University Press, Cambridge, 1927).

[38] M. Reed and B. Simon, *Methods of Modern Mathematical Physics IV: Analysis of Operators* (Academic Press, New York, 1978).

[39] M. S. P. Eastham, *The Spectral Theory of Periodic Differential Equations* (Scottish Academic Press, Edinburgh, 1973).

[40] N. W. Ashcroft and N. D. Mermin, *Solid State Physics* (Holt, Rinehart and Winston, New York, 1976).

[41] L. Brillouin, *Wave Propagation in Periodic Structures* (McGraw-Hill, New York, 1946).

[42] B. P. Abbott *et al.* (LIGO Scientific Collaboration and Virgo Collaboration), GW170817: Observation of gravitational waves from a binary neutron star inspiral, Phys. Rev. Lett. **119** (2017) 161101. DOI: https://doi.org/10.1103/PhysRevLett.119.161101

[43] V. Vasileiou, A. Jacholkowska, F. Piron, J. Bolmont, C. Couturier, J. Granot, F. W. Stecker, J. Cohen-Tanugi, and F. Longo, Constraints on Lorentz invariance violation from Fermi-Large Area Telescope observations of gamma-ray bursts, Phys. Rev. D **87** (2013) 122001. DOI: https://doi.org/10.1103/PhysRevD.87.122001

[44] A. A. Abdo *et al.*, Nature **462** (2009) 331. DOI: https://doi.org/10.1038/nature08574

[45] J. Ellis, N. E. Mavromatos, D. V. Nanopoulos, A. S. Sakharov, and E. K. G. Sarkisyan, Astropart. Phys. **25** (2006) 402. DOI: https://doi.org/10.1016/j.astropartphys.2006.04.001

[46] V. Vasileiou, J. Granot, T. Piran, and G. Amelino-Camelia, Nature Phys. **11** (2015) 344. DOI: https://doi.org/10.1038/nphys3270

[47] J. Ellis, R. Konoplich, N. E. Mavromatos, L. Nguyen, A. S. Sakharov, and E. K. Sarkisyan-Grinbaum, Phys. Rev. D **99** (2019) 083009. DOI: https://doi.org/10.1103/PhysRevD.99.083009

[48] M. Ackermann *et al.*, Science **343** (2014) 42. DOI: https://doi.org/10.1126/science.1242353

[49] J. D. Finke and S. Razzaque, Astrophys. J. Lett. **942** (2023) L21. DOI: https://doi.org/10.3847/2041-8213/acade1

[50] T. Piran and O. Ofengeim, Phys. Rev. D **109** (2024) L081501. DOI: https://doi.org/10.1103/PhysRevD.109.L081501

[51] T. Jacobson, S. Liberati, and D. Mattingly, Ann. Phys. **321** (2006) 150. DOI: https://doi.org/10.1016/j.aop.2005.06.004

[52] F. W. Stecker and S. L. Glashow, Astropart. Phys. **16** (2001) 97. DOI: https://doi.org/10.1016/S0927-6505(01)00137-2

[53] B. P. Abbott *et al.* (LIGO Scientific Collaboration and Virgo Collaboration), Phys. Rev. Lett. **123** (2019) 011102. DOI: https://doi.org/10.1103/PhysRevLett.123.011102

[54] S. Mirshekari, N. Yunes, and C. M. Will, Phys. Rev. D **85** (2012) 024041. DOI: https://doi.org/10.1103/PhysRevD.85.024041

[55] L. Haegel, K. O'Neal-Ault, Q. G. Bailey, J. D. Tasson, M. Bloom, and L. Shao, Phys. Rev. D **107** (2023) 064031. DOI: https://doi.org/10.1103/PhysRevD.107.064031

[56] B. P. Abbott *et al.* (LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration), Phys. Rev. D **112** (2025) 084080. DOI: https://doi.org/10.1103/PhysRevD.112.084080

[57] B. Schwager, T. Appel, and J. Berakdar, Signatures of real-space geometry, topology, and metric tensor in quantum transport in periodically corrugated spaces, Appl. Phys. Lett. **128** (2026) 034104. DOI: https://doi.org/10.1063/5.0310010. arXiv:2512.16846.
