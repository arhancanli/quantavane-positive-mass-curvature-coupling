# Positive mass and curvature coupling in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Conditions first.** The result needs that F = 1 − 8πG ξ⟨φ²⟩ has a positive lower bound and tends to 1 at infinity. It also needs that the metric and F vary only above a length L that is larger than a certain number of Planck lengths, that ripples do not dominate, and that one integral of the gradient of the metric is bounded. A solution in one good chart is assumed. The constants are not computed. So nothing is claimed about any given star. Without F > 0 the statement is false for initial data.

## The question
Can quantum matter give an isolated system a negative total mass? For matter that obeys the dominant energy condition the answer is no, by the positive mass theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. An [earlier paper](https://github.com/arhancanli/quantavane-positive-mass-any-size) proved M ≥ 0, under conditions, for systems with free quantum fields that are not coupled to the curvature directly. A scalar field can have such a coupling, ξRφ². Then even a classical wave can have a negative energy density, and Christopher Fewster and Lutz Osterbrink showed that averages of the energy density of the quantum field have no lower bound that is independent of the state. The earlier paper names this case as open. This paper treats it.

## What is assumed
- **F ≥ c > 0 and F → 1 at infinity.** For ξ = 1/6 the bound F ≥ 1/2 means that the field is below 0.35 Planck masses. G/F plays the part of the gravitational constant at a place.
- **One good chart** for a short time, in which the metric is comparable to the flat metric and each derivative costs at most a factor 1/L near the system and 1/r far away. Space is ℝ³, and there is no horizon in the region. Gravity may be strong. No symmetry is assumed.
- **Maximal slices for the metric Fg** near the middle of the region. ⟨φ²⟩ has no noticeable structure below L.
- **Deflections do not add up:** one integral of the gradient of the metric is bounded, as in the earlier paper.
- **Quantum fields:** free real scalar fields of any masses with couplings ξ of any size and sign, free Dirac and Maxwell fields, in any Hadamard states of finite energy. **Classical matter** that obeys the dominant energy condition, or none.
- The cosmological constant is zero. The **existence** of the solution, the slices and the chart is assumed.
- The **constants C are not computed**. They depend on the bounds for the metric, on the lower bound of F and on |ξ|, not on the size of the system and not on the masses of the fields.

## The results
Θ\* is the number of light fields plus the size of two renormalisation constants, all at the length L. 𝓔 is the gradient energy of the metric and of F, and 𝓖 is an integral of squares of derivatives of the metric up to a finite order. "Ripples do not dominate" means 𝓖 ≤ Λ₁ 𝓔.

1. **One common coupling.** If all coupled fields have the same ξ, any real number, and any masses, if ripples do not dominate and if L ≥ C Θ\*^½ ℓ_P, then M ≥ 0. M = 0 only for flat space without quanta. Conformal coupling is one case.
2. **Different couplings.** The same holds under one more condition on the wells of the potentials ξR. In this case there is also a lower bound for M without the condition on ripples.
3. **Leading order of large N.** The same method applies to the leading-order large-N equations of a quartic O(N) model, if the coupling at the length L is weak. These are equations for N linear fields in a potential that they produce together. Nothing is claimed for finite N.
4. **Energy and momentum.** E ≥ (1 − δ)|P| with a small δ under similar conditions.
5. **Negative energy density.** The class contains solutions in which the energy density of the field and the total energy density are negative near the centre at classical size, without a factor ħ.
6. **What fails without F > 0.** For ξ = 1 and ξ = 1/6 there are regular, complete, asymptotically flat initial data with a classical coupled field and dust of positive density whose mass is negative. F is negative in the middle. This is proved by exact certificates. The data satisfy the constraints only. Nothing is said about their evolution.

## How the proof works
The equation is linear in the expectation values. The dangerous terms in the stress tensor depend on the state only through the function ⟨φ²⟩. They can be moved into the metric exactly: Einstein's equation for the metric Fg contains only the stress tensor of a field without the coupling, divided by F, and the gradient of F with the good sign. The total masses of g and Fg are equal.

A potential ξR remains in the equation of the field. Let w be the solution of □w = ξRw with w = 1 and dw = 0 at the middle time. Then φ/w is a field without any coupling to curvature on the metric w²g, for every ξ. In the short window of time that is used, w is close to 1. The difference between the two energies contains only the sum of all ⟨φ²⟩, and this sum is known from F. This is where one common coupling is used.

The estimates for the quantum fields are those of two earlier papers, whose lemmas are used by number: [systems of any size](https://github.com/arhancanli/quantavane-positive-mass-any-size) (version 2.0) and [moving systems](https://github.com/arhancanli/quantavane-positive-mass-moving-systems) (version 1.0). For one common coupling they are applied to φ/w on the metric w²g and not to φ on g. Both papers are preprints as well.

For a classical field at rest on a metric u⁴δ, without other matter, everything is visible in one formula: M = ∫ ½ u F^(−3/4) |∂φ|² d³x + (3/32πG) ∫ u F^(−7/4) |∂F|² d³x.

## What was known
- **The change of the metric** for classical fields: **Jacob Bekenstein** (1974) for conformal coupling; see the review by **Eleni-Alexandra Kontou** and **Ko Sanders** ([2003.01815](https://arxiv.org/abs/2003.01815)). For classical fields with F > 0 the positive mass follows from it at once. This part is not claimed here.
- **Positive energy for classical coupled fields:** **Eduardo Hafemann**, Eleni-Alexandra Kontou and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)) for 0 ≤ ξ ≤ 1/4, without a change of the metric. In nonlinear gravity theories: **Leszek Sokołowski** (1989), **Guido Magnano** and Sokołowski ([gr-qc/9312008](https://arxiv.org/abs/gr-qc/9312008)).
- **Quantum fields with this coupling:** **Christopher Fewster** and **Lutz Osterbrink** ([0708.2450](https://arxiv.org/abs/0708.2450)); **Éanna Flanagan** and **Robert Wald** ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)) for averages along light rays, any ξ, in perturbation theory; **Jackson Fliss**, **Ben Freivogel**, Eleni-Alexandra Kontou and **Diego Pardo Santos** ([2309.10848](https://arxiv.org/abs/2309.10848)), with the same moral: the coupling does little harm if F stays near 1.
- **Large fields and wormholes:** **Carlos Barceló** and **Matt Visser** ([gr-qc/9908029](https://arxiv.org/abs/gr-qc/9908029), [gr-qc/0003025](https://arxiv.org/abs/gr-qc/0003025)), where the effective gravitational constant can change its sign.
- **Growing vacuum energy in stars:** **William Lima** and **Daniel Vanzella** ([1003.3421](https://arxiv.org/abs/1003.3421)), Lima, **George Matsas** and Vanzella ([1009.1771](https://arxiv.org/abs/1009.1771)).
- **The O(N) model at large N:** **Sidney Coleman**, **Roman Jackiw** and **David Politzer** (1974).
- **The mass formula** used here is by **Hubert Bray**, **Demetre Kazaras**, **Marcus Khuri** and **Daniel Stern** ([1911.06754](https://arxiv.org/abs/1911.06754)).

More references are in the paper, with a list of those that we know from their abstracts only. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- What a solution does when F comes close to 0.
- Fields with a value at infinity, such as a Higgs field.
- Interacting fields, apart from the leading-order equations in result 3. Charged fields and gravitons.
- E ≥ |P| without δ for coupled fields.
- No existence of solutions or of good coordinates for real systems, and no value for the constants.
- Nothing about black holes or the stability of any system.

## Programs
The proofs are by hand. The programs need Python 3.9 or newer and no other package. Each contains controls that have to fail.

- `programs/frame_identities.py`: the identities for the two changes of the metric and the conservation laws, in exact arithmetic for a random metric.
- `programs/negative_mass_data.py`: the certificates of result 6, with fractions.
- `programs/mass_in_two_metrics.py`: the mass of one classical configuration from the metric g, from the metric Fg and from the formula above, in floating point arithmetic.

To run them:

    cd programs
    ./run_and_check.sh python3 frame_identities.py
    ./run_and_check.sh python3 negative_mass_data.py
    ./run_and_check.sh python3 mass_in_two_metrics.py

The programs do not test the estimates in the proofs.

## Versions
- **1.0** (31 December 2026).

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
