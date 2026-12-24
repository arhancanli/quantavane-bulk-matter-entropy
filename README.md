# Do holographic entropy inequalities pass from bulk matter to the boundary?
### Particles, free fields and the size of the bulk regions

**Arhan Canli** (Quantavane). Preprint, version 1.2, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Versions 1.0 and 1.1 are under the tags `v1.0` and `v1.1`. Version 1.2 changes no statement; it adds references to a paper on [free fields and monogamy for arbitrary regions](https://github.com/arhancanli/quantavane-free-field-monogamy).

## The question
In quantum gravity with a holographic boundary, the entropy of a boundary region is the least value of area/4G plus entropy of bulk matter. Areas alone obey the holographic entropy inequalities. Akers, Hernández-Cuenca and Rath ([arXiv:2108.07280](https://arxiv.org/abs/2108.07280)) conjectured: if the bulk matter obeys all n-party holographic inequalities, so does the boundary. In the graph model, where matter sits on sites that are never divided, this is true for n ≤ 4 and false for n = 5 (Yifeng Li, [doi:10.5281/zenodo.25553826](https://doi.org/10.5281/zenodo.25553826)) and for every n ≥ 5 ([our earlier paper](https://github.com/arhancanli/quantavane-bulk-entropy-inequalities)). Here the matter lives in space.

## Results
1. **Particles, n ≥ 5.** There are states of n + 2 particles on a hyperbolic disc that obey all n-party inequalities exactly for all bulk regions that divide no wave function, and up to a constant for all measurable regions. The minimum of area/4G plus entropy violates a toric inequality of Czech, Shuai, Wang and Zhang by exactly ν log p, for every integer ν up to a constant over G.
2. **n ≤ 4.** An error in the bulk passes to the boundary with factor one. This follows from an identity of Akers, Hernández-Cuenca and Rath.
3. **A free scalar field on AdS₃, n ≥ 5.** There are pure states of finite energy that are the vacuum outside n + 2 balls and obey all n-party inequalities for regions that cut no ball, contain at least one and leave one outside, if a number of the vacuum is bounded. *If the formula of Faulkner, Lewkowycz and Maldacena holds for them*, the boundary violates the toric inequality at order G⁰ by any given amount. The state is chosen first, then G → 0. With at most n + 1 entangled balls this is impossible. The boundary intervals can lie at different times.
4. **No condition on the matter.** Exactly the linear inequalities of all quantum states hold on the boundary, as Akers, Hernández-Cuenca and Rath expected. The main step is a known protocol of Horodecki, Oppenheim and Winter.
5. **Arbitrary bulk regions** (added in version 1.1).
   - For nonrelativistic particles (Fock space over the slice) with finite mean particle number and finite mutual informations of separated regions, only coherent states (for fermions the vacuum) obey monogamy for all regions. All their entropies are 0. So for this matter the conjecture, read without error and for arbitrary regions, is true and has no content.
   - No state of result 3 obeys monogamy for all regions. That the vacuum of a free scalar is not monogamous was known from expansions and lattice computations (Casini and Huerta; Agón, Bueno and Casini); the paper has a proof for all states with the same short distance behaviour and finite mutual informations.
   - Particles again, n ≥ 5: it is enough to exclude the n-tuples of regions of which four, the rest of space included, meet in some disc with a radius of a constant times G. Then there are states with entanglement that obey all n-party inequalities exactly for all other n-tuples, and for small G the boundary still violates one. The violation can reach the order 1/G, in a functional that ignores back-reaction; for relativistic particles in discs of this size the back-reaction would not be small.
   - An implication between set functions is false: linear entropy inequalities alone cannot prove the conjecture.

## Correction to version 1.0
Version 1.0 said that we know no proof that the mutual information of separated regions inside a slice is finite. Such a proof was in print for free scalar fields: Panebianco and Wegener, [arXiv:2110.05823](https://arxiv.org/abs/2110.05823), Theorem 25 and Remark 26, with Lechner and Sanders, [arXiv:1511.09027](https://arxiv.org/abs/1511.09027), Theorem 5.1. We had missed both papers. They cover regions with compact closure. For the regions behind the minimal surfaces, which reach the boundary, version 1.1 adds a proof along the lines of F. Xu, [arXiv:2612.01718](https://arxiv.org/abs/2612.01718), and Buchholz, D'Antoni and Longo, [arXiv:math-ph/0603083](https://arxiv.org/abs/math-ph/0603083). So result 3 now assumes only the formula of Faulkner, Lewkowycz and Maldacena.

## What is not shown
- The conjecture for **arbitrary** bulk regions, without error, is **not refuted**. For the matter in result 5 its hypothesis is empty or leaves only states without entropy. For Dirac fields on slices of dimension two and more, for Maxwell fields and, in flat space, for linear gravitons in three dimensions, no quasi-free state with the short distance behaviour of the vacuum satisfies it ([separate paper](https://github.com/arhancanli/quantavane-free-field-monogamy)). Interacting fields, gravitons on curved slices and states with unbounded entropies outside of Fock space are open.
- Two or three entangled balls never cause a violation. For n parties the example needs n + 2 entangled systems.
- For a fixed state nothing is violated at leading order in 1/G as G → 0: the areas cancel exactly. The violations of order 1/G belong to states that change with G.
- The formula at order G⁰ is an assumption for the field. The particles have no dynamics and no back-reaction. We do not claim that a holographic conformal field theory violates a holographic inequality.
- The search for earlier work is not complete; the paper names the gaps.

## Files
- `paper/main.tex`, `paper/main.pdf`
- `programs/`: four test programs with controls, see [`programs/README.txt`](programs/README.txt). They test steps of the proofs and are not a part of them.

## Use of artificial intelligence, status, licence
AI tools were used for assistance in all parts of this work. The author takes responsibility for the content. This is a preprint; it has not been peer reviewed, and nobody outside the project has checked it.
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`). Contact: arhan@quantavane.com
