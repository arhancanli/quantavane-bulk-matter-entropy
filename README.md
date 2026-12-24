# Do holographic entropy inequalities pass from bulk matter to the boundary?
### Particles, free fields and the size of the bulk regions

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In quantum gravity with a holographic boundary, the entropy of a boundary region is the least value of area/4G plus entropy of bulk matter. Areas alone obey the holographic entropy inequalities. Akers, Hernández-Cuenca and Rath ([arXiv:2108.07280](https://arxiv.org/abs/2108.07280)) conjectured: if the bulk matter obeys all n-party holographic inequalities, so does the boundary. In the graph model, where matter sits on sites that are never divided, this is true for n ≤ 4 and false for n = 5 (Yifeng Li, [doi:10.5281/zenodo.25553826](https://doi.org/10.5281/zenodo.25553826)) and for every n ≥ 5 ([our earlier paper](https://github.com/arhancanli/quantavane-bulk-entropy-inequalities)). Here the matter lives in space.

## Results
1. **Particles, n ≥ 5.** There are states of n + 2 particles on a hyperbolic disc that obey all n-party inequalities exactly for all bulk regions that divide no wave function, and up to a constant for all measurable regions. The minimum of area/4G plus entropy violates a toric inequality of Czech, Shuai, Wang and Zhang by exactly ν log p, for every integer ν up to a constant over G.
2. **n ≤ 4.** An error in the bulk passes to the boundary with factor one. This follows from an identity of Akers, Hernández-Cuenca and Rath.
3. **A free scalar field on AdS₃, n ≥ 5.** There are pure states of finite energy that are the vacuum outside n + 2 balls and obey all n-party inequalities for regions that cut no ball, contain at least one and leave one outside, if a number of the vacuum is bounded. *If the formula of Faulkner, Lewkowycz and Maldacena holds for them, and the vacuum correlations of separated regions are finite*, the boundary violates the toric inequality at order G⁰ by any given amount. The state is chosen first, then G → 0. With at most n + 1 entangled balls this is impossible. The boundary intervals can lie at different times.
4. **No condition on the matter.** Exactly the linear inequalities of all quantum states hold on the boundary, as Akers, Hernández-Cuenca and Rath expected. The main step is a known protocol of Horodecki, Oppenheim and Winter.

## What is not shown
- The conjecture for **arbitrary** bulk regions, without error, is **not refuted**. The particles violate monogamy, by a bounded amount, for some small regions inside their wave functions, and for the field we do not treat regions that cut the balls.
- Two or three entangled balls never cause a violation. For n parties the example needs n + 2 entangled systems.
- Nothing is violated at leading order in 1/G: these terms cancel exactly.
- The formula at order G⁰ is an assumption for the field. The particles have no dynamics and no back-reaction. We do not claim that a holographic conformal field theory violates a holographic inequality.
- The search for earlier work is not complete; the paper names the gaps.

## Files
- `paper/main.tex`, `paper/main.pdf`
- `programs/`: three test programs with controls, see [`programs/README.txt`](programs/README.txt). They test steps of the proofs and are not a part of them.

## Use of artificial intelligence, status, licence
AI tools were used for assistance in all parts of this work. The author takes responsibility for the content. This is a preprint; it has not been peer reviewed, and nobody outside the project has checked it.
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`). Contact: arhan@quantavane.com
