Four test programs. They test steps of the proofs in ../paper; they are not a part of the proofs.
Python 3.9 or newer; check_particles.py, check_states.py and check_regions.py need numpy. Together they need less than one minute.
./run_and_check.sh python3 PROGRAM runs a program and fails unless its output has exactly one RESULT line, RESULT ALL CHECKS PASSED.
Each check contains a control, a wrong statement that has to be rejected, except 1.2, 1.3 and 2.0 of check_curves.py, which compare integers.

1. python3 check_curves.py            data: inequalities.json
   1.1  Lemma 3: the coefficient of every component is 0, for l = 3, 5, 7, 9 and one or two pairs. Control: one changed sign.
   1.2  For a cluster of three arcs the coefficient of the common component is -1.
   1.3  J on all pairs of cells, and on the table with the value 1 (integers).
   2    Lemma 9 for the eight classes of five-party facets and seven sites (integers).
   3    Lemma 2: all matchings of five arcs, for chords of discs of radius 8 and 12 and for points at different times (floating point,
        random arcs). Control: arcs without condition (C2). The lemma for discs needs a large radius: for radius 3 it fails for these arcs.
2. python3 check_particles.py
   1    Lemma 5 for two and three sites, by a direct computation in Fock space (floating point, random orbitals). Control: a state whose
        marginals are not flat, for which the lower bound fails.
   2    The constant (3/4) log(4/3) in the proof of Theorem 4(c). Control: another constant.
   3    The four instances of strong subadditivity in the proof of Theorem 4(b), and the contraction for the areas (integers).
3. python3 check_states.py
   1    Lemma 8(3) in small dimensions: entropies add for regions that take whole modes. Control: divided modes.
   2    The mean purity in the proof of Theorem 10 (sampled).
4. python3 check_regions.py
   1    Lemma 14 for two tables on eight cells. Control: one particle and a GHZ state, which are not monogamous and break the bound.
   2    Lemma 16 for 400 random states on 3 x 3 dimensions. Control: 20 times the bound.
   3    Lemma 19 for two particles with a pair of maximally entangled spins, spread over three and four cells, and the weights for three
        cells. Control: for four cells of equal mass the tripartite information of the positions is positive.
   4    The identity of three matrices and the energy levels in the proof of Proposition 12. Control: twice the angle.
No program tests Lemma 6, Theorem 4(iii), Theorems 15, 17, 18 and 20 themselves or the statements on quantum fields.
inequalities.json is taken from https://github.com/arhancanli/quantavane-bulk-entropy-inequalities.
