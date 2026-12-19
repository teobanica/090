# Easy quantum groups over characteristic zero fields

Computations for paper 090 by GPT 6.3 Astra and Teo 2.2 Lynx.
The scripts use only the Python standard library.
Run with Python 3.8 or later and leave assertions enabled.
Keep the six files together because degree.py imports spectrum.py.

    python3 continuous.py
    python3 trees.py
    python3 gamma.py
    python3 reflection.py
    python3 spectrum.py
    python3 degree.py

The first four programs adapt Claude's checks of the first draft. This
version adds assertions, exact integer walk counts, the tensor length test,
and an exact Haar computation. The last two programs treat the spectrum
and its field of definition. Each program prints its results.

## What is checked

- continuous.py checks the signs and pairings of ++-- at m = 1.
  It then compares brute force, the label and order description,
  and record classes in Lemma 3.1 and Theorem 3.2 on 3000 seeded examples.
  Sampling allows general symmetric crossing relations, including local
  tests beyond the parameters of the classified categories.
- trees.py compares the word test and the tree test in Section 4 on 4000
  seeded examples, with at most eight marked edges. It also checks
  conjugacy to coprime powers. This checks rationality of the finite
  groups in the sample. The proof of splitting is in the paper.
- gamma.py checks the 4 by 4 matrix after Theorem 5.1. It then
  enumerates the cube groups for N = 2, 3 (orders 12 and 1944),
  all 636 oriented simple graphs without isolated vertices on four
  labeled vertices, and the two triangle grades with their stabilizers.
  It checks Theorem 6.6 through length 18 and Proposition 11.2 through
  length 8, including the three transpositions in the new worked example.
  The walk average and orbit counts both give
  1, 0, 1, 0, 3, 0, 15, 0, 91.
- reflection.py tests the fusion recursion through length 5 for N = 4, 5
  and s = 2, 3, 4, 5. It checks Proposition 10.2 for N = 3 through 8 by
  averaging permutations in degree two using exact fractions.
- spectrum.py builds all 243 Fourier blocks of Proposition 11.3. It
  reproduces the 14 quartics by Cauchy-Binet over the Eisenstein integers,
  counts 32 distinct squared eigenvalues and 63 atoms, and obtains
  multiplicities 42 and 22 for each sign of sqrt(3) and sqrt(7).
- degree.py checks the factors of all 14 quartics after substituting
  y = x^2, the three discriminants, factorizations modulo 2 and 5,
  and quadratic characters at 41 and 13. It multiplies the degree
  factors established in Proposition 12.7 to obtain 28311552.
  The Galois and square-class arguments are in the proof.

The random tests are consistency checks. The group, polynomial and
residue calculations in the last four scripts use exact arithmetic.
