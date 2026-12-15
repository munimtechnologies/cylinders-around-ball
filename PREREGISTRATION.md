# ball9: can a ninth cylinder be inserted into the ring of eight? (pre-registration)

Frozen 2026-12-15 by MV2 (Munim, Inc.), before any of this code has run. Text CC BY 4.0, code Apache-2.0.
Written with AI agents; no human expert has checked it.

## The question

Take n equal cylinders around a unit ball, each touching the ball and its two neighbours (the parallel ring,
radius ω_n = sin(π/n)/(1 − sin(π/n))). Can an (n+1)-th cylinder of the same radius be added if the cylinders may
be rearranged? Matić, Radoičić and Spomer ([arXiv:2610.13972](https://arxiv.org/abs/2610.13972)) prove it is
impossible for 3 ≤ n ≤ 7 and possible for n ≥ 9, and write: "The case n=8 remains open." Their summary table
lists the impossibility for n = 8 as a conjecture. Glazyrin
([arXiv:2611.00251](https://arxiv.org/abs/2611.00251), Table 1) lists the best known bounds on R_N, the largest
radius of N non-overlapping cylinders touching the unit ball: for N = 9 the lower bound is only the parallel ring,
0.519803, and the upper bound is 0.726. The n = 8 question is whether R_9 ≥ ω_8 = 0.61991...

Equivalent form (their Section 2 and 6): N cylinders of radius R touch the ball without overlapping iff N lines
tangent to the unit sphere have pairwise distances at least τ = 2R/(1+R). For the ring of eight,
τ² = 4 sin²(π/8) = 2 − √2.

## What runs (tanlines.py, seed 20261215, 8 worker processes)

For each N in the schedule `5:240, 6:400, 7:300, 8:900, 10:900, 9:7200, 11:600, 12:600` (N : seconds):

1. **Search.** Multi-start maximisation of the smallest squared distance between N tangent lines (SLSQP on
   "maximise s subject to d²_ij ≥ s", 3 angles per line). Starts: random, random after a short repulsion step,
   rotationally symmetric, two latitude bands, the (N−1)-ring plus one line, and perturbations of the best found.
2. **Exact certificate.** The three best configurations are polished and turned into integers
   `A B C E V0 V1 V2` per line (tangent point (A,B,C)/E with A²+B²+C² = E², direction V with A·V0+B·V1+C·V2 = 0:
   the row format of Section 6 of arXiv:2610.13972) at five scales. The minimum squared distance m is computed in
   exact rational arithmetic, and from it a rational lower bound R_cert ≤ √m/(2 − √m).
   **Only exact numbers are claims.** For N = 9 the test m ≥ 2 − √2 is decided exactly (m ≥ 2 or (2 − m)² ≤ 2).

## Gates

- **G1** the unit tests pass (run first inside the job).
- **G3 (soundness)** every certificate satisfies the row identities; the float and exact minimum agree to 1e-9
  plus a conditioning allowance (the float cross-check is skipped for a certificate in which two lines are within
  about 1e-7 rad of parallel, where floats are unreliable; the exact number stands either way); and every
  certified radius is below the proven upper bound for its N: R_5 < 39/25, R_6 < 1203/845,
  R_8 < 14558721/18995711 (Matić–Radoičić–Spomer); R_7 < 0.9978, R_9 < 0.726, R_10 < 0.642, R_11 < 0.577,
  R_12 < 0.526 (Glazyrin). A certified radius above a proven bound means our code is wrong. (The proven values
  for three and four lines, R_3 = 3+2√3 and R_4 = 1+√2, are checked in the unit tests.)
- **G2 (search power)** the search must reach the published constructions from scratch: R_cert ≥ 1.4528 for N = 5
  and ≥ 0.8469 for N = 7 (Firsching), ≥ 1.0930 for N = 6 (Ogievetsky–Shlosman, (3+√33)/8), ≥ 0.6714 for N = 8
  (Glazyrin's evaluation of the Ogievetsky–Shlosman family), and for N = 10 an exact certificate with
  m ≥ r_9 (the rational threshold of Lemma 6.4 of arXiv:2610.13972), which reproduces their n = 9 insertion.

## Verdicts (frozen in `grade()`)

- **NINE_AT_OMEGA8_CERTIFIED**: G1 and G3 pass and the N = 9 certificate has m ≥ 2 − √2. This would say insertion
  is possible for n = 8, against the authors' conjecture. It is a certificate in their own format; before any
  public claim it needs their verifier (github.com/maticivan/cylie), an independent exact check and a human read.
- **NINE_NOT_FOUND**: all gates pass and no such certificate. Evidence only, never a proof that insertion is
  impossible. Reported: the certified lower bound on R_9, its gap to ω_8, the number of starts and how often the
  best value was found again.
- **UNVALIDATED_SEARCH**: G1 and G3 pass, G2 fails. Nothing is said about n = 8.
- **UNVALIDATED_BUG**: G1 or G3 fails. Nothing is said about anything.

**Records.** When G1 and G3 pass, each certified R_cert that exceeds the published lower bound in Glazyrin's
Table 1 by more than 1e-5 (N = 5: 1.45289, 6: 1.0930703, 7: 0.846934, 8: 0.67149, 9 and 10: 0.519803,
11: 0.447213, 12: 0.392239) is reported as a new lower bound on R_N. Each is an exact statement that anyone can
check from the integer rows in `configs/cyl_ball_N<N>.txt`. These do not depend on G2.

## Declared before running

- The code has been read but not run; unit tests run first in the same job. Any change after a run becomes
  ball9-v2 with a note of what changed and why.
- A local search can miss the best configuration. Lower bounds are safe; "not found" is weak.
- The float distance treats two lines as parallel only below |v_i × v_j| = 1e-10; exact arithmetic has no such
  threshold.
- Expected outcome, stated honestly: the authors conjecture that insertion is impossible for n = 8 and surely
  searched, so NINE_NOT_FOUND with a new certified lower bound on R_9 is the likely result.
- Prior-work search 2026-12-15: arXiv:2610.13972 v2 (n = 8 open, conjectured impossible; no nine-line value in the
  text we could read), arXiv:2611.00251 v1 (R_9 lower bound 0.519803, "Insertion into the eight-cylinder ring
  remains open"), web search for nine-cylinder configurations around a ball, github.com/maticivan/cylie
  (certificates for N = 4..7 and window files only). We found no published nine-cylinder configuration better
  than the ring.
