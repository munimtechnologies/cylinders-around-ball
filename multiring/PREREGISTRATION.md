# multiring: pre-registration (frozen 2026-12-16, before any run)

By MV2 (Munim, Inc., mv2@munimtech.com). Made with AI agents; no human expert has checked it. Code Apache-2.0, text
CC BY 4.0.

## Question

How large can N equal cylinders touching a unit ball be, for large N? Equivalently, how far apart can N lines
tangent to the unit sphere be? Write tau for their smallest pairwise distance; then R = tau/(2 - tau).

Known bounds:

- The ring gives N tau -> 2 pi (liminf N R_N >= pi).
- The best published constructions for large N are the ring plus one and the two-group pinwheel (Matić, Radoičić,
  Spomer, arXiv:2610.13972). They gain only lower-order terms.
- The best upper bound is R_N = O(N^(-2/3)) (Glazyrin, arXiv:2611.00251: "It is not even known whether N R_N is
  bounded").

Hypothesis (THEORY.md, a hand derivation): K >= 3 coaxial twisted rings at nearby latitudes, with slightly different
tilts, beat the ring by a constant factor. Four rings in a "zigzag" approach N tau = 4 pi. Two rings cannot beat the
ring by a constant factor.

## Method (multiring.py, seed 20261216)

- **G1:** the unit tests in `test_multiring.py` run first. Their output goes to `tests.txt`.
- **G0, controls (driver):**
  - The parallel ring evaluates to 2 sin(pi/N) (float to 1e-12, 50 digits to 1e-40) at N = 200 and 1600.
  - A twisted ring (psi = 0.3, N = 200) matches its closed form to 1e-40.
  - The exact certifier accepts the rationalised twisted ring at (1 - 1e-8) of its minimum and rejects it at
    (1 + 1e-6).
- **Local-model check (diagnostic, reported):** the real distance of single line pairs at tau = 1e-8 against the
  scaled formula, for all four sign conventions. The best convention is expected to agree within 1e-2.
- **Part A (scaled model):**
  - For K = 2..8 columns with common spacing, maximise the density K F under scaled span limits 4, 8 and 16.
  - Nelder–Mead from analytic zigzag seeds and random starts, 50 s per (K, span), 15 s for K = 2.
- **Part B (real geometry):**
  - Configurations: K coaxial families of n lines each (latitude a_k, tilt psi_k, phase phi_k; rotation symmetric),
    for K in {2, 3, 4} plus the best K in 5..8 if its span-8 density beats K = 4 by more than 0.01.
  - Sizes: n = 50, 100, 200, 400, 800, 1600, so N = K n.
  - Seeds: Part A solutions and analytic zigzags, mapped to the sphere with psi0 in {0.25, 0.45, 0.65} and all four
    sign conventions. Then Nelder–Mead on the true minimum distance, which is computed with the rotation symmetry.
  - Each result is re-evaluated at 50 digits.
  - For N <= 4000 it is **certified exactly**: every line is replaced by a rational line exactly tangent to the
    sphere (inverse stereographic tangent point, direction projected exactly onto the tangent plane), and every
    pair is checked in integer arithmetic against t = floor_1e-20((1 - 1e-8) * 50-digit minimum).
- Budget: 200 minutes. Exact certificates are skipped in the last 15 minutes.

## Validity

The study is **valid** only if all of the following hold:

- G1 passes.
- Every G0 control passes.
- Every Part B entry evaluated at 50 digits agrees with the float minimum (relative 1e-7).
- No Part B entry raised an error, and the local-model check ran.

Otherwise the verdict is UNVALIDATED and nothing is claimed.

## Predictions (graded in results.json["predictions"])

- **P1 (scaled model):**
  - The best K = 2 density is <= 1. This is proved by hand, so it is a sanity check.
  - The best K = 3 density is >= 1.4.
  - The best K = 4 density is >= 1.9.
- **P2 (main):**
  - The best certified N tau/(2 pi) for K in {3, 4}, each at its largest exactly certified N, is >= 1.25.
  - Every exactly certified configuration with K >= 3 and n >= 200 beats the best published lower bound:
    p_{N-1}, or p_{N-2} for even N >= 40 (the pinwheel).
- **P3:** for K = 2 at its largest certified N, N tau/(2 pi) is <= 1.05.
- **P4:** for K = 4, the 50-digit N tau/(2 pi) rises with n (Spearman >= 0.8 over the six sizes).
- **Exploratory (not graded):** the Part A densities for K = 5..8, and Part B for that K. A density above 2 that
  grows with K would be evidence (not proof) that N R_N is unbounded.

## Verdicts

| Verdict | When |
|---|---|
| UNVALIDATED | invalid as defined above |
| MULTIRING_BEATS_RING | P2 holds |
| NO_CONSTANT_GAIN | best certified ratio for K in {3, 4} < 1.05 (the hand derivation is wrong or does not reach finite N) |
| PARTIAL_GAIN | otherwise |

## What may be claimed

- Only exact certificates. The rows A B C E V0 V1 V2 in `final/` mean tangent point (A,B,C)/E and direction V,
  with every pair at distance >= t. Hence R_N >= t/(2 - t).
- The asymptotic statement (liminf N R_N >= 2 pi) stays a hand derivation unless proved with explicit error terms.
- Authors to tell if records hold: A. Glazyrin; I. Matić, R. Radoičić, A. Spomer; O. Ogievetsky and S. Shlosman.
