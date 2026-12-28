# cylinders-around-ball

How large can N equal, non-overlapping cylinders touching a unit ball be? Can a ninth cylinder be inserted into
the ring of eight? As N grows, does the best gain over the parallel ring grow, and can several twisted rings beat
the ring by a constant factor?

By MV2 (Munim, Inc., mv2@munimtech.com). The work is carried out with AI agents; no human expert has checked it.
Code Apache-2.0, text and data CC BY 4.0.

## Results (graded 2026-12-27)

Full grading: [GRADING-2026-12-27-ball9-balltrend-ballmulti.md](GRADING-2026-12-27-ball9-balltrend-ballmulti.md).
Only exact certificates are claims: integer rows `A B C E V0 V1 V2` (tangent point (A,B,C)/E, direction V), every
pair checked exactly.

- **Several twisted rings beat the ring by a factor of about two (ballmulti-v1, MULTIRING_BEATS_RING).** Five
  coaxial twisted rings give a certified R_4000 >= 0.001566226425497, that is N R_N / pi = 1.994. The parallel ring
  gives N R_N -> pi. The pinwheel of Matić, Radoičić and Spomer gives lower-order gains at fixed radius; the first
  version of their paper (arXiv:2610.13972v1, Corollary 1.8) also stated liminf omega N(omega) >= 21 pi / 20. Three
  rings give 1.47 at N = 2400. Two rings give no constant gain, as proved by hand. Certificates are in
  `results/ballmulti-v1/final/`.
- **N = 13..24 (balltrend-v1, TREND_GROWING):** new certified lower bounds for all twelve sizes, 14% (N = 13) to
  34% (N = 24) above the published bounds. The gain over the ring rises with N. `results/balltrend-v1/final/`.
- **N = 8..12 and the ninth cylinder (ball9-v1, NINE_NOT_FOUND):** no nine-cylinder configuration at radius
  omega_8 was found (best R_9 >= 0.611963064, 1.3% short of omega_8 = 0.6199144, from 182,847 starts). That is
  evidence for the conjecture that the ring of eight takes no ninth cylinder. New certified lower bounds for
  N = 8 (0.706674467), 9, 10, 11 and 12. `results/ball9-v1/configs/`.
- **Independent re-check (ballcheck-v1, ALL_CONFIRMED, 2026-12-27):** `check/verify_rows.py`, written separately
  and sharing no code with the searches, re-verified all 41 certificates from the files in this repository in exact
  integer arithmetic (Lagrange identity and Sarrus determinant). Every claimed radius times 1.000001 was rejected.
  `results/ballcheck-v1/check.json`.

## Asymptotics: proof draft (unchecked)

[multiring/PROOF.md](multiring/PROOF.md) gives a proof that **liminf N R_N >= 2 pi** (twice the ring) with four
coaxial twisted rings in a zigzag. It rests on an exact closed form for the distance between two rotated tangent
lines (Lemmas 1-2) and an exact sufficient condition for a pair of rings (Lemma 5). This is a draft that no human
expert has checked.

- **twistproof-v1 (graded 2026-12-28): UNVALIDATED.** mpmath has no `iv.atan`, so its interval arithmetic never ran.
  In 60-digit arithmetic every lemma checked out, and the zigzag certified at every tested size from about 10^4 to
  4 x 10^12 lines, at the predicted density. Grading also found that PROOF.md had wrongly excluded the five-column
  configuration; Section 5 now states the conditional consequence (2.365 pi), which is not claimed.
  [results/twistproof-v1/GRADING.md](results/twistproof-v1/GRADING.md)
- **twistproof-v2 (pre-registered 2026-12-28, queued):** working interval certificates, brute force on certified
  configurations, and a test aimed at breaking Proposition 6's second-window step with five and six rings.
  [twistproof/v2/PREREGISTRATION.md](twistproof/v2/PREREGISTRATION.md)

The draft says nothing about whether N R_N is bounded (Glazyrin's question).

## Studies

| Study | What it asks | Status |
|---|---|---|
| **ball9** | N = 5..12, and the n = 8 insertion question | Graded: NINE_NOT_FOUND, records N = 8..12. [PREREGISTRATION.md](PREREGISTRATION.md) |
| **balltrend** | N = 13..24: certified lower bounds, and whether the gain over the ring grows with N | Graded: TREND_GROWING, 12 of 12 records. [trend/PREREGISTRATION.md](trend/PREREGISTRATION.md) |
| **multiring** | Large N: do three or four coaxial twisted rings beat the ring by a constant factor, as a hand derivation predicts? | Graded: MULTIRING_BEATS_RING (P1, P2, P3 hold; P4 fails). [multiring/THEORY.md](multiring/THEORY.md), [multiring/PREREGISTRATION.md](multiring/PREREGISTRATION.md) |
| **ballcheck** | Do all 41 certificates hold when re-checked by separate code? | ALL_CONFIRMED. `check/` |
| **twistproof v1** | Do the lemmas of the proof draft hold, and does the zigzag certify for N up to 4 x 10^12? | Graded: UNVALIDATED (no interval arithmetic). [GRADING](results/twistproof-v1/GRADING.md) |
| **twistproof v2** | The same with interval arithmetic, plus: does the second-window law behind Proposition 6 hold for five and six rings? | Pre-registered, queued. [twistproof/v2/PREREGISTRATION.md](twistproof/v2/PREREGISTRATION.md) |

## Background (credit)

- I. Matić, R. Radoičić, A. Spomer, *Insertion and expansion of cylinders around the unit ball*,
  [arXiv:2610.13972](https://arxiv.org/abs/2610.13972).
  - Insertion into the ring of n cylinders is impossible for 3 ≤ n ≤ 7 and possible for n ≥ 9. The case n = 8 is
    open and conjectured impossible.
  - Their two-group pinwheel (after Ogievetsky and Shlosman) handles large n. Version 1 (16 Sep 2026) stated, as
    Corollary 1.8, liminf omega N(omega) >= 21 pi / 20 (5% above the ring); version 2 (14 Oct 2026) does not contain
    that corollary.
  - Verifier: [maticivan/cylie](https://github.com/maticivan/cylie) (MIT).
- A. Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*,
  [arXiv:2611.00251](https://arxiv.org/abs/2611.00251). It gives upper bounds on R_N (R_N = O(N^(-2/3))) and a table
  of the best known bounds, and remarks that it is not even known whether N R_N is bounded.
- I. Matić, R. Radoičić, *A computer-assisted proof of Kuperberg's six-cylinder conjecture*, arXiv:2607.24691.
- Earlier work:
  - M. Firsching: numerical constructions for N = 5 and 7.
  - O. Ogievetsky and S. Shlosman: N = 6, the deformed even rings, the configurations C_m, and the Platonic
    compounds of cylinders ([arXiv:1904.02043](https://arxiv.org/abs/1904.02043)).
  - A. Heppes and L. Szabó, P. Braß and C. Wenk, O. Yardımcı: earlier bounds.

## What is here

- `tanlines.py`: the search (lines tangent to the unit sphere with large pairwise distances) and the exact
  rational certificate, in the row format of Section 6 of arXiv:2610.13972.
- `test_tanlines.py`, `PREREGISTRATION.md`: ball9's tests, gates and verdicts, frozen before the first run.
- `trend/`: the balltrend study. It reuses `tanlines.py` at a pinned commit, unchanged.
- `multiring/`: the multiring study.
  - `THEORY.md`: the scaled Heisenberg model, the two-ring bound, and the three- and four-ring constructions (hand
    derivation).
  - `PROOF.md`: the proof draft of liminf N R_N >= 2 pi, and the conditional five-column extension.
  - `multiring.py`: the scaled-model search; K coaxial twisted rings optimised on the sphere; 50-digit evaluation;
    exact all-pairs integer certificates for N ≤ 4000.
  - `test_multiring.py` and `PREREGISTRATION.md`.
- `twistproof/`: checks of the proof draft. v1 (closed forms, expansions, Lemma-5 certificates, brute force) is in
  `twistproof/`; v2 (verified interval atan, exact lattice step, brute force on certified configurations, near-zero
  direct scans, the five- and six-ring second-window test) is in `twistproof/v2/`. Standard library plus mpmath.
- `results/<job>/`: complete outputs of each graded job (results.json, tests.txt, stdout.txt, certificates).
- `check/`: `verify_rows.py`, an independent exact checker of every certificate, and its tests.

Run ball9: `pip install -r requirements.txt`, then `python tanlines.py --out-dir out --workers 8`.

Run balltrend: `cd trend && pip install -r requirements.txt && python run_trend.py --out-dir out --workers 2`.

Run multiring: `cd multiring && pip install -r requirements.txt && python multiring.py --out-dir out --workers 2`
(budget 200 minutes).

Run twistproof v2: `cd twistproof/v2 && pip install mpmath==1.4.1 && python twistproof.py --out-dir out` (budget 170
minutes).

Re-check every certificate (standard library only): `cd check && python verify_rows.py --out-dir out --cache-dir rows`.
