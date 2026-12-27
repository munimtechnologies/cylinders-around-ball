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
  coaxial twisted rings give a certified R_4000 >= 0.001566226425497, that is N R_N / pi = 1.994, about 1.99 times
  the best published lower bound (the ring and pinwheel constructions give N R_N -> pi). Three rings give 1.47 at
  N = 2400; two rings give no constant gain, as proved by hand. Certificates in `results/ballmulti-v1/final/`.
  This is a finite-N result; the asymptotic statement liminf N R_N >= 2 pi is still a hand derivation
  (multiring/THEORY.md).
- **N = 13..24 (balltrend-v1, TREND_GROWING):** new certified lower bounds for all twelve sizes, 14% (N = 13) to
  34% (N = 24) above the published bounds; the gain over the ring rises with N. `results/balltrend-v1/final/`.
- **N = 8..12 and the ninth cylinder (ball9-v1, NINE_NOT_FOUND):** no nine-cylinder configuration at radius
  omega_8 was found (best R_9 >= 0.611963064, 1.3% short of omega_8 = 0.6199144, from 182,847 starts), which is
  evidence for the conjecture that the ring of eight takes no ninth cylinder. New certified lower bounds for
  N = 8 (0.706674467), 9, 10, 11 and 12. `results/ball9-v1/configs/`.
- An independent exact re-check of all 41 certificates (`check/verify_rows.py`, written separately and sharing no
  code with the search) is queued; its output will be added under `results/ballcheck-v1/`.

## Studies

| Study | What it asks | Status |
|---|---|---|
| **ball9** | N = 5..12, and the n = 8 insertion question | Graded: NINE_NOT_FOUND, records N = 8..12. [PREREGISTRATION.md](PREREGISTRATION.md) |
| **balltrend** | N = 13..24: certified lower bounds, and whether the gain over the ring grows with N | Graded: TREND_GROWING, 12 of 12 records. [trend/PREREGISTRATION.md](trend/PREREGISTRATION.md) |
| **multiring** | Large N: do three or four coaxial twisted rings beat the ring by a constant factor, as a hand derivation predicts? | Graded: MULTIRING_BEATS_RING (P1, P2, P3 hold; P4 fails). [multiring/THEORY.md](multiring/THEORY.md), [multiring/PREREGISTRATION.md](multiring/PREREGISTRATION.md) |

## Background (credit)

- I. Matić, R. Radoičić, A. Spomer, *Insertion and expansion of cylinders around the unit ball*,
  [arXiv:2610.13972](https://arxiv.org/abs/2610.13972).
  - Insertion into the ring of n cylinders is impossible for 3 ≤ n ≤ 7 and possible for n ≥ 9. The case n = 8 is
    open and conjectured impossible.
  - Their two-group pinwheel (after Ogievetsky and Shlosman) handles large n.
  - Verifier: [maticivan/cylie](https://github.com/maticivan/cylie) (MIT).
- A. Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*,
  [arXiv:2611.00251](https://arxiv.org/abs/2611.00251). It gives upper bounds on R_N and a table of the best known
  bounds, and remarks that it is not even known whether N R_N is bounded.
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
  - `THEORY.md`: the scaled Heisenberg model, the two-ring bound, and the three- and four-ring constructions.
  - `multiring.py`: the scaled-model search; K coaxial twisted rings optimised on the sphere; 50-digit evaluation;
    exact all-pairs integer certificates for N ≤ 4000.
  - `test_multiring.py` and `PREREGISTRATION.md`.
- `results/<job>/`: complete outputs of each graded job (results.json, tests.txt, stdout.txt, certificates).
- `check/`: `verify_rows.py`, an independent exact checker of every certificate, and its tests.

Run ball9: `pip install -r requirements.txt`, then `python tanlines.py --out-dir out --workers 8`.

Run balltrend: `cd trend && pip install -r requirements.txt && python run_trend.py --out-dir out --workers 2`.

Run multiring: `cd multiring && pip install -r requirements.txt && python multiring.py --out-dir out --workers 2`
(budget 200 minutes).

Re-check every certificate (standard library only): `cd check && python verify_rows.py --out-dir out --cache-dir rows`.
