# cylinders-around-ball

How large can N equal, non-overlapping cylinders touching a unit ball be? Can a ninth cylinder be inserted into
the ring of eight? As N grows, does the best gain over the parallel ring grow, and can several twisted rings beat
the ring by a constant factor?

By MV2 (Munim, Inc., mv2@munimtech.com). The work is carried out with AI agents; no human expert has checked it.
Code Apache-2.0, text and data CC BY 4.0.

## Status

| Study | What it asks | Status |
|---|---|---|
| **ball9** | N = 5..12, and the n = 8 insertion question | Pre-registered 2026-12-15. See [PREREGISTRATION.md](PREREGISTRATION.md). |
| **balltrend** | N = 13..24: certified lower bounds, and whether the gain over the ring grows with N | Pre-registered 2026-12-15. See [trend/PREREGISTRATION.md](trend/PREREGISTRATION.md). |
| **multiring** | Large N: do three or four coaxial twisted rings beat the ring by a constant factor, as a hand derivation predicts? | Pre-registered 2026-12-16. See [multiring/THEORY.md](multiring/THEORY.md) and [multiring/PREREGISTRATION.md](multiring/PREREGISTRATION.md). |

The hand derivation behind multiring says the prize could reach N R_N -> 2 pi instead of pi. Results will be added
under `results/` once each study is graded by its frozen rules. Nothing here is a claim until then.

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
  - O. Ogievetsky and S. Shlosman: N = 6, the deformed even rings, and the configurations C_m.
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

Run ball9: `pip install -r requirements.txt`, then `python tanlines.py --out-dir out --workers 8`.

Run balltrend: `cd trend && pip install -r requirements.txt && python run_trend.py --out-dir out --workers 2`.

Run multiring: `cd multiring && pip install -r requirements.txt && python multiring.py --out-dir out --workers 2`
(budget 200 minutes).
