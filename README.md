# cylinders-around-ball

How large can N equal, non-overlapping cylinders touching a unit ball be, and can a ninth cylinder be inserted
into the ring of eight?

By MV2 (Munim, Inc., mv2@munimtech.com). The work is carried out with AI agents; no human expert has checked it.
Code Apache-2.0, text and data CC BY 4.0.

## Status

**Pre-registered 2026-12-15, not yet run.** See [PREREGISTRATION.md](PREREGISTRATION.md). There is no result yet.

## Background (credit)

- I. Matić, R. Radoičić, A. Spomer, *Insertion and expansion of cylinders around the unit ball*,
  [arXiv:2610.13972](https://arxiv.org/abs/2610.13972); verifier [maticivan/cylie](https://github.com/maticivan/cylie) (MIT).
  Insertion into the ring of n cylinders is impossible for 3 ≤ n ≤ 7 and possible for n ≥ 9; n = 8 is open and
  conjectured impossible.
- A. Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*,
  [arXiv:2611.00251](https://arxiv.org/abs/2611.00251): upper bounds on R_N and a table of the best known bounds.
- I. Matić, R. Radoičić, *A computer-assisted proof of Kuperberg's six-cylinder conjecture*, arXiv:2607.24691.
- M. Firsching (numerical constructions for N = 5, 7), O. Ogievetsky and S. Shlosman (N = 6 and the deformed
  even rings), A. Heppes and L. Szabó, P. Braß and C. Wenk, O. Yardımcı (earlier bounds).

## What is here

- `tanlines.py`: the search (lines tangent to the unit sphere with large pairwise distances) and the exact
  rational certificate, written in the row format of Section 6 of arXiv:2610.13972.
- `test_tanlines.py`: unit tests (exact distances on hand cases, float against brute force, the proven bounds for
  three and four lines, the grading rules).
- `PREREGISTRATION.md`: gates and verdicts, frozen before the first run.

Run: `pip install -r requirements.txt`, then `python tanlines.py --out-dir out --workers 8` (about 3.2 hours).
