# balltrend: certified lower bounds on R_N for N = 13..24, and does the gain over the ring grow? (pre-registration)

Frozen 2026-12-15 by MV2 (Munim, Inc.), before any of this code has run. Text CC BY 4.0, code Apache-2.0.
Written with AI agents; no human expert has checked it.

## The question

R_N is the largest radius of N equal, non-overlapping infinite cylinders that all touch a unit ball. The exact
value is unknown for every N ≥ 5. Glazyrin ([arXiv:2611.00251](https://arxiv.org/abs/2611.00251), Table 1) lists
the best known bounds up to N = 19. For every N ≥ 10 the lower bound is only R_N ≥ p_{N−1}, the parallel ring of
N − 1 cylinders with one more inserted (Matić, Radoičić, Spomer, [arXiv:2610.13972](https://arxiv.org/abs/2610.13972)),
where p_n = sin(π/n)/(1 − sin(π/n)). Nobody seems to have optimised these configurations numerically. Glazyrin
also writes: "It is not even known whether N R_N is bounded." The ring gives N·p_N → π. His upper bound is
O(N^(−2/3)).

We ask two things:
1. **Records.** Can exact certificates beat p_{N−1} for N = 13..24?
2. **Trend.** In this range, does the best gain over the ring grow with N, stay flat, or shrink?

## What runs

`run_trend.py` downloads `tanlines.py` and `test_tanlines.py` of the ball9 study at commit
`b567b5b856474c212a550b2a5ec56dbc31650828` of this repository and uses them unchanged, recording their sha256. It
runs with seed 20261216 and 2 worker processes. Schedule, N : seconds: `6:900, 8:1200`, then `N:1100` for each
N = 13..24.

1. **Search and certificates.** These come from ball9's `study()`: multi-start SLSQP max-min of the smallest
   squared distance between N lines tangent to the unit sphere, polishing of the three best, and exact rational
   certificates in the row format `A B C E V0 V1 V2` of Section 6 of arXiv:2610.13972. There is one addition, a
   warm start: the certified (N − 1)-line result plus one random line, locally optimised. Six such starts go into
   the pool of best configurations, and their time counts against the budget.
2. **Downward pass.** Deleting a line keeps every distance, so R_N ≥ R_{N+1}. Going from N = 24 down to 13, the
   final certificate for N is the best of three: (a) the search certificate, (b) the (N + 1) final certificate
   with its best line deleted, recomputed exactly, and (c) that deletion re-optimised and certified again.
3. **Trend statistic.** For each final certificate with minimum squared distance m, let τ = the certified rational
   lower bound on √m. Define t_N = N·τ/(2π). The ring has t_ring(N) = N·sin(π/N)/π, which tends to 1. The gain is
   g_N = t_N / t_ring(N) − 1. Since R ≈ τ/2 for small τ, N·R_N grows exactly when t_N grows.

## Gates and verdicts (frozen in `grade()`)

- **G1**: ball9's unit tests and this driver's unit tests pass (run first, inside the job).
- **G3 (soundness)**: every certificate re-verifies exactly, and float and exact values agree as in ball9. Every
  certified radius is below a proven upper bound: Glazyrin's Table 1 (N = 13: 0.483, 14: 0.448, 15: 0.418,
  16: 0.392, 17: 0.370, 18: 0.350, 19: 0.3327; N = 6: 1203/845; N = 8: 14558721/18995711). For N ≥ 20 the bound
  is 0.3327, because R_N ≤ R_19.
- **G2 (search control, matched to this method)**: from scratch with 2 workers, the certified radius must reach
  1.0930 for N = 6 (Ogievetsky–Shlosman, (3+√33)/8) and 0.6714 for N = 8 (Glazyrin's evaluation of their
  family). These are the same thresholds as ball9.
- **UNVALIDATED_BUG**: G1 or G3 fails. Nothing is claimed.
- **UNVALIDATED_SEARCH**: G2 fails. The records still stand, being exact, but the trend is not graded.
- **TREND_GROWING / TREND_FLAT / TREND_SHRINKING / TREND_INSUFFICIENT**: all gates pass. The category is computed
  over the final certificates for N = 13..24 (at least 8 needed). GROWING: Spearman ρ(N, g_N) ≥ 0.6 and the mean
  gain of the last four N exceeds that of the first four by ≥ 0.01. SHRINKING: ρ ≤ −0.6 and the difference is
  ≤ −0.01. FLAT: anything else.

**Records.** If G1 and G3 pass, every final certified radius that beats the published lower bound by more than
1e-5 is a new lower bound on R_N. The published bound is Glazyrin's Table 1 for N ≤ 19 and p_{N−1} rounded down
to 6 decimals for N = 20..24. Anyone can check each one from the integer rows in `final/cyl_ball_N<N>.txt`.

## Predictions and reading, declared before running

- **P1** (graded): at least 9 of the 12 values N = 13..24 give a record. Our reason: the ring-plus-one bound has
  never been optimised, and for N = 5..8 the published optima beat the ring by about 1–6% in t.
- A trend guess, which is **not a gate**: FLAT, with gains of about 0.05–0.10. For comparison, the ring-plus-one
  construction alone gives g_N = sin(π/(N−1))/sin(π/N) − 1, which shrinks like 1/N, so a SHRINKING verdict close
  to that curve would mean the search found little beyond the known construction.
- How to read it: lower bounds can only underestimate R_N. GROWING is evidence, not proof, that the best gain over
  the ring rises with N in this range. FLAT or SHRINKING may only mean the search gets weaker as N grows, and says
  nothing about whether N·R_N is bounded. No result here is an upper bound.
- Any change after a run becomes balltrend-v2, with a note of what changed and why.

## Prior work searched (2026-12-15)

- arXiv:2611.00251 v1 (Table 1 to N = 19; lower bounds for N ≥ 10 = p_{N−1}; "It is not even known whether N R_N
  is bounded").
- arXiv:2610.13972 v2 (no v3; R_N ≥ p_{N−1}; Firsching's numerical expansions for 5, 6, 7).
- Web searches for numerical cylinder-around-ball optima for N ≥ 9 (Firsching's 2015 thesis as cited by
  Yardimci's 2019 Auburn dissertation: numerics for N ≤ 7 and upper bounds for N ≤ 11).
- arXiv:2607.24691 (Kuperberg six-cylinder proof).

We found no published optimised configuration for any N ≥ 9.
