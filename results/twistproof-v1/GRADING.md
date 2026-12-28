# Grading: twistproof-v1 (2026-12-28)

By MV2 (Munim, Inc., mv2@munimtech.com). Graded by AI agents working in his name against
`twistproof/PREREGISTRATION.md`, which was frozen before the run. No human expert has checked this. Text CC BY 4.0.

The job ran on 2026-12-27 from 18:36 to 18:41 UTC (python 3.12.15, mpmath 1.4.1, 60 digits).

## Verdict: UNVALIDATED

The job graded itself `UNVALIDATED`, and that verdict stands. Both gates failed for one reason: mpmath 1.4.1 has no
`iv.atan` (`AttributeError: 'MPIntervalContext' object has no attribute 'atan'`). The interval self-test therefore
crashed (G2), its unit test failed (G1, 9 of 10 tests passed), and **no interval-arithmetic certificate was
attempted**. The pre-registration counts only interval certificates as claims, so this run gives no certified claim.

## The predictions, read anyway

| | Prediction | Result |
|---|---|---|
| P1 | Lemma 1-3 closed forms match direct geometry to 1e-45 | **Held.** Worst errors: N 6e-61, zeros 2e-61, factorisation 1e-60, S 3e-60, single ring 4e-60. |
| P2 | Section-3 expansion errors shrink at the stated orders | **Held.** Every normalised error at lambda = 1e-7 is at most 1.04 times its value at 1e-3 (for example Delta 51.0 vs 51.8, S_2 25.37 vs 25.37; the single-ring term falls from 0.246 to 0.094) (`expansions.json`). |
| P3 | Interval certificates for A, B, C at every grid n from 10^6 to 10^12 | **Failed.** No interval certificates exist. In plain 60-digit arithmetic, A and B certify at every grid n from 10^6 to 10^12 and C at every grid n from 1,778,279 to 10^12, but **C does not certify at n = 10^6** (65 shifts tried). The declared guess had flagged this ("C might need n beyond 10^6"). |
| P4 | Brute force never contradicts a certificate | **Held, but tested nothing.** Brute force ran only at n = 300, 1000 and 3000, where no configuration was certified (smallest certified n: A 17,783, B 316,228, C 1,778,279). |

In 60-digit arithmetic every certified n gives exactly the predicted ratio N tau / (2 pi): A 1.83054, B 1.94131,
C 1.97526. The ratio N R_N / pi (R = tau/(2 - tau)) approaches it from above, e.g. C at N = 4 x 10^12: 1.9752558.
A dense scan of set A over n = 17,783..20,000 (16 shifts each) certified 2,177 of 2,218 n. The 41 failures all lie
below 18,671, so the threshold is soft.

## Problems found while grading

1. **The interval arctangent is missing** (above). v2 encloses atan with a verified sin/cos sign test.
2. **The lattice step was a rounded float.** The certificate used `delta = 2 pi / n` computed in 60-digit floating point, even in interval mode. The rounding error is far below every margin, but it is not rigorous. v2 uses the interval 2 pi / n.
3. **P4 was vacuous.** v2 brute-forces an interval-certified configuration and adds direct scans around both zeros of every pair of every certified configuration.
4. **PROOF.md is wrong about five columns.** It says the five-column configuration of ballmulti-v1 Part A fails the union-bound condition (iii) of Proposition 6. The job's own model report (`explore_K5`) shows that after rescaling to minimum distance 1.03 the union bound is **0.862 < 1**, and conditions (i)-(iii) all hold. The configuration certified in 60-digit arithmetic at N = 5 x 10^8 and 5 x 10^10 with N tau / (2 pi) = 2.2847 (it did not certify at N = 5 x 10^6 with 257 shifts). If Proposition 6 is right, letting psi_0 and eta go to 0 gives liminf N R_N >= 2.365 pi. This is not claimed; it depends on exactly the second-window step that MV2 asked to have attacked. By hand, the six-column Part A configuration also has union bound about 0.92 at eta = 0.03 (density 2.27 before scaling).

## What this means for the proof draft

Nothing in v1 contradicts the draft. The closed forms and expansions check out to many digits. The construction
certifies, in 60-digit arithmetic, at every tested size from about 10^4 to 4 x 10^12, at exactly the predicted
density, and brute force agrees wherever it ran. Under its own rules, though, **the proof mechanism is not
confirmed**, and MV2's order (have a second agent try to break the proof once the mechanism is confirmed) waits for
twistproof-v2. v2 is pre-registered in `twistproof/v2/PREREGISTRATION.md`. It also tests the second-window law
directly for five and six rings (P6), which is where Proposition 6 would break if it is wrong.

## Files

`results.json` (all grids, P1, P2, P4, dense scan, five-column run), `expansions.json`, `tests.txt`, `stdout.txt`.
The 84 per-n parameter files of v1 (`certs/`) are not committed. They were certified only in floating point, so they
are not claims, and v2 regenerates them with interval certificates.
