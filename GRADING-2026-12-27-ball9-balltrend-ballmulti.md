# Grading of ball9-v1, balltrend-v1 and ballmulti-v1 (2026-12-27)

By MV2 (Munim, Inc., mv2@munimtech.com). Graded by AI agents working in his name, by the frozen rules in
[PREREGISTRATION.md](PREREGISTRATION.md), [trend/PREREGISTRATION.md](trend/PREREGISTRATION.md) and
[multiring/PREREGISTRATION.md](multiring/PREREGISTRATION.md). **No human expert has checked any of this.** Text
CC BY 4.0.

The three jobs ran on 16-17 December 2026 in sealed containers (python:3.12, numpy 2.5.5, scipy 1.18.1, mpmath
1.4.1) and are graded here for the first time. Their complete outputs are under `results/<job>/`. Each verdict below
is the one the frozen `grade()` function printed; this note checks it by hand against the frozen text.

**What is claimed:** only exact certificates. Each file of integer rows `A B C E V0 V1 V2` (the format of Section 6
of [arXiv:2610.13972](https://arxiv.org/abs/2610.13972)) lists N lines tangent to the unit sphere. Every pair of
lines was checked in exact integer arithmetic to be at distance at least tau, so N cylinders of radius
R = tau/(2 - tau) touch the unit ball without overlapping, and R_N >= R. A second, separately written exact
checker (`check/verify_rows.py`, job ballcheck-v1) is queued to re-verify every certificate from the files in this
repository; until it reports, each certificate has been verified by one program only.

## ball9-v1: can a ninth cylinder join the ring of eight?

- Ran on the Blade, 2026-12-17 07:52-11:22 UTC, exit 0. Gates: G1 (unit tests) pass; G2 (search power) pass:
  N = 5: 1.452899416 >= 1.4528; N = 6: 1.093070310 >= 1.0930; N = 7: 0.846934683 >= 0.8469; N = 8:
  0.706674467 >= 0.6714; N = 10: m >= r_9 reached. G3 (soundness, every radius below the proven upper bound) pass.
- **Verdict: NINE_NOT_FOUND** (as the pre-registration expected). The best certified nine-line configuration gives
  R_9 >= 0.611963064, short of omega_8 = 0.6199144 by 0.0079513 (1.3%). It came from 182,847 starts; the best value
  was found again 23,200 times (within 2e-6), so it looks like a robust optimum of this search. This is evidence,
  not proof, that the ring of eight cannot take a ninth cylinder, in line with the conjecture of Matić, Radoičić
  and Spomer.
- **New certified lower bounds** (exceeding the lower bound in Glazyrin's Table 1,
  [arXiv:2611.00251](https://arxiv.org/abs/2611.00251), by more than 1e-5):

| N | certified R_N >= | published lower bound | gain |
|---|---|---|---|
| 8 | 0.706674467 | 0.67149 | +5.2% |
| 9 | 0.611963064 | 0.519803 | +17.7% |
| 10 | 0.545153895 | 0.519803 | +4.9% |
| 11 | 0.494428475 | 0.447213 | +10.6% |
| 12 | 0.462475210 | 0.392239 | +17.9% |

  N = 5, 6, 7 reproduce the published constructions (Firsching; Ogievetsky-Shlosman) and are not records.
  For N = 12 we also checked Ogievetsky and Shlosman's octahedral compound of 12 cylinders
  ([arXiv:1904.02043](https://arxiv.org/abs/1904.02043)), r ≈ 0.3492: below both the table value and ours.

## balltrend-v1: N = 13..24, and does the gain over the ring grow?

- Ran on the Blade, 2026-12-16 11:03-15:26 UTC, exit 0. G1, G2 (N = 6: 1.093070322 >= 1.0930; N = 8:
  0.706674468 >= 0.6714) and G3 pass.
- **P1 (at least 9 of 12 records): holds, 12 of 12.**
- **Verdict: TREND_GROWING.** Spearman rho(N, g_N) = 0.993; mean gain of N = 13..16 = 0.2233, of N = 21..24 =
  0.3248 (difference 0.1015, threshold 0.01). Our declared guess (FLAT, gains 0.05-0.10) was wrong: the gains are
  0.19-0.34 and rise almost monotonically. As the pre-registration says, GROWING is evidence, not proof, about the
  true R_N; the search can only underestimate.

| N | certified R_N >= | published lower bound | source of the certificate |
|---|---|---|---|
| 13 | 0.397590609 | 0.349198 | search |
| 14 | 0.367514418 | 0.314605 | search |
| 15 | 0.351357506 | 0.286208 | 16 minus one line, re-polished |
| 16 | 0.321233056 | 0.262485 | 17 minus one line, re-polished |
| 17 | 0.302641435 | 0.242375 | 18 minus one line, re-polished |
| 18 | 0.285846867 | 0.225114 | search |
| 19 | 0.267944927 | 0.210138 | search |
| 20 | 0.258224133 | 0.197023 | search |
| 21 | 0.243882335 | 0.185444 | search |
| 22 | 0.231461180 | 0.175146 | search |
| 23 | 0.219912098 | 0.165928 | 24 minus one line, re-polished |
| 24 | 0.211789474 | 0.157630 | search |

  (Published bounds: Glazyrin's Table 1 for N <= 19, rounded down to 6 decimals; p_{N-1} rounded down for N >= 20.)

## ballmulti-v1: do several twisted rings beat the ring by a constant factor?

- Ran on the Blade, 2026-12-17 00:12-01:03 UTC, exit 0 (38 minutes of the 200-minute budget).
- Validity: G1 (19 unit tests) pass; every G0 control passes (ring at 50 digits to 7e-51; twisted ring closed form
  to 1.3e-51; the certifier accepts the rationalised twisted ring at (1 - 1e-8) of its minimum and rejects it at
  (1 + 1e-6)); every Part B entry agrees between float and 50 digits to 1e-7; no Part B errors. **Valid.**
- Local-model check: the scaled Heisenberg distance formula of THEORY.md matches the true distance of line pairs at
  tau = 1e-8 to a relative 4.96e-4 (convention -1+1; the two wrong-sign conventions are off by 10-2200%). The
  formula holds.
- **P1 holds.** Best scaled densities: K = 2: 1.000000 (the proved ceiling); K = 3: 1.4997; K = 4: 1.9987.
- **P2 holds.** Best certified N tau/(2 pi) for K in {3, 4} at its largest certified N: 1.4628 (K = 3, N = 2400);
  every certified configuration with K >= 3 and n >= 200 beats the best published lower bound.
- **P3 holds.** K = 2 at N = 3200: 1.0324 (<= 1.05): two rings give no constant gain, as proved by hand.
- **P4 fails.** K = 4 ratios over n = 50..1600: 1.545, 1.604, 1.720, 1.484, 1.351, 1.654 (Spearman -0.086). The
  K = 4 optimisation did not converge consistently at large n within its time budget; the theory predicts a rise
  towards 2.
- **Verdict: MULTIRING_BEATS_RING.**
- Exploratory (not graded): five rings did best. Part A densities at span 16: K = 5: 2.365, 6: 2.273, 7: 2.129,
  8: 1.938, so the density passes 2 but does not keep growing with K in this search; this gives no evidence either
  way on whether N R_N is bounded. In Part B, five rings were certified at N = 4000 with N tau/(2 pi) = 1.9911,
  i.e. **R_4000 >= 0.001566226425497, which is N R_N / pi = 1.9942 and 1.9916 times the best published lower
  bound** (the pinwheel, p_3998 = 0.000786409). Uncertified (50 digits only): N = 8000, ratio 2.0106.

Certified ratios N R_N / pi (the ring tends to 1):

| N | K = 2 | K = 3 | K = 4 | K = 5 |
|---|---|---|---|---|
| 100-250 | 1.0906 (100) | 1.4549 (150) | 1.5838 (200) | 1.4241 (250) |
| 200-500 | 1.0723 (200) | 1.4351 (300) | 1.6242 (400) | 1.6978 (500) |
| 400-1000 | 1.0508 (400) | 1.4283 (600) | 1.7313 (800) | 1.6853 (1000) |
| 800-2000 | 1.0225 (800) | 1.4405 (1200) | 1.4879 (1600) | 1.8631 (2000) |
| 1600-4000 | 1.0147 (1600) | 1.4656 (2400) | 1.3530 (3200) | 1.9942 (4000) |
| 3200 | 1.0334 (3200) | | | |

Because deleting cylinders keeps a packing valid (R_N >= R_{N+1}), the N = 4000 certificate also gives
R_N >= 0.001566226425497 for every N < 4000; for example N R_N / pi >= 1.595 at N = 3200, above the four-ring
certificate there.

**What this does and does not say.** These are certified lower bounds at finite N up to 4000, about twice the best
published lower bounds for N in the thousands. They do not prove liminf N R_N >= 2 pi (that remains the hand
derivation in multiring/THEORY.md, without error terms), and they say nothing about whether N R_N is bounded
(Glazyrin's question). No upper bound is claimed anywhere.

## Prior-work check (2026-12-27)

arXiv listing and API search for cylinders tangent to a ball or sphere (newest first): no new paper since
arXiv:2611.00251 (v1, 30 Oct 2026, still the only version) and arXiv:2610.13972 (v2, 14 Oct 2026, still current).
Web searches for constructions of many cylinders around a ball found Ogievetsky-Shlosman's Platonic compounds
(N = 12: r ≈ 0.3492; N = 30: r ≈ 0.1156, below the ring) and nothing that beats the ring by a constant factor for
large N, or that beats the bounds above for N = 8..24.

## Next

1. ballcheck-v1: independent exact re-check of all 41 certificates (queued).
2. Send the authors (Glazyrin; Matić, Radoičić, Spomer; Ogievetsky, Shlosman) the certificates, after MV2 and
   Sheehan approve the message.
3. A rigorous proof of a constant-factor gain (explicit error terms for the four-ring zigzag), and a faster
   certifier (symmetry plus interval arithmetic) for N in the tens of thousands.
