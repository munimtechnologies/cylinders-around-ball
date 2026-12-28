# Pre-registration: twistproof-v2 (checks of multiring/PROOF.md, and an attempt to break its second-window step)

By MV2 (Munim, Inc., mv2@munimtech.com). Written by AI agents working in his name on 2026-12-28, before the job ran.
Frozen: code `twistproof.py`, tests `test_twistproof.py` (this folder). Text CC BY 4.0, code Apache-2.0.

## Why a v2

twistproof-v1 was graded **UNVALIDATED** (`results/twistproof-v1/GRADING.md`): mpmath 1.4.1 has no `iv.atan`, so no
interval certificate ran. Its plain 60-digit results agreed with the proof draft everywhere (P1, P2 held; set A
certified from n = 17,783, B from 316,228, C from 1,778,279 up to 10^12, at exactly the predicted ratios). Grading
also found three weaknesses, which v2 fixes:

1. **Interval arctangent:** v2 encloses atan by a verified interval (a sin/cos sign test in interval arithmetic).
2. **Exact lattice step:** the certificate uses the interval 2 pi / n as the lattice step, not a rounded float.
3. **P4 was vacuous:** v1 ran brute force only at n = 300, 1000 and 3000, where nothing was certified. v2 runs it on
   an interval-certified configuration and adds direct-geometry scans around both zeros of every certified
   configuration (P5).

The grading also found that PROOF.md's remark is wrong: it says the five-column configuration of ballmulti-v1 Part A
fails the union-bound condition (iii). After the rescaling to minimum distance 1 + eta, its union bound is 0.862 (v1,
`explore_K5`). That configuration was certified in 60-digit arithmetic at N = 5 x 10^8 and 5 x 10^10 with
N tau / (2 pi) = 2.285. If Proposition 6 is right, it gives liminf N R_N >= 2.365 pi, not just 2 pi. That makes the
second-window step for five and more rings the place to try to break the proof (MV2's order of 2026-12-28). P6 does
that by computation. A separate reader is to try to break the argument itself once this job confirms the mechanism.

The P3 range (10^7 and above) was chosen after seeing v1's 60-digit thresholds, and we say so here. P4 to P6 are new
tests that nothing has run before.

## Parameter sets

Zigzag (PROOF.md Section 4), predicted N tau / (2 pi) = 4 cos(psi_0) / sigma: A (psi_0 .2, rho .2, eta .05) 1.8305;
B (.1, .1, .02) 1.9413; C (.05, .05, .01) 1.9753. Grid n = round(10^(e/4)), e = 8..48.

Many-ring configurations (ballmulti-v1 `results.json`, partA, span_max 16, rescaled to minimum distance 1 + eta):
K5 (eta .03, psi_0 .1; union bound 0.862, N tau / (2 pi) = 2.2847); K6 (eta .03, psi_0 .1; union bound about 0.92
by hand); K5b (K5 at eta .01, psi_0 .05). Control K2: X = (0, 1), Y = (0, 1.5), sigma = 4, r = sigma / 2, so the
second window covers a fraction 0.75 of the lattice.

## Gates

- G1: unit tests pass. They cover the closed forms, interval zeros enclosing the 60-digit zeros, the over-packed
  zigzag rejected in both arithmetics and by brute force and by the near-zero scan, interval and 60-digit agreement on
  set A at n = 10^6, the K5 model matching v1, and parallel brute force equal to serial.
- G2: the interval self-test passes (atan encloses at 5 points, 4 atan(1) encloses pi, sin encloses, 2 pi / 7 encloses).
- Either gate failing gives verdict UNVALIDATED.

## Predictions

- **P1:** the closed forms of Lemmas 1-3 match direct geometry to 1e-45 (200 random cases).
- **P2:** every Section-3 expansion error, divided by its stated order, at lambda = 1e-7 is at most 10 times its value
  at lambda = 1e-3. This must hold for zigzag A and for K5.
- **P3:** for A, B and C, an interval-arithmetic Lemma-5 certificate (at most 64 random zeta after zeta = 0) passes at
  every grid n from 10^7 to 10^12.
- **P4:** brute force (direct geometry at 40 digits, every pair via the rotation symmetry) runs on at least one
  interval-certified configuration: set A at its smallest certified n if that is at most 60,000, and B at its
  smallest if at most 400,000 and time allows. No such run finds a pair closer than tau.
- **P5:** for every interval-certified configuration (all of P3 and P6), direct geometry at every lattice point within
  60 steps of both zeros of every pair, and at the first 3 neighbours within each ring, gives distance >= tau.
- **P6, the second-window law (the attempt to break Proposition 6):** at n = 10^10 (Z = 400 random zeta) and n = 10^12
  (Z = 200), for K5 and K6:
  - **P6a:** for every pair, the frequency with which Lemma 5 (c) fails at the second zero is at most
    p + 4 sqrt(p(1 - p)/Z) + 0.01, where p = 2 |dY/dX| / sigma is the probability that Proposition 6's union bound
    charges to that pair. For configurations whose model satisfies Proposition 6, (c) never fails at the main zero.
  - **P6b:** the fraction of zeta that certify is at least 1 - sum p - 0.05.
  - **P6c:** interval certificates exist for K5, K6 and K5b at n = 10^10 and n = 10^12.
  - **P6d:** for the K2 control, the second-window failure frequency is within the same band of 0.75 on both sides.
    This shows the test can see a window.
  - **P6f:** the K5 and K6 models satisfy (i)-(iii) of Proposition 6.
  - Reported, not graded: the two-sided version of P6a for K5 and K6.

## Verdict

- UNVALIDATED: G1 or G2 fails.
- CERTIFIER_DISAGREES: P4 or P5 fails, so there is a bug. No certificate from this run may be used.
- **PROP6_BROKEN:** P6a fails. Some pair fails at its second zero more often than the union bound allows, or at its
  main zero at all. Proposition 6's proof is then wrong as written, for five or more rings at least.
- PROOF_MECHANISM_CONFIRMED: G1, G2 and P1-P6 (P6a, b, c, d, f) all hold.
- CERTIFIED_BUT_EXPANSION_OFF: everything holds except P2.
- PROOF_CHECK_FAILED: anything else. Read which prediction failed before saying anything.

## Declared guess

Everything holds. Frequencies in P6 sit near p, since the windows are exact at this n. K6 has the largest single p
(pair (1,4), about 0.31). If anything fails, the most likely candidates are P6c for K5b at 10^10 (only a 1% margin in
the main windows) and the B brute force for running out of time (it would be skipped, not failed, as long as A ran).

## What a pass would and would not mean

A pass means the proof's mechanism holds numerically wherever it was tested, including the five- and six-ring
second windows. It is not a proof. The argument still needs a human reader, and a separate agent will be asked to
break PROOF.md (Section 3 and Proposition 6). If both pass, PROOF.md can be extended to liminf N R_N >= 2.365 pi
using K5. Nothing here says whether N R_N is bounded.
