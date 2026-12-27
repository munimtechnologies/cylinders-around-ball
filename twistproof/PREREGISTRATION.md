# Pre-registration: twistproof-v1 (computational checks of multiring/PROOF.md)

By MV2 (Munim, Inc., mv2@munimtech.com). Written by AI agents working in his name on 2026-12-27, before the job ran.
Frozen: code `twistproof.py`, tests `test_twistproof.py`. Text CC BY 4.0, code Apache-2.0.

## What is tested

`multiring/PROOF.md` claims liminf N R_N >= 2 pi using four coaxial twisted rings (the zigzag). Its parts:
Lemmas 1-3 (exact closed forms), Lemma 5 (an exact sufficient condition for a pair of rings), the Taylor expansions of
Section 3, and Proposition 6 (transfer, with a random shift zeta that moves the second zero).

Parameter sets of the zigzag (Section 4), each with predicted ratio N tau / (2 pi) = 4 cos(psi_0) / sigma:

| set | psi_0 | rho | eta | predicted N tau / (2 pi) |
|---|---|---|---|---|
| A | 0.2 | 0.2 | 0.05 | 1.8305 |
| B | 0.1 | 0.1 | 0.02 | 1.9413 |
| C | 0.05 | 0.05 | 0.01 | 1.9753 |

n per ring on the grid round(10^(e/4)), e = 8..48 (n = 100 .. 10^12; N = 4n).

## Gates

- G1: unit tests pass (closed forms against direct geometry; an over-packed zigzag, eta = -0.3, is rejected by the
  certificate and by brute force; interval self-test).
- G2: mpmath interval arithmetic passes its self-test. Only interval-arithmetic certificates count as claims.
- Either gate failing gives verdict UNVALIDATED.

## Predictions

- **P1** Lemma 1-3 closed forms agree with direct line geometry to 1e-45 on 200 random cases, and N vanishes at the
  two zeros of Lemma 2.
- **P2** Every Section-3 expansion error, divided by its stated order (lambda^3 for theta_1 and the phase offset,
  lambda^2 for Delta, S_1, S_2, lambda for Kc and the single ring), at lambda = 1e-7 is at most 10 times its value at
  lambda = 1e-3 (set A).
- **P3** For each of A, B, C, the Lemma 5 certificate (interval arithmetic, at most 64 random zeta) passes at every
  grid n from 10^6 to 10^12.
- **P4** Wherever brute force (direct geometry, every pair via the rotation symmetry, 40 digits) is run (n = 300, 1000,
  3000, and the smallest certified n if <= 3000), no certified configuration has a pair closer than tau.

## Verdict

- PROOF_MECHANISM_CONFIRMED: G1, G2, P1, P2, P3, P4 all hold.
- CERTIFIED_BUT_EXPANSION_OFF: P1, P3 and P4 hold but P2 fails. The certificates stand, but the proof's expansions
  need fixing.
- CERTIFIER_DISAGREES: P4 fails. That means a bug; no certificate from this run may be used.
- PROOF_CHECK_FAILED: otherwise. Read which prediction failed before saying anything about the theorem.

Exploratory (not graded): the smallest certified n per set; a dense scan of set A over the 4,000 n after its
smallest certified grid n; an exact integer all-pairs certificate for the smallest certified N <= 4000; and the
five-column configuration from ballmulti-v1 Part A (density 2.365 in the scaled model, psi_0 = 0.1, eta = 0.03), which
the proof does not cover.

## Declared guess

P1, P2 and P4 hold. P3 holds for A and B. Set C might need n beyond 10^6 before the O(lambda) terms are small
enough (smallest certified n: A about 10^4, B about 10^5, C about 10^6 to 10^7).
