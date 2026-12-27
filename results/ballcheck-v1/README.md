# ballcheck-v1: independent exact re-check of all 41 certificates

Ran 2026-12-27 14:34-14:46 UTC on the Dell (python:3.12, standard library only, 4 workers), exit 0, 7.3 minutes.
The checker `check/verify_rows.py` downloaded every certificate file from this repository (raw.githubusercontent,
branch main) and checked every pair of lines in exact integer arithmetic. It shares no code with the searches.

- **Status: ALL_CONFIRMED.** 41 of 41 files pass: ball9 N = 5..12 (8 files), balltrend N = 13..24 (12 files) and
  ballmulti (21 files, K = 2..5, N = 100..4000, up to 7,998,000 pairs per file). 0 failing pairs, 0 bad rows. The
  unit tests passed.
- Controls: for every file with N <= 500, the claimed radius times 1.000001 was rejected (`control_inflated_claim_fails`).
- `check.json` lists each file's SHA-256, pair count, exact minimum squared distance (as a fraction, for N <= 24),
  and the radius that minimum implies.

Made with AI agents for MV2, Munim, Inc. No human expert has checked it. Data CC BY 4.0.
