# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Unit tests for tanlines.py (run first inside the job; gate G1)."""
import math
import unittest
from fractions import Fraction

import numpy as np

import tanlines as T


def brute_d2(p1, v1, p2, v2):
    """Independent line-line squared distance: least squares over the two line parameters."""
    M = np.stack([v1, -v2], axis=1)
    rhs = p2 - p1
    sol = np.linalg.lstsq(M, rhs, rcond=None)[0]
    r = M @ sol - rhs
    return float(r @ r)


class TestExact(unittest.TestCase):
    def test_hand_pairs(self):
        # x = 1, y = 0 (direction z) and y = 1, z = 0 (direction x): distance 1
        self.assertEqual(T.exact_pair_d2([1, 0, 0, 1, 0, 0, 1], [0, 1, 0, 1, 1, 0, 0]), Fraction(1))
        # z = 1 direction x, z = -1 direction y: distance 2
        self.assertEqual(T.exact_pair_d2([0, 0, 1, 1, 1, 0, 0], [0, 0, -1, 1, 0, 1, 0]), Fraction(4))
        # parallel: through (1,0,0) and (0,0,1), both direction y: distance sqrt 2
        self.assertEqual(T.exact_pair_d2([1, 0, 0, 1, 0, 1, 0], [0, 0, 1, 1, 0, 1, 0]), Fraction(2))
        # scaling a direction or a point representation changes nothing
        self.assertEqual(T.exact_pair_d2([3, 0, 0, 3, 0, 0, 7], [0, 2, 0, 2, -5, 0, 0]), Fraction(1))

    def test_ring_of_four(self):
        rows = [[1, 0, 0, 1, 0, 0, 1], [0, 1, 0, 1, 0, 0, 1], [-1, 0, 0, 1, 0, 0, 1], [0, -1, 0, 1, 0, 0, 1]]
        ok, m, arg = T.exact_min_d2(rows)
        self.assertTrue(ok)
        self.assertEqual(m, Fraction(2))
        R = T.radius_lower(m)
        self.assertLess(R, Fraction("2.41421357"))
        self.assertGreater(R, Fraction("2.41421356"))

    def test_invalid_rows(self):
        self.assertFalse(T.exact_min_d2([[1, 0, 0, 2, 0, 0, 1], [0, 1, 0, 1, 0, 0, 1]])[0])   # not on sphere
        self.assertFalse(T.exact_min_d2([[1, 0, 0, 1, 1, 0, 0], [0, 1, 0, 1, 0, 0, 1]])[0])   # not tangent
        self.assertFalse(T.exact_min_d2([[1, 0, 0, 1, 0, 0, 0], [0, 1, 0, 1, 0, 0, 1]])[0])   # zero direction

    def test_thresholds(self):
        self.assertTrue(T.ge_2_minus_sqrt2(Fraction(585787, 1000000)))
        self.assertFalse(T.ge_2_minus_sqrt2(Fraction(585786, 1000000)))
        self.assertTrue(T.ge_2_minus_sqrt2(Fraction(3)))
        for n in (8, 9, 10, 12):
            exact = 4 * math.sin(math.pi / n) ** 2
            self.assertGreaterEqual(float(T.ring_r(n)), exact)
            self.assertLess(float(T.ring_r(n)) - exact, 1e-4)
        self.assertEqual(T.radius_lower(Fraction(1)), Fraction(1))
        self.assertEqual(T.floor_dec(Fraction(1, 3), 5), "0.33333")
        self.assertAlmostEqual(T.omega(6), 1.0, places=12)
        self.assertAlmostEqual(T.radius_from_tau(2 * math.sin(math.pi / 8)), T.omega(8), places=12)


class TestFloat(unittest.TestCase):
    def test_frame(self):
        rng = np.random.default_rng(1)
        p, v = T.lines(T.random_x(7, rng))
        self.assertTrue(np.allclose(np.sum(p * p, axis=1), 1.0))
        self.assertTrue(np.allclose(np.sum(v * v, axis=1), 1.0))
        self.assertTrue(np.allclose(np.sum(p * v, axis=1), 0.0, atol=1e-12))

    def test_dist_matches_brute_force(self):
        rng = np.random.default_rng(2)
        n = 6
        I, J = np.triu_indices(n, 1)
        for _ in range(5):
            p, v = T.lines(T.random_x(n, rng))
            d2 = T.dist2_pv(p, v, I, J)
            for k in range(I.size):
                self.assertAlmostEqual(d2[k], brute_d2(p[I[k]], v[I[k]], p[J[k]], v[J[k]]), places=9)

    def test_ring_of_eight_parallel_branch(self):
        n = 8
        I, J = np.triu_indices(n, 1)
        x = T.pack(np.full(n, np.pi / 2), 2 * np.pi * np.arange(n) / n, np.zeros(n))
        d2 = T.dist2(x, I, J)
        self.assertAlmostEqual(float(np.min(d2)), 2 - math.sqrt(2), places=12)
        self.assertAlmostEqual(float(np.max(d2)), 4.0, places=12)

    def test_batched_jacobian(self):
        n = 5
        I, J = np.triu_indices(n, 1)
        x = T.pack(np.array([0.5, 1.2, 2.0, 2.6, 1.0]), np.array([0.3, 1.7, 3.1, 4.4, 5.6]),
                   np.array([0.2, 1.1, 2.0, 0.7, 2.6]))
        Jm = T.jac_dist2(x, I, J)
        self.assertEqual(Jm.shape, (I.size, 3 * n))
        h = 1e-5
        for k in (0, 4, 11, 14):
            e = np.zeros(3 * n)
            e[k] = h
            fd = (T.dist2(x + e, I, J) - T.dist2(x - e, I, J)) / (2 * h)
            self.assertTrue(np.allclose(Jm[:, k], fd, rtol=1e-3, atol=1e-4))

    def test_rationalize_roundtrip(self):
        rng = np.random.default_rng(4)
        n = 6
        I, J = np.triu_indices(n, 1)
        x = T.random_x(n, rng)
        target = float(np.min(T.dist2(x, I, J)))
        for c in T.certify(x, n, rng):
            self.assertTrue(c["ok"])
            self.assertTrue(T.rows_valid(c["rows"]))
            self.assertTrue(c["float_check_ok"])
            if c["scale"] >= 10 ** 6:
                self.assertAlmostEqual(float(c["m"]), target, places=3)


class TestSearch(unittest.TestCase):
    def test_maximin_never_beats_the_theorem_for_four(self):
        # R_4 = 1 + sqrt 2 (proved), i.e. min squared distance of four tangent lines <= 2
        rng = np.random.default_rng(5)
        I, J = np.triu_indices(4, 1)
        for _ in range(4):
            x0 = T.random_x(4, rng)
            s0 = float(np.min(T.dist2(x0, I, J)))
            x, s = T.maximin(x0, I, J)
            self.assertGreaterEqual(s, s0 - 1e-12)
            self.assertLessEqual(s, 2.0 + 1e-6)

    def test_three_lines_bound(self):
        # R_3 = 3 + 2 sqrt 3, i.e. min squared distance of three tangent lines <= 3
        rng = np.random.default_rng(6)
        I, J = np.triu_indices(3, 1)
        for _ in range(4):
            x, s = T.maximin(T.spread(T.random_x(3, rng), I, J), I, J)
            self.assertLessEqual(s, 3.0 + 1e-6)

    def test_worker_and_starts(self):
        rng = np.random.default_rng(7)
        for n in (5, 9, 10):
            for f in (T.random_x, T.sym_x, T.band_x, T.ring1_x):
                self.assertEqual(f(n, rng).shape, (3 * n,))
        r = T.worker((5, (1, 5, 0, 0), 6.0, []))
        self.assertTrue(r["best"])
        self.assertGreater(r["best"][0][0], 0.3)
        self.assertLess(r["best"][0][0], 4.0)
        r2 = T.worker((5, (1, 5, 1, 0), 2.0, r["best"]))
        self.assertIn("counts", r2)

    def test_grade_rules(self):
        base = {"found": True, "certified": True, "certificates_valid": True, "float_exact_consistent": True,
                "below_proven_upper": True, "reach_ok": True, "insertion_into_ring_n_minus_1_certified": True}
        per = {str(n): dict(base) for n in (5, 6, 7, 8, 9, 10)}
        R = T.grade({"gates": {"G1_tests": True}, "per_n": per})
        self.assertEqual(R["verdict"], "NINE_NOT_FOUND")
        per["9"]["nine_ge_2_minus_sqrt2"] = True
        self.assertEqual(T.grade({"gates": {"G1_tests": True}, "per_n": per})["verdict"], "NINE_AT_OMEGA8_CERTIFIED")
        per["9"]["nine_ge_2_minus_sqrt2"] = False
        per["6"]["reach_ok"] = False
        self.assertEqual(T.grade({"gates": {"G1_tests": True}, "per_n": per})["verdict"], "UNVALIDATED_SEARCH")
        per["7"]["below_proven_upper"] = False
        self.assertEqual(T.grade({"gates": {"G1_tests": True}, "per_n": per})["verdict"], "UNVALIDATED_BUG")
        self.assertEqual(T.grade({"gates": {"G1_tests": False}, "per_n": per})["records"], [])


if __name__ == "__main__":
    unittest.main()
