# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Hand-checkable cases for verify_rows.py (standard library only)."""
import math
import unittest
from fractions import Fraction

import verify_rows as V


def rat_tangent_line(u, w, d, Q=10 ** 6):
    """Rational tangent line from a stereographic point (u, w) and a rough direction d (test helper only)."""
    U, W = int(round(u * Q)), int(round(w * Q))
    A, B, C, E = 2 * U * Q, 2 * W * Q, Q * Q - U * U - W * W, Q * Q + U * U + W * W
    D = [int(round(t * Q)) for t in d]
    s = D[0] * A + D[1] * B + D[2] * C
    Vv = [E * E * D[k] - s * (A, B, C)[k] for k in range(3)]
    return (A, B, C, E, Vv[0], Vv[1], Vv[2])


class TestRows(unittest.TestCase):
    def test_row_ok(self):
        self.assertTrue(V.row_ok((1, 0, 0, 1, 0, 1, 0)))
        self.assertTrue(V.row_ok((3, 4, 0, 5, -4, 3, 7)))
        self.assertFalse(V.row_ok((1, 1, 0, 1, 0, 0, 1)))      # not on the sphere
        self.assertFalse(V.row_ok((1, 0, 0, 1, 1, 0, 0)))      # direction not tangent
        self.assertFalse(V.row_ok((1, 0, 0, 1, 0, 0, 0)))      # zero direction
        self.assertFalse(V.row_ok((-1, 0, 0, -1, 0, 1, 0)))    # E must be positive

    def test_parse(self):
        rows = V.parse_rows("1 0 0 1 0 1 0\n\n-1 0 0 1 0 0 1\n")
        self.assertEqual(rows, [(1, 0, 0, 1, 0, 1, 0), (-1, 0, 0, 1, 0, 0, 1)])
        with self.assertRaises(ValueError):
            V.parse_rows("1 2 3\n")

    def test_tau(self):
        self.assertEqual(V.tau_sq_of_R(1), 1)                    # tau = 1 for R = 1
        self.assertEqual(V.tau_sq_of_R(Fraction(1, 3)), Fraction(1, 4))


class TestDistances(unittest.TestCase):
    def d2(self, r1, r2):
        n, d = V.pair_num_den(r1, r2)
        return Fraction(n, d)

    def test_skew_opposite(self):
        # x = 1, z = 0 along y   and   x = -1, y = 0 along z: distance 2
        self.assertEqual(self.d2((1, 0, 0, 1, 0, 1, 0), (-1, 0, 0, 1, 0, 0, 1)), 4)

    def test_parallel_opposite(self):
        self.assertEqual(self.d2((1, 0, 0, 1, 0, 1, 0), (-1, 0, 0, 1, 0, 5, 0)), 4)
        self.assertEqual(self.d2((0, 0, 1, 1, 1, 0, 0), (0, 0, -1, 1, -3, 0, 0)), 4)

    def test_intersecting(self):
        # x = 1, z = 0 and y = 1, z = 0 meet at (1, 1, 0)
        self.assertEqual(self.d2((1, 0, 0, 1, 0, 1, 0), (0, 1, 0, 1, 1, 0, 0)), 0)

    def test_scaled_rows_same_distance(self):
        a = (3, 4, 0, 5, -4, 3, 7)
        b = (0, 0, 1, 1, 1, 2, 0)
        a2 = (6, 8, 0, 10, -8, 6, 14)
        self.assertEqual(self.d2(a, b), self.d2(a2, b))
        self.assertEqual(self.d2(a, b), self.d2(b, a))

    def test_against_float_formula(self):
        import random
        rng = random.Random(7)
        for _ in range(40):
            r1 = rat_tangent_line(rng.uniform(-2, 2), rng.uniform(-2, 2), [rng.uniform(-1, 1) for _ in range(3)])
            r2 = rat_tangent_line(rng.uniform(-2, 2), rng.uniform(-2, 2), [rng.uniform(-1, 1) for _ in range(3)])
            self.assertTrue(V.row_ok(r1) and V.row_ok(r2))
            P1 = [r1[k] / r1[3] for k in range(3)]
            P2 = [r2[k] / r2[3] for k in range(3)]
            u, w = r1[4:], r2[4:]
            c = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
            cn = math.sqrt(sum(x * x for x in c))
            dist = abs(sum((P2[k] - P1[k]) * c[k] for k in range(3))) / cn
            self.assertAlmostEqual(math.sqrt(float(self.d2(r1, r2))), dist, places=9)


class TestCheckPairs(unittest.TestCase):
    def ring(self, n, psi):
        """A twisted ring of n tangent lines at the equator (rationalised); neighbours are closest."""
        rows = []
        for k in range(n):
            th = 2 * math.pi * k / n
            P = (math.cos(th), math.sin(th), 0.0)
            d = (-math.sin(psi) * math.sin(th), math.sin(psi) * math.cos(th), math.cos(psi))
            den = 1 + P[2]
            rows.append(rat_tangent_line(P[0] / den, P[1] / den, d, Q=10 ** 9))
        return rows

    def test_twisted_ring_threshold(self):
        n, psi = 24, 0.3
        rows = self.ring(n, psi)
        self.assertTrue(all(V.row_ok(r) for r in rows))
        u = 1 - math.cos(2 * math.pi / n)
        tau = math.sqrt(4 * math.cos(psi) ** 2 * u / (2 - u * math.sin(psi) ** 2))
        R = tau / (2 - tau)
        lo = Fraction(R * (1 - 1e-6)).limit_denominator(10 ** 12)
        hi = Fraction(R * (1 + 1e-6)).limit_denominator(10 ** 12)
        ok = V.check_pairs(rows, V.tau_sq_of_R(lo), workers=1)
        bad = V.check_pairs(rows, V.tau_sq_of_R(hi), workers=1)
        self.assertEqual(ok["failing_pairs"], 0)
        self.assertGreater(bad["failing_pairs"], 0)
        self.assertEqual(ok["pairs"], n * (n - 1) // 2)
        self.assertAlmostEqual(V.R_from_d2_float(ok["min_num"], ok["min_den"]), R, places=7)

    def test_chunking_covers_all_pairs(self):
        rows = self.ring(37, 0.2)
        r1 = V.check_pairs(rows, Fraction(10 ** 6), workers=1)    # impossible threshold: every pair fails
        self.assertEqual(r1["failing_pairs"], 37 * 36 // 2)


if __name__ == "__main__":
    unittest.main()
