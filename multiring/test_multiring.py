# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Unit tests for multiring.py (run first by the study; G1)."""
import math
import unittest
from fractions import Fraction

import numpy as np

import multiring as M

mp = M.mp


class TestScaledModel(unittest.TestCase):
    def test_zigzag_density(self):
        for K in (3, 4):
            for rho in (0.2, 0.5, 1.0):
                x, y, Phi = M.zigzag(K, rho)
                self.assertAlmostEqual(M.scaled_F(x, y, Phi), 0.5 / math.sqrt(1 + rho * rho), places=12)

    def test_zigzag_triangle_areas(self):
        x, y, _ = M.zigzag(4, 0.37)
        for i, j, k in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            area = 0.5 * abs((x[j] - x[i]) * (y[k] - y[i]) - (x[k] - x[i]) * (y[j] - y[i]))
            self.assertAlmostEqual(area, 0.5, places=12)

    def test_two_columns_never_beat_ring(self):
        rng = np.random.default_rng(1)
        for _ in range(300):
            x = np.array([0.0, rng.uniform(0.05, 6.0)])
            y = rng.normal(0.0, 1.0, 2)
            Phi = np.array([0.0, rng.uniform()])
            self.assertLessEqual(2 * M.scaled_F(x, y, Phi), 1.0 + 1e-12)

    def test_unit_scale(self):
        x, y, Phi = M.zigzag(4, 0.4)
        F = M.scaled_F(x, y, Phi)
        X, Y, Ph, sigma = M.to_unit_scale(x, y, Phi, F)
        self.assertAlmostEqual(M.scaled_minD(X, Y, Ph, sigma), 1.0, places=10)
        self.assertAlmostEqual(4.0 / sigma, 4 * F, places=12)

    def test_same_position_different_slope_collides(self):
        self.assertEqual(M.scaled_F([0.0, 0.0], [0.0, 1.0], [0.0, 0.5]), 0.0)

    def test_search_reaches_zigzag(self):
        rng = np.random.default_rng(3)
        b = M.scaled_search(4, 8.0, 3.0, rng)
        x, y, Phi = M.zigzag(4, M.zigzag_rho_for_span(4, 8.0))
        self.assertGreaterEqual(b["density"], 4 * M.scaled_F(x, y, Phi) - 1e-9)
        self.assertLessEqual(b["span"], 8.0 * (1 + 1e-9))


class TestGeometry(unittest.TestCase):
    def test_tangent_unit(self):
        P, d = M.family_lines(0.3, 0.7, np.linspace(0, 6, 11))
        self.assertTrue(np.allclose(np.sum(P * P, axis=1), 1.0, atol=1e-14))
        self.assertTrue(np.allclose(np.sum(d * d, axis=1), 1.0, atol=1e-14))
        self.assertTrue(np.allclose(np.sum(P * d, axis=1), 0.0, atol=1e-14))

    def test_parallel_ring(self):
        for n in (12, 50):
            v, _ = M.config_min([0.0], [0.0], [0.0], n)
            self.assertAlmostEqual(v, 2 * math.sin(math.pi / n), places=12)
            vm = M.mp_config_min([0.0], [0.0], [0.0], n)
            self.assertLess(abs(vm - 2 * mp.sin(mp.pi / n)), mp.mpf(10) ** -40)

    def test_twisted_ring_closed_form(self):
        for n, psi in ((12, 0.3), (40, 0.9)):
            vm = M.mp_config_min([0.0], [psi], [0.0], n)
            self.assertLess(abs(vm - M.twisted_ring_tau(n, psi)), mp.mpf(10) ** -40)

    def test_symmetric_vs_bruteforce(self):
        rng = np.random.default_rng(2)
        for K in (1, 2, 3):
            for n in (5, 7):
                a = rng.uniform(-0.3, 0.3, K)
                psi = rng.uniform(0.2, 0.8, K)
                phi = rng.uniform(0.0, 1.0, K)
                v, _ = M.config_min(a, psi, phi, n)
                P, d = M.all_lines(a, psi, phi, n)
                self.assertAlmostEqual(v, M.brute_min(P, d), places=11)

    def test_mp_vs_float(self):
        rng = np.random.default_rng(4)
        a = rng.uniform(-0.3, 0.3, 3)
        psi = rng.uniform(0.2, 0.8, 3)
        phi = rng.uniform(0.0, 1.0, 3)
        v, _ = M.config_min(a, psi, phi, 9)
        vm = M.mp_config_min(a, psi, phi, 9)
        self.assertLess(abs(float(vm) / v - 1), 1e-9)

    def test_mapper_roundtrip_shapes(self):
        x, y, Phi = M.zigzag(4, 0.5)
        X, Y, Ph, sigma = M.to_unit_scale(x, y, Phi, M.scaled_F(x, y, Phi))
        Mp = M.Mapper(4, 400, sigma, 0.45, -1, 1)
        q = Mp.q_from_scaled(X, Y, Ph, 0.45)
        self.assertEqual(len(q), 12)
        a, psi, phi = Mp.physical(q)
        self.assertEqual(len(a), 4)
        self.assertAlmostEqual(float(np.mean(a)), 0.0, places=12)
        v, _ = M.config_min(a, psi, phi, 400)
        self.assertGreater(v, 0.0)


class TestExact(unittest.TestCase):
    def test_rational_lines_exactly_tangent(self):
        rng = np.random.default_rng(5)
        a = rng.uniform(-0.3, 0.3, 2)
        psi = rng.uniform(0.2, 0.8, 2)
        phi = rng.uniform(0.0, 1.0, 2)
        for P, d in M.mp_all_lines(a, psi, phi, 6):
            L = M.rat_line(P, d)
            self.assertTrue(M.rat_line_ok(L))
            A, B, C, E = L[:4]
            self.assertLess(abs(mp.mpf(A) / E - P[0]) + abs(mp.mpf(B) / E - P[1]) + abs(mp.mpf(C) / E - P[2]),
                            mp.mpf(10) ** -12)

    def test_certifier_twisted_ring(self):
        n, psi = 24, 0.3
        tr = M.twisted_ring_tau(n, psi)
        lines = [M.rat_line(P, d) for P, d in M.mp_all_lines([0.0], [psi], [0.0], n)]
        bad, _ = M.certify(lines, M.frac_floor(tr * (1 - M.CERT_REL_MARGIN)))
        self.assertEqual(bad, 0)
        bad, first = M.certify(lines, M.frac_floor(tr * (1 + mp.mpf(10) ** -6)))
        self.assertGreater(bad, 0)
        self.assertIsNotNone(first)

    def test_certifier_random_config(self):
        rng = np.random.default_rng(6)
        a = rng.uniform(-0.3, 0.3, 3)
        psi = rng.uniform(0.2, 0.8, 3)
        phi = rng.uniform(0.0, 1.0, 3)
        n = 5
        vm = M.mp_config_min(a, psi, phi, n)
        lines = [M.rat_line(P, d) for P, d in M.mp_all_lines(a, psi, phi, n)]
        self.assertEqual(M.certify(lines, M.frac_floor(vm * (1 - M.CERT_REL_MARGIN)))[0], 0)
        self.assertGreater(M.certify(lines, M.frac_floor(vm * (1 + mp.mpf(10) ** -6)))[0], 0)

    def test_exact_distance_hand_case(self):
        # two lines tangent to the unit sphere: (1,0,0)+t(0,0,1) and (-1,0,0)+t(0,1,0): distance 2
        L1 = (1, 0, 0, 1, 0, 0, 1)
        L2 = (-1, 0, 0, 1, 0, 1, 0)
        self.assertEqual(M.certify([L1, L2], Fraction(2))[0], 0)
        self.assertEqual(M.certify([L1, L2], Fraction(2000001, 1000000))[0], 1)

    def test_floor_dec(self):
        self.assertEqual(M.floor_dec(Fraction(1, 3), 5), "0.33333")
        self.assertEqual(M.floor_dec(Fraction(5, 2), 3), "2.500")


class TestGrading(unittest.TestCase):
    def test_spearman(self):
        self.assertAlmostEqual(M.spearman([1, 2, 3, 4], [2, 4, 6, 8]), 1.0)
        self.assertAlmostEqual(M.spearman([1, 2, 3, 4], [8, 6, 4, 2]), -1.0)

    def test_published_lower(self):
        self.assertEqual(M.mp_published_lower(41), M.mp_p_ring(40))
        self.assertEqual(M.mp_published_lower(400), M.mp_p_ring(398))
        self.assertEqual(M.mp_published_lower(20), M.mp_p_ring(19))


if __name__ == "__main__":
    unittest.main()
