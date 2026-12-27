# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
import random
import unittest

from mpmath import mp

import twistproof as T


class ClosedForms(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(5)

    def cases(self, k=12):
        for _ in range(k):
            yield (mp.mpf(self.rng.uniform(-0.5, 0.5)), mp.mpf(self.rng.uniform(0.05, 1.1)),
                   mp.mpf(self.rng.uniform(-0.5, 0.5)), mp.mpf(self.rng.uniform(0.05, 1.1)),
                   mp.mpf(self.rng.uniform(-3.0, 3.0)))

    def test_N_matches_direct(self):
        for a1, p1, a2, p2, th in self.cases():
            Nd, Sd = T.direct_N_S(a1, p1, a2, p2, th)
            self.assertLess(abs(Nd - T.closed_N(T.MPC, a1, p1, a2, p2, th)), mp.mpf(10) ** -50)
            Sc = T.S_at(T.MPC, T.G_coef(T.MPC, a1, p1, a2, p2), th)
            self.assertLess(abs(Sd - Sc), mp.mpf(10) ** -45)

    def test_zeros_and_factorisation(self):
        for a1, p1, a2, p2, th in self.cases():
            th1, th2, Kc, _ = T.zeros(T.MPC, a1, p1, a2, p2)
            self.assertLess(abs(T.closed_N(T.MPC, a1, p1, a2, p2, th1)), mp.mpf(10) ** -50)
            self.assertLess(abs(T.closed_N(T.MPC, a1, p1, a2, p2, th2)), mp.mpf(10) ** -50)
            N = T.closed_N(T.MPC, a1, p1, a2, p2, th)
            fac = Kc * abs(mp.sin((th - th1) / 2) * mp.sin((th - th2) / 2))
            self.assertLess(abs(abs(N) - fac), mp.mpf(10) ** -50)

    def test_same_ring(self):
        for a1, p1, _, _, th in self.cases():
            th = abs(th) + mp.mpf("0.01")
            P1, d1 = T.line_pd(a1, p1, 0)
            P2, d2 = T.line_pd(a1, p1, th)
            self.assertLess(abs(T.direct_dist(P1, d1, P2, d2) - T.same_ring_D(T.MPC, a1, p1, th)), mp.mpf(10) ** -45)

    def test_known_twisted_ring_formula(self):
        psi, th = mp.mpf("0.3"), 2 * mp.pi / 200
        u = 1 - mp.cos(th)
        ref = mp.sqrt(4 * mp.cos(psi) ** 2 * u / (2 - u * mp.sin(psi) ** 2))
        self.assertLess(abs(T.same_ring_D(T.MPC, mp.mpf(0), psi, th) - ref), mp.mpf(10) ** -50)


class Model(unittest.TestCase):
    def test_zigzag_half_phases(self):
        M = T.zigzag_model("0.2", "0.05")
        rep = T.model_report(M)
        self.assertTrue(rep["conditions_hold"])
        for row in rep["pairs"]:
            self.assertAlmostEqual(row["r_mod_sigma"], rep["sigma"] / 2, places=12)

    def test_anchor_offsets(self):
        M = T.zigzag_model("0.2", "0.05")
        B = T.build(M, "0.2", 10 ** 6)
        for k in (1, 2, 3):
            th1, _, _, _ = T.zeros(T.MPC, B["a"][0], B["psi"][0], B["a"][k], B["psi"][k])
            off = (B["phi"][k] - th1) * B["c0"] / B["tau"]
            self.assertLess(abs(off - M["sigma"] / 2), mp.mpf(10) ** -40)


class Certificate(unittest.TestCase):
    def test_rejects_overpacked(self):
        M = T.zigzag_model("0.2", "-0.3")      # sigma/2 < main half-width: must fail
        B = T.build(M, "0.2", 10 ** 6)
        ok, fails = T.certify(T.MPC, B)
        self.assertFalse(ok)

    def test_rejects_against_brute_force(self):
        M = T.zigzag_model("0.2", "-0.3")
        B = T.build(M, "0.2", 2000)
        ok, _ = T.certify(T.MPC, B)
        bm, _ = T.brute_min(B, dps=30)
        self.assertFalse(ok)
        self.assertLess(bm, B["tau"])

    def test_interval_selftest(self):
        self.assertTrue(T.iv_selftest()["ok"])

    def test_rational_line(self):
        P, d = T.line_pd(mp.mpf("0.01"), mp.mpf("0.2"), mp.mpf("1.3"))
        self.assertTrue(T.rat_line_ok(T.rat_line(P, d)))


if __name__ == "__main__":
    unittest.main()
