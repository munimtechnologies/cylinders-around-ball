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

    def test_interval_zeros_enclose(self):
        for a1, p1, a2, p2, _ in self.cases(6):
            th1, th2, Kc, _ = T.zeros(T.MPC, a1, p1, a2, p2)
            i1, i2, iK, _ = T.zeros(T.IVC, T.IVC.num(a1), T.IVC.num(p1), T.IVC.num(a2), T.IVC.num(p2))
            for x, ix in ((th1, i1), (th2, i2), (Kc, iK)):
                self.assertTrue(T.IVC.lo(ix) - mp.mpf(10) ** -55 <= x <= T.IVC.hi(ix) + mp.mpf(10) ** -55)
                self.assertLess(T.IVC.hi(ix) - T.IVC.lo(ix), mp.mpf(10) ** -45)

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

    def test_partA_K5_matches_v1(self):
        M, _ = T.many_ring_models()["K5"]
        rep = T.model_report(M)
        self.assertAlmostEqual(rep["union_bound"], 0.8624595754426583, places=9)
        self.assertAlmostEqual(rep["min_ratio_main"], 1.03, places=6)

    def test_control_K2(self):
        rep = T.model_report(T.control_K2())
        self.assertTrue(rep["conditions_hold"])
        self.assertAlmostEqual(rep["pairs"][0]["p_second"], 0.75, places=12)


class Certificate(unittest.TestCase):
    def test_rejects_overpacked(self):
        M = T.zigzag_model("0.2", "-0.3")      # sigma/2 < main half-width: must fail
        B = T.build(M, "0.2", 10 ** 6)
        self.assertFalse(T.certify(T.MPC, B)[0])
        self.assertFalse(T.certify(T.IVC, B)[0])

    def test_rejects_against_brute_force(self):
        M = T.zigzag_model("0.2", "-0.3")
        B = T.build(M, "0.2", 2000)
        ok, _ = T.certify(T.MPC, B)
        bm, _ = T.brute_min(B, dps=30)
        self.assertFalse(ok)
        self.assertLess(bm, B["tau"])

    def test_interval_agrees_with_mp(self):
        # v1: set A at n = 10^6 certified in mp with zeta = 0 (first trial)
        M = T.zigzag_model("0.2", "0.05")
        B = T.build(M, "0.2", 10 ** 6)
        self.assertTrue(T.certify(T.MPC, B)[0])
        self.assertTrue(T.certify(T.IVC, B)[0])

    def test_interval_selftest(self):
        self.assertTrue(T.iv_selftest()["ok"])

    def test_brute_parallel_equals_serial(self):
        M = T.zigzag_model("0.2", "0.05")
        B = T.build(M, "0.2", 60)
        b1, _ = T.brute_min(B, dps=30)
        b2, _ = T.brute_min_par(B, 2, dps=30, chunks_per_pair=3)
        self.assertLess(abs(b1 - b2), mp.mpf(10) ** -25)

    def test_near_zero_scan_finds_overpacked(self):
        M = T.zigzag_model("0.2", "-0.3")
        B = T.build(M, "0.2", 10 ** 6)
        w, _ = T.near_zero_scan(B, width=5)
        self.assertLess(w, 1)


if __name__ == "__main__":
    unittest.main()
