# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Unit tests for run_trend.py (run first inside the job together with ball9's test_tanlines; gate G1)."""
import math
import os
import shutil
import tempfile
import unittest
from fractions import Fraction

import numpy as np

import run_trend as RT
import tanlines as T

RT.T = T


class TestBounds(unittest.TestCase):
    def test_ring_formula_matches_glazyrin_table(self):
        # Table 1 of arXiv:2611.00251 lists p_{N-1} rounded down for N >= 10
        for n in range(13, 20):
            self.assertLessEqual(abs(RT.floor6(RT.ring_p(n - 1)) - Fraction(RT.GLAZYRIN_LOWER[n])),
                                 Fraction(1, 10 ** 6))
        self.assertLess(RT.published_lower(24), RT.published_lower(20))
        self.assertAlmostEqual(float(RT.published_lower(20)), RT.ring_p(19), places=5)

    def test_uppers(self):
        self.assertEqual(RT.proven_upper(20), Fraction("0.3327"))
        self.assertEqual(RT.proven_upper(24), Fraction("0.3327"))
        self.assertEqual(RT.proven_upper(13), Fraction("0.483"))
        for n in RT.TREND_NS:
            self.assertGreater(RT.proven_upper(n), RT.published_lower(n))

    def test_ring_gain_is_zero(self):
        for n in (13, 18, 24):
            m = Fraction(4 * math.sin(math.pi / n) ** 2)
            self.assertLess(abs(RT.gain_over_ring(n, m)), 1e-9)
            self.assertLess(RT.t_ring(n), 1.0)
            self.assertGreater(RT.t_ring(n), 0.98)


class TestTrend(unittest.TestCase):
    def test_spearman(self):
        self.assertAlmostEqual(RT.spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertAlmostEqual(RT.spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0)
        self.assertEqual(RT.spearman([1, 2, 3], [5, 5, 5]), 0.0)
        self.assertEqual(RT.ranks([3, 1, 3]), [2.5, 1.0, 2.5])

    def test_categories(self):
        ns = RT.TREND_NS
        self.assertEqual(RT.trend_verdict({n: 0.05 + 0.004 * (n - 13) for n in ns})["category"], "GROWING")
        self.assertEqual(RT.trend_verdict({n: 0.10 - 0.004 * (n - 13) for n in ns})["category"], "SHRINKING")
        self.assertEqual(RT.trend_verdict({n: 0.06 for n in ns})["category"], "FLAT")
        self.assertEqual(RT.trend_verdict({13: 0.1, 14: 0.2})["category"], "INSUFFICIENT")
        # the ring-plus-one construction R_N = p_{N-1} has a gain that shrinks like 1/N
        g = {n: math.sin(math.pi / (n - 1)) / math.sin(math.pi / n) - 1 for n in ns}
        self.assertEqual(RT.trend_verdict(g)["category"], "SHRINKING")


class TestExactPasses(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="mv2-balltrend-test-")
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def _cert(self, n, seed):
        rng = np.random.default_rng(seed)
        I, J = np.triu_indices(n, 1)
        x, _ = T.maximin(T.random_x(n, rng), I, J)
        best = None
        for c in T.certify(x, n, rng):
            if c["ok"] and (best is None or c["m"] > best["m"]):
                best = c
        return {"ok": True, "m": best["m"], "rows": best["rows"], "x": [float(t) for t in x],
                "source": "test", "stored_equal": True}

    def test_drop_exact_never_lowers(self):
        c = self._cert(7, 11)
        d = RT.drop_exact(c)
        self.assertTrue(d["ok"])
        self.assertEqual(len(d["rows"]), 6)
        self.assertEqual(len(d["x"]), 18)
        self.assertTrue(T.rows_valid(d["rows"]))
        self.assertGreaterEqual(d["m"], c["m"])
        ok, m, _ = T.exact_min_d2(d["rows"])
        self.assertEqual(m, d["m"])

    def test_drop_polish(self):
        c = self._cert(6, 12)
        p, consistent = RT.drop_polish(c, 5, np.random.default_rng(3), keep=1, rounds=1)
        self.assertTrue(consistent)
        self.assertIsNotNone(p)
        self.assertEqual(len(p["rows"]), 5)
        self.assertTrue(T.rows_valid(p["rows"]))
        self.assertLess(float(p["m"]), 2.0)   # five lines cannot beat four (R_4 = 1 + sqrt 2)

    def test_final_entry_files(self):
        c = self._cert(13, 13)
        e = RT.final_entry(13, c, self.tmp)
        self.assertTrue(e["exact_ok"])
        self.assertTrue(os.path.exists(os.path.join(self.tmp, "final", "cyl_ball_N13.txt")))
        with open(os.path.join(self.tmp, "final", "cyl_ball_N13.txt")) as f:
            self.assertEqual(len(f.read().split("\n")), 14)

    def test_grow_seeds(self):
        rng = np.random.default_rng(5)
        I, J = np.triu_indices(4, 1)
        x, _ = T.maximin(T.random_x(4, rng), I, J)
        seeds = RT.grow_seeds(x, 5, rng, k=2)
        for s, xs in seeds:
            self.assertEqual(len(xs), 15)
            self.assertGreater(s, 0.0)

    def test_seeded_search(self):
        RT.SEEDS[5] = []
        S = RT.seeded_search(5, 3.0, 1, 1)
        self.assertTrue(S["tops"])
        RT.SEEDS[5] = [(0.001, [float(t) for t in T.random_x(5, np.random.default_rng(9))])]
        S2 = RT.seeded_search(5, 3.0, 1, 2)
        self.assertGreater(S2["tops"][0][0], 0.001)


class TestGrade(unittest.TestCase):
    def _R(self):
        per = {"6": {"certified": True, "certificates_valid": True, "float_exact_consistent": True,
                     "below_proven_upper": True, "reach_ok": True},
               "8": {"certified": True, "certificates_valid": True, "float_exact_consistent": True,
                     "below_proven_upper": True, "reach_ok": True}}
        fin = {str(n): {"exact_ok": True, "stored_equal": True, "below_upper": True, "record": True,
                        "gain_over_ring": 0.06} for n in RT.TREND_NS}
        return {"gates": {"G1_tests": True}, "per_n": per, "final": fin, "drop_pass_consistent": True}

    def test_rules(self):
        R = RT.grade(self._R())
        self.assertEqual(R["verdict"], "TREND_FLAT")
        self.assertEqual(len(R["records"]), 12)
        self.assertTrue(R["P1_records_at_least_9"])
        R = self._R()
        R["per_n"]["8"]["reach_ok"] = False
        R = RT.grade(R)
        self.assertEqual(R["verdict"], "UNVALIDATED_SEARCH")
        self.assertEqual(len(R["records"]), 12)          # records do not depend on G2
        R = self._R()
        R["final"]["17"]["below_upper"] = False
        R = RT.grade(R)
        self.assertEqual(R["verdict"], "UNVALIDATED_BUG")
        self.assertEqual(R["records"], [])
        R = self._R()
        R["drop_pass_consistent"] = False
        self.assertEqual(RT.grade(R)["verdict"], "UNVALIDATED_BUG")


if __name__ == "__main__":
    unittest.main()
