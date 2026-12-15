#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""balltrend: certified lower bounds on R_N for N = 13..24 equal cylinders touching the unit ball, and whether
the gain over the parallel ring grows with N.

Setup papers (credit):
  Glazyrin, "Upper bounds for packings of cylinders around the unit sphere", arXiv:2611.00251, Table 1 (for
  N >= 10 the best known lower bound is only the ring-plus-one bound R_N >= p_{N-1}) and the remark
  "It is not even known whether N R_N is bounded."
  Matic, Radoicic, Spomer, arXiv:2610.13972 (R_N >= p_{N-1} for N >= 10; row format of the certificates).

This driver reuses tanlines.py of the ball9 study (github.com/munimtechnologies/cylinders-around-ball, commit PIN)
unchanged: it is downloaded at that commit, its own unit tests run first, and its search, exact certificates and
per-N files are used as they are.  Added here: warm starts from the (N-1) result plus one line, a downward
"drop one line" pass (R_N >= R_{N+1}: deleting a line keeps every distance), the trend statistic and the grading.
Only exact numbers are claims.  Made with AI agents for MV2, Munim, Inc.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import hashlib
import importlib
import json
import math
import multiprocessing as mp
import subprocess
import sys
import time
import traceback
import urllib.request
from collections import Counter
from fractions import Fraction

import numpy as np

try:
    import tanlines as T
except ImportError:  # downloaded by main() first
    T = None

PIN = "b567b5b856474c212a550b2a5ec56dbc31650828"
RAW = "https://raw.githubusercontent.com/munimtechnologies/cylinders-around-ball/%s/%s"
HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261216
CONTROLS = {6: "1.0930", 8: "0.6714"}          # same reach thresholds as ball9's G2
TREND_NS = list(range(13, 25))
DEFAULT_SCHEDULE = "6:900,8:1200," +",".join("%d:1100" % n for n in TREND_NS)
# Glazyrin arXiv:2611.00251 Table 1: current lower bounds (N >= 10: p_{N-1}, rounded down) and best upper bounds
GLAZYRIN_LOWER = {6: "1.0930703", 8: "0.67149", 13: "0.349198", 14: "0.314605", 15: "0.286208",
                  16: "0.262485", 17: "0.242375", 18: "0.225114", 19: "0.210138"}
GLAZYRIN_UPPER = {6: "1203/845", 8: "14558721/18995711", 13: "0.483", 14: "0.448", 15: "0.418",
                  16: "0.392", 17: "0.370", 18: "0.350", 19: "0.3327"}
UPPER_FROM_19 = "0.3327"   # R_N is nonincreasing in N, so R_N <= R_19 < 0.3327 for every N >= 20
RECORD_MARGIN = Fraction(1, 100000)
P1_MIN_RECORDS = 9
SEEDS = {}


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


T0 = time.time()


# ----------------------------------------------------------------------------- bounds and statistics

def ring_p(n):
    s = math.sin(math.pi / n)
    return s / (1.0 - s)


def floor6(x):
    return Fraction(math.floor(x * 10 ** 6), 10 ** 6)


def published_lower(n):
    if n in GLAZYRIN_LOWER:
        return Fraction(GLAZYRIN_LOWER[n])
    if n >= 10:
        return floor6(ring_p(n - 1))
    return None


def proven_upper(n):
    if n in GLAZYRIN_UPPER:
        return Fraction(GLAZYRIN_UPPER[n])
    if n >= 20:
        return Fraction(UPPER_FROM_19)
    return None


def t_stat(n, m):
    """N * tau / (2 pi) with tau the certified rational lower bound for sqrt(m)."""
    return n * float(T.tau_lower(m)) / (2.0 * math.pi)


def t_ring(n):
    """The same statistic for the parallel ring of n (tau = 2 sin(pi/n)); tends to 1."""
    return n * math.sin(math.pi / n) / math.pi


def gain_over_ring(n, m):
    return t_stat(n, m) / t_ring(n) - 1.0


def ranks(a):
    order = sorted(range(len(a)), key=lambda i: a[i])
    r = [0.0] * len(a)
    i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and a[order[j + 1]] == a[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def spearman(x, y):
    rx, ry = ranks(list(x)), ranks(list(y))
    n = len(rx)
    if n < 2:
        return 0.0
    mx, my = sum(rx) / n, sum(ry) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    if sxx == 0 or syy == 0:
        return 0.0
    return sxy / math.sqrt(sxx * syy)


def trend_verdict(gains):
    """gains: {N: gain over the ring}. Frozen rule (PREREGISTRATION.md)."""
    ns = sorted(gains)
    if len(ns) < 8:
        return {"category": "INSUFFICIENT", "n_used": ns}
    g = [gains[n] for n in ns]
    rho = spearman(ns, g)
    lo = sum(g[:4]) / 4.0
    hi = sum(g[-4:]) / 4.0
    if rho >= 0.6 and hi - lo >= 0.01:
        cat = "GROWING"
    elif rho <= -0.6 and hi - lo <= -0.01:
        cat = "SHRINKING"
    else:
        cat = "FLAT"
    return {"category": cat, "spearman": rho, "mean_gain_first4": lo, "mean_gain_last4": hi,
            "difference": hi - lo, "n_used": ns}


# ----------------------------------------------------------------------------- search with warm starts

def seeded_search(n, budget, workers, seed, round_s=45.0):
    """tanlines.search with the warm starts SEEDS[n] placed in the pool of best configurations."""
    t0 = time.time()
    tops = T.merge_tops([], SEEDS.get(n, []))
    hist, counts, bestmode = Counter(), Counter(), {}
    errors = nearpar = rnd = 0
    pool = mp.Pool(workers) if workers > 1 else None
    try:
        while True:
            left = budget - (time.time() - t0)
            if left < 0.5:
                break
            secs = min(round_s, left)
            jobs = [(n, (seed, n, rnd, w), secs, tops[:8]) for w in range(workers)]
            results = pool.map(T.worker, jobs) if pool else [T.worker(j) for j in jobs]
            for r in results:
                tops = T.merge_tops(tops, r["best"])
                hist.update(r["hist"])
                counts.update(r["counts"])
                errors += r["errors"]
                nearpar += r["nearpar"]
                for m, s in r["bestmode"].items():
                    if s > bestmode.get(m, -1.0):
                        bestmode[m] = s
            rnd += 1
    finally:
        if pool:
            pool.close()
            pool.join()
    return {"tops": tops, "hist": hist, "counts": dict(counts), "bestmode": bestmode,
            "errors": errors, "nearpar": nearpar, "rounds": rnd, "elapsed_s": time.time() - t0}


def grow_seeds(prev_x, n, rng, k=6):
    """The (n-1)-line result plus one random line, each locally optimised."""
    I, J = np.triu_indices(n, 1)
    out = []
    for _ in range(k):
        x0 = np.concatenate([np.asarray(prev_x, dtype=float), T.random_x(1, rng)])
        try:
            x, s = T.maximin(x0, I, J)
            p, v = T.lines(x)
            d2, den = T.dist2_pv(p, v, I, J, with_den=True)
        except Exception:
            continue
        if float(np.min(den)) < T.NEARPAR:
            continue
        out.append((float(np.min(d2)), [float(t) for t in x]))
    return out


def configure():
    for n in TREND_NS:
        T.PUBLISHED_LOWER[n] = str(published_lower(n))
        T.PROVEN_UPPER[n] = str(proven_upper(n))
    T.search = seeded_search


# ----------------------------------------------------------------------------- exact downward pass

def load_cert(out_dir, n):
    path = os.path.join(out_dir, "configs", "N%d.json" % n)
    if not os.path.exists(path):
        return None
    with open(path) as f:
        d = json.load(f)
    rows = [[int(t) for t in r] for r in d["rows"]]
    ok, m, _ = T.exact_min_d2(rows)
    if not ok:
        return {"ok": False, "source": "search"}
    stored = Fraction(int(d["min_d2_exact"][0]), int(d["min_d2_exact"][1]))
    return {"ok": True, "m": m, "rows": rows, "x": [float(t) for t in d["float_x_theta_phi_alpha"]],
            "source": "search", "stored_equal": bool(stored == m)}


def drop_exact(nxt):
    """Delete one line of an exact (n+1)-certificate: the best of the n+1 choices, recomputed exactly."""
    rows, x = nxt["rows"], list(nxt["x"])
    best = None
    for k in range(len(rows)):
        r2 = rows[:k] + rows[k + 1:]
        ok, m, _ = T.exact_min_d2(r2)
        if ok and (best is None or m > best[0]):
            best = (m, k, r2)
    if best is None:
        return {"ok": False, "source": "drop_exact"}
    m, k, r2 = best
    return {"ok": True, "m": m, "rows": r2, "x": x[:3 * k] + x[3 * k + 3:],
            "source": "drop_exact_from_%d" % len(rows), "stored_equal": True}


def drop_polish(nxt, n, rng, keep=3, rounds=2):
    """Delete one line of the (n+1)-configuration, re-optimise the n lines, certify. Returns (best, consistent)."""
    I, J = np.triu_indices(n, 1)
    X = np.asarray(nxt["x"], dtype=float)
    starts = []
    for k in range(n + 1):
        xk = np.delete(X, [3 * k, 3 * k + 1, 3 * k + 2])
        starts.append((float(np.min(T.dist2(xk, I, J))), xk))
    starts.sort(key=lambda t: -t[0])
    best, consistent = None, True
    for _, x in starts[:keep]:
        try:
            for _ in range(rounds):
                x, _s = T.maximin(x, I, J, maxiter=1000, ftol=1e-15)
        except Exception:
            continue
        for c in T.certify(x, n, rng):
            if not c["ok"] or not c["float_check_ok"]:
                consistent = False
                continue
            if best is None or c["m"] > best["m"]:
                best = {"ok": True, "m": c["m"], "rows": c["rows"], "x": [float(t) for t in x],
                        "source": "drop_polish_from_%d" % (n + 1), "stored_equal": True}
    return best, consistent


def final_pass(out_dir, ns, rng):
    finals, consistent, sources = {}, True, {}
    for n in sorted(ns, reverse=True):
        cands = []
        c = load_cert(out_dir, n)
        if c is not None:
            cands.append(c)
        nxt = finals.get(n + 1)
        if nxt is not None:
            cands.append(drop_exact(nxt))
            try:
                pol, ok = drop_polish(nxt, n, rng)
            except Exception:
                pol, ok = None, False
            consistent = consistent and ok
            if pol:
                cands.append(pol)
        if any(not cc.get("ok") for cc in cands):
            consistent = False
        cands = [cc for cc in cands if cc.get("ok")]
        sources[n] = {cc["source"]: T.floor_dec(cc["m"], 12) for cc in cands}
        if cands:
            finals[n] = max(cands, key=lambda cc: cc["m"])
    return finals, consistent, sources


def final_entry(n, f, out_dir):
    ok, m2, arg = T.exact_min_d2(f["rows"])
    m = f["m"]
    exact_ok = bool(ok and m2 == m and len(f["rows"]) == n)
    Rlo = T.radius_lower(m)
    up, pub = proven_upper(n), published_lower(n)
    d = os.path.join(out_dir, "final")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "cyl_ball_N%d.txt" % n), "w") as fh:
        for r in f["rows"]:
            fh.write(" ".join(str(t) for t in r) + "\n")
    with open(os.path.join(d, "N%d.json" % n), "w") as fh:
        json.dump({"n": n, "format": "rows: A B C E V0 V1 V2 (tangent point (A,B,C)/E, direction V)",
                   "source": f["source"], "rows": [[str(t) for t in r] for r in f["rows"]],
                   "min_d2_exact": [str(m.numerator), str(m.denominator)], "min_d2_floor": T.floor_dec(m, 12),
                   "R_lower": T.floor_dec(Rlo, 9) if Rlo is not None else None,
                   "float_x_theta_phi_alpha": f["x"]}, fh, indent=1)
    return {"n": n, "source": f["source"], "exact_ok": exact_ok, "stored_equal": bool(f.get("stored_equal", True)),
            "min_d2_floor": T.floor_dec(m, 12), "argmin_pair": list(arg) if arg else None,
            "R_lower": T.floor_dec(Rlo, 9) if Rlo is not None else None,
            "R_lower_float": float(Rlo) if Rlo is not None else None,
            "ring_p_n": ring_p(n), "ring_p_n_minus_1": ring_p(n - 1),
            "published_lower": str(pub) if pub is not None else None,
            "record": bool(Rlo is not None and pub is not None and Rlo > pub + RECORD_MARGIN),
            "improvement_over_published": float(Rlo - pub) if (Rlo is not None and pub is not None) else None,
            "proven_upper": str(up) if up is not None else None,
            "below_upper": bool(Rlo is not None and (up is None or Rlo < up)),
            "t": t_stat(n, m), "t_ring": t_ring(n), "gain_over_ring": gain_over_ring(n, m),
            "N_times_R": n * float(Rlo) if Rlo is not None else None,
            "file": "final/cyl_ball_N%d.txt" % n}


# ----------------------------------------------------------------------------- grading

def grade(R):
    g1 = bool(R["gates"].get("G1_tests"))
    sound, why = True, []
    for k, r in R["per_n"].items():
        if r.get("error"):
            sound = False
            why.append("N=%s: exception in the study" % k)
        if r.get("certified"):
            if not r.get("certificates_valid") or not r.get("float_exact_consistent"):
                sound = False
                why.append("N=%s: certificate invalid or float/exact mismatch" % k)
            if r.get("below_proven_upper") is False:
                sound = False
                why.append("N=%s: certified radius not below the proven upper bound" % k)
    if not R.get("drop_pass_consistent", True):
        sound = False
        why.append("drop pass: an invalid certificate or a float/exact mismatch")
    for k, f in R["final"].items():
        if not f.get("exact_ok") or not f.get("stored_equal"):
            sound = False
            why.append("N=%s: final certificate does not re-verify" % k)
        if f.get("below_upper") is False:
            sound = False
            why.append("N=%s: final radius not below the proven upper bound" % k)
    g2 = all(bool(R["per_n"].get(str(n), {}).get("reach_ok")) for n in CONTROLS)
    R["gates"].update({"G2_controls": g2, "G3_sound": sound, "G3_failures": why})
    valid = g1 and sound
    R["records"] = sorted(int(k) for k, f in R["final"].items() if f.get("record")) if valid else []
    R["records_valid"] = valid
    missing = [n for n in TREND_NS if str(n) not in R["final"]]
    R["no_certificate_for"] = missing
    R["P1_records_at_least_%d" % P1_MIN_RECORDS] = len([n for n in R["records"] if n in TREND_NS]) >= P1_MIN_RECORDS
    gains = {int(k): f["gain_over_ring"] for k, f in R["final"].items() if int(k) in TREND_NS}
    R["trend"] = trend_verdict(gains)
    if not valid:
        v = "UNVALIDATED_BUG"
    elif not g2:
        v = "UNVALIDATED_SEARCH"
    else:
        v = "TREND_" + R["trend"]["category"]
    R["verdict"] = v
    R["note"] = ("Exact certificates are claims; float values are not. Lower bounds can only underestimate R_N, so "
                 "GROWING is evidence (not proof) that the best gain over the ring rises with N in this range, while "
                 "FLAT or SHRINKING may only mean the search weakens as N grows. Nothing here bounds N R_N above.")
    return R


# ----------------------------------------------------------------------------- driver

def fetch_tanlines(dirpath):
    out = {}
    for name in ("tanlines.py", "test_tanlines.py"):
        path = os.path.join(dirpath, name)
        if not os.path.exists(path):
            with urllib.request.urlopen(RAW % (PIN, name), timeout=120) as r:
                data = r.read()
            with open(path, "wb") as f:
                f.write(data)
        with open(path, "rb") as f:
            out[name] = hashlib.sha256(f.read()).hexdigest()
    return out


def run_tests(out_dir):
    try:
        r = subprocess.run([sys.executable, "-m", "unittest", "-v", "test_tanlines", "test_trend"], cwd=HERE,
                           capture_output=True, text=True, timeout=2400)
        txt = r.stdout + r.stderr + "\ntests exit %d\n" % r.returncode
        ok = r.returncode == 0
    except Exception as e:  # pragma: no cover
        txt = "tests failed to run: %r\ntests exit -1\n" % (e,)
        ok = False
    with open(os.path.join(out_dir, "tests.txt"), "w") as f:
        f.write(txt)
    return ok


def main():
    global T
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--schedule", default=DEFAULT_SCHEDULE)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    R = {"study": "balltrend", "seed": args.seed, "workers": args.workers, "schedule": args.schedule,
         "tanlines_commit": PIN, "python": sys.version.split()[0], "numpy": np.__version__,
         "gates": {}, "per_n": {}, "final": {}}

    def save(name="results_partial.json"):
        with open(os.path.join(args.out_dir, name), "w") as f:
            json.dump(R, f, indent=1)

    R["tanlines_sha256"] = fetch_tanlines(HERE)
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    importlib.invalidate_caches()
    T = importlib.import_module("tanlines")
    try:
        import scipy
        R["scipy"] = scipy.__version__
    except Exception:
        pass
    configure()
    R["gates"]["G1_tests"] = run_tests(args.out_dir)
    log("G1 tests", R["gates"]["G1_tests"])
    save()
    rng = np.random.default_rng([args.seed, 4242])
    done_x = {}
    for item in args.schedule.split(","):
        n, budget = item.split(":")
        n, budget = int(n), float(budget)
        t0 = time.time()
        seeds = []
        if (n - 1) in done_x:
            try:
                seeds = grow_seeds(done_x[n - 1], n, rng)
            except Exception:
                seeds = []
        SEEDS[n] = seeds
        seed_s = time.time() - t0
        try:
            r = T.study(n, max(budget - seed_s, 60.0), args.workers, args.seed, args.out_dir)
        except Exception:
            r = {"n": n, "found": False, "error": traceback.format_exc()[-2000:]}
        r["seeds"] = len(seeds)
        r["seed_best_s"] = max([s for s, _ in seeds], default=None)
        r["seed_seconds"] = round(seed_s, 1)
        R["per_n"][str(n)] = r
        if r.get("certified"):
            c = load_cert(args.out_dir, n)
            if c and c.get("ok"):
                done_x[n] = c["x"]
        log("N=%d starts %s seeds %d best_s %s R_cert %s record %s" % (
            n, r.get("starts"), len(seeds), r.get("polished_best_s"), r.get("cert_R_lower"), r.get("record")))
        save()
    finals, consistent, sources = final_pass(args.out_dir, [n for n in TREND_NS if str(n) in R["per_n"]], rng)
    R["drop_pass_consistent"] = consistent
    R["candidates_by_source"] = {str(n): s for n, s in sources.items()}
    for n, f in sorted(finals.items()):
        R["final"][str(n)] = final_entry(n, f, args.out_dir)
        log("final N=%d R_lower %s source %s record %s gain %.4f" % (
            n, R["final"][str(n)]["R_lower"], f["source"], R["final"][str(n)]["record"],
            R["final"][str(n)]["gain_over_ring"]))
    grade(R)
    save("results.json")
    log("VERDICT", R["verdict"], "records", R["records"], "trend", json.dumps(R["trend"]),
        "gates", json.dumps(R["gates"]))


if __name__ == "__main__":
    main()
