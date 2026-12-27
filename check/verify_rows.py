#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""verify_rows.py: an independent exact re-check of the cylinders-around-a-ball certificates.

Written from scratch on 2026-12-27, separately from tanlines.py and multiring.py (it shares no code with them).
Python standard library only; integers and fractions only, no floating point in any decision.

Each certificate file has one line per cylinder axis, scaled to the unit sphere: seven integers
    A B C E V0 V1 V2
meaning the line through the point (A, B, C)/E with direction (V0, V1, V2).  For each file and claimed radius R:

  1. every row has E > 0, A^2 + B^2 + C^2 = E^2 (the point is on the unit sphere) and V.(A,B,C) = 0 with V != 0
     (the line is tangent to the sphere there);
  2. every pair of lines is at distance >= tau = 2R/(1+R), tested exactly as d^2 >= tau^2.

N cylinders of radius R touch the unit ball without overlapping iff their axes, scaled by 1/(1+R), are N lines
tangent to the unit sphere at pairwise distance >= 2R/(1+R).  So a pass proves R_N >= R.

Distances use a different route from the original checkers: |U x W|^2 by the Lagrange identity
|U|^2 |W|^2 - (U.W)^2, the triple product by the six-term Sarrus rule, and for parallel lines
|w x U|^2 = |w|^2 |U|^2 - (w.U)^2.

The files are fetched from the public repository munimtechnologies/cylinders-around-ball (they are added there
after this job is filed, so it waits for them).  Made with AI agents for MV2, Munim, Inc.
"""
import argparse
import hashlib
import json
import multiprocessing as mproc
import os
import sys
import time
import urllib.request
from fractions import Fraction

REPO_RAW = "https://raw.githubusercontent.com/munimtechnologies/cylinders-around-ball/main/"

# (label, repo path, claimed R as printed in the job outputs).  The claims are copied from the jobs' stdout and
# results.json: ball9-v1 stdout (R_cert), balltrend-v1 final/N*.json (R_lower), ballmulti-v1 results.json
# (exact.R_cert_floor).
CLAIMS = [
    ("ball9 N5", "results/ball9-v1/configs/cyl_ball_N5.txt", "1.452899416"),
    ("ball9 N6", "results/ball9-v1/configs/cyl_ball_N6.txt", "1.093070310"),
    ("ball9 N7", "results/ball9-v1/configs/cyl_ball_N7.txt", "0.846934683"),
    ("ball9 N8", "results/ball9-v1/configs/cyl_ball_N8.txt", "0.706674467"),
    ("ball9 N9", "results/ball9-v1/configs/cyl_ball_N9.txt", "0.611963064"),
    ("ball9 N10", "results/ball9-v1/configs/cyl_ball_N10.txt", "0.545153895"),
    ("ball9 N11", "results/ball9-v1/configs/cyl_ball_N11.txt", "0.494428475"),
    ("ball9 N12", "results/ball9-v1/configs/cyl_ball_N12.txt", "0.462475210"),
    ("balltrend N13", "results/balltrend-v1/final/cyl_ball_N13.txt", "0.397590609"),
    ("balltrend N14", "results/balltrend-v1/final/cyl_ball_N14.txt", "0.367514418"),
    ("balltrend N15", "results/balltrend-v1/final/cyl_ball_N15.txt", "0.351357506"),
    ("balltrend N16", "results/balltrend-v1/final/cyl_ball_N16.txt", "0.321233056"),
    ("balltrend N17", "results/balltrend-v1/final/cyl_ball_N17.txt", "0.302641435"),
    ("balltrend N18", "results/balltrend-v1/final/cyl_ball_N18.txt", "0.285846867"),
    ("balltrend N19", "results/balltrend-v1/final/cyl_ball_N19.txt", "0.267944927"),
    ("balltrend N20", "results/balltrend-v1/final/cyl_ball_N20.txt", "0.258224133"),
    ("balltrend N21", "results/balltrend-v1/final/cyl_ball_N21.txt", "0.243882335"),
    ("balltrend N22", "results/balltrend-v1/final/cyl_ball_N22.txt", "0.231461180"),
    ("balltrend N23", "results/balltrend-v1/final/cyl_ball_N23.txt", "0.219912098"),
    ("balltrend N24", "results/balltrend-v1/final/cyl_ball_N24.txt", "0.211789474"),
    ("ballmulti K2 N100", "results/ballmulti-v1/final/cyl_ball_multiring_K2_N100.txt", "0.034260820761529"),
    ("ballmulti K3 N150", "results/ballmulti-v1/final/cyl_ball_multiring_K3_N150.txt", "0.030471675250070"),
    ("ballmulti K4 N200", "results/ballmulti-v1/final/cyl_ball_multiring_K4_N200.txt", "0.024877750184348"),
    ("ballmulti K5 N250", "results/ballmulti-v1/final/cyl_ball_multiring_K5_N250.txt", "0.017896263874431"),
    ("ballmulti K2 N200", "results/ballmulti-v1/final/cyl_ball_multiring_K2_N200.txt", "0.016844113449552"),
    ("ballmulti K3 N300", "results/ballmulti-v1/final/cyl_ball_multiring_K3_N300.txt", "0.015028599366608"),
    ("ballmulti K4 N400", "results/ballmulti-v1/final/cyl_ball_multiring_K4_N400.txt", "0.012756804737845"),
    ("ballmulti K5 N500", "results/ballmulti-v1/final/cyl_ball_multiring_K5_N500.txt", "0.010667879065538"),
    ("ballmulti K2 N400", "results/ballmulti-v1/final/cyl_ball_multiring_K2_N400.txt", "0.008253165695626"),
    ("ballmulti K3 N600", "results/ballmulti-v1/final/cyl_ball_multiring_K3_N600.txt", "0.007478491182383"),
    ("ballmulti K4 N800", "results/ballmulti-v1/final/cyl_ball_multiring_K4_N800.txt", "0.006798935906035"),
    ("ballmulti K5 N1000", "results/ballmulti-v1/final/cyl_ball_multiring_K5_N1000.txt", "0.005294576921571"),
    ("ballmulti K2 N800", "results/ballmulti-v1/final/cyl_ball_multiring_K2_N800.txt", "0.004015237486702"),
    ("ballmulti K3 N1200", "results/ballmulti-v1/final/cyl_ball_multiring_K3_N1200.txt", "0.003771096652566"),
    ("ballmulti K4 N1600", "results/ballmulti-v1/final/cyl_ball_multiring_K4_N1600.txt", "0.002921524694696"),
    ("ballmulti K5 N2000", "results/ballmulti-v1/final/cyl_ball_multiring_K5_N2000.txt", "0.002926549589590"),
    ("ballmulti K2 N1600", "results/ballmulti-v1/final/cyl_ball_multiring_K2_N1600.txt", "0.001992305701877"),
    ("ballmulti K3 N2400", "results/ballmulti-v1/final/cyl_ball_multiring_K3_N2400.txt", "0.001918416551930"),
    ("ballmulti K4 N3200", "results/ballmulti-v1/final/cyl_ball_multiring_K4_N3200.txt", "0.001328270590290"),
    ("ballmulti K2 N3200", "results/ballmulti-v1/final/cyl_ball_multiring_K2_N3200.txt", "0.001014572966465"),
    ("ballmulti K5 N4000", "results/ballmulti-v1/final/cyl_ball_multiring_K5_N4000.txt", "0.001566226425497"),
]

EXACT_MIN_MAX_N = 30          # the exact minimum squared distance (a Fraction) is computed for files this small
CONTROL_MAX_N = 500           # the negative control (claim inflated by 1e-6) is run for files this small
INFLATE = Fraction(1000001, 1000000)
T0 = time.time()


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


# ---------------------------------------------------------------------------- parsing and per-row checks

def parse_rows(text):
    rows = []
    for k, line in enumerate(text.splitlines()):
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 7:
            raise ValueError("line %d has %d fields, expected 7" % (k + 1, len(parts)))
        rows.append(tuple(int(p) for p in parts))
    return rows


def row_ok(r):
    A, B, C, E, V0, V1, V2 = r
    if E <= 0:
        return False
    if A * A + B * B + C * C - E * E != 0:
        return False
    if V0 * A + V1 * B + V2 * C != 0:
        return False
    return not (V0 == 0 and V1 == 0 and V2 == 0)


def tau_sq_of_R(R):
    """tau = 2R/(1+R); returns tau^2 as a Fraction."""
    R = Fraction(R)
    tau = 2 * R / (1 + R)
    return tau * tau


# ---------------------------------------------------------------------------- pair distances (exact)

def pair_num_den(r1, r2):
    """Squared distance of the two lines as an exact (numerator, denominator) pair of non-negative integers."""
    A1, B1, C1, E1, U0, U1, U2 = r1
    A2, B2, C2, E2, W0, W1, W2 = r2
    # w = P2 - P1 scaled by E1 E2
    w0 = A2 * E1 - A1 * E2
    w1 = B2 * E1 - B1 * E2
    w2 = C2 * E1 - C1 * E2
    uu = U0 * U0 + U1 * U1 + U2 * U2
    ww = W0 * W0 + W1 * W1 + W2 * W2
    uw = U0 * W0 + U1 * W1 + U2 * W2
    g = uu * ww - uw * uw                      # |U x W|^2 by the Lagrange identity
    s = E1 * E2
    s2 = s * s
    if g != 0:
        # det [w; U; W] by Sarrus
        det = (w0 * U1 * W2 + w1 * U2 * W0 + w2 * U0 * W1
               - w2 * U1 * W0 - w1 * U0 * W2 - w0 * U2 * W1)
        return det * det, g * s2
    # parallel lines: |w x U|^2 = |w|^2 |U|^2 - (w.U)^2
    wl = w0 * w0 + w1 * w1 + w2 * w2
    wu = w0 * U0 + w1 * U1 + w2 * U2
    return wl * uu - wu * wu, uu * s2


_ROWS = None


def _init(rows):
    global _ROWS
    _ROWS = rows


def _work(args):
    """Rows i0..i1-1 against every later row.  Counts pairs with d^2 < p/q; tracks the smallest d^2."""
    i0, i1, p, q, want_exact = args
    rows = _ROWS
    n = len(rows)
    bad, first = 0, None
    best_num, best_den = None, None
    for i in range(i0, i1):
        ri = rows[i]
        for j in range(i + 1, n):
            num, den = pair_num_den(ri, rows[j])
            if q * num < p * den:
                bad += 1
                if first is None:
                    first = (i, j)
            if best_num is None or num * best_den < best_num * den:
                best_num, best_den = num, den
    return bad, first, best_num, best_den


def check_pairs(rows, tau_sq, workers=1, want_exact=False):
    p, q = tau_sq.numerator, tau_sq.denominator
    n = len(rows)
    total = n * (n - 1) // 2
    target = max(1, total // (8 * max(1, workers)))
    chunks, i0, acc = [], 0, 0
    for i in range(n):
        acc += n - 1 - i
        if acc >= target or i == n - 1:
            chunks.append((i0, i + 1, p, q, want_exact))
            i0, acc = i + 1, 0
    if workers > 1 and n > 200:
        with mproc.Pool(workers, initializer=_init, initargs=(rows,)) as pool:
            res = pool.map(_work, chunks)
    else:
        _init(rows)
        res = [_work(c) for c in chunks]
    bad = sum(r[0] for r in res)
    firsts = [r[1] for r in res if r[1] is not None]
    bn, bd = None, None
    for r in res:
        if r[2] is None:
            continue
        if bn is None or r[2] * bd < bn * r[3]:
            bn, bd = r[2], r[3]
    return {"pairs": total, "failing_pairs": bad, "first_failing_pair": firsts[0] if firsts else None,
            "min_num": bn, "min_den": bd}


def R_from_d2_float(num, den):
    """Float value of sqrt(m)/(2 - sqrt(m)) for m = num/den, for reporting only (never used to decide)."""
    m = num / den                          # Python int/int true division is correctly rounded for big ints
    t = m ** 0.5
    return t / (2 - t)


# ---------------------------------------------------------------------------- fetching

def fetch(path, deadline, cache_dir):
    try:
        os.makedirs(cache_dir, exist_ok=True)
    except OSError:
        cache_dir = "/tmp/rows"
        os.makedirs(cache_dir, exist_ok=True)
    local = os.path.join(cache_dir, path.replace("/", "__"))
    if os.path.exists(local):
        with open(local, "rb") as fh:
            return fh.read()
    url = REPO_RAW + path
    last = None
    while True:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "cyl-ball-verifier/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            with open(local, "wb") as fh:
                fh.write(data)
            return data
        except Exception as e:  # 404 until the files are published, or a network hiccup
            last = repr(e)
        if time.time() > deadline:
            raise RuntimeError("could not fetch %s before the deadline: %s" % (url, last))
        time.sleep(300)


# ---------------------------------------------------------------------------- driver

def run_tests(out_dir):
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    r = subprocess.run([sys.executable, "-m", "unittest", "-v", "test_verify_rows"], cwd=here,
                       capture_output=True, text=True, timeout=1800)
    with open(os.path.join(out_dir, "tests.txt"), "w") as fh:
        fh.write(r.stdout + r.stderr + "\ntests exit %d\n" % r.returncode)
    return r.returncode == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--wait-minutes", type=float, default=240.0)
    ap.add_argument("--cache-dir", default="/data/rows")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    out = {"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "repo": REPO_RAW,
           "method": "exact integers; Lagrange identity and Sarrus determinant; claim R checked as d^2 >= (2R/(1+R))^2",
           "files": []}
    out["tests_ok"] = run_tests(a.out_dir)
    log("tests", out["tests_ok"])
    deadline = time.time() + 60 * a.wait_minutes
    for label, path, claim in CLAIMS:
        e = {"label": label, "path": path, "claim_R": claim}
        try:
            data = fetch(path, deadline, a.cache_dir)
            e["sha256"] = hashlib.sha256(data).hexdigest()
            e["bytes"] = len(data)
            rows = parse_rows(data.decode("ascii"))
            e["N"] = len(rows)
            bad_rows = [k for k, r in enumerate(rows) if not row_ok(r)]
            e["rows_ok"] = not bad_rows
            e["bad_rows"] = bad_rows[:10]
            t0 = time.time()
            res = check_pairs(rows, tau_sq_of_R(Fraction(claim)), a.workers)
            e["pairs"] = res["pairs"]
            e["failing_pairs"] = res["failing_pairs"]
            e["first_failing_pair"] = res["first_failing_pair"]
            e["min_d2_float"] = res["min_num"] / res["min_den"]
            e["R_from_min_float"] = R_from_d2_float(res["min_num"], res["min_den"])
            if len(rows) <= EXACT_MIN_MAX_N:
                m = Fraction(res["min_num"], res["min_den"])
                e["min_d2_exact"] = [str(m.numerator), str(m.denominator)]
            e["ok"] = bool(e["rows_ok"] and res["failing_pairs"] == 0)
            if len(rows) <= CONTROL_MAX_N:
                ctl = check_pairs(rows, tau_sq_of_R(Fraction(claim) * INFLATE), a.workers)
                e["control_inflated_claim_fails"] = bool(ctl["failing_pairs"] > 0)
            e["seconds"] = round(time.time() - t0, 1)
        except Exception as ex:
            e["error"] = repr(ex)
            e["ok"] = False
        out["files"].append(e)
        log(label, "N", e.get("N"), "ok", e["ok"], "fail", e.get("failing_pairs"), "R_min %.12g" % e.get("R_from_min_float", float("nan")),
            "claim", claim, "ctl", e.get("control_inflated_claim_fails"), e.get("error", ""))
        with open(os.path.join(a.out_dir, "check_partial.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    files = out["files"]
    ctl = [f["control_inflated_claim_fails"] for f in files if "control_inflated_claim_fails" in f]
    out["all_ok"] = bool(out["tests_ok"] and files and all(f["ok"] for f in files))
    out["controls_ok"] = bool(ctl and all(ctl))
    out["n_files"] = len(files)
    out["n_ok"] = sum(1 for f in files if f["ok"])
    out["errors"] = [f["label"] for f in files if "error" in f]
    out["minutes"] = round((time.time() - T0) / 60, 1)
    if out["errors"] and all("could not fetch" in f.get("error", "") for f in files if "error" in f):
        status = "NOT_PUBLISHED" if out["n_ok"] == 0 else "PARTIAL_NOT_PUBLISHED"
    elif out["all_ok"] and out["controls_ok"]:
        status = "ALL_CONFIRMED"
    else:
        status = "DISAGREEMENT"
    out["status"] = status
    with open(os.path.join(a.out_dir, "check.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    log("STATUS ballcheck", status, "ok %d/%d" % (out["n_ok"], out["n_files"]), "controls", out["controls_ok"])


if __name__ == "__main__":
    main()
