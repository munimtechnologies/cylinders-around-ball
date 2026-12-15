#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""ball9: how large can N equal cylinders touching a unit ball be, and can a ninth cylinder
be inserted into the ring of eight?

Setup papers (credit):
  Matic, Radoicic, Spomer, "Insertion and expansion of cylinders around the unit ball",
  arXiv:2610.13972 (the case n = 8 is open; conjectured impossible), verifier github.com/maticivan/cylie.
  Glazyrin, "Upper bounds for packings of cylinders around the unit sphere", arXiv:2611.00251
  (Table 1: best known lower and upper bounds on R_N).

Model.  N non-overlapping cylinders of radius R touching the unit ball  <=>  N lines tangent to
the unit sphere with pairwise distances >= tau, where tau = 2R/(1+R), R = tau/(2-tau).
The ring of n parallel cylinders has tau = 2 sin(pi/n).  Inserting a ninth cylinder into the
ring of eight is possible iff nine tangent lines exist with all squared distances >= 2 - sqrt(2).

This program (a) searches numerically (multi-start SLSQP on the max-min problem) and
(b) turns the best configuration into integers "A B C E V0 V1 V2" per line (the format of
Section 6 of arXiv:2610.13972: tangent point (A,B,C)/E with A^2+B^2+C^2=E^2, direction V with
A V0+B V1+C V2=0) and computes the minimum squared distance in exact rational arithmetic.
Only the exact numbers are claims.  Made with AI agents for MV2, Munim, Inc.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import math
import multiprocessing as mp
import subprocess
import sys
import time
import traceback
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt

import numpy as np
from scipy.optimize import minimize

SEED = 20261215
PAR_EPS = 1e-20          # |v_i x v_j|^2 below this: treated as exactly parallel (float code only)
NEARPAR = 1e-16          # search results with a pair below this are not kept
SCALES = (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 8)
DEFAULT_SCHEDULE = "5:240,6:400,7:300,8:900,10:900,9:7200,11:600,12:600"

# Published values (Glazyrin arXiv:2611.00251 Table 1 and the sources it cites).
PUBLISHED_LOWER = {5: "1.45289", 6: "1.0930703309", 7: "0.846934", 8: "0.67149", 9: "0.519803",
                   10: "0.519803", 11: "0.447213", 12: "0.392239"}
PROVEN_UPPER = {4: "2.41421357", 5: "39/25", 6: "1203/845", 7: "0.9978", 8: "14558721/18995711",
                9: "0.726", 10: "0.642", 11: "0.577", 12: "0.526"}
REACH = {5: "1.4528", 6: "1.0930", 7: "0.8469", 8: "0.6714"}
RECORD_MARGIN = Fraction(1, 100000)


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


T0 = time.time()


# ----------------------------------------------------------------------------- float geometry

def lines(x):
    """x[..., 3n] = (theta, phi, alpha) per line -> tangent points p[..., n, 3], unit directions v."""
    th = x[..., 0::3]
    ph = x[..., 1::3]
    al = x[..., 2::3]
    st, ct = np.sin(th), np.cos(th)
    sp, cp = np.sin(ph), np.cos(ph)
    sa, ca = np.sin(al), np.cos(al)
    p = np.stack([st * cp, st * sp, ct], axis=-1)
    v = np.stack([ca * ct * cp - sa * sp, ca * ct * sp + sa * cp, -ca * st], axis=-1)
    return p, v


def dist2_pv(p, v, I, J, with_den=False):
    """Squared distances between the lines p_i + t v_i for all pairs (I, J). v must be unit."""
    pi, pj = p[..., I, :], p[..., J, :]
    vi, vj = v[..., I, :], v[..., J, :]
    c = np.cross(vi, vj)
    d = pj - pi
    den = np.sum(c * c, axis=-1)
    num = np.sum(c * d, axis=-1) ** 2
    dv = np.sum(d * vi, axis=-1)
    par = np.sum(d * d, axis=-1) - dv * dv
    safe = den > PAR_EPS
    out = np.where(safe, num / np.where(safe, den, 1.0), par)
    if with_den:
        return out, den
    return out


def dist2(x, I, J):
    p, v = lines(x)
    return dist2_pv(p, v, I, J)


def jac_dist2(x, I, J, h=1e-6):
    """Central-difference Jacobian of dist2, shape (pairs, 3n), in two batched evaluations."""
    n3 = x.size
    E = np.eye(n3) * h
    up = dist2(x[None, :] + E, I, J)
    dn = dist2(x[None, :] - E, I, J)
    return ((up - dn) / (2.0 * h)).T


def omega(n):
    s = math.sin(math.pi / n)
    return s / (1.0 - s)


def radius_from_tau(tau):
    return tau / (2.0 - tau)


# ----------------------------------------------------------------------------- local solvers

def maximin(x0, I, J, maxiter=300, ftol=1e-12):
    """Maximise s subject to dist2_ij(x) >= s. Returns (x, s) with s recomputed from x."""
    x0 = np.asarray(x0, dtype=float)
    n3 = x0.size
    s0 = float(np.min(dist2(x0, I, J)))
    z0 = np.concatenate([x0, [s0]])
    g = np.zeros(n3 + 1)
    g[-1] = -1.0

    def fun(z):
        return -z[-1]

    def fjac(z):
        return g

    def con(z):
        return dist2(z[:-1], I, J) - z[-1]

    def cjac(z):
        Jm = np.empty((I.size, n3 + 1))
        Jm[:, :n3] = jac_dist2(z[:-1], I, J)
        Jm[:, -1] = -1.0
        return Jm

    res = minimize(fun, z0, jac=fjac, method="SLSQP",
                   constraints=[{"type": "ineq", "fun": con, "jac": cjac}],
                   bounds=[(None, None)] * n3 + [(0.0, 4.0)],
                   options={"maxiter": int(maxiter), "ftol": ftol})
    x = np.asarray(res.x[:-1], dtype=float)
    if not np.all(np.isfinite(x)):
        return x0, s0
    s = float(np.min(dist2(x, I, J)))
    if not (s >= s0):
        return x0, s0
    return x, s


def spread(x0, I, J, iters=60, eps=0.02):
    """A few L-BFGS steps on a repulsive energy, to spread the lines before the max-min solve."""

    def f(x):
        d2 = dist2(x, I, J)
        w = 1.0 / (d2 + eps)
        return float(np.sum(w)), -(w * w) @ jac_dist2(x, I, J)

    res = minimize(f, np.asarray(x0, dtype=float), jac=True, method="L-BFGS-B",
                   options={"maxiter": int(iters)})
    x = np.asarray(res.x, dtype=float)
    return x if np.all(np.isfinite(x)) else np.asarray(x0, dtype=float)


# ----------------------------------------------------------------------------- starting points

def pack(th, ph, al):
    n = len(th)
    x = np.empty(3 * n)
    x[0::3] = th
    x[1::3] = ph
    x[2::3] = al
    return x


def random_x(n, rng):
    return pack(np.arccos(rng.uniform(-1.0, 1.0, n)), rng.uniform(0.0, 2 * np.pi, n),
                rng.uniform(0.0, np.pi, n))


def sym_x(n, rng):
    """m-fold rotational symmetry about the z axis (plus one free line when m divides n-1)."""
    cands = [m for m in (2, 3, 4, 5, 6) if n % m == 0 and n // m >= 1]
    cands += [-m for m in (2, 3, 4, 5, 6) if (n - 1) % m == 0 and (n - 1) // m >= 1]
    if not cands:
        return random_x(n, rng)
    m = int(cands[int(rng.integers(len(cands)))])
    extra = m < 0
    m = abs(m)
    k = (n - 1) // m if extra else n // m
    base = random_x(k, rng)
    th, ph, al = [], [], []
    for j in range(m):
        th.extend(base[0::3])
        ph.extend(base[1::3] + 2 * np.pi * j / m)
        al.extend(base[2::3])
    if extra:
        e = random_x(1, rng)
        th.append(e[0])
        ph.append(e[1])
        al.append(e[2])
    return pack(np.array(th), np.array(ph), np.array(al)) + 0.01 * rng.normal(size=3 * n)


def band_x(n, rng):
    """Two latitude bands with evenly spaced longitudes and a common tilt each (pinwheel-like)."""
    n1 = n // 2 + (int(rng.integers(2)) if n % 2 else 0)
    n2 = n - n1
    lat = rng.uniform(0.05, 1.0)
    lat2 = lat if rng.uniform() < 0.5 else rng.uniform(0.05, 1.0)
    th = np.concatenate([np.full(n1, np.pi / 2 - lat), np.full(n2, np.pi / 2 + lat2)])
    ph = np.concatenate([2 * np.pi * np.arange(n1) / max(n1, 1) + rng.uniform(0, 2 * np.pi),
                         2 * np.pi * np.arange(n2) / max(n2, 1) + rng.uniform(0, 2 * np.pi)])
    al = np.concatenate([np.full(n1, rng.uniform(0, np.pi)), np.full(n2, rng.uniform(0, np.pi))])
    return pack(th, ph, al) + 0.05 * rng.normal(size=3 * n)


def ring1_x(n, rng):
    """The parallel ring of n-1 lines plus one random line, strongly perturbed."""
    k = n - 1
    e = random_x(1, rng)
    th = np.concatenate([np.full(k, np.pi / 2), [e[0]]])
    ph = np.concatenate([2 * np.pi * np.arange(k) / k, [e[1]]])
    al = np.concatenate([np.zeros(k), [e[2]]])
    return pack(th, ph, al) + rng.uniform(0.05, 0.4) * rng.normal(size=3 * n)


MODES = ("random", "spread", "sym", "band", "ring1", "perturb")
WEIGHTS = (0.20, 0.20, 0.15, 0.10, 0.10, 0.25)


def make_start(mode, n, rng, tops, I, J):
    if mode == "random":
        return random_x(n, rng)
    if mode == "spread":
        return spread(random_x(n, rng), I, J)
    if mode == "sym":
        return sym_x(n, rng)
    if mode == "band":
        return band_x(n, rng)
    if mode == "ring1":
        return ring1_x(n, rng)
    base = np.asarray(tops[int(rng.integers(len(tops)))][1], dtype=float)
    return base + (10.0 ** rng.uniform(-2.5, -0.5)) * rng.normal(size=3 * n)


def merge_tops(tops, new, k=16):
    allv = sorted(list(tops) + list(new), key=lambda t: -t[0])
    out = []
    for s, x in allv:
        if all(abs(s - s2) > 1e-9 for s2, _ in out):
            out.append((float(s), list(x)))
        if len(out) >= k:
            break
    return out


def worker(args):
    n, seed_tuple, seconds, tops = args
    rng = np.random.default_rng(list(seed_tuple))
    I, J = np.triu_indices(n, 1)
    t_end = time.time() + seconds
    w = np.array(WEIGHTS, dtype=float)
    if not tops:
        w[MODES.index("perturb")] = 0.0
    w = w / w.sum()
    best, hist, counts, bestmode = [], Counter(), Counter(), {}
    errors = nearpar = 0
    while time.time() < t_end:
        mode = MODES[int(rng.choice(len(MODES), p=w))]
        try:
            x0 = make_start(mode, n, rng, tops, I, J)
            x, s = maximin(x0, I, J)
            p, v = lines(x)
            d2, den = dist2_pv(p, v, I, J, with_den=True)
            if float(np.min(den)) < NEARPAR:
                nearpar += 1
                continue
            s = float(np.min(d2))
        except Exception:
            errors += 1
            continue
        counts[mode] += 1
        hist["%.6f" % s] += 1
        if s > bestmode.get(mode, -1.0):
            bestmode[mode] = s
        if len(best) < 8 or s > best[-1][0]:
            best = merge_tops(best, [(s, x.tolist())], k=8)
    return {"best": best, "hist": dict(hist), "counts": dict(counts), "bestmode": bestmode,
            "errors": errors, "nearpar": nearpar}


def search(n, budget, workers, seed, round_s=45.0):
    t0 = time.time()
    tops, hist, counts, bestmode = [], Counter(), Counter(), {}
    errors = nearpar = rnd = 0
    pool = mp.Pool(workers) if workers > 1 else None
    try:
        while True:
            left = budget - (time.time() - t0)
            if left < 0.5:
                break
            secs = min(round_s, left)
            jobs = [(n, (seed, n, rnd, w), secs, tops[:8]) for w in range(workers)]
            results = pool.map(worker, jobs) if pool else [worker(j) for j in jobs]
            for r in results:
                tops = merge_tops(tops, r["best"])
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


# ----------------------------------------------------------------------------- exact arithmetic

def exact_pair_d2(r1, r2):
    """Exact squared distance between two lines given as rows (A, B, C, E, V0, V1, V2)."""
    A, B, C, E, V0, V1, V2 = r1
    A2, B2, C2, E2, W0, W1, W2 = r2
    D = (A2 * E - A * E2, B2 * E - B * E2, C2 * E - C * E2)       # (p2 - p1) * E * E2
    c = (V1 * W2 - V2 * W1, V2 * W0 - V0 * W2, V0 * W1 - V1 * W0)
    cc = c[0] * c[0] + c[1] * c[1] + c[2] * c[2]
    EE = (E * E2) ** 2
    if cc != 0:
        nn = c[0] * D[0] + c[1] * D[1] + c[2] * D[2]
        return Fraction(nn * nn, EE * cc)
    VV = V0 * V0 + V1 * V1 + V2 * V2
    DV = D[0] * V0 + D[1] * V1 + D[2] * V2
    DD = D[0] * D[0] + D[1] * D[1] + D[2] * D[2]
    return Fraction(DD * VV - DV * DV, EE * VV)


def rows_valid(rows):
    for r in rows:
        if len(r) != 7 or any(type(t) is not int for t in r):
            return False
        A, B, C, E, V0, V1, V2 = r
        if E <= 0 or A * A + B * B + C * C != E * E:
            return False
        if (V0, V1, V2) == (0, 0, 0) or A * V0 + B * V1 + C * V2 != 0:
            return False
    return True


def exact_min_d2(rows):
    """(valid, minimum squared distance as a Fraction, pair attaining it)."""
    if not rows_valid(rows):
        return False, None, None
    best, arg = None, None
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            d2 = exact_pair_d2(rows[i], rows[j])
            if best is None or d2 < best:
                best, arg = d2, (i, j)
    return True, best, arg


def ge_2_minus_sqrt2(m):
    """Exact test m >= 2 - sqrt(2) = 4 sin^2(pi/8) for a rational m."""
    return m >= 2 or (2 - m) ** 2 <= 2


def ring_r(n):
    """The rational r_n >= 4 sin^2(pi/n) of Lemma 6.4 in arXiv:2610.13972 (uses pi < 355/113)."""
    Y = Fraction(710, 113 * n)
    return Y ** 2 - Y ** 4 / 12 + Y ** 6 / 360


def tau_lower(m):
    """A rational lower bound for sqrt(m), 15 decimals."""
    return Fraction(isqrt((m.numerator * 10 ** 30) // m.denominator), 10 ** 15)


def radius_lower(m):
    """A rational lower bound for R = tau/(2 - tau), tau = sqrt(m); None if tau >= 2."""
    t = tau_lower(m)
    if t >= 2:
        return None
    return t / (2 - t)


def floor_dec(fr, digits=9):
    k = (fr.numerator * 10 ** digits) // fr.denominator
    sign = "-" if k < 0 else ""
    k = abs(k)
    return "%s%d.%0*d" % (sign, k // 10 ** digits, digits, k % 10 ** digits)


def rotate_safe(p, v, rng):
    """Rotate the configuration so that no tangent point is near the north pole."""
    for _ in range(500):
        if float(np.max(p[:, 2])) <= 0.9:
            return p, v
        Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        p2, v2 = p @ Q.T, v @ Q.T
        if float(np.max(p2[:, 2])) <= 0.9:
            return p2, v2
    return p, v


def rationalize(p, v, q):
    """Rows (A, B, C, E, V0, V1, V2) of Python ints near the float lines (p, v), at scale q."""
    q = int(q)
    rows = []
    for k in range(p.shape[0]):
        px, py, pz = float(p[k, 0]), float(p[k, 1]), float(p[k, 2])
        a = int(round(px / (1.0 - pz) * q))
        b = int(round(py / (1.0 - pz) * q))
        A, B, C, E = 2 * a * q, 2 * b * q, a * a + b * b - q * q, a * a + b * b + q * q
        T1 = (q * q - a * a + b * b, -2 * a * b, 2 * a * q)
        T2 = (-2 * a * b, q * q + a * a - b * b, 2 * b * q)
        cx = sum(float(v[k, i]) * (T1[i] / E) for i in range(3))
        cy = sum(float(v[k, i]) * (T2[i] / E) for i in range(3))
        nrm = math.hypot(cx, cy)
        if nrm < 1e-12:
            cx, cy, nrm = 1.0, 0.0, 1.0
        X = int(round(q * cx / nrm))
        Y = int(round(q * cy / nrm))
        if X == 0 and Y == 0:
            X = 1
        V = [X * T1[i] + Y * T2[i] for i in range(3)]
        g = gcd(gcd(A, B), gcd(C, E))
        A, B, C, E = A // g, B // g, C // g, E // g
        gv = gcd(gcd(V[0], V[1]), V[2])
        V = [t // gv for t in V]
        rows.append([int(A), int(B), int(C), int(E), int(V[0]), int(V[1]), int(V[2])])
    return rows


def rows_to_float(rows):
    p = np.array([[r[0] / r[3], r[1] / r[3], r[2] / r[3]] for r in rows], dtype=float)
    v = np.array([[float(r[4]), float(r[5]), float(r[6])] for r in rows], dtype=float)
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return p, v


def certify(x, n, rng):
    """Exact certificates of one float configuration at every scale."""
    I, J = np.triu_indices(n, 1)
    p, v = lines(np.asarray(x, dtype=float))
    p, v = rotate_safe(p, v, rng)
    out = []
    for q in SCALES:
        rows = rationalize(p, v, q)
        ok, m, arg = exact_min_d2(rows)
        if not ok:
            out.append({"scale": q, "ok": False})
            continue
        pf, vf = rows_to_float(rows)
        d2f, denf = dist2_pv(pf, vf, I, J, with_den=True)
        mf = float(np.min(d2f))
        min_den = float(np.min(denf))
        # float cross-check of the exact number; meaningless when two lines are nearly parallel
        well = min_den > 1e-14
        tol = 1e-9 + (1e-14 / math.sqrt(min_den) if well else 0.0)
        out.append({"scale": q, "ok": True, "m": m, "argmin": list(arg), "rows": rows,
                    "float_exact_diff": abs(mf - float(m)), "well_conditioned": bool(well),
                    "float_check_ok": bool((not well) or abs(mf - float(m)) <= tol),
                    "max_digits": max(len(str(abs(t))) for r in rows for t in r)})
    return out


# ----------------------------------------------------------------------------- one N

def study(n, budget, workers, seed, out_dir):
    I, J = np.triu_indices(n, 1)
    rng = np.random.default_rng([seed, n, 999])
    S = search(n, budget, workers, seed)
    res = {"n": n, "budget_s": budget, "elapsed_s": round(S["elapsed_s"], 1), "rounds": S["rounds"],
           "starts": int(sum(S["counts"].values())), "starts_by_mode": S["counts"],
           "best_by_mode_s": {k: float(vv) for k, vv in S["bestmode"].items()},
           "errors": S["errors"], "near_parallel_dropped": S["nearpar"],
           "omega_n_ring": omega(n), "omega_n_minus_1": omega(n - 1)}
    if not S["tops"]:
        res["found"] = False
        return res
    res["found"] = True
    best_s = S["tops"][0][0]
    hist = sorted(((float(k), c) for k, c in S["hist"].items()), reverse=True)
    res["float_best_s"] = best_s
    res["float_best_R"] = radius_from_tau(math.sqrt(best_s))
    res["top_values"] = [[k, c, radius_from_tau(math.sqrt(k)) if k > 0 else 0.0] for k, c in hist[:15]]
    res["hits_within_2e-6_of_best"] = int(sum(c for k, c in hist if k >= best_s - 2e-6))
    res["distinct_values_1e-6"] = len(hist)
    # polish and certify the three best
    cands = []
    for s, x in S["tops"][:3]:
        x = np.asarray(x, dtype=float)
        for _ in range(3):
            try:
                x, s = maximin(x, I, J, maxiter=1000, ftol=1e-15)
            except Exception:
                break
        cands.append((s, x))
    cands.sort(key=lambda t: -t[0])
    res["polished_best_s"] = cands[0][0]
    res["polished_best_R"] = radius_from_tau(math.sqrt(cands[0][0]))
    best_cert, all_certs, consistent, valid = None, [], True, True
    for ci, (s, x) in enumerate(cands):
        for c in certify(x, n, rng):
            if not c["ok"]:
                valid = False
                all_certs.append({"candidate": ci, "scale": c["scale"], "ok": False})
                continue
            if not c["float_check_ok"]:
                consistent = False
            entry = {"candidate": ci, "scale": c["scale"], "ok": True, "min_d2_floor": floor_dec(c["m"], 12),
                     "well_conditioned": c["well_conditioned"],
                     "max_digits": c["max_digits"], "float_exact_diff": c["float_exact_diff"],
                     "ge_ring_r_n_minus_1": bool(c["m"] >= ring_r(n - 1))}
            if n == 9:
                entry["ge_2_minus_sqrt2"] = bool(ge_2_minus_sqrt2(c["m"]))
            all_certs.append(entry)
            if best_cert is None or c["m"] > best_cert["m"]:
                best_cert = dict(c, candidate=ci, x=[float(t) for t in x])
    res["certificates"] = all_certs
    res["certificates_valid"] = valid
    res["float_exact_consistent"] = consistent
    if best_cert is None:
        res["certified"] = False
        return res
    m = best_cert["m"]
    Rlo = radius_lower(m)
    res["certified"] = True
    res["cert_scale"] = best_cert["scale"]
    res["cert_min_d2_floor"] = floor_dec(m, 12)
    res["cert_tau_lower"] = floor_dec(tau_lower(m), 12)
    res["cert_R_lower"] = floor_dec(Rlo, 9) if Rlo is not None else None
    res["cert_argmin_pair"] = best_cert["argmin"]
    res["cert_file"] = "configs/cyl_ball_N%d.txt" % n
    res["insertion_into_ring_n_minus_1_certified"] = bool(m >= ring_r(n - 1))
    if n == 9:
        res["nine_ge_2_minus_sqrt2"] = bool(ge_2_minus_sqrt2(m))
        res["gap_R_to_omega8"] = (omega(8) - float(Rlo)) if Rlo is not None else None
    if n in PROVEN_UPPER:
        res["proven_upper"] = PROVEN_UPPER[n]
        res["below_proven_upper"] = bool(Rlo is not None and Rlo < Fraction(PROVEN_UPPER[n]))
    if n in PUBLISHED_LOWER:
        pub = Fraction(PUBLISHED_LOWER[n])
        res["published_lower"] = PUBLISHED_LOWER[n]
        res["record"] = bool(Rlo is not None and Rlo > pub + RECORD_MARGIN)
        res["improvement_over_published"] = float(Rlo - pub) if Rlo is not None else None
    if n in REACH:
        res["reach_gate"] = REACH[n]
        res["reach_ok"] = bool(Rlo is not None and Rlo >= Fraction(REACH[n]))
    # files: the paper's own row format, plus everything as JSON
    cdir = os.path.join(out_dir, "configs")
    os.makedirs(cdir, exist_ok=True)
    with open(os.path.join(cdir, "cyl_ball_N%d.txt" % n), "w") as f:
        for r in best_cert["rows"]:
            f.write(" ".join(str(t) for t in r) + "\n")
    with open(os.path.join(cdir, "N%d.json" % n), "w") as f:
        json.dump({"n": n, "format": "rows: A B C E V0 V1 V2 (tangent point (A,B,C)/E, direction V)",
                   "scale": best_cert["scale"], "rows": [[str(t) for t in r] for r in best_cert["rows"]],
                   "min_d2_exact": [str(m.numerator), str(m.denominator)],
                   "min_d2_floor": floor_dec(m, 12), "R_lower": res["cert_R_lower"],
                   "float_x_theta_phi_alpha": best_cert["x"],
                   "top_float": [[s, list(x)] for s, x in S["tops"][:5]]}, f, indent=1)
    return res


# ----------------------------------------------------------------------------- driver

def run_tests(out_dir):
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        r = subprocess.run([sys.executable, "-m", "unittest", "-v", "test_tanlines"], cwd=here,
                           capture_output=True, text=True, timeout=1800)
        txt = r.stdout + r.stderr + "\ntests exit %d\n" % r.returncode
        ok = r.returncode == 0
    except Exception as e:  # pragma: no cover
        txt = "tests failed to run: %r\ntests exit -1\n" % (e,)
        ok = False
    with open(os.path.join(out_dir, "tests.txt"), "w") as f:
        f.write(txt)
    return ok


def grade(R):
    per = R["per_n"]
    g1 = bool(R["gates"].get("G1_tests"))
    sound, why = True, []
    missing = sorted(k for k, r in per.items() if not r.get("found") or not r.get("certified"))
    R["no_certificate_for"] = missing
    for k, r in per.items():
        if k in missing:
            continue
        if not r.get("certificates_valid") or not r.get("float_exact_consistent"):
            sound = False
            why.append("N=%s: certificate invalid or float/exact mismatch" % k)
        if r.get("below_proven_upper") is False:
            sound = False
            why.append("N=%s: certified radius not below the proven upper bound" % k)
    reach, rwhy = True, []
    for n in sorted(REACH):
        r = per.get(str(n))
        if not r or not r.get("reach_ok"):
            reach = False
            rwhy.append("N=%d below %s" % (n, REACH[n]))
    r10 = per.get("10")
    if not r10 or not r10.get("insertion_into_ring_n_minus_1_certified"):
        reach = False
        rwhy.append("N=10: no ten lines at the nine-ring distance (the paper's n=9 insertion)")
    R["gates"].update({"G2_reach": reach, "G2_failures": rwhy, "G3_sound": sound, "G3_failures": why})
    r9 = per.get("9") or {}
    if not (g1 and sound):
        v = "UNVALIDATED_BUG"
    elif r9.get("nine_ge_2_minus_sqrt2"):
        v = "NINE_AT_OMEGA8_CERTIFIED"
    elif reach and r9.get("certified"):
        v = "NINE_NOT_FOUND"
    else:
        v = "UNVALIDATED_SEARCH"
    R["verdict"] = v
    R["records_valid"] = bool(g1 and sound)
    R["records"] = sorted(int(k) for k, r in per.items() if r.get("record")) if (g1 and sound) else []
    R["note"] = ("Exact certificates are claims; float values are not. NINE_AT_OMEGA8_CERTIFIED still needs the "
                 "authors' verifier, an independent check and a human read before any public claim. "
                 "NINE_NOT_FOUND is evidence only, never a proof that insertion is impossible.")
    return R


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--schedule", default=DEFAULT_SCHEDULE)
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    R = {"study": "ball9", "seed": args.seed, "workers": args.workers, "schedule": args.schedule,
         "python": sys.version.split()[0], "numpy": np.__version__, "gates": {}, "per_n": {},
         "omega8": omega(8), "tau8_squared": 2 - math.sqrt(2)}
    try:
        import scipy
        R["scipy"] = scipy.__version__
    except Exception:
        pass

    def save(name="results_partial.json"):
        with open(os.path.join(args.out_dir, name), "w") as f:
            json.dump(R, f, indent=1)

    R["gates"]["G1_tests"] = True if args.skip_tests else run_tests(args.out_dir)
    if args.skip_tests:
        R["gates"]["G1_tests"] = False
        R["tests_skipped"] = True
    log("G1 tests", R["gates"]["G1_tests"])
    save()
    for item in args.schedule.split(","):
        n, budget = item.split(":")
        n, budget = int(n), float(budget)
        try:
            r = study(n, budget, args.workers, args.seed, args.out_dir)
        except Exception:
            r = {"n": n, "found": False, "error": traceback.format_exc()[-2000:]}
        R["per_n"][str(n)] = r
        log("N=%d starts %s best_s %s R_float %s R_cert %s record %s" % (
            n, r.get("starts"), r.get("polished_best_s"), r.get("polished_best_R"),
            r.get("cert_R_lower"), r.get("record")))
        save()
    grade(R)
    save("results.json")
    log("VERDICT", R["verdict"], "records", R["records"], "gates", json.dumps(R["gates"]))


if __name__ == "__main__":
    main()
