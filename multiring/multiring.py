#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""multiring: several coaxial twisted rings of lines tangent to the unit sphere (cylinders around a ball).

Question: Glazyrin, arXiv:2611.00251 ("It is not even known whether N R_N is bounded"); the ring gives
liminf N R_N >= pi, and the ring-plus-one and two-group pinwheel constructions of Matic, Radoicic and Spomer
(arXiv:2610.13972) improve only lower-order terms.

Hand derivation (THEORY.md, unchecked): in scaled coordinates (X along the lines, Y their slope, B across) two lines
tangent near a point of the sphere are at distance
    D = |dB - Ybar dX| |dX| / sqrt(dX^2 + dY^2),
which is invariant under a Heisenberg group.  Two coaxial rings ("columns") can never beat the ring's density, but
three or four can because the shifts Ybar dX have holonomy; a four-column zigzag gives density 2/sqrt(1+rho^2) -> 2.

This study (PREREGISTRATION.md, frozen before the first run) tests it by computation:
  Part A  the scaled model: best density of K = 2..8 columns under span limits.
  Part B  real configurations of K coaxial twisted rings (K*n lines), optimised, evaluated at 50 digits, and for
          N <= EXACT_MAX certified exactly with integer arithmetic (rational tangent lines, every pair checked).
Only exact certificates are claims.  Made with AI agents for MV2, Munim, Inc.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import math
import multiprocessing as mproc
import subprocess
import sys
import time
import traceback
from fractions import Fraction

import numpy as np
from scipy.optimize import minimize
from mpmath import mp

mp.dps = 50

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261216
TWO_PI = 2.0 * math.pi
QP = 10 ** 14                      # denominators of the rational tangent points and directions
EXACT_MAX = 4000                   # exact all-pairs certificate only up to this many lines
T_DEN = 10 ** 20                   # certified tau is a multiple of 1/T_DEN
CERT_REL_MARGIN = mp.mpf(10) ** -8  # certify at (1 - 1e-8) * (50-digit minimum)
PSI0_SEEDS = (0.25, 0.45, 0.65)
RHO_SEEDS = (0.3, 0.5, 0.8, 1.2)
SPANS = (4.0, 8.0, 16.0)
T0 = time.time()


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


# ============================================================================ ring and published bounds

def ring_tau(N):
    return 2.0 * math.sin(math.pi / N)


def mp_p_ring(n):
    s = mp.sin(mp.pi / n)
    return s / (1 - s)


def mp_published_lower(N):
    """Best published lower bound on R_N for N >= 10: ring plus one (R_N >= p_{N-1}, arXiv:2610.13972), and for
    even N >= 40 their pinwheel gives N = n+2 lines at radius omega_n (R_N >= p_{N-2})."""
    if N % 2 == 0 and N >= 40:
        return mp_p_ring(N - 2)
    return mp_p_ring(N - 1)


# ============================================================================ Part A: the scaled model

def scaled_minD(x, y, Phi, sigma=1.0):
    """min over column pairs of dist(r_ij, sigma Z) * |dX| / sqrt(dX^2 + dY^2)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Phi = np.asarray(Phi, dtype=float)
    K = len(x)
    if K < 2:
        return math.inf
    I, J = np.triu_indices(K, 1)
    dx = x[J] - x[I]
    dy = y[J] - y[I]
    s = 0.5 * (y[I] + y[J]) * dx
    r = (Phi[J] - Phi[I] - s) / sigma
    dist = np.abs(r - np.round(r)) * sigma
    den = np.sqrt(dx * dx + dy * dy)
    cos = np.divide(np.abs(dx), den, out=np.zeros_like(dx), where=den > 0)
    return float(np.min(dist * cos))


def scaled_F(x, y, Phi):
    return scaled_minD(x, y, Phi, 1.0)


def phases_half(x, y):
    """Phi_0 = 0 and Phi_j = s_0j + 1/2 (sigma = 1)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    Phi = 0.5 * (y[0] + y) * (x - x[0]) + 0.5
    Phi[0] = 0.0
    return Phi


def zigzag(K, rho):
    """K = 3 or 4 columns (sigma = 1): X = j h, Y alternating 0, r, with h r = 1/2 so every triangle has area 1/2."""
    h = math.sqrt(1.0 / (2.0 * rho))
    r = rho * h
    x = np.array([j * h for j in range(K)], dtype=float)
    y = np.array([r if j % 2 else 0.0 for j in range(K)], dtype=float)
    return x, y, phases_half(x, y)


def to_unit_scale(x, y, Phi, F):
    """A sigma = 1 solution with min D = F, rescaled so that min D = 1: returns X, Y, Phi, sigma = 1/F."""
    g = 1.0 / math.sqrt(F)
    return np.asarray(x) * g, np.asarray(y) * g, np.asarray(Phi) / F, 1.0 / F


def scaled_unpack(p, K):
    z = np.zeros(1)
    p = np.asarray(p, dtype=float)
    return (np.concatenate([z, p[:K - 1]]), np.concatenate([z, p[K - 1:2 * K - 2]]),
            np.concatenate([z, p[2 * K - 2:3 * K - 3]]))


def scaled_span(x, F):
    return float(np.max(x) - np.min(x)) / math.sqrt(max(F, 1e-9))


def scaled_obj(p, K, span_max):
    x, y, Phi = scaled_unpack(p, K)
    F = scaled_F(x, y, Phi)
    over = scaled_span(x, F) - span_max
    return -F + (0.05 * over if over > 0 else 0.0)


def zigzag_rho_for_span(K, span_max):
    """Smallest rho on a grid whose zigzag fits the span (in min-D = 1 units)."""
    for rho in np.geomspace(0.02, 3.0, 200):
        x, y, Phi = zigzag(K, rho)
        F = scaled_F(x, y, Phi)
        if scaled_span(x, F) <= span_max:
            return float(rho)
    return 3.0


def scaled_search(K, span_max, seconds, rng):
    seeds = []
    if K >= 3:
        rho = zigzag_rho_for_span(min(K, 4), span_max)
        x, y, Phi = zigzag(min(K, 4), rho)
        for _ in range(4 if K > 4 else 1):
            if K > 4:
                ex = int(K - 4)
                xe = np.sort(rng.uniform(0.0, x[-1], ex))
                ye = rng.normal(0.0, 0.3, ex)
                pe = rng.uniform(0.0, 1.0, ex)
                xx, yy, pp = np.concatenate([x, xe]), np.concatenate([y, ye]), np.concatenate([Phi, pe])
            else:
                xx, yy, pp = x, y, Phi
            seeds.append(np.concatenate([xx[1:], yy[1:], pp[1:]]))
    best = None
    t0 = time.time()
    it = 0
    while time.time() - t0 < seconds:
        if it < len(seeds):
            p0 = seeds[it]
        else:
            xs = np.sort(rng.uniform(0.0, 0.6 * span_max, K - 1))
            ys = rng.normal(0.0, 0.4, K - 1)
            ph = rng.uniform(0.0, 1.0, K - 1)
            p0 = np.concatenate([xs, ys, ph])
        it += 1
        p = np.asarray(p0, dtype=float)
        tried = [p.copy()]
        for _ in range(3):
            res = minimize(scaled_obj, p, args=(K, span_max), method="Nelder-Mead",
                           options={"maxfev": 800 * len(p), "maxiter": 800 * len(p), "xatol": 1e-11,
                                    "fatol": 1e-13, "adaptive": True})
            p = res.x
            tried.append(p.copy())
        for pt in tried:
            x, y, Phi = scaled_unpack(pt, K)
            F = scaled_F(x, y, Phi)
            if F > 0 and scaled_span(x, F) <= span_max * (1 + 1e-9) and (best is None or F > best["F"]):
                best = {"K": K, "span_max": span_max, "F": F, "density": K * F, "span": scaled_span(x, F),
                        "x": [float(t) for t in x], "y": [float(t) for t in y], "Phi": [float(t) for t in Phi],
                        "found_at_start": it - 1}
    if best is None:
        best = {"K": K, "span_max": span_max, "F": 0.0, "density": 0.0}
    best["starts"] = it
    best["seconds"] = round(time.time() - t0, 1)
    return best


# ============================================================================ Part B: real geometry (float64)

def family_lines(a, psi, theta):
    """Lines tangent to the unit sphere at latitude a, longitudes theta, direction = north tangent rotated east by
    psi.  Returns P (n,3) tangent points and d (n,3) unit directions."""
    theta = np.atleast_1d(np.asarray(theta, dtype=float))
    ca, sa = math.cos(a), math.sin(a)
    ct, st = np.cos(theta), np.sin(theta)
    cp, sp = math.cos(psi), math.sin(psi)
    P = np.stack([ca * ct, ca * st, np.full_like(ct, sa)], axis=1)
    d = np.stack([-cp * sa * ct - sp * st, -cp * sa * st + sp * ct, np.full_like(ct, cp * ca)], axis=1)
    return P, d


def line_dist(P1, d1, P2, d2):
    c = np.cross(d1, d2)
    cn = np.sqrt(np.sum(c * c, axis=-1))
    w = P2 - P1
    gen = np.abs(np.sum(w * c, axis=-1)) / np.where(cn > 0, cn, 1.0)
    pc = np.cross(w, d1)
    par = np.sqrt(np.sum(pc * pc, axis=-1)) / np.sqrt(np.sum(d1 * d1, axis=-1))
    return np.where(cn > 1e-13, gen, par)


def config_min(a, psi, phi, n):
    """Minimum pairwise distance of K rotation-symmetric families of n lines each (uses the symmetry)."""
    K = len(a)
    m = np.arange(n)
    best, arg = math.inf, None
    for i in range(K):
        P1, d1 = family_lines(a[i], psi[i], [phi[i]])
        for j in range(i, K):
            P2, d2 = family_lines(a[j], psi[j], phi[j] + TWO_PI * m / n)
            D = line_dist(P1, d1, P2, d2)
            if i == j:
                D[0] = math.inf
            k = int(np.argmin(D))
            if D[k] < best:
                best, arg = float(D[k]), (i, j, k)
    return best, arg


def all_lines(a, psi, phi, n):
    Ps, ds = [], []
    for k in range(len(a)):
        P, d = family_lines(a[k], psi[k], phi[k] + TWO_PI * np.arange(n) / n)
        Ps.append(P)
        ds.append(d)
    return np.vstack(Ps), np.vstack(ds)


def brute_min(P, d):
    best = math.inf
    for i in range(len(P) - 1):
        D = line_dist(P[i:i + 1], d[i:i + 1], P[i + 1:], d[i + 1:])
        best = min(best, float(np.min(D)))
    return best


class Mapper:
    """Scaled parameters q = (X_0..X_{K-1}, Y_0..Y_{K-1}, Phi_1..Phi_{K-1}, psi0) -> latitudes, tilts, phases.
    tau and lambda are fixed unit scales chosen at seeding; s1, s2 are the sign conventions (all four are tried)."""

    def __init__(self, K, n, sigma, psi0_seed, s1, s2):
        self.K, self.n, self.sigma, self.s1, self.s2 = K, n, float(sigma), s1, s2
        self.psi0_seed = psi0_seed
        self.tau = TWO_PI * math.cos(psi0_seed) / (n * sigma)
        self.lam = math.sqrt(self.tau)

    def physical(self, q):
        K = self.K
        q = np.asarray(q, dtype=float)
        X, Y = q[:K], q[K:2 * K]
        Ph = np.concatenate([[0.0], q[2 * K:3 * K - 1]])
        psi0 = float(q[3 * K - 1])
        c0, s0 = math.cos(psi0), math.sin(psi0)
        if abs(c0) < 1e-6:
            c0 = 1e-6
        a = X * self.lam * c0
        psi = psi0 + self.s1 * Y * self.lam
        phi = (a * s0 - self.s2 * Ph * self.tau) / c0
        return a, psi, phi

    def q_from_scaled(self, X, Y, Ph, psi0):
        X = np.asarray(X, dtype=float) - float(np.mean(X))
        cy = float(np.mean(Y))
        Y = np.asarray(Y, dtype=float) - cy
        Ph = np.asarray(Ph, dtype=float) - cy * X      # keeps every r_ij (the shear is a coboundary)
        Ph = Ph - Ph[0]
        return np.concatenate([X, Y, Ph[1:], [psi0]])

    def describe(self):
        return {"sigma": self.sigma, "psi0_seed": self.psi0_seed, "s1": self.s1, "s2": self.s2,
                "tau_unit": self.tau, "lambda": self.lam}


def optimise_config(K, n, scaled_list, warm, budget_s, rng):
    t0 = time.time()
    cands = []
    for (X, Y, Ph, sigma, label) in scaled_list:
        for psi0 in PSI0_SEEDS:
            for s1 in (1, -1):
                for s2 in (1, -1):
                    M = Mapper(K, n, sigma, psi0, s1, s2)
                    q = M.q_from_scaled(X, Y, Ph, psi0)
                    v, _ = config_min(*M.physical(q), n)
                    cands.append((v, M, q, label))
    if warm is not None:
        M = Mapper(K, n, warm["sigma"], warm["psi0_seed"], warm["s1"], warm["s2"])
        q = np.asarray(warm["q"], dtype=float)
        v, _ = config_min(*M.physical(q), n)
        cands.append((v, M, q, "warm:" + warm["label"]))
    cands.sort(key=lambda c: -c[0])
    seed_best = {"value": cands[0][0], "label": cands[0][3], "conv": cands[0][1].describe()}
    best = None
    for v0, M, q0, label in cands[:3]:
        if best is not None and time.time() - t0 > budget_s:
            break

        def f(q, M=M):
            return -config_min(*M.physical(q), n)[0] / M.tau

        q = np.asarray(q0, dtype=float)
        for _ in range(3):
            res = minimize(f, q, method="Nelder-Mead",
                           options={"maxfev": 300 * len(q), "maxiter": 300 * len(q), "xatol": 1e-10,
                                    "fatol": 1e-12, "adaptive": True})
            q = res.x
            if time.time() - t0 > budget_s:
                break
        v, arg = config_min(*M.physical(q), n)
        if best is None or v > best["tau_float"]:
            a, psi, phi = M.physical(q)
            best = {"tau_float": v, "argmin": list(arg), "label": label, "seed_value": v0, "q": [float(t) for t in q],
                    "a": [float(t) for t in a], "psi": [float(t) for t in psi], "phi": [float(t) for t in phi],
                    "mapper": M.describe()}
    best["seed_best"] = seed_best
    best["candidates"] = len(cands)
    best["seconds"] = round(time.time() - t0, 1)
    return best


# ============================================================================ 50-digit evaluation

def mp_line(a, psi, theta):
    ca, sa = mp.cos(a), mp.sin(a)
    ct, st = mp.cos(theta), mp.sin(theta)
    cp, sp = mp.cos(psi), mp.sin(psi)
    P = (ca * ct, ca * st, sa)
    d = (-cp * sa * ct - sp * st, -cp * sa * st + sp * ct, cp * ca)
    return P, d


def _cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def _dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def mp_line_dist(P1, d1, P2, d2):
    c = _cross(d1, d2)
    cn2 = _dot(c, c)
    w = (P2[0] - P1[0], P2[1] - P1[1], P2[2] - P1[2])
    if cn2 > mp.mpf(10) ** -60:
        return abs(_dot(w, c)) / mp.sqrt(cn2)
    x = _cross(w, d1)
    return mp.sqrt(_dot(x, x) / _dot(d1, d1))


def mp_config_min(a, psi, phi, n):
    K = len(a)
    a = [mp.mpf(float(t)) for t in a]
    psi = [mp.mpf(float(t)) for t in psi]
    phi = [mp.mpf(float(t)) for t in phi]
    step = 2 * mp.pi / n
    best = None
    for i in range(K):
        P1, d1 = mp_line(a[i], psi[i], phi[i])
        for j in range(i, K):
            for m in range(n):
                if i == j and m == 0:
                    continue
                P2, d2 = mp_line(a[j], psi[j], phi[j] + step * m)
                D = mp_line_dist(P1, d1, P2, d2)
                if best is None or D < best:
                    best = D
    return best


def mp_all_lines(a, psi, phi, n):
    step = 2 * mp.pi / n
    out = []
    for k in range(len(a)):
        ak, pk, fk = mp.mpf(float(a[k])), mp.mpf(float(psi[k])), mp.mpf(float(phi[k]))
        for m in range(n):
            out.append(mp_line(ak, pk, fk + step * m))
    return out


# ============================================================================ exact certificate

def rat_line(P, d):
    """Rational line exactly tangent to the unit sphere: tangent point (A,B,C)/E with A^2+B^2+C^2 = E^2 (inverse
    stereographic projection of a rational point) and integer direction V with V.(A,B,C) = 0."""
    den = 1 + P[2]
    U = int(mp.nint(P[0] / den * QP))
    W = int(mp.nint(P[1] / den * QP))
    Q = QP
    A, B, C, E = 2 * U * Q, 2 * W * Q, Q * Q - U * U - W * W, Q * Q + U * U + W * W
    g = math.gcd(math.gcd(A, B), math.gcd(C, E))
    A, B, C, E = A // g, B // g, C // g, E // g
    D = [int(mp.nint(t * QP)) for t in d]
    s = D[0] * A + D[1] * B + D[2] * C
    V = [E * E * D[0] - s * A, E * E * D[1] - s * B, E * E * D[2] - s * C]
    g = math.gcd(math.gcd(abs(V[0]), abs(V[1])), abs(V[2]))
    if g > 1:
        V = [v // g for v in V]
    return (A, B, C, E, V[0], V[1], V[2])


def rat_line_ok(L):
    A, B, C, E, V0, V1, V2 = L
    return A * A + B * B + C * C == E * E and V0 * A + V1 * B + V2 * C == 0 and (V0, V1, V2) != (0, 0, 0) and E > 0


_EX = None


def _ex_init(lines):
    global _EX
    _EX = lines


def _ex_chunk(args):
    i0, i1, p, q = args
    L = _EX
    nL = len(L)
    pp, qq = p * p, q * q
    bad, first = 0, None
    for i in range(i0, i1):
        A1, B1, C1, E1, U0, U1, U2 = L[i]
        uu = U0 * U0 + U1 * U1 + U2 * U2
        for j in range(i + 1, nL):
            A2, B2, C2, E2, W0, W1, W2 = L[j]
            X0 = E1 * A2 - E2 * A1
            X1 = E1 * B2 - E2 * B1
            X2 = E1 * C2 - E2 * C1
            c0 = U1 * W2 - U2 * W1
            c1 = U2 * W0 - U0 * W2
            c2 = U0 * W1 - U1 * W0
            cc = c0 * c0 + c1 * c1 + c2 * c2
            EE = E1 * E2
            EE = EE * EE
            if cc:
                t = X0 * c0 + X1 * c1 + X2 * c2
                ok = qq * t * t >= pp * EE * cc
            else:
                y0 = X1 * U2 - X2 * U1
                y1 = X2 * U0 - X0 * U2
                y2 = X0 * U1 - X1 * U0
                ok = qq * (y0 * y0 + y1 * y1 + y2 * y2) >= pp * EE * uu
            if not ok:
                bad += 1
                if first is None:
                    first = (i, j)
    return bad, first


def certify(lines_int, t, workers=1):
    """Exact check that every pair of the rational lines is at distance >= t (a Fraction).
    Returns (number of failing pairs, first failing pair)."""
    p, q = t.numerator, t.denominator
    nL = len(lines_int)
    # chunks of roughly equal pair counts
    chunks, target = [], max(1, nL * (nL - 1) // 2 // 64)
    i0, acc = 0, 0
    for i in range(nL):
        acc += nL - 1 - i
        if acc >= target or i == nL - 1:
            chunks.append((i0, i + 1, p, q))
            i0, acc = i + 1, 0
    if workers > 1 and nL > 200:
        with mproc.Pool(workers, initializer=_ex_init, initargs=(lines_int,)) as pool:
            res = pool.map(_ex_chunk, chunks)
    else:
        _ex_init(lines_int)
        res = [_ex_chunk(c) for c in chunks]
    bad = sum(r[0] for r in res)
    firsts = [r[1] for r in res if r[1] is not None]
    return bad, (firsts[0] if firsts else None)


def frac_floor(x, den=T_DEN):
    return Fraction(int(mp.floor(x * den)), den)


def floor_dec(fr, digits=12):
    v = Fraction(math.floor(fr * 10 ** digits), 10 ** digits)
    s = "%d" % (v.numerator * 10 ** digits // v.denominator)
    s = s.rjust(digits + 1, "0")
    return s[:-digits] + "." + s[-digits:]


# ============================================================================ checks of the theory itself

def local_model_check():
    """Real distance of two single lines built by the Mapper conventions at tiny tau, against the scaled formula."""
    tau = mp.mpf(10) ** -8
    lam = mp.sqrt(tau)
    psi0 = mp.mpf("0.45")
    pairs = [((0.3, 0.2, 0.0), (2.1, -0.4, 1.7)), ((-1.0, 0.5, 0.3), (1.5, 0.1, -0.9)),
             ((0.0, 0.0, 0.0), (2.0, 0.6, 0.55)), ((0.5, -0.3, 0.2), (-1.2, 0.25, 1.1))]
    out, worst = [], {}
    for (X1, Y1, B1), (X2, Y2, B2) in pairs:
        dX, dY = X2 - X1, Y2 - Y1
        Dsc = abs(B2 - B1 - 0.5 * (Y1 + Y2) * dX) * abs(dX) / math.hypot(dX, dY)
        errs = {}
        for s1 in (1, -1):
            for s2 in (1, -1):
                L = []
                for X, Y, B in ((X1, Y1, B1), (X2, Y2, B2)):
                    a = mp.mpf(X) * lam * mp.cos(psi0)
                    psi = psi0 + s1 * mp.mpf(Y) * lam
                    theta = (a * mp.sin(psi0) - s2 * mp.mpf(B) * tau) / mp.cos(psi0)
                    L.append(mp_line(a, psi, theta))
                Dr = mp_line_dist(L[0][0], L[0][1], L[1][0], L[1][1]) / tau
                key = "%+d%+d" % (s1, s2)
                errs[key] = float(abs(Dr / Dsc - 1))
                worst[key] = max(worst.get(key, 0.0), errs[key])
        out.append({"scaled_D": Dsc, "rel_err": errs})
    best = min(worst, key=lambda k: worst[k])
    return {"pairs": out, "best_convention": best, "max_rel_err": worst[best], "ok": worst[best] <= 1e-2}


def spearman(xs, ys):
    def ranks(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        for k, i in enumerate(o):
            r[i] = float(k)
        return r
    if len(xs) < 3:
        return None
    rx, ry = ranks(xs), ranks(ys)
    n = len(rx)
    mx, my = sum(rx) / n, sum(ry) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else 0.0


# ============================================================================ driver

def run_tests(out_dir):
    try:
        r = subprocess.run([sys.executable, "-m", "unittest", "-v", "test_multiring"], cwd=HERE,
                           capture_output=True, text=True, timeout=3600)
        txt = r.stdout + r.stderr + "\ntests exit %d\n" % r.returncode
        ok = r.returncode == 0
    except Exception as e:  # pragma: no cover
        txt = "tests failed to run: %r\ntests exit -1\n" % (e,)
        ok = False
    with open(os.path.join(out_dir, "tests.txt"), "w") as f:
        f.write(txt)
    return ok


def twisted_ring_tau(N, psi):
    """Closed form: neighbouring rulings of the hyperboloid of waist 1 and twist psi, d^2 = 4 cos^2 psi u /
    (2 - u sin^2 psi) with u = 1 - cos(2 pi / N); increasing in u, so this is the minimum over all pairs."""
    psi = mp.mpf(psi)
    u = 1 - mp.cos(2 * mp.pi / N)
    c, s = mp.cos(psi), mp.sin(psi)
    return mp.sqrt(4 * c * c * u / (2 - u * s * s))


def controls(workers):
    c = {}
    for N in (200, 1600):
        v = mp_config_min([0.0], [0.0], [0.0], N)
        c["ring_mp_N%d_err" % N] = float(abs(v - 2 * mp.sin(mp.pi / N)))
        c["ring_mp_N%d_ok" % N] = bool(abs(v - 2 * mp.sin(mp.pi / N)) < mp.mpf(10) ** -40)
        fv, _ = config_min([0.0], [0.0], [0.0], N)
        c["ring_float_N%d_ok" % N] = bool(abs(fv - ring_tau(N)) < 1e-12)
    # exactly parallel lines are degenerate under rationalisation, so the certifier control uses a twisted ring
    N, psi = 200, 0.3
    tr = twisted_ring_tau(N, psi)
    v = mp_config_min([0.0], [psi], [0.0], N)
    c["twisted_ring_mp_err"] = float(abs(v - tr))
    c["twisted_ring_mp_ok"] = bool(abs(v - tr) < mp.mpf(10) ** -40)
    lines = [rat_line(P, d) for P, d in mp_all_lines([0.0], [psi], [0.0], N)]
    c["twisted_ring_rational_lines_ok"] = all(rat_line_ok(L) for L in lines)
    bad_lo, _ = certify(lines, frac_floor(tr * (1 - CERT_REL_MARGIN)), workers)
    bad_hi, _ = certify(lines, frac_floor(tr * (1 + mp.mpf(10) ** -6)), workers)
    c["certifier_accepts_twisted_ring_ok"] = bool(bad_lo == 0)
    c["certifier_rejects_too_high_ok"] = bool(bad_hi > 0)
    return c


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return o


def evaluate_entry(K, n, best, out_dir, workers, exact_allowed):
    N = K * n
    a, psi, phi = best["a"], best["psi"], best["phi"]
    e = {"K": K, "n": n, "N": N, "label": best["label"], "tau_float": best["tau_float"],
         "ring_tau": ring_tau(N), "opt_seconds": best["seconds"], "mapper": best["mapper"],
         "seed_best": best["seed_best"], "argmin": best["argmin"]}
    v = mp_config_min(a, psi, phi, n)
    e["tau_hp"] = mp.nstr(v, 30)
    e["float_mp_consistent"] = bool(abs(float(v) / best["tau_float"] - 1) < 1e-7)
    e["Ntau_over_2pi_hp"] = float(N * v / (2 * mp.pi))
    pub = mp_published_lower(N)
    e["published_lower"] = mp.nstr(pub, 15)
    e["exact"] = {"attempted": False}
    os.makedirs(os.path.join(out_dir, "configs"), exist_ok=True)
    with open(os.path.join(out_dir, "configs", "K%d_n%d.json" % (K, n)), "w") as fh:
        json.dump(jsonable({"K": K, "n": n, "N": N,
                            "format": "family k: n lines tangent to the unit sphere at latitude a_k, longitudes "
                                      "phi_k + 2 pi m / n, direction = north tangent rotated east by psi_k "
                                      "(float64 values are exact binary numbers)",
                            "a": a, "psi": psi, "phi": phi, "tau_hp": e["tau_hp"]}), fh, indent=1)
    if exact_allowed and N <= EXACT_MAX:
        t = frac_floor(v * (1 - CERT_REL_MARGIN))
        t0 = time.time()
        lines = [rat_line(P, d) for P, d in mp_all_lines(a, psi, phi, n)]
        lines_ok = all(rat_line_ok(L) for L in lines)
        bad, first = certify(lines, t, workers)
        ok = bool(lines_ok and bad == 0)
        Rc = t / (2 - t)
        e["exact"] = {"attempted": True, "ok": ok, "rational_lines_ok": lines_ok, "failing_pairs": bad,
                      "first_failing_pair": first, "t": "%d/%d" % (t.numerator, t.denominator),
                      "tau_cert_floor": floor_dec(t, 15), "R_cert_floor": floor_dec(Rc, 15),
                      "seconds": round(time.time() - t0, 1)}
        if ok:
            Rmp = mp.mpf(Rc.numerator) / mp.mpf(Rc.denominator)
            e["Ntau_over_2pi_cert"] = float(N * mp.mpf(t.numerator) / mp.mpf(t.denominator) / (2 * mp.pi))
            e["NR_over_pi_cert"] = float(N * Rmp / mp.pi)
            e["record"] = bool(Rmp > pub * (1 + mp.mpf(10) ** -12))
            e["R_over_published"] = float(Rmp / pub)
            d = os.path.join(out_dir, "final")
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "cyl_ball_multiring_K%d_N%d.txt" % (K, N)), "w") as fh:
                for L in lines:
                    fh.write(" ".join(str(x) for x in L) + "\n")
            e["exact"]["file"] = "final/cyl_ball_multiring_K%d_N%d.txt" % (K, N)
    return e


def grade(R):
    g1 = bool(R["gates"].get("G1_tests"))
    g0 = all(v for k, v in R["controls"].items() if k.endswith("_ok"))
    entries = [e for e in R["partB"] if e.get("K", 0) >= 2 and "error" not in e and "skipped" not in e]
    R["partB_errors"] = [{"K": e.get("K"), "n": e.get("n")} for e in R["partB"] if "error" in e]
    cons = (all(e.get("float_mp_consistent") for e in entries) and len(entries) > 0
            and not R["partB_errors"] and "error" not in R.get("local_model_check", {}))
    valid = g1 and g0 and cons
    R["gates"].update({"G0_controls": g0, "G2_float_mp_consistent": cons, "valid": valid})
    A = {(d["K"], d["span_max"]): d for d in R["partA"]}
    dens = lambda K, s: A.get((K, s), {}).get("density", 0.0)
    P1 = (max(dens(2, s) for s in SPANS) <= 1 + 1e-9 and max(dens(3, s) for s in SPANS) >= 1.4
          and max(dens(4, s) for s in SPANS) >= 1.9)

    def largest_cert(K):
        c = [e for e in entries if e["K"] == K and e["exact"].get("ok")]
        return max(c, key=lambda e: e["N"]) if c else None

    l3, l4, l2 = largest_cert(3), largest_cert(4), largest_cert(2)
    best34 = max([e["Ntau_over_2pi_cert"] for e in (l3, l4) if e] or [0.0])
    rec_ok = all(e.get("record") for e in entries if e["K"] >= 3 and e["n"] >= 200 and e["exact"].get("ok"))
    P2 = bool(best34 >= 1.25 and rec_ok)
    P3 = bool(l2 is not None and l2["Ntau_over_2pi_cert"] <= 1.05)
    k4 = sorted([e for e in entries if e["K"] == 4], key=lambda e: e["n"])
    rho4 = spearman([e["n"] for e in k4], [e["Ntau_over_2pi_hp"] for e in k4])
    P4 = bool(rho4 is not None and rho4 >= 0.8)
    R["predictions"] = {"P1_scaled_model": P1, "P2_constant_gain_certified": P2, "P2_best_K34_cert_ratio": best34,
                        "P2_records_all_K3plus_n200plus": rec_ok, "P3_two_rings_no_constant_gain": P3,
                        "P4_K4_ratio_rises_with_N": P4, "P4_spearman": rho4}
    R["records"] = sorted([e["N"] for e in entries if e.get("record")]) if valid else []
    if not valid:
        v = "UNVALIDATED"
    elif P2:
        v = "MULTIRING_BEATS_RING"
    elif best34 < 1.05:
        v = "NO_CONSTANT_GAIN"
    else:
        v = "PARTIAL_GAIN"
    R["verdict"] = v
    R["note"] = ("Exact certificates are the only claims: every pair of the rational lines in final/ is at distance "
                 ">= t, so R_N >= t/(2-t). Ratios are N tau/(2 pi) (the ring tends to 1). Asymptotic statements are "
                 "hand derivations (THEORY.md), not proved here.")
    return R


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--parta-seconds", type=float, default=50.0)
    ap.add_argument("--ns", default="50,100,200,400,800,1600")
    ap.add_argument("--budget-minutes", type=float, default=200.0)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    rng = np.random.default_rng([args.seed, 7])
    import scipy
    R = {"study": "multiring", "seed": args.seed, "python": sys.version.split()[0], "numpy": np.__version__,
         "scipy": scipy.__version__, "mp_dps": mp.dps, "gates": {}, "controls": {}, "partA": [], "partB": []}

    def save(name="results_partial.json"):
        with open(os.path.join(args.out_dir, name), "w") as f:
            json.dump(jsonable(R), f, indent=1)

    deadline = T0 + 60.0 * args.budget_minutes
    R["gates"]["G1_tests"] = run_tests(args.out_dir)
    log("G1 tests", R["gates"]["G1_tests"])
    try:
        R["controls"] = controls(args.workers)
    except Exception:
        R["controls"] = {"error_ok": False, "error": traceback.format_exc()[-2000:]}
    log("controls", json.dumps(jsonable(R["controls"])))
    try:
        R["local_model_check"] = local_model_check()
    except Exception:
        R["local_model_check"] = {"ok": False, "error": traceback.format_exc()[-2000:]}
    log("local model", R["local_model_check"].get("best_convention"), R["local_model_check"].get("max_rel_err"))
    save()

    # ---------------- Part A
    for K in range(2, 9):
        for span in SPANS:
            try:
                b = scaled_search(K, span, args.parta_seconds if K > 2 else 15.0, rng)
            except Exception:
                b = {"K": K, "span_max": span, "density": 0.0, "error": traceback.format_exc()[-1500:]}
            R["partA"].append(b)
            log("partA K=%d span=%g density %.6f" % (K, span, b.get("density", 0.0)))
        save()

    def scaled_list_for(K):
        out = []
        for d in R["partA"]:
            if d["K"] == K and d.get("F", 0) > 0:
                X, Y, Ph, sg = to_unit_scale(np.array(d["x"]), np.array(d["y"]), np.array(d["Phi"]), d["F"])
                out.append((X, Y, Ph, sg, "partA_span%g" % d["span_max"]))
        if K in (3, 4):
            for rho in RHO_SEEDS:
                x, y, Phi = zigzag(K, rho)
                F = scaled_F(x, y, Phi)
                X, Y, Ph, sg = to_unit_scale(x, y, Phi, F)
                out.append((X, Y, Ph, sg, "zigzag_rho%g" % rho))
        if K == 2:
            for h in (0.5, 1.0, 2.0):
                x, y, Phi = np.array([0.0, h]), np.zeros(2), np.array([0.0, 0.5])
                X, Y, Ph, sg = to_unit_scale(x, y, Phi, 0.5)
                out.append((X, Y, Ph, sg, "pinwheel_h%g" % h))
        return out

    d4 = max([d.get("density", 0) for d in R["partA"] if d["K"] == 4 and d["span_max"] == 8.0] or [0])
    big = [d for d in R["partA"] if d["K"] >= 5 and d["span_max"] == 8.0]
    Ks = [2, 3, 4]
    if big:
        kb = max(big, key=lambda d: d.get("density", 0))
        if kb.get("density", 0) > d4 + 0.01:
            Ks.append(kb["K"])
    R["partB_Ks"] = Ks
    lists = {K: scaled_list_for(K) for K in Ks}
    warm = {}
    for n in [int(t) for t in args.ns.split(",")]:
        for K in Ks:
            if time.time() > deadline:
                R["partB"].append({"K": K, "n": n, "skipped": "budget"})
                continue
            try:
                best = optimise_config(K, n, lists[K], warm.get(K), budget_s=240.0, rng=rng)
                warm[K] = {"q": best["q"], "label": best["label"], **{k: best["mapper"][k] for k in
                                                                         ("sigma", "psi0_seed", "s1", "s2")}}
                exact_allowed = time.time() < deadline - 900
                e = evaluate_entry(K, n, best, args.out_dir, args.workers, exact_allowed)
            except Exception:
                e = {"K": K, "n": n, "N": K * n, "error": traceback.format_exc()[-2000:]}
            R["partB"].append(e)
            log("partB K=%d n=%d N=%d ratio_hp %s cert %s record %s" % (
                K, n, K * n, e.get("Ntau_over_2pi_hp"), e.get("Ntau_over_2pi_cert"), e.get("record")))
            save()
    grade(R)
    save("results.json")
    log("VERDICT", R["verdict"], "records", R["records"], json.dumps(jsonable(R["predictions"])))


if __name__ == "__main__":
    main()
