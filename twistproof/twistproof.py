#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""twistproof: computational checks for multiring/PROOF.md (four coaxial twisted rings, liminf N R_N >= 2 pi).

Pre-registered in PREREGISTRATION.md (frozen before the run).  Self-contained: standard library + mpmath.
  P1  the closed forms of Lemmas 1-3 against direct line geometry (random cases, 60 digits);
  P2  the Taylor expansions of Section 3 (errors must shrink at least linearly in lambda);
  P3  Lemma 5 certificates (interval arithmetic) of the zigzag construction for N = 4n up to 4e12;
  P4  no certificate passes where direct brute force (all pairs via the rotation symmetry) finds a pair below tau;
  plus an exact integer all-pairs certificate (rational tangent lines) for one N <= 4000, and an exploratory run of the
  five-column Part A configuration of ballmulti-v1.
Made with AI agents for MV2, Munim, Inc.
"""
import argparse
import json
import math
import multiprocessing as mproc
import os
import random
import subprocess
import sys
import time
import traceback
from fractions import Fraction

import mpmath
from mpmath import mp, iv

DPS = 60
mp.dps = DPS
iv.dps = DPS
HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
SEED = 20261227


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


# ============================================================================ arithmetic contexts

class MPCtx:
    """Plain 60-digit floating point (used for searching; never for claims)."""
    name = "mp"
    pi = mp.pi

    def num(self, x):
        return mp.mpf(x)

    def sin(self, x):
        return mp.sin(x)

    def cos(self, x):
        return mp.cos(x)

    def sqrt(self, x):
        return mp.sqrt(x)

    def atan(self, x):
        return mp.atan(x)

    def pos(self, x):
        return bool(x > 0)

    def lo(self, x):
        return mp.mpf(x)


class IVCtx:
    """mpmath interval arithmetic: pos(x) is True only if the whole interval is > 0."""
    name = "iv"
    pi = iv.pi

    def num(self, x):
        return iv.mpf(x)

    def sin(self, x):
        return iv.sin(x)

    def cos(self, x):
        return iv.cos(x)

    def sqrt(self, x):
        return iv.sqrt(x)

    def atan(self, x):
        return iv.atan(x)

    def lo(self, x):
        return mp.make_mpf(x._mpi_[0])

    def pos(self, x):
        try:
            return bool(self.lo(x) > 0)
        except Exception:
            return False


MPC = MPCtx()
IVC = IVCtx()


def iv_selftest():
    out = {}
    try:
        out["neg_straddle_rejected"] = IVC.pos(iv.mpf([-1, 2])) is False
        out["tiny_pos_accepted"] = IVC.pos(iv.mpf([mp.mpf(10) ** -50, 2])) is True
        x = IVC.atan(IVC.num(1)) * 4 - IVC.pi
        out["atan_ok"] = (not IVC.pos(x)) and (not IVC.pos(-x)) and IVC.lo(-abs(x)) > -mp.mpf(10) ** -50
        s = IVC.sin(IVC.num(mp.mpf(1) / 3))
        out["sin_encloses"] = bool(IVC.lo(s) <= mp.sin(mp.mpf(1) / 3) <= mp.make_mpf(s._mpi_[1]))
        out["ok"] = all(out.values())
    except Exception:
        out["error"] = traceback.format_exc()[-1500:]
        out["ok"] = False
    return out


# ============================================================================ geometry (Lemma 1-3)

def line_pd(a, psi, theta):
    """Tangent point and direction of the line at latitude a, longitude theta, tilt psi (direct geometry)."""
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


def direct_N_S(a1, p1, a2, p2, theta):
    P1, d1 = line_pd(a1, p1, 0)
    P2, d2 = line_pd(a2, p2, theta)
    c = _cross(d1, d2)
    w = (P2[0] - P1[0], P2[1] - P1[1], P2[2] - P1[2])
    return _dot(w, c), mp.sqrt(_dot(c, c))


def direct_dist(P1, d1, P2, d2):
    c = _cross(d1, d2)
    cn2 = _dot(c, c)
    w = (P2[0] - P1[0], P2[1] - P1[1], P2[2] - P1[2])
    if cn2 > mp.mpf(10) ** (-2 * mp.dps + 10):
        return abs(_dot(w, c)) / mp.sqrt(cn2)
    x = _cross(w, d1)
    return mp.sqrt(_dot(x, x) / _dot(d1, d1))


def closed_N(C, a1, p1, a2, p2, theta):
    sa1, sa2, ca1, ca2 = C.sin(a1), C.sin(a2), C.cos(a1), C.cos(a2)
    Sg, Cg = C.sin(p1 + p2), C.cos(p1 + p2)
    return (1 - sa1 * sa2) * Sg * C.cos(theta) - (sa2 - sa1) * Cg * C.sin(theta) - ca1 * ca2 * Sg


def G_coef(C, a1, p1, a2, p2):
    c1, s1, c2, s2 = C.cos(p1), C.sin(p1), C.cos(p2), C.sin(p2)
    sa1, sa2, ca1, ca2 = C.sin(a1), C.sin(a2), C.cos(a1), C.cos(a2)
    return (c1 * c2 * sa1 * sa2 + s1 * s2, c1 * s2 * sa1 - s1 * c2 * sa2, c1 * c2 * ca1 * ca2)


def S_at(C, coef, th):
    G = coef[0] * C.cos(th) + coef[1] * C.sin(th) + coef[2]
    return C.sqrt(1 - G * G)


def zeros(C, a1, p1, a2, p2):
    Da = a2 - a1
    ab = (a1 + a2) / 2
    Sg, Cg = C.sin(p1 + p2), C.cos(p1 + p2)
    den = Sg * C.cos(ab)
    t1 = C.sin(Da / 2) * (1 - Cg) / den
    t2 = -C.sin(Da / 2) * (1 + Cg) / den
    th1 = 2 * C.atan(t1)
    th2 = 2 * C.atan(t2)
    Kc = 2 * Sg * C.cos(ab) ** 2 / (C.cos(th1 / 2) * C.cos(th2 / 2))
    return th1, th2, Kc, Sg


def same_ring_D(C, a, p, theta):
    q = 1 - C.cos(p) ** 2 * C.cos(a) ** 2
    s = C.sin(theta / 2)
    return C.cos(a) ** 2 * C.sin(2 * p) * s / (C.sqrt(q) * C.sqrt(1 - q * s * s))


# ============================================================================ column configurations

def zigzag_model(rho, eta):
    rho, eta = mp.mpf(rho), mp.mpf(eta)
    sigma = 2 * mp.sqrt(1 + rho ** 2) * (1 + eta)
    h = mp.sqrt(sigma / (2 * rho))
    r = rho * h
    X = [mp.mpf(0), h, 2 * h, 3 * h]
    Y = [mp.mpf(0), r, mp.mpf(0), r]
    P = [mp.mpf(0)] + [X[k] * (Y[0] + Y[k]) / 2 + sigma / 2 for k in (1, 2, 3)]
    return {"K": 4, "X": X, "Y": Y, "P": P, "sigma": sigma, "label": "zigzag rho=%s eta=%s" % (rho, eta)}


def scaled_model(x, y, Phi, F, eta):
    """A ballmulti Part A column configuration (sigma = 1, min scaled distance F) rescaled to min distance 1 + eta
    by the Heisenberg dilation (X, Y, P, sigma) -> (sX, sY, s^2 P, s^2 sigma)."""
    F = mp.mpf(F)
    s2 = (1 + mp.mpf(eta)) / F
    s = mp.sqrt(s2)
    return {"K": len(x), "X": [s * mp.mpf(t) for t in x], "Y": [s * mp.mpf(t) for t in y],
            "P": [s2 * mp.mpf(t) for t in Phi], "sigma": s2, "label": "partA K=%d eta=%s" % (len(x), eta)}


def model_report(M):
    K, X, Y, P, sg = M["K"], M["X"], M["Y"], M["P"], M["sigma"]
    worst, union, rows = None, mp.mpf(0), []
    for j in range(K):
        for k in range(j + 1, K):
            dX, dY = X[k] - X[j], Y[k] - Y[j]
            r = P[k] - P[j] - (Y[j] + Y[k]) / 2 * dX
            dist = abs(r - sg * mp.nint(r / sg))
            need = mp.sqrt(1 + (dY / dX) ** 2)
            union += 2 * abs(dY / dX) / sg
            m = dist / need
            worst = m if worst is None or m < worst else worst
            rows.append({"j": j, "k": k, "r_mod_sigma": float(dist), "main_halfwidth": float(need),
                         "second_halfwidth": float(abs(dY / dX))})
    return {"sigma": float(sg), "density_K_over_sigma": float(K / sg), "min_ratio_main": float(worst),
            "union_bound": float(union), "same_ring_ok": bool(sg > 1), "pairs": rows,
            "conditions_hold": bool(sg > 1 and worst > 1 and union < 1)}


def build(M, psi0, n, zeta=None, delta=None):
    """Physical rings for n lines each (or a given delta).  Ring 0 at phase 0; ring k anchored on the exact main zero of
    pair (0, k) at the model offset r_0k.  Returns dict of exact mp parameters."""
    K = M["K"]
    psi0 = mp.mpf(psi0)
    c0, s0, t0 = mp.cos(psi0), mp.sin(psi0), mp.tan(psi0)
    if delta is None:
        delta = 2 * mp.pi / n
    tau = delta * c0 / M["sigma"]
    lam = mp.sqrt(tau)
    zeta = zeta or [mp.mpf(0)] * K
    Xs = [M["X"][k] + zeta[k] for k in range(K)]
    xb = sum(Xs) / K
    a = [lam * c0 * (Xs[k] - xb) for k in range(K)]
    psi = [psi0 + lam * M["Y"][k] for k in range(K)]
    phi = [mp.mpf(0)]
    for k in range(1, K):
        th1, _, _, _ = zeros(MPC, a[0], psi[0], a[k], psi[k])
        r0k = M["P"][k] - M["P"][0] - (M["Y"][0] + M["Y"][k]) / 2 * (M["X"][k] - M["X"][0])
        phi.append(th1 + tau / c0 * r0k)
    return {"K": K, "n": n, "delta": delta, "tau": tau, "lam": lam, "a": a, "psi": psi, "phi": phi,
            "psi0": psi0, "c0": c0, "s0": s0}


# ============================================================================ Lemma 5 certificate

def cert_pair(C, a1, p1, f1, a2, p2, f2, delta, tau):
    """Lemma 5 for the pair (ring 1 line at longitude f1, ring 2 lines at f2 + delta Z)."""
    A1, P1, A2, P2 = C.num(a1), C.num(p1), C.num(a2), C.num(p2)
    dl, ta = C.num(delta), C.num(tau)
    th1, th2, Kc, Sg = zeros(C, A1, P1, A2, P2)
    out = {"fail": []}
    if not (C.pos(Sg) and C.pos(Kc)):
        out["fail"].append("Sigma_or_K")
        return out
    Dl = abs(th1 - th2)
    if not C.pos(C.pi / 3 - Dl):
        out["fail"].append("Delta_too_big")
        return out
    coef = G_coef(C, A1, P1, A2, P2)
    S1, S2 = S_at(C, coef, th1), S_at(C, coef, th2)
    for i, S in ((1, S1), (2, S2)):
        if not C.pos(Kc * C.sin(Dl / 4) ** 2 - ta * (S + Dl / 2)):
            out["fail"].append("a%d" % i)
    p2c = C.pi ** 2
    if not C.pos(Kc * Dl - 4 * p2c * ta):
        out["fail"].append("b1")
    for i, S in ((1, S1), (2, S2)):
        if not C.pos(Kc * Dl * Dl - 8 * p2c * ta * S):
            out["fail"].append("b2_%d" % i)
    off = C.num(f2) - C.num(f1)
    for i, z, S in ((1, th1, S1), (2, th2, S2)):
        q = C.lo((z - off) / dl)
        m0 = int(mp.floor(q))
        for m in (m0 - 1, m0, m0 + 1, m0 + 2):
            v = abs(z - off - m * dl)
            if C.pos(v - Dl / 2):
                continue
            fv = Kc * C.sin(v / 2) * C.sin((Dl - v) / 2) - ta * (S + v)
            if not C.pos(fv):
                out["fail"].append("c%d" % i)
                break
    return out


def certify(C, B):
    """All pairs of a built configuration; returns (ok, details)."""
    K, a, psi, phi, delta, tau = B["K"], B["a"], B["psi"], B["phi"], B["delta"], B["tau"]
    fails = []
    for k in range(K):
        D = same_ring_D(C, C.num(a[k]), C.num(psi[k]), C.num(delta))
        if not C.pos(D - C.num(tau)):
            fails.append({"pair": [k, k], "fail": ["same_ring"]})
    for j in range(K):
        for k in range(j + 1, K):
            r = cert_pair(C, a[j], psi[j], phi[j], a[k], psi[k], phi[k], delta, tau)
            if r["fail"]:
                fails.append({"pair": [j, k], "fail": r["fail"]})
    return (not fails), fails


def zeta_trials(M, psi0, n, trials, rng):
    """zeta = 0 first, then random shifts of X_k (k >= 1) over two periods of the second-zero motion."""
    psi0m = mp.mpf(psi0)
    delta = 2 * mp.pi / n
    tau = delta * mp.cos(psi0m) / M["sigma"]
    lam = mp.sqrt(tau)
    period = delta * mp.sin(psi0m) / lam
    yield [mp.mpf(0)] * M["K"]
    for _ in range(trials):
        yield [mp.mpf(0)] + [period * 2 * mp.mpf(rng.random()) for _ in range(M["K"] - 1)]


def certify_n(M, psi0, n, trials, rng, use_iv):
    t0 = time.time()
    tried = 0
    last = None
    for z in zeta_trials(M, psi0, n, trials, rng):
        tried += 1
        B = build(M, psi0, n, zeta=z)
        ok_mp, fails = certify(MPC, B)
        last = fails
        if not ok_mp:
            continue
        rec = {"n": n, "N": M["K"] * n, "zeta_trials": tried, "mp_ok": True}
        if use_iv:
            ok_iv, fails_iv = certify(IVC, B)
            rec["iv_ok"] = ok_iv
            if not ok_iv:
                rec["iv_fails"] = fails_iv[:4]
                continue
        rec["tau"] = mp.nstr(B["tau"], 25)
        rec["Ntau_over_2pi"] = float(M["K"] * n * B["tau"] / (2 * mp.pi))
        R = B["tau"] / (2 - B["tau"])
        rec["R_lower"] = mp.nstr(R, 25)
        rec["NR_over_pi"] = float(M["K"] * n * R / mp.pi)
        rec["seconds"] = round(time.time() - t0, 3)
        rec["_B"] = B
        return rec
    return {"n": n, "N": M["K"] * n, "zeta_trials": tried, "mp_ok": False, "iv_ok": False,
            "last_fails": (last or [])[:6], "seconds": round(time.time() - t0, 3)}


def exact_params(B):
    def ex(x):
        m, e = mp.mpf(x).man_exp
        return "%d*2^%d" % (m, e)
    return {"n": B["n"], "K": B["K"], "a": [ex(t) for t in B["a"]], "psi": [ex(t) for t in B["psi"]],
            "phi": [ex(t) for t in B["phi"]], "tau": ex(B["tau"]),
            "format": "ring k: n lines tangent to the unit sphere at latitude a_k, longitudes phi_k + 2 pi m / n "
                      "(m = 0..n-1), direction = north tangent rotated east by psi_k; numbers are exact binary "
                      "rationals man*2^exp; claim: every pair of lines is at distance >= tau"}


# ============================================================================ independent checks

def brute_min(B, dps=40):
    """Direct geometry, all pairs, via the rotation symmetry: line (j, 0) against every line of ring k."""
    with mp.workdps(dps):
        K, n = B["K"], B["n"]
        step = 2 * mp.pi / n
        best, arg = None, None
        for j in range(K):
            P1, d1 = line_pd(B["a"][j], B["psi"][j], B["phi"][j])
            for k in range(j, K):
                for m in range(n):
                    if j == k and m == 0:
                        continue
                    P2, d2 = line_pd(B["a"][k], B["psi"][k], B["phi"][k] + step * m)
                    D = direct_dist(P1, d1, P2, d2)
                    if best is None or D < best:
                        best, arg = D, (j, k, m)
        return best, arg


QP = 10 ** 14
T_DEN = 10 ** 20


def rat_line(P, d):
    den = 1 + P[2]
    U = int(mp.nint(P[0] / den * QP))
    W = int(mp.nint(P[1] / den * QP))
    Q = QP
    A, Bc, Cc, E = 2 * U * Q, 2 * W * Q, Q * Q - U * U - W * W, Q * Q + U * U + W * W
    g = math.gcd(math.gcd(A, Bc), math.gcd(Cc, E))
    A, Bc, Cc, E = A // g, Bc // g, Cc // g, E // g
    D = [int(mp.nint(t * QP)) for t in d]
    s = D[0] * A + D[1] * Bc + D[2] * Cc
    V = [E * E * D[0] - s * A, E * E * D[1] - s * Bc, E * E * D[2] - s * Cc]
    g = math.gcd(math.gcd(abs(V[0]), abs(V[1])), abs(V[2]))
    if g > 1:
        V = [v // g for v in V]
    return (A, Bc, Cc, E, V[0], V[1], V[2])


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
    bad = 0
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
    return bad


def exact_certify(B, workers):
    n, K = B["n"], B["K"]
    step = 2 * mp.pi / n
    lines = []
    for k in range(K):
        for m in range(n):
            lines.append(rat_line(*line_pd(B["a"][k], B["psi"][k], B["phi"][k] + step * m)))
    t = Fraction(int(mp.floor(B["tau"] * (1 - mp.mpf(10) ** -8) * T_DEN)), T_DEN)
    nL = len(lines)
    chunks, target, i0, acc = [], max(1, nL * (nL - 1) // 2 // 64), 0, 0
    for i in range(nL):
        acc += nL - 1 - i
        if acc >= target or i == nL - 1:
            chunks.append((i0, i + 1, t.numerator, t.denominator))
            i0, acc = i + 1, 0
    if workers > 1:
        with mproc.Pool(workers, initializer=_ex_init, initargs=(lines,)) as pool:
            bad = sum(pool.map(_ex_chunk, chunks))
    else:
        _ex_init(lines)
        bad = sum(_ex_chunk(c) for c in chunks)
    return {"N": nL, "rational_lines_ok": all(rat_line_ok(L) for L in lines), "failing_pairs": bad,
            "t": "%d/%d" % (t.numerator, t.denominator), "ok": bool(bad == 0 and all(rat_line_ok(L) for L in lines)),
            "lines": lines}


# ============================================================================ P1, P2

def check_closed_forms(cases, rng):
    worst = {"N": 0.0, "zero": 0.0, "factor": 0.0, "S": 0.0, "same_ring": 0.0}
    for _ in range(cases):
        a1 = mp.mpf(rng.uniform(-0.6, 0.6))
        a2 = mp.mpf(rng.uniform(-0.6, 0.6))
        p1 = mp.mpf(rng.uniform(0.05, 1.2))
        p2 = mp.mpf(rng.uniform(0.05, 1.2))
        th = mp.mpf(rng.uniform(-3.1, 3.1))
        Nd, Sd = direct_N_S(a1, p1, a2, p2, th)
        Nc = closed_N(MPC, a1, p1, a2, p2, th)
        worst["N"] = max(worst["N"], float(abs(Nd - Nc)))
        Sc = S_at(MPC, G_coef(MPC, a1, p1, a2, p2), th)
        worst["S"] = max(worst["S"], float(abs(Sd - Sc)))
        th1, th2, Kc, _ = zeros(MPC, a1, p1, a2, p2)
        for z in (th1, th2):
            worst["zero"] = max(worst["zero"], float(abs(direct_N_S(a1, p1, a2, p2, z)[0])))
        fac = Kc * abs(mp.sin((th - th1) / 2) * mp.sin((th - th2) / 2))
        worst["factor"] = max(worst["factor"], float(abs(abs(Nd) - fac)))
        if abs(th) > 1e-3:
            P1, d1 = line_pd(a1, p1, 0)
            P2, d2 = line_pd(a1, p1, th)
            Ddir = direct_dist(P1, d1, P2, d2)
            Dc = same_ring_D(MPC, a1, p1, abs(th))
            worst["same_ring"] = max(worst["same_ring"], float(abs(Ddir - Dc)))
    worst["ok"] = all(v < 1e-45 for k, v in worst.items() if k != "ok")
    return worst


def check_expansions(M, psi0, lams):
    """Section 3 expansions for every pair of M at the given lambdas: error / lambda for each quantity."""
    psi0 = mp.mpf(psi0)
    c0, s0 = mp.cos(psi0), mp.sin(psi0)
    rows = []
    for lam in lams:
        lam = mp.mpf(lam)
        tau = lam * lam
        delta = M["sigma"] * tau / c0
        B = build(M, psi0, None, delta=delta)
        K = M["K"]
        for j in range(K):
            for k in range(j + 1, K):
                dX, dY = M["X"][k] - M["X"][j], M["Y"][k] - M["Y"][j]
                Yb = (M["Y"][j] + M["Y"][k]) / 2
                th1, th2, Kc, _ = zeros(MPC, B["a"][j], B["psi"][j], B["a"][k], B["psi"][k])
                coef = G_coef(MPC, B["a"][j], B["psi"][j], B["a"][k], B["psi"][k])
                S1, S2 = S_at(MPC, coef, th1), S_at(MPC, coef, th2)
                Dl = abs(th1 - th2)
                r = M["P"][k] - M["P"][j] - Yb * dX
                off = B["phi"][k] - B["phi"][j] - th1
                e = {
                    "theta1": abs(th1 - lam * s0 * dX - tau / c0 * Yb * dX) / lam ** 3,
                    "offset_minus_r": abs(off - tau / c0 * r) / lam ** 3,
                    "Delta": abs(Dl - lam * abs(dX) / s0) / lam ** 2,
                    "Kc": abs(Kc - 2 * mp.sin(2 * psi0)) / lam,
                    "S1": abs(S1 - lam * mp.sqrt(dX ** 2 + dY ** 2)) / lam ** 2,
                    "S2": abs(S2 - lam * abs(dY)) / lam ** 2,
                }
                rows.append({"lambda": float(lam), "pair": [j, k], **{kk: float(v) for kk, v in e.items()}})
        for k in range(K):
            D = same_ring_D(MPC, B["a"][k], B["psi"][k], delta)
            rows.append({"lambda": float(lam), "pair": [k, k],
                         "same_ring": float(abs(D / (M["sigma"] * tau) - 1) / lam)})
    # verdict: each normalised error at the smallest lambda <= 10 x its value at lambda = 1e-3 (+ tiny floor)
    keys = ["theta1", "offset_minus_r", "Delta", "Kc", "S1", "S2", "same_ring"]
    lam_ref = min(lams, key=lambda t: abs(math.log10(t) + 3))
    lam_min = min(lams)
    bounded = {}
    for kk in keys:
        ref = max([r[kk] for r in rows if kk in r and abs(r["lambda"] - lam_ref) < 1e-30 * 0 + lam_ref * 1e-9] or [0])
        low = max([r[kk] for r in rows if kk in r and abs(r["lambda"] - lam_min) < lam_min * 1e-9] or [0])
        bounded[kk] = {"at_1e-3": ref, "at_min": low, "ok": bool(low <= 10 * ref + 1e-6)}
    return {"rows": rows, "bounded": bounded, "ok": all(v["ok"] for v in bounded.values())}


# ============================================================================ driver

def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items() if not str(k).startswith("_")}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, mpmath.mpf):
        return mp.nstr(o, 30)
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return o


PARAM_SETS = {
    "A": {"psi0": "0.2", "rho": "0.2", "eta": "0.05"},
    "B": {"psi0": "0.1", "rho": "0.1", "eta": "0.02"},
    "C": {"psi0": "0.05", "rho": "0.05", "eta": "0.01"},
}

PARTA_K5 = {"x": [0.0, 3.5594222368375044, 5.695795595428834, 10.731336488198313, 7.394620119181181],
            "y": [0.0, 0.14770408672231775, 3.143877961666676e-05, 0.14901771254956706, -0.5462313796622833],
            "Phi": [0.0, 0.7894453804194543, 0.4731076711988942, 1.3265141635123587, 0.5060297154872132],
            "F": 0.47301813676045545}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--budget-minutes", type=float, default=170.0)
    ap.add_argument("--trials", type=int, default=64)
    args = ap.parse_args()
    out = args.out_dir
    os.makedirs(out, exist_ok=True)
    os.makedirs(os.path.join(out, "certs"), exist_ok=True)
    deadline = T0 + 60 * args.budget_minutes
    rng = random.Random(SEED)
    R = {"study": "twistproof", "seed": SEED, "python": sys.version.split()[0], "mpmath": mpmath.__version__,
         "dps": DPS, "gates": {}, "sets": {}}

    def save(name="results_partial.json"):
        with open(os.path.join(out, name), "w") as f:
            json.dump(jsonable(R), f, indent=1)

    try:
        r = subprocess.run([sys.executable, "-m", "unittest", "-v", "test_twistproof"], cwd=HERE,
                           capture_output=True, text=True, timeout=3000)
        with open(os.path.join(out, "tests.txt"), "w") as f:
            f.write(r.stdout + r.stderr + "\nexit %d\n" % r.returncode)
        R["gates"]["G1_tests"] = r.returncode == 0
    except Exception:
        R["gates"]["G1_tests"] = False
    R["iv_selftest"] = iv_selftest()
    use_iv = bool(R["iv_selftest"].get("ok"))
    R["gates"]["G2_interval_arithmetic"] = use_iv
    log("G1", R["gates"]["G1_tests"], "iv", use_iv, json.dumps(jsonable(R["iv_selftest"])))

    # ---- P1
    try:
        R["P1_closed_forms"] = check_closed_forms(200, rng)
    except Exception:
        R["P1_closed_forms"] = {"ok": False, "error": traceback.format_exc()[-2000:]}
    log("P1", json.dumps(jsonable(R["P1_closed_forms"])))
    save()

    # ---- P2
    try:
        MA = zigzag_model(PARAM_SETS["A"]["rho"], PARAM_SETS["A"]["eta"])
        exp = check_expansions(MA, PARAM_SETS["A"]["psi0"], [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7])
        R["P2_expansions"] = {"bounded": exp["bounded"], "ok": exp["ok"]}
        with open(os.path.join(out, "expansions.json"), "w") as f:
            json.dump(jsonable(exp["rows"]), f, indent=1)
    except Exception:
        R["P2_expansions"] = {"ok": False, "error": traceback.format_exc()[-2000:]}
    log("P2", json.dumps(jsonable(R["P2_expansions"])))
    save()

    # ---- P3 log grid for sets A, B, C
    grid = sorted(set(int(round(10 ** (e / 4.0))) for e in range(8, 49)))
    big = [n for n in grid if n >= 10 ** 6]
    first_pass = {}
    for name, ps in PARAM_SETS.items():
        M = zigzag_model(ps["rho"], ps["eta"])
        S = {"params": ps, "model": model_report(M), "grid": []}
        R["sets"][name] = S
        for n in grid:
            if time.time() > deadline - 1800:
                S["grid"].append({"n": n, "skipped": "budget"})
                continue
            try:
                rec = certify_n(M, ps["psi0"], n, args.trials, rng, use_iv)
            except Exception:
                rec = {"n": n, "error": traceback.format_exc()[-1500:]}
            B = rec.pop("_B", None)
            if B is not None and rec.get("iv_ok", rec.get("mp_ok")):
                with open(os.path.join(out, "certs", "%s_n%d.json" % (name, n)), "w") as f:
                    json.dump(exact_params(B), f, indent=1)
                if name not in first_pass:
                    first_pass[name] = (n, B)
            S["grid"].append(rec)
            log("set", name, "n", n, "mp", rec.get("mp_ok"), "iv", rec.get("iv_ok"), "trials", rec.get("zeta_trials"),
                "ratio", rec.get("Ntau_over_2pi"))
            save()
        cert_big = [g for g in S["grid"] if g["n"] in big]
        S["all_big_certified"] = bool(cert_big and all(g.get("iv_ok") is True for g in cert_big))
        passed = [g["n"] for g in S["grid"] if g.get("iv_ok") is True or (not use_iv and g.get("mp_ok"))]
        S["smallest_certified_n"] = min(passed) if passed else None
        S["certified_ratio_Ntau_over_2pi"] = S["model"]["density_K_over_sigma"] * float(mp.cos(mp.mpf(ps["psi0"])))

    # ---- dense scan for set A (exploratory)
    try:
        M = zigzag_model(PARAM_SETS["A"]["rho"], PARAM_SETS["A"]["eta"])
        n0 = R["sets"]["A"].get("smallest_certified_n")
        dense = {"from": None, "to": None, "certified": 0, "failed": []}
        if n0 is not None and n0 < 20000:
            lo_n, hi_n = n0, min(n0 + 4000, 20000)
            dense["from"], dense["to"] = lo_n, hi_n
            for n in range(lo_n, hi_n + 1):
                if time.time() > deadline - 1500:
                    dense["stopped_at"] = n
                    break
                rec = certify_n(M, PARAM_SETS["A"]["psi0"], n, 16, rng, use_iv)
                if rec.get("iv_ok") is True or (not use_iv and rec.get("mp_ok")):
                    dense["certified"] += 1
                else:
                    dense["failed"].append(n)
            dense["failed"] = dense["failed"][:200]
        R["dense_A"] = dense
    except Exception:
        R["dense_A"] = {"error": traceback.format_exc()[-1500:]}
    log("dense A", json.dumps(jsonable({k: v for k, v in R["dense_A"].items() if k != "failed"})))
    save()

    # ---- P4 brute force + exact integer certificate
    P4 = {"runs": [], "disagreements": 0}
    try:
        for name in ("A", "B", "C"):
            ps = PARAM_SETS[name]
            M = zigzag_model(ps["rho"], ps["eta"])
            fp = first_pass.get(name)
            ns = []
            if fp is not None and fp[0] <= 3000:
                ns.append(fp[0])
            for n in (300, 1000, 3000):
                if n not in ns:
                    ns.append(n)
            for n in ns:
                if time.time() > deadline - 900:
                    break
                rec = certify_n(M, ps["psi0"], n, args.trials, rng, use_iv)
                B = rec.pop("_B", None)
                if B is None:
                    B = build(M, ps["psi0"], n)
                bm, arg = brute_min(B)
                cert = bool(rec.get("iv_ok") is True or (not use_iv and rec.get("mp_ok")))
                row = {"set": name, "n": n, "N": 4 * n, "certified": cert, "brute_min": mp.nstr(bm, 20),
                       "tau": mp.nstr(B["tau"], 20), "brute_min_over_tau": float(bm / B["tau"]), "argmin": list(arg)}
                if cert and bm < B["tau"]:
                    row["DISAGREEMENT"] = True
                    P4["disagreements"] += 1
                P4["runs"].append(row)
                log("P4", json.dumps(jsonable(row)))
        P4["ok"] = P4["disagreements"] == 0 and len(P4["runs"]) > 0
        # exact integer certificate: the smallest certified n with N <= 4000 (set A, else B)
        ex = {"attempted": False}
        for name in ("A", "B", "C"):
            fp = first_pass.get(name)
            if fp is not None and 4 * fp[0] <= 4000 and time.time() < deadline - 900:
                e = exact_certify(fp[1], args.workers)
                lines = e.pop("lines")
                ex = {"attempted": True, "set": name, "n": fp[0], **e}
                if e["ok"]:
                    with open(os.path.join(out, "certs", "exact_%s_N%d.txt" % (name, 4 * fp[0])), "w") as f:
                        for L in lines:
                            f.write(" ".join(str(x) for x in L) + "\n")
                break
        P4["exact_integer"] = ex
    except Exception:
        P4["error"] = traceback.format_exc()[-2000:]
        P4["ok"] = False
    R["P4_brute_force"] = P4
    save()

    # ---- exploratory: five columns from ballmulti Part A
    try:
        M5 = scaled_model(PARTA_K5["x"], PARTA_K5["y"], PARTA_K5["Phi"], PARTA_K5["F"], "0.03")
        K5 = {"model": model_report(M5), "grid": []}
        for n in (10 ** 6, 10 ** 8, 10 ** 10):
            if time.time() > deadline - 300:
                break
            rec = certify_n(M5, "0.1", n, 256, rng, use_iv)
            B = rec.pop("_B", None)
            if B is not None and rec.get("iv_ok"):
                with open(os.path.join(out, "certs", "K5_n%d.json" % n), "w") as f:
                    json.dump(exact_params(B), f, indent=1)
            K5["grid"].append(rec)
            log("K5", n, rec.get("mp_ok"), rec.get("iv_ok"), rec.get("Ntau_over_2pi"))
        R["explore_K5"] = K5
    except Exception:
        R["explore_K5"] = {"error": traceback.format_exc()[-1500:]}

    # ---- grade
    p1 = bool(R["P1_closed_forms"].get("ok"))
    p2 = bool(R["P2_expansions"].get("ok"))
    p3 = all(R["sets"][s].get("all_big_certified") for s in PARAM_SETS)
    p4 = bool(R["P4_brute_force"].get("ok"))
    valid = bool(R["gates"]["G1_tests"] and use_iv)
    R["predictions"] = {"P1_closed_forms": p1, "P2_expansions": p2, "P3_certified_1e6_to_1e12": p3,
                        "P4_no_disagreement": p4}
    if not valid:
        v = "UNVALIDATED"
    elif not p4:
        v = "CERTIFIER_DISAGREES"
    elif p1 and p2 and p3:
        v = "PROOF_MECHANISM_CONFIRMED"
    elif p1 and p3:
        v = "CERTIFIED_BUT_EXPANSION_OFF"
    else:
        v = "PROOF_CHECK_FAILED"
    R["verdict"] = v
    R["minutes"] = round((time.time() - T0) / 60, 1)
    save("results.json")
    log("STATUS twistproof", v, json.dumps(R["predictions"]))


if __name__ == "__main__":
    main()
