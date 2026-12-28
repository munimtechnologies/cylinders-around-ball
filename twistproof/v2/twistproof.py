#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""twistproof v2: computational checks for multiring/PROOF.md, and a pre-registered attempt to break its
second-window step (Proposition 6) with five and six rings.

Pre-registered in PREREGISTRATION.md (frozen before the run).  Self-contained: standard library + mpmath.
Changes from v1 (graded UNVALIDATED on 2026-12-28; see results/twistproof-v1/GRADING.md):
  * mpmath 1.4.1 has no iv.atan; v2 encloses atan by a verified interval (sin/cos sign test), so interval
    certificates actually run;
  * the lattice spacing in a certificate is the interval 2 pi / n, not a rounded float;
  * P4 brute force runs on an interval-certified configuration (in v1 it only ran where nothing was certified);
  * P5: direct-geometry scans around both zeros of every pair of every certified configuration;
  * P6: the second-window law for five and six rings (ballmulti-v1 Part A configurations) and a K = 2 control:
    per-pair failure frequencies of Lemma 5 (c) for the second zero, under random shifts zeta, against the
    probability 2 |dY/dX| / sigma that Proposition 6's union bound uses.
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

import mpmath
from mpmath import mp, iv

DPS = 60
mp.dps = DPS
iv.dps = DPS
HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
SEED = 20261228


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


# ============================================================================ arithmetic contexts

class MPCtx:
    """Plain 60-digit floating point (used for searching and frequencies; never for claims)."""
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

    def hi(self, x):
        return mp.mpf(x)


def _lo(x):
    return mp.make_mpf(x._mpi_[0])


def _hi(x):
    return mp.make_mpf(x._mpi_[1])


def iv_atan(x):
    """Verified enclosure of atan over the interval x.

    atan is increasing.  For a candidate al just below atan(lo): sin(al) - lo cos(al) = cos(al) (tan(al) - lo) < 0
    proves al < atan(lo) once cos(al) > 0 is also proved.  Both signs are checked in interval arithmetic, so the result
    does not depend on how accurate mp.atan is."""
    lo, hi = _lo(x), _hi(x)
    eps = mp.mpf(2) ** (-(mp.prec - 16))
    al = mp.atan(lo)
    ah = mp.atan(hi)
    al = al - eps * (1 + abs(al))
    ah = ah + eps * (1 + abs(ah))
    A = iv.mpf(al)
    H = iv.mpf(ah)
    cA, cH = iv.cos(A), iv.cos(H)
    if not (_lo(cA) > 0 and _lo(cH) > 0):
        raise ValueError("atan enclosure: cos not positive")
    gl = iv.sin(A) - iv.mpf(lo) * cA
    gh = iv.sin(H) - iv.mpf(hi) * cH
    if not (_hi(gl) < 0 and _lo(gh) > 0):
        raise ValueError("atan enclosure not verified")
    return iv.mpf([_lo(A), _hi(H)])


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
        return iv_atan(x)

    def lo(self, x):
        return _lo(x)

    def hi(self, x):
        return _hi(x)

    def pos(self, x):
        try:
            return bool(_lo(x) > 0)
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
        out["atan_pi"] = (not IVC.pos(x)) and (not IVC.pos(-x)) and bool(IVC.lo(-abs(x)) > -mp.mpf(10) ** -50)
        ok_enc = True
        for t in ("-3.7", "-0.25", "1e-9", "0.5", "12"):
            tt = mp.mpf(t)
            e = IVC.atan(IVC.num(tt))
            ref = mp.atan(tt)
            ok_enc = ok_enc and bool(IVC.lo(e) <= ref <= IVC.hi(e)) and bool(IVC.hi(e) - IVC.lo(e) < mp.mpf(10) ** -50)
        out["atan_encloses"] = ok_enc
        s = IVC.sin(IVC.num(mp.mpf(1) / 3))
        out["sin_encloses"] = bool(IVC.lo(s) <= mp.sin(mp.mpf(1) / 3) <= IVC.hi(s))
        p = 2 * IVC.pi / 7
        out["pi_over_n_encloses"] = bool(IVC.lo(p) <= 2 * mp.pi / 7 <= IVC.hi(p))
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


def scaled_model(x, y, Phi, F, eta, label):
    """A ballmulti Part A column configuration (sigma = 1, min scaled distance F) rescaled to min distance 1 + eta
    by the Heisenberg dilation (X, Y, P, sigma) -> (sX, sY, s^2 P, s^2 sigma)."""
    F = mp.mpf(F)
    s2 = (1 + mp.mpf(eta)) / F
    s = mp.sqrt(s2)
    return {"K": len(x), "X": [s * mp.mpf(t) for t in x], "Y": [s * mp.mpf(t) for t in y],
            "P": [s2 * mp.mpf(t) for t in Phi], "sigma": s2, "label": label, "F": F}


def control_K2():
    """K = 2 control with a wide second window: X = (0, 1), Y = (0, 1.5), sigma = 4, r_01 = sigma / 2.
    Predicted second-window failure probability 2 * 1.5 / 4 = 0.75."""
    sg = mp.mpf(4)
    X = [mp.mpf(0), mp.mpf(1)]
    Y = [mp.mpf(0), mp.mpf("1.5")]
    P = [mp.mpf(0), X[1] * (Y[0] + Y[1]) / 2 + sg / 2]
    return {"K": 2, "X": X, "Y": Y, "P": P, "sigma": sg, "label": "control K2 slope 1.5 sigma 4"}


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
                         "second_halfwidth": float(abs(dY / dX)), "p_second": float(min(1, 2 * abs(dY / dX) / sg))})
    return {"sigma": float(sg), "density_K_over_sigma": float(K / sg), "min_ratio_main": float(worst),
            "union_bound": float(union), "same_ring_ok": bool(sg > 1), "pairs": rows,
            "conditions_hold": bool(sg > 1 and worst > 1 and union < 1)}


def build(M, psi0, n, zeta=None, delta=None):
    """Physical rings for n lines each (or a given delta).  Ring 0 at phase 0; ring k anchored on the exact main zero of
    pair (0, k) at the model offset r_0k.  Returns dict of exact mp parameters."""
    K = M["K"]
    psi0 = mp.mpf(psi0)
    c0, s0 = mp.cos(psi0), mp.sin(psi0)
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

def lattice_step(C, B):
    """The longitude step of the rings: the interval 2 pi / n when n is known (v1 used a rounded float)."""
    if B.get("n"):
        return 2 * C.pi / B["n"]
    return C.num(B["delta"])


def cert_pair(C, a1, p1, f1, a2, p2, f2, dl, tau):
    """Lemma 5 for the pair (ring 1 line at longitude f1, ring 2 lines at f2 + dl Z); dl is already in context C."""
    A1, P1, A2, P2 = C.num(a1), C.num(p1), C.num(a2), C.num(p2)
    ta = C.num(tau)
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
    K, a, psi, phi, tau = B["K"], B["a"], B["psi"], B["phi"], B["tau"]
    dl = lattice_step(C, B)
    fails = []
    for k in range(K):
        D = same_ring_D(C, C.num(a[k]), C.num(psi[k]), dl)
        if not C.pos(D - C.num(tau)):
            fails.append({"pair": [k, k], "fail": ["same_ring"]})
    for j in range(K):
        for k in range(j + 1, K):
            r = cert_pair(C, a[j], psi[j], phi[j], a[k], psi[k], phi[k], dl, tau)
            if r["fail"]:
                fails.append({"pair": [j, k], "fail": r["fail"]})
    return (not fails), fails


def zeta_period(M, psi0, n):
    psi0m = mp.mpf(psi0)
    delta = 2 * mp.pi / n
    tau = delta * mp.cos(psi0m) / M["sigma"]
    lam = mp.sqrt(tau)
    return delta * mp.sin(psi0m) / lam


def random_zeta(M, psi0, n, rng):
    period = zeta_period(M, psi0, n)
    return [mp.mpf(0)] + [period * 2 * mp.mpf(rng.random()) for _ in range(M["K"] - 1)]


def zeta_trials(M, psi0, n, trials, rng):
    """zeta = 0 first, then random shifts of X_k (k >= 1) over two periods of the second-zero motion."""
    yield [mp.mpf(0)] * M["K"]
    for _ in range(trials):
        yield random_zeta(M, psi0, n, rng)


def certify_n(M, psi0, n, trials, rng, use_iv):
    t0 = time.time()
    tried = 0
    last = None
    mp_ok_iv_fail = 0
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
                mp_ok_iv_fail += 1
                last = fails_iv
                continue
        rec["mp_ok_iv_fail"] = mp_ok_iv_fail
        rec["tau"] = mp.nstr(B["tau"], 25)
        rec["Ntau_over_2pi"] = float(M["K"] * n * B["tau"] / (2 * mp.pi))
        if use_iv:
            Rl = IVC.lo(IVC.num(B["tau"]) / (2 - IVC.num(B["tau"])))
            rec["NR_over_pi_lower"] = float(IVC.lo(M["K"] * n * IVC.num(Rl) / IVC.pi))
        else:
            Rl = B["tau"] / (2 - B["tau"])
        rec["R_lower"] = mp.nstr(Rl, 25)
        rec["seconds"] = round(time.time() - t0, 3)
        rec["_B"] = B
        return rec
    return {"n": n, "N": M["K"] * n, "zeta_trials": tried, "mp_ok": False, "iv_ok": False,
            "mp_ok_iv_fail": mp_ok_iv_fail, "last_fails": (last or [])[:6], "seconds": round(time.time() - t0, 3)}


def exact_params(B):
    def ex(x):
        m, e = mp.mpf(x).man_exp
        return "%d*2^%d" % (m, e)
    return {"n": B["n"], "K": B["K"], "a": [ex(t) for t in B["a"]], "psi": [ex(t) for t in B["psi"]],
            "phi": [ex(t) for t in B["phi"]], "tau": ex(B["tau"]),
            "format": "ring k: n lines tangent to the unit sphere at latitude a_k, longitudes phi_k + 2 pi m / n "
                      "(m = 0..n-1), direction = north tangent rotated east by psi_k; numbers are exact binary "
                      "rationals man*2^exp; claim: every pair of lines is at distance >= tau"}


# ============================================================================ independent checks (P4, P5)

def brute_min(B, dps=40):
    """Direct geometry, all pairs, via the rotation symmetry: line (j, 0) against every line of ring k (serial)."""
    best, arg = None, None
    for j in range(B["K"]):
        for k in range(j, B["K"]):
            b, m = _brute_range(B["a"], B["psi"], B["phi"], B["n"], j, k, 0, B["n"], dps)
            if b is not None and (best is None or b < best):
                best, arg = b, (j, k, m)
    return best, arg


def _brute_range(a, psi, phi, n, j, k, m0, m1, dps):
    with mp.workdps(dps):
        step = 2 * mp.pi / n
        P1, d1 = line_pd(a[j], psi[j], phi[j])
        best, arg = None, None
        for m in range(m0, m1):
            if j == k and m == 0:
                continue
            P2, d2 = line_pd(a[k], psi[k], phi[k] + step * m)
            D = direct_dist(P1, d1, P2, d2)
            if best is None or D < best:
                best, arg = D, m
        return (+best if best is not None else None), arg


def _brute_task(args):
    a, psi, phi, n, j, k, m0, m1, dps = args
    b, m = _brute_range(a, psi, phi, n, j, k, m0, m1, dps)
    return (None if b is None else b), (j, k, m)


def brute_min_par(B, workers, dps=40, chunks_per_pair=16):
    K, n = B["K"], B["n"]
    tasks = []
    for j in range(K):
        for k in range(j, K):
            step = max(1, -(-n // chunks_per_pair))
            for m0 in range(0, n, step):
                tasks.append((B["a"], B["psi"], B["phi"], n, j, k, m0, min(n, m0 + step), dps))
    if workers > 1:
        with mproc.Pool(workers) as pool:
            res = pool.map(_brute_task, tasks)
    else:
        res = [_brute_task(t) for t in tasks]
    best, arg = None, None
    for b, ar in res:
        if b is not None and (best is None or b < best):
            best, arg = b, ar
    return best, arg


def near_zero_scan(B, width=60):
    """Direct geometry at every lattice point within `width` steps of both zeros of every pair (j < k), and the
    first 3 neighbours inside each ring.  Returns the minimum of distance / tau."""
    K, n, tau = B["K"], B["n"], B["tau"]
    step = 2 * mp.pi / n
    worst, arg = None, None
    for j in range(K):
        P1, d1 = line_pd(B["a"][j], B["psi"][j], B["phi"][j])
        for m in (1, 2, 3):
            P2, d2 = line_pd(B["a"][j], B["psi"][j], B["phi"][j] + step * m)
            r = direct_dist(P1, d1, P2, d2) / tau
            if worst is None or r < worst:
                worst, arg = r, (j, j, m)
        for k in range(j + 1, K):
            th1, th2, _, _ = zeros(MPC, B["a"][j], B["psi"][j], B["a"][k], B["psi"][k])
            off = B["phi"][k] - B["phi"][j]
            for z in (th1, th2):
                mc = int(mp.nint((z - off) / step))
                for m in range(mc - width, mc + width + 1):
                    P2, d2 = line_pd(B["a"][k], B["psi"][k], B["phi"][k] + step * m)
                    r = direct_dist(P1, d1, P2, d2) / tau
                    if worst is None or r < worst:
                        worst, arg = r, (j, k, m)
    return worst, arg


# ============================================================================ P6: the second-window law

def window_law(M, psi0, n, Z, rng):
    rep = model_report(M)
    K = M["K"]
    pairs = [(j, k) for j in range(K) for k in range(j + 1, K)]
    c1 = {p: 0 for p in pairs}
    c2 = {p: 0 for p in pairs}
    other = 0
    success = 0
    for _ in range(Z):
        B = build(M, psi0, n, zeta=random_zeta(M, psi0, n, rng))
        ok, fails = certify(MPC, B)
        if ok:
            success += 1
        for f in fails:
            p = tuple(f["pair"])
            tags = f["fail"]
            if p[0] == p[1]:
                other += 1
                continue
            if "c1" in tags:
                c1[p] += 1
            if "c2" in tags:
                c2[p] += 1
            if any(t not in ("c1", "c2") for t in tags):
                other += 1
    rows = []
    upper_ok, two_sided_ok = True, True
    psum = 0.0
    for row in rep["pairs"]:
        p = (row["j"], row["k"])
        pr = row["p_second"]
        psum += pr
        se = math.sqrt(max(pr * (1 - pr), 0.0) / Z)
        band = 4 * se + 0.01
        f2 = c2[p] / Z
        up = f2 <= pr + band
        two = abs(f2 - pr) <= band
        upper_ok = upper_ok and up
        two_sided_ok = two_sided_ok and two
        rows.append({"pair": list(p), "p_pred": pr, "freq_c2": f2, "band": band, "upper_ok": up, "two_sided_ok": two,
                     "freq_c1": c1[p] / Z})
    c1_total = sum(c1.values())
    succ = success / Z
    return {"label": M["label"], "n": n, "Z": Z, "psi0": str(psi0), "model": rep, "pairs": rows,
            "c1_failures": c1_total, "other_failures": other, "success_fraction": succ,
            "union_floor": 1 - psum, "success_ok": bool(succ >= 1 - psum - 0.05),
            "upper_ok": upper_ok, "two_sided_ok": two_sided_ok}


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
    """Section 3 expansions for every pair of M at the given lambdas: normalised errors."""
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
    keys = ["theta1", "offset_minus_r", "Delta", "Kc", "S1", "S2", "same_ring"]
    lam_ref = min(lams, key=lambda t: abs(math.log10(t) + 3))
    lam_min = min(lams)
    bounded = {}
    for kk in keys:
        ref = max([r[kk] for r in rows if kk in r and abs(r["lambda"] - lam_ref) < lam_ref * 1e-9] or [0])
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

# ballmulti-v1 results.json, partA, span_max 16 (sigma = 1 normalisation, min scaled distance F)
PARTA_K5 = {"x": [0.0, 3.5594222368375044, 5.695795595428834, 10.731336488198313, 7.394620119181181],
            "y": [0.0, 0.14770408672231775, 3.143877961666676e-05, 0.14901771254956706, -0.5462313796622833],
            "Phi": [0.0, 0.7894453804194543, 0.4731076711988942, 1.3265141635123587, 0.5060297154872132],
            "F": 0.47301813676045545}
PARTA_K6 = {"x": [0.0, 4.303656567805546, 6.560198203458472, 9.846988438330921, 3.7495460810915135,
                  9.413374695881506],
            "y": [0.0, 0.13222216286074437, 0.0001778099304906219, 0.1760161887824557, 0.3633338404466255,
                  0.042106198739468845],
            "Phi": [0.0, 0.7981356433595044, 0.37935031609331105, 1.273688293160807, 0.2504139807403737,
                    0.819392724685688],
            "F": 0.3787670817609004}


def many_ring_models():
    return {
        "K5": (scaled_model(PARTA_K5["x"], PARTA_K5["y"], PARTA_K5["Phi"], PARTA_K5["F"], "0.03", "partA K5 eta .03"),
               "0.1"),
        "K6": (scaled_model(PARTA_K6["x"], PARTA_K6["y"], PARTA_K6["Phi"], PARTA_K6["F"], "0.03", "partA K6 eta .03"),
               "0.1"),
        "K5b": (scaled_model(PARTA_K5["x"], PARTA_K5["y"], PARTA_K5["Phi"], PARTA_K5["F"], "0.01",
                             "partA K5 eta .01"), "0.05"),
    }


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
    R = {"study": "twistproof-v2", "seed": SEED, "python": sys.version.split()[0], "mpmath": mpmath.__version__,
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
    save()

    # ---- P1
    try:
        R["P1_closed_forms"] = check_closed_forms(200, rng)
    except Exception:
        R["P1_closed_forms"] = {"ok": False, "error": traceback.format_exc()[-2000:]}
    log("P1", json.dumps(jsonable(R["P1_closed_forms"])))
    save()

    # ---- P2 (zigzag A and five rings)
    P2 = {}
    lams = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
    try:
        MA = zigzag_model(PARAM_SETS["A"]["rho"], PARAM_SETS["A"]["eta"])
        eA = check_expansions(MA, PARAM_SETS["A"]["psi0"], lams)
        M5, p5 = many_ring_models()["K5"]
        e5 = check_expansions(M5, p5, lams)
        P2 = {"zigzag_A": {"bounded": eA["bounded"], "ok": eA["ok"]},
              "K5": {"bounded": e5["bounded"], "ok": e5["ok"]}, "ok": bool(eA["ok"] and e5["ok"])}
        with open(os.path.join(out, "expansions.json"), "w") as f:
            json.dump(jsonable({"zigzag_A": eA["rows"], "K5": e5["rows"]}), f, indent=1)
    except Exception:
        P2 = {"ok": False, "error": traceback.format_exc()[-2000:]}
    R["P2_expansions"] = P2
    log("P2", json.dumps(jsonable({k: v.get("ok") if isinstance(v, dict) else v for k, v in P2.items()})))
    save()

    certified = []   # (label, n, B) of interval-certified configurations, for P5

    # ---- P3 log grid for sets A, B, C
    grid = sorted(set(int(round(10 ** (e / 4.0))) for e in range(8, 49)))
    graded = [n for n in grid if n >= 10 ** 7]
    first_pass = {}
    for name, ps in PARAM_SETS.items():
        M = zigzag_model(ps["rho"], ps["eta"])
        S = {"params": ps, "model": model_report(M), "grid": []}
        R["sets"][name] = S
        for n in grid:
            if time.time() > deadline - 3600:
                S["grid"].append({"n": n, "skipped": "budget"})
                continue
            try:
                rec = certify_n(M, ps["psi0"], n, args.trials, rng, use_iv)
            except Exception:
                rec = {"n": n, "error": traceback.format_exc()[-1500:]}
            B = rec.pop("_B", None)
            if B is not None and rec.get("iv_ok") is True:
                with open(os.path.join(out, "certs", "%s_n%d.json" % (name, n)), "w") as f:
                    json.dump(exact_params(B), f, indent=1)
                certified.append((name, n, B))
                if name not in first_pass:
                    first_pass[name] = (n, B)
            S["grid"].append(rec)
            log("set", name, "n", n, "mp", rec.get("mp_ok"), "iv", rec.get("iv_ok"), "trials", rec.get("zeta_trials"),
                "ratio", rec.get("Ntau_over_2pi"))
            save()
        cg = [g for g in S["grid"] if g["n"] in graded]
        S["all_graded_certified"] = bool(cg and all(g.get("iv_ok") is True for g in cg))
        S["v1_range_1e6_certified"] = bool(all(g.get("iv_ok") is True for g in S["grid"] if g["n"] >= 10 ** 6))
        passed = [g["n"] for g in S["grid"] if g.get("iv_ok") is True]
        S["smallest_certified_n"] = min(passed) if passed else None
        S["mp_ok_iv_fail_total"] = sum(g.get("mp_ok_iv_fail", 0) for g in S["grid"])
        S["ratio_Ntau_over_2pi"] = S["model"]["density_K_over_sigma"] * float(mp.cos(mp.mpf(ps["psi0"])))

    # ---- P4 brute force on interval-certified configurations
    P4 = {"runs": [], "disagreements": 0}
    try:
        targets = []
        fa = first_pass.get("A")
        if fa is not None and fa[0] <= 60000:
            targets.append(("A", fa[0], fa[1]))
        else:
            M = zigzag_model(PARAM_SETS["A"]["rho"], PARAM_SETS["A"]["eta"])
            for n in range(12000, 60001, 37):
                if time.time() > deadline - 3000:
                    break
                rec = certify_n(M, PARAM_SETS["A"]["psi0"], n, 8, rng, use_iv)
                B = rec.pop("_B", None)
                if B is not None and rec.get("iv_ok") is True:
                    targets.append(("A", n, B))
                    break
        fb = first_pass.get("B")
        if fb is not None and fb[0] <= 400000:
            targets.append(("B", fb[0], fb[1]))
        for name, n, B in targets:
            if time.time() > deadline - 2400 and P4["runs"]:
                P4["skipped_B_budget"] = True
                break
            t0 = time.time()
            bm, arg = brute_min_par(B, args.workers)
            row = {"set": name, "n": n, "N": B["K"] * n, "certified_iv": True, "brute_min": mp.nstr(bm, 25),
                   "tau": mp.nstr(B["tau"], 25), "brute_min_over_tau": float(bm / B["tau"]), "argmin": list(arg),
                   "seconds": round(time.time() - t0, 1)}
            if bm < B["tau"]:
                row["DISAGREEMENT"] = True
                P4["disagreements"] += 1
            P4["runs"].append(row)
            log("P4", json.dumps(jsonable(row)))
            save()
        P4["ok"] = bool(P4["disagreements"] == 0 and len(P4["runs"]) > 0)
    except Exception:
        P4["error"] = traceback.format_exc()[-2000:]
        P4["ok"] = False
    R["P4_brute_force"] = P4
    save()

    # ---- P6 the second-window law for five and six rings (+ K = 2 control), and their interval certificates
    P6 = {"law": [], "iv": {}}
    try:
        models = many_ring_models()
        law_runs = [("K5", 10 ** 10, 400), ("K6", 10 ** 10, 400), ("K5", 10 ** 12, 200), ("K6", 10 ** 12, 200)]
        for key, n, Z in law_runs:
            if time.time() > deadline - 1500:
                P6["law"].append({"label": key, "n": n, "skipped": "budget"})
                continue
            M, psi0 = models[key]
            res = window_law(M, psi0, n, Z, rng)
            P6["law"].append(res)
            log("P6 law", key, n, "upper", res["upper_ok"], "two-sided", res["two_sided_ok"], "c1", res["c1_failures"],
                "other", res["other_failures"], "success", res["success_fraction"], "floor", res["union_floor"])
            save()
        ctrl = window_law(control_K2(), "0.1", 10 ** 10, 400, rng)
        P6["control_K2"] = ctrl
        log("P6 control", json.dumps(jsonable({k: ctrl[k] for k in ("upper_ok", "two_sided_ok", "c1_failures",
                                                                       "success_fraction")})),
            json.dumps(jsonable(ctrl["pairs"])))
        for key in ("K5", "K6", "K5b"):
            M, psi0 = models[key]
            P6["iv"][key] = {"model": model_report(M), "grid": []}
            for n in (10 ** 8, 10 ** 10, 10 ** 12):
                if time.time() > deadline - 600:
                    P6["iv"][key]["grid"].append({"n": n, "skipped": "budget"})
                    continue
                rec = certify_n(M, psi0, n, args.trials, rng, use_iv)
                B = rec.pop("_B", None)
                if B is not None and rec.get("iv_ok") is True:
                    with open(os.path.join(out, "certs", "%s_n%d.json" % (key, n)), "w") as f:
                        json.dump(exact_params(B), f, indent=1)
                    certified.append((key, n, B))
                P6["iv"][key]["grid"].append(rec)
                log("P6 iv", key, n, rec.get("mp_ok"), rec.get("iv_ok"), rec.get("zeta_trials"), rec.get("Ntau_over_2pi"))
                save()
    except Exception:
        P6["error"] = traceback.format_exc()[-2000:]
    R["P6_second_window"] = P6
    save()

    # ---- P5 direct near-zero scans of every interval-certified configuration
    P5 = {"scanned": 0, "worst_ratio": None, "worst": None, "violations": []}
    try:
        for label, n, B in certified:
            if time.time() > deadline - 120:
                P5["stopped_budget"] = True
                break
            w, arg = near_zero_scan(B)
            P5["scanned"] += 1
            if P5["worst_ratio"] is None or w < P5["worst_ratio"]:
                P5["worst_ratio"] = w
                P5["worst"] = {"label": label, "n": n, "at": list(arg)}
            if w < 1:
                P5["violations"].append({"label": label, "n": n, "ratio": mp.nstr(w, 20), "at": list(arg)})
        P5["ok"] = bool(P5["scanned"] > 0 and not P5["violations"])
        P5["worst_ratio"] = None if P5["worst_ratio"] is None else float(P5["worst_ratio"])
    except Exception:
        P5["error"] = traceback.format_exc()[-2000:]
        P5["ok"] = False
    R["P5_near_zero_direct"] = P5
    log("P5", json.dumps(jsonable(P5)))
    save()

    # ---- grade
    p1 = bool(R["P1_closed_forms"].get("ok"))
    p2 = bool(R["P2_expansions"].get("ok"))
    p3 = all(R["sets"][s].get("all_graded_certified") for s in PARAM_SETS)
    p4 = bool(R["P4_brute_force"].get("ok"))
    p5 = bool(R["P5_near_zero_direct"].get("ok"))
    laws = [x for x in P6.get("law", []) if "skipped" not in x]
    p6_models = bool(len(laws) == 4 and all(x["model"]["conditions_hold"] for x in laws))
    p6_upper = bool(len(laws) == 4 and all(x["upper_ok"] for x in laws))
    p6_main = bool(len(laws) == 4 and all(x["c1_failures"] == 0 for x in laws if x["model"]["conditions_hold"]))
    p6_success = bool(len(laws) == 4 and all(x["success_ok"] for x in laws))
    ivs = P6.get("iv", {})
    p6_iv = bool(all(any(g.get("n") == n and g.get("iv_ok") is True for g in ivs.get(key, {}).get("grid", []))
                     for key in ("K5", "K6", "K5b") for n in (10 ** 10, 10 ** 12)))
    ctrl = P6.get("control_K2", {})
    p6_control = bool(ctrl.get("two_sided_ok"))
    p6 = bool(p6_models and p6_upper and p6_main and p6_success and p6_iv and p6_control)
    valid = bool(R["gates"]["G1_tests"] and use_iv)
    R["predictions"] = {"P1_closed_forms": p1, "P2_expansions": p2, "P3_iv_certified_1e7_to_1e12": p3,
                        "P4_brute_force_on_certified": p4, "P5_near_zero_direct": p5,
                        "P6a_second_window_upper": p6_upper, "P6a_main_window_no_c1": p6_main,
                        "P6b_success_floor": p6_success, "P6c_many_ring_iv_certificates": p6_iv,
                        "P6d_control_two_sided": p6_control, "P6f_models_satisfy_prop6": p6_models,
                        "P6e_law_two_sided_info": bool(laws and all(x["two_sided_ok"] for x in laws))}
    if not valid:
        v = "UNVALIDATED"
    elif not (p4 and p5):
        v = "CERTIFIER_DISAGREES"
    elif len(laws) == 4 and not (p6_upper and p6_main):
        v = "PROP6_BROKEN"
    elif p1 and p2 and p3 and p6:
        v = "PROOF_MECHANISM_CONFIRMED"
    elif p1 and p3 and p6 and not p2:
        v = "CERTIFIED_BUT_EXPANSION_OFF"
    else:
        v = "PROOF_CHECK_FAILED"
    R["verdict"] = v
    R["minutes"] = round((time.time() - T0) / 60, 1)
    save("results.json")
    log("STATUS twistproof-v2", v, json.dumps(R["predictions"]))


if __name__ == "__main__":
    main()
