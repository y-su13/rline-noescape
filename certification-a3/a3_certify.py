# -*- coding: utf-8 -*-
"""a3_certify.py -- rigorous interval certification for the three edges of
Q = [-2,1] x [0,2] and for the two corner expansions.

Run:
  python a3_certify.py
Writes a3_certify.json and prints a summary.

Mathematical content is described in the report; the numerical engine is
a3_iv.py (mpmath.iv, from-scratch Euler-Maclaurin + functional equation).
"""
import sys, json, time
from fractions import Fraction
import mpmath
from mpmath import iv

A3 = r"D:\公众号\论文发表\_review\a3"
sys.path.insert(0, A3)
import a3_iv
from a3_iv import (set_prec, get_prec, box_from_corners, zeta_box, em_zeta_box,
                   func_zeta_box, loggamma_box, euler_gamma_iv, frac_iv, iv_between,
                   badd, bsub, bmul, bscale, bdiv, babs_upper, babs2)

mpmath.mp.dps = 80
PREC = 200
set_prec(PREC)
t_start = time.time()

def mpf(x):
    return mpmath.mpf(x)

def nstr(x, n=25):
    return mpmath.nstr(x, n)

def lo(I):
    return mpf(I.a)

def hi(I):
    return mpf(I.b)

def wd(I):
    return hi(I) - lo(I)

def mid(I):
    return (lo(I) + hi(I)) / 2

# ===========================================================================
# Edge certification by adaptive boxes
# ===========================================================================
DEPTH_MAX = 80
WIDTH_MIN = Fraction(1, 10 ** 30)

def edge_box(kind, a, b):
    """Build the box for the edge parametrised by [a,b] (Fractions)."""
    if kind == "top":
        return box_from_corners(a, b, 2, 2)
    if kind == "left":
        return box_from_corners(-2, -2, a, b)
    if kind == "right":
        return box_from_corners(1, 1, a, b)
    raise ValueError(kind)

def sign_definite(I):
    return (I.a > 0) or (I.b < 0)

def certify_edge(kind, a, b, w0=Fraction(1, 20), route_split=None, tight_factor=0.5):
    """Adaptive interval cover of one edge.

    A box is accepted only when the enclosure of u=Re zeta excludes 0 AND the
    enclosure width is at most half of the certified lower bound of |u| (this
    keeps the reported lower bounds meaningful).  Otherwise it is bisected.

    Returns certified boxes (each: (a,b,lower bound of |u|, sign, depth)) and
    a list of unresolved boxes (should be empty).
    """
    cuts = [a]
    x = a
    while x < b:
        x = min(b, x + w0)
        cuts.append(x)
    if route_split is not None and a < route_split < b:
        cuts = sorted(set(cuts) | {route_split})
    stack = [(cuts[i], cuts[i + 1], 0) for i in range(len(cuts) - 1)]
    stack.reverse()
    certified = []
    unresolved = []
    max_depth = 0
    n_eval = 0
    while stack:
        x0, x1, depth = stack.pop()
        if x1 <= x0:
            continue
        S = edge_box(kind, x0, x1)
        Z = zeta_box(S)
        n_eval += 1
        U = Z[0]
        if sign_definite(U):
            lb = min(abs(lo(U)), abs(hi(U)))
            tight = wd(U) <= mpf(tight_factor) * lb
            if tight or depth >= DEPTH_MAX:
                certified.append({"a": str(x0), "b": str(x1), "depth": depth,
                                  "sign": 1 if lo(U) > 0 else -1,
                                  "u_lo": nstr(lo(U), 12), "u_hi": nstr(hi(U), 12),
                                  "lower_abs": nstr(lb, 12), "tight": bool(tight)})
                max_depth = max(max_depth, depth)
            else:
                if (x1 - x0) < WIDTH_MIN:
                    certified.append({"a": str(x0), "b": str(x1), "depth": depth,
                                      "sign": 1 if lo(U) > 0 else -1,
                                      "u_lo": nstr(lo(U), 12), "u_hi": nstr(hi(U), 12),
                                      "lower_abs": nstr(lb, 12), "tight": False})
                    max_depth = max(max_depth, depth)
                else:
                    m = (x0 + x1) / 2
                    stack.append((m, x1, depth + 1))
                    stack.append((x0, m, depth + 1))
        else:
            if depth >= DEPTH_MAX or (x1 - x0) < WIDTH_MIN:
                unresolved.append({"a": str(x0), "b": str(x1), "depth": depth,
                                   "u_interval": [nstr(lo(U), 12), nstr(hi(U), 12)]})
            else:
                m = (x0 + x1) / 2
                stack.append((m, x1, depth + 1))
                stack.append((x0, m, depth + 1))
    if certified:
        best = min(certified, key=lambda r: mpf(r["lower_abs"]))
        min_lb = mpf(best["lower_abs"])
        argmin = (best["a"], best["b"])
        sign = best["sign"]
        n_tight = sum(1 for r in certified if r["tight"])
    else:
        min_lb, argmin, sign, n_tight = mpf(0), None, 0, 0
    return {"kind": kind, "param_range": [str(a), str(b)],
            "boxes": len(certified),
            "n_tight": n_tight,
            "evaluations": n_eval,
            "max_depth": max_depth,
            "min_lower_bound": nstr(min_lb, 20),
            "argmin_box": argmin,
            "sign": sign,
            "unresolved": unresolved,
            "certified": certified}

# ===========================================================================
# Corner (-2,0):  u(-2+it)=t^2 phi(t^2),  phi(t^2) = -F(it),
#                 F(z) = (zeta(-2+z)+zeta(-2-z))/(2 z^2),  F(0)=zeta''(-2)/2
# ===========================================================================
def sup_abs_zeta_square(cx, cy, half, cells):
    """Rigorous upper bound of |zeta| over the square [cx-half,cx+half] x [cy-half,cy+half]."""
    best = mpf(0)
    h = Fraction(2) * half / cells
    n_eval = 0
    for i in range(cells):
        x0 = Fraction(cx) - half + i * h
        x1 = x0 + h
        for j in range(cells):
            y0 = Fraction(cy) - half + j * h
            y1 = y0 + h
            S = box_from_corners(x0, x1, y0, y1)
            Z = zeta_box(S)
            n_eval += 1
            b = mpf(babs_upper(Z))
            if b > best:
                best = b
    return best, n_eval

def corner_D(r=Fraction(1, 5), rho=Fraction(1, 5), delta=Fraction(1, 15),
             M_nodes=256, narc=128, cells=16):
    """Rigorous analysis of u(-2+it) for 0<t<=delta."""
    out = {"r": str(r), "rho": str(rho), "delta": str(delta),
           "M_nodes": M_nodes, "narc": narc, "cells": cells}
    t0 = time.time()
    # ---- (1) sup |zeta| over square (half 1/4) covering the disk radius r*e^rho
    Rex = Fraction(1, 4)
    B, nev = sup_abs_zeta_square(-2, 0, Rex, cells)
    out["sup_abs_zeta_square"] = nstr(B, 15)
    out["sup_square_half"] = str(Rex)
    out["sup_evals"] = nev
    out["sup_time_s"] = round(time.time() - t0, 1)
    # ---- (2) trapezoidal rule for F(0)
    t0 = time.time()
    two_pi = 2 * iv.pi
    Ssum = (iv.mpf(0), iv.mpf(0))
    for j in range(M_nodes):
        theta = iv.pi * frac_iv(Fraction(2 * j, M_nodes))  # 2 pi j / M
        cs = iv.cos(theta); sn = iv.sin(theta)
        h = (frac_iv(r) * cs, frac_iv(r) * sn)
        s1 = badd((iv.mpf(-2), iv.mpf(0)), h)  # -2 + h
        s2 = bsub((iv.mpf(-2), iv.mpf(0)), h)            # -2 - h
        z1 = func_zeta_box(s1)
        z2 = func_zeta_box(s2)
        num = badd(z1, z2)
        h2 = bmul(h, h)
        den = bscale(h2, iv.mpf(2))
        F = bdiv(num, den)
        Ssum = badd(Ssum, F)
    Ssum = bscale(Ssum, frac_iv(Fraction(1, M_nodes)))
    # trapezoid error bound:  |I - T_M| <= 2 M_F q/(1-q), q=e^{-M rho}
    Bint = iv.mpf([0, B])
    e2rho = iv.exp(frac_iv(2 * rho))
    MF = Bint * e2rho / frac_iv(r * r)
    q = iv.exp(-iv.mpf(M_nodes) * frac_iv(rho))
    Etrap = iv.mpf(2) * MF * q / (iv.mpf(1) - q)
    Eball = iv.mpf([-1, 1]) * Etrap
    F0 = (Ssum[0] + Eball, Ssum[1] + Eball)
    out["MF_strip_bound"] = nstr(mpf(MF.b), 10)
    out["trap_error_bound"] = nstr(mpf(Etrap.b), 10)
    out["F0_enclosure_re"] = [nstr(lo(F0[0]), 30), nstr(hi(F0[0]), 30)]
    out["F0_enclosure_im"] = [nstr(lo(F0[1]), 10), nstr(hi(F0[1]), 10)]
    out["F0_center"] = nstr(mid(F0[0]), 30)
    out["trap_nodes_time_s"] = round(time.time() - t0, 1)
    # ---- (3) max_{|w|=r} |F(w)-F(0)|   (Cauchy/Schwarz on (F(z)-F(0))/z^2)
    t0 = time.time()
    maxd = mpf(0)
    for j in range(narc):
        th = iv.pi * iv_between(Fraction(2 * j, narc), Fraction(2 * (j + 1), narc))
        h = (frac_iv(r) * iv.cos(th), frac_iv(r) * iv.sin(th))
        s1 = badd((iv.mpf(-2), iv.mpf(0)), h)
        s2 = bsub((iv.mpf(-2), iv.mpf(0)), h)
        z1 = func_zeta_box(s1)
        z2 = func_zeta_box(s2)
        F = bdiv(badd(z1, z2), bscale(bmul(h, h), iv.mpf(2)))
        d = mpf(babs_upper(bsub(F, F0)))
        if d > maxd:
            maxd = d
    out["max_abs_F_minus_F0_on_circle"] = nstr(maxd, 10)
    out["circle_time_s"] = round(time.time() - t0, 1)
    # ---- (4) Cauchy bound and the final lower bound
    maxd_int = iv.mpf([0, maxd])
    bound = frac_iv(delta * delta / (r * r)) * maxd_int   # |F(it)-F0| <= bound
    c_iv = (-F0[0]) - bound
    c = mpf(c_iv.a)
    phi0 = (-F0[0])
    out["phi0_interval"] = [nstr(lo(phi0), 30), nstr(hi(phi0), 30)]
    out["phi0_lower_positive"] = bool(lo(phi0) > 0)
    out["cauchy_bound_at_delta"] = nstr(mpf(bound.b), 10)
    out["c_D_lower_bound"] = nstr(c, 10)
    out["u_lower_bound_formula"] = "u(-2+it) >= c_D * t^2 for 0 < t <= delta"
    out["certified"] = bool(c > 0 and lo(phi0) > 0)
    return out

# ===========================================================================
# Corner (1,0): u(1+it) -> gamma, u(1+it)=gamma+Re E(it),
#               E(h)=(zeta(1+h)+zeta(1-h))/2 - gamma, analytic in |h|<1,
#               E(0)=0, E even  =>  |E(it)| <= (t^2/r^2) max_{|w|=r}|E(w)|.
# ===========================================================================
def corner_E(r=Fraction(3, 20), delta=Fraction(1, 20), narc=256, M=24, K=12):
    out = {"r": str(r), "delta": str(delta), "narc": narc}
    t0 = time.time()
    gam = euler_gamma_iv(M=M, K=K)
    out["gamma_interval"] = [nstr(lo(gam), 35), nstr(hi(gam), 35)]
    out["gamma_psi_M"] = M
    out["gamma_psi_K"] = K
    # max_{|w|=r} |E(w)|
    t0 = time.time()
    maxE = mpf(0)
    for j in range(narc):
        th = iv.pi * iv_between(Fraction(2 * j, narc), Fraction(2 * (j + 1), narc))
        h = (frac_iv(r) * iv.cos(th), frac_iv(r) * iv.sin(th))
        s1 = badd((iv.mpf(1), iv.mpf(0)), h)
        s2 = bsub((iv.mpf(1), iv.mpf(0)), h)
        z1 = em_zeta_box(s1)
        z2 = em_zeta_box(s2)
        Ebox = bscale(badd(z1, z2), iv.mpf(1) / iv.mpf(2))
        Ebox = bsub(Ebox, (gam, iv.mpf(0)))
        d = mpf(babs_upper(Ebox))
        if d > maxE:
            maxE = d
    out["max_abs_E_on_circle"] = nstr(maxE, 10)
    out["circle_time_s"] = round(time.time() - t0, 1)
    maxE_int = iv.mpf([0, maxE])
    bound = frac_iv(delta * delta / (r * r)) * maxE_int
    c_iv = gam - bound
    c = mpf(c_iv.a)
    out["cauchy_bound_at_delta"] = nstr(mpf(bound.b), 10)
    out["c_E_lower_bound"] = nstr(c, 10)
    out["u_minus_gamma_bound"] = "|u(1+it)-gamma| <= (t^2/r^2)*max|E| for |t|<=r"
    out["certified"] = bool(c > 0)
    return out

# ===========================================================================
def main():
    set_prec(PREC)
    res = {"precision_bits": PREC, "started": time.strftime("%Y-%m-%d %H:%M:%S")}
    # ---------------- edges ----------------
    # top: t=2, sigma in [-2,1]; split at sigma=1/2
    t0 = time.time()
    A1 = certify_edge("top", Fraction(-2), Fraction(1, 2), w0=Fraction(1, 20))
    print("top part1 (sigma<=1/2): boxes=%d evals=%d depth=%d min|u|=%s unres=%d  [%.1fs]" % (
        A1["boxes"], A1["evaluations"], A1["max_depth"], A1["min_lower_bound"], len(A1["unresolved"]), time.time() - t0))
    t0 = time.time()
    A2 = certify_edge("top", Fraction(1, 2), Fraction(1), w0=Fraction(1, 20))
    print("top part2 (sigma>=1/2): boxes=%d evals=%d depth=%d min|u|=%s unres=%d  [%.1fs]" % (
        A2["boxes"], A2["evaluations"], A2["max_depth"], A2["min_lower_bound"], len(A2["unresolved"]), time.time() - t0))
    res["edge_A"] = {"parts": [A1, A2],
                     "boxes": A1["boxes"] + A2["boxes"],
                     "evaluations": A1["evaluations"] + A2["evaluations"],
                     "max_depth": max(A1["max_depth"], A2["max_depth"]),
                     "unresolved": A1["unresolved"] + A2["unresolved"],
                     "min_lower_bound": min([A1["min_lower_bound"], A2["min_lower_bound"]],
                                            key=lambda s: mpf(s))}
    # left: sigma=-2, t in [delta_D,2]
    t0 = time.time()
    B = certify_edge("left", Fraction(1, 15), Fraction(2), w0=Fraction(1, 40))
    print("left: boxes=%d evals=%d depth=%d min|u|=%s unres=%d [%.1fs]" % (
        B["boxes"], B["evaluations"], B["max_depth"], B["min_lower_bound"], len(B["unresolved"]), time.time() - t0))
    res["edge_B"] = B
    # right: sigma=1, t in [delta_E,2]
    t0 = time.time()
    C = certify_edge("right", Fraction(1, 20), Fraction(2), w0=Fraction(1, 40),
                     tight_factor=0.15)
    print("right: boxes=%d evals=%d depth=%d min|u|=%s unres=%d [%.1fs]" % (
        C["boxes"], C["evaluations"], C["max_depth"], C["min_lower_bound"], len(C["unresolved"]), time.time() - t0))
    res["edge_C"] = C
    # ---------------- corners ----------------
    t0 = time.time()
    D = corner_D()
    print("corner D: phi0=%s  c_D=%s  certified=%s [%.1fs]" % (
        D["phi0_interval"], D["c_D_lower_bound"], D["certified"], time.time() - t0))
    res["corner_D"] = D
    t0 = time.time()
    E = corner_E()
    print("corner E: gamma=%s  c_E=%s  certified=%s [%.1fs]" % (
        E["gamma_interval"], E["c_E_lower_bound"], E["certified"], time.time() - t0))
    res["corner_E"] = E
    res["wall_seconds"] = round(time.time() - t_start, 1)
    res["all_certified"] = bool(not res["edge_A"]["unresolved"] and not res["edge_B"]["unresolved"]
                                and not res["edge_C"]["unresolved"]
                                and D["certified"] and E["certified"])
    with open(A3 + r"\a3_certify.json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("\nAll certified:", res["all_certified"], " wall", res["wall_seconds"], "s")

if __name__ == "__main__":
    main()
