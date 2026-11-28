# -*- coding: utf-8 -*-
"""a3_arb.py -- SECOND, independent implementation of the same certification,
using python-flint / Arb ball arithmetic (acb.zeta) instead of our own
Euler-Maclaurin code.

Run:
  python a3_arb.py
Writes a3_arb.json.

This is a cross-check, not the primary computation: the primary certification
(a3_certify.py) uses the from-scratch mpmath.iv evaluator.  Arb is an
independent rigorous ball-arithmetic library with its own zeta implementation.
"""
import sys, json, time
from fractions import Fraction
import mpmath
from flint import acb, arb, ctx

A3 = r"D:\公众号\论文发表\_review\a3"
mpmath.mp.dps = 60
ctx.prec = 300

def mpf(x):
    return mpmath.mpf(x)

def nstr(x, n=25):
    return mpmath.nstr(x, n)

def frac_arb(fr):
    fr = Fraction(fr)
    return arb(fr.numerator) / arb(fr.denominator)

def mpf_frac(fr):
    fr = Fraction(fr)
    return mpmath.mpf(fr.numerator) / fr.denominator

def arb_lo(a):
    """lower endpoint of an arb ball as mpf (conservative; float conversion plus margin)"""
    m = mpf(float(a.mid()))
    r = mpf(float(a.rad()))
    return m - r - (abs(m) + 1) * mpf("1e-15")

def arb_hi(a):
    m = mpf(float(a.mid()))
    r = mpf(float(a.rad()))
    return m + r + (abs(m) + 1) * mpf("1e-15")

def box_ball(x0, x1, y0, y1):
    """acb ball covering the rectangle [x0,x1]x[y0,y1] (rectangular ball)."""
    mx = (Fraction(x0) + Fraction(x1)) / 2
    my = (Fraction(y0) + Fraction(y1)) / 2
    hx = (Fraction(x1) - Fraction(x0)) / 2
    hy = (Fraction(y1) - Fraction(y0)) / 2
    rad = (frac_arb(hx) * frac_arb(hx) + frac_arb(hy) * frac_arb(hy)).sqrt()
    return acb(frac_arb(mx), frac_arb(my)) + acb(arb(0, rad))

def real_ball(z):
    """arb ball containing Re z for all z in the acb ball."""
    r = z.rad()
    return z.real.mid() - r, z.real.mid() + r

# ===========================================================================
# independent edge certification
# ===========================================================================
DEPTH_MAX = 80
WIDTH_MIN = Fraction(1, 10 ** 25)

def edge_ball(kind, a, b):
    if kind == "top":
        return box_ball(a, b, 2, 2)
    if kind == "left":
        return box_ball(-2, -2, a, b)
    if kind == "right":
        return box_ball(1, 1, a, b)
    raise ValueError(kind)

def certify_edge_arb(kind, a, b, w0=Fraction(1, 20), tight_factor=0.5):
    cuts = [a]
    x = a
    while x < b:
        x = min(b, x + w0)
        cuts.append(x)
    stack = [(cuts[i], cuts[i + 1], 0) for i in range(len(cuts) - 1)]
    stack.reverse()
    certified = []          # box: (a, b, float lower bound of |u|, sign, depth)
    unresolved = []
    max_depth = 0
    n_eval = 0
    while stack:
        x0, x1, depth = stack.pop()
        if x1 <= x0:
            continue
        ball = edge_ball(kind, x0, x1)
        z = ball.zeta()
        n_eval += 1
        lo, hi = real_ball(z)
        pos = bool(lo > 0)
        neg = bool(hi < 0)
        if pos or neg:
            lb = arb_lo(lo) if pos else -arb_hi(hi)
            wdt = arb_hi(hi) - arb_lo(lo)
            tight = wdt <= lb * mpf_frac(tight_factor)
            if tight or depth >= DEPTH_MAX:
                certified.append({"a": str(x0), "b": str(x1), "depth": depth,
                                  "sign": 1 if pos else -1,
                                  "lower_abs": nstr(lb, 15), "tight": bool(tight)})
                max_depth = max(max_depth, depth)
            elif (x1 - x0) < WIDTH_MIN:
                certified.append({"a": str(x0), "b": str(x1), "depth": depth,
                                  "sign": 1 if pos else -1,
                                  "lower_abs": nstr(lb, 15), "tight": False})
                max_depth = max(max_depth, depth)
            else:
                m = (x0 + x1) / 2
                stack.append((m, x1, depth + 1))
                stack.append((x0, m, depth + 1))
        else:
            if depth >= DEPTH_MAX or (x1 - x0) < WIDTH_MIN:
                unresolved.append({"a": str(x0), "b": str(x1), "depth": depth})
            else:
                m = (x0 + x1) / 2
                stack.append((m, x1, depth + 1))
                stack.append((x0, m, depth + 1))
    if certified:
        best = min(certified, key=lambda r: mpf(r["lower_abs"]))
        min_lb = mpf(best["lower_abs"])
        argmin = (best["a"], best["b"])
        sign = best["sign"]
    else:
        min_lb, argmin, sign = mpf(0), None, 0
    return {"kind": kind, "param_range": [str(a), str(b)],
            "boxes": len(certified), "evaluations": n_eval,
            "max_depth": max_depth, "min_lower_bound": nstr(min_lb, 20),
            "argmin_box": argmin, "sign": sign,
            "unresolved": unresolved}

# ===========================================================================
# independent corner (-2,0)
# ===========================================================================
def sup_abs_zeta_square(cx, cy, half, cells):
    best = arb(0)
    h = Fraction(2) * half / cells
    nev = 0
    for i in range(cells):
        x0 = Fraction(cx) - half + i * h
        x1 = x0 + h
        for j in range(cells):
            y0 = Fraction(cy) - half + j * h
            y1 = y0 + h
            z = box_ball(x0, x1, y0, y1).zeta()
            u = z.abs_upper()
            nev += 1
            if u > best:
                best = u
    return best, nev

def corner_D_arb(r=Fraction(1, 5), rho=Fraction(1, 5), delta=Fraction(1, 15),
                 M_nodes=256, narc=128, cells=16):
    out = {"r": str(r), "rho": str(rho), "delta": str(delta),
           "M_nodes": M_nodes, "narc": narc, "cells": cells}
    t0 = time.time()
    B, nev = sup_abs_zeta_square(-2, 0, Fraction(1, 4), cells)
    out["sup_abs_zeta_square"] = nstr(arb_hi(B), 12)
    out["sup_evals"] = nev
    # trapezoid for F(0)
    Ssum = acb(0)
    r_a = frac_arb(r)
    for j in range(M_nodes):
        theta = arb.pi() * frac_arb(Fraction(2 * j, M_nodes))
        h = acb(theta.cos(), theta.sin()) * r_a
        z1 = (acb(-2) + h).zeta()
        z2 = (acb(-2) - h).zeta()
        F = (z1 + z2) / (2 * h * h)
        Ssum = Ssum + F
    Ssum = Ssum / M_nodes
    Bup = arb(0, B.abs_upper())
    e2rho = frac_arb(2 * rho).exp()
    MF = Bup * e2rho / frac_arb(r * r)
    q = (-frac_arb(rho) * M_nodes).exp()
    Etrap = 2 * MF * q / (1 - q)
    out["MF_strip_bound"] = nstr(arb_hi(MF), 10)
    out["trap_error_bound"] = nstr(arb_hi(Etrap), 10)
    F0 = Ssum + acb(arb(0, Etrap.abs_upper()))
    F0re = F0.real
    phi0 = -F0re
    out["phi0_interval"] = [nstr(arb_lo(phi0), 30), nstr(arb_hi(phi0), 30)]
    out["F0_center"] = nstr(mpf(float(F0re.mid())), 30)
    out["phi0_lower_positive"] = bool(arb_lo(phi0) > 0)
    # max |F(w)-F0| on circle
    t0 = time.time()
    maxd = arb(0)
    for j in range(narc):
        th_c = arb.pi() * frac_arb(Fraction(2 * j + 1, narc))
        th_r = arb.pi() * frac_arb(Fraction(1, narc))
        th = th_c + arb(0, th_r.abs_upper())
        h = acb(th.cos(), th.sin()) * r_a
        z1 = (acb(-2) + h).zeta()
        z2 = (acb(-2) - h).zeta()
        F = (z1 + z2) / (2 * h * h)
        d = (F - F0).abs_upper()
        if d > maxd:
            maxd = d
    out["max_abs_F_minus_F0_on_circle"] = nstr(arb_hi(maxd), 10)
    out["circle_time_s"] = round(time.time() - t0, 1)
    delta_ratio = frac_arb(delta) * frac_arb(delta) / (frac_arb(r) * frac_arb(r))
    bound = delta_ratio * arb(0, maxd.abs_upper())
    c = phi0 - bound
    out["cauchy_bound_at_delta"] = nstr(arb_hi(bound), 10)
    out["c_D_lower_bound"] = nstr(arb_lo(c), 12)
    out["certified"] = bool(arb_lo(c) > 0 and arb_lo(phi0) > 0)
    return out

# ===========================================================================
# independent corner (1,0)
# ===========================================================================
def corner_E_arb(r=Fraction(3, 20), delta=Fraction(1, 20), narc=256, M=24, K=12):
    out = {"r": str(r), "delta": str(delta), "narc": narc}
    H = sum((Fraction(1, n) for n in range(1, M + 1)), Fraction(0))
    psi25 = acb(M + 1).digamma().real          # Arb's own digamma
    gam = frac_arb(H) - psi25
    out["gamma_interval"] = [nstr(arb_lo(gam), 35), nstr(arb_hi(gam), 35)]
    r_a = frac_arb(r)
    maxE = arb(0)
    for j in range(narc):
        th_c = arb.pi() * frac_arb(Fraction(2 * j + 1, narc))
        th_r = arb.pi() * frac_arb(Fraction(1, narc))
        th = th_c + arb(0, th_r.abs_upper())
        h = acb(th.cos(), th.sin()) * r_a
        z1 = (acb(1) + h).zeta()
        z2 = (acb(1) - h).zeta()
        E = (z1 + z2) / 2 - gam
        d = E.abs_upper()
        if d > maxE:
            maxE = d
    out["max_abs_E_on_circle"] = nstr(arb_hi(maxE), 10)
    delta_ratio = frac_arb(delta) * frac_arb(delta) / (frac_arb(r) * frac_arb(r))
    bound = delta_ratio * arb(0, maxE.abs_upper())
    c = gam - bound
    out["cauchy_bound_at_delta"] = nstr(arb_hi(bound), 10)
    out["c_E_lower_bound"] = nstr(arb_lo(c), 12)
    out["certified"] = bool(arb_lo(c) > 0)
    return out

# ===========================================================================
def verify_primary_boxes(primary_json):
    """For every box certified by the primary run, sample exact rational points
    in it and check the primary interval contains Arb's value."""
    try:
        with open(primary_json, encoding="utf-8") as f:
            P = json.load(f)
    except Exception:
        return {"skipped": "primary json not found"}
    bad = 0
    tested = 0
    examples = []
    def check(kind, a, b):
        nonlocal bad, tested
        a = Fraction(a); b = Fraction(b)
        for q in (a, (a + b) / 2, b):
            if kind == "top":
                ball = acb(frac_arb(q), frac_arb(2))
            elif kind == "left":
                ball = acb(frac_arb(-2), frac_arb(q))
            else:
                ball = acb(frac_arb(1), frac_arb(q))
            z = ball.zeta()
            re_lo, re_hi = real_ball(z)
            lo = arb_lo(re_lo); hi = arb_hi(re_hi)
            # primary interval
            pj = None
            for part in ([P["edge_A"]["parts"][0], P["edge_A"]["parts"][1]] if kind == "top"
                         else [P["edge_B"] if kind == "left" else P["edge_C"]]):
                for row in part["certified"]:
                    if Fraction(row["a"]) <= q <= Fraction(row["b"]):
                        pj = row
                        break
                if pj:
                    break
            if pj is None:
                continue
            u_lo = mpf(pj["u_lo"]); u_hi = mpf(pj["u_hi"])
            tested += 1
            if not (u_lo <= hi and lo <= u_hi):
                bad += 1
                if len(examples) < 5:
                    examples.append([kind, str(a), str(b), str(q), nstr(lo, 15), nstr(hi, 15),
                                     pj["u_lo"], pj["u_hi"]])
    for part in [P["edge_A"]["parts"][0], P["edge_A"]["parts"][1]]:
        for row in part["certified"]:
            check("top", row["a"], row["b"])
    for row in P["edge_B"]["certified"]:
        check("left", row["a"], row["b"])
    for row in P["edge_C"]["certified"]:
        check("right", row["a"], row["b"])
    return {"tested_points": tested, "bad": bad, "examples": examples}

def main():
    t_start = time.time()
    res = {"library": "python-flint Arb acb.zeta", "ctx_prec": ctx.prec,
           "started": time.strftime("%Y-%m-%d %H:%M:%S")}
    t0 = time.time()
    A1 = certify_edge_arb("top", Fraction(-2), Fraction(1), w0=Fraction(1, 20))
    print("arb top boxes=%d evals=%d depth=%d min|u|=%s unresolved=%d [%.1fs]" % (
        A1["boxes"], A1["evaluations"], A1["max_depth"], A1["min_lower_bound"],
        len(A1["unresolved"]), time.time() - t0))
    t0 = time.time()
    B = certify_edge_arb("left", Fraction(1, 15), Fraction(2), w0=Fraction(1, 40))
    print("arb left boxes=%d evals=%d depth=%d min|u|=%s unresolved=%d [%.1fs]" % (
        B["boxes"], B["evaluations"], B["max_depth"], B["min_lower_bound"],
        len(B["unresolved"]), time.time() - t0))
    t0 = time.time()
    C = certify_edge_arb("right", Fraction(1, 20), Fraction(2), w0=Fraction(1, 40),
                         tight_factor=0.15)
    print("arb right boxes=%d evals=%d depth=%d min|u|=%s unresolved=%d [%.1fs]" % (
        C["boxes"], C["evaluations"], C["max_depth"], C["min_lower_bound"],
        len(C["unresolved"]), time.time() - t0))
    res["edges"] = {"A": A1, "B": B, "C": C}
    t0 = time.time()
    D = corner_D_arb()
    print("arb corner D phi0=%s c_D=%s certified=%s [%.1fs]" % (
        D["phi0_interval"], D["c_D_lower_bound"], D["certified"], time.time() - t0))
    res["corner_D"] = D
    t0 = time.time()
    E = corner_E_arb()
    print("arb corner E gamma=%s c_E=%s certified=%s [%.1fs]" % (
        E["gamma_interval"], E["c_E_lower_bound"], E["certified"], time.time() - t0))
    res["corner_E"] = E
    res["box_verification"] = verify_primary_boxes(A3 + r"\a3_certify.json")
    print("box verification:", res["box_verification"]["tested_points"], "points, bad",
          res["box_verification"]["bad"])
    res["all_certified"] = bool(not A1["unresolved"] and not B["unresolved"]
                                and not C["unresolved"] and D["certified"] and E["certified"])
    res["wall_seconds"] = round(time.time() - t_start, 1)
    with open(A3 + r"\a3_arb.json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("\nArb cross-check all certified:", res["all_certified"],
          " wall", res["wall_seconds"], "s")

if __name__ == "__main__":
    main()
