# -*- coding: utf-8 -*-
"""a3_checks.py -- self checks for the interval zeta evaluator.

Run:
  python a3_checks.py
Writes a3_checks.json (all numeric evidence quoted in the report).
"""
import sys, json, time, random
from fractions import Fraction
import mpmath
from mpmath import iv

A3 = r"D:\公众号\论文发表\_review\a3"
sys.path.insert(0, A3)
import a3_iv
from a3_iv import (set_prec, get_prec, box_from_corners, zeta_box, em_zeta_box,
                   func_zeta_box, loggamma_box, psi_iv, euler_gamma_iv, frac_iv,
                   iv_between, em_zeta_box)

mpmath.mp.dps = 80
random.seed(20261128)
RES = {}
t_start = time.time()

def mpf(x):
    return mpmath.mpf(x)

def mid(I):
    return (mpf(I.a) + mpf(I.b)) / 2

def width(I):
    return mpf(I.b) - mpf(I.a)

def contains(I, v):
    return mpf(I.a) <= v <= mpf(I.b)

def inter_nonempty(I, J):
    return max(mpf(I.a), mpf(J.a)) <= min(mpf(I.b), mpf(J.b))

def nstr(x, n=25):
    return mpmath.nstr(x, n)

# ---------------------------------------------------------------------------
# (0) interval-engine validation of mpmath.iv against python-flint (Arb)
# ---------------------------------------------------------------------------
def check_engine():
    """Validate mpmath.iv real interval arithmetic/functions against python-flint (Arb)."""
    from flint import arb, ctx
    ctx.prec = 300
    out = {"tests": 0, "fail": 0, "max_width_ratio": None, "examples": []}
    fns_iv = {"exp": iv.exp, "log": iv.log, "sin": iv.sin, "cos": iv.cos,
              "sqrt": iv.sqrt}
    fns_fl = {"exp": lambda a: a.exp(), "log": lambda a: a.log(),
              "sin": lambda a: a.sin(), "cos": lambda a: a.cos(),
              "sqrt": lambda a: a.sqrt()}
    rng = random.Random(7)

    def rat():
        return Fraction(rng.randint(-500, 500), rng.choice([1, 2, 3, 5, 7, 10, 100]))

    def flint_ball(a, b):
        A = arb(a.numerator) / arb(a.denominator)
        B = arb(b.numerator) / arb(b.denominator)
        mid = (A + B) / 2
        half = (B - A) / 2
        return mid + arb(0, half.abs_upper())

    def ball_ends(W):
        # float conversion is only used for a sanity overlap test; the ball
        # radius is inflated by a factor 2 to absorb float rounding
        m = float(W.mid()); r = abs(float(W.rad())) * 2 + 1e-300
        return m - r, m + r

    max_ratio = mpf(0)
    # elementary functions
    for name in ["exp", "log", "sin", "cos", "sqrt"]:
        for _ in range(120):
            a = rat(); b = a + Fraction(rng.randint(1, 300), rng.choice([10, 100, 1000]))
            if name in ("log", "sqrt") and a <= 0:
                a = Fraction(rng.randint(1, 500), rng.choice([1, 2, 7, 10]))
                b = a + Fraction(rng.randint(1, 300), 100)
            I = iv_between(a, b)
            V = fns_iv[name](I)
            J = fns_fl[name](flint_ball(a, b))
            jlo, jhi = ball_ends(J)
            lo_iv, hi_iv = mpf(V.a), mpf(V.b)
            ok = (max(lo_iv, jlo) <= min(hi_iv, jhi))
            # point samples against mpmath high precision
            for q in [a, b, (a + b) / 2, a + (b - a) / 4, a + 3 * (b - a) / 4]:
                val = getattr(mpmath, name)(mpf(q.numerator) / mpf(q.denominator))
                if not (lo_iv - mpf(1) / 10 ** 60 <= val <= hi_iv + mpf(1) / 10 ** 60):
                    ok = False
            w_iv = hi_iv - lo_iv
            w_fl = jhi - jlo
            if w_fl > 0:
                max_ratio = max(max_ratio, w_iv / w_fl)
            out["tests"] += 1
            if not ok:
                out["fail"] += 1
                if len(out["examples"]) < 5:
                    out["examples"].append([name, str(a), str(b)])
    # arithmetic
    for opname, fiv, ffl in [
        ("add", lambda A, B: A + B, lambda A, B: A + B),
        ("sub", lambda A, B: A - B, lambda A, B: A - B),
        ("mul", lambda A, B: A * B, lambda A, B: A * B),
        ("div", lambda A, B: A / B, lambda A, B: A / B)]:
        for _ in range(120):
            a = rat(); b = a + Fraction(rng.randint(1, 300), 100)
            c = rat(); d = c + Fraction(rng.randint(1, 300), 100)
            if opname == "div" and c <= 0 <= d:
                c = Fraction(rng.randint(1, 300), 100); d = c + Fraction(rng.randint(1, 300), 100)
            A = iv_between(a, b); B = iv_between(c, d)
            V = fiv(A, B)
            J = ffl(flint_ball(a, b), flint_ball(c, d))
            jlo, jhi = ball_ends(J)
            lo_iv, hi_iv = mpf(V.a), mpf(V.b)
            ok = (max(lo_iv, jlo) <= min(hi_iv, jhi))
            for q1, q2 in [(a, c), (a, d), (b, c), (b, d)]:
                val = getattr(Fraction(q1.numerator * q2.denominator + q2.numerator * q1.denominator,
                                       q1.denominator * q2.denominator), "numerator", None)
                if opname == "add":
                    val = mpf(q1.numerator) / q1.denominator + mpf(q2.numerator) / q2.denominator
                elif opname == "sub":
                    val = mpf(q1.numerator) / q1.denominator - mpf(q2.numerator) / q2.denominator
                elif opname == "mul":
                    val = (mpf(q1.numerator) / q1.denominator) * (mpf(q2.numerator) / q2.denominator)
                else:
                    val = (mpf(q1.numerator) / q1.denominator) / (mpf(q2.numerator) / q2.denominator)
                if not (lo_iv - mpf(1) / 10 ** 60 <= val <= hi_iv + mpf(1) / 10 ** 60):
                    ok = False
            w_iv = hi_iv - lo_iv; w_fl = jhi - jlo
            if w_fl > 0:
                max_ratio = max(max_ratio, w_iv / w_fl)
            out["tests"] += 1
            if not ok:
                out["fail"] += 1
                if len(out["examples"]) < 5:
                    out["examples"].append([opname, str(a), str(b), str(c), str(d)])
    out["max_width_ratio"] = nstr(max_ratio, 6)
    return out


# ---------------------------------------------------------------------------
# (i) point values against 40-digit mpmath direct evaluation
# ---------------------------------------------------------------------------
POINTS = [
    ("-2", "2"), ("-2", "1"), ("-2", "0.3"), ("-2", "0.05"),
    ("-1", "2"), ("-1", "0.5"),
    ("-0.5", "1.7"), ("0", "2"), ("0", "0.25"), ("0.25", "1.2"),
    ("0.5", "2"), ("0.5", "0.8195453294258"), ("0.5", "0.05"),
    ("0.75", "0.4"), ("0.9", "1.9"),
    ("1", "2"), ("1", "0.1"), ("1", "1.3"), ("1", "0.0001"),
    ("-2", "1.5"),
]

def check_points():
    mpmath.mp.dps = 80
    rows = []
    worst = mpf(0)
    allin = True
    for ss, tt in POINTS:
        S = box_from_corners(Fraction(ss), Fraction(ss), Fraction(tt), Fraction(tt))
        route = "EM" if Fraction(ss) >= Fraction(1, 2) else "FE"
        t0 = time.time()
        Z = zeta_box(S)
        dt = time.time() - t0
        s = mpmath.mpc(mpf(Fraction(ss).numerator) / Fraction(ss).denominator,
                       mpf(Fraction(tt).numerator) / Fraction(tt).denominator)
        ref = mpmath.zeta(s)
        errre = abs(mid(Z[0]) - ref.real)
        errim = abs(mid(Z[1]) - ref.imag)
        err = max(errre, errim)
        ok = contains(Z[0], ref.real) and contains(Z[1], ref.imag)
        allin = allin and ok
        worst = max(worst, err)
        rows.append({"s": ss + ("+" if not tt.startswith("-") else "") + tt + "i",
                     "route": route, "u_mid": nstr(mid(Z[0]), 30),
                     "u_interval": [nstr(mpf(Z[0].a), 30), nstr(mpf(Z[0].b), 30)],
                     "v_interval": [nstr(mpf(Z[1].a), 30), nstr(mpf(Z[1].b), 30)],
                     "ref": [nstr(ref.real, 30), nstr(ref.imag, 30)],
                     "max_abs_err": nstr(err, 8), "contains_ref": bool(ok),
                     "width_re": nstr(width(Z[0]), 6),
                     "time_ms": round(dt * 1000, 2)})
    return {"rows": rows, "n": len(rows), "all_contain": bool(allin),
            "max_err": nstr(worst, 8), "pass_err_lt_1e-20": bool(worst < mpf("1e-20"))}

# ---------------------------------------------------------------------------
# (ii) sigma = 1/2 : EM and functional-equation routes must agree
# ---------------------------------------------------------------------------
def check_dual_route():
    """At sigma = 1/2 both EM and the functional equation must be available;
    we check (a) pointwise agreement (degenerate boxes) and (b) overlap on
    interval boxes."""
    mpmath.mp.dps = 80
    point_rows = []
    maxdiff = mpf(0)
    ok_all = True
    ts = ["0.01", "0.05", "0.1", "0.2", "0.3", "0.5", "0.7", "0.8195453294258",
          "1", "1.2", "1.5", "1.7", "1.9", "2"]
    for tt in ts:
        S = box_from_corners(Fraction(1, 2), Fraction(1, 2), Fraction(tt), Fraction(tt))
        Z1 = em_zeta_box(S)
        Z2 = func_zeta_box(S)
        ref = mpmath.zeta(mpmath.mpc(mpf(1) / 2, mpf(Fraction(tt).numerator) / Fraction(tt).denominator))
        for c in (Z1[0], Z2[0], Z1[1], Z2[1]):
            pass
        ok = (contains(Z1[0], ref.real) and contains(Z2[0], ref.real)
              and contains(Z1[1], ref.imag) and contains(Z2[1], ref.imag))
        d = max(abs(mid(Z1[0]) - mid(Z2[0])), abs(mid(Z1[1]) - mid(Z2[1])))
        maxdiff = max(maxdiff, d)
        ok_all = ok_all and ok
        point_rows.append({"t": tt, "mid_diff": nstr(d, 8),
                           "both_contain_ref": bool(ok),
                           "Re_EM": [nstr(mpf(Z1[0].a), 22), nstr(mpf(Z1[0].b), 22)],
                           "Re_FE": [nstr(mpf(Z2[0].a), 22), nstr(mpf(Z2[0].b), 22)]})
    box_rows = []
    bok = True
    for j in range(10):
        a = Fraction(j, 5); b = Fraction(j + 1, 5)
        S = box_from_corners(Fraction(1, 2), Fraction(1, 2), a, b)
        Z1 = em_zeta_box(S); Z2 = func_zeta_box(S)
        ov = (inter_nonempty(Z1[0], Z2[0]) and inter_nonempty(Z1[1], Z2[1]))
        bok = bok and ov
        box_rows.append({"t_box": [str(a), str(b)], "overlap": bool(ov),
                         "width_re_EM": nstr(width(Z1[0]), 6),
                         "width_re_FE": nstr(width(Z2[0]), 6)})
    return {"point_rows": point_rows, "box_rows": box_rows,
            "max_point_mid_diff": nstr(maxdiff, 8),
            "all_points_both_contain_ref": bool(ok_all),
            "all_boxes_overlap": bool(bok),
            "pass": bool(ok_all and bok and maxdiff < mpf("1e-20"))}

# ---------------------------------------------------------------------------
# (iii) explicit remainder bounds cover actual truncation errors
# ---------------------------------------------------------------------------
def em_trunc_mp(s, N, K):
    s = mpmath.mpc(s)
    acc = mpmath.mpc(0)
    for n in range(1, N):
        acc += mpmath.power(n, -s)
    acc += mpmath.power(N, 1 - s) / (s - 1)
    acc += mpmath.power(N, -s) / 2
    rise = [mpmath.mpc(1)]
    for j in range(2 * K):
        rise.append(rise[-1] * (s + j))
    for k in range(1, K + 1):
        c = Fraction(abs(a3_iv.BERN[2 * k])) if False else a3_iv.BERN[2 * k]
        cf = mpf(c.numerator) / mpf(c.denominator)
        acc += cf / mpmath.factorial(2 * k) * rise[2 * k - 1] * mpmath.power(N, -s - 2 * k + 1)
    return acc

def stirling_trunc_mp(z, K):
    z = mpmath.mpc(z)
    out = (z - mpf(1) / 2) * mpmath.log(z) - z + mpmath.log(2 * mpmath.pi) / 2
    for k in range(1, K + 1):
        c = a3_iv.BERN[2 * k]
        cf = mpf(c.numerator) / mpf(c.denominator)
        out += cf / (2 * k * (2 * k - 1)) * mpmath.power(z, -(2 * k - 1))
    return out

def check_remainders():
    mpmath.mp.dps = 80
    em_rows = []
    worst_ratio = mpf(0)
    for ss, tt in [("1", "2"), ("1", "0.05"), ("0.5", "2"), ("0.5", "0.1"),
                   ("0.7", "1.3"), ("0.9", "0.02"), ("2", "0.5")]:
        s = mpmath.mpc(mpf(Fraction(ss).numerator) / Fraction(ss).denominator,
                       mpf(Fraction(tt).numerator) / Fraction(tt).denominator)
        exact = mpmath.zeta(s)
        for (N, K) in [(60, 12), (30, 6)]:
            tr = em_trunc_mp(s, N, K)
            actual = abs(exact - tr)
            S = box_from_corners(Fraction(ss), Fraction(ss), Fraction(tt), Fraction(tt))
            _, rem = em_zeta_box(S, N=N, K=K, return_rem=True)
            bound = mpf(rem.b)
            ratio = actual / bound if bound > 0 else mpf(0)
            worst_ratio = max(worst_ratio, ratio)
            em_rows.append({"s": ss + "+" + tt + "i", "N": N, "K": K,
                            "actual_err": nstr(actual, 8),
                            "bound": nstr(bound, 8),
                            "covered": bool(actual <= bound),
                            "ratio": nstr(ratio, 6)})
    # Stirling
    st_rows = []
    worst_st = mpf(0)
    for zr, zi in [("16", "2"), ("20", "-1.5"), ("25", "0"), ("8.5", "0.3"),
                   ("30", "2"), ("12", "0.4")]:
        z = mpmath.mpc(mpf(Fraction(zr).numerator) / Fraction(zr).denominator,
                       mpf(Fraction(zi).numerator) / Fraction(zi).denominator)
        exact = mpmath.loggamma(z)
        for (K,) in [(12,), (6,)]:
            tr = stirling_trunc_mp(z, K)
            actual = abs(exact - tr)
            S = box_from_corners(Fraction(zr), Fraction(zr), Fraction(zi), Fraction(zi))
            _, rem = loggamma_box(S, K=K, return_rem=True)
            bound = mpf(rem.b)
            ratio = actual / bound if bound > 0 else mpf(0)
            worst_st = max(worst_st, ratio)
            st_rows.append({"z": zr + ("+" if not zi.startswith("-") else "") + zi + "i", "K": K, "actual_err": nstr(actual, 8),
                            "bound": nstr(bound, 8),
                            "covered": bool(actual <= bound),
                            "ratio": nstr(ratio, 6)})
    # digamma asymptotic (used only for the Euler-Mascheroni constant)
    psi_rows = []
    worst_psi = mpf(0)
    for zint in [8, 16, 25, 40]:
        exact = mpmath.digamma(zint)
        for K in [12, 6]:
            tr = mpmath.log(zint) - mpf(1) / (2 * zint)
            for k in range(1, K + 1):
                c = a3_iv.BERN[2 * k]
                cf = mpf(c.numerator) / mpf(c.denominator)
                tr -= cf / (2 * k) * mpf(zint) ** (-2 * k)
            actual = abs(exact - tr)
            _, rem = psi_iv(zint, K=K, return_rem=True)
            bound = mpf(rem.b)
            ratio = actual / bound if bound > 0 else mpf(0)
            worst_psi = max(worst_psi, ratio)
            psi_rows.append({"z": zint, "K": K, "actual_err": nstr(actual, 8),
                             "bound": nstr(bound, 8),
                             "covered": bool(actual <= bound),
                             "ratio": nstr(ratio, 6)})
    return {"em": em_rows, "em_all_covered": all(r["covered"] for r in em_rows),
            "em_worst_ratio": nstr(worst_ratio, 6),
            "stirling": st_rows, "stirling_all_covered": all(r["covered"] for r in st_rows),
            "stirling_worst_ratio": nstr(worst_st, 6),
            "psi": psi_rows, "psi_all_covered": all(r["covered"] for r in psi_rows),
            "psi_worst_ratio": nstr(worst_psi, 6)}

# ---------------------------------------------------------------------------
# (iv) precision compatibility: iv.prec = 120, 200, 250
# ---------------------------------------------------------------------------
KEY_BOXES = [
    ("top_func", "-2", "-1.9", "2", "2"),
    ("top_func2", "-0.5", "0", "2", "2"),
    ("top_em", "0.5", "0.6", "2", "2"),
    ("top_em2", "0.9", "1", "2", "2"),
    ("left_small", "-2", "-2", "0.07", "0.08"),
    ("left_mid", "-2", "-2", "1.0", "1.1"),
    ("right_small", "1", "1", "0.05", "0.06"),
    ("right_mid", "1", "1", "1.5", "1.6"),
    ("left_tiny", "-2", "-2", "0.001", "0.002"),
    ("right_tiny", "1", "1", "0.001", "0.002"),
    ("interior_func", "0.2", "0.3", "0.5", "0.6"),
    ("interior_em", "0.7", "0.8", "0.5", "0.6"),
    ("top_neg2", "-2.0", "-1.99", "2", "2"),
    # tiny boxes / points: these expose the pure rounding width, so the
    # dependence on iv.prec is visible
    ("pt_em", "1", "1", "2", "2"),
    ("pt_em2", "0.5", "0.5", "1", "1"),
    ("pt_fe", "-2", "-2", "2", "2"),
    ("pt_fe2", "0", "0", "0.5", "0.5"),
    ("tiny_em_top", "0.7", "0.700000001", "2", "2"),
    ("tiny_fe_left", "-2", "-2", "1.0", "1.000000001"),
    ("tiny_em_right", "1", "1", "0.5", "0.500000001"),
]

def check_precision():
    data = {}
    for bits in (120, 200, 250):
        set_prec(bits)
        rows = {}
        for name, s0, s1, t0, t1 in KEY_BOXES:
            S = box_from_corners(Fraction(s0), Fraction(s1), Fraction(t0), Fraction(t1))
            Z = zeta_box(S)
            rows[name] = {"re": [nstr(mpf(Z[0].a), 40), nstr(mpf(Z[0].b), 40)],
                          "im": [nstr(mpf(Z[1].a), 40), nstr(mpf(Z[1].b), 40)],
                          "width_re": nstr(width(Z[0]), 6),
                          "width_im": nstr(width(Z[1]), 6)}
        data[str(bits)] = rows
    # compatibility: consecutive precisions must overlap, and (empirically) the
    # higher precision is contained in the lower one
    comp = {}
    for name in [k[0] for k in KEY_BOXES]:
        row = {}
        for lo, hi in (("120", "200"), ("200", "250")):
            A = data[lo][name]; B = data[hi][name]
            def overlap(k1, k2):
                a0 = mpf(A[k1][0]); a1 = mpf(A[k1][1]); b0 = mpf(B[k2][0]); b1 = mpf(B[k2][1])
                return max(a0, b0) <= min(a1, b1), (max(a0, b0) - min(a1, b1))
            okre, _ = overlap("re", "re"); okim, _ = overlap("im", "im")
            # containment high in low (up to tiny tolerance)
            c_re = mpf(B["re"][0]) >= mpf(A["re"][0]) - mpf("1e-45") and mpf(B["re"][1]) <= mpf(A["re"][1]) + mpf("1e-45")
            c_im = mpf(B["im"][0]) >= mpf(A["im"][0]) - mpf("1e-45") and mpf(B["im"][1]) <= mpf(A["im"][1]) + mpf("1e-45")
            row[lo + "_vs_" + hi] = {"overlap_re": bool(okre), "overlap_im": bool(okim),
                                     "contained_re": bool(c_re), "contained_im": bool(c_im)}
        comp[name] = row
    set_prec(200)
    all_ok = all(vv["overlap_re"] and vv["overlap_im"] for row in comp.values() for vv in row.values())
    return {"data": data, "compat": comp, "all_overlap": bool(all_ok)}

# ---------------------------------------------------------------------------
# (v) end-to-end cross check against Arb (python-flint) acb.zeta
# ---------------------------------------------------------------------------
def check_arb():
    """Independent cross check against Arb (python-flint) acb.zeta at points."""
    from flint import acb, arb, ctx
    ctx.prec = 300
    rows = []
    bad = 0
    rng = random.Random(123)
    for _ in range(40):
        sig = Fraction(rng.randint(-2000, 1000), 1000)   # [-2,1]
        tau = Fraction(rng.randint(1, 2000), 1000)       # (0,2]
        S = box_from_corners(sig, sig, tau, tau)
        Z = zeta_box(S)
        s = acb(arb(sig.numerator) / arb(sig.denominator),
                arb(tau.numerator) / arb(tau.denominator))
        ref = s.zeta()
        re_ref = ref.real; im_ref = ref.imag
        re_mid = float(re_ref.mid()); re_rad = abs(float(re_ref.rad())) * 2 + 1e-300
        im_mid = float(im_ref.mid()); im_rad = abs(float(im_ref.rad())) * 2 + 1e-300
        re_lo, re_hi = re_mid - re_rad, re_mid + re_rad
        im_lo, im_hi = im_mid - im_rad, im_mid + im_rad
        ok = (float(mpf(Z[0].a)) <= re_hi and re_lo <= float(mpf(Z[0].b)) and
              float(mpf(Z[1].a)) <= im_hi and im_lo <= float(mpf(Z[1].b)))
        if not ok:
            bad += 1
        rows.append({"sigma": str(sig), "tau": str(tau),
                     "ok_overlap": bool(ok),
                     "iv_re": [nstr(mpf(Z[0].a), 20), nstr(mpf(Z[0].b), 20)],
                     "arb_re_mid": nstr(re_mid, 20),
                     "arb_re_rad": nstr(re_rad, 3)})
    return {"rows": rows, "n": len(rows), "bad": bad}

# ---------------------------------------------------------------------------
def main():
    set_prec(200)
    out = {}
    t0 = time.time(); out["engine"] = check_engine(); print("[engine] done %.1fs" % (time.time() - t0))
    t0 = time.time(); out["points"] = check_points(); print("[points] done %.1fs" % (time.time() - t0))
    t0 = time.time(); out["dual_route"] = check_dual_route(); print("[dual] done %.1fs" % (time.time() - t0))
    t0 = time.time(); out["remainders"] = check_remainders(); print("[rem] done %.1fs" % (time.time() - t0))
    t0 = time.time(); out["precision"] = check_precision(); print("[prec] done %.1fs" % (time.time() - t0))
    t0 = time.time(); out["arb"] = check_arb(); print("[arb] done %.1fs" % (time.time() - t0))
    out["gamma"] = {"interval": [nstr(mpf(euler_gamma_iv().a), 35), nstr(mpf(euler_gamma_iv().b), 35)],
                    "known": "0.5772156649015328606065120900824024310421593359399235988"}
    out["wall_seconds"] = round(time.time() - t_start, 1)
    with open(A3 + r"\a3_checks.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    # short console summary
    print("\n=== SUMMARY ===")
    print("engine:", out["engine"]["tests"], "tests,", out["engine"]["fail"], "fail, max width ratio vs Arb",
          out["engine"]["max_width_ratio"])
    print("points:", out["points"]["n"], "points, all contain ref:", out["points"]["all_contain"],
          "max err", out["points"]["max_err"], "pass(<1e-20):", out["points"]["pass_err_lt_1e-20"])
    print("dual route: points both contain ref", out["dual_route"]["all_points_both_contain_ref"],
          "boxes overlap", out["dual_route"]["all_boxes_overlap"],
          "max point mid diff", out["dual_route"]["max_point_mid_diff"],
          "pass:", out["dual_route"]["pass"])
    print("remainders: EM covered", out["remainders"]["em_all_covered"], "worst ratio",
          out["remainders"]["em_worst_ratio"], "| Stirling covered",
          out["remainders"]["stirling_all_covered"], "worst ratio",
          out["remainders"]["stirling_worst_ratio"], "| psi covered",
          out["remainders"]["psi_all_covered"], "worst ratio",
          out["remainders"]["psi_worst_ratio"])
    print("precision: all overlap", out["precision"]["all_overlap"])
    print("arb random point cross-check:", out["arb"]["n"], "points, bad:", out["arb"]["bad"])
    print("gamma interval:", out["gamma"]["interval"])
    print("wall seconds:", out["wall_seconds"])

if __name__ == "__main__":
    main()
