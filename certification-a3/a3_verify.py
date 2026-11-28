# -*- coding: utf-8 -*-
"""a3_verify.py -- final consistency / coverage audit of the JSON outputs,
and print all numbers used in the report with outward rounding.

Run:  python a3_verify.py
Writes a3_verify.json and a3_report_numbers.txt
"""
import json, sys
from fractions import Fraction
import mpmath

A3 = r"D:\公众号\论文发表\_review\a3"
mpmath.mp.dps = 80
out = {}

def mpf(x):
    return mpmath.mpf(x)

def round_down(x, digits):
    """decimal string (fixed point, 'digits' decimals) that is <= x"""
    x = mpf(x)
    q = mpf(10) ** (-digits)
    return mpmath.nstr(mpmath.floor(x / q) * q, digits + 20, strip_zeros=False)

def round_up(x, digits):
    x = mpf(x)
    q = mpf(10) ** (-digits)
    return mpmath.nstr(mpmath.ceil(x / q) * q, digits + 20, strip_zeros=False)

# ---------------- coverage audit ----------------
P = json.load(open(A3 + r"\a3_certify.json", encoding="utf-8"))
audit = {}

def check_cover(runs, a, b):
    """runs: list of certified lists; check union covers [a,b] contiguously"""
    rows = []
    for run in runs:
        rows.extend(run)
    rows.sort(key=lambda r: Fraction(r["a"]))
    cur = Fraction(a)
    ok = True
    for r in rows:
        x0 = Fraction(r["a"]); x1 = Fraction(r["b"])
        if x0 > cur:
            ok = False
            break
        cur = max(cur, x1)
    ok = ok and cur >= Fraction(b)
    return ok, len(rows), str(cur)

okA, nA, endA = check_cover([P["edge_A"]["parts"][0]["certified"],
                             P["edge_A"]["parts"][1]["certified"]], -2, 1)
okB, nB, endB = check_cover([P["edge_B"]["certified"]], Fraction(1, 15), 2)
okC, nC, endC = check_cover([P["edge_C"]["certified"]], Fraction(1, 20), 2)
audit["edge_A_cover"] = {"ok": okA, "boxes": nA, "end": endA}
audit["edge_B_cover"] = {"ok": okB, "boxes": nB, "end": endB}
audit["edge_C_cover"] = {"ok": okC, "boxes": nC, "end": endC}

# minimum |u| lower bounds recomputed from stored u_lo/u_hi
def min_lb(rows):
    best = None
    for r in rows:
        lo = mpf(r["u_lo"]); hi = mpf(r["u_hi"])
        assert not (lo <= 0 <= hi), r
        lb = min(abs(lo), abs(hi))
        if best is None or lb < best[0]:
            best = (lb, r["a"], r["b"])
    return best

lbA1 = min_lb(P["edge_A"]["parts"][0]["certified"])
lbA2 = min_lb(P["edge_A"]["parts"][1]["certified"])
lbB = min_lb(P["edge_B"]["certified"])
lbC = min_lb(P["edge_C"]["certified"])
audit["min_lb"] = {"A_part1": [str(lbA1[0]), lbA1[1], lbA1[2]],
                   "A_part2": [str(lbA2[0]), lbA2[1], lbA2[2]],
                   "B": [str(lbB[0]), lbB[1], lbB[2]],
                   "C": [str(lbC[0]), lbC[1], lbC[2]]}
# check all boxes have definite sign
allsign = all((mpf(r["u_lo"]) > 0) or (mpf(r["u_hi"]) < 0)
              for part in [P["edge_A"]["parts"][0], P["edge_A"]["parts"][1], P["edge_B"], P["edge_C"]]
              for r in part["certified"])
audit["all_boxes_sign_definite"] = bool(allsign)
out["audit"] = audit

# independent Arb check consistency
A = json.load(open(A3 + r"\a3_arb.json", encoding="utf-8"))
cons = {}
cons["arb_all_certified"] = A["all_certified"]
cons["arb_boxcheck"] = A["box_verification"]
cons["arb_edges"] = {k: {"boxes": A["edges"][k]["boxes"],
                         "min_lb": A["edges"][k]["min_lower_bound"],
                         "unresolved": len(A["edges"][k]["unresolved"])}
                     for k in ("A", "B", "C")}
# containment of primary phi0 interval inside Arb phi0 interval
pD = P["corner_D"]["phi0_interval"]; aD = A["corner_D"]["phi0_interval"]
cons["phi0_primary_inside_arb"] = (mpf(aD[0]) <= mpf(pD[0]) and mpf(pD[1]) <= mpf(aD[1]))
cons["cD_primary"] = P["corner_D"]["c_D_lower_bound"]
cons["cD_arb"] = A["corner_D"]["c_D_lower_bound"]
cons["cE_primary"] = P["corner_E"]["c_E_lower_bound"]
cons["cE_arb"] = A["corner_E"]["c_E_lower_bound"]
out["consistency"] = cons

# ---------------- report numbers, outward rounded ----------------
R = {}
R["A_min_lb"] = round_down(lbA1[0], 6)
R["A_min_box"] = [lbA1[1], lbA1[2]]
R["A2_min_lb"] = round_down(lbA2[0], 6)
R["B_min_lb"] = round_down(lbB[0], 7)
R["B_min_box"] = [lbB[1], lbB[2]]
R["C_min_lb"] = round_down(lbC[0], 6)
R["C_min_box"] = [lbC[1], lbC[2]]
D = P["corner_D"]
R["phi0_lo"] = round_down(D["phi0_interval"][0], 24)
R["phi0_hi"] = round_up(D["phi0_interval"][1], 24)
R["phi0_width"] = mpmath.nstr(mpf(D["phi0_interval"][1]) - mpf(D["phi0_interval"][0]), 6)
R["cD"] = round_down(D["c_D_lower_bound"], 8)
R["D_delta"] = D["delta"]
R["D_r"] = D["r"]
R["D_rho"] = D["rho"]
R["D_MF"] = D["MF_strip_bound"]
R["D_traperr"] = D["trap_error_bound"]
R["D_circle_max"] = D["max_abs_F_minus_F0_on_circle"]
R["E_gamma_lo"] = round_down(P["corner_E"]["gamma_interval"][0], 34)
R["E_gamma_hi"] = round_up(P["corner_E"]["gamma_interval"][1], 34)
R["cE"] = round_down(P["corner_E"]["c_E_lower_bound"], 8)
R["E_delta"] = P["corner_E"]["delta"]
R["E_r"] = P["corner_E"]["r"]
R["E_circle_max"] = P["corner_E"]["max_abs_E_on_circle"]
R["A_boxes"] = P["edge_A"]["boxes"]
R["A_parts"] = [(pt["param_range"], pt["boxes"], pt["max_depth"], pt["min_lower_bound"]) for pt in P["edge_A"]["parts"]]
R["B_boxes"] = P["edge_B"]["boxes"]; R["B_depth"] = P["edge_B"]["max_depth"]
R["C_boxes"] = P["edge_C"]["boxes"]; R["C_depth"] = P["edge_C"]["max_depth"]
R["A_depth"] = P["edge_A"]["max_depth"]
R["wall_primary"] = P["wall_seconds"]
R["arb_wall"] = A["wall_seconds"]
out["report_numbers"] = R
with open(A3 + r"\a3_verify.json", "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
with open(A3 + r"\a3_report_numbers.txt", "w", encoding="utf-8") as f:
    json.dump(R, f, ensure_ascii=False, indent=1)
for k, v in out["audit"].items():
    print(k, "=", v)
print("all_boxes_sign_definite =", audit["all_boxes_sign_definite"])
print("phi0 primary inside arb:", cons["phi0_primary_inside_arb"])
print()
for k, v in R.items():
    print(k, "=", v)
