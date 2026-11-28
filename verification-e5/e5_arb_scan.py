# -*- coding: utf-8 -*-
"""
(E5a) 的**第二套独立计数**：用 Arb 重做 [0,20] 上的 4000 盒扫描 + 二分 + 隔离。

为什么需要这一支：`e5_certify.py` 里"恰 4 个零点"这个结论由**扫描逻辑**给出
（`_enclose` 把"中点值 ± 导数包络×半宽"与"直接区间求值"取交）。点值公式已由
Arb 独立复核（e5_arb_check.py），但扫描逻辑此前只有一份实现。本程序用 Arb 独立
重写同一策略，独立数一遍，用来排除"扫描代码写错、漏掉某个根而自检不报错"这类
错误——这类错误真实发生过一次（第一版把 |Re zeta'| 当成 Lipschitz 常数，
四个根全被漏掉）。

策略（与 mpmath 版相同，但独立实现）：
  盒 I=[a,b]，半宽 h，中点 c。
    f(c) 的 Arb 球：(mid, rad)；
    余项界：B（(C.2) 在 c 处）；
    Lipschitz：L = max(|Im zeta'(I)| 的球的上界 + 其导数余项界)；
  若 |mid| > rad + B + L*h  -> 该盒内 f != 0，排除；
  否则二分，直到宽度 < 1e-9 -> 记为候选（隔离区间）。

用法：python e5_arb_scan.py
依赖：python-flint（Arb）
"""
from flint import arb, ctx
import importlib.util

# 复用 e5_arb_check.py 里的求值器（同一文件、同一公式，不同库）
spec = importlib.util.spec_from_file_location("arbchk", "e5_arb_check.py")
arbchk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(arbchk)

ctx.prec = 200

H0 = 0.005
TMAX = 20.0
MINW = 1e-9
N, K = 40, 8


def enclose(a, b):
    """返回 (可判定, 符号)：f(I) 是否被严格排除在 0 之外，以及其符号。"""
    c = (a + b) / 2.0
    h = (b - a) / 2.0
    # 中点值
    zc, _, Bc, _ = arbchk.zeta0(arb(repr(c)), N, K)
    mid = zc.real.mid()
    rad = zc.real.rad() + Bc
    # 整盒上的导数包络
    ti = arb(repr(a)).union(arb(repr(b)))
    _, dzi, _, Bdi = arbchk.zeta0(ti, N, K)
    if dzi.imag.is_finite() and Bdi.is_finite():
        L = dzi.imag.abs_upper() + Bdi
        lo = mid - rad - L * h
        hi = mid + rad + L * h
        if lo > 0:
            return True, 1
        if hi < 0:
            return True, -1
        return False, 0
    # 回退：直接对整盒求值的包含（仍是合法包含，只是更宽）
    zb, _, Bb, _ = arbchk.zeta0(ti, N, K)
    lo = zb.real.mid() - zb.real.rad() - Bb
    hi = zb.real.mid() + zb.real.rad() + Bb
    if lo > 0:
        return True, 1
    if hi < 0:
        return True, -1
    return False, 0


def scan(verbose=True):
    n0 = int(round(TMAX / H0))
    stack = [(i * H0, (i + 1) * H0, 0) for i in range(n0)]
    kept, evals, deepest = [], 0, 0
    while stack:
        a, b, lvl = stack.pop()
        evals += 1
        deepest = max(deepest, lvl)
        decided, sgn = enclose(a, b)
        if decided:
            continue
        if b - a < MINW:
            kept.append((a, b))
            continue
        m = (a + b) / 2.0
        stack.append((a, m, lvl + 1))
        stack.append((m, b, lvl + 1))
    kept.sort()
    if verbose:
        print("扫描完成：%d 次区间求值，最深细分 %d 层，候选 %d 个"
              % (evals, deepest, len(kept)))
    return kept


if __name__ == '__main__':
    print("Arb 独立计数（pristine 实现，不调用 mpmath 版扫描），ctx.prec = %d 位" % ctx.prec)
    cand = scan()
    print()
    print("%-3s %-40s %-10s %-10s %s" % ("#", "隔离区间", "左端符号", "右端符号", "sgn Im zeta'"))
    ok = True
    for i, (a, b) in enumerate(cand, 1):
        za, _, Ba, _ = arbchk.zeta0(arb(repr(a)), N, K)
        zb, _, Bb, _ = arbchk.zeta0(arb(repr(b)), N, K)
        sa = arbchk.sign_definite(za.real, Ba)
        sb = arbchk.sign_definite(zb.real, Bb)
        ti = arb(repr(a)).union(arb(repr(b)))
        _, dzi, _, Bdi = arbchk.zeta0(ti, N, K)
        sd = arbchk.sign_definite(dzi.imag, Bdi)
        good = (sa * sb == -1) and (sd != 0)
        ok = ok and good
        print("%-3d [%.12f, %.12f]  %-10d %-10d %+d   %s"
              % (i, a, b, sa, sb, sd, "OK" if good else "FAIL"))
    print()
    print("(E5a): [0,20] 上 Re zeta(it) 的零点恰 %d 个  —— %s"
          % (len(cand), "通过" if len(cand) == 4 else "未通过"))
    print("(E5b): 每处 zeta' != 0 且定号                —— %s"
          % ("通过" if ok else "未通过"))
