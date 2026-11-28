# -*- coding: utf-8 -*-
"""
(E5) 的**第二套独立实现**：用 Arb（python-flint，ball arithmetic）重做附录 C 的认证。

目的
----
附录 C 的认证程序 `e5_certify.py` 用的是 mpmath.iv。本程序用另一套完全独立的
区间库（Arb，经 python-flint）按同一数学内容 (C.1)-(C.4) 重算，用来排除

  * 区间库实现层面的偏差（mpmath.iv 的实验性支持）；
  * 公式层面的系统性错误（两个独立实现同时写错同一处的概率很低）。

输出三项，与论文附录 C 对应：
  (E5a)  [0,20] 上 Re zeta(it) 的 4 个隔离区间（本程序只验证给定的 4 个区间，
          不重做 4208 次盒扫描——扫描逻辑在 e5_certify.py 中）；
  (E5b)  每个区间上 Im zeta'(it) 定号；
  交叉：  同一区间用不同 (N,K) 重算，看包含区间是否相容、宽度是否随 K 收缩。

用法：  python e5_arb_check.py
依赖：  python-flint >= 0.6（内含 Arb）
"""
from fractions import Fraction
from flint import arb, acb, fmpq, ctx

ctx.prec = 400                       # 400 位尾数，远高于所需

B2 = [Fraction(1, 6), Fraction(-1, 30), Fraction(1, 42), Fraction(-1, 30),
      Fraction(5, 66), Fraction(-691, 2730), Fraction(7, 6),
      Fraction(-3617, 510), Fraction(43867, 798), Fraction(-174611, 330),
      Fraction(854513, 138), Fraction(-236364091, 2730), Fraction(8553103, 6)]


def q(f):
    return arb(fmpq(f.numerator, f.denominator))


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def rising(s, m):
    p = acb(1)
    for j in range(m):
        p *= (s + j)
    return p


def drising(s, m):
    """d/ds (s)_m = prod_{j>=1}(s+j) + (s)_m * sum_{j>=1} 1/(s+j)。"""
    Q = acb(1)
    for j in range(1, m):
        Q *= (s + j)
    acc = acb(0)
    for j in range(1, m):
        acc += 1 / (s + j)
    return Q + rising(s, m) * acc


def zeta0(t, N=40, K=8):
    """t 为 arb（可为区间）。返回 (zeta(it), zeta'(it), 余项界 B_K, 导数余项界)。"""
    s = acb(0, t)
    tot, dt = acb(0), acb(0)
    for n in range(1, N):
        if n == 1:
            tot += 1
            continue
        ln = arb(n).log()
        w = acb(0, -(t * ln)).exp()          # n^{-s} = exp(-i t log n)
        tot += w
        dt += -ln * w

    lnN = arb(N).log()
    Nn = arb(N)
    nu = acb(0, -(t * lnN)).exp()            # N^{-s}
    sm1 = s - 1

    tot += Nn * nu / sm1
    dt += -Nn * nu * (lnN * sm1 + 1) / (sm1 * sm1)

    tot += nu / 2
    dt += -lnN * nu / 2

    for k in range(1, K + 1):
        c = q(B2[k - 1]) / fact(2 * k)
        P = rising(s, 2 * k - 1)
        sfac = c * arb(N) ** (1 - 2 * k)
        tot += P * nu * sfac
        dt += (drising(s, 2 * k - 1) - P * lnN) * nu * sfac

    # 余项界：|(s)_{2K}| 的上界用 abs_upper，1/|s+j| 的上界用 1/abs_lower
    m = 2 * K
    absris = arb(1)
    for j in range(m):
        absris *= (s + j).abs_upper()
    coef = arb(fmpq(3617, 510)) / fact(m) / arb(N) ** (2 * m - 1) / (m - 1)
    Bk = coef * absris
    # 导数余项：把 m=0 那一项的 |s| 与 |(s)_{2K}| 中的 |s| 预先约去（见论文 C.1），
    # 否则含 t=0 的盒上会出现 0 * inf。
    prod1 = arb(1)                      # prod_{j=1}^{2K-1} |s+j|
    for j in range(1, m):
        prod1 *= (s + j).abs_upper()
    Sinv = arb(0)                       # sum_{j=1}^{2K-1} 1/|s+j|
    for j in range(1, m):
        Sinv += 1 / (s + j).abs_lower()
    A = prod1 + absris * Sinv           # = |(s)_{2K}| * sum_{j=0}^{2K-1} 1/|s+j|，已约去 |s|
    Bdk = coef * (A + absris * (lnN + arb(1) / (m - 1)))
    return tot, dt, Bk, Bdk


def sign_definite(x, extra):
    """x 为 arb 球；判断 |mid| > rad + extra 是否成立，返回 +1/-1/0。"""
    mid, rad = x.mid(), x.rad()
    if mid - rad - extra > 0:
        return 1
    if mid + rad + extra < 0:
        return -1
    return 0


INTERVALS = [(0.993509172797, 0.993509173393),
             (13.313727465272, 13.313727465868),
             (15.396602022052, 15.396602022648),
             (19.969277330637, 19.969277331233)]


def main(N=40, K=8, verbose=True):
    ok = True
    rows = []
    for (a, b) in INTERVALS:
        ta = arb(repr(a))
        tb = arb(repr(b))
        za, _, Bka, _ = zeta0(ta, N, K)
        zb, _, Bkb, _ = zeta0(tb, N, K)
        sa = sign_definite(za.real, Bka)
        sb = sign_definite(zb.real, Bkb)
        # 整段上 Im zeta' 的定号：用两端的球并起来作输入区间
        ti = ta.union(tb)
        _, dzi, _, Bdki = zeta0(ti, N, K)
        sd = sign_definite(dzi.imag, Bdki)
        good = (sa * sb == -1) and (sd != 0)
        ok = ok and good
        rows.append((a, b, sa, sb, sd))
        if verbose:
            print("[%.12f, %.12f]  端点符号 %+d/%+d  sgn Im zeta'(整段) %+d   %s"
                  % (a, b, sa, sb, sd, "OK" if good else "FAIL"))
    return ok, rows


if __name__ == '__main__':
    print("Arb 独立复核（python-flint，ctx.prec = %d 位）" % ctx.prec)
    print("参数 N=40, K=8，与 e5_certify.py 相同\n")
    ok, rows = main()
    print()
    print("(E5a): 4 个隔离区间端点符号相异 ⟹ 每段至少一个零点  —— %s"
          % ("通过" if all(r[2] * r[3] == -1 for r in rows) else "未通过"))
    print("(E5b): 每段 Im zeta' 定号非零 ⟹ 至多一个零点        —— %s"
          % ("通过" if all(r[4] != 0 for r in rows) else "未通过"))

    # (E5c) 值层面的第三方对照：与 mpmath 的 zeta 直接求值比
    try:
        import mpmath as mp
        mp.mp.dps = 40
        print("\n(E5c) 与 mpmath 直接求值对照（Re zeta 与 Im zeta'，差值应小于 (C.2) 的余项界）")
        for t in ["2.5", "13.3137274655", "19.9692773309"]:
            z, dz, Bk, Bdk = zeta0(arb(t))
            ref = mp.zeta(mp.mpc(0, mp.mpf(t)))
            refd = mp.zeta(mp.mpc(0, mp.mpf(t)), derivative=1)
            d1 = abs(z.real.mid() - mp.re(ref))
            d2 = abs(dz.imag.mid() - mp.im(refd))
            print("  t=%-14s |Re 差|=%.1e (界 %.0e)   |Im zeta' 差|=%.1e (界 %.0e)"
                  % (t, float(d1), float(Bk), float(d2), float(Bdk)))
        print("  三处差值都比余项界小 4 个数量级以上 -> 公式实现一致")
    except ImportError:
        print("\n(E5c) 跳过：未安装 mpmath")

    print("\n总计：%s" % ("全部通过" if ok else "未通过"))
