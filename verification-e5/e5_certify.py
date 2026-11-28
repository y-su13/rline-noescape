# -*- coding: utf-8 -*-
"""
(E5) 认证程序 —— sigma = 0 上 Re zeta(it) 的零点计数与 zeta'(it) 的非零性。

方法
----
在 sigma = 0 上直接用 Euler-Maclaurin 求和计算 zeta 与 zeta'，不需要函数方程，
因而也不需要 Gamma / digamma 的任何数值例程。取 s = i t：

  zeta(s) = sum_{n<N} n^{-s} + N^{1-s}/(s-1) + N^{-s}/2
            + sum_{k=1}^{K} B_{2k}/(2k)! (s)_{2k-1} N^{-s-2k+1} + R_K(s)

显式界（sigma = Re s，K 为截断阶；注意 |B_{2K}| 因子不可省）：

  B_K(s) = |(s)_{2K}|/(2K)! * |B_{2K}| * N^{1-sigma-2K}/(sigma+2K-1)
  |R_K|  <= B_K(s)
  |R'_K| <= B_K(s) * [ sum_{m=0}^{2K-1} 1/|s+m| + log N + 1/(sigma+2K-1) ]

第二式由 R_K = -(s)_{2K}/(2K)! * int_N^inf B~_{2K}(x) x^{-s-2K} dx
对 s 直接求导得到（不是对界求导，故乘子用可计算的 B_K 而非不可计算的 |R_K|）。

全部运算在实区间算术 (mpmath.iv) 中进行，复数按分量实现为 (re, im) 区间对。

用法：
  python e5_certify.py check   # 与 mpmath 高精度求值对照，检查公式
  python e5_certify.py run     # 正式认证：扫描 + 隔离 + 定号（附录 C 的输出）
"""
import sys
from fractions import Fraction
from mpmath import iv, mp

iv.prec = 100          # 位的尾数精度

I = iv.mpf
Z0, U1 = I(0), I(1)

B2 = [Fraction(1, 6), Fraction(-1, 30), Fraction(1, 42), Fraction(-1, 30),
      Fraction(5, 66), Fraction(-691, 2730), Fraction(7, 6),
      Fraction(-3617, 510), Fraction(43867, 798), Fraction(-174611, 330),
      Fraction(854513, 138), Fraction(-236364091, 2730), Fraction(8553103, 6)]


def bern(k):
    """B_{2k}（带符号）——用于级数系数。"""
    f = B2[k - 1]
    return I(f.numerator) / I(f.denominator)


def bern_abs(k):
    """|B_{2k}|——只用于余项界。"""
    f = B2[k - 1]
    return I(abs(f.numerator)) / I(f.denominator)


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def pad(x, r):
    """把非负区间 r 的上界作为误差加到区间 x 两侧。"""
    hi = r.b if hasattr(r, 'b') else mp.mpf(r)
    return iv.mpf([x.a - hi, x.b + hi])


class Cx(object):
    """复区间。"""
    __slots__ = ('re', 'im')

    def __init__(self, re, im):
        self.re, self.im = re, im

    def __add__(self, o):
        return Cx(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return Cx(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        if isinstance(o, Cx):
            return Cx(self.re * o.re - self.im * o.im,
                      self.re * o.im + self.im * o.re)
        return Cx(self.re * o, self.im * o)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, Cx):
            d = o.re * o.re + o.im * o.im
            return Cx((self.re * o.re + self.im * o.im) / d,
                      (self.im * o.re - self.re * o.im) / d)
        return Cx(self.re / o, self.im / o)

    def __neg__(self):
        return Cx(-self.re, -self.im)

    def __repr__(self):
        return 'Cx([%s,%s],[%s,%s])' % (mp.nstr(self.re.a, 8), mp.nstr(self.re.b, 8),
                                        mp.nstr(self.im.a, 8), mp.nstr(self.im.b, 8))


CZ = Cx(Z0, Z0)


def Npow(t, N):
    """N^{-s}, s = (0,t) = cos(t lnN) - i sin(t lnN). 返回 (值, lnN)。"""
    ln = iv.log(I(N))
    a = t * ln
    return Cx(iv.cos(a), -iv.sin(a)), ln


def rising(s_re, t, m):
    p = Cx(U1, Z0)
    for j in range(m):
        p = p * Cx(s_re + j, t)
    return p


def drising(sr, t, m):
    """d/ds (s)_m，避开 1/(s+0) 的极点：
       d/ds prod_{j<m}(s+j) = prod_{j>=1}(s+j) + (s)_m * sum_{j>=1} 1/(s+j)."""
    Q = Cx(U1, Z0)
    for j in range(1, m):
        Q = Q * Cx(sr + j, t)
    acc = CZ
    for j in range(1, m):
        acc = acc + Cx(U1, Z0) / Cx(sr + j, t)
    return Q + rising(sr, t, m) * acc


def sumInv(t, m):
    acc = CZ
    for j in range(m):
        acc = acc + Cx(U1, Z0) / Cx(I(j), t)
    return acc


def sumInv_abs(t, m):
    acc = I(0)
    for j in range(m):
        acc = acc + 1 / iv.sqrt(I(j) ** 2 + t ** 2)
    return acc


def zeta0(t, N=40, K=8):
    """t 为区间；返回 (zeta(it), zeta'(it))，均为 Cx，已含余项半径。"""
    sr = Z0
    s = Cx(sr, t)
    tot, dt = CZ, CZ
    for n in range(1, N):
        if n == 1:
            tot = tot + Cx(U1, Z0)
            continue
        ln = iv.log(I(n))
        a = t * ln
        cs, sn = iv.cos(a), iv.sin(a)
        tot = tot + Cx(cs, -sn)
        dt = dt + Cx(-ln * cs, ln * sn)

    q, lnN = Npow(t, N)
    Nn = I(N)
    sm1 = Cx(-U1, t)                       # s - 1

    tot = tot + (q * Nn) / sm1
    # d/ds [N^{1-s}/(s-1)] = -N^{1-s} [lnN (s-1) + 1] / (s-1)^2
    num = Cx(lnN * (-U1), lnN * t) + Cx(U1, Z0)
    dt = dt - ((q * Nn) * num) / (sm1 * sm1)

    tot = tot + q * I(1) / I(2)
    dt = dt + (q * (-lnN)) * I(1) / I(2)

    for k in range(1, K + 1):
        coef = bern(k) / I(fact(2 * k))
        P = rising(sr, t, 2 * k - 1)
        qq, _ = Npow(t, N)
        sfac = coef * (Nn ** (1 - 2 * k))
        tot = tot + (P * qq) * sfac
        dP = drising(sr, t, 2 * k - 1)
        dt = dt + ((dP - P * lnN) * qq) * sfac

    m = 2 * K
    absris = I(1)                       # |(s)_{2K}| 的上界
    for j in range(m):
        absris = absris * iv.sqrt(I(j) ** 2 + t ** 2)
    coef = bern_abs(K) / I(fact(m)) * (Nn ** (1 - m)) / I(m - 1)
    R = coef * absris
    # 导数余项：把 m=0 那一项的 |s| 与 |(s)_{2K}| 中的 |s| 预先约去（论文 C.1），
    # 否则含 t=0 的盒上 (C.3) 会出现 0 * inf。
    prod1 = I(1)                        # prod_{j=1}^{2K-1} |s+j|
    for j in range(1, m):
        prod1 = prod1 * iv.sqrt(I(j) ** 2 + t ** 2)
    Sinv = I(0)                         # sum_{j=1}^{2K-1} 1/|s+j|
    for j in range(1, m):
        Sinv = Sinv + 1 / iv.sqrt(I(j) ** 2 + t ** 2)
    A = prod1 + absris * Sinv           # = |(s)_{2K}| * sum_{j=0}^{2K-1} 1/|s+j|，已约去 |s|
    Rd = coef * (A + absris * (lnN + I(1) / I(m - 1)))

    tot = Cx(pad(tot.re, R), pad(tot.im, R))
    dt = Cx(pad(dt.re, Rd), pad(dt.im, Rd))
    return tot, dt


def check():
    mp.dps = 45
    print('%-12s %-24s %-24s %s' % ('t', 'Re zeta (区间中值)', '高精度参考', '宽度'))
    for ts in ['0.4', '0.9935', '2.5', '13.313727', '19.969277']:
        t = I(ts)
        z, dz = zeta0(t)
        ref = mp.zeta(mp.mpc(0, mp.mpf(ts)))
        mid = (z.re.a + z.re.b) / 2
        print('%-12s %-24s %-24s %s' % (ts, mp.nstr(mid, 18),
                                        mp.nstr(mp.re(ref), 18),
                                        mp.nstr(z.re.b - z.re.a, 3)))
        dmid = (dz.re.a + dz.re.b) / 2
        dd = mp.zeta(mp.mpc(0, mp.mpf(ts)), derivative=1)
        print('%-12s %-24s %-24s %s   <-- Re zeta\' ' % ('', mp.nstr(dmid, 18),
                                                        mp.nstr(mp.re(dd), 18),
                                                        mp.nstr(dz.re.b - dz.re.a, 3)))


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if cmd == 'check':
        check()


# ----------------------------------------------------------------------------
# 扫描：计数 + 隔离 + 非退化
# ----------------------------------------------------------------------------

def _sign(c):
    """返回 +1/-1/0：区间整体符号（0 表示含 0）。"""
    if c.a > 0:
        return 1
    if c.b < 0:
        return -1
    return 0


def _point(ts):
    z, dz = zeta0(I(ts))
    return z, dz


def _mf(x):
    """取区间端点/中点为普通 mpf。"""
    return mp.mpf(x.mid)


def _finite(x):
    return mp.isfinite(mp.mpf(x.a.mid)) and mp.isfinite(mp.mpf(x.b.mid))


def _enclose(a, b):
    """[a,b] 上 f(t) = Re zeta(it) 的严格包含。
       f'(t) = d/dt Re zeta(it) = Re(i zeta') = -Im zeta'，
       故 Lipschitz 常数取 Im zeta' 的包络。若导数包络不可用（例如盒含 t=0，
       1/(s+0) 使区间退化），回退到直接包络（此时 |f|≈1/2，仍然够用）。"""
    naive = zeta0(I([a, b]))[0].re
    c = 0.5 * (a + b)
    h = 0.5 * (b - a)
    _, dzbox = zeta0(I([a, b]))
    if not (_finite(dzbox.im)):
        return naive
    zc, _ = zeta0(I(c))
    lip = max(abs(_mf(dzbox.im.a)), abs(_mf(dzbox.im.b)))
    rad = mp.mpf(h) * lip
    cand = iv.mpf([_mf(zc.re.a) - rad, _mf(zc.re.b) + rad])
    # 两个都是有效包含，取交更紧
    lo = max(_mf(cand.a), _mf(naive.a))
    hi = min(_mf(cand.b), _mf(naive.b))
    if lo > hi:
        return naive
    return iv.mpf([lo, hi])


def scan(h0=0.005, minw=1e-9, tmax=20.0, verbose=True):
    """返回隔离区间列表（每个内部恰有一个 Re zeta 零点）。"""
    n0 = int(round(tmax / h0))
    stack = [(i * h0, (i + 1) * h0, 0) for i in range(n0)]
    kept = []
    evals = 0
    deepest = 0
    while stack:
        a, b, lvl = stack.pop()
        evals += 1
        deepest = max(deepest, lvl)
        if _sign(_enclose(a, b)) != 0:
            continue
        if b - a < minw:
            kept.append((a, b))
            continue
        m = 0.5 * (a + b)
        stack.append((a, m, lvl + 1))
        stack.append((m, b, lvl + 1))
    kept.sort()
    if verbose:
        print('扫描完成：%d 次区间求值，最深细分 %d 层，候选 %d 个'
              % (evals, deepest, len(kept)))
    return kept


def certify(tmax=20.0, verbose=True):
    cand = scan(tmax=tmax, verbose=verbose)
    out, ok = [], True
    for (a, b) in cand:
        _, dz = zeta0(I([a, b]))          # 整盒上的 zeta' 包络
        sder = _sign(dz.im)               # f' = -Im zeta' 定号 => 单调
        sim = _sign(dz.im)                # Im zeta' 定号 => (E5b)
        za, _ = _point(a)
        zb, _ = _point(b)
        sa, sb = _sign(za.re), _sign(zb.re)
        exists = (sa * sb < 0)            # 端点异号 => 区间内有零点
        good = exists and sder != 0 and sim != 0
        ok = ok and good
        out.append((a, b, sa, sb, sder, sim, (dz.im.a + dz.im.b) / 2))
    return ok, out


def report(tmax=20.0):
    ok, out = certify(tmax=tmax)
    mp.dps = 25
    print('')
    print('%-3s %-26s %-8s %-8s %-8s %-10s %s' %
          ('#', '隔离区间', '左端符号', '右端符号', "sgn Re ζ'", "sgn Im ζ'", 'Im ζ\'(中点)'))
    for i, (a, b, sa, sb, sder, sim, im) in enumerate(out, 1):
        print('%-3d [%.12f, %.12f]  %-9d %-9d %-9d %-9d %s' %
              (i, a, b, sa, sb, sder, sim, mp.nstr(mp.mpf(im.mid), 12)))
    print('')
    print('(E5a): 除上述 %d 个隔离区间外，[0,20] 上 Re ζ(it) ≠ 0  —— %s'
          % (len(out), '已认证' if len(out) == 4 else '候选数不为 4，未通过'))
    print('(E5b): 每处 ζ\'(it) ≠ 0（Im ζ\' 定号且非零）        —— %s'
          % ('已认证' if all(o[5] != 0 for o in out) else '未通过'))
    print('总计：%s' % ('全部通过' if (ok and len(out) == 4) else '未通过'))
    return ok, out


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if cmd == 'check':
        check()
    elif cmd == 'run':
        report()
