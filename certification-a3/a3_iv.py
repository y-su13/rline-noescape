# -*- coding: utf-8 -*-
"""
a3_iv.py -- rigorous interval evaluator for zeta(s) on boxes, built from scratch.

Primary interval engine: mpmath.iv (directed rounding interval arithmetic).
Mathematical content:
  * Re s >= 1/2 : Euler-Maclaurin summation with explicit remainder bound
        |R_K| <= |(s)_{2K}|/(2K)! * |B_{2K}| * N^{1-sigma-2K}/(sigma+2K-1)
    (formula: zeta(s) = sum_{n<N} n^-s + N^{1-s}/(s-1) + N^-s/2
                        + sum_{k=1..K} B_{2k}/(2k)! (s)_{2k-1} N^{-s-2k+1} + R_K)
  * Re s <= 1/2 : functional equation zeta(s)=2^s pi^{s-1} sin(pi s/2) Gamma(1-s) zeta(1-s),
    Gamma by Stirling series (DLMF 5.11.9) with explicit remainder
        |R_K| <= |B_{2K+2}| / ((2K+2)(2K+1)|z|^{2K+1}) sec^{2K+2}(arg(z)/2),
    pushed to |z| >= 16 by the recurrence Gamma(z)=Gamma(z+M)/(z(z+1)...(z+M-1)).
  * Euler-Mascheroni constant gamma via digamma asymptotic:
        gamma = H_M - psi(M+1),
        psi(z) = ln z - 1/(2z) - sum_{k=1..K} B_{2k}/(2k) z^{-2k} + R,
        |R| <= |B_{2K+2}|/((2K+2) z^{2K+2}).
    (All constants obtained by interval arithmetic; no external numeric constant.)

A "box" is a pair (X, Y) of mpmath.iv intervals representing
{ sigma + i tau : sigma in X, tau in Y }.

Every routine returns an interval box that contains the exact value for every
point of the input box.  All error terms are added as explicit interval balls.
"""

import math
from fractions import Fraction
import mpmath
from mpmath import iv

# ----------------------------------------------------------------------------
# Bernoulli numbers B_2, B_4, ... as exact Fractions
# ----------------------------------------------------------------------------
BERN = {
    2: Fraction(1, 6),
    4: Fraction(-1, 30),
    6: Fraction(1, 42),
    8: Fraction(-1, 30),
    10: Fraction(5, 66),
    12: Fraction(-691, 2730),
    14: Fraction(7, 6),
    16: Fraction(-3617, 510),
    18: Fraction(43867, 798),
    20: Fraction(-174611, 330),
    22: Fraction(854513, 138),
    24: Fraction(-236364091, 2730),
    26: Fraction(8553103, 6),
    28: Fraction(-23749461029, 870),
    30: Fraction(8615841276005, 14322),
    32: Fraction(-7709321041217, 510),
}

DEFAULT_PREC = 200  # bits



def set_prec(bits):
    """Set working precision (bits) of the mpmath.iv context."""
    bits = int(bits)
    iv.prec = bits
    # keep the mpf context at least as precise, so that endpoint -> mpf
    # conversions for reporting are exact
    if mpmath.mp.prec < bits + 40:
        mpmath.mp.prec = bits + 40



def get_prec():
    return iv.prec


# ----------------------------------------------------------------------------
# basic interval / box helpers
# ----------------------------------------------------------------------------
def frac_iv(fr):
    """Interval enclosure of an exact rational (Fraction or int)."""
    fr = Fraction(fr)
    return iv.mpf(fr.numerator) / iv.mpf(fr.denominator)


def iv_between(a, b):
    """Interval containing the whole real segment [a,b] (a,b: Fraction/int).

    Built as mid + [-1,1]*rad so that rounding can only enlarge it.
    """
    a = Fraction(a)
    b = Fraction(b)
    assert a <= b
    mid = (a + b) / 2
    rad = (b - a) / 2
    return frac_iv(mid) + iv.mpf([-1, 1]) * frac_iv(rad)


def box_from_corners(slo, shi, tlo, thi):
    """Box [slo,shi] x [tlo,thi] (Fraction/int endpoints)."""
    return (iv_between(slo, shi), iv_between(tlo, thi))


def degenerate(x):
    """Thin interval around the exact rational x."""
    return iv_between(x, x)


ZERO = None  # created lazily


def _zero():
    return (iv.mpf(0), iv.mpf(0))


def badd(A, B):
    return (A[0] + B[0], A[1] + B[1])


def bneg(A):
    return (-A[0], -A[1])


def bsub(A, B):
    return (A[0] - B[0], A[1] - B[1])


def bmul(A, B):
    a, b = A
    c, d = B
    return (a * c - b * d, a * d + b * c)


def bscale(A, t):
    """Multiply complex box by a real interval t."""
    return (A[0] * t, A[1] * t)


def breal(x):
    return (x, iv.mpf(0))


def bdiv(A, B):
    a, b = A
    c, d = B
    den = c * c + d * d
    if not (den.a > 0):
        raise ZeroDivisionError("complex interval divisor contains zero: %r" % (den,))
    return ((a * c + b * d) / den, (b * c - a * d) / den)


def babs2(A):
    return A[0] * A[0] + A[1] * A[1]


def babs_upper(A):
    """Rigorous upper bound of |z| for z in box A (returned as an ivmpf endpoint)."""
    X = abs(A[0])
    Y = abs(A[1])
    return iv.sqrt(X * X + Y * Y).b


def babs_lower(A):
    """Rigorous lower bound of |z| for z in box A (endpoint)."""
    # |z|^2 = x^2+y^2 >= max(0,dist(Re)^2)+max(0,dist(Im)^2)
    Q = abs(A[0])
    R = abs(A[1])
    return iv.sqrt(Q * Q + R * R).a


def bmaxabs_interval(A):
    """Interval containing |z| for all z in A."""
    X = abs(A[0])
    Y = abs(A[1])
    return iv.sqrt(X * X + Y * Y)


def cexp(A):
    """Complex exponential of a box (enclosure)."""
    e = iv.exp(A[0])
    return (e * iv.cos(A[1]), e * iv.sin(A[1]))


def clog_pos(A):
    """Principal complex logarithm for a box with Re > 0."""
    X, Y = A
    assert X.a > 0, "clog_pos requires Re>0"
    lnabs = iv.log(X * X + Y * Y) * iv.mpf(0.5)
    arg = iv.atan2(Y, X)
    return (lnabs, arg)


def csin(A):
    """sin(x+iy) enclosure."""
    x, y = A
    sx = iv.sin(x)
    cx = iv.cos(x)
    ey = iv.exp(y)
    eny = iv.exp(-y)
    chy = (ey + eny) * iv.mpf(0.5)
    shy = (ey - eny) * iv.mpf(0.5)
    return (sx * chy, cx * shy)


def ccos(A):
    """cos(x+iy) enclosure."""
    x, y = A
    sx = iv.sin(x)
    cx = iv.cos(x)
    ey = iv.exp(y)
    eny = iv.exp(-y)
    chy = (ey + eny) * iv.mpf(0.5)
    shy = (ey - eny) * iv.mpf(0.5)
    return (cx * chy, -sx * shy)


def cpow_int(n, S):
    """n^{-s} for integer n>=2 and box S=(sigma,tau)."""
    L = iv.log(iv.mpf(n))
    mag = iv.exp(-S[0] * L)
    ang = -S[1] * L
    return (mag * iv.cos(ang), mag * iv.sin(ang))


def cpow_2(S):
    """2^s for box S."""
    L = iv.log(iv.mpf(2))
    mag = iv.exp(S[0] * L)
    ang = S[1] * L
    return (mag * iv.cos(ang), mag * iv.sin(ang))


def cpow_pi(S):
    """pi^{s-1} for box S."""
    L = iv.log(iv.pi)
    M = bsub(S, (iv.mpf(1), iv.mpf(0)))
    mag = iv.exp(M[0] * L)
    ang = M[1] * L
    return (mag * iv.cos(ang), mag * iv.sin(ang))


# ----------------------------------------------------------------------------
# Euler-Maclaurin for zeta, Re s >= 1/2
# ----------------------------------------------------------------------------
def em_zeta_box(S, N=60, K=12, return_rem=False):
    """Enclosure of zeta(s) for all s in box S, assuming lo(Re S) >= 1/2.

    Returns box; if return_rem, also returns an interval containing the
    remainder R_K (positive interval containing |R_K| upper bound).
    """
    # mathematically the EM formula with K terms is valid for sigma > 1-2K;
    # for accuracy we only use it near sigma >= 1/2 (tiny rounding slivers allowed)
    assert S[0].a > mpmath.mpf(1) - 2 * K, "EM formula invalid here: sigma=%r" % (S[0],)
    acc = _zero()
    for n in range(1, N):
        if n == 1:
            acc = badd(acc, (iv.mpf(1), iv.mpf(0)))
        else:
            acc = badd(acc, cpow_int(n, S))
    Ns = cpow_int(N, S)                  # N^{-s}
    # N^{1-s}/(s-1)
    num = bscale(Ns, iv.mpf(N))
    den = bsub(S, (iv.mpf(1), iv.mpf(0)))
    acc = badd(acc, bdiv(num, den))
    # N^{-s}/2
    acc = badd(acc, bscale(Ns, iv.mpf(1) / iv.mpf(2)))
    # rising factorials (s)_j
    prods = [_zero()] * (2 * K + 1)
    prods[0] = (iv.mpf(1), iv.mpf(0))
    for j in range(0, 2 * K):
        factor = badd(S, (iv.mpf(j), iv.mpf(0)))
        prods[j + 1] = bmul(prods[j], factor)
    for k in range(1, K + 1):
        coeff = Fraction(BERN[2 * k], math.factorial(2 * k))
        Npow = frac_iv(Fraction(1, N ** (2 * k - 1)))
        term = bmul(Ns, prods[2 * k - 1])
        term = (term[0] * Npow, term[1] * Npow)
        c = frac_iv(coeff)
        acc = badd(acc, (term[0] * c, term[1] * c))
    # explicit remainder bound
    absrise = babs_upper(prods[2 * K])          # upper bound of |(s)_{2K}|
    fact = Fraction(1, math.factorial(2 * K))
    absB = abs(BERN[2 * K])
    Cint = frac_iv(Fraction(absB) * fact)       # |B_{2K}|/(2K)!
    sigma = S[0]
    # N^{-sigma-2K+1}/(sigma+2K-1)
    lnN = iv.log(iv.mpf(N))
    npow = frac_iv(Fraction(1, N ** (2 * K - 1)))
    t1 = iv.exp(-sigma * lnN) * npow
    t2 = sigma + iv.mpf(2 * K - 1)
    ratio = t1 / t2
    rise_int = iv.mpf([0, absrise])
    rem = ratio * Cint * rise_int               # interval containing |R_K|
    Eball = iv.mpf([-1, 1]) * rem
    out = (acc[0] + Eball, acc[1] + Eball)
    if return_rem:
        return out, rem
    return out


# ----------------------------------------------------------------------------
# log Gamma by Stirling (DLMF 5.11.9), valid for Re z >= 8
# ----------------------------------------------------------------------------
def loggamma_box(Z, K=12, return_rem=False):
    """Enclosure of Log Gamma(z) (principal branch) for box Z with Re >= 8."""
    X, Y = Z
    assert X.a >= mpmath.mpf(8), "loggamma Stirling needs Re z >= 8"
    # sum_{k=1..K} B_{2k}/(2k(2k-1) z^{2k-1})
    w = bdiv((iv.mpf(1), iv.mpf(0)), Z)
    w2 = bmul(w, w)
    Ssum = _zero()
    p = w
    for k in range(1, K + 1):
        c = Fraction(BERN[2 * k], 2 * k * (2 * k - 1))
        Ssum = badd(Ssum, bscale(p, frac_iv(c)))
        p = bmul(p, w2)
    logz = clog_pos(Z)
    main = bsub(bmul(bsub(Z, (iv.mpf(0.5), iv.mpf(0))), logz), Z)
    main = badd(main, (iv.mpf(0.5) * iv.log(iv.mpf(2) * iv.pi), iv.mpf(0)))
    main = badd(main, Ssum)
    # remainder bound
    C = Fraction(abs(BERN[2 * K + 2]), (2 * K + 2) * (2 * K + 1))
    # lower bound of |z|^2 : (Re z)^2 + 0
    q = X * X + abs(Y) * abs(Y)
    sq = iv.sqrt(q)
    inv = iv.mpf(1) / sq                          # interval containing 1/|z|
    pow_iv = inv
    for _ in range(2 * K):
        pow_iv = pow_iv * inv                     # (1/|z|)^(2K+1)
    # sec(arg/2)^(2K+2)
    theta = iv.atan2(abs(Y), X)                   # |arg z| upper interval
    half = theta * iv.mpf(0.5)
    cos_half = iv.cos(half)                       # [cos(theta_max/2), 1]
    sec = iv.mpf(1) / cos_half                    # [1, sec_max]
    secpow = sec
    for _ in range(2 * K + 1):
        secpow = secpow * sec                     # sec^(2K+2)
    rem = frac_iv(C) * pow_iv * secpow
    Eball = iv.mpf([-1, 1]) * rem
    out = (main[0] + Eball, main[1] + Eball)
    if return_rem:
        return out, rem
    return out


def gamma_box(Z, K=12):
    """Enclosure of Gamma(z) for box Z with Re >= 1/2 (uses recurrence to |z|>=16)."""
    z0 = Z
    M = 0
    while (z0[0] + M).a < mpmath.mpf(16):
        M += 1
        if M > 40:
            raise RuntimeError("recurrence shift failed")
    zM = badd(z0, (iv.mpf(M), iv.mpf(0)))
    logG = loggamma_box(zM, K=K)
    G = cexp(logG)
    for j in range(M):
        den = badd(z0, (iv.mpf(j), iv.mpf(0)))
        G = bdiv(G, den)
    return G, M


# ----------------------------------------------------------------------------
# functional equation for zeta, Re s <= 1/2
# ----------------------------------------------------------------------------
def func_zeta_box(S, N=60, K=12):
    """Enclosure of zeta(s) for box S with hi(Re S) <= 1/2."""
    assert S[0].b <= mpmath.mpf(1) / 2 + mpmath.mpf(1) / 10 ** 6, "functional eq needs Re s <= 1/2"
    z0 = bsub((iv.mpf(1), iv.mpf(0)), S)          # 1-s
    G, M = gamma_box(z0, K=K)
    Z1 = em_zeta_box(z0, N=N, K=K)                # zeta(1-s)
    chi = bmul(cpow_2(S), cpow_pi(S))
    halfpi = iv.pi * iv.mpf(0.5)
    arg = (S[0] * halfpi, S[1] * halfpi)
    chi = bmul(chi, csin(arg))
    return bmul(bmul(chi, G), Z1)


# ----------------------------------------------------------------------------
# top level: zeta enclosure on a box
# ----------------------------------------------------------------------------
def zeta_box(S, N=60, K=12):
    """Enclosure of zeta(s) on box S; picks the correct route.

    Boxes must not straddle Re s = 1/2 (split them beforehand).
    """
    lo = S[0].a
    hi = S[0].b
    half = mpmath.mpf(1) / 2
    tol = mpmath.mpf(1) / 10 ** 20
    if lo >= half - tol:
        return em_zeta_box(S, N=N, K=K)
    if hi <= half + tol:
        return func_zeta_box(S, N=N, K=K)
    raise ValueError("box straddles Re s = 1/2; split it first: %r" % (S[0],))


def re_interval(Z):
    return Z[0]


def iv_contains_zero(I):
    return (I.a <= 0) and (I.b >= 0)


# ----------------------------------------------------------------------------
# Euler-Mascheroni constant, by interval arithmetic only
# ----------------------------------------------------------------------------
def psi_iv(z_int, K=12, return_rem=False):
    """Enclosure of digamma(z) for positive integer z >= 8."""
    z = iv.mpf(z_int)
    out = iv.log(z) - iv.mpf(1) / (iv.mpf(2) * z)
    for k in range(1, K + 1):
        c = Fraction(BERN[2 * k], 2 * k)
        out = out - frac_iv(c) / (z ** (2 * k))
    R = Fraction(abs(BERN[2 * K + 2]), (2 * K + 2) * z_int ** (2 * K + 2))
    E = frac_iv(R)
    out = out + iv.mpf([-1, 1]) * E
    if return_rem:
        return out, E
    return out


def euler_gamma_iv(M=24, K=12):
    """Enclosure of the Euler-Mascheroni constant gamma.

    Uses  gamma = H_M - psi(M+1)  (exact identity) with the digamma asymptotic.
    """
    H = sum((Fraction(1, n) for n in range(1, M + 1)), Fraction(0))
    return frac_iv(H) - psi_iv(M + 1, K=K)


# ----------------------------------------------------------------------------
# reporting helpers
# ----------------------------------------------------------------------------
def to_mpf(x):
    """Convert an ivmpf endpoint to an exact mpmath.mpf value."""
    return mpmath.mpf(x)


def iv_str(I, dps=25):
    return "[%s, %s]" % (mpmath.nstr(to_mpf(I.a), dps), mpmath.nstr(to_mpf(I.b), dps))


def box_str(S, dps=25):
    return "(Re %s, Im %s)" % (iv_str(S[0], dps), iv_str(S[1], dps))
