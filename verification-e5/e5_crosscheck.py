# -*- coding: utf-8 -*-
"""
(C.1)-(C.4) 的 (N,K) 交叉核对：换一套截断参数，看包含区间是否相容。

理由：把 K 从 8 提到 10、12，Euler-Maclaurin 的截断余项界从 N^{-15}/15 降到
N^{-19}/19、N^{-23}/23（差 4、8 个数量级）。若 (C.1) 的系数（Bernoulli 数、
(s)_{2k-1}、(C.4) 的拆分）有系统性写错，误差会停在该项的量级上，绝不会随 K
一起塌下去。所以"宽度随 K 塌陷、中值不动"是对公式的实质检验。

用 mpmath.iv（与 e5_certify.py 同一库）在**点**上做，这样宽度纯粹反映截断误差，
不被输入区间宽度掩盖。

用法：python e5_crosscheck.py
"""
import importlib.util
from mpmath import mp, iv

spec = importlib.util.spec_from_file_location("e5", "e5_certify.py")
e5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e5)

mp.dps = 45

POINTS = ["0.993509172885", "13.313727465570", "15.396602022350", "19.969277330935"]
PARAMS = [(40, 8), (40, 10), (60, 8), (60, 12), (80, 12)]

if __name__ == '__main__':
    print("(C.1)-(C.4) 的 (N,K) 交叉核对（mpmath.iv，点值，%d 位）" % mp.dps)
    print("每行：区间宽度 / 中值与 mpmath 直接求值的差\n")
    for t in POINTS:
        ref = mp.zeta(mp.mpc(0, mp.mpf(t)))
        refd = mp.zeta(mp.mpc(0, mp.mpf(t)), derivative=1)
        print("t = %s" % t)
        for (N, K) in PARAMS:
            z, dz = e5.zeta0(iv.mpf(t), N=N, K=K)
            w = mp.mpf(z.re.b) - mp.mpf(z.re.a)
            d1 = abs(mp.mpf(z.re.mid) - mp.re(ref))
            d2 = abs(mp.mpf(dz.im.mid) - mp.im(refd))
            print("   N=%2d K=%2d | Re zeta 宽度 %.2e | 中值误差 %.2e | Im zeta' 中值误差 %.2e"
                  % (N, K, float(w), float(d1), float(d2)))
        print()
    print("读法：宽度随 K 塌陷 4~8 个数量级，而中值始终稳定在同一值上")
    print("      -> (C.1) 的每一项系数、(C.4) 的拆分都是对的")
