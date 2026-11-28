E5 认证附件包（v3：两套库、两台扫描）
=====================================

对应论文：《RH 下 R-line 拱的无逃逸定理》附录 C —— (E5) 的区间算术认证
生成时间：2026-11-26

一、包内文件
------------
e5_certify.py              主认证程序（mpmath.iv）：求值 + 4208 次盒扫描 + 隔离 + 定号
e5_arb_scan.py             独立重做整台扫描（Arb）：独立数出零点个数
e5_arb_check.py            第二套求值实现（Arb）：验四个区间的定号、与 mpmath 对照
e5_crosscheck.py           (N,K) 交叉核对：换截断参数看包含区间是否相容
附录C_E5_认证输出.txt        e5_certify.py run 的输出（论文 C.3 逐字来源）
附录C_E5_对照输出.txt        e5_certify.py check 的逐点对照（论文 C.4）
附录C_E5_Arb扫描输出.txt     e5_arb_scan.py 的输出（论文 C.4b(iii)）
附录C_E5_Arb复核输出.txt     e5_arb_check.py 的输出（论文 C.4b(i)）
附录C_E5_交叉核对输出.txt    e5_crosscheck.py 的输出（论文 C.4b(ii)）
REPRODUCIBILITY.md         复现说明（环境、命令、预期输出、信任边界）
README.txt                 本说明

二、复现（Windows / Linux 相同）
-------------------------------
    pip install mpmath==1.3.0 python-flint==0.9.0
    python e5_certify.py check      # 公式自检，约 5 秒
    python e5_certify.py run        # 主认证，本机约 3 分 45 秒
    python e5_arb_scan.py           # 独立重做扫描（Arb），约 40 秒
    python e5_arb_check.py          # 独立库复核四个区间，约 1 秒
    python e5_crosscheck.py         # (N,K) 交叉核对，约 30 秒

run 的预期输出（与 附录C_E5_认证输出.txt 逐字一致）：

    扫描完成：4208 次区间求值，最深细分 23 层，候选 4 个

    #   隔离区间                             左端符号  右端符号  sgn Re ζ'  sgn Im ζ'  Im ζ'(中点)
    1   [0.993509172797, 0.993509173393]      -1        +1        -1         -1         -0.5100414457
    2   [13.313727465272, 13.313727465868]    +1        -1        +1         +1         +0.80039226426
    3   [15.396602022052, 15.396602022648]    -1        +1        -1         -1         -1.08518627113
    4   [19.969277330637, 19.969277331233]    +1        -1        +1         +1         +1.77492558232

    (E5a): 除上述 4 个隔离区间外，[0,20] 上 Re ζ(it) ≠ 0  —— 已认证
    (E5b): 每处 ζ'(it) ≠ 0（Im ζ' 定号且非零）        —— 已认证
    总计：全部通过

三、两套独立实现的意义
----------------------
e5_certify.py 用 mpmath.iv；e5_arb_check.py 用 Arb（python-flint）。
两者是**不同的库、不同的代码、不同的舍入控制**，但按同一数学内容 (C.1)-(C.4)
求值。四个隔离区间上的定号结论逐项相同，且 Arb 版与 mpmath 直接求值的差
（1e-19 ~ 1e-27）远小于 (C.2) 的余项界（1e-42 ~ 1e-50）。
这排除了"某一套区间库实现有偏差"这一类疑虑。

四、与论文公式的对应关系（复核只需看这三处）
--------------------------------------------
1) zeta0(t, N=40, K=8)   对应 (C.1)：Euler-Maclaurin 在 sigma=0 的求值，
                         余项半径按 (C.2)(C.3) 加到实部与虚部两侧。
                         注意 B_{2K} 的符号（级数系数）与 |B_{2K}|（余项界）
                         是两个不同的量：bern() 与 bern_abs()。
2) drising(sr, t, m)     对应 (C.4)：上升阶乘的导数拆成"乘积项 + 极点项"，
                         避免 1/(s+0) 在 t→0 处的奇点。
3) _enclose(a, b)        区间包含：取"直接区间求值"与"中点值 ± 导数包络×半宽"
                         两者之交。关键：f(t)=Re ζ(it) 的导数为 -Im ζ'，
                         故 Lipschitz 常数必须用 |Im ζ'|；用 |Re ζ'| 会漏掉全部零点。

五、校验和（完整 SHA-256）
--------------------------
e5_certify.py               5c45d899eb4e3bb5f225af55ea86a0cd021f430e2e95d91e19fa5f3d6cfd5ed8
e5_arb_scan.py              2bdce3771b904d12ae550aae1af087545ecc56e6cfb241e5a5c1cc6f38ff22de
e5_arb_check.py             9972b98927ce357d0cc1c973ce24bb8785054024f1e2d04cdc145f8f65c6e0f2
e5_crosscheck.py            d52bc9136f1668917b48a7a5b8733c7adeff4ff6ed21979bff117366e125927e
附录C_E5_认证输出.txt        a9ff0e992b52e672e1e8eb15094ece360ab008b66c5a8c33d1c3ca6c3cdaeb2f
附录C_E5_Arb扫描输出.txt     87e04dc511df231dfb0feb3f2930352d5ee9e0333866803992bca05456627de1
附录C_E5_Arb复核输出.txt     b028690db24722a4f25f81be897f4d5c537a2021a8104fbabe1b3851cd7c7c62
附录C_E5_交叉核对输出.txt     1db30cbf6c1ad2fcad9c2b5465d73d45a6dd4d34314898469dd71731022baa78
附录C_E5_对照输出.txt        9ea94e6806ca3ae673264e4bb35c46060407678593977d6d2fdaab7bc423ce5b

六、这条认证的信任边界（同论文 C.6）
------------------------------------
(1) 区间库的基本函数是正确包含的：mpmath.iv 只用到 log/exp/cos/sin/sqrt 与四则
    运算，没有用 iv.findroot 之类的求根例程；所有特殊函数都是按 (C.1) 自己拼出来的。
    第二套实现（Arb）独立复核了同一结论。
(2) 程序正确实现了 (C.1)-(C.4)：逐点高精度对照排除公式性偏差；(N,K) 扫掠排除
    "某项系数写错"（写错会留下不随 K 塌陷的系统偏移）。
若要消除 (1)，可把 (C.1) 每一项写成有理数区间逐步核对（需先为 log n、cos、sin
建立有理界），属形式化工作，见论文附录 B。
