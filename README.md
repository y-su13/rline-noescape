# R-line 拱的无逃逸定理 · 论文与验证代码

> A Non-Escape Theorem for R-line Branches of the Riemann Zeta-Function, Assuming Only RH
> 中文手稿（52 页）+ 严格区间算术认证 + 审计记录

## 这是什么

- 论文：paper/Rline_NoEscape_Theorem.pdf（LaTeX 源同目录；XeLaTeX + ctex 编译）
- 认证代码：certification-a3/（独立实现的区间算术，用于把"矩形 Q 上 Re ζ ≠ 0"从数值观察升级为定理）
- 既有认证：verification-e5/（σ=0 上四个 R-line 点的区间认证，沿用前期工程实现）
- 审计记录：audit/（两轮对抗审稿报告与修改日志）

## 结论与边界（请先读这段）

- 主定理条件于 RH（黎曼假设），不是对 RH 的证明；逆命题未知。
- 对象依赖配对约定 (A1)；去掉它结论是否保持，本文未解决（见论文 §10）。
- 这是预印本/送审阶段的手稿，不代表已发表结果。
- 论文同时是"AI 参与证明与写作 + 人负责判断与署名"这一流程的记录对象。

## 复现

环境：Python 3.9+，mpmath==1.3.0（Arb 复核另需 python-flint）。

    pip install mpmath==1.3.0 python-flint

    cd certification-a3
    python a3_checks.py     # 引擎自检（点值对照 / 双路线 / 精度嵌套）
    python a3_certify.py    # 主认证：三条边 + 两个角点（约 2 分钟）
    python a3_arb.py        # Arb 独立复核 + 抽样验证（约 1 分钟）
    python a3_verify.py     # 覆盖性审计

    cd ../verification-e5
    python e5_certify.py check
    python e5_certify.py run
    python e5_arb_check.py

论文编译（可选）：

    cd paper
    tectonic -X compile Rline_NoEscape_Theorem.tex   # 或 xelatex 两遍

## 认证说明了什么

certification-a3 对 Q=[-2,1]×[0,2] 的三条边给出严格包含区间（下界分别为 0.07190、1.3053e-4、0.536903），并对两个角点给出 −ζ″(−2)/2 与 Euler 常数 γ 的区间。由此可得：含半 Gram 点 (1/2,t_g) 的那条 R-line 分支整体落在 Q 内，其临界线交点只能是 t_g。

**信任边界**：依赖 mpmath.iv 的正确外舍入（已用 Arb 在 1080 例上交叉检验）；Euler–Maclaurin / Stirling / ψ 的显式余项公式为经典结果；Bernoulli 数为精确分数；γ 在程序内部由 γ=H24−ψ(25) 带余项算出。

## 目录

    paper/                论文 PDF/LaTeX/图源 + 修改说明
    certification-a3/     a3_iv.py（引擎）、a3_certify.py（主认证）、a3_arb.py（Arb 复核）、a3_checks.py、a3_verify.py + JSON 输出
    verification-e5/      E5 认证程序与原始输出（前期工程实现）
    audit/                两轮对抗审稿与修改日志

## 许可与引用

- 代码（certification-a3/、verification-e5/）：MIT License，见 LICENSE。
- 论文与图（paper/）：版权归作者所有；引用请以论文为准，未经许可不得转载。
- 若本文对你有帮助，欢迎在 issue 里指出问题；数学错误请附可复核的论证或反例。
