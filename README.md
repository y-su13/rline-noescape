# R-line 拱的无逃逸定理 · 论文与验证代码

> A Non-Escape Theorem for R-line Branches of the Riemann Zeta-Function, Assuming Only RH
> 中文手稿（53 页）+ 严格区间算术认证 + 三份外部审稿的响应记录

## 一、问题是什么

设 s = σ + it，ζ 为黎曼 ζ 函数。记

- **R-line**：R = { s : Re ζ(s) = 0 }，即 Re ζ 的零水平集；
- **I-line**：I = { s : Im ζ(s) = 0 }；
- **R⁺** = R ∩ { σ ≥ 0，t > 0 }。

R 是平面上的实解析曲线网络。把 R⁺ 按极大连通弧分解——在 ζ′ = 0 的节点处按切向对径配对，使分解唯一（约定 (A1)）——每条极大弧称为一条**单支拱**。

**问题**：一条单支拱能否向 t → +∞ 方向"逃逸"？也就是说，是否存在一支，其一端越往上越远、永不回头（精确地说：limsup t = +∞）。

数值作图（论文图 1）显示：在 σ > 0、t > 10 的区域内，每一支都在临界线 C = { σ = 1/2 } 附近折返，没有一支向上逃逸。问题是：**这对一切高度是否成立？**

![R-line 在 0 ≤ t ≤ 50 内的分支：t > 10 的每一支都在临界线 C 附近折返](docs/fig1.png)

*图 1（论文原图）。横轴 σ、纵轴 t；虚线 σ = 0，点线为临界线 C = { σ = 1/2 }。可见 t > 10 的每一支都在 C 稍右处折返，没有一支向上逃逸。*


## 二、回答

**主定理（定理 1.1 / 7.1）**：假设黎曼假设（RH），则 R⁺ 中每条单支拱的任何端部都不满足 limsup t = +∞——即**不存在向上逃逸的 R-line 分支**。

证明骨架：

1. **截断**：水平线 t = 20 与 R⁺ 只有有限个交点，故逃逸端部必含一段整段位于 t > 20 之上的尾弧；
2. **数交点**：这段尾弧上 ϑ′ 定号，它与临界线 C 的交点至多两个（引理 5.1）；
3. **取尾弧**：最后一个交点之后的尾弧不碰 C，因而整段落在某一开半带内；
4. **收尾**：两个半带内的这类弧段都有界——左半带用相位积分 Θ_t ≤ −(1/6)·log t（推论 3.5），右半带用 I-line 横贯弧族切出的胞腔有界（引理 4.11）。

RH 只在两处进入：左半带的 Hadamard 乘积；以及"R ∩ I 全是 ζ 的零点、全在临界线 C 上"，因此拱不与 I-line 相交。

**第二定理（定理 1.2 / 5.4，足点结构）**：在 RH 下，与 C 横截相交的拱，或恰有两个足点（都在 σ = 0 上），或恰有一个足点且另一端为极点 s = 1；后者当且仅当该拱含有半 Gram 点 (1/2, t_g)，其中 t_g = 0.8195453…。

**它为什么有意思**：对 ζ 的实值/虚值曲线的这幅"线不能向上逃逸"图景，Speiser 与 Arias-de-Reyna 有过直观描述（Arias-de-Reyna 自称处于"已证与可允许之间"）；本文对 R-line 给出严格版本，并把结论转移到对偶族。论文 §9 有与 Speiser、Levinson–Montgomery、Arias-de-Reyna、Arias-de-Reyna–van de Lune 的**命题级对照表**。

## 三、边界（请先读这段）

- 结论**条件于 RH**，**不是**对 RH 的证明；逆命题未知。
- 对象依赖配对约定 (A1)；去掉后结论是否保持，本文未解决（见论文 §10）。
- 定理 1.2 依赖两项区间算术认证（附录 C 与附录 A.3）；**主定理不依赖它们**。
- 这是预印本/送审阶段的手稿，不代表已发表结果。
- 论文同时是"AI 参与证明与写作 + 人负责判断与署名"这一流程的记录对象。

## 四、仓库内容

    paper/                论文 PDF + LaTeX 源 + 图源 + 修改说明
    certification-a3/     附录 A.3 的独立区间认证（主实现 + Arb 复核 + JSON 输出）
    verification-e5/      附录 C 的认证程序与原始输出（前期工程实现）
    audit/                两轮对抗审稿报告、外部审稿与修改响应、修改日志

## 五、复现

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

## 六、认证说明了什么

certification-a3 对矩形 Q = [−2, 1] × [0, 2] 的三条边给出严格包含区间（下界分别为 0.07190、1.3053×10⁻⁴、0.536903），并对两个角点给出 −ζ″(−2)/2 与 Euler 常数 γ 的区间。由此可得：含半 Gram 点 (1/2, t_g) 的那条 R-line 分支整体落在 Q 内，其临界线交点只能是 t_g。

**信任边界**：依赖 mpmath.iv 的正确外舍入（已用 Arb 在 1080 例上交叉检验）；Euler–Maclaurin / Stirling / ψ 的显式余项公式为经典结果；Bernoulli 数为精确分数；γ 在程序内部由 γ = H₂₄ − ψ(25) 带余项算出。

## 七、许可与引用

- **代码**（certification-a3/、verification-e5/）：MIT License，见 LICENSE。
- **论文与图**（paper/）：版权归作者所有；引用请以论文为准，未经许可不得转载。
- 若本文对你有帮助，欢迎在 issue 里指出问题；数学错误请附可复核的论证或反例。
