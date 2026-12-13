---
title: "2.4 数值选主元与向后稳定性"
book: linear-algebra
part: "Part I"
chapter: "02"
section: "04"
type: section
mastery: todo
aliases:
  - "Partial Pivoting"
  - "Complete Pivoting"
  - "Growth Factor"
  - "Backward Stability"
  - "Wilkinson Matrix"
  - "Numerical Stability"
  - "部分选主元"
  - "完全选主元"
  - "增长因子"
  - "向后稳定性"
  - "数值线性代数"
prerequisites:
  - "[[la-ch02-s02-elementary-matrices-and-lu]]"
  - "[[la-ch02-s03-inverses-and-block-matrices]]"
  - "[[ma-ch01-s03-completeness-and-supremum]]"
bridges:
  - "[[la-ch06-s03-gram-schmidt-and-qr-factorization]]"
  - "[[la-ch12-s01-operator-norms-and-schatten-norms]]"
  - "[[la-ch12-s02-condition-number-and-backward-stability]]"
  - "[[la-ch13-s02-krylov-subspaces-and-conjugate-gradient]]"
tags:
  - math/linear-algebra
  - math/numerical-linear-algebra
  - math/pivoting
  - math/stability
updated: 2026-12-11
---

# 第 2 章 第 4 节：数值线代初探——浮点崩溃、选主元与向后稳定性（Numerical Pivoting, Growth Factors & Backward Stability）

> [!quote] Lloyd N. Trefethen & David Bau III（*Numerical Linear Algebra*, Lecture 20）
> “在纯数学的精确算术里，高斯消元只在遇到**严格等于零**的主元时才需要换行；但在真实计算机的浮点算术里，遇到一个**极小的非零主元**比遇到零更危险——它不会报错停机，而是面不改色地吐出一个错得离谱的答案。”

---

## 1. 历史与现实引子：1947 年的末日预言与拯救高斯消元的图灵奖思想

1947 年，第一批通用电子计算机刚刚问世。人类迫不及待地想用它们去解几十阶、上百阶的线性方程组，可数学界却突然笼罩在一片恐慌之中：两位巨人**约翰·冯·诺依曼（John von Neumann）**与 **Herman Goldstine** 发表了一篇著名的悲观论文，推算出在有限位数的计算机上执行高斯消元，舍入误差可能会随矩阵阶数 $n$ 失控放大——他们甚至怀疑，**在电子计算机上用高斯消元解 $n = 100$ 阶的方程组或许根本行不通**！次年，艾伦·图灵（Alan Turing, 1948）也撰文剖析了高斯消元的误差机制并引入了**条件数**的早期雏形。

如果高斯消元真的会在百阶矩阵上崩溃，那今天的气象预报、芯片仿真、有限元力学和人工智能优化引擎全都会原地瘫痪。究竟是谁力挽狂澜，揭开了这场误差迷雾？

答案是图灵在英国国家物理实验室（NPL）的年轻助手——**詹姆斯·威尔金森（James H. Wilkinson, 1919–1986）**！在 1950 年代末至 1961 年，Wilkinson 在一台名为 Pilot ACE 的早期计算机上亲手算了成千上万个大型矩阵，发现带**部分选主元（Partial Pivoting）**的高斯消元在实践中稳如磐石！为了解释“为什么理论预测灾难、实测却准得惊人”，Wilkinson 提出了一套颠覆整个计算科学哲学思维的武器——**向后误差分析（Backward Error Analysis）**：

> **不要死盯着“我的计算解 $\hat{x}$ 离真解 $x$ 有多远”（向前误差）；反过来问：“我的计算解 $\hat{x}$，是不是某个被极微扰过的矩阵 $A + \Delta A$ 的精确解？”**

正是这一天才的视角反转，不仅彻底平反了高斯消元法，更奠定了现代数值线性代数的理论基石——Wilkinson 也因此荣膺 **1970 年图灵奖（Turing Award）**！今天这一节，我们就以 **Trefethen & Bau** 的经典风格，亲手引爆一颗让无主元消元当场崩溃的 $2 \times 2$ 浮点炸弹，剖析部分选主元与完全选主元的权衡，并亲手验证 Wilkinson 留给后世的“最坏 $2^{n-1}$ 病理矩阵”与统计稳定性奇迹！

---

## 2. 背景补给站：IEEE-754 浮点数、机器精度与范数基础

> [!info]- 背景补给（浮点算术与误差度量速查）：阅读本节前确认这 4 条工具
> 1. **IEEE-754 双精度浮点数（`float64`）与机器精度（衔接 [[ma-ch01-s03-completeness-and-supremum|《数学分析》第 1.3 节]]）**：
>    现代 64 位计算机默认使用 IEEE-754 `float64`，仅用 **53 位二进制有效尾数**（约 15～17 位十进制有效数字）近似实数。比 $1.0$ 大的最小可表示浮点数是 $1 + 2^{-52}$，因此定义**机器精度（Machine Epsilon）**：
>
> $$
> \varepsilon_{\text{mach}} = 2^{-52} \approx 2.2204 \times 10^{-16}, \qquad \text{单位舍入误差 } \mathbf{u} = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-53} \approx 1.1102 \times 10^{-16}.
> $$
>
> 2. **浮点基本公理与“大数吞小数”**：
>    任意一次基本四则运算 $\circ \in \{+, -, \times, /\}$ 的浮点计算结果满足 $\operatorname{fl}(a \circ b) = (a \circ b)(1 + \delta)$（$|\delta| \le \mathbf{u}$）。它的直接致命后果是**大数吞小数（Swamping）**：当两个数相差超过 $10^{16}$ 倍时，例如计算 $\operatorname{fl}(1 + 10^{17})$，小数 $1$ 完全掉进尾数第 53 位之后的截断深渊，结果精准等于 $10^{17}$——$1$ 的全部信息永久蒸发！
> 3. **向量与矩阵的 $\infty$-范数（预告 [[la-ch12-s01-operator-norms-and-schatten-norms|第 12.1 节]]）**：
>    * 向量 $\infty$-范数：$\|x\|_\infty = \max_i |x_i|$；向量欧氏 2-范数：$\|x\|_2 = \sqrt{\sum_i x_i^2}$；
>    * 矩阵诱导 $\infty$-范数（最大绝对行和）：$\|A\|_\infty = \max_{1 \le i \le n} \sum_{j=1}^n |A_{ij}|$，满足核心相容不等式 $\|Ax\|_\infty \le \|A\|_\infty \|x\|_\infty$ 与 $\|AB\|_\infty \le \|A\|_\infty \|B\|_\infty$。
> 4. **矩阵条件数（Condition Number，预告 [[la-ch12-s02-condition-number-and-backward-stability|第 12.2 节]]）**：
>    对可逆矩阵 $A$，定义其条件数为 $\kappa(A) := \|A\| \cdot \|A^{-1}\| \ge 1$（2-范数下 $\kappa_2(A) = \sigma_{\max}/\sigma_{\min}$）。$\kappa(A)$ 衡量的是**问题本身的固有敏感度**：$\kappa(A)$ 接近 $1$ 称为**良态（Well-Conditioned）**；$\kappa(A) \gg 1$ 称为**病态（Ill-Conditioned）**。

---

## 3. 直觉与核心定义：一颗 $2 \times 2$ 炸弹与选主元的诞生

### 3.1 尸检现场：为什么 $2 \times 2$ 良态矩阵在无主元消元下错出 100%？

盯着下面这个平平无奇的 $2 \times 2$ 线性方程组，其中 $\varepsilon$ 是一个很小的正数（比如 $10^{-16}$ 或 $10^{-17}$）：

$$
\begin{pmatrix} \varepsilon & 1 \\ 1 & 1 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 2 \end{pmatrix}.
$$

**第一步：先检查矩阵是不是“病态怪胎”？**
绝不是！它的两根列向量 $(\varepsilon, 1)^T \approx (0, 1)^T$ 和 $(1, 1)^T$ 之间夹着整整 $45^\circ$ 大角，2-范数条件数只有区区 $\kappa_2(A) \approx 2.62$——**它是一个无比健康、极其良态的模范矩阵！** 它的精确解析解随手就能算出来：

$$
x_1 = \frac{1}{1 - \varepsilon} \approx 1, \qquad x_2 = \frac{1 - 2\varepsilon}{1 - \varepsilon} \approx 1.
$$

**第二步：严格照搬“教科书版无主元高斯消元”（只判断主元 $\varepsilon \ne 0$ 就开除！）：**
* 算乘数：$\ell_{21} = \frac{1}{\varepsilon} = \varepsilon^{-1}$！（当 $\varepsilon = 10^{-17}$ 时，乘数暴涨为恐怖的 **$10^{17}$**！）
* 用第 1 行的 $\varepsilon^{-1}$ 倍去减第 2 行：

$$
u_{22} = \operatorname{fl}\bigl(1 - \varepsilon^{-1} \cdot 1\bigr), \qquad y_2 = \operatorname{fl}\bigl(2 - \varepsilon^{-1} \cdot 1\bigr).
$$

* **灾变降临！** 当 $\varepsilon = 10^{-17}$ 时，$1$ 和 $2$ 在 $10^{17}$ 面前都比单个最小精度步长（ULP）还要小，**被 $10^{17}$ 活生生吞噬得一干二净**：

$$
u_{22} = -10^{17}, \qquad y_2 = -10^{17}!
$$

* 开始回代：
  1. $x_2 = \frac{y_2}{u_{22}} = \frac{-10^{17}}{-10^{17}} = 1.0$（看似侥幸猜对了 $x_2$！）；
  2. 把 $x_2 = 1.0$ 代回第 1 行 $\varepsilon x_1 + x_2 = 1$：

$$
x_1 = \frac{1 - x_2}{\varepsilon} = \frac{1.0 - 1.0}{10^{-17}} = \mathbf{0.0}!!
$$

**惨案复盘**：真解明明是 $(1, 1)^T$，程序既没除以零、也没报任何警告，却面不改色地给出了 $(0, 1)^T$——**相对误差高达 $100\%$！**
*(更微妙的二进制彩蛋：当 $\varepsilon = 10^{-16}$ 时，在 `float64` 里 $10^{16}$ 介于 $2^{53} \approx 9.01 \times 10^{15}$ 与 $2^{54}$ 之间，此时相邻两个浮点数的步长恰好是 $\text{ULP} = 2.0$！所以 `1.0 - 1e16` 偶舍入成了 `-1e16`，而 `2.0 - 1e16` 竟然正好能精确存下 `-1e16 + 2.0`！结果算出 $x_2 = 1 - 2.22 \times 10^{-16}$，回代 $(1 - x_2)/10^{-16}$ 竟然吐出 **$x_1 = 2.220446$**——**误差高达 $122\%$**！第 5 节的 Python 实验将亲自抓拍到这个惊人的细节！)*

**第三步：如果我们在消元前先交换第 1 行与第 2 行（把更大的主元 $1$ 换到左上角！）呢？**
方程变成 $\begin{pmatrix} 1 & 1 \\ \varepsilon & 1 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 2 \\ 1 \end{pmatrix}$：
* 乘数瞬间从 $10^{17}$ 缩水为 $\ell_{21} = \varepsilon = 10^{-17}$！（绝对值 $\le 1$！）
* 更新第 2 行：$u_{22} = \operatorname{fl}(1 - \varepsilon) = 1.0$，$y_2 = \operatorname{fl}(1 - 2\varepsilon) = 1.0$；
* 回代：$x_2 = 1.0 / 1.0 = 1.0$，$x_1 = 2.0 - x_2 = \mathbf{1.0}$——**16 位有效数字全部精确命中！**

> [!important] 崩溃的真正罪魁祸首不是“小主元本身”，而是**巨大的乘数 $|\ell_{ik}| \gg 1$ 引发的中间数值爆炸（大数吞小数）**！
> 只要我们通过换行把每一步的乘数死死压在 **$|\ell_{ik}| \le 1$** 以内，就能从源头上掐灭大数吞小数的导火索！

---

### 3.2 部分选主元（GEPP）、完全选主元（GECP）与增长因子

> [!note] 定义 2.4.1（选主元策略：GEPP 与 GECP）
> 在对 $n \times n$ 矩阵 $A$ 执行高斯消元的第 $k$ 步（当前待处理右下子阵为 $A^{(k-1)}[k\!:\!n,\, k\!:\!n]$）：
> 1. **部分选主元（Gaussian Elimination with Partial Pivoting, GEPP）**：
>    仅扫描**当前第 $k$ 列**主对角线及其下方元素（共 $n - k + 1$ 个数），找到绝对值最大者所在行 $p = \arg\max_{k \le i \le n} |a_{ik}^{(k-1)}|$，交换第 $k$ 行与第 $p$ 行，再执行消元。
>    * 输出分解：$PA = LU$，且严格保证 $L$ 的每一个元素满足 $|L_{ij}| \le 1$；
>    * 额外比较开销：$\sum_{k=1}^{n-1}(n - k) = \frac{n(n-1)}{2} = O(n^2)$，与 $\frac{2}{3} n^3$ 相比几乎**零成本**！
> 2. **完全选主元（Gaussian Elimination with Complete Pivoting, GECP）**：
>    扫描**整个右下角 $(n-k+1) \times (n-k+1)$ 子矩阵**，找到绝对值最大元素所在位置 $(p, q) = \arg\max_{k \le i, j \le n} |a_{ij}^{(k-1)}|$，**同时交换第 $k, p$ 行与第 $k, q$ 列**，再执行消元。
>    * 输出分解：$P A Q = L U$（其中 $Q$ 是列置换矩阵，相当于重排未知数顺序）；
>    * 额外比较开销：$\sum_{k=1}^{n-1} (n-k+1)^2 \approx \frac{1}{3} n^3$——光找最大值就耗掉消元本身一半的时间，且严重破坏内存访问局部性！

为了量化消元过程中到底有没有出现“大数吞小数”，Wilkinson 引入了一个核心指标：

> [!note] 定义 2.4.2（增长因子 / Growth Factor）
> 设 $A = A^{(0)}, A^{(1)}, \dots, A^{(n-1)} = U$ 为高斯消元每一步之后得到的矩阵。定义该消元过程的**增长因子（Growth Factor）**为：
>
> $$
> \rho := \frac{\max_{i, j, k} \bigl|a_{ij}^{(k)}\bigr|}{\max_{i, j} |a_{ij}|} \ge 1.
> $$
>
> 在实践中也常监测其简化版本——最终上三角因子 $U$ 相对于原矩阵的增长率 $\rho_U := \frac{\max_{i,j} |U_{ij}|}{\max_{i,j} |A_{ij}|} \le \rho$。

* 若 $\rho = O(1)$（例如 $\rho \approx 2 \sim 10$），说明消元全程风平浪静，没有任何中间数字暴涨吞噬低位信息；
* 若 $\rho \sim 10^{16}$（就像刚才无主元消元里的 $\rho = 1/\varepsilon = 10^{16}$！），说明矩阵里的低位有效信息已经被彻底摧毁！

---

### 3.3 向前误差、向后误差与向后稳定性（Trefethen & Bau 核心哲学）

设我们用某种浮点算法求解 $Ax = b$，精确解为 $x$，计算机算出的近似解为 $\hat{x}$。

> [!note] 定义 2.4.3（向前误差、向后误差与向后稳定性 / Forward Error, Backward Error & Backward Stability）
> * **相对向前误差（Relative Forward Error）**：输出端偏离真解的程度，即 $\dfrac{\|\hat{x} - x\|}{\|x\|}$。
> * **相对向后误差（Relative Backward Error）**：使得 $\hat{x}$ 成为扰动方程 $(A + \Delta A)\hat{x} = b$ 的**精确解**所需的最小矩阵相对扰动量 $\min \left\{\dfrac{\|\Delta A\|}{\|A\|} : (A + \Delta A)\hat{x} = b\right\}$。
> * **向后稳定（Backward Stable）**：如果对任意输入，算法总能保证存在极小扰动 $\Delta A$ 使得 $(A + \Delta A)\hat{x} = b$ 且 $\dfrac{\|\Delta A\|}{\|A\|} = O(\varepsilon_{\text{mach}})$（隐含常数只温和依赖维度 $n$，绝不随问题条件数爆炸），则称该算法是**向后稳定的**！

> [!tip] 一句看懂向后稳定性的哲学深度！
> 当你拿着一个超级病态的矩阵（比如 $\kappa(A) = 10^{12}$）去解方程，哪怕用全世界最顶级的算法，向前误差也注定高达 $10^{12} \times 10^{-16} = 10^{-4}$——这能怪算法写得烂吗？**不能！那是问题本身太脆弱了！**
>
> **向后稳定性**完美地把**“算法的责任”**与**“问题本身的难度”**一刀切开：
>
> $$
> \underbrace{\text{向前误差 } \frac{\|\hat{x} - x\|}{\|x\|}}_{\text{最终答案错多少}} \;\lesssim\; \underbrace{\text{条件数 } \kappa(A)}_{\text{问题自己的锅}} \;\times\; \underbrace{\text{向后误差 } \frac{\|\Delta A\|}{\|A\|}}_{\text{算法的锅}}!
> $$
>
> 一个向后稳定的算法保证“算法的锅”永远被压死在机器精度 $O(\varepsilon_{\text{mach}})$ 级别——它把问题能达到的理论最高精度一分不少地交给了你！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 部分选主元的 $2^{n-1}$ 增长上界与 Wilkinson 病理矩阵

既然部分选主元（GEPP）死死锁住了所有乘数 $|\ell_{ik}| \le 1$，是不是就能保证增长因子 $\rho$ 永远很小了？**且慢！** 让我们算一算理论最坏上界，你会大吃一惊！

> [!abstract] 定理 2.4.4（GEPP 增长因子紧上界与 Wilkinson 极端矩阵）
> 1. 对任意 $n \times n$ 矩阵 $A \ne 0$，在部分选主元（GEPP）下，其增长因子严格满足：
>
> $$
> \rho \le 2^{n-1}.
> $$
>
> 2. 而且这个指数上界是**精确紧的（Sharp）**！构造 $n \times n$ **Wilkinson 矩阵**：
>
> $$
> W_n = \begin{pmatrix} 1 & 0 & 0 & \cdots & 0 & 1 \\ -1 & 1 & 0 & \cdots & 0 & 1 \\ -1 & -1 & 1 & \cdots & 0 & 1 \\ \vdots & \vdots & \vdots & \ddots & \vdots & \vdots \\ -1 & -1 & -1 & \cdots & 1 & 1 \\ -1 & -1 & -1 & \cdots & -1 & 1 \end{pmatrix}
> $$
>
>    （主对角全为 $1$、最后一列全为 $1$、严格下三角全为 $-1$、其余全为 $0$）。对 $W_n$ 执行 GEPP 时全程无需任何行交换，且最终上三角矩阵的右下角元素精确达到 $U_{nn} = 2^{n-1}$，从而 $\rho(W_n) = 2^{n-1}$！

> [!tip] 草稿思维（Scratchwork：为什么每步最多翻倍？Wilkinson 怎么故意让它每步都翻倍？）
> * **上界太直观了**：在第 $k$ 步消元，每个新元素都是 $a_{ij}^{(k)} = a_{ij}^{(k-1)} - \ell_{ik} a_{kj}^{(k-1)}$。因为选了部分主元，$|\ell_{ik}| \le 1$！套上三角不等式：
>
> $$
> \bigl|a_{ij}^{(k)}\bigr| \le \bigl|a_{ij}^{(k-1)}\bigr| + 1 \cdot \bigl|a_{kj}^{(k-1)}\bigr| \le 2 \max_{r, c} \bigl|a_{rc}^{(k-1)}\bigr|!
> $$
>
>   每步至多翻 2 倍，一共 $n - 1$ 步，所以至多翻 $2^{n-1}$ 倍！
> * **怎么构造一个“魔鬼矩阵”，让每一步都正好卡着等号翻满 2 倍？**
>   要让减法 $a_{ij} - \ell_{ik} a_{kj}$ 变成**同号相加翻倍**，只要让所有乘数正好是 $\ell_{ik} = -1$（于是减法变加法：`+1 - (-1)*(+1) = 2`！），同时让主元对角线等于 $1$、下方等于 $-1$（因为 $|{-1}| = |1| = 1$，部分选主元平手时不换行！），再在最后一列放一竖排全 $1$ 作为“倍增蓄水池”！第 1 步后最后一列下方全变成 $1 - (-1)\cdot 1 = 2$；第 2 步全变成 $2 - (-1)\cdot 2 = 4$；一路滚雪球滚到第 $n$ 行变成 $2^{n-1}$！

> [!example]- 正式证明（点击展开自测）
> **第 1 部分（证明 $\rho \le 2^{n-1}$）**：
> 记 $M_k := \max_{1 \le i, j \le n} \bigl|a_{ij}^{(k)}\bigr|$（$k = 0, 1, \dots, n-1$），其中 $A^{(0)} = A$（$M_0 > 0$）。
> 在第 $k$ 步（$1 \le k \le n-1$），行交换仅重排矩阵元素而不改变全局最大绝对值 $M_{k-1}$。对换完行后的矩阵记为 $\tilde{A}^{(k-1)}$，由部分选主元规则，对一切 $i > k$ 均有乘数
>
> $$
> \bigl|\ell_{ik}\bigr| = \frac{\bigl|\tilde{a}_{ik}^{(k-1)}\bigr|}{\bigl|\tilde{a}_{kk}^{(k-1)}\bigr|} \le 1.
> $$
>
> 考察更新后的矩阵 $A^{(k)}$：
> * 对前 $k$ 行（$i \le k$），元素不变，故 $\bigl|a_{ij}^{(k)}\bigr| \le M_{k-1} \le 2 M_{k-1}$；
> * 对后 $n - k$ 行（$i > k$）与任意列 $j$，若 $j \le k$ 则 $a_{ij}^{(k)} = 0$；若 $j > k$ 则由三角不等式得
>
> $$
> \bigl|a_{ij}^{(k)}\bigr| = \bigl|\tilde{a}_{ij}^{(k-1)} - \ell_{ik} \tilde{a}_{kj}^{(k-1)}\bigr| \le \bigl|\tilde{a}_{ij}^{(k-1)}\bigr| + \bigl|\ell_{ik}\bigr|\,\bigl|\tilde{a}_{kj}^{(k-1)}\bigr| \le M_{k-1} + 1 \cdot M_{k-1} = 2 M_{k-1}.
> $$
>
> 故对一切 $1 \le k \le n - 1$ 有 $M_k \le 2 M_{k-1}$。递推即得 $M_k \le 2^k M_0 \le 2^{n-1} M_0$，因此 $\rho = \frac{\max_k M_k}{M_0} \le 2^{n-1}$。
>
> **第 2 部分（归纳证明 Wilkinson 矩阵精确达到 $\rho = 2^{n-1}$）**：
> 显然 $\max_{i,j} |(W_n)_{ij}| = 1$。我们对消元步数 $k = 0, 1, \dots, n - 1$ 用数学归纳法证明：执行 GEPP 第 $k$ 步后（约定平手时不换行），$W_n^{(k)}$ 满足：
> 1. 右下角 $(n-k) \times (n-k)$ 子矩阵（行、列从 $k+1$ 到 $n$）与 $W_{n-k}$ 几乎完全一致——对角元全为 $1$、严格下三角全为 $-1$、其余非末列全为 $0$，**唯独最后一列从第 $k+1$ 行到第 $n$ 行的元素全部等于 $2^k$**！
> 2. 第 $k$ 步的最后一列第 $k$ 行元素为 $U_{kn} = 2^{k-1}$（当 $k \ge 1$）。
>
> * **基础情形（$k = 0$）**：$W_n^{(0)} = W_n$，右下角就是整个 $W_n$，最后一列全为 $1 = 2^0$，显然成立。
> * **归纳步骤**：设命题对 $k - 1$ 成立（$1 \le k \le n-1$）。进入第 $k$ 步时，第 $k$ 列从第 $k$ 行到第 $n$ 行依次为 $(1, -1, -1, \dots, -1)^T$。所有元素绝对值皆为 $1$，主元 $w_{kk}^{(k-1)} = 1$ 已取到列最大绝对值，故**无需行交换**，且所有下方乘数为 $\ell_{ik} = -1$（$i = k+1, \dots, n$）。
>   用第 $k$ 行减去 $(-1)$ 倍（即**直接加上第 $k$ 行**！）去更新每一行 $i \in \{k+1, \dots, n\}$：
>   * 在第 $k$ 列：$-1 + 1 = 0$（成功消零）；
>   * 在第 $j$ 列（$k < j < n$）：因为第 $k$ 行在该位置全为 $0$，故这些列的元素**纹丝不动**（严格下三角仍为 $-1$，主对角仍为 $1$，其余仍为 $0$！）；
>   * 在第 $n$ 列（最后一列）：第 $k$ 行为 $2^{k-1}$，第 $i$ 行（$i > k$）原来也是 $2^{k-1}$，相加后立刻变成 $2^{k-1} + 2^{k-1} = 2^k$！同时第 $k$ 行冻结进入 $U$，得 $U_{kn} = 2^{k-1}$。
>
> 归纳完成！取 $k = n - 1$，右下角 $1 \times 1$ 元素即为 $U_{nn} = 2^{n-1}$，故 $\rho(W_n) = 2^{n-1} / 1 = 2^{n-1}$。 $\blacksquare$

> [!warning] 数值线代最大的历史悬案：最坏 $2^{n-1}$，为何全球工程师依然日日信任 GEPP？
> 当 $n = 60$ 时，$2^{59} \approx 5.76 \times 10^{17}$ 直接突破了 `float64` 的 16 位精度天花板——哪怕 $W_{60}$ 本身超级良态（$\kappa_2(W_{60}) \approx 26.8$！），工业界最顶级的 `scipy.linalg.lu` 在纯净的 $W_{60}$ 上也会**彻底算出垃圾解**（相对误差 **119%**！）。
>
> **那为什么几乎所有软件库（LAPACK / NumPy / SciPy / MATLAB）默认依然采用 GEPP，而不是改用耗时高得多的完全选主元（GECP）？**
> Trefethen & Schreiber（1990）揭示了真相：导致指数增长的矩阵在全体 $n \times n$ 矩阵空间中构成一个**极其脆弱、测度几乎为零的针尖孤岛**！正如第 5 节实验 3 亲手验证的那样：只要给 $W_{60}$ 撒上一丁点 $10^{-8}$ 的微弱随机噪声，指数增长链瞬间崩塌，$\rho$ 从 $5.76 \times 10^{17}$ 暴跌至 **$2.0$**！在现实世界与随机矩阵上，GEPP 的增长因子平均只随 $n^{1/2} \sim n^{2/3}$ 缓慢爬升，因此 GEPP 被公认为**“在实践中向后稳定（Backward Stable in Practice）”**！*(如果遇到必须追求绝对最坏情况保证的敏感应用，则可改用无增长风险的 [[la-ch06-s03-gram-schmidt-and-qr-factorization|Householder QR 分解]]！)*

---

### 4.2 扰动放大定理与 Wilkinson 向后稳定性概览

为什么向后误差足够小，就能在良态问题上锁定极高的向前精度？下面这条简洁而锋利的不等式，提前为你架起了直通 [[la-ch12-s02-condition-number-and-backward-stability|第 12.2 节：条件数与扰动理论]] 的桥梁！

> [!abstract] 定理 2.4.5（向后误差到向前误差的基本扰动界 & Wilkinson 定理）
> 1. **（扰动放大定理）** 设可逆方阵 $A \in \mathbb{R}^{n \times n}$ 满足 $Ax = b$（$b \ne 0$），近似解 $\hat{x}$ 满足扰动方程 $(A + \Delta A)\hat{x} = b$。对任意诱导矩阵范数 $\|\cdot\|$（如 $\|\cdot\|_\infty$ 或 $\|\cdot\|_2$），记条件数 $\kappa(A) = \|A\|\|A^{-1}\|$。若 $\kappa(A)\frac{\|\Delta A\|}{\|A\|} < 1$，则相对向前误差受控于：
>
> $$
> \frac{\|\hat{x} - x\|}{\|x\|} \le \frac{\kappa(A)}{1 - \kappa(A)\frac{\|\Delta A\|}{\|A\|}} \cdot \frac{\|\Delta A\|}{\|A\|}.
> $$
>
>    此外，即使不做小扰动假设，也恒有简洁精确的不等式：
>
> $$
> \frac{\|\hat{x} - x\|}{\|\hat{x}\|} \le \kappa(A) \cdot \frac{\|\Delta A\|}{\|A\|}!
> $$
>
> 2. **（Wilkinson 1961 向后稳定性定理）** 在 IEEE-754 浮点算术下，使用部分选主元高斯消元（GEPP）对 $A \in \mathbb{R}^{n \times n}$ 算出的因子 $\hat{L}, \hat{U}$ 满足：
>
> $$
> \hat{L}\hat{U} = PA + \Delta A, \qquad \frac{\|\Delta A\|_\infty}{\|A\|_\infty} \le c_n \cdot \rho \cdot \mathbf{u},
> $$
>
>    其中 $\mathbf{u} = \frac{1}{2}\varepsilon_{\text{mach}}$，系数 $c_n$ 仅为 $n$ 的低次多项式（实际统计表现常呈 $O(\sqrt{n})$）。

> [!tip] 草稿思维（Scratchwork：3 行证出扰动界！）
> 已知两条方程：$Ax = b$ 和 $(A + \Delta A)\hat{x} = b$。把它们相减消掉 $b$！
>
> $$
> A(\hat{x} - x) = -\Delta A \, \hat{x} \implies \hat{x} - x = -A^{-1} (\Delta A) \hat{x}!
> $$
>
> 两边直接取范数，用相容不等式 $\|MN\| \le \|M\|\|N\|$，瞬间出来：
>
> $$
> \|\hat{x} - x\| \le \|A^{-1}\| \|\Delta A\| \|\hat{x}\| = \underbrace{\|A\|\|A^{-1}\|}_{\kappa(A)} \cdot \frac{\|\Delta A\|}{\|A\|} \cdot \|\hat{x}\|!
> $$
>
> 把 $\|\hat{x}\|$ 除到左边，第二条不等式**一秒证完**！再把右边的 $\|\hat{x}\| \le \|x\| + \|\hat{x} - x\|$ 拆开移项，第一条不等式也跟着瓜熟蒂落！

> [!example]- 正式证明（扰动放大定理严格证明，点击展开自测）
> 由 $Ax = b$ 与 $(A + \Delta A)\hat{x} = b$ 两式相减得：
>
> $$
> A\hat{x} - Ax = -\Delta A\,\hat{x} \implies A(\hat{x} - x) = -\Delta A\,\hat{x}.
> $$
>
> 因 $A$ 可逆，左乘 $A^{-1}$ 得 $\hat{x} - x = -A^{-1} \Delta A\,\hat{x}$。对两边取相容向量/诱导矩阵范数：
>
> $$
> \|\hat{x} - x\| = \|A^{-1} \Delta A\,\hat{x}\| \le \|A^{-1}\| \cdot \|\Delta A\| \cdot \|\hat{x}\| = \bigl(\|A\|\|A^{-1}\|\bigr) \frac{\|\Delta A\|}{\|A\|} \|\hat{x}\| = \kappa(A) \frac{\|\Delta A\|}{\|A\|} \|\hat{x}\|.
> $$
>
> （若 $\hat{x} \ne 0$，两边同除以 $\|\hat{x}\|$ 即得第二条不等式 $\frac{\|\hat{x} - x\|}{\|\hat{x}\|} \le \kappa(A) \frac{\|\Delta A\|}{\|A\|}$。）
>
> 为将分母换回 $\|x\|$，记 $\eta := \kappa(A) \frac{\|\Delta A\|}{\|A\|} < 1$，并对上式右端的 $\|\hat{x}\|$ 应用三角不等式 $\|\hat{x}\| = \|x + (\hat{x} - x)\| \le \|x\| + \|\hat{x} - x\|$：
>
> $$
> \|\hat{x} - x\| \le \eta \bigl(\|x\| + \|\hat{x} - x\|\bigr) \implies (1 - \eta)\|\hat{x} - x\| \le \eta \|x\|.
> $$
>
> 因 $1 - \eta > 0$ 且 $x \ne 0$（因为 $b \ne 0$），两边同除以 $(1 - \eta)\|x\|$ 即得：
>
> $$
> \frac{\|\hat{x} - x\|}{\|x\|} \le \frac{\eta}{1 - \eta} = \frac{\kappa(A)}{1 - \kappa(A)\frac{\|\Delta A\|}{\|A\|}} \cdot \frac{\|\Delta A\|}{\|A\|}. \qquad \blacksquare
> $$

*(关于 Wilkinson 定理的细节：在每一步浮点消元 $a_{ij}^{(k)} = \operatorname{fl}(a_{ij}^{(k-1)} - \hat{\ell}_{ik} a_{kj}^{(k-1)})$ 中，每一次舍入产生的局部误差项 $|\delta_{ij}^{(k)}| \le 2\mathbf{u} \max_k |a_{ij}^{(k)}| = 2\mathbf{u} \rho \max |a_{ij}|$ 都能直接累加进矩阵扰动 $\Delta A$ 的 $(i, j)$ 位置！完整逐步追踪详见 [[la-ch12-s02-condition-number-and-backward-stability|第 12.2 节]]。)*

### 三种消元策略工程对比总表

| 策略 | 分解形式 | 乘数上界 | 额外选主元开销 | 理论最坏增长因子 $\rho$ | 现实表现与工业地位 |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **无选主元（Naive GE）** | $A = LU$ | 无界（可爆至 $10^{16}$） | $0$ | $\infty$（可无界爆炸） | **严禁用于一般矩阵！** 仅对对称正定 / 严格对角占优阵安全 |
| **部分选主元（GEPP）** | $PA = LU$ | $|L_{ij}| \le 1$ | $O(n^2)$（几乎免费） | $2^{n-1}$（Wilkinson 阵取等） | **全球工业默认标准**（LAPACK `dgetrf` / `scipy.linalg.lu`），实测 $\rho \sim O(\sqrt{n})$ |
| **完全选主元（GECP）** | $PAQ = LU$ | $|L_{ij}| \le 1$ | $\frac{1}{3} n^3$（昂贵！） | $O\!\left(n^{\frac{1}{2} + \frac{1}{4}\ln n}\right)$（猜想 $\le n$） | 仅用于极端病态检测或求秩，常规稠密求解几乎不用 |

---

## 5. 现实应用与计算建模：无主元崩溃 vs `scipy.linalg.lu` 巅峰对决

下面四组 Python 实验完整覆盖了本节所有核心现象：
1. **实验 1**：复现经典 $2 \times 2$ 小主元炸弹 $\begin{pmatrix} \varepsilon & 1 \\ 1 & 1 \end{pmatrix}$ 在 $\varepsilon = 10^{-8}, 10^{-12}, 10^{-16}, 10^{-17}$ 下的全线崩溃 vs `scipy.linalg.lu` 机器精度级稳如泰山；
2. **实验 2**：把一个完全良态的 $50 \times 50$ 随机矩阵的 $(1, 1)$ 元素改成 $10^{-14}$，对比无主元消元与 GEPP 的增长因子、向前误差与向后残差；
3. **实验 3**：亲自构造 $n = 60$ 的 **Wilkinson 病理矩阵 $W_{60}$**，亲眼目睹 `scipy.linalg.lu`（GEPP）踩中 $2^{59}$ 地雷彻底失真，再对比完全选主元（GECP）和加入 $10^{-8}$ 微扰后的瞬间治愈；
4. **实验 4**：对 200 个随机 $100 \times 100$ 矩阵跑统计检验，揭晓“理论 $2^{99} = 6.34 \times 10^{29}$ vs 实测均值 $5.17$”的震撼反差！

```python
import numpy as np
from scipy.linalg import lu, solve_triangular


def solve_no_pivot(A, b):
    """标准教材版无选主元高斯消元 (float64)，同时记录增长因子 rho。"""
    U = np.array(A, dtype=np.float64, copy=True)
    y = np.array(b, dtype=np.float64, copy=True)
    n = U.shape[0]
    max_init = np.max(np.abs(U))
    max_seen = max_init

    for k in range(n - 1):
        piv = U[k, k]
        for i in range(k + 1, n):
            mult = U[i, k] / piv
            U[i, k:] -= mult * U[k, k:]
            y[i] -= mult * y[k]
        max_seen = max(max_seen, np.max(np.abs(U)))

    x = np.zeros(n, dtype=np.float64)
    for i in range(n - 1, -1, -1):
        x[i] = (y[i] - np.dot(U[i, i + 1:], x[i + 1:])) / U[i, i]
    return x, max_seen / max_init


def solve_gepp(A, b):
    """工业标准：基于 scipy.linalg.lu 的部分选主元 (GEPP) 求解，返回解与增长因子 rho_U。"""
    P, L, U = lu(A)  # A = P @ L @ U => P.T @ A = L @ U
    y = solve_triangular(L, P.T @ b, lower=True, unit_diagonal=True)
    x = solve_triangular(U, y, lower=False)
    rho_u = np.max(np.abs(U)) / np.max(np.abs(A))
    return x, rho_u


def solve_gecp(A, b):
    """教学版完全选主元 (GECP)：每步扫描整个右下子阵寻找最大主元，返回解与增长因子。"""
    U = np.array(A, dtype=np.float64, copy=True)
    y = np.array(b, dtype=np.float64, copy=True)
    n = U.shape[0]
    col_perm = np.arange(n)
    max_init = np.max(np.abs(U))
    max_seen = max_init

    for k in range(n - 1):
        sub = np.abs(U[k:, k:])
        di, dj = np.unravel_index(np.argmax(sub), sub.shape)
        piv_r, piv_c = k + di, k + dj
        if piv_r != k:
            U[[k, piv_r], :] = U[[piv_r, k], :]
            y[[k, piv_r]] = y[[piv_r, k]]
        if piv_c != k:
            U[:, [k, piv_c]] = U[:, [piv_c, k]]
            col_perm[[k, piv_c]] = col_perm[[piv_c, k]]
        for i in range(k + 1, n):
            mult = U[i, k] / U[k, k]
            U[i, k:] -= mult * U[k, k:]
            y[i] -= mult * y[k]
        max_seen = max(max_seen, np.max(np.abs(U)))

    z = np.zeros(n, dtype=np.float64)
    for i in range(n - 1, -1, -1):
        z[i] = (y[i] - np.dot(U[i, i + 1:], z[i + 1:])) / U[i, i]
    x = np.zeros(n, dtype=np.float64)
    x[col_perm] = z
    return x, max_seen / max_init


# =========================================================
# 实验 1：经典 2x2 小主元反例 [[eps, 1], [1, 1]] x = [1, 2]^T
# =========================================================
print("=== 实验 1：经典 2x2 小主元反例 [[eps, 1], [1, 1]] x = [1, 2]^T ===")
for eps in [1e-8, 1e-12, 1e-16, 1e-17]:
    A2 = np.array([[eps, 1.0], [1.0, 1.0]], dtype=np.float64)
    b2 = np.array([1.0, 2.0], dtype=np.float64)
    x_exact = np.array([1.0 / (1.0 - eps), (1.0 - 2.0 * eps) / (1.0 - eps)])
    x_np, rho_np = solve_no_pivot(A2, b2)
    x_pp, rho_pp = solve_gepp(A2, b2)
    err_np = np.linalg.norm(x_np - x_exact, np.inf) / np.linalg.norm(x_exact, np.inf)
    err_pp = np.linalg.norm(x_pp - x_exact, np.inf) / np.linalg.norm(x_exact, np.inf)
    print(
        f"eps={eps:.0e} (kappa_2={np.linalg.cond(A2):.2f}) | "
        f"无主元: x1={x_np[0]:.6f}, rel_err={err_np:.2e}, rho={rho_np:.1e} | "
        f"GEPP: x1={x_pp[0]:.6f}, rel_err={err_pp:.2e}, rho={rho_pp:.1f}"
    )

# =========================================================
# 实验 2：50x50 良态但含小对角元的矩阵 —— 无主元 vs GEPP 天壤之别
# =========================================================
rng = np.random.default_rng(123)
n_med = 50
A_med = rng.standard_normal((n_med, n_med))
A_med[0, 0] = 1e-14
x_true_med = rng.standard_normal(n_med)
b_med = A_med @ x_true_med

x_med_np, rho_med_np = solve_no_pivot(A_med, b_med)
x_med_pp, rho_med_pp = solve_gepp(A_med, b_med)
err_med_np = np.linalg.norm(x_med_np - x_true_med) / np.linalg.norm(x_true_med)
err_med_pp = np.linalg.norm(x_med_pp - x_true_med) / np.linalg.norm(x_true_med)
res_med_np = np.linalg.norm(b_med - A_med @ x_med_np) / (np.linalg.norm(A_med) * np.linalg.norm(x_med_np))
res_med_pp = np.linalg.norm(b_med - A_med @ x_med_pp) / (np.linalg.norm(A_med) * np.linalg.norm(x_med_pp))

print(f"\n=== 实验 2：{n_med}x{n_med} 良态矩阵 (仅 A[0,0]=1e-14, kappa_2={np.linalg.cond(A_med):.1f}) ===")
print(f"无主元消元 : 增长因子 rho = {rho_med_np:9.2e} | 向前相对误差 = {err_med_np:.2e} | 相对残差 = {res_med_np:.2e}")
print(f"部分选主元 : 增长因子 rho = {rho_med_pp:9.2f} | 向前相对误差 = {err_med_pp:.2e} | 相对残差 = {res_med_pp:.2e}")

# =========================================================
# 实验 3：Wilkinson 病理矩阵 (n=60) —— GEPP 唯一已知的阿喀琉斯之踵！
# =========================================================
def wilkinson_matrix(n):
    W = np.eye(n)
    W[np.tril_indices(n, -1)] = -1.0
    W[:, -1] = 1.0
    return W

n_w = 60
W = wilkinson_matrix(n_w)
x_true_w = rng.standard_normal(n_w)
b_w = W @ x_true_w

x_w_pp, rho_w_pp = solve_gepp(W, b_w)
x_w_cp, rho_w_cp = solve_gecp(W, b_w)

W_pert = W + 1e-8 * rng.standard_normal((n_w, n_w))
b_w_pert = W_pert @ x_true_w
x_wp_pp, rho_wp_pp = solve_gepp(W_pert, b_w_pert)

print(f"\n=== 实验 3：n={n_w} Wilkinson 病理矩阵 (kappa_2={np.linalg.cond(W):.1f}) ===")
print(f"GEPP (纯净 W_{n_w})         : rho = {rho_w_pp:.3e} (理论 2^59={2**59:.3e}) | 向前相对误差 = {np.linalg.norm(x_w_pp - x_true_w)/np.linalg.norm(x_true_w):.2e}")
print(f"GECP 完全选主元 (纯净 W_{n_w}) : rho = {rho_w_cp:.3f}                    | 向前相对误差 = {np.linalg.norm(x_w_cp - x_true_w)/np.linalg.norm(x_true_w):.2e}")
print(f"GEPP (加 1e-8 微扰后)     : rho = {rho_wp_pp:.3f}                    | 向前相对误差 = {np.linalg.norm(x_wp_pp - x_true_w)/np.linalg.norm(x_true_w):.2e}")

# =========================================================
# 实验 4：200 次随机 100x100 矩阵统计 —— 为什么工业界敢放心用 GEPP？
# =========================================================
rhos, b_errs = [], []
n_stat = 100
for _ in range(200):
    R = rng.standard_normal((n_stat, n_stat))
    xt = rng.standard_normal(n_stat)
    br = R @ xt
    xh, rho = solve_gepp(R, br)
    rhos.append(rho)
    berr = np.linalg.norm(br - R @ xh, np.inf) / (
        np.linalg.norm(R, np.inf) * np.linalg.norm(xh, np.inf)
    )
    b_errs.append(berr)

print(f"\n=== 实验 4：200 个 {n_stat}x{n_stat} 随机矩阵的 GEPP 统计表现 ===")
print(f"理论最坏增长因子 2^99    = {2**99:.2e}")
print(f"实测增长因子均值 / 最大值 = {np.mean(rhos):.2f} / {np.max(rhos):.2f}")
print(f"实测最大相对向后残差      = {np.max(b_errs):.2e}  (紧贴机器精度 2.22e-16！)")
```

**实测输出解读**：
```text
=== 实验 1：经典 2x2 小主元反例 [[eps, 1], [1, 1]] x = [1, 2]^T ===
eps=1e-08 (kappa_2=2.62) | 无主元: x1=1.000000, rel_err=4.98e-09, rho=1.0e+08 | GEPP: x1=1.000000, rel_err=2.22e-16, rho=1.0
eps=1e-12 (kappa_2=2.62) | 无主元: x1=0.999978, rel_err=2.21e-05, rho=1.0e+12 | GEPP: x1=1.000000, rel_err=0.00e+00, rho=1.0
eps=1e-16 (kappa_2=2.62) | 无主元: x1=2.220446, rel_err=1.22e+00, rho=1.0e+16 | GEPP: x1=1.000000, rel_err=2.22e-16, rho=1.0
eps=1e-17 (kappa_2=2.62) | 无主元: x1=0.000000, rel_err=1.00e+00, rho=1.0e+17 | GEPP: x1=1.000000, rel_err=0.00e+00, rho=1.0

=== 实验 2：50x50 良态矩阵 (仅 A[0,0]=1e-14, kappa_2=162.4) ===
无主元消元 : 增长因子 rho =  1.64e+14 | 向前相对误差 = 2.73e-01 | 相对残差 = 1.89e-03
部分选主元 : 增长因子 rho =      3.62 | 向前相对误差 = 1.62e-14 | 相对残差 = 9.09e-17

=== 实验 3：n=60 Wilkinson 病理矩阵 (kappa_2=26.8) ===
GEPP (纯净 W_60)         : rho = 5.765e+17 (理论 2^59=5.765e+17) | 向前相对误差 = 1.19e+00
GECP 完全选主元 (纯净 W_60) : rho = 2.000                    | 向前相对误差 = 5.88e-16
GEPP (加 1e-8 微扰后)     : rho = 2.000                    | 向前相对误差 = 1.42e-15

=== 实验 4：200 个 100x100 随机矩阵的 GEPP 统计表现 ===
理论最坏增长因子 2^99    = 6.34e+29
实测增长因子均值 / 最大值 = 5.17 / 9.18
实测最大相对向后残差      = 3.29e-16  (紧贴机器精度 2.22e-16！)
```

> [!important] 四组实测结果背后的数值科学真谛！
> 1. **实验 1**：$\kappa_2 = 2.62$ 的模范 $2 \times 2$ 矩阵，随着 $\varepsilon$ 从 $10^{-8}$ 跌到 $10^{-17}$，无主元消元的相对误差同步呈反比狂飙（$4.98 \times 10^{-9} \to 2.21 \times 10^{-5} \to \mathbf{122\%} \to \mathbf{100\%}$），连 1 位有效数字都没保住；而 `scipy.linalg.lu`（GEPP）全程增长因子 $\rho = 1.0$、精度死守 `0` 到 `2.22e-16`！
> 2. **实验 2**：只把 $50 \times 50$ 良态矩阵的左上角一个元素改成 $10^{-14}$，无主元消元的增长因子就飙到 `1.64e+14`、向前误差恶化至 **`27.3%`**，且相对残差高达 `1.89e-03`（证明它连**向后稳定**都不是！）；而 GEPP 的增长因子仅 `3.62`，相对残差低至 `9.09e-17`，向前误差 `1.62e-14`——精准贴合 $\kappa_2(A) \cdot \varepsilon_{\text{mach}} \approx 162.4 \times 2.22 \times 10^{-16} \approx 3.6 \times 10^{-14}$！
> 3. **实验 3**：我们亲手造出了击败工业界 `scipy.linalg.lu` 的“数学大杀器” $W_{60}$——实测 $\rho = 5.765 \times 10^{17}$ 精准吻合理论值 $2^{59}$，向前误差飙到 **`119%`**！然而换成完全选主元（GECP）或者仅仅往 $W_{60}$ 里掺一丁点 `1e-8` 的随机微扰，$\rho$ 立刻跌回 **`2.000`**，误差暴降至 `10^{-15}`！
> 4. **实验 4**：200 个 $100 \times 100$ 随机矩阵中，理论最坏上界是天文数字 $2^{99} \approx 6.34 \times 10^{29}$，实测最大增长因子却只有 **`9.18`**，最大相对向后残差仅仅 **`3.29e-16`**！这就是为什么 GEPP 成为整个科学计算界无可撼动的王者！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（模拟 3 位有效数字浮点计算机！）** 设有一台古老的袖珍计算器，每次加减乘除后只保留 **3 位十进制有效数字**（四舍五入），用来解方程组

$$
\begin{pmatrix} 0.001 & 1.00 \\ 1.00 & 1.00 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1.00 \\ 2.00 \end{pmatrix}.
$$

   * (a) 不做行交换，严格按每一步运算后舍入到 3 位有效数字，手算得出 $\hat{x}_1, \hat{x}_2$，并计算它与真解 $(1.001\dots, 0.999\dots)^T$ 的相对误差；
   * (b) 先做部分选主元（交换两行），再按同样 3 位有效数字舍入规则手算 $\hat{x}_1, \hat{x}_2$，体会天地之别！
   > [!tip]- 思路提示
   > (a) 乘数 $\ell_{21} = 1000$，$u_{22} = \operatorname{fl}(1.00 - 1000) = -1000$（3 位有效数字吃掉了 $1.00$！），$y_2 = \operatorname{fl}(2.00 - 1000) = -1000$，算出 $\hat{x}_2 = 1.00$，$\hat{x}_1 = (1.00 - 1.00)/0.001 = 0.00$！

2. **（行缩放陷阱：缩放部分选主元 / Scaled Partial Pivoting！）** 考虑把经典 $2 \times 2$ 矩阵的第一行整体乘以 $10^{16}$（方程组的解集当然一丝不变！）：

$$
\tilde{A} = \begin{pmatrix} 1 & 10^{16} \\ 1 & 1 \end{pmatrix}, \qquad \tilde{b} = \begin{pmatrix} 10^{16} \\ 2 \end{pmatrix}.
$$

   请问：直接对 $\tilde{A}$ 应用标准部分选主元（GEPP）时，第 1 列两个候选主元都是 $1$——如果不换行，会发生什么可怕的事情？如果先按每行的最大元素把各行均衡缩放（即**带缩放的部分选主元 Scaled Partial Pivoting**：比较 $|a_{ik}| / \max_j |a_{ij}|$），结果又会怎样？
   > [!tip]- 思路提示
   > 第 1 行的行最大元是 $10^{16}$，所以相对主元尺寸只有 $1 / 10^{16} = 10^{-16}$；第 2 行的相对主元尺寸是 $1 / 1 = 1$！所以行单位量纲严重悬殊（比如一个方程用毫米、另一个方程用光年！）会直接骗过未经缩放的 GEPP——物理建模时先做**无量纲化 / 行列均衡（Equilibration）**至关重要！

### B. 严格证明

3. **（什么矩阵天生不需要选主元？严格对角占优矩阵的稳定奇迹！）** 称方阵 $A \in \mathbb{R}^{n \times n}$ 为**严格列对角占优（Strictly Column Diagonally Dominant）**，如果对每一列 $j = 1, \dots, n$ 都有

$$
|a_{jj}| > \sum_{i \ne j} |a_{ij}|.
$$

   * (a) 证明：对 $A$ 执行第 1 步高斯消元时，主元 $a_{11}$ 自动是第 1 列绝对值最大者（无需行交换），所有乘数满足 $|\ell_{i1}| < 1$，并且**第 1 步消元后剩下的 $(n-1) \times (n-1)$ 舒尔补子矩阵依然保持严格列对角占优！**
   * (b) 由此用归纳法证明：任何严格列对角占优矩阵不仅必然可逆且存在唯一无行交换 $A = LU$，而且**无选主元高斯消元与 GEPP 路径完全一致，且增长因子严格有界 $\rho \le 2$**！
   > [!tip]- 思路提示
   > 对第 1 步后的右下角 $(n-1) \times (n-1)$ 子阵 $S$（元素 $s_{ij} = a_{ij} - \frac{a_{i1}}{a_{11}} a_{1j}$，$i, j \ge 2$），用三角不等式把第 $j$ 列非对角元素绝对值加起来：
>
> $$
> \sum_{i \ge 2,\, i \ne j} |s_{ij}| \le \sum_{i \ge 2,\, i \ne j} |a_{ij}| + \frac{|a_{1j}|}{|a_{11}|} \sum_{i \ge 2,\, i \ne j} |a_{i1}| = \sum_{i \ge 2,\, i \ne j} |a_{ij}| + \frac{|a_{1j}|}{|a_{11}|}\left(\sum_{i \ge 2}|a_{i1}| - |a_{j1}|\right)!
> $$
>
   > 再利用第 1 列严格对角占优 $\sum_{i \ge 2} |a_{i1}| < |a_{11}|$ 和第 $j$ 列严格对角占优，立刻得出 $|s_{jj}| > \sum_{i \ge 2, i \ne j} |s_{ij}|$！

4. **（残差小不代表解就准，但它精准等价于向后误差小！）** 设 $Ax = b$，近似解 $\hat{x} \ne 0$ 的残差为 $r = b - A\hat{x}$。
   * (a) 构造显式的秩一矩阵扰动 $\Delta A = \dfrac{r \hat{x}^T}{\|\hat{x}\|_2^2}$，验证 $(A + \Delta A)\hat{x} = b$ 精确成立！
   * (b) 计算该扰动的 2-范数相对大小 $\dfrac{\|\Delta A\|_2}{\|A\|_2}$，证明：

$$
\min_{(A + \Delta A)\hat{x} = b} \frac{\|\Delta A\|_2}{\|A\|_2} = \frac{\|r\|_2}{\|A\|_2 \|\hat{x}\|_2}!
$$

   *(这就是著名的 **Rigal-Gaches 定理**：相对残差 $\frac{\|b - A\hat{x}\|_2}{\|A\|_2 \|\hat{x}\|_2}$ 恰好等于**最优相对向后误差**！所以实验 4 里测到相对残差 $3.29 \times 10^{-16}$，就是 GEPP 向后稳定性的铁证！)*
   > [!tip]- 思路提示
   > (b) 上界由 (a) 的显式秩一矩阵直接给出（因为 $\|r \hat{x}^T\|_2 = \|r\|_2 \|\hat{x}\|_2$）；下界只需注意到任何满足 $(A + \Delta A)\hat{x} = b$ 的 $\Delta A$ 都满足 $\Delta A \hat{x} = r \implies \|r\|_2 \le \|\Delta A\|_2 \|\hat{x}\|_2$！两行锁定精确等号！

5. **（向后稳定算法的极限：病态矩阵 Hilbert 阵）** 查阅预备知识里的 Hilbert 矩阵 $H_n$（元素 $H_{ij} = \frac{1}{i + j - 1}$），已知 $n = 12$ 时其条件数高达 $\kappa_2(H_{12}) \approx 1.7 \times 10^{16}$。根据定理 2.4.5，解释为什么即使 GEPP 在 $H_{12}$ 上达到完美的机器精度级向后误差 $\sim 10^{-16}$，算出来的解 $\hat{x}$ 却依然几乎没有任何一位有效数字是准的？

### C. Python 建模实验

6. **Hilbert 病态曲线 & Trefethen 增长因子标度律探索**：
   * (a) 对 $n = 2, 4, 6, 8, 10, 12, 14$ 构造 $n \times n$ Hilbert 矩阵 $H_n$，设真解 $x_{\text{true}} = \mathbf{1}_n$，$b = H_n x_{\text{true}}$，调用 `scipy.linalg.solve` 求解 $\hat{x}$。逐一打印 $n$、$\kappa_2(H_n)$、相对向后残差 $\frac{\|b - H_n\hat{x}\|_2}{\|H_n\|_2\|\hat{x}\|_2}$ 以及相对向前误差 $\frac{\|\hat{x} - x_{\text{true}}\|_2}{\|x_{\text{true}}\|_2}$——亲眼见证**相对残差全程死守 $10^{-16}$（算法完美无瑕），但向前误差却随着 $\kappa_2(H_n)$ 一路狂飙突破 $100\%$（问题病入膏肓）**！
   * (b) 对维度 $n \in \{25, 50, 100, 200, 400\}$，各抽取 50 个随机标准正态矩阵，记录 GEPP 平均增长因子 $\bar{\rho}(n)$，在双对数坐标下拟合斜率 $\alpha$（检验 $\bar{\rho}(n) \propto n^\alpha$ 是否落在 Trefethen & Schreiber 预测的 $\alpha \approx 0.5 \sim 0.67$ 区间！）。

---

## 下节预告

恭喜你彻底征服了第 2 章！从《九章算术》的算筹消元、RREF 唯一性、$PA = LU$ 的复杂度奇迹、分块舒尔补，一直到 IEEE-754 浮点数里的选主元与向后稳定性——你现在已经拥有了工业级驾驭线性方程组 $Ax = b$ 的全套武器。

从下一章 [[la-ch03-s01-abstract-vector-spaces-and-subspaces|第 3.1 节：抽象向量空间公理与子空间]] 开始，我们将拉起视角，从“具体解方程”跃升到**抽象向量空间、基与维数、以及 Gilbert Strang 著名的四个基本子空间**——不仅 $\mathbb{R}^n$ 里的箭头是向量，多项式、连续函数 $C([a, b])$、甚至微分方程的解集合，都将在这座宏伟的公理化殿堂里大一统！
