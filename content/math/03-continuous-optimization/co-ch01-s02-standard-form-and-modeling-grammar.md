---
title: "1.2 标准型与建模语法"
book: continuous-optimization
part: "Part I"
chapter: "01"
section: "02"
type: section
mastery: todo
aliases:
  - "Standard Form LP"
  - "线性规划标准型"
  - "Slack and Surplus Variables"
  - "Free Variable Splitting"
prerequisites:
  - "[[co-ch01-s01-history-fermat-kantorovich-dantzig]]"
  - "[[la-ch01-s03-matrix-multiplication-four-views]]"
  - "[[la-ch03-s02-independence-span-and-basis]]"
bridges:
  - "[[co-ch01-s03-nonlinear-to-linear-tricks]]"
  - "[[co-ch02-s02-extreme-points-vertices-and-bfs]]"
  - "[[co-ch03-s02-simplex-tableau-and-pivoting]]"
  - "[[co-ch04-s01-deriving-the-dual-and-economics]]"
tags:
  - math/continuous-optimization
  - math/linear-programming
  - math/modeling
updated: 2026-12-11
---

# 第 1 章 第 2 节：线性规划的标准型与建模语法（Standard Form and Modeling Grammar）

> [!quote] Dimitris Bertsimas & John N. Tsitsiklis，《Introduction to Linear Optimization》
> “每一种一般线性规划问题，都可以通过简单的代数重写，等价地归约到唯一干净的标准型——这使得我们只需为一种形式设计定理与算法，便足以统治整个线性规划世界。”

---

## 1. 历史与现实引子：为什么求解器需要一套“中间表示（IR）”？

走进任何一家企业的运筹与算法团队，你看到的线性规划模型总是千奇百怪：
* 财务部要**最大化**利润，而物流部要**最小化**运费；
* 工厂产能约束是 $\le$，营养或客户服务水平要求是 $\ge$，物料和资金流守恒必须是严格的 $=$；
* 生产量要求非负（$x_j \ge 0$），股票净头寸或温度偏差可正可负（自由变量 $x_j \in \mathbb{R}$），而某些设备开机负荷必须在区间 $[l_j, u_j]$ 之间运行。

如果在设计单纯形法、内点法或证明强对偶定理时，每一次都要对“最大化/最小化”、“$\le / \ge / =$”、“有界/无界/自由变量”分出几十种排列组合来分类讨论，整个理论和代码工程都会立刻陷入灾难。

现代优化求解器（如 HiGHS、Gurobi、Clp）和计算机编译器采用了完全相同的智慧：**前端支持丰富的建模语法，中端经过一套无损的等价变换（Canonicalization），把一切一般线性规划统一“编译”成极简的矩阵标准型**，再交给后端算法引擎全力求解！本节将建立这套“优化编译器”的全部规则，并给出严格的等价性证明。

---

## 2. 背景补给站：矩阵向量记号、线性函数与仿射函数

> [!info]- 背景补给（线性代数速查）：读懂矩阵型 LP 的 4 个关键区分
> 1. **列向量与内积**：本书约定所有向量 $x, c \in \mathbb{R}^n$、$b \in \mathbb{R}^m$ 默认为**列向量**；行向量显式写为转置 $a_i^T$。因此 $c^T x = \sum_{j=1}^n c_j x_j$。
> 2. **矩阵-向量乘法的双重视角**（详参 [[la-ch01-s03-matrix-multiplication-four-views|《线性代数》第 1.3 节]]）：设 $A \in \mathbb{R}^{m \times n}$，按行拆为 $a_1^T, \dots, a_m^T$，按列拆为 $A_1, \dots, A_n \in \mathbb{R}^m$：
>    * **行视角（约束视角）**：$Ax = b$ 表示 $m$ 条并行的线性方程 $a_i^T x = b_i$（$i = 1, \dots, m$）。
>    * **列视角（活动组合视角）**：$Ax = \sum_{j=1}^n x_j A_j = b$，即把右端需求向量 $b$ 写成 $n$ 项生产活动（列向量 $A_j$）的非负线性组合！这是理解 [[co-ch02-s02-extreme-points-vertices-and-bfs|基本可行解]] 和 [[co-ch03-s01-simplex-geometry-and-reduced-costs|单纯形法换基]] 的黄金视角。
> 3. **线性函数（Linear）vs 仿射函数（Affine）**：
>    * 函数 $f: \mathbb{R}^n \to \mathbb{R}$ 称为**线性的**，当且仅当满足齐次性与可加性：$f(\alpha x + \beta y) = \alpha f(x) + \beta f(y)$，这等价于存在唯一 $c \in \mathbb{R}^n$ 使 $f(x) = c^T x$（注意必有 $f(0) = 0$）。
>    * 函数 $f(x) = c^T x + d_0$（带常数偏移 $d_0 \in \mathbb{R}$）严格来说是**仿射函数**（线性函数 + 常数）。由于加常数 $d_0$ 绝不改变任何点的大小排序，在线性规划目标中常把 $d_0$ 剥离出来，最后再加回最优值。
> 4. **逐分量不等式**：$u \le v$ 表示对所有下标 $i$ 都有 $u_i \le v_i$；$x \ge 0$ 表示向量 $x$ 落在**非负象限（Nonnegative Orthant）** $\mathbb{R}^n_+ = \{x \in \mathbb{R}^n : x_j \ge 0, \; \forall j\}$ 中。

---

## 3. 核心定义与标准型建模语法

### 3.1 线性规划的两种核心规范形式

> [!abstract] 定义 1.2.1（标准等式型 vs 不等式型线性规划）
> 给定目标系数向量 $c \in \mathbb{R}^n$、约束矩阵 $A \in \mathbb{R}^{m \times n}$ 与右端项向量 $b \in \mathbb{R}^m$：
> 1. **标准等式型（Standard Form LP）**——单纯形法、基本可行解与内点法理论的统一语言：
>    $$\begin{aligned}
>    \min_{x \in \mathbb{R}^n} \quad & c^T x \\
>    \text{s.t.} \quad & Ax = b, \\
>    & x \ge 0.
>    \end{aligned}$$
>    *(工程惯例：通常额外要求 $b \ge 0$；若某行 $b_i < 0$，将整行方程两边同乘 $-1$ 即可。)*
> 2. **不等式型（Inequality / Canonical Form LP）**——多面体几何、半空间交集与对称对偶的常用语言：
>
> $$
> \min \; c^T x \quad \text{s.t.} \quad Ax \ge b \quad (\text{或带 } x \ge 0), \qquad \text{以及资源分配型 } \max \; c^T x \quad \text{s.t.} \quad Ax \le b, \; x \ge 0.
> $$

> [!note] 避坑提示：不同教材与求解器的术语差异
> * **Bertsimas & Tsitsiklis**（本书采用）与 **Boyd & Vandenberghe** 把 $\min c^T x \;\text{s.t.}\; Ax = b, \; x \ge 0$ 称为 **Standard Form（标准型）**；而部分早期运筹教材把 $\max c^T x \;\text{s.t.}\; Ax \le b, \; x \ge 0$ 称为标准型。阅读文献时不要背名称，**直接看它的数学方程**！
> * 在 Python 的 `scipy.optimize.linprog(c, A_ub, b_ub, A_eq, b_eq, bounds)` 中，求解器接收**最小化**目标 `c^T x`，同时支持 $\le$ 不等式 `A_ub @ x <= b_ub`、等式 `A_eq @ x == b_eq` 以及逐变量上下界 `bounds=[(l_j, u_j), ...]`，内部再自动编译进 HiGHS 的标准型数据结构。

---

### 3.2 一般 LP 转标准等式型的“五件套”语法总表

任何含任意方向目标、任意混合约束和任意变量上下界的一般线性规划，只需按顺序套用下面 **5 条机械变换规则**，即可精确化为标准等式型：

| 原模型成分 | 标准型等价改写 | 新增变量 / 说明 |
| :--- | :--- | :--- |
| **1. 最大化目标** $\max \; (c^T x + d_0)$ | 改为 $\min \; (-c^T x)$ | 求得最优值 $p_{\text{std}}^*$ 后，原最优值 $= -p_{\text{std}}^* + d_0$ |
| **2. 小于等于约束** $a_i^T x \le b_i$ | $a_i^T x + s_i = b_i, \;\; s_i \ge 0$ | $s_i$ 称为**松弛变量（Slack Variable）**，目标系数为 $0$，物理意义是“未用完的资源余量” |
| **3. 大于等于约束** $a_i^T x \ge b_i$ | $a_i^T x - e_i = b_i, \;\; e_i \ge 0$ | $e_i$ 称为**剩余变量（Surplus Variable）**，目标系数为 $0$，物理意义是“超过最低门槛的富余量” |
| **4. 自由变量与非正变量**<br/>• 自由变量 $x_j \in \mathbb{R}$<br/>• 非正变量 $x_j \le 0$（或 $x_j \le u_j$） | <br/>• 令 $x_j = x_j^+ - x_j^-, \;\; x_j^+, x_j^- \ge 0$<br/>• 令 $x_j = -x_j'$（或 $x_j = u_j - x_j'$），$x_j' \ge 0$ | 把自由变量拆成正部与负部之差；在目标和所有约束中用 $(x_j^+ - x_j^-)$ 替换 $x_j$ |
| **5. 下界平移与盒式上下界**<br/>• $x_j \ge l_j$<br/>• $l_j \le x_j \le u_j$ | <br/>• 令 $\tilde{x}_j = x_j - l_j \ge 0$（即 $x_j = \tilde{x}_j + l_j$）<br/>• 额外增加等式 $\tilde{x}_j + s_j^{\text{ub}} = u_j - l_j, \; s_j^{\text{ub}} \ge 0$ | 所有常数项 $l_j$ 移到约束右端并记录目标常数偏移；最后将 $b_i < 0$ 的行整行乘 $-1$ |

> [!tip] 工业工程注记：为什么真正的大求解器不把 $l_j \le x_j \le u_j$ 全部展开成新行？
> 假如模型有 $100{,}000$ 个带盒式上下界的变量，如果全按规则 5 变成 $100{,}000$ 条显式等式，约束矩阵行数会瞬间暴涨！因此**理论上**我们把盒式界并入 $Ax = b$ 以保持数学极简，而**工业代码**（如 HiGHS 的有界单纯形法）会在迭代换基时直接记录变量是卡在下界 $l_j$ 还是卡在上界 $u_j$，零额外行数！两者在数学上完全等价。

### 3.3 手动走一遍：把一个“全要素混合 LP”编译成标准型
考虑下面这个一口气集齐了**最大化、$\le/\ge/=$、负右端项、双边有限界、自由变量、非零下界、非正变量**的混合线性规划（本节第 5 部分的 Python 代码将原样验证它！）：
$$\begin{aligned}
\max \quad & z = 3x_1 - 2x_2 + 4x_3 - x_4 \\
\text{s.t.} \quad & x_1 - x_2 + x_3 + x_4 \le 8, \\
& 2x_1 + x_2 + x_3 \ge 2, \\
& x_1 - 2x_3 + x_4 = -3, \\
& -2 \le x_1 \le 5, \quad x_2 \in \mathbb{R}, \quad x_3 \ge 1, \quad x_4 \le 0.
\end{aligned}$$

按五件套逐步重写：
1. **变量代换**：
   * $x_1 = \tilde{x}_1 - 2$（$\tilde{x}_1 \ge 0$），且由 $x_1 \le 5$ 得新等式 $\tilde{x}_1 + s_{\text{ub},1} = 7$（$s_{\text{ub},1} \ge 0$）；
   * $x_2 = x_2^+ - x_2^-$（$x_2^+, x_2^- \ge 0$）；
   * $x_3 = \tilde{x}_3 + 1$（$\tilde{x}_3 \ge 0$）；
   * $x_4 = -x_4'$（$x_4' \ge 0$）。
2. **目标翻转并代入**：

$$
\min \; (-z) = -3(\tilde{x}_1 - 2) + 2(x_2^+ - x_2^-) - 4(\tilde{x}_3 + 1) - x_4' = (-3\tilde{x}_1 + 2x_2^+ - 2x_2^- - 4\tilde{x}_3 - x_4') + 2.
$$

   常数偏移 $d_{\text{shift}} = 2$，求解最小化部分得 $p_{\text{std}}^*$ 后，原最大利润为 $z^* = -(p_{\text{std}}^* + 2)$。
3. **三条原约束代入并补松弛/剩余变量**：
   * 约束 1（$\le$）：$(\tilde{x}_1 - 2) - (x_2^+ - x_2^-) + (\tilde{x}_3 + 1) - x_4' + s_1 = 8 \implies \tilde{x}_1 - x_2^+ + x_2^- + \tilde{x}_3 - x_4' + s_1 = 9$；
   * 约束 2（$\ge$）：$2(\tilde{x}_1 - 2) + (x_2^+ - x_2^-) + (\tilde{x}_3 + 1) - e_2 = 2 \implies 2\tilde{x}_1 + x_2^+ - x_2^- + \tilde{x}_3 - e_2 = 5$；
   * 约束 3（$=$）：$(\tilde{x}_1 - 2) - 2(\tilde{x}_3 + 1) - x_4' = -3 \implies \tilde{x}_1 - 2\tilde{x}_3 - x_4' = 1$（右端刚好变正！）；
   * 上界约束 4：$\tilde{x}_1 + s_{\text{ub},1} = 7$。

至此，一个杂乱无章的 4 变量混合模型被完美编译成了一个 $4 \times 8$、右端全正、全等式、全非负的标准型线性规划！

---

## 4. 核心定理与严格证明：等价性与自由变量拆分之谜

很多教材把标准型变换当成“显然的代数游戏”一笔带过，但数学的严谨在于追问两个关键问题：
1. **什么叫两个变量维数都不同的优化问题“等价”？**（原问题 4 维，标准型 8 维，怎么严格定义并证明等价？）
2. **把自由变量拆成 $x_j = x_j^+ - x_j^-$ 时，同一数值 $x_j = -8$ 可以写成 $(0, 8)$，也可以写成 $(100, 108)$——求解器会不会给出荒谬的 $x_j^+ = 100, x_j^- = 108$？为什么最优基解永远保证两者至少一个为零？**

### 4.1 优化问题等价的严格定义与标准型等价定理

> [!abstract] 定义 1.2.2（优化问题的等价性）
> 称最小化问题 $(P_1): \min_{x \in \mathcal{F}_1} f_1(x)$ 与 $(P_2): \min_{z \in \mathcal{F}_2} f_2(z)$ **等价**，若存在映射 $\phi: \mathcal{F}_2 \to \mathcal{F}_1$ 与常量 $d_0 \in \mathbb{R}$ 满足：
> 1. **满射与保值性**：对任意 $z \in \mathcal{F}_2$，都有 $\phi(z) \in \mathcal{F}_1$ 且 $f_1(\phi(z)) = f_2(z) + d_0$；反之，对任意 $x \in \mathcal{F}_1$，至少存在一个 $z \in \mathcal{F}_2$ 使 $\phi(z) = x$（从而 $f_2(z) = f_1(x) - d_0$）。
>
> *(直接推论：$\mathcal{F}_1 = \emptyset \iff \mathcal{F}_2 = \emptyset$；$(P_1)$ 无界 $\iff$ $(P_2)$ 无界；$z^*$ 是 $(P_2)$ 的最优解 $\implies \phi(z^*)$ 是 $(P_1)$ 的最优解，且 $\inf_{\mathcal{F}_1} f_1 = \inf_{\mathcal{F}_2} f_2 + d_0$！)*

> [!abstract] 定理 1.2.1（一般 LP 到标准等式型的等价性定理）
> 任意一般形式线性规划 $(P)$ 经过 3.2 节的五条规则变换后得到的标准等式型线性规划 $(P_{\text{std}})$，与原问题 $(P)$ 在定义 1.2.2 意义下**严格等价**（若原问题为最大化，则与 $\min(-c^T x)$ 严格等价）。

> [!example]- 正式证明（逐条构造满射还原映射 $\phi$，点击展开自测）
> 因为等价关系具有传递性，只需分别验证每一种原子变换构造出的前向映射（$\mathcal{F}_1 \to \mathcal{F}_2$）与还原映射 $\phi: \mathcal{F}_2 \to \mathcal{F}_1$ 均满足定义 1.2.2：
> 1. **目标翻转与平移**：$\max_{x \in \mathcal{F}} (c^T x + d_0) = -\min_{x \in \mathcal{F}} (-c^T x) + d_0$，可行域恒等，$\phi = \text{id}$ 为双射。
> 2. **松弛变量**（$a_i^T x \le b_i \mapsto a_i^T x + s_i = b_i, \; s_i \ge 0$）：
>    * 还原映射 $\phi(x, s_i) = x$。若 $(x, s_i)$ 对新问题可行，因 $s_i \ge 0$，必有 $a_i^T x = b_i - s_i \le b_i$，故 $x \in \mathcal{F}_1$；且新目标中 $s_i$ 系数为 $0$，目标值完全相等。
>    * 满射性：对任意 $x \in \mathcal{F}_1$，唯一令 $s_i = b_i - a_i^T x \ge 0$，则 $(x, s_i) \in \mathcal{F}_2$ 且 $\phi(x, s_i) = x$。（这里 $\phi$ 甚至是双射！）
>    * **剩余变量**（$a_i^T x \ge b_i \mapsto a_i^T x - e_i = b_i, \; e_i \ge 0$）完全对称，取 $e_i = a_i^T x - b_i \ge 0$。
> 3. **下界平移与非正翻转**（$x_j \ge l_j \mapsto x_j = \tilde{x}_j + l_j, \; \tilde{x}_j \ge 0$）：
>    * $\phi(\tilde{x}_j) = \tilde{x}_j + l_j$ 是 $\mathbb{R}_+$ 到 $[l_j, +\infty)$ 的仿射双射；代入所有约束和目标函数后，可行条件逐项等价，目标函数仅相差固定常数 $c_j l_j$。非正变量 $x_j \le u_j$ 经 $\phi(x_j') = u_j - x_j'$ 同理为双射。双边有界 $l_j \le x_j \le u_j$ 即下界平移后再对 $\tilde{x}_j \le u_j - l_j$ 施加松弛变量，由前两步复合即得等价。
> 4. **自由变量拆分**（$x_j \in \mathbb{R} \mapsto x_j = x_j^+ - x_j^-, \; x_j^+, x_j^- \ge 0$）：
>    * 定义还原映射 $\phi(x_{\setminus j}, x_j^+, x_j^-) = (x_{\setminus j}, x_j^+ - x_j^-)$。因为所有约束和目标中 $x_j$ 均被替换为 $(x_j^+ - x_j^-)$，只要 $(x_{\setminus j}, x_j^+, x_j^-) \in \mathcal{F}_2$，立刻有 $\phi(z) \in \mathcal{F}_1$ 且目标值严格相等。
>    * 满射性：对任意实数 $x_j \in \mathbb{R}$，可取典范分解 $x_j^+ = \max(x_j, 0) \ge 0$ 与 $x_j^- = \max(-x_j, 0) \ge 0$，则 $x_j^+ - x_j^- = x_j$，满足全部约束，从而原像非空！
> 5. **右端项符号规范化**：方程两边同乘 $-1$ 不改变解集，目标不变。
>
> 综合 1–5，原问题与标准等式型严格等价。 $\blacksquare$

---

### 4.2 自由变量拆分的深层奇迹：为何最优基不会同时取 $x_j^+ > 0$ 且 $x_j^- > 0$？

在自由变量拆分 $x_j = x_j^+ - x_j^-$ 中，映射 $\phi$ 是**多对一的满射**（而非双射）：例如 $x_j = -8$ 对应一整条射线 $\{(t, t+8) : t \ge 0\}$，整条射线上的目标值全一模一样！这引出了一个非常深刻的问题：单纯形法停机时，会不会吐出一个既正又负的奇怪解 $x_j^+ = 100, x_j^- = 108$？

> [!abstract] 定理 1.2.2（自由变量拆分的互补支撑定理）
> 在经过自由变量拆分 $x_j = x_j^+ - x_j^-$（$x_j^+, x_j^- \ge 0$）构造的标准等式型线性规划 $(P_{\text{std}})$ 中：
> 1. **（基本可行解的代数刚性）** 在任意**基本可行解（BFS）**（特别是单纯形法返回的任何最优解）中，**绝不可能同时出现 $x_j^+ > 0$ 且 $x_j^- > 0$**，即恒有
>
> $$
> x_j^+ \cdot x_j^- = 0.
> $$
>
> 2. **（一般可行解的典范净化）** 即使某个非基求解器（如内点法）返回了一个同时满足 $x_j^+ > 0, x_j^- > 0$ 的可行解（或最优解），令 $\delta = \min(x_j^+, x_j^-)$ 后得到的 $(\tilde{x}_j^+, \tilde{x}_j^-) = (x_j^+ - \delta, \; x_j^- - \delta)$ 仍保持**可行且目标值完全不变**，并满足 $\tilde{x}_j^+ \cdot \tilde{x}_j^- = 0$。

> [!tip] 草稿思维（Scratchwork：线性代数的一记绝杀！）
> 看看标准型矩阵 $A_{\text{std}}$ 里，$x_j^+$ 和 $x_j^-$ 各自对应的那一整列长什么样！
> * $x_j^+$ 对应的列向量是原矩阵的第 $j$ 列 $A_j$；
> * $x_j^-$ 对应的列向量是它的相反数 $-A_j$！
>
> 记不记得我们在 [[la-ch03-s02-independence-span-and-basis|《线性代数》第 3.2 节]] 学过什么？一个向量 $A_j$ 和它的相反数 $-A_j$ 满足 $1 \cdot A_j + 1 \cdot (-A_j) = 0$，它们是**线性相关的**！
> 而基本可行解（BFS，将在 [[co-ch02-s02-extreme-points-vertices-and-bfs|第 2.2 节]] 严格定义）的定义是：**所有正分量对应的列向量必须线性无关**！既然 $A_j$ 和 $-A_j$ 永远不可能同处一个线性无关列组中，它们就绝不可能同时进入基矩阵 $B$——也就是说，$x_j^+$ 和 $x_j^-$ **至少有一个是非基变量（被迫等于 $0$）**！

> [!example]- 正式证明（点击展开自测）
> **证明第 1 部分**：在标准型约束 $A_{\text{std}} z = b_{\text{std}}$ 中，变量 $x_j^+$ 与 $x_j^-$ 对应的系数列分别为 $v_+ = A_j$ 与 $v_- = -A_j$。若在某个基本可行解（BFS）中同时有 $x_j^+ > 0$ 且 $x_j^- > 0$，则这两个变量必须同属于该 BFS 的基变量集合（因为所有非基变量均取 $0$），从而 $v_+$ 与 $v_-$ 同为可逆基矩阵 $B$ 的两列。但
>
> $$
> 1 \cdot v_+ + 1 \cdot v_- = A_j + (-A_j) = 0,
> $$
>
> 表明 $B$ 的列线性相关，与 $B$ 可逆（满秩）矛盾！故必有 $x_j^+ = 0$ 或 $x_j^- = 0$，即 $x_j^+ \cdot x_j^- = 0$。
>
> **证明第 2 部分**：设任意可行解 $z$ 中有 $x_j^+ \ge 0, x_j^- \ge 0$。令 $\delta = \min(x_j^+, x_j^-) \ge 0$，并定义 $\tilde{x}_j^+ = x_j^+ - \delta \ge 0$、$\tilde{x}_j^- = x_j^- - \delta \ge 0$（其余分量不变）。显然：
> * $\tilde{x}_j^+ - \tilde{x}_j^- = (x_j^+ - \delta) - (x_j^- - \delta) = x_j^+ - x_j^-$，故所有等式约束和目标值 $c_{\text{std}}^T \tilde{z}$ 丝毫未变；
> * 因 $\delta$ 等于 $x_j^+$ 与 $x_j^-$ 中的较小者，故 $\tilde{x}_j^+$ 与 $\tilde{x}_j^-$ 至少有一个为 $0$，即 $\tilde{x}_j^+ \cdot \tilde{x}_j^- = 0$。 $\blacksquare$

> [!warning] 预告下节的“魔鬼变种”：把差改成和！
> 在本节里，自由变量 $x_j = x_j^+ - x_j^-$ 在目标里出现的是 $c_j(x_j^+ - x_j^-)$，所以同时加 $\delta$ 抵消了。而在下一节 [[co-ch01-s03-nonlinear-to-linear-tricks|第 1.3 节]] 中，我们会试图用 $x_j^+ + x_j^-$ 来表示绝对值 $|x_j|$！那时同时加 $\delta$ 会让 $x_j^+ + x_j^-$ 暴增 $2\delta$——所以**只有当你在最小化正权重的 $(x_j^+ + x_j^-)$ 时，优化引擎才会拼命把 $\delta$ 压成 $0$**；若是最大化，它就会疯狂拉爆 $\delta \to +\infty$！记住今天这个对比，下节你会拍案叫绝！

---

## 5. 现实应用与 Python 实战：亲手写一个通用标准型编译器与验证器

光手算还不够过瘾——让我们用 Python 编写一个通用的 `StandardFormConverter` 类，它能吃进任意混合型线性规划（任意 `min`/`max`、混合 `<=`/`>=`/`=`、任意变量上下界组合），自动吐出标准等式型 `(c_std, A_std, b_std)`（全等式、全非负、$b_{\text{std}} \ge 0$），然后用 `scipy.optimize.linprog`（HiGHS）**同时求解原混合模型和标准型模型**，严格验证两者的最优解、最优值以及自由变量互补支撑性！

```python
import numpy as np
from scipy.optimize import linprog


class StandardFormConverter:
    """将一般形式线性规划自动转换为标准等式型: min c_std^T z  s.t.  A_std z = b_std, z >= 0 (b_std >= 0)"""

    def __init__(self, c, sense="min", constraints=None, bounds=None):
        self.c_orig = np.asarray(c, dtype=float)
        self.n_orig = len(self.c_orig)
        self.sense = sense.lower()
        self.constraints = constraints or []
        self.bounds = bounds or [(0.0, None)] * self.n_orig

    def convert(self):
        # 1. 目标翻转: max c^T x  <=>  -min (-c)^T x
        sign_obj = 1.0 if self.sense == "min" else -1.0
        c_work = sign_obj * self.c_orig.copy()

        # 2. 变量界平移、非正翻转与自由变量拆分
        var_names = []
        col_map = []       # (原变量下标, 系数)
        shifts = np.zeros(self.n_orig)
        extra_ub_rows = [] # 双边有界变量的显式上界约束

        for j, (lb, ub) in enumerate(self.bounds):
            if lb is not None and ub is not None:
                if lb > ub:
                    raise ValueError(f"变量 x_{j+1} 下界 {lb} 大于上界 {ub}")
                shifts[j] = lb
                idx_z = len(var_names)
                var_names.append(f"x{j+1}_shift")
                col_map.append((j, 1.0))
                extra_ub_rows.append((idx_z, ub - lb, f"s_ub_{j+1}"))
            elif lb is not None and ub is None:
                shifts[j] = lb
                var_names.append(f"x{j+1}_shift" if lb != 0 else f"x{j+1}")
                col_map.append((j, 1.0))
            elif lb is None and ub is not None:
                # x_j <= ub  =>  x_j = ub - z, z >= 0
                shifts[j] = ub
                var_names.append(f"x{j+1}_neg")
                col_map.append((j, -1.0))
            else:
                # 自由变量: x_j = x_j^+ - x_j^-, x_j^+, x_j^- >= 0
                var_names.append(f"x{j+1}_pos")
                col_map.append((j, 1.0))
                var_names.append(f"x{j+1}_neg")
                col_map.append((j, -1.0))

        n_dec = len(var_names)
        c_std_list = [c_work[j] * coeff for (j, coeff) in col_map]
        obj_const = float(np.dot(c_work, shifts))

        # 3. 约束右端平移并引入松弛 (+s) / 剩余 (-e) 变量
        rows, slack_info = [], []
        for idx, (a_row, op, rhs) in enumerate(self.constraints, start=1):
            a_row = np.asarray(a_row, dtype=float)
            new_rhs = float(rhs - np.dot(a_row, shifts))
            row = [a_row[j] * coeff for (j, coeff) in col_map]
            rows.append((row, new_rhs))
            if op == "<=":
                slack_info.append((len(var_names), 1.0))
                var_names.append(f"s{idx}")
                c_std_list.append(0.0)
            elif op == ">=":
                slack_info.append((len(var_names), -1.0))
                var_names.append(f"e{idx}")
                c_std_list.append(0.0)
            elif op == "=":
                slack_info.append(None)
            else:
                raise ValueError(f"不支持的约束符号: {op}")

        ub_slack_indices = []
        for _, _, sname in extra_ub_rows:
            ub_slack_indices.append(len(var_names))
            var_names.append(sname)
            c_std_list.append(0.0)

        m_total = len(rows) + len(extra_ub_rows)
        n_total = len(var_names)
        A_std = np.zeros((m_total, n_total))
        b_std = np.zeros(m_total)

        for r_i, ((row, new_rhs), s_inf) in enumerate(zip(rows, slack_info)):
            A_std[r_i, :n_dec] = row
            if s_inf is not None:
                A_std[r_i, s_inf[0]] = s_inf[1]
            b_std[r_i] = new_rhs
            # 规范化使右端项满足 b_std >= 0
            if b_std[r_i] < 0:
                A_std[r_i, :] *= -1.0
                b_std[r_i] *= -1.0

        for k, ((idx_z, span, _), s_col) in enumerate(zip(extra_ub_rows, ub_slack_indices)):
            r_i = len(rows) + k
            A_std[r_i, idx_z] = 1.0
            A_std[r_i, s_col] = 1.0
            b_std[r_i] = span

        self._meta = (shifts, col_map, sign_obj, obj_const, var_names)
        return np.array(c_std_list), A_std, b_std, var_names

    def recover(self, z_std, fun_std):
        shifts, col_map, sign_obj, obj_const, _ = self._meta
        x_orig = shifts.copy()
        for k, (j, coeff) in enumerate(col_map):
            x_orig[j] += coeff * z_std[k]
        orig_obj = sign_obj * (fun_std + obj_const)
        return x_orig, orig_obj


# 测试 3.3 节的“全要素混合型”线性规划:
c = [3.0, -2.0, 4.0, -1.0]
constraints = [
    ([1.0, -1.0,  1.0, 1.0], "<=",  8.0),
    ([2.0,  1.0,  1.0, 0.0], ">=",  2.0),
    ([1.0,  0.0, -2.0, 1.0], "=",  -3.0),
]
bounds = [(-2.0, 5.0), (None, None), (1.0, None), (None, 0.0)]

# 方法 1：直接交给 HiGHS 求解原混合型模型
res_orig = linprog(
    c=-np.array(c),
    A_ub=[[1.0, -1.0, 1.0, 1.0], [-2.0, -1.0, -1.0, 0.0]],
    b_ub=[8.0, -2.0],
    A_eq=[[1.0, 0.0, -2.0, 1.0]],
    b_eq=[-3.0],
    bounds=bounds,
    method="highs",
)

# 方法 2：编译为标准等式型 (min c_std^T z s.t. A_std z = b_std, z >= 0, b_std >= 0) 后再求解
conv = StandardFormConverter(c, sense="max", constraints=constraints, bounds=bounds)
c_std, A_std, b_std, var_names = conv.convert()
res_std = linprog(c=c_std, A_eq=A_std, b_eq=b_std, bounds=(0, None), method="highs")
x_rec, obj_rec = conv.recover(res_std.x, res_std.fun)

print("标准型变量列表:", var_names)
print("标准型矩阵维度:", A_std.shape, " 且全部 b_std >= 0:", bool(np.all(b_std >= 0)))
print(f"原模型直接求解: x* = {np.round(res_orig.x, 6)},  max z* = {-res_orig.fun:.6f}")
print(f"标准型还原结果: x* = {np.round(x_rec, 6)},  max z* = {obj_rec:.6f}")
print(f"最优解最大偏差: {np.max(np.abs(res_orig.x - x_rec)):.2e}")
print(f"最优值绝对偏差: {abs((-res_orig.fun) - obj_rec):.2e}")

i_pos, i_neg = var_names.index("x2_pos"), var_names.index("x2_neg")
print(f"自由变量 x2 拆分验证: x2^+ = {res_std.x[i_pos]:.4f}, x2^- = {res_std.x[i_neg]:.4f}, "
      f"x2^+ - x2^- = {res_std.x[i_pos] - res_std.x[i_neg]:.4f}, "
      f"乘积 = {res_std.x[i_pos] * res_std.x[i_neg]:.2e}")
```

**实测输出解读**：
```text
标准型变量列表: ['x1_shift', 'x2_pos', 'x2_neg', 'x3_shift', 'x4_neg', 's1', 'e2', 's_ub_1']
标准型矩阵维度: (4, 8)  且全部 b_std >= 0: True
原模型直接求解: x* = [ 5. -8.  1. -6.],  max z* = 41.000000
标准型还原结果: x* = [ 5. -8.  1. -6.],  max z* = 41.000000
最优解最大偏差: 0.00e+00
最优值绝对偏差: 0.00e+00
自由变量 x2 拆分验证: x2^+ = 0.0000, x2^- = 8.0000, x2^+ - x2^- = -8.0000, 乘积 = 0.00e+00
```

> [!important] 逐项对照手算与定理预测
> * 原模型与我们手写的标准型编译器给出了**比特级精确一致**的最优解 $x^* = (5, -8, 1, -6)^T$ 与最优值 $z^* = 41$（偏差严格 `0.00e+00`）！
> * 仔细看 4 个变量全部触及了不同边界特征：$x_1^* = 5$ 顶住上界、自由变量 $x_2^* = -8$ 落入负半轴、$x_3^* = 1$ 贴住非零下界、非正变量 $x_4^* = -6$ 为负。
> * 重点验证定理 1.2.2：自由变量 $x_2$ 拆出的两个非负变量为 $x_2^+ = 0, \; x_2^- = 8$，乘积严格为 `0.00e+00`——单纯形法确实绝不会同时把一对相反列送进基矩阵！

---

## 6. 分层思考题（Exercises）

### A. 概念与建模语法辨析
1. 把下面这个含双边区间约束的 LP 手工转化为标准等式型（要求全部变量非负、全部约束为等式、右端全非负）：

$$
\max \; 2x_1 - 5x_2 \quad \text{s.t.} \quad 3 \le x_1 + 2x_2 \le 10, \quad x_1 \ge -1, \quad x_2 \in \mathbb{R}.
$$

   *(提示：把双边区间约束拆成一条 $\ge 3$ 和一条 $\le 10$；也可以思考能不能只用 **1 条等式 + 1 个有界松弛变量**？)*
2. 在标准型 $Ax = b, \; x \ge 0$ 中，如果某条约束的松弛变量在最优解处取到 $s_i^* = 0$，说明了什么几何与业务事实？如果 $s_i^* > 0$ 又说明什么？

### B. 严格证明
3. **（更紧凑的自由变量拆分技巧：用 $k+1$ 个变量代替 $2k$ 个！）** 假设一个 LP 中有 $k$ 个自由变量 $x_1, \dots, x_k \in \mathbb{R}$。如果逐个拆分 $x_j = x_j^+ - x_j^-$，会膨胀成 $2k$ 个非负变量。有人提出只需引入 **$1$ 个公共负部变量** $x^- \ge 0$ 与 $k$ 个非负变量 $\tilde{x}_1, \dots, \tilde{x}_k \ge 0$，令

$$
x_j = \tilde{x}_j - x^-, \qquad j = 1, \dots, k.
$$

   请严格证明：这种只增加 $1$ 个变量的替换方案，与原线性规划完全等价！（提示：对任意 $x_1, \dots, x_k \in \mathbb{R}$，取 $x^- = \max\bigl(0, -\min_j x_j\bigr)$ 构造满射原像。）
4. **（行满秩预处理等价性）** 在标准型 $Ax = b, \; x \ge 0$ 中，假设 $A \in \mathbb{R}^{m \times n}$ 的第 $m$ 行是前 $m-1$ 行的线性组合：$a_m^T = \sum_{i=1}^{m-1} \lambda_i a_i^T$。证明：
   * 若 $b_m \ne \sum_{i=1}^{m-1} \lambda_i b_i$，原 LP 必**不可行**；
   * 若 $b_m = \sum_{i=1}^{m-1} \lambda_i b_i$，删去第 $m$ 行后新 LP 与原 LP **可行域完全相同**。
   *(这就是为什么从第 2 章起我们可以无损假设标准型约束矩阵 $A$ 总是**行满秩** $\operatorname{rank}(A) = m$！)*
5. **（不等式型也能反向吞掉等式型！）** 证明：任意标准等式型 LP 也能无损等价地改写为不含等式的不等式型 $\min c^T x \;\text{s.t.}\; \tilde{A} x \le \tilde{b}$（提示：一个等式 $a^T x = b$ 等价于两条不等式 $a^T x \le b$ 与 $-a^T x \le -b$）。

### C. Python 建模实验
6. 修改上面的 `StandardFormConverter`，实现习题 3 中的**公共负部紧凑拆分**（当存在多个自由变量时只增加 1 个共享变量 `x_common_neg`），随机生成 20 个含 5 个自由变量的混合 LP，批量验证原模型与紧凑标准型模型的最优值误差始终 $< 10^{-10}$！

---

## 下节预告

现在我们已经掌握了把一切**显式线性**问题编译成标准型的能力。但真实世界和机器学习里到处藏着看似“非线性”的硬骨头：绝对值误差 $\|Ax - b\|_1$、最坏情况极小极大 $\min \max_i (a_i^T x + b_i)$、阶梯递增电价、支持向量机的 Hinge 损失，以及追求“投入产出比最大”的分式目标 $\frac{c^T x + \alpha}{d^T x + \beta}$……它们竟然都能被彻底“化非线为线性”！下一节 [[co-ch01-s03-nonlinear-to-linear-tricks|第 1.3 节：化非线为线性的建模艺术]]，将传授工业与数据科学界最值钱的四招代数易容术！
