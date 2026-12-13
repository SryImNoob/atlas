---
title: "2.4 线性规划基本定理与表示定理"
book: continuous-optimization
part: "Part I"
chapter: "02"
section: "04"
type: section
mastery: todo
aliases:
  - "Fundamental Theorem of Linear Programming"
  - "Minkowski-Weyl Theorem"
  - "Extreme Rays"
  - "线性规划基本定理"
  - "Minkowski-Weyl 表示定理"
prerequisites:
  - "[[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls]]"
  - "[[co-ch02-s02-extreme-points-vertices-and-bfs]]"
  - "[[co-ch02-s03-degeneracy-and-polyhedral-dimension]]"
  - "[[la-ch03-s02-independence-span-and-basis]]"
bridges:
  - "[[co-ch03-s01-simplex-geometry-and-reduced-costs]]"
  - "[[co-ch04-s02-strong-duality-theorem]]"
  - "[[co-ch04-s03-farkas-lemma-and-zero-sum-games]]"
  - "[[co-ch13-s01-dantzig-wolfe-and-column-generation]]"
  - "[[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap]]"
  - "[[ma-ch03-s03-compactness-and-heine-borel]]"
tags:
  - math/continuous-optimization
  - math/polyhedral-geometry
  - math/fundamental-theorem
  - math/minkowski-weyl
  - math/linear-programming
updated: 2026-12-12
---

# 第 2 章 第 4 节：线性规划基本定理与 Minkowski-Weyl 表示定理（Fundamental Theorem of LP and Minkowski-Weyl Representation）

> [!quote] Hermann Weyl，1935 年《Elementare Theorie der konvexen Polyeder》
> “有限个半空间交出的多面体，与有限个极点凸包加上有限条极射线锥包生成的几何体，不过是同一枚硬币的正面与反面。”

---

## 1. 历史与现实引子：把不可数无穷坍缩为有限顶点的终极定海神针

经过前三节的铺垫，我们手里已经握齐了所有零件：[[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls|多面体与凸包]]、[[co-ch02-s02-extreme-points-vertices-and-bfs|极点 $\iff$ 顶点 $\iff$ BFS 等价定理]]、以及[[co-ch02-s03-degeneracy-and-polyhedral-dimension|退化与维数理论]]。现在，是时候回答贯穿整章、乃至支撑整个线性优化大厦的**终极三问**了：

1. **极点一定存在吗？** 随便写一个非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$，它到底什么时候至少有一个极点，什么时候一个极点都没有？
2. **为什么只搜极点就够了？** 在非线性优化里，最小化问题 $\min \{1/x : x \ge 1\}$ 明明有下界 $0$，却**永远取不到最小值**；而哪怕有最小值，它也可能躲在可行域正中央。凭什么线性规划既不会出现“有下界却取不到”的怪事，又保证只要有下界，**全局最优解一定稳稳落在某个极点（BFS）上**？
3. **无界多面体怎么用内部生成元写出来？** 1896 年 **Hermann Minkowski** 证明了有界多胞体等于其有限极点的凸包 $P = \operatorname{conv}(V)$；1935 年 **Hermann Weyl** 证明了有限生成凸锥等价于有限个过原点闭半空间的交；随后 **Theodore Motzkin（1936）** 把两者拼成无界多面体的终极结构定理——**Minkowski-Weyl 表示定理**：

$$
P = \operatorname{conv}(V) + \operatorname{cone}(R).
$$

这三条定理合在一起，构成了第 2 章的高潮乐章！它们不仅直接宣告“连续线性规划彻底归约为有限顶点搜索”，更是日后超大规模优化中 [[co-ch13-s01-dantzig-wolfe-and-column-generation|Dantzig-Wolfe 分解与列生成]]，以及离散优化中 [[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap|整数规划理想凸包理论]] 的总源头。

---

## 2. 背景补给站：直线、回收锥与反向归纳法

> [!info]- 背景补给（多面体分析速查）：本节三大证明的 3 个关键道具
> 1. **集合包含直线（Contains a Line）**：称非空集合 $P \subseteq \mathbb{R}^n$ **包含一条直线**，如果存在基点 $x_0 \in P$ 与非零方向向量 $d \in \mathbb{R}^n \setminus \{0\}$，使得对**一切实数** $t \in \mathbb{R}$（正负两头同时走向无穷远！）均有 $x_0 + t d \in P$。
> 2. **核心等价事实（$P$ 含直线 $\iff \ker(A) \ne \{0\}$）**：对于非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$：
>    * 若 $Ad = 0$（$d \ne 0$），则对任意 $x_0 \in P$ 与任意 $t \in \mathbb{R}$，均有 $A(x_0 + td) = Ax_0 \le b$，故整条直线落在 $P$ 内；
>    * 反之，若 $x_0 + td \in P$ 对所有 $t \in \mathbb{R}$ 成立，则对每一行 $i$ 有 $a_i^T x_0 + t (a_i^T d) \le b_i \; (\forall t \in \mathbb{R})$，只要 $a_i^T d \ne 0$ 令 $t \to +\infty$ 或 $t \to -\infty$ 必越界，因此必有 $Ad = 0$！
>    * 结论：**非空多面体 $P = \{x : Ax \le b\}$ 不含直线 $\iff \ker(A) = \{0\} \iff \operatorname{rank}(A) = n$**。
> 3. **沿有效约束秩爬升的归纳法**：在证明定理 2.4.1、2.4.2 与 2.4.3 时，我们将反复使用一个极具威力的统一动作——令 $k = \operatorname{rank}(A_{I(x)})$ 表示当前点 $x \in P$ 处线性无关有效约束的个数（$0 \le k \le n$）。只要 $k < n$，就在 $\ker(A_{I(x)})$ 中抓一个非零滑动方向 $d$，沿射线 $x + t d$ 一直撞到某条原本松弛的新约束，使有效约束秩严格增至 $\ge k + 1$！最多撞 $n$ 次必抵达 $k = n$（BFS / 极点）！

---

## 3. 直觉与核心定义：不含直线、回收锥与极射线

### 3.1 为什么“不含直线”是极点存在的生死线？

先看两个没有极点的反例：
* 整个二维平面 $\mathbb{R}^2$：处处平坦，没有尖角；
* 无限带状区域 $P = \{(x_1, x_2) \in \mathbb{R}^2 : 0 \le x_2 \le 1\}$：尽管上下有两条边界，但沿着水平方向 $d = (1, 0)$ 正反两头都能无限滑行，整条直线 $(x_1 + t, x_2)$ 永远不出界，因此边上任意一点都夹在左右两点正中间，**一个极点也没有**！

再对比第一象限 $\mathbb{R}^2_{\ge 0} = \{x_1 \ge 0, \; x_2 \ge 0\}$：它虽然也是**无界**的，但它**不包含任何双向无限直线**（沿任意非零方向 $d$ 走，只要某分量 $d_j \ne 0$，往 $+d$ 或 $-d$ 必有一头撞成负数！）——于是它在原点 $(0, 0)$ 稳稳长出了一个尖锐极点！

---

### 3.2 回收锥（Recession Cone）与极射线（Extreme Rays）

当多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 无界时，我们需要精确刻画它“往哪些方向可以一去不复返地延伸到无穷远”。

> [!abstract] 定义 2.4.1（回收方向、回收锥与极射线 / Recession Cone and Extreme Rays）
> 设非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$：
> 1. **回收方向与回收锥（Recession Cone）**：向量 $d \in \mathbb{R}^n$ 称为 $P$ 的**回收方向（Recession Direction / 退缩方向）**，如果对某个（等价地，对任意）$x \in P$ 与所有 $t \ge 0$ 均有 $x + t d \in P$。全体回收方向构成集合：
>
> $$
> C(P) := \bigl\{d \in \mathbb{R}^n : Ad \le 0\bigr\},
> $$
>
>    它是一个闭多面体凸锥，称为 $P$ 的**回收锥**。（显然 $P$ 不含直线 $\iff C(P)$ 是**尖锥（Pointed Cone）**，即 $C(P) \cap (-C(P)) = \ker(A) = \{0\}$。）
> 2. **极射线（Extreme Ray）**：设 $C(P)$ 为尖锥。非零回收方向 $r \in C(P) \setminus \{0\}$ 生成的射线 $\{\alpha r : \alpha \ge 0\}$ 称为 $P$（或 $C(P)$）的**极射线**，如果 $r$ **不能**写成 $C(P)$ 中两个**不共线**（即彼此不为正倍数）的非零回收方向 $d_1, d_2$ 之和。

**几何直觉**：
* 极点是有限多胞体外壳的“**零维骨架（顶点）**”，把它们做凸组合就能撑出有界核心 $\operatorname{conv}(V)$；
* 极射线是无界回收锥的“**一维棱边骨架（最外侧的无穷远边缘）**”，把它们做非负锥组合就能张出全部无穷远延伸方向 $\operatorname{cone}(R)$！
* 就像在二维平面里，第一象限的极射线就是两条坐标正半轴 $r_1 = (1, 0)$ 与 $r_2 = (0, 1)$；而一条斜切开的扇形无界多面体，它的极射线就是扇形最左、最右两条无界边缘的方向向量！

---

## 4. 三大压轴核心定理：草稿思维 + 严密证明

### 4.1 定理 2.4.1：极点存在定理（不含直线 $\iff$ 必有极点）

> [!abstract] 定理 2.4.1（极点存在定理 / Existence of Extreme Points）
> 设 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 为非空多面体。则 $P$ **至少存在一个极点（BFS）**，当且仅当 $P$ **不包含任何直线**。
>
> **推论（标准型自动拥有极点）**：任何非空标准型多面体 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$ 均不含任何直线，因此**只要非空，必至少存在一个基本可行解（极点）**！

> [!tip] 草稿思维（Scratchwork：沿着有效约束的切面一直“撞墙”，每撞一次秩加一！）
> * **必要性（有极点 $\Rightarrow$ 不含直线）**：如果 $P$ 含一条直线 $\{x_0 + td : t \in \mathbb{R}\}$（$d \ne 0$），则由背景补给知 $Ad = 0$。于是对 $P$ 里**任意**一点 $x$，左右各挪一步 $x + d$ 和 $x - d$ 统统满足 $A(x \pm d) = Ax \le b$，全在 $P$ 内！这样 $x = \frac{1}{2}(x+d) + \frac{1}{2}(x-d)$ 永远不可能是极点——整座多面体一个极点都没有！
> * **充分性（不含直线 $\Rightarrow$ 必有极点）**：在 $P$ 里随便抓一点 $x$。看看在 $x$ 处有多少条线性无关的有效约束，记为 $k = \operatorname{rank}(A_{I(x)})$：
>   * 若 $k = n$，恭喜！由定理 2.2.1，$x$ 已经是极点！
>   * 若 $k < n$，就在有效约束的共同切面里找一个非零滑行方向 $d \ne 0$（满足 $a_i^T d = 0, \; \forall i \in I(x)$）。因为 $P$ 不含直线，沿直线 $\{x + td\}$ 走绝不可能正反两头永不撞墙——至少有一头（把 $d$ 必要时反向）会撞上一条原本松弛的新约束 $j^* \notin I(x)$，使得 $a_{j^*}^T d > 0$！
>   * 沿着 $x + t d$ 滑到最先撞墙的临界点 $x' = x + t^* d$：原来的紧约束一条没松，又新添一条紧约束 $j^*$，而且新法向量 $a_{j^*}$ 与原来所有有效约束法向量**必然线性无关**（否则 $a_{j^*}$ 是旧法向量的线性组合，与 $d$ 做内积必得 $0$，与 $a_{j^*}^T d > 0$ 矛盾！）。
>   * 于是新点 $x'$ 的有效约束秩严格跳升到 $\ge k + 1$！重复最多 $n$ 次，必撞出一个秩为 $n$ 的极点！

> [!example]- 正式证明（归纳降维 / 秩爬升严格证明，点击展开自测）
> **一、必要性（$\Rightarrow$）**：
> 证明逆否命题：设 $P$ 包含直线 $\{x_0 + td : t \in \mathbb{R}\}$（其中 $x_0 \in P, \; d \ne 0$）。对任意 $i \in \{1, \dots, m\}$ 与任意 $t \in \mathbb{R}$，均有 $a_i^T x_0 + t(a_i^T d) \le b_i$，这迫使 $a_i^T d = 0$（$\forall i$），即 $Ad = 0$。
> 于是对任意 $x \in P$，令 $y = x + d$、$z = x - d$，立得 $Ay = Ax + Ad = Ax \le b$ 且 $Az = Ax - Ad = Ax \le b$，故 $y, z \in P$、$y \ne z$ 且 $x = \frac{1}{2} y + \frac{1}{2} z$。由此 $P$ 中任何点都不是极点。
>
> **二、充分性（$\Leftarrow$）**：
> 设非空多面体 $P$ 不含任何直线。对任意 $x \in P$，记其有效约束矩阵的秩为 $k(x) := \operatorname{rank}(A_{I(x)}) \in \{0, 1, \dots, n\}$。我们用关于 $n - k(x)$ 的数学归纳法（即从 $k = n$ 倒推至 $k = 0$）证明：$P$ 至少存在一个极点。
> * **基例（$k(x) = n$）**：此时 $x$ 已有 $n$ 条线性无关的有效约束，由[[co-ch02-s02-extreme-points-vertices-and-bfs|定理 2.2.1]]，$x$ 即为 $P$ 的一个极点（BFS）。
> * **归纳步（$k(x) = k < n$）**：假设只要 $P$ 中存在有效约束秩 $\ge k + 1$ 的点，$P$ 就存在极点。
>   现在设 $x \in P$ 满足 $\operatorname{rank}(A_{I(x)}) = k < n$，故存在非零向量 $d \in \mathbb{R}^n \setminus \{0\}$ 满足：
>
> $$
> a_i^T d = 0, \qquad \forall i \in I(x).
> $$
>
>   因为 $P$ 不含直线，必有 $Ad \ne 0$，从而存在非有效约束下标 $j \notin I(x)$ 使 $a_j^T d \ne 0$。若对所有 $j \notin I(x)$ 均有 $a_j^T d \le 0$，则以 $-d$ 替换 $d$，此时集合 $J^+ := \{j \notin I(x) : a_j^T d > 0\}$ 必非空。
>   考察射线 $x(t) = x + t d$（$t \ge 0$）。对每个 $j \in J^+$，因 $j \notin I(x)$ 有 $b_j - a_j^T x > 0$，定义正步长：
>
> $$
> t^* := \min_{j \in J^+} \frac{b_j - a_j^T x}{a_j^T d} > 0,
> $$
>
>   并设 $j^* \in J^+$ 达到该最小值。令 $x' := x + t^* d$，检查 $x'$ 的可行性与有效约束：
>   1. 对所有 $i \in I(x)$：$a_i^T x' = a_i^T x + t^*(a_i^T d) = b_i$，故 $I(x) \subseteq I(x')$；
>   2. 对所有 $j \notin I(x)$ 且 $a_j^T d \le 0$：$a_j^T x' = a_j^T x + t^*(a_j^T d) \le a_j^T x < b_j$；
>   3. 对所有 $j \in J^+$：$a_j^T x' = a_j^T x + t^*(a_j^T d) \le a_j^T x + \frac{b_j - a_j^T x}{a_j^T d} (a_j^T d) = b_j$，且当 $j = j^*$ 时严格取等，故 $j^* \in I(x')$。
>   因此 $x' \in P$！
>   最后验证 $a_{j^*}$ 线性无关于 $\{a_i : i \in I(x)\}$：若存在标量 $\alpha_i$ 使 $a_{j^*} = \sum_{i \in I(x)} \alpha_i a_i$，两边与 $d$ 作内积得：
>
> $$
> a_{j^*}^T d = \sum_{i \in I(x)} \alpha_i (a_i^T d) = 0,
> $$
>
>   与 $a_{j^*}^T d > 0$ 矛盾！因此 $\operatorname{rank}(A_{I(x')}) \ge \operatorname{rank}(A_{I(x)}) + 1 = k + 1$。由归纳假设，$P$ 必存在极点。
>
> **推论证明**：在 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$ 中，假设存在 $x_0 \in P_{\text{std}}$ 与 $d \ne 0$ 使 $x_0 + t d \ge 0$ 对一切 $t \in \mathbb{R}$ 成立。取 $d$ 的任一非零分量 $d_j \ne 0$：若 $d_j > 0$，令 $t \to -\infty$ 得 $(x_0)_j + t d_j < 0$；若 $d_j < 0$，令 $t \to +\infty$ 得 $(x_0)_j + t d_j < 0$，均矛盾！故 $P_{\text{std}}$ 不含直线，只要非空必有 BFS。 $\blacksquare$

---

### 4.2 定理 2.4.2：线性规划基本定理（最优解必在极点取到！）

现在迎来整章最具历史分量的核心定理。请特别留意我们的证明有多严谨——它**绝没有偷懒假设“最优解已经存在”**，而是一口气同时严格证明了“**有下界 $\Rightarrow$ 全局最小值必可达，且必在某个极点取到**”！

> [!abstract] 定理 2.4.2（线性规划基本定理 / Fundamental Theorem of Linear Programming）
> 设非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 不包含任何直线，考虑线性规划 $\min_{x \in P} c^T x$（$c \in \mathbb{R}^n$）。则以下二者必居其一：
> 1. 目标函数在 $P$ 上**无下界**（即 $\inf_{x \in P} c^T x = -\infty$）；
> 2. 目标函数在 $P$ 上**有下界**，且此时**至少存在一个极点（BFS）$x^* \in \operatorname{ext}(P)$ 达到全局最优**：
>
> $$
> c^T x^* = \min_{x \in P} c^T x.
> $$
>
> **推论（线性规划三态定理 / LP Trichotomy）**：对于任意标准型（或任意不含直线多面体上的）线性规划，结局有且仅有三种可能：**不可行**、**无界**、或**在至少一个极点取到有限全局最优解**！

> [!tip] 草稿思维（Scratchwork：不靠 Weierstrass，怎么在无界多面体上零漏洞证明“下确界必可达”？）
> 如果 $P$ 是有界多胞体，靠紧集连续函数极值定理（[[ma-ch04-s03-continuous-functions-on-compact-sets|Weierstrass 定理]]）立刻知道最优解存在。但如果 $P$ 是**无界**的，你怎么排除像 $\min_{x \ge 1} 1/x$ 那样“有下界 $0$、却永远取不到”的怪事？
>
> 秘诀就在一条极其精巧的**支配引理**上：**假设 $c^T x$ 在 $P$ 上有下界，我们直接证明——对 $P$ 中任意一点 $x$，都存在一个极点 $v \in \operatorname{ext}(P)$ 满足 $c^T v \le c^T x$！**
> 怎么做？沿用刚才定理 2.4.1 的“秩爬升”动作，只多加一个小条件：**抓到切面滑行方向 $d \ne 0$ 后，先把方向调整成使目标不增的一侧（$c^T d \le 0$）**！
> * **顺风撞墙**：如果沿 $+d$ 撞到某条新约束，立刻滑过去，秩加一且 $c^T x' = c^T x + t^*(c^T d) \le c^T x$，大功告成！
> * **沿 $+d$ 永不撞墙（即 $Ad \le 0$）怎么办？**
>   * 若 $c^T d < 0$，沿着 $x + t d$ 跑到 $t \to +\infty$ 目标就跌到 $-\infty$ 了——与“有下界”矛盾！
>   * 因此只能 **$c^T d = 0$**！既然 $c^T d = 0$，往反方向 $-d$ 走目标依然不变（$c^T(-d) = 0 \le 0$）！而且因为 $P$ 不含直线，既然 $+d$ 永不撞墙，**$-d$ 那一头必撞墙**！转头沿 $-d$ 撞上去，秩照样加一且目标值丝毫不升！
>
> **最后两行绝杀**：既然每个极点至多 $\binom{m}{n}$ 个（[[co-ch02-s02-extreme-points-vertices-and-bfs|推论 2.2.3]]），极点全集 $V = \operatorname{ext}(P)$ 是一个**非空有限集**！有限集必能取到最小值 $c^T x^* = \min_{v \in V} c^T v$。而对任意 $x \in P$ 都能找到 $v \in V$ 满足 $c^T v \le c^T x$，于是 $c^T x^* \le c^T v \le c^T x$——**全局最小值自动存在，且稳稳落在极点 $x^*$ 上！**

> [!example]- 正式证明（零漏洞完整归纳证明，点击展开自测）
> 假设目标函数 $c^T x$ 在 $P$ 上有下界（即存在 $L \in \mathbb{R}$ 使对一切 $x \in P$ 有 $c^T x \ge L$）。
>
> **核心断言**：对任意 $x \in P$，均存在至少一个极点 $v \in \operatorname{ext}(P)$ 使得 $c^T v \le c^T x$。
>
> 对 $n - k(x)$ 施用数学归纳法，其中 $k(x) := \operatorname{rank}(A_{I(x)}) \in \{0, 1, \dots, n\}$：
> * **基例（$k(x) = n$）**：由定理 2.2.1，$x$ 本身已是极点，直接取 $v = x$ 即满足 $c^T v \le c^T x$。
> * **归纳步（$k(x) = k < n$）**：设断言对所有满足有效约束秩 $\ge k + 1$ 的点 $x' \in P$ 均成立。
>   因为 $\operatorname{rank}(A_{I(x)}) = k < n$，存在非零向量 $d \in \mathbb{R}^n \setminus \{0\}$ 满足 $a_i^T d = 0$（$\forall i \in I(x)$）。若 $c^T d > 0$，则以 $-d$ 替代 $d$，故可不妨设 **$c^T d \le 0$**。
>   考察集合 $J^+ := \{j \notin I(x) : a_j^T d > 0\}$，分两种情形：
>   * **情形 A（$J^+ \ne \emptyset$）**：定义正步长 $t^* := \min_{j \in J^+} \frac{b_j - a_j^T x}{a_j^T d} > 0$，令 $x' := x + t^* d$。完全同定理 2.4.1 的验证可知 $x' \in P$ 且 $\operatorname{rank}(A_{I(x')}) \ge k + 1$；同时：
>
> $$
> c^T x' = c^T x + t^* (c^T d) \le c^T x.
> $$
>
>     由归纳假设，存在极点 $v \in \operatorname{ext}(P)$ 满足 $c^T v \le c^T x' \le c^T x$。
>   * **情形 B（$J^+ = \emptyset$）**：此时对一切 $j \notin I(x)$ 有 $a_j^T d \le 0$，结合 $a_i^T d = 0 \; (i \in I(x))$ 得 $Ad \le 0$，因此整个射线 $\{x + t d : t \ge 0\} \subseteq P$。
>     若 $c^T d < 0$，则当 $t \to +\infty$ 时 $c^T(x + td) = c^T x + t(c^T d) \to -\infty$，与目标有下界矛盾！故必有 **$c^T d = 0$**。
>     此时反转方向令 $\tilde{d} := -d$。显然 $a_i^T \tilde{d} = 0 \; (\forall i \in I(x))$ 且 $c^T \tilde{d} = 0 \le 0$。由于 $P$ 不含直线且已有 $Ad \le 0$、$d \ne 0$，不可能同时成立 $A\tilde{d} = -Ad \le 0$（否则 $Ad = 0$，整条直线在 $P$ 内！）。故集合 $\tilde{J}^+ := \{j \notin I(x) : a_j^T \tilde{d} > 0\}$ 必然**非空**！
>     按情形 A 沿 $\tilde{d}$ 走到临界点 $x' = x + \tilde{t}^* \tilde{d} \in P$，立得 $\operatorname{rank}(A_{I(x')}) \ge k + 1$ 且 $c^T x' = c^T x + 0 = c^T x$。由归纳假设，存在 $v \in \operatorname{ext}(P)$ 使 $c^T v \le c^T x' = c^T x$。
>
> 归纳完成，核心断言得证！
>
> **收官**：由定理 2.4.1 与推论 2.2.3，极点集 $V := \operatorname{ext}(P)$ 是一个**非空有限集**（$1 \le |V| \le \binom{m}{n}$）。因此必存在极点 $x^* \in V$ 在有限集 $V$ 上达到最小值：
>
> $$
> c^T x^* = \min_{v \in V} c^T v.
> $$
>
> 对任意 $x \in P$，由核心断言存在 $v \in V$ 使 $c^T v \le c^T x$，从而 $c^T x^* \le c^T v \le c^T x$。故 $x^*$ 是整个多面体 $P$ 上的全局最优解。 $\blacksquare$

---

### 4.3 定理 2.4.3：Minkowski-Weyl 表示定理（外部 H-表示 $\iff$ 内部 V-表示！）

回到 [[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls|第 2.1 节]] 开篇的哲学追问：**“外部半空间交（H-表示）”与“内部极点凸包 + 极射线锥包（V-表示）”真的是完全等价的吗？** 下面这条多面体几何的最高殿堂定理给出响亮的肯定回答！

> [!abstract] 定理 2.4.3（Minkowski-Weyl 表示定理 / Resolution Theorem for Polyhedra）
> 1. **（$H \implies V$ 分解方向）** 设 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 是不含直线的非空多面体。记其有限极点集为 $V = \{v_1, \dots, v_p\}$（$p \ge 1$），记其有限极射线生成方向集为 $R = \{r_1, \dots, r_q\}$（$q \ge 0$，无界时 $q \ge 1$，有界时 $R = \emptyset$）。则：
>
> $$
> P = \operatorname{conv}(V) + \operatorname{cone}(R) = \left\{\sum_{i=1}^p \lambda_i v_i + \sum_{j=1}^q \mu_j r_j \;\middle|\; \lambda_i \ge 0, \; \sum_{i=1}^p \lambda_i = 1, \; \mu_j \ge 0\right\}.
> $$
>
>    **特例（有界多胞体）**：$P$ 是有界多胞体 $\iff C(P) = \{0\}$（$R = \emptyset$）$\iff P = \operatorname{conv}(V)$！
> 2. **（$V \implies H$ 逆向重构）** 反之，对任意有限非空点集 $V \subseteq \mathbb{R}^n$ 与任意有限方向集 $R \subseteq \mathbb{R}^n$，集合 $\operatorname{conv}(V) + \operatorname{cone}(R)$ 必然是一个多面体（即存在有限矩阵 $A$ 与向量 $b$ 使之等于 $\{x \in \mathbb{R}^n : Ax \le b\}$）。
>
> *(注：若一般多面体 $P$ 包含直线，则可先沿线空间 $L = \ker(A)$ 与其正交补 $L^\perp$ 做正交分解 $P = (P \cap L^\perp) + L$，其中 $P \cap L^\perp$ 不含直线，照样满足 $\operatorname{conv}(V) + \operatorname{cone}(R) + L$！)*

> [!tip] 草稿思维（Scratchwork：零依赖、纯初等地一口气攻下无界多面体 $H \implies V$！）
> 怎么用我们已经掌握的工具，干净利落地证明 $P \subseteq \operatorname{conv}(V) + \operatorname{cone}(R)$？
>
> **第一招（把任一点 $x \in P$ 拆解到更高有效约束秩）**：
> 还是看当前点 $x \in P$ 的有效约束秩 $k = \operatorname{rank}(A_{I(x)})$！如果 $k = n$，它本身就是极点 $v_i \in V$！如果 $k < n$，抓一个切面方向 $d \ne 0$（$a_i^T d = 0, \; \forall i \in I(x)$）：
> * **如果正反两头 $+d$ 和 $-d$ 都撞墙**：停在两个高一阶点 $x^+ = x + t_+ d$ 和 $x^- = x - t_- d$，那 $x$ 正好是它们的**凸组合** $x = \frac{t_-}{t_+ + t_-} x^+ + \frac{t_+}{t_+ + t_-} x^-$！两边一归纳，$x$ 自动落入凸集 $\operatorname{conv}(V) + \operatorname{cone}(R)$！
> * **如果只有一头撞墙（例如 $+d$ 永不撞墙即 $d \in C(P)$，而 $-d$ 撞在 $x^- = x - t_- d$）**：立刻改写成 **$x = x^- + t_- d$**！这里 $x^-$ 秩高了一阶（由归纳法落在 $\operatorname{conv}(V) + \operatorname{cone}(R)$），只剩下证明回收锥满足 **$C(P) = \operatorname{cone}(R)$**！
>
> **第二招（横切尖锥——最惊艳的一步！）**：
> 怎么证明尖锥 $C(P) = \{d : Ad \le 0\}$ 等于它有限条极射线的锥包 $\operatorname{cone}(R)$？
> 拿一把斜刀把尖锥横腰切开，切出一个**有界截面多胞体 $Q$**！刀的法向量去哪找？直接令：
>
> $$
> h := -\sum_{i=1}^m a_i.
> $$
>
> 屏住呼吸检查：对任何非零回收方向 $d \in C(P) \setminus \{0\}$，所有 $a_i^T d \le 0$，又因为 $\ker(A) = \{0\}$ 不可能全为零，所以**必然至少有一项严格为负**，从而：
>
> $$
> h^T d = -\sum_{i=1}^m a_i^T d > 0 \qquad (\text{严格恒正}).
> $$
>
> 定义截面多胞体 $Q := \{d \in \mathbb{R}^n : Ad \le 0, \; h^T d = 1\}$！
> 1. $Q$ 绝对**有界**（若 $Q$ 有非零回收方向 $u$，必同时满足 $Au \le 0$ 与 $h^T u = 0$，与上面“严格恒正”直接矛盾！）；
> 2. 既然 $Q$ 有界，刚才第一招里“只有一头撞墙”的情况永远不会在 $Q$ 上发生——光靠“两头撞墙”就立刻证完 $Q = \operatorname{conv}(\operatorname{ext}(Q))$！
> 3. 而 $Q$ 的极点集 $R = \operatorname{ext}(Q)$，恰好一一对应于尖锥 $C(P)$ 的**全部极射线**！于是任何非零 $d \in C(P)$ 先缩放成 $d / (h^T d) \in Q = \operatorname{conv}(R)$，再乘回正标量 $h^T d > 0$，瞬间变成 $d \in \operatorname{cone}(R)$！
>
> **完美闭环！** 更妙的是，这个 $Q = \{d : Ad \le 0, \; (-\sum a_i)^T d = 1\}$ 还直接送了我们一套**可编程计算极射线的精确算法**——稍后 Python 实战就靠它自动抽出极射线！

> [!example]- 正式证明（$H \implies V$ 的完整自包含证明 + $V \implies H$ 思路导览，点击展开自测）
> **第一部分：证明 $P = \operatorname{conv}(V) + \operatorname{cone}(R)$（$H \implies V$ 方向）**
>
> **步骤 1（包含关系 $\operatorname{conv}(V) + \operatorname{cone}(R) \subseteq P$）**：
> 任取 $x = \sum_{i=1}^p \lambda_i v_i + \sum_{j=1}^q \mu_j r_j$（$\lambda_i \ge 0, \; \sum \lambda_i = 1, \; \mu_j \ge 0$）。因为 $Av_i \le b$ 且 $Ar_j \le 0$，直接展开：
>
> $$
> Ax = \sum_{i=1}^p \lambda_i (Av_i) + \sum_{j=1}^q \mu_j (Ar_j) \le \sum_{i=1}^p \lambda_i b + 0 = b,
> $$
>
> 故 $x \in P$。（若 $R = \emptyset$，约定 $\operatorname{cone}(\emptyset) = \{0\}$，同样成立。）
>
> **步骤 2（先证有界多胞体情形：$C(P) = \{0\} \implies P \subseteq \operatorname{conv}(V)$）**：
> 当 $P = \{x : Ax \le b\}$ 不含非零回收方向（$C(P) = \{0\}$，即有界多胞体）时，对任意 $x \in P$ 按 $n - \operatorname{rank}(A_{I(x)})$ 施归纳法：
> * 若 $\operatorname{rank}(A_{I(x)}) = n$，则 $x \in V \subseteq \operatorname{conv}(V)$。
> * 若 $\operatorname{rank}(A_{I(x)}) = k < n$，取 $d \ne 0$ 满足 $a_i^T d = 0 \; (\forall i \in I(x))$。因 $C(P) = \{0\}$，既不可能 $Ad \le 0$，也不可能 $A(-d) \le 0$，故两头均存在阻挡约束：
>
> $$
> t_+ := \min_{a_j^T d > 0} \frac{b_j - a_j^T x}{a_j^T d} > 0, \qquad t_- := \min_{a_j^T (-d) > 0} \frac{b_j - a_j^T x}{a_j^T (-d)} > 0.
> $$
>
>   令 $x^+ := x + t_+ d \in P$、$x^- := x - t_- d \in P$。同定理 2.4.1 可知 $\operatorname{rank}(A_{I(x^+)}) \ge k + 1$ 且 $\operatorname{rank}(A_{I(x^-)}) \ge k + 1$，由归纳假设有 $x^+, x^- \in \operatorname{conv}(V)$。又因为：
>
> $$
> x = \frac{t_-}{t_+ + t_-} x^+ + \frac{t_+}{t_+ + t_-} x^-,
> $$
>
>   且 $\operatorname{conv}(V)$ 是凸集，故 $x \in \operatorname{conv}(V)$！由此对一切有界多胞体均已严格证得 $P = \operatorname{conv}(V)$。
>
> **步骤 3（证明尖回收锥满足 $C(P) = \operatorname{cone}(R)$ 且 $R$ 有限）**：
> 因为 $P$ 不含直线，有 $\ker(A) = \{0\}$。定义 $h := -\sum_{i=1}^m a_i \in \mathbb{R}^n$。对任意 $d \in C(P) \setminus \{0\}$，有 $a_i^T d \le 0 \; (\forall i)$ 且不能全为零（否则 $d \in \ker(A) = \{0\}$），故严格有 $h^T d = -\sum_{i=1}^m a_i^T d > 0$。
> 构造截面多面体：
>
> $$
> Q := \bigl\{d \in \mathbb{R}^n : Ad \le 0, \;\; h^T d = 1\bigr\}.
> $$
>
> 若 $Q$ 存在非零回收方向 $u$，则 $Au \le 0$（即 $u \in C(P) \setminus \{0\}$）且 $h^T u = 0$，与 $h^T u > 0$ 矛盾！故 $Q$ 是**有界多胞体**。
> * 若 $C(P) = \{0\}$，则 $Q = \emptyset$，$R = \emptyset$，结论显然成立。
> * 若 $C(P) \ne \{0\}$，则 $Q$ 非空。记 $R := \operatorname{ext}(Q) = \{r_1, \dots, r_q\}$（由推论 2.2.3 知 $R$ 有限）。由步骤 2 知 $Q = \operatorname{conv}(R)$。
> * 下证 $r \in Q$ 是 $Q$ 的极点 **当且仅当** $r$ 生成 $C(P)$ 的极射线：
>   * ($\Rightarrow$) 若 $r \in \operatorname{ext}(Q)$ 且 $r = d_1 + d_2$（$d_1, d_2 \in C(P) \setminus \{0\}$），令 $\alpha_1 := h^T d_1 > 0, \; \alpha_2 := h^T d_2 > 0$，则 $\alpha_1 + \alpha_2 = h^T r = 1$，且 $r = \alpha_1 (d_1/\alpha_1) + \alpha_2 (d_2/\alpha_2)$ 为 $Q$ 中两点的严格凸组合，故 $d_1/\alpha_1 = d_2/\alpha_2 = r$，即 $d_1, d_2$ 均为 $r$ 的正倍数！
>   * ($\Leftarrow$) 若 $r \in Q$ 生成极射线且 $r = \lambda u + (1-\lambda) v$（$u, v \in Q, \; \lambda \in (0, 1)$），则 $\lambda u, (1-\lambda)v \in C(P) \setminus \{0\}$ 必均为 $r$ 的正倍数，两边作用 $h^T(\cdot) = 1$ 即得 $u = v = r$。
> * 最后，对任意 $d \in C(P) \setminus \{0\}$，令 $\alpha := h^T d > 0$，则 $d/\alpha \in Q = \operatorname{conv}(R)$，即 $d/\alpha = \sum_{j=1}^q \beta_j r_j$（$\beta_j \ge 0, \sum \beta_j = 1$），从而 $d = \sum_{j=1}^q (\alpha \beta_j) r_j \in \operatorname{cone}(R)$！故 $C(P) = \operatorname{cone}(R)$。
>
> **步骤 4（一般无界情形：$P \subseteq \operatorname{conv}(V) + \operatorname{cone}(R)$）**：
> 再次对任意 $x \in P$ 按 $n - \operatorname{rank}(A_{I(x)})$ 施归纳法：
> * 基例 $k = n$：$x \in V \subseteq \operatorname{conv}(V) + \operatorname{cone}(R)$。
> * 归纳步 $k < n$：取 $d \ne 0$ 满足 $a_i^T d = 0 \; (\forall i \in I(x))$。因 $P$ 不含直线，至少有一侧存在阻挡约束：
>   * 若 $+d$ 与 $-d$ 两侧均撞墙，同步骤 2 把 $x$ 写成两个高阶点 $x^+, x^-$ 的凸组合；因 $\operatorname{conv}(V) + \operatorname{cone}(R)$ 是两个凸集的闵可夫斯基和（仍为凸集），立得 $x \in \operatorname{conv}(V) + \operatorname{cone}(R)$。
>   * 若仅一侧撞墙（不妨设 $+d$ 不撞墙即 $d \in C(P)$，$-d$ 在 $t_- > 0$ 处撞墙停在 $x^- = x - t_- d$），则 $\operatorname{rank}(A_{I(x^-)}) \ge k + 1$。由归纳假设 $x^- \in \operatorname{conv}(V) + \operatorname{cone}(R)$，又由步骤 3 知 $t_- d \in C(P) = \operatorname{cone}(R)$，由于锥包对加法封闭，故 $x = x^- + t_- d \in \operatorname{conv}(V) + \operatorname{cone}(R)$！
>
> **第二部分：关于逆向（$V \implies H$）的证明路线**：
> 把 $x \in \operatorname{conv}(V) + \operatorname{cone}(R)$ 写成关于增广变量 $(x, \lambda, \mu) \in \mathbb{R}^{n+p+q}$ 的多面体：
>
> $$
> \tilde{P} = \left\{(x, \lambda, \mu) \;\middle|\; x - \sum_{i=1}^p \lambda_i v_i - \sum_{j=1}^q \mu_j r_j = 0, \;\; \sum_{i=1}^p \lambda_i = 1, \;\; \lambda \ge 0, \; \mu \ge 0\right\}.
> $$
>
> 目标集合恰好是 $\tilde{P}$ 向 $x$-坐标空间的**正交投影**！通过 **Fourier-Motzkin 变量消去法**（每次逐一消去一个 $\lambda_i$ 或 $\mu_j$，每次只产生有限条新的线性不等式）——或利用 [[co-ch04-s03-farkas-lemma-and-zero-sum-games|第 4.3 节：Farkas 引理与极锥对偶]]——立刻证得任意多面体的投影仍是有限半空间的交（即多面体）！ $\blacksquare$

---

### 4.4 无界性的极射线判据：一切悬念迎刃而解！

把 Minkowski-Weyl 分解 $x = \sum_{i=1}^p \lambda_i v_i + \sum_{j=1}^q \mu_j r_j$ 直接代入线性目标 $c^T x$：

$$
c^T x = \sum_{i=1}^p \lambda_i (c^T v_i) + \sum_{j=1}^q \mu_j (c^T r_j), \qquad \lambda_i \ge 0, \; \sum_{i=1}^p \lambda_i = 1, \; \mu_j \ge 0.
$$

不需要任何微积分，一眼就能看穿线性规划的全部命运：

> [!abstract] 推论 2.4.4（LP 有界性与最优解的极射线判据）
> 设不含直线的非空多面体 $P = \operatorname{conv}(V) + \operatorname{cone}(R)$，考虑 $\min_{x \in P} c^T x$：
> 1. **无界充要条件**：存在某条极射线 $r_j \in R$ 使得 **$c^T r_j < 0$**（此时沿 $v_1 + \mu r_j$ 令 $\mu \to +\infty$ 目标直坠 $-\infty$）；
> 2. **有界且极点最优充要条件**：对**所有**极射线 $r_j \in R$ 均有 **$c^T r_j \ge 0$**（此时必取 $\mu_j = 0$，且 $\min_{x \in P} c^T x = \min_{v \in V} c^T v$）。

---

## 5. 现实应用与 Python 计算实战

### 跨越整套优化双子星的两座宏伟殿堂

Minkowski-Weyl 定理绝不是放在博物馆里的陈列品，它是现代大规模优化里最核心的“引擎蓝图”：

1. **连续优化的巨型分解器——[[co-ch13-s01-dantzig-wolfe-and-column-generation|Dantzig-Wolfe 分解与列生成]]**：
   想象一家跨国航空公司或能源集团，下辖 $K$ 个独立业务部门，每个部门各自有一个局部多面体 $P_k$，同时全部部门共享几条总部的资金/碳排耦合约束 $\sum_{k=1}^K D_k x_k \le d_0$。把每个部门的局部可行域用 Minkowski-Weyl 展开成 $x_k = \sum_i \lambda_{k,i} v_{k,i} + \sum_j \mu_{k,j} r_{k,j}$ 后，总部不需要一次性枚举天文数字般的极点 $v_{k,i}$，只需发出内部影子价格，让各部门按需动态生成一个改善利润的新极点（一“列”）或新极射线即可！
2. **离散优化的圣杯——[[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap|整数凸包（Ideal Formulation）与割平面]]**：
   在整数规划 $\min \{c^T x : Ax \le b, \; x \in \mathbb{Z}^n\}$ 中，可行解是离散的整数点集 $S = P \cap \mathbb{Z}^n$。由 **Meyer 定理**（有理矩阵下 $\operatorname{conv}(S)$ 仍是多面体）与线性规划基本定理，只要我们能找出整数凸包 $\operatorname{conv}(S)$ 的 H-表示（即刻面不等式 / 割平面），直接跑普通 LP 就会**自动停在纯整数极点上**！整个组合多面体理论（[[do-ch07-s02-valid-inequalities-facets-and-cover-cuts|《离散与组合优化》第 7 章]]），本质上就是在追寻离散点集的 Minkowski-Weyl H-表示！

### Python 实战：无界多面体的极点/极射线自动提取、Minkowski-Weyl 分解与三类目标测试

下面构造一个斜向延伸的对称 2D **无界多面体**（两条极射线故意不与坐标轴平行，更具一般性！）：

$$
P = \left\{(x_1, x_2) \in \mathbb{R}^2 \;\middle|\; \begin{aligned}
x_1 - 2x_2 &\le 2, & x_1 + 2x_2 &\ge 6, \\
2x_1 + x_2 &\ge 6, & -2x_1 + x_2 &\le 2
\end{aligned}\right\}.
$$

我们的代码严格按照定理 2.4.3 的构造逻辑：
1. 自动提取全部极点 $V = \{(4,1), \; (2,2), \; (1,4)\}$；
2. 利用横切法向量 $h = -\sum a_i = (4, 4)$ 构造截面多胞体 $Q = \{d : Ad \le 0, \; h^T d = 1\}$，自动抽取出两条极射线 $r_1 = (2, 1)$ 与 $r_2 = (1, 2)$；
3. 对任意内部点 $x_{\text{sample}} = (6, 5)$ 显式求出其 Minkowski-Weyl 分解 $\sum \lambda_i v_i + \sum \mu_j r_j$；
4. 用推论 2.4.4 预判 3 类代表性目标向量（严格有界、沿 $r_2$ 无界、临界平行 $r_1$ 且整条射线最优），并与 `scipy.optimize.linprog` 实测结果逐一核对，最后画出完整 2D 几何图！

```python
import itertools
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import linprog

# 1. 构造不含直线的无界 2D 多面体 P = {x : A x <= b}
A = np.array([
    [ 1.0, -2.0],  #  x1 - 2x2 <=  2
    [-1.0, -2.0],  #  x1 + 2x2 >=  6
    [-2.0, -1.0],  # 2x1 +  x2 >=  6
    [-2.0,  1.0],  # -2x1 + x2 <=  2
])
b = np.array([2.0, -6.0, -6.0, 2.0])

# 2. 提取全部极点 V（求解所有两两直线交点并检验可行性）
V = []
for i, j in itertools.combinations(range(len(b)), 2):
    M = A[[i, j]]
    if abs(np.linalg.det(M)) < 1e-10:
        continue
    x_cand = np.linalg.solve(M, b[[i, j]])
    if np.all(A @ x_cand <= b + 1e-9):
        if not any(np.linalg.norm(x_cand - v) < 1e-8 for v in V):
            V.append(x_cand)
V = np.array(sorted(V, key=lambda p: -p[0]))

# 3. 提取全部极射线 R：利用定理 2.4.3 的截平面多胞体 Q = {d : A d <= 0, h^T d = 1}
h = -np.sum(A, axis=0)  # h = (4, 4)，对所有非零回收方向 d 恒有 h^T d > 0
R = []
for i in range(len(b)):
    M = np.vstack([A[i], h])
    if abs(np.linalg.det(M)) < 1e-10:
        continue
    d_cand = np.linalg.solve(M, np.array([0.0, 1.0]))
    if np.all(A @ d_cand <= 1e-9):
        scale = np.min(d_cand[d_cand > 1e-9])
        r_clean = d_cand / scale
        if not any(np.linalg.norm(r_clean - r) < 1e-8 for r in R):
            R.append(r_clean)
R = np.array(sorted(R, key=lambda p: -p[0]))

print("=== 无界多面体 P 的 Minkowski-Weyl 生成元 ===")
print("  极点集 V =", [(np.round(v, 4) + 0.0).tolist() for v in V])
print("  极射线 R =", [(np.round(r, 4) + 0.0).tolist() for r in R])

# 4. 验证 Minkowski-Weyl 分解：任取内部点 x_sample = (6, 5)，分解为 conv(V) + cone(R)
x_sample = np.array([6.0, 5.0])
A_eq = np.vstack([
    np.hstack([V.T, R.T]),
    np.array([[1.0, 1.0, 1.0, 0.0, 0.0]]),
])
b_eq = np.array([x_sample[0], x_sample[1], 1.0])
res_mw = linprog(np.zeros(5), A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
lam, mu = res_mw.x[:3] + 0.0, res_mw.x[3:] + 0.0
recon = lam @ V + mu @ R
print(f"\n=== Minkowski-Weyl 分解检验：x = {x_sample.tolist()} ===")
print(f"  凸权重 lambda = {(np.round(lam, 4) + 0.0).tolist()} (和 = {np.sum(lam):.4f})")
print(f"  锥权重 mu     = {(np.round(mu, 4) + 0.0).tolist()}")
print(f"  重构结果      = {(np.round(recon, 6) + 0.0).tolist()}, 误差 = {np.linalg.norm(recon - x_sample):.2e}")

# 5. 测试三类目标向量：有界唯一最优 vs 沿极射线无界 vs 临界平行极射线（整条射线最优）
print("\n=== 推论 2.4.4 检验：c^T r_j 符号 vs scipy.optimize.linprog 实测 ===")
cases = [
    ("情形 1（严格有界）", np.array([ 1.0,  1.0])),
    ("情形 2（沿 r2 无界）", np.array([ 1.0, -1.0])),
    ("情形 3（临界平行 r1）", np.array([-1.0,  2.0])),
]
for name, c in cases:
    ray_dots = (R @ c) + 0.0
    min_v_idx = int(np.argmin(V @ c))
    res = linprog(c, A_ub=A, b_ub=b, bounds=(None, None), method="highs")
    if np.any(ray_dots < -1e-9):
        pred = "无界 (-inf)"
    else:
        pred = f"有界，极点最优值 = {(V[min_v_idx] @ c):.2f} (在 {V[min_v_idx].tolist()})"
    if res.status == 0:
        actual = f"最优解 {(np.round(res.x, 4) + 0.0).tolist()}, 最优值 = {res.fun:.2f}"
    elif res.status == 3:
        actual = "HiGHS 报告 Unbounded (status=3)"
    else:
        actual = f"status={res.status}"
    print(f"  {name} c={c.tolist()}, c^T R={(np.round(ray_dots, 2) + 0.0).tolist()}")
    print(f"    理论预判: {pred}")
    print(f"    求解实测: {actual}")

# 6. 可视化无界多面体、极点 V、极射线 R、有界支撑线与无界下降方向
fig, ax = plt.subplots(figsize=(6.8, 5.6))
poly_vis = np.array([
    [10.0, 4.0],
    [4.0, 1.0],
    [2.0, 2.0],
    [1.0, 4.0],
    [4.0, 10.0],
    [10.0, 10.0],
])
ax.fill(poly_vis[:, 0], poly_vis[:, 1], alpha=0.20, color="steelblue", label="Unbounded polyhedron P")
ax.plot([10, 4, 2, 1, 4], [4, 1, 2, 4, 10], color="navy", lw=2)

for i, v in enumerate(V, start=1):
    ax.scatter(v[0], v[1], color="forestgreen", s=80, zorder=6)
    ax.annotate(f"$v_{i}({v[0]:.0f},{v[1]:.0f})$", v, xytext=(-42, -14), textcoords="offset points", fontsize=9)

ax.quiver(4, 1, 2, 1, angles="xy", scale_units="xy", scale=0.6, color="darkorange", width=0.009,
          label=r"Extreme ray $r_1=(2,1)$")
ax.quiver(1, 4, 1, 2, angles="xy", scale_units="xy", scale=0.6, color="crimson", width=0.009,
          label=r"Extreme ray $r_2=(1,2)$")

xg = np.linspace(0, 6, 100)
ax.plot(xg, 4 - xg, ls=":", color="forestgreen", lw=2, label=r"Case 1 optimal line $x_1+x_2=4$ at $v_2$")
ax.annotate(r"Case 2: $c^{(2)T}r_2 = -1 < 0$" + "\nunbounded along $r_2$",
            xy=(3.0, 8.0), xytext=(4.8, 7.6),
            arrowprops=dict(arrowstyle="->", color="crimson"), fontsize=8.5, color="crimson")

ax.set_xlim(0, 9.5); ax.set_ylim(0, 9.5)
ax.set_xlabel(r"$x_1$"); ax.set_ylabel(r"$x_2$")
ax.set_title("Unbounded Polyhedron: Extreme Points, Extreme Rays & LP Dichotomy")
ax.legend(loc="lower right", fontsize=8); ax.grid(alpha=0.25)
plt.tight_layout(); plt.show()
```

**实测输出解读**：

```text
=== 无界多面体 P 的 Minkowski-Weyl 生成元 ===
  极点集 V = [[4.0, 1.0], [2.0, 2.0], [1.0, 4.0]]
  极射线 R = [[2.0, 1.0], [1.0, 2.0]]

=== Minkowski-Weyl 分解检验：x = [6.0, 5.0] ===
  凸权重 lambda = [0.3333, 0.0, 0.6667] (和 = 1.0000)
  锥权重 mu     = [2.0, 0.0]
  重构结果      = [6.0, 5.0], 误差 = 0.00e+00

=== 推论 2.4.4 检验：c^T r_j 符号 vs scipy.optimize.linprog 实测 ===
  情形 1（严格有界） c=[1.0, 1.0], c^T R=[3.0, 3.0]
    理论预判: 有界，极点最优值 = 4.00 (在 [2.0, 2.0])
    求解实测: 最优解 [2.0, 2.0], 最优值 = 4.00
  情形 2（沿 r2 无界） c=[1.0, -1.0], c^T R=[1.0, -1.0]
    理论预判: 无界 (-inf)
    求解实测: HiGHS 报告 Unbounded (status=3)
  情形 3（临界平行 r1） c=[-1.0, 2.0], c^T R=[0.0, 3.0]
    理论预判: 有界，极点最优值 = -2.00 (在 [4.0, 1.0])
    求解实测: 最优解 [4.0, 1.0], 最优值 = -2.00
```

> [!important] 细品情形 3 的边界智慧！
> * **Minkowski-Weyl 手算核验**：点 $(6, 5)$ 被精确拆成 $\frac{1}{3}(4, 1) + \frac{2}{3}(1, 4) + 2(2, 1) = (2, 3) + (4, 2) = (6, 5)$！
> * **情形 2（无界）**：目标 $c^{(2)} = (1, -1)$ 虽然在极射线 $r_1 = (2, 1)$ 上满足 $c^T r_1 = +1 > 0$，但只要**有一条**极射线 $r_2 = (1, 2)$ 满足 $c^T r_2 = -1 < 0$，整道问题就沿 $r_2$ 一泻千里跌向 $-\infty$！
> * **情形 3（临界平行）**：目标 $c^{(3)} = (-1, 2)$ 与极射线 $r_1 = (2, 1)$ 精确正交（$c^T r_1 = 0$），此时整条无界射线 $\{(4, 1) + \mu(2, 1) : \mu \ge 0\}$ 上的**无穷多个点**全都是全局最优解（目标值恒等于 $-2$），但全局最优依然稳稳在**极点 $v_1 = (4, 1)$** 处取到！

---

## 6. 分层思考题（Exercises）

### A. 几何直觉与反例辨析
1. 为什么线性规划基本定理（定理 2.4.2）要求“$P$ **不含直线**”？请举出一个**含直线**的非空多面体 $P \subseteq \mathbb{R}^2$ 和一个目标向量 $c \in \mathbb{R}^2$，使得 $\min_{x \in P} c^T x$ 确实存在有限全局最优解，但该最优解**不可能**在极点处取到！
   > [!tip]- 思路提示
   > 取无限水平带 $P = \{(x_1, x_2) : 0 \le x_2 \le 1\}$，目标 $\min x_2$！全局最优值 $0$ 在整条底线 $x_2 = 0$ 上全都达到，但 $P$ 根本没有任何极点！如果把目标改为 $\min x_1$ 则直接无界。
2. 对比非凸或非线性优化问题：下面两个问题都在闭凸集上最小化连续凸函数，为什么它们都**不满足**“有下界必在极点达到全局最优”的线性规划奇迹？
   * **(a)** $\min \{x^2 : -1 \le x \le 1\}$（最优解在哪里？）；
   * **(b)** $\min \{e^{-x} : x \ge 0\}$（下确界是多少？取得到吗？）。

### B. 严格证明
3. **（最优解集本身也是一个多面体，且可由最优极点与最优极射线生成！）** 设非空不含直线多面体 $P = \operatorname{conv}(V) + \operatorname{cone}(R)$ 上 $\min_{x \in P} c^T x$ 达到有限最优值 $v^*$。定义最优解集 $P^* := \{x \in P : c^T x = v^*\}$。利用 Minkowski-Weyl 表示定理严格证明：
   * **(a)** $P^*$ 是 $P$ 的一个面（本身也是多面体）；
   * **(b)** $P^* = \operatorname{conv}(V^*) + \operatorname{cone}(R^*)$，其中 $V^* = \{v \in V : c^T v = v^*\}$ 为全体最优极点，$R^* = \{r \in R : c^T r = 0\}$ 为全体与 $c$ 正交的极射线！
   > [!tip]- 思路提示
   > 任取 $x = \sum \lambda_i v_i + \sum \mu_j r_j \in P$，计算 $c^T x - v^* = \sum_i \lambda_i (c^T v_i - v^*) + \sum_j \mu_j (c^T r_j)$。注意到括号内每一项都**非负**（因 $c^T v_i \ge v^*$ 且有界性保证 $c^T r_j \ge 0$）！非负加权和等于 $0$ 当且仅当凡 $c^T v_i > v^*$ 者必有 $\lambda_i = 0$，且凡 $c^T r_j > 0$ 者必有 $\mu_j = 0$！
4. **（标准型下的极射线代数刻画）** 设标准型多面体 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$ 非空。
   * **(a)** 写出它的回收锥 $C(P_{\text{std}})$；
   * **(b)** 证明 $P_{\text{std}}$ 是有界多胞体，当且仅当齐次系统 $\{Ad = 0, \; d \ge 0\}$ 仅有零解 $d = 0$；
   * **(c)** 结合定理 2.4.3 证明中的截平面技巧（取 $h = \mathbf{1} = (1, \dots, 1)^T$，为什么对标准型不需要 $-\sum a_i$ 而直接用 $\mathbf{1}^T d = 1$ 就够了？），证明 $r \in C(P_{\text{std}}) \setminus \{0\}$ 是极射线当且仅当其正分量列组 $\{A_j : r_j > 0\}$ 的秩等于 $|\{j : r_j > 0\}| - 1$（即极小线性相关列组）！
   > [!tip]- 思路提示
   > 对任意非零 $d \ge 0$，自然恒有 $\mathbf{1}^T d = \sum_{j=1}^n d_j > 0$！于是截面多胞体 $Q = \{d \ge 0 : Ad = 0, \; \mathbf{1}^T d = 1\}$ 恰是一个含 $m + 1$ 条等式的标准型多面体！应用定理 2.2.2 立刻得到极点的正分量列在增广矩阵 $\begin{bmatrix} A \\ \mathbf{1}^T \end{bmatrix}$ 中线性无关，从而在原矩阵 $A$ 中具有恰为一维的零空间！
5. **（凸目标最大化也在极点取到！）** 设 $f: \mathbb{R}^n \to \mathbb{R}$ 是任意**凸函数**（不必是线性的！例如 $f(x) = \|x\|_2^2$），$P = \operatorname{conv}(V)$ 为非空有界多胞体。利用 Minkowski-Weyl 表示定理（$P = \operatorname{conv}(V)$）与凸函数的 Jensen 不等式，两行证明：$\max_{x \in P} f(x)$ 必在某个极点 $v \in V$ 处取到！（注意：在多胞体上**最大化**凸函数容易找极点，但一般很难，因为可能有指数多局部极大极点；而**最小化**凸函数才是第 6 章的凸优化主战场！）

### C. Python 建模实验
6. 利用本节代码中的无界多面体 $P$，把极射线集合 $R = \{(2, 1), \; (1, 2)\}$ 的**极锥（Polar / Dual Cone）**可视化出来：
   * 扫描角度 $\theta \in [0, 2\pi)$，令目标向量 $c(\theta) = (\cos\theta, \sin\theta)$；
   * 对每个角度 $\theta$，用 `scipy.optimize.linprog` 判定问题是有界（记录最优极点是 $v_1, v_2$ 还是 $v_3$）还是无界；
   * 在极坐标图或单位圆上用 4 种颜色标出每个 $\theta$ 的结局（绿=$v_1$ 最优、蓝=$v_2$ 最优、紫=$v_3$ 最优、红=无界），亲眼观察“**法锥扇形剖分（Normal Fan）**”——你会发现有界角度区域恰好精确对应 $\{c : c^T r_1 \ge 0 \text{ 且 } c^T r_2 \ge 0\}$，而被 $v_1, v_2, v_3$ 瓜分的三个扇区无缝拼满整个有界锥！

---

## 本章总结与下章预告

恭喜你走完了第 2 章《多面体几何与线性规划基本定理》的壮丽全景！让我们回眸这四节如何环环相扣、浑然一体：

* **2.1 节**：建立 H-表示（闭半空间交）与 V-表示（凸包），证明多面体恒为闭凸集与 Carathéodory $n+1$ 点降维定理；
* **2.2 节**：铸就“顶点 $\iff$ 极点 $\iff$ BFS”三位一体桥梁，并将极点精确化为标准型可逆基矩阵 $A_B$；
* **2.3 节**：揭示退化（多基同点）与多面体维数 $\dim(P) = n - \operatorname{rank}(A^=)$，提前拆解算法空转与影子价格分裂的秘密；
* **2.4 节**：一举证明极点存在定理、线性规划基本定理与 Minkowski-Weyl 表示定理，把连续优化彻底转化为有限极点上的寻宝游戏！

既然已经铁证如山——**最优解必定藏在某一个极点（BFS）上**，而暴力穷举全部 $\binom{n}{m}$ 个基又会遭遇组合爆炸——那么下一个历史性的问题自然呼之欲出：**我们怎样从一个极点出发，沿着多面体的棱边一步步严格降低目标值，高速直奔全局最优极点？**

迈入第 3 章 [[co-ch03-s01-simplex-geometry-and-reduced-costs|第 3.1 节：沿多面体棱爬坡——基方向、比值检验与检验数]]，我们将亲手点燃 20 世纪十大算法之一——**单纯形法（The Simplex Method）**的引擎！
