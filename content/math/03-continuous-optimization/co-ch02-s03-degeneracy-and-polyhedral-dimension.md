---
title: "2.3 退化、冗余约束与多面体维数"
book: continuous-optimization
part: "Part I"
chapter: "02"
section: "03"
type: section
mastery: todo
aliases:
  - "Degeneracy"
  - "Redundant Constraints"
  - "Implicit Equalities"
  - "Polyhedral Dimension"
  - "退化与多面体维数"
prerequisites:
  - "[[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls]]"
  - "[[co-ch02-s02-extreme-points-vertices-and-bfs]]"
  - "[[la-ch03-s02-independence-span-and-basis]]"
  - "[[la-ch03-s03-rank-nullity-and-four-subspaces]]"
bridges:
  - "[[co-ch02-s04-fundamental-theorem-and-minkowski-weyl]]"
  - "[[co-ch03-s03-cycling-and-anti-cycling-rules]]"
  - "[[co-ch04-s04-dual-simplex-and-sensitivity-analysis]]"
  - "[[do-ch07-s02-valid-inequalities-facets-and-cover-cuts]]"
tags:
  - math/continuous-optimization
  - math/polyhedral-geometry
  - math/degeneracy
  - math/linear-programming
updated: 2026-12-12
---

# 第 2 章 第 3 节：退化、冗余约束与多面体维数（Degeneracy, Redundant Constraints, and Polyhedral Dimension）

> [!quote] George B. Dantzig，《Linear Programming and Extensions》（1963）
> “在随机生成的抽象问题里，退化似乎是个微不足道的几何巧合；但在真实世界的运输、指派与网络调度问题里，退化不是例外——它几乎是常态。”

---

## 1. 历史与现实引子：吉萨大金字塔尖顶上的“过约束魔咒”

想象你站在埃及吉萨大金字塔的正下方，仰望它那座笔直刺向天空的尖顶。
在三维空间 $\mathbb{R}^3$ 里，要唯一钉死一个点，理论上只需要 **3 张平面**（就像立方体的每一个角，都是前、左、顶三张面交出来的）。然而金字塔的尖顶却违反了这个“恰到好处”的常规——整整 **4 张倾斜的三角形侧面**同时交汇在了那一个几何点上！

在多面体几何里，这种“**超过 $n$ 条约束平面偏偏撞在同一个顶点上**”的现象，叫做**退化（Degeneracy）**。

最初，当 Dantzig 在 1947 年提出单纯形法时，许多人以为退化只是教科书里罕见的巧合：“三条直线在平面上交于同一点？随便把其中一条直线平移 $0.0001$ 毫米就拆开了嘛！”
然而很快，两盆冷水把乐观情绪浇得透心凉：

1. **算法的噩梦——原地空转与死循环（1951–1955）**：**Alan Hoffman（1953）**与 **E. M. L. Beale（1955）**相继构造出精确反例证明：在退化顶点处，同一个几何点背后藏着多个不同的代数基！单纯形法换基时可能沿着零步长在同一顶点反复兜圈子，永远跳不出来——这就是臭名昭著的[[co-ch03-s03-cycling-and-anti-cycling-rules|单纯形死循环（Cycling）]]。
2. **经济学的分裂——影子价格不再唯一**：更令人意外的是，如果工厂排产或电网调度的最优解恰好落在退化顶点上，同一个最优点对应的多个代数基会算出**截然不同的对偶乘子（影子价格）**！此时，给同一项紧约束多加 $1$ 单位配额的边际收益（**右影子价格**）与减少 $1$ 单位配额的边际损失（**左影子价格**）会突然撕裂开来，彻底颠覆初学者“每条紧约束只有一个影子价格”的直觉！
3. **工业界的常态**：在离散优化的[[do-ch02-s03-min-cost-flow-and-network-simplex|网络流]]、[[do-ch03-s02-weighted-matching-and-hungarian-algorithm|二分图指派问题]]与大规模机组排班模型里，由于高度对称的 $0\text{-}1$ 矩阵结构，超过 **$90\%$ 的顶点都是严重退化的**。

此外，现实建模中还常常潜伏着两类“几何变形”：删掉也丝毫不影响可行域的**冗余约束（Redundant Constraints）**，以及两条反向不等式（如 $x_1 + x_2 \le 4$ 与 $x_1 + x_2 \ge 4$）暗中把整个高维多面体压扁进低维超平面的**隐含等式（Implicit Equalities）**。本节将为你一次性打通**退化、冗余与多面体有效维数**的全部理论与计算实证！

---

## 2. 背景补给站：仿射无关、秩-零化度定理与标准型基

> [!info]- 背景补给（线代与多面体速查）：本节用到的 3 个基础概念
> 1. **仿射无关（Affine Independence）**：称 $\mathbb{R}^n$ 中的 $k + 1$ 个点 $v_0, v_1, \dots, v_k$ 是**仿射无关的**，如果 $k$ 个位移向量 $v_1 - v_0, \; v_2 - v_0, \; \dots, \; v_k - v_0$ 是线性无关的（等价地，增广向量 $\binom{v_0}{1}, \dots, \binom{v_k}{1} \in \mathbb{R}^{n+1}$ 线性无关）。例如：2 个不同点确定 1 维直线，3 个不共线点确定 2 维平面，4 个不共面点确定 3 维空间。
> 2. **秩-零化度定理**（详参 [[la-ch03-s03-rank-nullity-and-four-subspaces|《线性代数》第 3.3 节]]）：对任意矩阵 $A^= \in \mathbb{R}^{r \times n}$，其齐次解空间（零空间）的维数满足：
>
> $$
> \dim\bigl(\ker(A^=)\bigr) = n - \operatorname{rank}(A^=).
> $$
>
>    因此非齐次线性方程组 $A^= x = b^=$（有解时）的解集是一个仿射子空间 $\hat{x} + \ker(A^=)$，其维数精确等于 $n - \operatorname{rank}(A^=)$！
> 3. **标准型 BFS 的基矩阵刻画**（回顾 [[co-ch02-s02-extreme-points-vertices-and-bfs|定理 2.2.2]]）：在 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$（$\operatorname{rank}(A) = m$）中，$x^*$ 是 BFS 当且仅当存在 $m \times m$ 可逆子阵 $A_B$ 使 $x_B^* = A_B^{-1} b \ge 0$ 且 $x_N^* = 0$，且其正分量下标集满足 $S_+(x^*) = \{j : x_j^* > 0\} \subseteq B$。

---

## 3. 直觉与核心定义：退化、多基现象、冗余约束与多面体维数

### 3.1 一般型与标准型下的退化（Degeneracy）

回顾 [[co-ch02-s02-extreme-points-vertices-and-bfs|第 2.2 节]]：在 $n$ 维多面体 $P = \{x \in \mathbb{R}^n : a_i^T x \le b_i \; (i \in M_1), \; a_i^T x = b_i \; (i \in M_2)\}$ 中，成为基本解 $x^*$ 要求有效约束集合 $I(x^*) = \{i \in M : a_i^T x^* = b_i\}$ 至少包含 **$n$ 条**线性无关约束（因此必然有 $|I(x^*)| \ge n$）。

> [!abstract] 定义 2.3.1（退化基本解 / Degenerate Basic Solution）
> 1. **一般型定义**：设 $x^* \in \mathbb{R}^n$ 是多面体 $P$ 的一个基本解。若在 $x^*$ 处有效的约束总数**严格大于空间维数 $n$**，即：
>
> $$
> \bigl|I(x^*)\bigr| > n,
> $$
>
>    则称 $x^*$ 为**退化基本解（Degenerate Basic Solution）**；若同时满足 $x^* \in P$，则称为**退化基本可行解（Degenerate BFS）**。反之，若 $|I(x^*)| = n$，则称 $x^*$ 为**非退化（Non-degenerate）**基本解。
> 2. **标准型定义**：对标准型多面体 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$（$A \in \mathbb{R}^{m \times n}, \; \operatorname{rank}(A) = m$），称基本可行解 $x^* \in P_{\text{std}}$ 为**退化的**，如果 $x^*$ 中**严格大于零的分量个数少于 $m$ 个**（等价于其任意对应基中至少有一个基变量取值为 $0$，详见定理 2.3.1）。

**生动几何对比——3D 立方体 vs 3D 金字塔**：
* **非退化（3D 立方体 $[0, 1]^3$）**：在任意一个角如 $(1, 1, 1)$ 处，仅有 $x_1 = 1, \; x_2 = 1, \; x_3 = 1$ 共 $3 = n$ 条约束有效，不多不少。删掉其中任何一条都会失去定点能力，所以该顶点在标准型下只对应**唯一一个基**。
* **退化（3D 正四棱锥金字塔）**：取底面为正方形 $[1, 3] \times [1, 3] \times \{0\}$、尖顶在 $(2, 2, 1)$ 的正四棱锥：
  * 侧面 1：$x_1 + x_3 \le 3$；
  * 侧面 2：$-x_1 + x_3 \le -1$；
  * 侧面 3：$x_2 + x_3 \le 3$；
  * 侧面 4：$-x_2 + x_3 \le -1$；
  * 底面：$x_3 \ge 0$。
  在尖顶 $(2, 2, 1)$ 处，**4 个侧面全部取等号**（$|I(x^*)| = 4 > 3$）！只需从这 4 个侧面里任选 3 个就能唯一解出 $(2, 2, 1)$，因此一共有 $\binom{4}{3} = 4$ 个截然不同的代数基，却全都指向**同一个几何点 $(2, 2, 1)$**！

> [!warning] 极其关键的细节：退化是“表示方式”的性质，还是“几何集合”的性质？
> 答案令人惊讶——**两者兼有！**
> * **本质几何退化**：像 3D 正四棱锥的尖顶 $(2, 2, 1)$，4 个侧面全都是金字塔不可或缺的真实边界（删掉任何一面都会把金字塔切坏！），因此无论你怎么精简约束，尖顶处的退化都**无法通过删约束消除**！
> * **人为冗余导致的退化**：在 2D 单位正方形 $[0, 1]^2$ 上，如果建模工程师多手加了一条看似无害的不等式 $x_1 + x_2 \le 2$，它根本没有切掉正方形任何一块面积，却恰好擦过了右上角顶点 $(1, 1)$！结果原本非退化的顶点 $(1, 1)$ 瞬间变成了 3 线共点的退化顶点！删去这条冗余约束，退化立刻消失。

---

### 3.2 冗余约束、隐含等式与多面体有效维数

刚才正方形上的 $x_1 + x_2 \le 2$ 引出了多面体结构分析中两个极其重要的概念——**冗余约束**与**隐含等式**。它们在 [[do-ch07-s02-valid-inequalities-facets-and-cover-cuts|《离散与组合优化》第 7.2 节：有效不等式与刻面（Facets）]] 中也将扮演核心角色！

> [!abstract] 定义 2.3.2（冗余约束与隐含等式 / Redundant Constraints and Implicit Equalities）
> 设非空多面体 $P = \{x \in \mathbb{R}^n : a_i^T x \le b_i, \; i = 1, \dots, m\}$：
> 1. **冗余约束（Redundant Constraint）**：若将第 $k$ 条不等式从系统中删除后，剩余 $m - 1$ 条不等式定义的多面体与原 $P$ **完全相同**，即：
>
> $$
> \bigl\{x \in \mathbb{R}^n : a_i^T x \le b_i, \; \forall i \ne k\bigr\} = P,
> $$
>
>    则称第 $k$ 条约束是**冗余的**。
> 2. **隐含等式（Implicit Equality）**：若对**整个多面体中的每一点** $x \in P$ 恒有 $a_i^T x = b_i$，则称第 $i$ 条不等式为 $P$ 的一条**隐含等式**。
>    将约束下标集 $\{1, \dots, m\}$ 划分为互斥的两部分：
>    * **隐含等式集** $I^= := \{i : a_i^T x = b_i, \; \forall x \in P\}$，对应子系统记为 $A^= x = b^=$；
>    * **非隐含等式集** $I^< := \{1, \dots, m\} \setminus I^=$（即对每个 $i \in I^<$，至少存在一点 $x^{(i)} \in P$ 使 $a_i^T x^{(i)} < b_i$），对应子系统记为 $A^< x \le b^<$。

> [!abstract] 定义 2.3.3（多面体的维数 / Dimension of a Polyhedron）
> 设 $P \subseteq \mathbb{R}^n$ 为非空多面体。定义 $P$ 的**维数** $\dim(P)$ 为 $P$ 中所含最大仿射无关点集的点数减 $1$（等价地，等于其仿射包 $\operatorname{aff}(P)$ 作为平移线性子空间的维数）：
>
> $$
> \dim(P) := \max\bigl\{k \ge 0 : \exists \, v_0, v_1, \dots, v_k \in P \text{ 仿射无关}\bigr\}.
> $$
>
> 约定空集维数为 $\dim(\emptyset) = -1$。若 $\dim(P) = n$，则称 $P$ 为**满维多面体（Full-Dimensional Polyhedron）**。

**直觉速判**：
* 一个单点 $\{x_0\} \subseteq \mathbb{R}^3$：$\dim(P) = 0$；
* 三维空间里的一条线段：$\dim(P) = 1$；
* 嵌入在 $\mathbb{R}^3$ 里的标准单纯形 $\Delta_2 = \{x \in \mathbb{R}^3 : x_1 + x_2 + x_3 = 1, \; x \ge 0\}$：虽然写在 3 维坐标里，但它是一张 2 维三角形薄片，有 $1$ 条隐含等式 $x_1 + x_2 + x_3 = 1$，所以 $\dim(\Delta_2) = 3 - 1 = 2$！
* 3D 正四棱锥：内部有体积极值空间，没有任何隐含等式（$I^= = \emptyset$），所以它是**满维多面体**，$\dim(P) = 3 - 0 = 3$！

---

## 4. 核心定理：标准型退化刻画与多面体维数公式

### 4.1 定理 2.3.1：标准型下退化的代数本质

> [!abstract] 定理 2.3.1（标准型下退化的等价刻画）
> 设标准型多面体 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$（$A \in \mathbb{R}^{m \times n}, \; \operatorname{rank}(A) = m$），$x^* \in P_{\text{std}}$ 是一个基本可行解。则以下三个命题等价：
> 1. **$x^*$ 在一般型约束系统 $\{Ax = b, \; -x \le 0\}$ 中是退化的**（即有效约束总数 $|I(x^*)| > n$）；
> 2. **$x^*$ 的严格正分量个数少于 $m$**，即 $|\{j : x_j^* > 0\}| < m$；
> 3. **对 $x^*$ 的任意一个（以及存在一个）对应基 $B$**（满足 $|B| = m$、$A_B$ 可逆、$x_N^* = 0$），**至少存在一个基变量取值为零**（即 $\exists i \in B$ 使 $x_i^* = 0$）。

> [!tip] 草稿思维（Scratchwork：一条加法恒等式秒杀全部等价性！）
> 在标准型约束 $Ax = b$（$m$ 条等式）与 $x_j \ge 0$（$n$ 条非负不等式）里，数一数在 $x^*$ 处到底有多少条约束取等号！
> 记 $p = |\{j : x_j^* > 0\}|$ 为严格正分量的个数，那么零分量的个数就是 $n - p$！
> 于是有效约束总数恰好等于：
>
> $$
> \bigl|I(x^*)\bigr| = \underbrace{m}_{\text{全部 } Ax = b} + \underbrace{(n - p)}_{\text{取零的 } x_j = 0} = n + (m - p).
> $$
>
> 盯着右边的 $n + (m - p)$ 看一秒钟：
> $|I(x^*)| > n \iff m - p > 0 \iff p < m$！
> 再因为任何对应基 $B$ 都有恰好 $m$ 个变量且必须包住全部 $p$ 个严格正变量（$S_+ \subseteq B$），所以剩下的 $m - p$ 个基变量全都是零！当且仅当 $p < m$ 时，基变量里至少冒出 $m - p \ge 1$ 个“零值基变量”！

> [!example]- 正式证明（点击展开自测）
> 记正分量下标集 $S_+ := \{j \in \{1, \dots, n\} : x_j^* > 0\}$，零分量下标集 $Z := \{j \in \{1, \dots, n\} : x_j^* = 0\}$，记 $p := |S_+|$。显然 $S_+ \cap Z = \emptyset$ 且 $|S_+| + |Z| = n$，故 $|Z| = n - p$。
>
> 在标准型约束系统 $\{a_i^T x = b_i \; (i=1,\dots,m), \; -e_j^T x \le 0 \; (j=1,\dots,n)\}$ 中，$m$ 条等式全部有效，非负约束中恰有 $Z$ 中的 $|Z|$ 条有效，因此有效约束总数为：
>
> $$
> \bigl|I(x^*)\bigr| = m + |Z| = m + (n - p) = n + (m - p).
> $$
>
> 由此立得 $(1) \iff (2)$：
>
> $$
> \bigl|I(x^*)\bigr| > n \iff m - p > 0 \iff p < m.
> $$
>
> 接着证明 $(2) \iff (3)$：设 $B \subseteq \{1, \dots, n\}$ 是对应于 $x^*$ 的任意一个基（由定理 2.2.2 至少存在一个这样的基），满足 $|B| = m$、$A_B$ 可逆且 $x_N^* = 0$（$N = \{1, \dots, n\} \setminus B$）。
> 因为 $x_N^* = 0$，凡满足 $x_j^* > 0$ 的下标必不在 $N$ 中，即 $S_+ \subseteq B$。于是基集合 $B$ 中取零值的下标集合 $B \cap Z = B \setminus S_+$ 的元素个数为：
>
> $$
> |B \cap Z| = |B| - |S_+| = m - p.
> $$
>
> 注意这个数目 $m - p$ **完全独立于基 $B$ 的选择**！因此：
> * 若 $p < m$，则对**任意**对应基 $B$ 均有 $|B \cap Z| = m - p \ge 1$（必存在零值基变量）；
> * 反之，若**存在**某个对应基 $B$ 含零值基变量，则 $m - p = |B \cap Z| \ge 1 \implies p < m$。
>
> 综上，$(1) \iff (2) \iff (3)$。 $\blacksquare$

> [!warning] 严谨避坑注记：“退化”一定意味着“存在多个不同基”吗？
> 几乎总是，但**存在极少数例外**！
> * **反例**：考虑 $n = m = 2$、$A = I_2$、$b = (0, 0)^T$ 的单点多面体 $\{x \in \mathbb{R}^2 : x_1 = 0, \; x_2 = 0, \; x \ge 0\}$。在 $x^* = (0, 0)$ 处有 $p = 0 < m = 2$（退化！），但矩阵 $A$ 总共只有 $2$ 列，不存在非基变量，因此全空间仅有一个基 $B = \{1, 2\}$！
> * **精确条件**：当且仅当可以把某一个零值基变量 $i \in B \cap Z$ 与某一个非基变量 $j \in N$ 互换后仍保持基矩阵列满秩（即 $A_B^{-1} A_j$ 在下标 $i$ 处的分量非零）时，同一个退化 BFS 才会裂变出多个不同的可行基。而在我们下面的 3D 金字塔及绝大多数实际 LP 里，这个条件天然成立，因而退化点立刻引发“多基同点”现象！

---

### 4.2 定理 2.3.2：多面体维数公式 $\dim(P) = n - \operatorname{rank}(A^=)$

怎么把肉眼看不见的高维多面体“有效维数”精确算出来？下面这条经典定理给出了堪称完美的线性代数公式！

> [!abstract] 定理 2.3.2（多面体维数定理 / Polyhedral Dimension Theorem）
> 设非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$，将其约束划分为隐含等式子系统 $A^= x = b^=$（下标集 $I^=$）与非隐含等式子系统 $A^< x \le b^<$（下标集 $I^<$）。则：
> 1. **严格相对内点存在性**：存在一点 $\hat{x} \in P$，同时对所有 $i \in I^<$ 严格满足 $a_i^T \hat{x} < b_i$（并满足 $A^= \hat{x} = b^=$）；
> 2. **仿射包精确刻画**：$\operatorname{aff}(P) = \{x \in \mathbb{R}^n : A^= x = b^=\}$；
> 3. **多面体维数公式**：
>
> $$
> \dim(P) = n - \operatorname{rank}(A^=).
> $$
>
> *(注：若 $I^= = \emptyset$，约定 $\operatorname{rank}(A^=) = 0$，此时 $P$ 为满维多面体 $\dim(P) = n$。)*

> [!tip] 草稿思维（Scratchwork：把所有“单挑成功者”取平均，瞬间合成全能内点！）
> 证明这条定理只有两步神来之笔：
> 1. **合成全能相对内点 $\hat{x}$**：按 $I^<$ 的定义，每一条非隐含等式 $i \in I^<$ 都各自存在一个“见证点” $x^{(i)} \in P$，能让它**单独**取严格不等式 $a_i^T x^{(i)} < b_i$（对其他约束至少满足 $\le$）。把这 $|I^<|$ 个点全部加起来取个**算术平均**（凸组合）：
>
> $$
> \hat{x} := \frac{1}{|I^<|} \sum_{j \in I^<} x^{(j)} \in P.
> $$
>
>    因为 $P$ 是凸集，$\hat{x} \in P$；而且对每一条 $i \in I^<$，求和里至少有第 $i$ 项严格小于 $b_i$、其余项全都 $\le b_i$，一平均下来立刻**全部严格小于 $b_i$**！
> 2. **在零空间 $\ker(A^=)$ 里向各个方向迈出一小步**：设 $k = n - \operatorname{rank}(A^=) = \dim(\ker(A^=))$，在 $\ker(A^=)$ 中取一组基 $d_1, \dots, d_k$。从全能内点 $\hat{x}$ 出发，因为每条非隐含等式 $i \in I^<$ 都有严格正余量 $b_i - a_i^T \hat{x} > 0$，只要步长 $\varepsilon > 0$ 足够小，所有 $k$ 个扰动点 $\hat{x} + \varepsilon d_1, \dots, \hat{x} + \varepsilon d_k$ 统统满足 $A^=(\hat{x} + \varepsilon d_r) = b^=$ 且 $A^<(\hat{x} + \varepsilon d_r) \le b^<$，全部稳稳落在 $P$ 内！
>    这 $k + 1$ 个点 $\hat{x}, \; \hat{x}+\varepsilon d_1, \; \dots, \; \hat{x}+\varepsilon d_k \in P$ 显然仿射无关，直接把 $\dim(P)$ 顶到至少 $k$；而整个 $P$ 又被困在维数为 $k$ 的仿射子空间 $\{x : A^= x = b^=\}$ 里，$\dim(P)$ 不可能超过 $k$——上下夹逼，精确等于 $n - \operatorname{rank}(A^=)$！

> [!example]- 正式证明（点击展开自测）
> **一、证明结论 1（相对内点存在性）**：
> 若 $I^< = \emptyset$，则取 $P$ 中任意一点 $\hat{x} \in P$ 即空真成立。
> 若 $I^< \ne \emptyset$，由 $I^<$ 的定义，对每个 $j \in I^<$，存在 $x^{(j)} \in P$ 满足 $a_j^T x^{(j)} < b_j$。因为 $P$ 是凸集（定理 2.1.1），定义凸平均：
>
> $$
> \hat{x} := \frac{1}{|I^<|} \sum_{j \in I^<} x^{(j)} \in P.
> $$
>
> 对任意 $i \in I^<$，因所有 $x^{(j)} \in P$ 满足 $a_i^T x^{(j)} \le b_i$ 且当 $j = i$ 时严格有 $a_i^T x^{(i)} < b_i$，故：
>
> $$
> a_i^T \hat{x} = \frac{1}{|I^<|} \left(a_i^T x^{(i)} + \sum_{j \in I^< \setminus \{i\}} a_i^T x^{(j)}\right) < \frac{1}{|I^<|} \bigl(b_i + (|I^<| - 1) b_i\bigr) = b_i.
> $$
>
> 同时因 $\hat{x} \in P$，自然满足 $A^= \hat{x} = b^=$。
>
> **二、证明结论 2 与结论 3**：
> 记仿射子空间 $H^= := \{x \in \mathbb{R}^n : A^= x = b^=\}$。
> * **先证 $\operatorname{aff}(P) \subseteq H^=$**：因为对所有 $x \in P$ 均有 $A^= x = b^=$，故 $P \subseteq H^=$。又线性方程组的解集 $H^=$ 本身是仿射集（若 $A^= x = b^=, A^= y = b^=$，则对任意 $\theta \in \mathbb{R}$ 有 $A^=(\theta x + (1-\theta)y) = b^=$），而 $\operatorname{aff}(P)$ 是包含 $P$ 的最小仿射集，故 $\operatorname{aff}(P) \subseteq H^=$。
>   由秩-零化度定理，$H^= = \hat{x} + \ker(A^=)$ 的维数为 $k := n - \operatorname{rank}(A^=)$，因此立得 $\dim(P) \le k$。
> * **再证 $H^= \subseteq \operatorname{aff}(P)$ 且 $\dim(P) \ge k$**：若 $k = 0$，则 $H^= = \{\hat{x}\} = P = \operatorname{aff}(P)$，结论显然成立。
>   若 $k \ge 1$，取 $\ker(A^=)$ 的一组基 $d_1, \dots, d_k \in \mathbb{R}^n$（它们线性无关且满足 $A^= d_r = 0$）。对每个 $r \in \{1, \dots, k\}$，由结论 1 知对所有 $i \in I^<$ 均有 $b_i - a_i^T \hat{x} > 0$。选取充分小的 $\varepsilon > 0$，使得对所有 $r = 1, \dots, k$ 与所有 $i \in I^<$ 均满足 $\varepsilon |a_i^T d_r| \le b_i - a_i^T \hat{x}$。
>   令 $v_0 := \hat{x}$，并令 $v_r := \hat{x} + \varepsilon d_r$（$r = 1, \dots, k$）。逐项检验：
>   * 对隐含等式：$A^= v_r = A^= \hat{x} + \varepsilon A^= d_r = b^= + 0 = b^=$；
>   * 对非隐含等式：$a_i^T v_r = a_i^T \hat{x} + \varepsilon a_i^T d_r \le b_i$（$\forall i \in I^<$）。
>   故 $v_0, v_1, \dots, v_k \in P$！因为位移向量 $v_r - v_0 = \varepsilon d_r$（$r = 1, \dots, k$）线性无关，这 $k + 1$ 个点仿射无关，于是 $\dim(P) \ge k$！
>   同时，对任意 $x \in H^=$，有 $x - \hat{x} \in \ker(A^=) = \operatorname{span}\{d_1, \dots, d_k\}$，故存在标量 $\alpha_1, \dots, \alpha_k \in \mathbb{R}$ 使：
>
> $$
> x = \hat{x} + \sum_{r=1}^k \alpha_r (\varepsilon d_r) = \left(1 - \sum_{r=1}^k \alpha_r\right) v_0 + \sum_{r=1}^k \alpha_r v_r \in \operatorname{aff}(P).
> $$
>
> 从而 $H^= \subseteq \operatorname{aff}(P)$。结合反向包含得 $\operatorname{aff}(P) = H^=$，且 $\dim(P) = k = n - \operatorname{rank}(A^=)$。 $\blacksquare$

---

### 4.3 退化的两大深远后果预告：算法死循环与影子价格分裂

为什么我们要在进入第 3 章之前专门花一整节研究退化？因为它将在后面两章掀起两场大风暴：

1. **算法风暴——[[co-ch03-s03-cycling-and-anti-cycling-rules|单纯形法原地空转与死循环（Cycling）]]**：
   在标准型单纯形法中，每次换基都是把一个非基变量增加步长 $\theta^*$，直到某个基变量率先降为 $0$ 出基。但如果你站在**退化顶点**上，基里**原本就有值为 $0$ 的基变量**！结果允许的最大步长 $\theta^*$ 瞬间被卡死成 **$0$**——基矩阵换了一个新基，几何位置却纹丝不动，目标函数毫无改善！在工业界，成百上千步退化空转（Stalling）司空见惯；在最坏的病态构造（如 Beale 反例）下，甚至会陷入无限循环，必须依靠 [[co-ch03-s03-cycling-and-anti-cycling-rules|Bland 规则或词典序法则]] 才能铁腕破局。
2. **经济风暴——[[co-ch04-s04-dual-simplex-and-sensitivity-analysis|对偶解不唯一与影子价格左右分裂]]**：
   回顾 [[co-ch04-s02-strong-duality-theorem|第 4.2 节]] 中我们见过的最优对偶乘子公式 $y^* = (A_B^{-1})^T c_B$。如果原问题最优解是**非退化**的，最优基 $B$ 唯一，影子价格 $y^*$ 也唯一，最优值函数 $v(b)$ 在 $b$ 处光滑可微，导数精确等于 $y^*$。
   但只要原问题最优顶点**发生退化**，同一个最优点背后站着多个不同基 $B^{(1)}, B^{(2)}, \dots$，它们会算出**多个不同的最优对偶解**！于是当你把某项紧约束的右端项 $b_i$ 稍微**增加 $+\delta$** 与稍微**减少 $-\delta$** 时，最优值函数 $v(b)$ 会在 $b_i$ 处折出一个尖锐拐点：
   * 向下收紧（$-\delta$）对应的边际损失率（**左导数 / 左影子价格**）等于所有最优对偶解中 $y_i^*$ 的**最大值**；
   * 向上放宽（$+\delta$）对应的边际收益率（**右导数 / 右影子价格**）等于所有最优对偶解中 $y_i^*$ 的**最小值**！

下面，让我们用 Python 亲手造一座 3D 金字塔，亲眼见证这两大奇观在数字中炸裂出来！

---

## 5. 现实应用与 Python 计算实战

### 现实世界的退化陷阱：为何“加资源没涨利润，减资源却立马掉血”？

假设你负责调度一座高度耦合的自动化装配线或数据中心，系统里 4 条物理约束偏偏在当前最优排程点同时顶满（退化）。如果业务部门只看了求解器随手吐出来的一组影子价格 $y_1^* = 0.5$，就兴冲冲地花大价钱去扩容资源 1（增加 $b_1$），结果上线后竟发现总吞吐量**纹丝不动（实际右导数为 $0$）**！
原因非常简单：因为另外几条同样卡死在尖顶上的瓶颈锁死了天花板，**单独放宽其中一条约束根本顶不开天花板**；可反过来，只要把资源 1 削减一点点，天花板立刻就会按 $0.5$ 的斜率往下塌！

### Python 实战：3D 正四棱锥退化多面体——枚举全部等价基 + 实测左/右影子价格分裂

我们在 3D 空间构造底面在 $[1, 3] \times [1, 3] \times \{0\}$、尖顶在 $(2, 2, 1)$ 的正四棱锥：

$$
\begin{aligned}
x_1 + x_3 &\le 3, \\
-x_1 + x_3 &\le -1, \\
x_2 + x_3 &\le 3, \\
-x_2 + x_3 &\le -1, \\
x_1, x_2, x_3 &\ge 0.
\end{aligned}
$$

*(注：前 4 条不等式与 $x_3 \ge 0$ 已经自动强制 $x_1 \ge 1, \; x_2 \ge 1$，因此 $x_1 \ge 0$ 与 $x_2 \ge 0$ 本身也是冗余约束！)*

引入 4 个松弛变量 $s_1, s_2, s_3, s_4 \ge 0$ 化为标准型（$m = 4, \; n = 7$），优化目标为最大化金字塔高度 $\max x_3$。程序依次执行：
1. 枚举全部 $\binom{7}{4} = 35$ 组列组合，分门别类统计 5 个几何顶点各自对应的代数基个数与零值基变量；
2. 对尖顶 $(2, 2, 1)$ 的全部 4 个等价基，直接计算各自的单纯形对偶乘子 $y = (A_B^{-1})^T c_B$，亲眼看到对偶解如何分裂成两组；
3. 对第一条约束右端项 $b_1 = 3$ 施加微小的负向扰动 $\delta = -0.001$ 与正向扰动 $\delta = +0.001$，用 HiGHS 实测左导数与右导数；
4. 验证多面体维数公式 $\dim(P) = n - \operatorname{rank}(A^=)$，并绘出 3D 金字塔与最优值函数 $v(b_1)$ 拐点双图！

```python
import itertools
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import linprog

# 1. 构造 3D 正四棱锥退化多面体：底面 [1, 3] x [1, 3] x {0}，尖顶 (2, 2, 1)
# 四条斜面约束（加松弛变量 s1..s4 >= 0）与底面 x3 >= 0（x1, x2 >= 1 自动满足非负）：
#   (1)  x1 + x3 + s1 = 3
#   (2) -x1 + x3 + s2 = -1
#   (3)  x2 + x3 + s3 = 3
#   (4) -x2 + x3 + s4 = -1
A_ub = np.array([
    [ 1.0,  0.0,  1.0],
    [-1.0,  0.0,  1.0],
    [ 0.0,  1.0,  1.0],
    [ 0.0, -1.0,  1.0],
])
b_ub = np.array([3.0, -1.0, 3.0, -1.0])

var_names = ["x1", "x2", "x3", "s1", "s2", "s3", "s4"]
A_std = np.hstack([A_ub, np.eye(4)])
b_std = b_ub.copy()
c_max = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0])  # max x3

# 2. 枚举全部 C(7, 4) = 35 个列子集，归类所有可行 BFS 及其对应基
vertex_bases = {}
for B in itertools.combinations(range(7), 4):
    B_list = list(B)
    A_B = A_std[:, B_list]
    if abs(np.linalg.det(A_B)) < 1e-10:
        continue
    x_full = np.zeros(7)
    x_full[B_list] = np.linalg.solve(A_B, b_std)
    if np.all(x_full >= -1e-10):
        key = tuple(float(v) for v in (np.round(x_full[:3], 6) + 0.0))
        B_names = [var_names[i] for i in B_list]
        y_dual = np.linalg.solve(A_B.T, c_max[B_list]) + 0.0
        vertex_bases.setdefault(key, []).append((B_names, x_full, y_dual))

print("=== 3D 正四棱锥所有几何顶点及其对应代数基 ===")
for pt, blist in sorted(vertex_bases.items(), key=lambda kv: (kv[0][2], kv[0][0], kv[0][1])):
    tag = "【高度退化！】" if len(blist) > 1 else "非退化"
    print(f"  顶点 {pt}: 共对应 {len(blist)} 个可行基 -> {tag}")
    for B_names, x_full, y_dual in blist:
        zero_basics = [var_names[i] for i in range(7) if var_names[i] in B_names and abs(x_full[i]) < 1e-9]
        print(f"    基 {B_names}, 零值基变量 = {zero_basics}, 对偶乘子 y = {(np.round(y_dual, 3) + 0.0).tolist()}")

# 3. 退化的经济学后果：微小扰动第 1 个侧面右端项 b1 = 3 + delta，实测左/右影子价格分裂！
print("\n=== 影子价格左右分裂实测 (max x3, 扰动约束 1: x1 + x3 <= 3 + delta) ===")
base_res = linprog([0, 0, -1], A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
v0 = -base_res.fun
eps = 1e-3
for label, delta in [("负向扰动 delta = -0.001 (左导数)", -eps), ("正向扰动 delta = +0.001 (右导数)", +eps)]:
    b_pert = b_ub.copy()
    b_pert[0] += delta
    r = linprog([0, 0, -1], A_ub=A_ub, b_ub=b_pert, bounds=(0, None), method="highs")
    v_new = -r.fun
    slope = (v_new - v0) / delta
    print(f"  {label}: v* = {v_new:.6f}, 差分斜率 dv*/db1 = {slope:.4f}")

# 4. 多面体维数公式验证：在金字塔上增加一对反号不等式 x1 + x2 <= 4 且 x1 + x2 >= 4（隐含等式）
A_eq_impl = np.array([[1.0, 1.0, 0.0]])  # 隐含等式子系统 A^=
dim_pyramid = 3 - 0
dim_slice = 3 - int(np.linalg.matrix_rank(A_eq_impl))
print("\n=== 多面体维数公式验证 dim(P) = n - rank(A^=) ===")
print(f"  满维正四棱锥: n=3, rank(A^=)=0 -> dim(P) = {dim_pyramid}")
print(f"  切入隐含等式 x1 + x2 = 4 后: n=3, rank(A^=)=1 -> dim(P_slice) = {dim_slice} (2D 三角形截面)")

# 5. 双图可视化：左图 3D 正四棱锥（4 面交于 1 顶）；右图最优值函数 v(b1) 拐点
fig = plt.figure(figsize=(11.5, 4.6))

ax1 = fig.add_subplot(1, 2, 1, projection="3d")
base = np.array([[1, 1, 0], [3, 1, 0], [3, 3, 0], [1, 3, 0], [1, 1, 0]])
apex = np.array([2, 2, 1])
ax1.plot(base[:, 0], base[:, 1], base[:, 2], color="navy", lw=2)
for p in base[:4]:
    ax1.plot([p[0], apex[0]], [p[1], apex[1]], [p[2], apex[2]], color="steelblue", lw=2)
ax1.scatter(*apex, color="crimson", s=90, zorder=6, label="Degenerate apex (2,2,1): 4 faces")
ax1.scatter(base[:4, 0], base[:4, 1], base[:4, 2], color="forestgreen", s=50, label="4 non-degenerate base vertices")
ax1.set_xlabel(r"$x_1$"); ax1.set_ylabel(r"$x_2$"); ax1.set_zlabel(r"$x_3$")
ax1.set_title("3D Square Pyramid: Degeneracy at Apex")
ax1.legend(loc="upper left", fontsize=8)

ax2 = fig.add_subplot(1, 2, 2)
deltas = np.linspace(-0.6, 0.6, 121)
vals = []
for d in deltas:
    bp = b_ub.copy(); bp[0] += d
    r = linprog([0, 0, -1], A_ub=A_ub, b_ub=bp, bounds=(0, None), method="highs")
    vals.append(-r.fun)
ax2.plot(3.0 + deltas, vals, color="navy", lw=2.2, label=r"Optimal value $v(b_1)$")
ax2.scatter([3.0], [1.0], color="crimson", s=70, zorder=5)
ax2.annotate("Kink at $b_1=3$\nLeft slope = 0.50\nRight slope = 0.00", xy=(3.0, 1.0), xytext=(3.12, 0.80),
             arrowprops=dict(arrowstyle="->", color="crimson"), fontsize=9)
ax2.set_xlabel(r"RHS $b_1$"); ax2.set_ylabel(r"Optimal value $v(b_1) = \max x_3$")
ax2.set_title("Shadow Price Split Due to Primal Degeneracy")
ax2.legend(loc="lower right", fontsize=9); ax2.grid(alpha=0.25)

plt.tight_layout(); plt.show()
```

**实测输出解读**：

```text
=== 3D 正四棱锥所有几何顶点及其对应代数基 ===
  顶点 (1.0, 1.0, 0.0): 共对应 1 个可行基 -> 非退化
    基 ['x1', 'x2', 's1', 's3'], 零值基变量 = [], 对偶乘子 y = [0.0, 0.0, 0.0, 0.0]
  顶点 (1.0, 3.0, 0.0): 共对应 1 个可行基 -> 非退化
    基 ['x1', 'x2', 's1', 's4'], 零值基变量 = [], 对偶乘子 y = [0.0, 0.0, 0.0, 0.0]
  顶点 (3.0, 1.0, 0.0): 共对应 1 个可行基 -> 非退化
    基 ['x1', 'x2', 's2', 's3'], 零值基变量 = [], 对偶乘子 y = [0.0, 0.0, 0.0, 0.0]
  顶点 (3.0, 3.0, 0.0): 共对应 1 个可行基 -> 非退化
    基 ['x1', 'x2', 's2', 's4'], 零值基变量 = [], 对偶乘子 y = [0.0, 0.0, 0.0, 0.0]
  顶点 (2.0, 2.0, 1.0): 共对应 4 个可行基 -> 【高度退化！】
    基 ['x1', 'x2', 'x3', 's1'], 零值基变量 = ['s1'], 对偶乘子 y = [0.0, 0.0, 0.5, 0.5]
    基 ['x1', 'x2', 'x3', 's2'], 零值基变量 = ['s2'], 对偶乘子 y = [0.0, 0.0, 0.5, 0.5]
    基 ['x1', 'x2', 'x3', 's3'], 零值基变量 = ['s3'], 对偶乘子 y = [0.5, 0.5, 0.0, 0.0]
    基 ['x1', 'x2', 'x3', 's4'], 零值基变量 = ['s4'], 对偶乘子 y = [0.5, 0.5, 0.0, 0.0]

=== 影子价格左右分裂实测 (max x3, 扰动约束 1: x1 + x3 <= 3 + delta) ===
  负向扰动 delta = -0.001 (左导数): v* = 0.999500, 差分斜率 dv*/db1 = 0.5000
  正向扰动 delta = +0.001 (右导数): v* = 1.000000, 差分斜率 dv*/db1 = 0.0000

=== 多面体维数公式验证 dim(P) = n - rank(A^=) ===
  满维正四棱锥: n=3, rank(A^=)=0 -> dim(P) = 3
  切入隐含等式 x1 + x2 = 4 后: n=3, rank(A^=)=1 -> dim(P_slice) = 2 (2D 三角形截面)
```

> [!important] 这组输出简直是退化理论的教科书级“X 光片”！
> 1. 底面的 4 个角全都干干净净，各只有 **1 个非退化基**（零值基变量为空 `[]`）；唯独金字塔尖顶 $(2, 2, 1)$ 背后挤了整整 **4 个等价基**，每个基里都有 1 个零值基松弛变量 `s_k = 0`，精确印证定理 2.3.1！
> 2. 看尖顶处 4 个基算出的对偶乘子：$y^{(1)} = y^{(2)} = (0, 0, 0.5, 0.5)$，而 $y^{(3)} = y^{(4)} = (0.5, 0.5, 0, 0)$！第 1 个分量 $y_1^*$ 在两个极端值 **$0.0$ 与 $0.5$** 之间游走！
> 3. 再看微小扰动实测：负向收紧 $b_1$ 时斜率为 **$0.5000$**（恰好等于最优对偶集中 $y_1^*$ 的**最大值**），正向放宽 $b_1$ 时斜率为 **$0.0000$**（恰好等于 $y_1^*$ 的**最小值**）！这背后正是[[co-ch04-s04-dual-simplex-and-sensitivity-analysis|第 4.4 节]]与[[co-ch06-s03-conjugates-and-subgradients|第 6.3 节：次微分]]中**凹最优值函数 $v(b)$ 的次梯度区间 $[0, 0.5]$**！

---

## 6. 分层思考题（Exercises）

### A. 几何与建模直觉辨析
1. 在经典的 $k \times k$ **二分图指派问题（Assignment Problem）**中，决策变量 $x_{ij} \ge 0$ 表示把第 $i$ 个人指派给第 $j$ 项任务，满足每行和为 $1$（$\sum_j x_{ij} = 1$）与每列和为 $1$（$\sum_i x_{ij} = 1$）。
   * **(a)** 一共有 $2k$ 条等式约束，但所有行之和等于所有列之和（均等于 $k$），因此约束矩阵的真实秩是多少？（答案：$m = 2k - 1$！）
   * **(b)** 任何一个合法的一对一指派方案（置换矩阵）里，恰好有多少个 $x_{ij} = 1$（严格正变量）？
   * **(c)** 对比 $p = k$ 与 $m = 2k - 1$：只要 $k \ge 2$，指派问题的**每一个整数极点**中都有多少个基变量取值为 $0$？这说明为什么指派问题天生严重退化！
   > [!tip]- 思路提示
   > 每个置换矩阵只有 $k$ 个 $1$，但满行秩等式数为 $m = 2k - 1$，因此每一个极点都有高达 $(2k - 1) - k = k - 1$ 个基变量取值为 $0$！当 $k = 100$ 时，每个基里竟有近一半的基变量全为零！
2. 如何在计算机上用线性规划**自动化检测**某条不等式 $a_k^T x \le b_k$ 是不是多面体 $P = \{x : a_i^T x \le b_i, \; i = 1, \dots, m\}$ 的**冗余约束**？又如何用 LP 检测它是不是**隐含等式**？
   > [!tip]- 思路提示
   > * 检测冗余：把第 $k$ 条约束暂时拿掉，求解 $\max \{a_k^T x : a_i^T x \le b_i, \; \forall i \ne k\}$。如果最优值 $\le b_k$，则说明其余约束已经自动强制 $a_k^T x \le b_k$ 成立，故第 $k$ 条必为冗余！
   > * 检测隐含等式：在完整 $P$ 上求解 $\min \{a_k^T x : x \in P\}$。如果最小值依然等于 $b_k$，则 $P$ 中没有任何点能使 $a_k^T x < b_k$，故它是一条隐含等式！

### B. 严格证明
3. **（删去一条非隐含冗余约束不改变多面体维数）** 设 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 非空，且第 $k$ 条不等式 $a_k^T x \le b_k$ 是冗余约束。证明删除第 $k$ 条约束后，新系统的隐含等式子空间 $\{x : A^= x = b^=\}$ 保持不变（从而 $\dim(P)$ 是集合 $P$ 本身的几何不变量，不依赖于具体的半空间写法！）。
4. **（满维多面体必含内球）** 利用定理 2.3.2，严格证明：非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 是满维的（$\dim(P) = n$），当且仅当 $P$ 含有某个开欧氏球 $B(\hat{x}, r) = \{x \in \mathbb{R}^n : \|x - \hat{x}\|_2 < r\} \subseteq P$（$r > 0$）。
   > [!tip]- 思路提示
   > 若 $\dim(P) = n$，由定理 2.3.2 知 $\operatorname{rank}(A^=) = 0$，即所有约束均属于 $I^<$（$A^=$ 为空），从而相对内点 $\hat{x} \in P$ 满足对一切 $i = 1, \dots, m$ 均有 $a_i^T \hat{x} < b_i$。取半径 $r = \min_i \frac{b_i - a_i^T \hat{x}}{\|a_i\|_2} > 0$（对 $a_i \ne 0$），用 Cauchy-Schwarz 不等式立刻验证 $B(\hat{x}, r) \subseteq P$！反之若含开球 $B(\hat{x}, r)$，则 $\hat{x}, \hat{x} + \frac{r}{2} e_1, \dots, \hat{x} + \frac{r}{2} e_n \in P$ 构成 $n + 1$ 个仿射无关点！
5. **（小扰动破除退化的直觉定理）** 设在 3D 金字塔例子中，我们把第一个侧面的右端项从 $3$ 轻微向右平移到 $3 + \varepsilon$（取极小正数 $\varepsilon = 0.01$）。请手算新的金字塔在原尖顶附近“裂”出了哪两个新的非退化顶点，并验证这两个新顶点之间恰好由一条长度为 $\varepsilon$ 的小棱相连！

### C. Python 建模实验
6. 写一个通用 Python 函数 `detect_implicit_equalities_and_dim(A, b)`，给定任意非空多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$，通过调用 `scipy.optimize.linprog` 逐行求解 $\min_{x \in P} a_i^T x$ 识别出全部隐含等式 $A^=$，再用 `np.linalg.matrix_rank(A_eq)` 自动输出精确维数 $\dim(P) = n - \operatorname{rank}(A^=)$！在以下 3 个 4 维测试集上验证你的函数：
   * **(a)** 4 维超立方体 $[0, 1]^4$（预期维数 $4$）；
   * **(b)** $\mathbb{R}^4$ 中的概率单纯形 $\{x \ge 0 : x_1 + x_2 + x_3 + x_4 \le 1, \; -x_1 - x_2 - x_3 - x_4 \le -1\}$（预期维数 $3$）；
   * **(c)** 带两条隐藏耦合约束的集合 $\{x \in [0, 1]^4 : x_1 + x_2 \le 1, \; x_3 + x_4 \le 1, \; x_1 + x_2 + x_3 + x_4 \ge 2\}$（你能先用心算猜出它的隐含等式和维数，再用代码验证吗？）。

---

## 下节预告

我们已经彻底摸清了多面体的骨架（半空间、凸包、极点、BFS、退化与维数），现在万事俱备，只差第 2 章最辉煌的压轴登顶：**凭什么保证任何有下界的线性规划，全局最优解一定会在某个极点上取到？如果多面体向无穷远延伸（无界），它的完整几何结构又该怎样用“极点 + 极射线”全部装下？**

下一节 [[co-ch02-s04-fundamental-theorem-and-minkowski-weyl|第 2.4 节：线性规划基本定理与表示定理]] 将正式奏响第 2 章的高潮乐章！
