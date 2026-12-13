---
title: "2.2 极点、顶点与基本可行解"
book: continuous-optimization
part: "Part I"
chapter: "02"
section: "02"
type: section
mastery: todo
aliases:
  - "Extreme Points"
  - "Vertices"
  - "Basic Feasible Solution"
  - "BFS"
  - "极点、顶点与基本可行解"
prerequisites:
  - "[[co-ch01-s02-standard-form-and-modeling-grammar]]"
  - "[[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls]]"
  - "[[la-ch02-s01-gaussian-elimination-and-rref]]"
  - "[[la-ch03-s02-independence-span-and-basis]]"
bridges:
  - "[[co-ch02-s03-degeneracy-and-polyhedral-dimension]]"
  - "[[co-ch02-s04-fundamental-theorem-and-minkowski-weyl]]"
  - "[[co-ch03-s01-simplex-geometry-and-reduced-costs]]"
  - "[[la-ch03-s03-rank-nullity-and-four-subspaces]]"
tags:
  - math/continuous-optimization
  - math/polyhedral-geometry
  - math/linear-programming
  - math/bfs
updated: 2026-12-12
---

# 第 2 章 第 2 节：极点、顶点与基本可行解——几何与代数的奇迹桥梁（Extreme Points, Vertices, and Basic Feasible Solutions）

> [!quote] Dimitris Bertsimas & John N. Tsitsiklis，《Introduction to Linear Optimization》
> “极点与顶点是纯粹的几何概念，而基本可行解是纯粹的代数概念。这三者在多面体上的完全等价，正是把高维几何直觉转化为高速矩阵运算的罗塞塔石碑。”

---

## 1. 历史与现实引子：教计算机“看见”高维多面体的尖角

在 2 维平面上，用铅笔画出几条直线围成的五边形，小学生一眼就能用手指点出它的 5 个尖角。可如果把你丢进一座有 **$50{,}000$ 个决策变量、$20{,}000$ 条线性约束**的航空排班或电网调度多面体里呢？没有人能画出 50,000 维图形，计算机的内存里也只躺着一个巨大的稀疏矩阵 $A$ 和右端向量 $b$。

1947 年，**乔治·丹齐格（George Dantzig）**与早期线性规划先驱（包括 Theodore Motzkin、Albert Tucker 与 Abraham Charnes）必须跨越一道决定成败的天堑：**既然最优解总喜欢躲在多面体的“尖角”上，我们究竟该用什么代数语言把“尖角”定义给矩阵求解器听？**

惊人的突破在于，数学家从三条完全不同的路径出发给“尖角”画像，最后竟在多面体的世界里轰然合流：

1. **纯凸几何路径（极点 / Extreme Point）**：如果一个点不能夹在多面体里另外两个不同点连成的线段正中间，它就是一个“突出来的尖角”。
2. **纯优化路径（顶点 / Vertex）**：如果存在某个方向的线性目标（例如某种价格向量 $c$），让这个点成为**唯一最赚钱（或最省钱）**的解，它就是能被一张支撑超平面单独顶住的“顶点”。
3. **纯线性代数路径（基本可行解 / Basic Feasible Solution, BFS）**：如果在这个点上恰好有 $n$ 条**线性无关**的约束取等号（把 $n$ 个坐标牢牢钉死），且它满足全部其余不等式，它就是矩阵方程唯一解出来的“基本可行解”。

表面上看，这三条定义简直风马牛不相及——第一条讲线段凸组合，第二条讲存在支撑目标 $c$，第三条讲矩阵的秩等于 $n$！然而对于任意多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$，**这三者竟然完全等价！**

正是这座“**几何 $\leftrightarrow$ 优化 $\leftrightarrow$ 代数**”的三位一体桥梁，第一次把连续空间 $\mathbb{R}^n$ 中不可数无穷个可行点上的搜索，精确映射到了有限个可逆基矩阵 $A_B$ 上，为第 3 章单纯形法铺平了跑道。

---

## 2. 背景补给站：有效约束、矩阵满秩与非零齐次解

> [!info]- 背景补给（线性代数速查）：本节三大证明依赖的 3 个铁律
> 1. **满列秩唯一解定理**（详参 [[la-ch02-s01-gaussian-elimination-and-rref|《线性代数》第 2.1 节]] 与 [[la-ch03-s03-rank-nullity-and-four-subspaces|第 3.3 节]]）：设矩阵 $M \in \mathbb{R}^{k \times n}$ 的秩为 $n$（即 $M$ 包含 $n$ 个线性无关的行向量）。则线性方程组 $M x = r$ **至多有一个解**（等价地，齐次方程 $M d = 0$ 仅有零解 $d = 0$）。
> 2. **欠定系统必有非零解**：若矩阵 $M \in \mathbb{R}^{k \times n}$ 的秩严格小于 $n$（$\operatorname{rank}(M) < n$），则其零空间维数 $\dim(\ker(M)) = n - \operatorname{rank}(M) \ge 1$，因此**必存在非零向量 $d \in \mathbb{R}^n \setminus \{0\}$** 满足 $M d = 0$。
> 3. **基扩充定理（Basis Extension Theorem）**（详参 [[la-ch03-s02-independence-span-and-basis|《线性代数》第 3.2 节]]）：设 $A \in \mathbb{R}^{m \times n}$ 行满秩（$\operatorname{rank}(A) = m$），则 $A$ 的列空间维数为 $m$。若 $A$ 中某 $r$（$r \le m$）个列向量线性无关，则一定可以从 $A$ 的其余列中挑出 $m - r$ 列，把它们扩充为 $m$ 个线性无关的列（组成一个 $m \times m$ 可逆方阵 $A_B$）。这是标准型 BFS 刻画定理的关键武器！

---

## 3. 直觉与核心定义：同一“尖角”的三种面孔

为了同时涵盖一般不等式与混合等式约束，我们统一记多面体为（由 [[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls|第 2.1 节]]，任何等式约束都可写成一对不等式，或单独列出）：

$$
P = \bigl\{x \in \mathbb{R}^n : a_i^T x \le b_i \; (i \in M_1), \quad a_i^T x = b_i \; (i \in M_2)\bigr\},
$$

记总约束下标集 $M = M_1 \cup M_2$，总约束数为 $m = |M|$。（当你只写 $P = \{x \in \mathbb{R}^n : Ax \le b\}$ 时，就是 $M_2 = \emptyset$ 的特例！）

### 3.1 几何面孔与优化面孔：极点 vs 顶点

> [!abstract] 定义 2.2.1（极点与顶点 / Extreme Point and Vertex）
> 设 $P \subseteq \mathbb{R}^n$ 为非空多面体（或任意凸集），$x^* \in P$：
> 1. **极点（Extreme Point）**：若不存在两个均异于 $x^*$ 的点 $y, z \in P$（等价地 $y \ne z$）以及标量 $\lambda \in (0, 1)$ 使得：
>
> $$
> x^* = \lambda y + (1 - \lambda) z,
> $$
>
>    则称 $x^*$ 为 $P$ 的一个**极点**。
> 2. **顶点（Vertex / Exposed Point）**：若存在目标向量 $c \in \mathbb{R}^n$，使得 $x^*$ 是线性目标 $c^T x$ 在 $P$ 上的**严格唯一极小值点**，即：
>
> $$
> c^T x^* < c^T x, \qquad \forall x \in P \setminus \{x^*\},
> $$
>
>    则称 $x^*$ 为 $P$ 的一个**顶点**（几何上，$H = \{x : c^T x = c^T x^*\}$ 是一张仅在单点 $x^*$ 处与 $P$ 相切的**严格支撑超平面**）。

> [!warning] 惊人反例：在一般非多面体凸集上，“极点”并不等于“顶点”！
> 很多初学者以为极点和顶点只是同义词。错！看 2 维平面里的“**半圆形跑道**”凸集 $C$——由左侧半圆 $\{(x_1, x_2) : x_1 \le 0, \; x_1^2 + (x_2 - 1)^2 \le 1\}$ 与右侧矩形 $[0, 1] \times [0, 2]$ 平滑拼接而成（它是单位圆盘与水平线段 $[0,1] \times \{0\}$ 的闵可夫斯基和，故必为凸集）。
>
> 考察底部切接点 $p = (0, 0)$：
> * **$p$ 是极点吗？是的！** 因为 $C$ 全体满足 $x_2 \ge 0$，且落在底线 $x_2 = 0$ 上的点只有线段 $[0, 1] \times \{0\}$，而 $p = (0, 0)$ 是该线段的左端点，绝不可能夹在 $C$ 内两异点之间。
> * **$p$ 是顶点吗？不是！** 任何试图在 $(0, 0)$ 处托住 $C$ 的支撑直线 $c_1 x_1 + c_2 x_2 = 0$（满足 $c_1 x_1 + c_2 x_2 \ge 0, \; \forall x \in C$）：若 $c_1 > 0$，在左侧圆弧上取极小角 $\theta > 0$ 处的点 $(-\sin\theta, 1 - \cos\theta) \approx (-\theta, \theta^2/2) \in C$，代入得 $-c_1 \theta + \frac{1}{2} c_2 \theta^2 < 0$ 立刻穿帮！因此被迫 $c_1 = 0, \; c_2 > 0$——但这张支撑线是水平线 $x_2 = 0$，它一口气同时贴住了整条底边 $[0, 1] \times \{0\}$，根本无法**唯一**切中 $(0, 0)$！
>
> **深刻启示**：在光滑与直线平滑相接的一般凸集里，极点集合严格大于顶点（暴露点）集合；只有在**多面体**这样由有限个平直半空间切出的棱角世界里，两者才神奇地合二为一！

---

### 3.2 代数面孔：有效约束、基本解与基本可行解

> [!abstract] 定义 2.2.2（有效约束、基本解与基本可行解 / Active Constraints, Basic Solution & BFS）
> 给定点 $x^* \in \mathbb{R}^n$（暂不要求 $x^* \in P$）：
> 1. **有效约束（Active / Binding Constraints）**：若第 $i$ 条约束在 $x^*$ 处取等号，即 $a_i^T x^* = b_i$，则称该约束在 $x^*$ 处**有效（紧）**。记 $x^*$ 处的有效约束下标全集为：
>
> $$
> I(x^*) := \bigl\{i \in M : a_i^T x^* = b_i\bigr\}.
> $$
>
> 2. **基本解（Basic Solution）**：称 $x^* \in \mathbb{R}^n$ 为关于多面体 $P$ 的**基本解**，如果：
>    * 所有等式约束均在 $x^*$ 处成立（即 $M_2 \subseteq I(x^*)$）；
>    * 有效约束的法向量集合 $\{a_i : i \in I(x^*)\}$ 包含 **$n$ 个线性无关的向量**（等价地，有效约束子矩阵 $A_{I(x^*)}$ 满列秩：$\operatorname{rank}(A_{I(x^*)}) = n$）。
> 3. **基本可行解（Basic Feasible Solution, BFS）**：若 $x^*$ 既是基本解，又满足全部不等式约束（即 $x^* \in P$），则称 $x^*$ 为**基本可行解（BFS）**。

**直观解读**：
* 为什么要求“含 $n$ 个线性无关的有效约束”？在 2 维平面（$n = 2$）中，两条不平行的约束直线交于唯一一点，就是**基本解**；若两条直线平行（法向量线性相关），它们要么永不相交，要么重合为整条直线，钉不出单个点。
* 为什么还要区分“基本解”与“基本**可行**解”？把五边形的 5 条边都无限延长，两两不平行的直线一共会在平面上交出许多交点——落在五边形边界上的交点满足所有不等式，是**可行 BFS**；落在五边形外部的交点违背了至少一条其他不等式，是**不可行基本解**（稍后 Python 实战会让你亲眼看到全部 5 个可行 BFS 和 4 个不可行基本解！）。

---

## 4. 核心定理：三位一体等价定理与标准型基矩阵刻画

### 4.1 三位一体等价定理（Vertex $\iff$ Extreme Point $\iff$ BFS）

> [!abstract] 定理 2.2.1（极点、顶点与基本可行解的三位一体等价定理）
> 设 $P = \{x \in \mathbb{R}^n : a_i^T x \le b_i \; (i \in M_1), \; a_i^T x = b_i \; (i \in M_2)\}$ 为非空多面体，$x^* \in P$。则以下三个命题**完全等价**：
> 1. **$x^*$ 是 $P$ 的顶点（Vertex）**；
> 2. **$x^*$ 是 $P$ 的极点（Extreme Point）**；
> 3. **$x^*$ 是 $P$ 的基本可行解（BFS）**。

> [!tip] 草稿思维（Scratchwork：闭环接力 $(1) \Rightarrow (2) \Rightarrow (3) \Rightarrow (1)$ 的三记妙手）
> 要证明三个命题等价，最省力也最优雅的路线是画一个单向闭环：$(1) \Rightarrow (2) \Rightarrow (3) \Rightarrow (1)$！
>
> * **第一棒 $(1) \Rightarrow (2)$（顶点 $\Rightarrow$ 极点）**：最轻松！既然 $c^T x^*$ 严格小于 $P$ 中一切其他点的目标值，假设 $x^*$ 能写成两异点 $y, z \in P$ 的严格凸组合 $x^* = \lambda y + (1-\lambda)z$，两边同时与 $c$ 做内积，右边立刻严格大于 $c^T x^*$，一步出矛盾！
> * **第二棒 $(2) \Rightarrow (3)$（极点 $\Rightarrow$ BFS）**：正面硬推难，**打逆否命题**（非 BFS $\Rightarrow$ 非极点）瞬间开朗！
>   假如 $x^* \in P$ 不是 BFS，意味着有效约束矩阵 $A_{I(x^*)}$ 的秩严格小于 $n$。由欠定系统铁律，立刻抓到一个**非零逃逸方向** $d \ne 0$，它沿着所有紧约束的切面滑行（$a_i^T d = 0, \; \forall i \in I(x^*)$）！
>   至于那些在 $x^*$ 处原本**松弛**的不等式 $i \notin I(x^*)$，都有严格余量 $b_i - a_i^T x^* > 0$。只要把步子 $\varepsilon > 0$ 迈得足够小，往正方向走一步 $y = x^* + \varepsilon d$、往反方向走一步 $z = x^* - \varepsilon d$，竟然全都不会撞墙！于是 $y, z \in P$ 且 $x^* = \frac{1}{2} y + \frac{1}{2} z$——$x^*$ 夹在两个可行点正中间，彻底告别极点资格！
> * **第三棒 $(3) \Rightarrow (1)$（BFS $\Rightarrow$ 顶点）**：**整节最拍案叫绝的构造！** 已知 $x^* \in P$ 有 $n$ 个线性无关的有效约束，如何凭空“捏”出一个目标向量 $c \in \mathbb{R}^n$，使得 $c^T x$ 在整个 $P$ 上**唯一**在 $x^*$ 取到最小值？
>   想想每个有效不等式 $a_i^T x \le b_i$（$i \in I(x^*) \cap M_1$）：把所有紧不等式直接**全加起来**！
>
> $$
> \sum_{i \in I(x^*)} a_i^T x \le \sum_{i \in I(x^*)} b_i = \sum_{i \in I(x^*)} a_i^T x^*.
> $$
>
>   两端同乘 $-1$，直接令：
>
> $$
> c := -\sum_{i \in I(x^*)} a_i.
> $$
>
>   几何上，这就是把所有紧约束的外法向量相加再反向！立刻得到对一切 $x \in P$ 均有 $c^T x \ge c^T x^*$！最绝的是**取等条件**：一串非负差值 $\sum_{i \in I(x^*)} (b_i - a_i^T x)$ 等于 $0$，**当且仅当每一项单独都等于 $0$**，即 $a_i^T x = b_i$ 对全部 $i \in I(x^*)$ 成立！
>   而因为 $\{a_i : i \in I(x^*)\}$ 含有 $n$ 个线性无关向量，这个方程组**只有唯一解 $x = x^*$**！因此只要 $x \in P \setminus \{x^*\}$，就必有严格不等式 $c^T x > c^T x^*$！一剑封喉！

> [!example]- 正式证明（三位一体闭环严格证明，点击展开自测）
> 我们按 $(1) \Rightarrow (2) \Rightarrow (3) \Rightarrow (1)$ 的顺序完成闭环证明。
>
> **步骤一：$(1) \Rightarrow (2)$（顶点 $\Rightarrow$ 极点）**
> 设 $x^* \in P$ 是顶点，则存在 $c \in \mathbb{R}^n$ 使得对所有 $x \in P \setminus \{x^*\}$ 均有 $c^T x^* < c^T x$。
> 反证：若 $x^*$ 不是极点，则存在 $y, z \in P \setminus \{x^*\}$ 与 $\lambda \in (0, 1)$ 使得 $x^* = \lambda y + (1 - \lambda) z$。由于 $c^T y > c^T x^*$ 且 $c^T z > c^T x^*$，且 $\lambda > 0, \; 1 - \lambda > 0$，得：
>
> $$
> c^T x^* = \lambda c^T y + (1 - \lambda) c^T z > \lambda c^T x^* + (1 - \lambda) c^T x^* = c^T x^*,
> $$
>
> 矛盾。故 $x^*$ 必为极点。
>
> **步骤二：$(2) \Rightarrow (3)$（极点 $\Rightarrow$ BFS）**
> 证明其逆否命题：设 $x^* \in P$ **不是**基本可行解，证明 $x^*$ 不是极点。
> 因为 $x^* \in P$ 已经满足全部等式约束（$M_2 \subseteq I(x^*)$），它不是 BFS 意味着有效约束法向量组 $\{a_i : i \in I(x^*)\}$ 的秩严格小于 $n$（包含 $I(x^*) = \emptyset$ 的情形）。因此齐次线性方程组：
>
> $$
> a_i^T d = 0, \qquad \forall i \in I(x^*)
> $$
>
> 存在非零解 $d \in \mathbb{R}^n \setminus \{0\}$。
> 考察所有非有效约束 $i \in M \setminus I(x^*)$：由定义，它们全属于不等式集合 $M_1$ 且严格满足 $a_i^T x^* < b_i$，即松弛余量 $b_i - a_i^T x^* > 0$。令下标集 $J := \{i \in M \setminus I(x^*) : a_i^T d \ne 0\}$，定义正步长：
>
> $$
> \varepsilon := \begin{cases}
> \min\limits_{i \in J} \dfrac{b_i - a_i^T x^*}{|a_i^T d|}, & \text{若 } J \ne \emptyset, \\[8pt]
> 1, & \text{若 } J = \emptyset.
> \end{cases}
> $$
>
> 显然 $\varepsilon > 0$。构造两点 $y := x^* + \varepsilon d$ 与 $z := x^* - \varepsilon d$。因为 $\varepsilon > 0$ 且 $d \ne 0$，有 $y \ne x^*$、$z \ne x^*$，且 $x^* = \frac{1}{2} y + \frac{1}{2} z$。下验证 $y, z \in P$：
> * 对每个有效约束 $i \in I(x^*)$（含全部等式约束 $M_2$）：$a_i^T y = a_i^T x^* + \varepsilon (a_i^T d) = b_i + 0 = b_i$，同理 $a_i^T z = b_i$；
> * 对每个非有效不等式 $i \in M \setminus I(x^*)$：由 $\varepsilon$ 的选取有 $\varepsilon |a_i^T d| \le b_i - a_i^T x^*$，故：
>
> $$
> a_i^T y = a_i^T x^* + \varepsilon a_i^T d \le a_i^T x^* + \varepsilon |a_i^T d| \le b_i,
> $$
>
>   同理 $a_i^T z = a_i^T x^* - \varepsilon a_i^T d \le a_i^T x^* + \varepsilon |a_i^T d| \le b_i$。
>
> 因此 $y, z \in P$，从而 $x^*$ 不是极点。逆否命题得证！
>
> **步骤三：$(3) \Rightarrow (1)$（BFS $\Rightarrow$ 顶点）**
> 设 $x^* \in P$ 是 BFS，则有效约束集合 $\{a_i : i \in I(x^*)\}$ 含有 $n$ 个线性无关的向量。构造目标向量：
>
> $$
> c := -\sum_{i \in I(x^*)} a_i \in \mathbb{R}^n.
> $$
>
> 对任意 $x \in P$，每一条约束 $i \in I(x^*)$ 均满足 $a_i^T x \le b_i = a_i^T x^*$（对等式约束 $i \in M_2$ 恒取等号），即 $b_i - a_i^T x \ge 0$。求和得：
>
> $$
> c^T x - c^T x^* = \sum_{i \in I(x^*)} a_i^T (x^* - x) = \sum_{i \in I(x^*)} \bigl(b_i - a_i^T x\bigr) \ge 0,
> $$
>
> 故对一切 $x \in P$ 都有 $c^T x \ge c^T x^*$。
> 进一步，若某个 $x \in P$ 使上式取等号 $c^T x = c^T x^*$，由于求和的每一项 $b_i - a_i^T x$ 均非负，总和为零当且仅当**每一项都为零**，即：
>
> $$
> a_i^T x = b_i, \qquad \forall i \in I(x^*).
> $$
>
> 因为 $\{a_i : i \in I(x^*)\}$ 中包含 $n$ 个线性无关向量，该线性方程组的解唯一。又 $x^*$ 已是该方程组的解，故必有 $x = x^*$！由此证得对一切 $x \in P \setminus \{x^*\}$ 恒有 $c^T x^* < c^T x$，即 $x^*$ 是 $P$ 的顶点。 $\blacksquare$

---

### 4.2 标准型 $Ax = b, \; x \ge 0$ 下的基矩阵刻画

工业求解器和单纯形法几乎都在[[co-ch01-s02-standard-form-and-modeling-grammar|标准型多面体]]上工作：

$$
P_{\text{std}} = \bigl\{x \in \mathbb{R}^n : Ax = b, \;\; x \ge 0\bigr\},
$$

其中 $A \in \mathbb{R}^{m \times n}$（$m \le n$）**行满秩**（$\operatorname{rank}(A) = m$；若存在线性相关行，要么方程矛盾导致无解，要么删去冗余等式行即可保证行满秩）。记 $A$ 的第 $j$ 列为 $A_j \in \mathbb{R}^m$。

在标准型里，怎样一眼认出 BFS？下面这条定理把“选 $n$ 个有效行”彻底转化成了“**从 $A$ 的 $n$ 列中选出 $m$ 个线性无关的列组成可逆基矩阵 $A_B$**”！

> [!abstract] 定理 2.2.2（标准型基本可行解的基矩阵刻画）
> 设 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$，其中 $A \in \mathbb{R}^{m \times n}$ 且 $\operatorname{rank}(A) = m$。则点 $x^* \in P_{\text{std}}$ 是基本可行解（等价地，是极点 / 顶点），**当且仅当**存在下标子集 $B \subseteq \{1, \dots, n\}$ 满足 $|B| = m$，记其补集为 $N = \{1, \dots, n\} \setminus B$，使得：
> 1. **基矩阵可逆**：由 $B$ 对应列拼成的 $m \times m$ 子矩阵 $A_B$ 可逆（即列向量组 $\{A_j : j \in B\}$ 线性无关）；
> 2. **非基变量全为零**：$x_j^* = 0$（$\forall j \in N$，简记 $x_N^* = 0$）；
> 3. **基变量由逆矩阵唯一解出且非负**：$x_B^* = A_B^{-1} b \ge 0$。
>
> *(此时称 $B$ 为对应于 $x^*$ 的一个**基（Basis）**，$x_B$ 为**基变量**，$x_N$ 为**非基变量**。)*

> [!tip] 草稿思维（Scratchwork：有效行满列秩 $\iff$ 正分量的列线性无关！）
> 把标准型写成一般形式：$m$ 条等式 $Ax = b$ 永远有效，再加上 $x_j = 0$ 对所有零分量下标 $Z(x^*) := \{j : x_j^* = 0\}$ 有效。
> 检验有效行是否含 $n$ 个线性无关行，等价于检验下面这个齐次方程是否只有零解 $d = 0$：
>
> $$
> A d = 0 \qquad \text{且} \qquad d_j = 0 \;\; (\forall j \in Z(x^*)).
> $$
>
> 把 $d_j = 0$ 直接代进 $A d = \sum_{j=1}^n A_j d_j = 0$ 里！所有零分量的列瞬间消失，只剩下严格正分量集合 $\bar{Z}(x^*) := \{j : x_j^* > 0\}$ 上的列：
>
> $$
> \sum_{j \in \bar{Z}(x^*)} A_j d_j = 0.
> $$
>
> 妙极了！这方程只有零解，**当且仅当正分量对应的列向量组 $\{A_j : j \in \bar{Z}(x^*)\}$ 线性无关**！
> 既然它们线性无关，列数 $|\bar{Z}(x^*)|$ 至多等于 $\operatorname{rank}(A) = m$；再调用**基扩充定理**，就能把它们无缝扩充成 $m$ 个线性无关的列 $B \supseteq \bar{Z}(x^*)$！其余列 $N = \{1, \dots, n\} \setminus B$ 自然全部落在零分量集 $Z(x^*)$ 里，故 $x_N^* = 0$！

> [!example]- 正式证明（点击展开自测）
> 记正分量下标集（支撑集）为 $S_+ := \{j \in \{1, \dots, n\} : x_j^* > 0\}$，零分量下标集为 $Z := \{j \in \{1, \dots, n\} : x_j^* = 0\}$。在约束系统 $Ax = b, \; -e_j^T x \le 0 \; (j = 1, \dots, n)$ 中，$x^* \in P_{\text{std}}$ 处的全部有效约束为 $Ax = b$ 的 $m$ 行与 $\{-e_j^T : j \in Z\}$。记有效约束矩阵为：
>
> $$
> M = \begin{bmatrix} A \\ -E_Z \end{bmatrix},
> $$
>
> 其中 $E_Z$ 的行由标准基行向量 $\{e_j^T : j \in Z\}$ 组成。
>
> **关键等价引理**：$x^*$ 是 BFS $\iff \operatorname{rank}(M) = n \iff \ker(M) = \{0\}$。
> 而对任意 $d \in \mathbb{R}^n$：
>
> $$
> M d = 0 \iff \bigl(A d = 0 \;\text{ 且 }\; d_j = 0, \; \forall j \in Z\bigr) \iff \left(\sum_{j \in S_+} A_j d_j = 0 \;\text{ 且 }\; d_j = 0, \; \forall j \in Z\right).
> $$
>
> 故 $\ker(M) = \{0\}$ **当且仅当**列向量组 $\{A_j : j \in S_+\}$ 线性无关！
>
> * **必要性（$\Rightarrow$）**：设 $x^* \in P_{\text{std}}$ 是 BFS。由上述引理，$\{A_j : j \in S_+\}$ 是 $\mathbb{R}^m$ 中的线性无关列向量组，因而 $|S_+| \le m$。又因为 $\operatorname{rank}(A) = m$，矩阵 $A$ 的列空间为整个 $\mathbb{R}^m$。由[[la-ch03-s02-independence-span-and-basis|基扩充定理]]，必可从 $A$ 的其余列中补充 $m - |S_+|$ 列，得到下标集 $B \supseteq S_+$（$|B| = m$）使 $\{A_j : j \in B\}$ 线性无关，即 $A_B$ 可逆。
>   此时 $N = \{1, \dots, n\} \setminus B \subseteq Z$，故 $x_N^* = 0$。将其代入 $Ax^* = A_B x_B^* + A_N x_N^* = b$ 即得 $A_B x_B^* = b \implies x_B^* = A_B^{-1} b$；又 $x^* \in P_{\text{std}}$，故 $x_B^* \ge 0$。
>
> * **充分性（$\Leftarrow$）**：设存在 $|B| = m$ 使 $A_B$ 可逆、$x_N^* = 0$ 且 $x_B^* = A_B^{-1} b \ge 0$。因为 $x_N^* = 0$，所有严格正分量必然落在 $B$ 中，即 $S_+ \subseteq B$。线性无关向量组 $\{A_j : j \in B\}$ 的任意子集 $\{A_j : j \in S_+\}$ 仍线性无关！由上述关键引理，立刻得 $\operatorname{rank}(M) = n$，故 $x^*$ 是 BFS。 $\blacksquare$

---

### 4.3 极点个数的有限上界与组合爆炸警示

把定理 2.2.1 与定理 2.2.2 拼在一起，我们立刻收获一条意义非凡的推论：

> [!abstract] 推论 2.2.3（多面体极点个数的有限性上界）
> 1. 对一般型多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$（含 $m$ 条约束、维数为 $n$），$P$ 的极点（BFS）个数**有限**，且至多为：
>
> $$
> \bigl|\operatorname{ext}(P)\bigr| \le \binom{m}{n}.
> $$
>
> 2. 对标准型多面体 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$（含 $m$ 条等式、$n$ 个变量、$\operatorname{rank}(A) = m$），其极点个数至多为：
>
> $$
> \bigl|\operatorname{ext}(P_{\text{std}})\bigr| \le \binom{n}{m}.
> $$

**证明只需两行**：每个一般型 BFS 至少对应一组 $n$ 个线性无关的有效行下标（至多 $\binom{m}{n}$ 种选法），而任意一组 $n$ 个线性无关的等式 $A_I x = b_I$ 至多决定唯一一个解；标准型下每个 BFS 至少对应一组 $m$ 个线性无关列 $B$（至多 $\binom{n}{m}$ 种选法），且每个可逆基 $B$ 唯一决定 $x_B = A_B^{-1} b, \; x_N = 0$。 $\blacksquare$

> [!important] 为什么我们绝对不能“暴力穷举全部 BFS”来解线性规划？
> 推论 2.2.3 在**理论上**把不可数无穷变成了有限数，但在**计算上**却隐藏着恐怖的组合爆炸：
> 哪怕只是一个极小的工业模型（$m = 50$ 条资源约束、$n = 100$ 个决策变量），候选基总数已经高达：
>
> $$
> \binom{100}{50} \approx 1.0089 \times 10^{29}.
> $$
>
> 即使把全人类所有超级计算机加在一起，每秒算 $10^{18}$ 个基，也要算上 **3000 多年**！
> 所以我们绝不能盲目遍历所有顶点，而必须发明一种只沿着改善目标的棱边智能爬坡的导航算法——那就是下一章 [[co-ch03-s01-simplex-geometry-and-reduced-costs|第 3 章：单纯形法]] 的神威！

---

## 5. 现实应用与 Python 计算实战

定理 2.2.2 隐藏着一条令所有工业工程师和金融量化研究员拍案叫绝的**稀疏性规律**：

> **在含 $m$ 条核心资源约束、$n$ 种候选方案（$n \gg m$）的标准型线性规划中，任意一个基本可行解（BFS）最多只有 $m$ 个非零决策变量！**

回想 [[co-ch01-s01-history-fermat-kantorovich-dantzig|第 1.1 节]] 著名的 **1945 斯蒂格勒饮食问题**：市场上明明有 **77 种食物**，为什么 1947 年算出来的全局最便宜食谱竟然只买了 **5 种食物**（小麦粉、卷心菜、干海军豆、菠菜、牛肝），其余 72 种食物的购买量全部精确为 $0$？
答案就在定理 2.2.2 里——因为营养最低标准只有 **$m = 9$ 条约束**，所以任何最优 BFS 中，严格为正的食材种类永远不可能超过 $9$ 种！同样，在含 5000 种原料的化工配料、或含数千只债券的现金流匹配中，线性规划的最优解天生自带极简的“**稀疏结构**”。

### Python 实战：穷举全部 $\binom{5}{3} = 10$ 个基本解，与 `linprog` 及几何支撑超平面逐一核对

下面我们拿一个经典 2D 资源分配多面体练手：

$$
2x_1 + x_2 \le 10, \qquad x_1 + x_2 \le 7, \qquad x_1 \le 4, \qquad x_1 \ge 0, \quad x_2 \ge 0.
$$

引入松弛变量 $s_1, s_2, s_3 \ge 0$ 后化为标准型（$m = 3, \; n = 5$）：

$$
A_{\text{std}} = \begin{bmatrix} 2 & 1 & 1 & 0 & 0 \\ 1 & 1 & 0 & 1 & 0 \\ 1 & 0 & 0 & 0 & 1 \end{bmatrix}, \qquad b_{\text{std}} = \begin{bmatrix} 10 \\ 7 \\ 4 \end{bmatrix}.
$$

程序将依次完成：
1. 穷举全部 $\binom{5}{3} = 10$ 组列组合，精准分拣出**奇异基**、**不可行基本解**与**可行 BFS（极点）**；
2. 对每一个可行 BFS，直接套用**定理 2.2.1 证明中构造的公式** $c = -\sum_{i \in I(x^*)} a_i$，调用 `scipy.optimize.linprog` 验证它确实以严格正间隙（`gap > 0`）成为唯一最优顶点；
3. 画出 2D 几何图：完整展示 5 个绿色极点、4 个红色叉号（不可行基本解交点），以及在顶点 $(3, 4)$ 处由证明公式自动生成的唯一支撑超平面！

```python
import itertools
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import linprog

# 1. 经典 2D 多面体：2x1 + x2 <= 10, x1 + x2 <= 7, x1 <= 4, x1 >= 0, x2 >= 0
A_2d = np.array([
    [ 2.0,  1.0],  # 约束 1: 2x1 + x2 <= 10
    [ 1.0,  1.0],  # 约束 2: x1 + x2 <= 7
    [ 1.0,  0.0],  # 约束 3: x1 <= 4
    [-1.0,  0.0],  # 约束 4: -x1 <= 0 (x1 >= 0)
    [ 0.0, -1.0],  # 约束 5: -x2 <= 0 (x2 >= 0)
])
b_2d = np.array([10.0, 7.0, 4.0, 0.0, 0.0])

# 引入松弛变量 s1, s2, s3 >= 0 化为标准型 Ax = b, x >= 0 (m=3, n=5)
var_names = ["x1", "x2", "s1", "s2", "s3"]
A_std = np.array([
    [2.0, 1.0, 1.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 1.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, 1.0],
])
b_std = np.array([10.0, 7.0, 4.0])

# 2. 枚举标准型下全部 C(5, 3) = 10 组基下标，区分奇异基 / 不可行基本解 / 可行 BFS
bfs_points = []
infeas_points = []
singular_count = 0
print("=== 枚举标准型全部 C(5,3) = 10 组列组合 ===")
for B in itertools.combinations(range(5), 3):
    B_list = list(B)
    B_names = [var_names[i] for i in B_list]
    A_B = A_std[:, B_list]
    if abs(np.linalg.det(A_B)) < 1e-10:
        singular_count += 1
        print(f"  基 {B_names}: det = 0 -> 奇异基（列线性相关，无唯一基本解）")
        continue
    x_full = np.zeros(5)
    x_full[B_list] = np.linalg.solve(A_B, b_std)
    x_full = np.round(x_full, 6) + 0.0
    pt = x_full[:2]
    if np.all(x_full >= -1e-10):
        status = "可行 BFS (极点)"
        bfs_points.append((B_names, pt, x_full))
    else:
        status = "不可行基本解"
        infeas_points.append((B_names, pt, x_full))
    print(f"  基 {B_names}: (x1, x2) = ({pt[0]:4.1f}, {pt[1]:4.1f}), "
          f"全向量 = {np.round(x_full, 2).tolist()} -> {status}")

print(f"\n统计：奇异基 {singular_count} 个，不可行基本解 {len(infeas_points)} 个，可行 BFS {len(bfs_points)} 个。")

# 3. 验证定理 2.2.1 (BFS => 顶点)：为每个 BFS 构造唯一最优目标 c = -sum_{i in I(x*)} a_i
print("\n=== 定理 2.2.1 构造验证：为每个 BFS 构造唯一最优支撑目标 c ===")
V_bfs = np.array([p[1] for p in bfs_points])
for B_names, pt, _ in bfs_points:
    active = np.where(np.abs(A_2d @ pt - b_2d) < 1e-9)[0]
    c_vec = -np.sum(A_2d[active], axis=0) + 0.0
    res = linprog(c_vec, A_ub=A_2d[:3], b_ub=b_2d[:3], bounds=(0, None), method="highs")
    other_vals = [float(c_vec @ q) for q in V_bfs if np.linalg.norm(q - pt) > 1e-8]
    gap = min(other_vals) - res.fun
    print(f"  顶点 {pt.tolist()} (有效约束 {(active + 1).tolist()}): "
          f"c = {c_vec.tolist()} -> linprog 最优解 = {(np.round(res.x, 4) + 0.0).tolist()}, "
          f"严格领先其余极点 gap = {gap:.2f}")

# 4. 可视化：可行多面体、可行 BFS、不可行基本解与顶点 (3, 4) 处的唯一支撑超平面
fig, ax = plt.subplots(figsize=(6.8, 5.4))
x_grid = np.linspace(-0.5, 8.0, 400)
ax.plot(x_grid, 10 - 2 * x_grid, label=r"$2x_1 + x_2 = 10$", lw=1.6)
ax.plot(x_grid, 7 - x_grid, label=r"$x_1 + x_2 = 7$", lw=1.6)
ax.axvline(4, color="purple", ls="--", lw=1.5, label=r"$x_1 = 4$")

poly = np.array([[0, 0], [4, 0], [4, 2], [3, 4], [0, 7]])
ax.fill(poly[:, 0], poly[:, 1], alpha=0.22, color="mediumseagreen", label="Feasible polyhedron P")

for _, pt, _ in bfs_points:
    ax.scatter(pt[0], pt[1], color="forestgreen", s=75, zorder=5)
    ax.annotate(f"BFS ({pt[0]:.0f},{pt[1]:.0f})", pt, xytext=(6, 4), textcoords="offset points", fontsize=8.5)
for _, pt, _ in infeas_points:
    ax.scatter(pt[0], pt[1], color="crimson", marker="x", s=75, lw=2, zorder=5)
    ax.annotate(f"Infeas ({pt[0]:.0f},{pt[1]:.0f})", pt, xytext=(5, -11), textcoords="offset points", fontsize=8, color="crimson")

ax.plot(x_grid, (17 - 3 * x_grid) / 2, color="darkorange", ls=":", lw=2.2,
        label=r"Supporting hyperplane at $(3,4)$: $-3x_1 - 2x_2 = -17$")

ax.set_xlim(-0.5, 7.8); ax.set_ylim(-0.5, 10.8)
ax.set_xlabel(r"$x_1$"); ax.set_ylabel(r"$x_2$")
ax.set_title("Feasible BFS (Extreme Points) vs Infeasible Basic Solutions")
ax.legend(loc="upper right", fontsize=8); ax.grid(alpha=0.25)
plt.tight_layout(); plt.show()
```

**实测输出解读**：

```text
=== 枚举标准型全部 C(5,3) = 10 组列组合 ===
  基 ['x1', 'x2', 's1']: (x1, x2) = ( 4.0,  3.0), 全向量 = [4.0, 3.0, -1.0, 0.0, 0.0] -> 不可行基本解
  基 ['x1', 'x2', 's2']: (x1, x2) = ( 4.0,  2.0), 全向量 = [4.0, 2.0, 0.0, 1.0, 0.0] -> 可行 BFS (极点)
  基 ['x1', 'x2', 's3']: (x1, x2) = ( 3.0,  4.0), 全向量 = [3.0, 4.0, 0.0, 0.0, 1.0] -> 可行 BFS (极点)
  基 ['x1', 's1', 's2']: (x1, x2) = ( 4.0,  0.0), 全向量 = [4.0, 0.0, 2.0, 3.0, 0.0] -> 可行 BFS (极点)
  基 ['x1', 's1', 's3']: (x1, x2) = ( 7.0,  0.0), 全向量 = [7.0, 0.0, -4.0, 0.0, -3.0] -> 不可行基本解
  基 ['x1', 's2', 's3']: (x1, x2) = ( 5.0,  0.0), 全向量 = [5.0, 0.0, 0.0, 2.0, -1.0] -> 不可行基本解
  基 ['x2', 's1', 's2']: det = 0 -> 奇异基（列线性相关，无唯一基本解）
  基 ['x2', 's1', 's3']: (x1, x2) = ( 0.0,  7.0), 全向量 = [0.0, 7.0, 3.0, 0.0, 4.0] -> 可行 BFS (极点)
  基 ['x2', 's2', 's3']: (x1, x2) = ( 0.0, 10.0), 全向量 = [0.0, 10.0, 0.0, -3.0, 4.0] -> 不可行基本解
  基 ['s1', 's2', 's3']: (x1, x2) = ( 0.0,  0.0), 全向量 = [0.0, 0.0, 10.0, 7.0, 4.0] -> 可行 BFS (极点)

统计：奇异基 1 个，不可行基本解 4 个，可行 BFS 5 个。

=== 定理 2.2.1 构造验证：为每个 BFS 构造唯一最优支撑目标 c ===
  顶点 [4.0, 2.0] (有效约束 [1, 3]): c = [-3.0, -1.0] -> linprog 最优解 = [4.0, 2.0], 严格领先其余极点 gap = 1.00
  顶点 [3.0, 4.0] (有效约束 [1, 2]): c = [-3.0, -2.0] -> linprog 最优解 = [3.0, 4.0], 严格领先其余极点 gap = 1.00
  顶点 [4.0, 0.0] (有效约束 [3, 5]): c = [-1.0, 1.0] -> linprog 最优解 = [4.0, 0.0], 严格领先其余极点 gap = 2.00
  顶点 [0.0, 7.0] (有效约束 [2, 4]): c = [0.0, -1.0] -> linprog 最优解 = [0.0, 7.0], 严格领先其余极点 gap = 3.00
  顶点 [0.0, 0.0] (有效约束 [4, 5]): c = [1.0, 1.0] -> linprog 最优解 = [0.0, 0.0], 严格领先其余极点 gap = 4.00
```

> [!important] 细品两个几何与代数的绝妙对应
> 1. **为什么基 `['x2', 's1', 's2']` 是奇异基（`det = 0`）？** 令它的非基变量为零就是同时要求 $x_1 = 0$ 且 $s_3 = 0$（即 $x_1 = 4$）——这是两条**平行线** $x_1 = 0$ 与 $x_1 = 4$，在平面上永不相交！代数上的“列线性相关（$\det(A_B) = 0$）”竟然精准翻译了几何上的“两条约束边界互相平行”！
> 2. **为什么基 `['x1', 'x2', 's1']` 给出不可行基本解 $(4, 3)$？** 它的非基变量是 $s_2 = 0, s_3 = 0$，即直线 $x_1 + x_2 = 7$ 与 $x_1 = 4$ 的交点 $(4, 3)$；代回第一条约束发现 $2(4) + 3 = 11 > 10$，松弛变量 $s_1 = -1 < 0$，完美对应几何上它跑出了半空间 $2x_1 + x_2 \le 10$ 之外！

---

## 6. 分层思考题（Exercises）

### A. 几何与代数直觉辨析
1. 在标准型多面体 $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$（$m = 3, \; n = 5$）中，给定两个不同的可行基 $B_1, B_2$，它们被称为**相邻基（Adjacent Bases）**如果它们恰好共享 $m - 1$ 个基下标（即只交换 1 个变量进基、1 个变量出基）。在上面 Python 输出的 5 个可行 BFS 中，检查顶点 $(0, 0)$（基 `['s1','s2','s3']`）与哪几个顶点对应的基恰好只差 1 个元素？它们在几何图形上是不是正好被五边形的**棱（Edge）**连在一起？
   > [!tip]- 思路提示
   > 对照表格：`['s1','s2','s3']` 只换掉 `s3` 为 `x1` 得到 `['x1','s1','s2']` $\to (4, 0)$；只换掉 `s2` 为 `x2` 得到 `['x2','s1','s3']` $\to (0, 7)$！两者正是 $(0, 0)$ 沿坐标轴出发的两条棱的邻居——这正是第 3 章单纯形法“每次换一个基变量 = 沿一条棱跳到相邻顶点”的直观起源！
2. 考察二维无限带状区域 $P = \{(x_1, x_2) \in \mathbb{R}^2 : 0 \le x_2 \le 1\}$。它有多少个极点？多少个 BFS？为什么它的所有约束法向量拼成矩阵 $A$ 后，无论怎么选行都凑不出 $2$ 个线性无关的行？

### B. 严格证明
3. **（极点的对称微扰等价刻画）** 证明对任意凸集 $P \subseteq \mathbb{R}^n$ 与 $x^* \in P$，$x^*$ 是 $P$ 的极点，当且仅当**不存在非零向量 $d \in \mathbb{R}^n \setminus \{0\}$** 使得 $x^* + d \in P$ 且 $x^* - d \in P$。
   > [!tip]- 思路提示
   > 若 $x^* = \lambda y + (1 - \lambda) z$（$y \ne z, \; \lambda \in (0, 1)$），不妨设 $\lambda \le 1/2$（否则互换 $y, z$），令 $d = \lambda(y - x^*) \ne 0$，检验 $x^* + d$ 与 $x^* - d$ 均可以写成 $y, z$ 的凸组合从而落在 $P$ 内！反方向只需取 $y = x^* + d, \; z = x^* - d, \; \lambda = 1/2$。
4. **（无非负约束的等式+双边盒式界多面体的极点）** 考虑带盒式上下界的多面体 $P_{\text{box}} = \{x \in \mathbb{R}^n : Ax = b, \; l \le x \le u\}$，其中 $A \in \mathbb{R}^{m \times n}$ 行满秩，且 $l_j < u_j$（$\forall j$）。利用定理 2.2.1 证明：$x^* \in P_{\text{box}}$ 是极点，当且仅当满足 $l_j < x_j^* < u_j$ 的“自由分量”对应的列向量 $\{A_j : l_j < x_j^* < u_j\}$ 线性无关！（因此任何极点中，至多有 $m$ 个变量严格落在区间 $(l_j, u_j)$ 内部，其余变量全卡在 $l_j$ 或 $u_j$ 边界上！）
5. **（线性规划解的非负拆分为何天然互斥？）** 回顾 [[co-ch01-s02-standard-form-and-modeling-grammar|第 1.2 节]] 中把自由变量拆成 $x_j = x_j^+ - x_j^-$（$x_j^+, x_j^- \ge 0$）的技巧。直接利用定理 2.2.2，两行证明：在标准型多面体的**任何基本可行解（BFS）**中，绝不可能同时出现 $x_j^+ > 0$ 且 $x_j^- > 0$！
   > [!tip]- 思路提示
   > 变量 $x_j^+$ 与 $x_j^-$ 在约束矩阵 $A$ 中对应的两列互为相反数（$A_{j^-} = -A_{j^+}$），必然线性相关！因此它们绝不可能同时进入可逆基 $B$，从而至少有一个是非基变量（取值为 $0$）！

### C. Python 建模实验
6. 试着把 3 维单位超立方体 $[0, 1]^3$ 加上一条切角约束 $x_1 + x_2 + x_3 \le 2.5$（共 7 条不等式约束），改写为标准型并编写 Python 脚本枚举全部基本解：
   * **(a)** 一共有多少个可行 BFS（几何极点）？
   * **(b)** 切掉 $(1, 1, 1)$ 这个角之后，新长出来的三角形切面贡献了哪 3 个新极点？
   * **(c)** 如果把右端项从 $2.5$ 改成 $2.0$（使平面 $x_1 + x_2 + x_3 = 2$ 恰好同时穿过 $(1,1,0), (1,0,1), (0,1,1)$ 三个旧顶点），观察这时在每个穿过点处分别有几个不同基映射到同一个几何点？——这道实验将直接带你撞进下一节的核心主题：**退化**！

---

## 下节预告

刚才的 Python 实验中，五边形的 5 个极点与 5 个可行基是一一对应的（每个顶点恰好只有 2 条有效约束）。可如果在 2 维平面上 **3 条直线**偏偏交于同一点，或者在 3 维金字塔顶端 **4 个侧面**汇聚于同一尖顶，会发生什么？同一个几何顶点突然冒出好几个不同的代数基！

下一节 [[co-ch02-s03-degeneracy-and-polyhedral-dimension|第 2.3 节：退化、冗余约束与多面体维数]] 将深入剖开这个既诱发单纯形死循环、又撕裂经济学影子价格的奇特几何现象！
