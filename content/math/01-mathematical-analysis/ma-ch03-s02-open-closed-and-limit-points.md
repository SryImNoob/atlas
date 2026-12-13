---
title: "3.2 开集、闭集与聚点拓扑"
book: mathematical-analysis
part: "Part I"
chapter: "03"
section: "02"
type: section
mastery: todo
aliases:
  - "Open and Closed Sets"
  - "Limit Points"
  - "Closure Interior Boundary"
  - "Relative Topology"
  - "开集与闭集"
  - "聚点与闭包"
  - "相对拓扑"
prerequisites:
  - "[[ma-ch01-s03-completeness-and-supremum]]"
  - "[[ma-ch02-s01-sequence-limits-and-algebra]]"
  - "[[ma-ch03-s01-metric-spaces-and-norms]]"
bridges:
  - "[[ma-ch03-s03-compactness-and-heine-borel]]"
  - "[[ma-ch04-s02-continuity-and-discontinuities]]"
  - "[[co-ch05-s01-affine-convex-sets-and-cones]]"
  - "[[co-ch08-s02-slater-condition-and-strong-duality]]"
  - "[[co-ch12-s02-log-barrier-and-central-path]]"
tags:
  - math/analysis
  - math/topology
  - math/open-closed-sets
  - math/metric-spaces
updated: 2026-12-12
---

# 第 3 章 第 2 节：开集、闭集、聚点、闭包、内部与边界（Open Sets, Closed Sets, Limit Points, and Metric Topology）

> [!quote] Felix Hausdorff（1914，《集合论纲要》/ *Grundzüge der Mengenlehre*）
> “如果抽去数字的大小与坐标的刚性，仅保留‘邻域’之间相互包容的纯粹关系，我们便抵达了分析学最底层、最坚固的骨架——拓扑空间。”

---

## 1. 历史与现实引子：从康托尔的“导集”到豪斯多夫 1914 的拓扑革命

你可能以为“开集”、“闭集”和“聚点”是数学家在黑板前凭空编出来的抽象文字游戏——事实上，它们诞生于 19 世纪最炽热的物理学争论：**傅里叶级数的唯一性问题**！

1870 年代，年轻的**格奥尔格·康托尔（Georg Cantor）**在研究“如果一个三角级数在几乎所有点都收敛于 $0$，它的系数是否全为 $0$”时，需要精确刻画那些“坏点（例外点）”在实数轴上的聚集方式。他把一个集合 $E$ 所有**聚点（Limit Points）**收集起来，称为 $E$ 的**导集（Derived Set, $E'$）**——这不仅催生了点集拓扑的雏形，还直接把康托尔引向了无穷基数与集合论的伟大发现！

然而，真正把散落在实直线、欧氏空间与函数空间里的“开、闭、边界、邻域”碎片锻造成一座公理化大教堂的人，是德国数学家（兼哲人作家）**费利克斯·豪斯多夫（Felix Hausdorff）**。1914 年，他在巨著《集合论纲要》（*Grundzüge der Mengenlehre*）中给出了邻域与**拓扑空间（Topological Space）**的现代公理体系：
* 在这套新语言里，**开集（Open Set）**成为最原子的基因——只要规定了哪些集合是开集（满足“任意并仍开、有限交仍开”两条铁律），你甚至不需要具体计算距离公式，就能定义收敛、连续、紧致与连通！
* 而在现代工程世界里，这些概念无处不在：在凸优化里，为什么最优解总爱死死贴在可行域的**边界（Boundary）**上？为什么内点法（Interior-Point Methods）必须死守可行域的**内部（Interior）**？为什么闭可行域才能防止最优解在边界“溜走”？答案全藏在本节的拓扑骨架之中！

---

## 2. 背景补给站：德·摩根定律与“集合不是门”警告

> [!info]- 背景补给（集合论与逻辑防坑）：开/闭拓扑里最常踩的两颗雷
> 1. **无穷指标集的德·摩根定律（De Morgan's Laws）**：设 $\{A_\alpha\}_{\alpha \in I}$ 是全空间 $X$ 的任意一族子集（指标集 $I$ 可有限、可数甚至不可数），记补集 $A^c := X \setminus A$。则恒有完全对称的对偶恒等式：
>
> $$
> \left(\bigcup_{\alpha \in I} A_\alpha\right)^c = \bigcap_{\alpha \in I} A_\alpha^c, \qquad \left(\bigcap_{\alpha \in I} A_\alpha\right)^c = \bigcup_{\alpha \in I} A_\alpha^c.
> $$
>
>    *(这组对偶律让“开集的定理”和“闭集的定理”像照镜子一样一键互译！)*
> 2. **顶级防坑警报：集合不是门（Sets Are NOT Doors）！**
>    日常生活里，一扇门要么开着、要么关着，二者必居其一。可是在拓扑学里，**“开集”与“闭集”既不互斥，也不穷尽**！任意子集 $E \subseteq X$ 共有四种可能状态：
>    * **只开不闭**：如 $\mathbb{R}$ 中的 $(0, 1)$；
>    * **只闭不开**：如 $\mathbb{R}$ 中的 $[0, 1]$ 或单点集 $\{0\}$；
>    * **既不开也不闭**：如 $\mathbb{R}$ 中的半开区间 $[0, 1)$ 或有理数集 $\mathbb{Q}$；
>    * **既开又闭（Clopen）**：在任意度量空间 $(X, d)$ 中，空集 $\emptyset$ 和全空间 $X$ 永远**既开又闭**！（在离散度量空间中，**每一个子集**都既开又闭！）

---

## 3. 直觉与核心定义：开球、开闭集、聚点与拓扑四件套

### 3.1 开球、开集与闭集

在度量空间 $(X, d)$ 中，扮演一维开区间 $(x - r, x + r)$ 角色的基本构件，就是**开球**。

> [!note] 定义 3.2.1（开球与闭球 / Open Ball & Closed Ball）
> 设 $(X, d)$ 为度量空间，$x \in X$，$r > 0$。
> * 以 $x$ 为中心、$r$ 为半径的**开球（Open Ball / $r$-Neighborhood）**定义为：
>
> $$
> B_d(x, r) := \{y \in X : d(x, y) < r\}.
> $$
>
> * 以 $x$ 为中心、$r$ 为半径的**闭球（Closed Ball）**定义为：
>
> $$
> \overline{B}_d(x, r) := \{y \in X : d(x, y) \le r\}.
> $$

> [!tip] 几何直觉：开球绝不一定长得像“圆球”！
> 开球的形状完全取决于你选用的度量 $d$：在 $\mathbb{R}^2$ 中，$B_{d_2}$ 是圆盘，$B_{d_1}$ 是斜菱形，$B_{d_\infty}$ 是正方形；而在**法国铁路度量** $d_{\text{rail}}$ 下，以非原点 $x_0 = (1.2, 0)$ 为中心、半径 $r = 1.6$ 的开球，竟然是“沿 $+x$ 轴的一条开线段 $(0, 2.8)$”再加上“绕巴黎（原点）的一个半径 $0.4$ 的小圆盘”！

有了开球，我们可以给“没有贴着悬崖边缘”的集合下精确定义：

> [!note] 定义 3.2.2（开集与闭集 / Open Set & Closed Set）
> 设 $(X, d)$ 为度量空间，$U, F \subseteq X$。
> 1. 称 $U$ 为 $(X, d)$ 中的**开集（Open Set）**，如果对 $U$ 中**每一个**点 $x \in U$，都存在某个半径 $r_x > 0$（可依赖 $x$），使得整个开球都安稳地落在 $U$ 内部：
>
> $$
> B_d(x, r_x) \subseteq U.
> $$
>
> 2. 称 $F$ 为 $(X, d)$ 中的**闭集（Closed Set）**，如果它的补集 $F^c = X \setminus F$ 是开集。

**直觉翻译**：$U$ 是开集，意味着站在 $U$ 里任何一点 $x$，你周围都有一圈至少半径 $r_x > 0$ 的“安全缓冲气囊”——往任意方向挪动一小步，绝不会掉出 $U$ 外面！（空集 $\emptyset$ 真空满足该条件，故 $\emptyset$ 是开集；从而全空间 $X = \emptyset^c$ 是闭集，同时 $X$ 显然也是开集，故 $\emptyset = X^c$ 也是闭集。）

---

### 3.2 聚点、孤立点与拓扑三剑客（内部、闭包、边界）

现在我们把一个任意子集 $E \subseteq X$ 放到显微镜下，把空间里的点按它们与 $E$ 的亲疏关系彻底分类：

> [!note] 定义 3.2.3（聚点、孤立点、内部、闭包与边界）
> 设 $(X, d)$ 为度量空间，$E \subseteq X$，点 $x \in X$（注意 $x$ 未必属于 $E$！）。
> 1. **聚点 / 极限点（Limit Point / Accumulation Point）**：若对**任意** $r > 0$，去心开球 $B_d(x, r) \setminus \{x\}$ 内都至少含有一个 $E$ 中的点，即
>
> $$
> \forall r > 0, \quad \bigl(B_d(x, r) \setminus \{x\}\bigr) \cap E \neq \emptyset,
> $$
>
>    则称 $x$ 是 $E$ 的一个**聚点**。$E$ 的全体聚点组成的集合称为 $E$ 的**导集（Derived Set）**，记作 $E'$。
> 2. **孤立点（Isolated Point）**：若 $x \in E$ 但 $x \notin E'$（即存在 $r > 0$ 使得 $B_d(x, r) \cap E = \{x\}$），则称 $x$ 是 $E$ 的**孤立点**。
> 3. **内部（Interior）**：若存在 $r > 0$ 使 $B_d(x, r) \subseteq E$，称 $x$ 为 $E$ 的**内点**。全体内点组成 $E$ 的**内部**，记作 $\operatorname{int}(E)$ 或 $E^\circ$。
> 4. **闭包（Closure）**：若对任意 $r > 0$ 均有 $B_d(x, r) \cap E \neq \emptyset$，称 $x$ 为 $E$ 的**附着点（Adherent Point）**。全体附着点组成 $E$ 的**闭包**，记作 $\overline{E}$。容易看出 $\overline{E} = E \cup E'$！
> 5. **边界（Boundary）**：若对任意 $r > 0$，开球 $B_d(x, r)$ 既碰到 $E$ 又碰到 $E^c$（即 $B_d(x, r) \cap E \neq \emptyset$ 且 $B_d(x, r) \cap E^c \neq \emptyset$），称 $x$ 为 $E$ 的**边界点**。全体边界点组成 $E$ 的**边界**，记作 $\partial E$。
> 6. **稠密集（Dense Set）**：若 $\overline{E} = X$，称 $E$ 在 $X$ 中**稠密**（例如 [[ma-ch01-s03-completeness-and-supremum|第 1.3 节]] 证过 $\overline{\mathbb{Q}} = \mathbb{R}$）。

一眼看穿内部、闭包与边界的几何解剖关系：

$$
\operatorname{int}(E) \subseteq E \subseteq \overline{E}, \qquad \partial E = \overline{E} \cap \overline{E^c} = \overline{E} \setminus \operatorname{int}(E), \qquad X = \operatorname{int}(E) \sqcup \partial E \sqcup \operatorname{int}(E^c).
$$

（全空间 $X$ 被毫不重叠地切成了三块：严格在里面 $\operatorname{int}(E)$、骑在墙头上 $\partial E$、严格在外面 $\operatorname{int}(E^c)$！）

> [!warning] 两个极易掉坑的拓扑反直觉陷阱！
> 1. **开球的闭包 $\overline{B_d(x, r)}$ 未必等于闭球 $\{y : d(x, y) \le r\}$！**
>    在 $\mathbb{R}^n$ 的任意范数空间里它们确实相等；但在一般度量空间里**未必**！反例：取至少含两点的离散度量空间 $(X, d_{\text{disc}})$，半径 $r = 1$。开球 $B(x, 1) = \{y : d_{\text{disc}}(x, y) < 1\} = \{x\}$ 是单点闭集，因此它的闭包仍是 $\overline{B(x, 1)} = \{x\}$；然而闭球 $\{y : d_{\text{disc}}(x, y) \le 1\} = X$ 却是整个空间！
> 2. **有理数集 $\mathbb{Q}$ 的“内部空空如也，边界铺满全宇宙”！**
>    在 $\mathbb{R}$ 中，任何开区间里都有无理数，故 $\operatorname{int}(\mathbb{Q}) = \emptyset$；任何开区间里又都有有理数，故 $\overline{\mathbb{Q}} = \mathbb{R}$；从而 $\partial \mathbb{Q} = \overline{\mathbb{Q}} \setminus \operatorname{int}(\mathbb{Q}) = \mathbb{R}$！

---

### 3.3 相对拓扑（子空间拓扑）

开集与闭集**绝不是集合本身的绝对属性，它取决于你把集合放在哪个“大环境（Ambient Space）”里看！**

> [!note] 定义 3.2.4（子空间与相对开闭集 / Subspace / Relative Topology）
> 设 $(X, d)$ 是度量空间，$Y \subseteq X$ 是非空子集。将度量 $d$ 限制在 $Y \times Y$ 上，$(Y, d|_Y)$ 本身构成一个度量空间，称为 $(X, d)$ 的**度量子空间（Metric Subspace）**。
> 子集 $V \subseteq Y$ 称为**相对于 $Y$ 是开集（Open in $Y$）**，如果对每个 $y \in V$ 存在 $r > 0$，使得 $Y$ 中的开球 $B_Y(y, r) := B_X(y, r) \cap Y \subseteq V$。对称地，若 $Y \setminus V$ 在 $Y$ 中开，称 $V$ **相对于 $Y$ 是闭集**。

**生动案例**：考虑半开区间 $V = [0, 1)$。
* 放在大环境 $X = \mathbb{R}$ 中看，$0$ 左侧没有安全气囊，所以 $V$ **不是** $\mathbb{R}$ 中的开集；
* 放在子空间 $Y = [0, 2]$ 中看，$Y$ 根本没有负数！于是 $B_Y(0, 1/2) = (-1/2, 1/2) \cap [0, 2] = [0, 1/2) \subseteq V$，所以 $V = [0, 1)$ 在 $Y = [0, 2]$ 中是货真价实的**相对开集**！（这正是连续优化中“相对内部 $\operatorname{relint}(C)$”概念的拓扑母体！）

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 拓扑学的核心基石：开球皆开，以及开/闭集的并交法则

> [!abstract] 定理 3.2.5（开球开性与开/闭集的拓扑运算律）
> 在任意度量空间 $(X, d)$ 中：
> 1. **（开球是开集，闭球是闭集）** 对任意 $x \in X$ 与 $r > 0$，开球 $B_d(x, r)$ 是开集，闭球 $\overline{B}_d(x, r)$ 是闭集。
> 2. **（开集公理）**
>    * $\emptyset$ 与 $X$ 是开集；
>    * **任意多个**开集的并 $\bigcup_{\alpha \in I} U_\alpha$ 是开集；
>    * **有限多个**开集的交 $\bigcap_{k=1}^m U_k$ 是开集。
> 3. **（闭集对偶公理）**
>    * $\emptyset$ 与 $X$ 是闭集；
>    * **任意多个**闭集的交 $\bigcap_{\alpha \in I} F_\alpha$ 是闭集；
>    * **有限多个**闭集的并 $\bigcup_{k=1}^m F_k$ 是闭集。

> [!tip] 草稿思维（Scratchwork：为什么交集必须“有限”，而并集可以“任意无穷”？）
> 1. **证明开球 $B(x, r)$ 是开集**：在球里任选一点 $y \in B(x, r)$，它到球心的距离 $d(x, y) < r$，距离球壁还剩下一段正的余量 $\delta := r - d(x, y) > 0$！拿这段余量 $\delta$ 当小圆半径画 $B(y, \delta)$，由三角不等式，小圆里任何点 $z$ 到 $x$ 的距离满足 $d(x, z) \le d(x, y) + d(y, z) < d(x, y) + (r - d(x, y)) = r$，完美装进大球！
> 2. **为什么有限交保持开性，无穷交却会翻车？**
>    若 $x \in U_1 \cap U_2 \cap \dots \cap U_m$，对每个 $U_k$ 我们都有一个正气囊半径 $r_k > 0$。要让一个气囊同时装进所有 $U_k$，自然取**最小半径** $r := \min(r_1, r_2, \dots, r_m)$！
>    * **有限个正数的最小值一定严格大于 $0$**（$r > 0$）——证明成功！
>    * 可如果是**无穷多个正数**（如 $r_n = 1/n$），它们的下确界 $\inf_{n \ge 1} (1/n) = 0$，气囊被挤扁成 $0$ 了！
>    立刻构造出教科书级反例：令开集 $V_n := \left(-\frac{1}{n}, 1 + \frac{1}{n}\right)$，任意有限交都是开区间，可它们的无穷交是
>
> $$
> \bigcap_{n=1}^\infty \left(-\frac{1}{n}, \; 1 + \frac{1}{n}\right) = [0, 1] \qquad \text{（变成了闭集，彻底失去开性！）}
> $$
>
>    同理，取补集立即得到**无穷多个闭集的并未必是闭集**：$\bigcup_{n=2}^\infty \left[\frac{1}{n}, 1 - \frac{1}{n}\right] = (0, 1)$！

> [!example]- 正式证明（点击展开自测）
> **证明（1）**：
> * **开球是开集**：任取 $y \in B_d(x, r)$，则 $d(x, y) < r$。令 $\delta := r - d(x, y) > 0$。对任意 $z \in B_d(y, \delta)$，由三角不等式：
>
> $$
> d(x, z) \le d(x, y) + d(y, z) < d(x, y) + \delta = r,
> $$
>
>   故 $z \in B_d(x, r)$，即 $B_d(y, \delta) \subseteq B_d(x, r)$。因此 $B_d(x, r)$ 为开集。
> * **闭球是闭集**：只需证补集 $W := X \setminus \overline{B}_d(x, r) = \{y \in X : d(x, y) > r\}$ 是开集。任取 $y \in W$，令 $\delta := d(x, y) - r > 0$。对任意 $z \in B_d(y, \delta)$，由反三角不等式（定理 3.1.4）：
>
> $$
> d(x, z) \ge d(x, y) - d(y, z) > d(x, y) - \delta = r,
> $$
>
>   故 $z \in W$，即 $B_d(y, \delta) \subseteq W$。因此 $\overline{B}_d(x, r)$ 是闭集。
>
> **证明（2）**：
> * **任意并**：设 $\{U_\alpha\}_{\alpha \in I}$ 皆为开集，令 $U = \bigcup_{\alpha \in I} U_\alpha$。任取 $x \in U$，则至少存在某个指标 $\alpha_0 \in I$ 使得 $x \in U_{\alpha_0}$。因 $U_{\alpha_0}$ 为开集，存在 $r > 0$ 使 $B_d(x, r) \subseteq U_{\alpha_0} \subseteq U$。故 $U$ 为开集。
> * **有限交**：设 $U_1, \dots, U_m$ 皆为开集，令 $U = \bigcap_{k=1}^m U_k$。若 $U = \emptyset$ 则显然开；否则任取 $x \in U$，则对每个 $k \in \{1, \dots, m\}$ 均有 $x \in U_k$，故存在 $r_k > 0$ 使 $B_d(x, r_k) \subseteq U_k$。令
>
> $$
> r := \min\{r_1, r_2, \dots, r_m\} > 0.
> $$
>
>   则对每个 $k$ 都有 $B_d(x, r) \subseteq B_d(x, r_k) \subseteq U_k$，从而 $B_d(x, r) \subseteq \bigcap_{k=1}^m U_k = U$。故 $U$ 为开集。
>
> **证明（3）**：
> 设 $\{F_\alpha\}_{\alpha \in I}$ 皆为闭集，则每个 $F_\alpha^c$ 皆为开集。由德·摩根定律与（2）：
> * $\left(\bigcap_{\alpha \in I} F_\alpha\right)^c = \bigcup_{\alpha \in I} F_\alpha^c$ 为任意开集之并，故开，从而 $\bigcap_{\alpha \in I} F_\alpha$ 为闭集；
> * $\left(\bigcup_{k=1}^m F_k\right)^c = \bigcap_{k=1}^m F_k^c$ 为有限开集之交，故开，从而 $\bigcup_{k=1}^m F_k$ 为闭集。 $\blacksquare$

---

### 4.2 分析学实战最强大的工具：闭集的聚点与序列刻画定理

在实际解题中，直接验证“补集是开集”有时非常笨拙；分析学家最爱的武器是下面这座**三位一体等价桥**——在度量空间中，**“闭集”等价于“包含所有聚点”，也等价于“对取极限封闭”**！

> [!abstract] 定理 3.2.6（闭集的聚点刻画、序列刻画与闭包/内部极值性）
> 设 $(X, d)$ 为度量空间，$F, E \subseteq X$。
> 1. **（闭集三等价）** 以下三个命题彼此等价：
>    * (a) $F$ 是闭集（即 $F^c$ 是开集）；
>    * (b) $F$ 包含它的所有聚点（即 $F' \subseteq F$，等价于 $F = \overline{F}$）；
>    * (c) **（序列刻画）** 对 $F$ 中任意在 $X$ 内收敛的序列 $(x_k)_{k=1}^\infty \subseteq F$，若 $x_k \xrightarrow{d} x \in X$，则必有 $x \in F$。
> 2. **（闭包的极值刻画）** $\overline{E} = E \cup E'$ 是闭集，且等于**包含 $E$ 的所有闭集的交集**（即包含 $E$ 的**最小闭集**）。此外，$x \in \overline{E} \iff$ 存在 $E$ 中序列 $(x_k)$ 使 $x_k \xrightarrow{d} x$。
> 3. **（内部的极值刻画）** $\operatorname{int}(E)$ 是开集，且等于**包含于 $E$ 的所有开集的并集**（即包含于 $E$ 的**最大开集**）。

> [!tip] 草稿思维（Scratchwork：从开球跳到序列的万能钥匙 $r_k = 1/k$！）
> 为什么度量空间里的“拓扑语言（开球/聚点）”可以无损翻译成“第 2 章的序列语言”？
> 秘诀只有一句话：**在度量空间里，我们拥有可数族收缩开球 $B_d(x, 1/k)$（$k = 1, 2, 3, \dots$）！**
> * 如果 $x \in \overline{E}$，那么对每个 $k \in \mathbb{N}$，开球 $B_d(x, 1/k)$ 里一定有 $E$ 的点，挑一个记作 $x_k \in E$，于是 $d(x_k, x) < 1/k \to 0$，立刻造出一条在 $E$ 中逼近 $x$ 的序列！
> * 顺手提醒一个**高阶拓扑彩蛋**：在没有度量的一般拓扑空间（非第一可数空间）里，序列刻画其实会失效——“序列决定拓扑”正是度量空间赠予分析学家的超级福利！

> [!example]- 正式证明（点击展开自测）
> **证明（1）循环链 (a) $\implies$ (c) $\implies$ (b) $\implies$ (a)**：
> * **(a) $\implies$ (c)**：设 $F$ 是闭集（故 $F^c$ 是开集），且 $(x_k) \subseteq F$ 满足 $x_k \to x \in X$。用反证法：假设 $x \notin F$，即 $x \in F^c$。因 $F^c$ 为开集，存在 $r > 0$ 使 $B_d(x, r) \subseteq F^c$，即 $B_d(x, r) \cap F = \emptyset$。但 $x_k \to x$ 意味着存在 $N$ 使 $d(x_N, x) < r$，故 $x_N \in B_d(x, r) \cap F$，矛盾！因此 $x \in F$。
> * **(c) $\implies$ (b)**：设 $x \in F'$ 是 $F$ 的任意聚点。对每个 $k \in \mathbb{N}$，由聚点定义，$(B_d(x, 1/k) \setminus \{x\}) \cap F \neq \emptyset$，于是可选取 $x_k \in F$ 满足 $0 < d(x_k, x) < 1/k$。显然序列 $(x_k) \subseteq F$ 且 $x_k \to x$。由假设 (c) 即得 $x \in F$，故 $F' \subseteq F$。
> * **(b) $\implies$ (a)**：假设 $F' \subseteq F$，欲证 $F^c$ 是开集。任取 $x \in F^c$。因 $x \notin F$ 且 $F' \subseteq F$，故 $x \notin F'$（$x$ 不是 $F$ 的聚点）。由聚点定义的否定，存在 $r > 0$ 使 $(B_d(x, r) \setminus \{x\}) \cap F = \emptyset$。又因 $x \notin F$，直接有 $B_d(x, r) \cap F = \emptyset$，即 $B_d(x, r) \subseteq F^c$。故 $F^c$ 是开集，$F$ 是闭集！
>
> **证明（2）闭包性质**：
> * 先证 $(\overline{E})^c$ 是开集（从而 $\overline{E}$ 是闭集）：任取 $x \notin \overline{E}$。由附着点定义的否定，存在 $r > 0$ 使 $B_d(x, r) \cap E = \emptyset$。我们要说明整个开球 $B_d(x, r)$ 都落在 $(\overline{E})^c$ 中：任取 $y \in B_d(x, r)$，因开球本身是开集（定理 3.2.5），存在 $\delta > 0$ 使 $B_d(y, \delta) \subseteq B_d(x, r)$，从而 $B_d(y, \delta) \cap E = \emptyset$，即 $y \notin \overline{E}$！故 $B_d(x, r) \subseteq (\overline{E})^c$，$\overline{E}$ 是闭集。
> * 再证极小性：记 $\mathcal{F} := \{K \subseteq X : K \text{ 闭且 } E \subseteq K\}$。因 $\overline{E} \in \mathcal{F}$，有 $\bigcap_{K \in \mathcal{F}} K \subseteq \overline{E}$。反之，对任意 $K \in \mathcal{F}$，因 $E \subseteq K$ 必有 $E' \subseteq K' \subseteq K$（由 (1)(b)），故 $\overline{E} = E \cup E' \subseteq K$，从而 $\overline{E} \subseteq \bigcap_{K \in \mathcal{F}} K$。两者相等！
> * 序列刻画：若 $x \in \overline{E}$，对每个 $k \in \mathbb{N}$ 取 $x_k \in B_d(x, 1/k) \cap E$ 得 $x_k \to x$；反之若 $(x_k) \subseteq E$ 收敛于 $x$，则任给 $r > 0$ 最终有 $x_k \in B_d(x, r) \cap E \neq \emptyset$，故 $x \in \overline{E}$。
>
> **证明（3）内部性质**：
> 记 $\mathcal{G} := \{U \subseteq X : U \text{ 开且 } U \subseteq E\}$。由定理 3.2.5，$W := \bigcup_{U \in \mathcal{G}} U$ 是开集且 $W \subseteq E$。若 $x \in W$，则 $x$ 属于某个开集 $U \subseteq E$，存在 $r > 0$ 使 $B_d(x, r) \subseteq U \subseteq E$，故 $x \in \operatorname{int}(E)$；反之若 $x \in \operatorname{int}(E)$，存在 $r > 0$ 使开球 $B_d(x, r) \subseteq E$，因开球本身是开集，故 $B_d(x, r) \in \mathcal{G}$，于是 $x \in B_d(x, r) \subseteq W$。因此 $\operatorname{int}(E) = W$，恰为包含于 $E$ 的最大开集。 $\blacksquare$

---

### 4.3 相对拓扑刻画定理

> [!abstract] 定理 3.2.7（相对开集与相对闭集的交集刻画）
> 设 $(X, d)$ 为度量空间，$Y \subseteq X$，子集 $V \subseteq Y$。
> 1. $V$ 在子空间 $(Y, d)$ 中是**相对开集** $\iff$ 存在 $X$ 中的开集 $G$，使得 $V = Y \cap G$。
> 2. $F \subseteq Y$ 在子空间 $(Y, d)$ 中是**相对闭集** $\iff$ 存在 $X$ 中的闭集 $K$，使得 $F = Y \cap K$。

> [!example]- 正式证明（点击展开自测）
> **（1）($\Leftarrow$)** 若 $V = Y \cap G$ 且 $G$ 在 $X$ 中开，任取 $y \in V \subseteq G$，存在 $r > 0$ 使 $B_X(y, r) \subseteq G$，两边与 $Y$ 取交即得 $B_Y(y, r) = B_X(y, r) \cap Y \subseteq Y \cap G = V$，故 $V$ 在 $Y$ 中相对开。
> **($\Rightarrow$)** 若 $V$ 在 $Y$ 中相对开，则对每个 $y \in V$ 存在 $r_y > 0$ 使 $B_Y(y, r_y) = B_X(y, r_y) \cap Y \subseteq V$。构造 $X$ 中的开集（开球的任意并！）：
>
> $$
> G := \bigcup_{y \in V} B_X(y, r_y).
> $$
>
> 由定理 3.2.5，$G$ 是 $X$ 中的开集。验证 $Y \cap G = V$：
> * 任取 $y \in V$，因 $y \in B_X(y, r_y) \subseteq G$ 且 $y \in Y$，得 $V \subseteq Y \cap G$；
> * 任取 $z \in Y \cap G$，则存在某个 $y \in V$ 使 $z \in B_X(y, r_y) \cap Y = B_Y(y, r_y) \subseteq V$，得 $Y \cap G \subseteq V$。
> 故 $V = Y \cap G$。
>
> **（2）** $F$ 在 $Y$ 中相对闭 $\iff Y \setminus F$ 在 $Y$ 中相对开 $\iff \exists X$ 中开集 $G$ 使 $Y \setminus F = Y \cap G \iff F = Y \setminus (Y \cap G) = Y \cap (X \setminus G)$。令闭集 $K := X \setminus G$ 即证毕！ $\blacksquare$

---

## 5. 现实应用与计算建模：从优化可行域内点法到有向距离场（SDF）

开集、闭集、内部与边界绝不是象牙塔里的装饰品，它们直接主宰着现代优化算法与图形学的底层设计：

1. **跨书桥梁一——为什么线性规划与凸优化要求可行域是闭集？**：假设你在开区间 $(0, 1)$ 上求解 $\min x$，下确界是 $0$，可 $0 \notin (0, 1)$，最优解掉进了边界裂缝里！由定理 3.2.6，**只有闭可行域（由 $\le$ 和 $=$ 不等式而非严格 $<$ 定义的集合）才保证收敛迭代序列的极限依然合法可行**（详见 [[co-ch05-s01-affine-convex-sets-and-cones|《连续优化》第 5.1 节]]）。
2. **跨书桥梁二——Slater 严格内点条件与内点法引擎**：在 [[co-ch08-s02-slater-condition-and-strong-duality|《连续优化》第 8.2 节：Slater 条件与强对偶]] 中，强对偶成立的核心前提正是可行域拥有至少一个**相对内点**；而在 [[co-ch12-s02-log-barrier-and-central-path|第 12.2 节：对数障碍函数与内点法]] 中，算法用障碍函数 $-\sum \ln(-g_i(x))$ 在边界 $\partial \mathcal{F}$ 筑起无限高的势能墙，迫使迭代点永远游走在**内部 $\operatorname{int}(\mathcal{F})$** 中，沿着中心路径平滑贴近边界上的最优解！
3. **跨书桥梁三——连续性的终极拓扑形态**：在 [[ma-ch04-s02-continuity-and-discontinuities|第 4.2 节]] 中，你会见到拓扑学最优雅的定理之一：度量空间之间的映射 $f : X \to Y$ 连续，**当且仅当每一个开集的原像 $f^{-1}(V)$ 都是开集**！
4. **计算机图形学与机器人避障（Signed Distance Fields, SDF）**：3D 渲染与无人机路径规划中，障碍物集合 $E \subset \mathbb{R}^3$ 用有向距离函数 $\phi(x)$ 编码：$\phi(x) < 0$ 精确刻画障碍物**内部 $\operatorname{int}(E)$**，$\phi(x) = 0$ 刻画碰撞**边界 $\partial E$**，$\phi(x) > 0$ 刻画安全**外部 $\operatorname{int}(E^c)$**，且 $\phi(x)$ 恰好告诉机器人“我周围最大的安全开球半径是多少”！

### Python 实战：对比四种度量下的开球几何 + 2D 混合集合内部/边界/闭包/聚点自动判别

下面这段代码同时演练三件核心实验：（1）对比欧氏 $d_2$、曼哈顿 $d_1$、切比雪夫 $d_\infty$ 与**法国铁路度量 $d_{\text{rail}}$** 下的开球形态；（2）对由“挖空原点的开圆盘 + 闭尾巴线段 + 孤立点”拼成的混合 2D 集合 $E$，用收缩开球数值探针精准区分内点、边界点、闭包点、聚点与孤立点；（3）数值展示开集无限交失去开性的临界塌缩！

```python
import numpy as np
import matplotlib.pyplot as plt

# 1. 四种度量下的开球形态对比：d_1, d_2, d_inf 与法国铁路度量（SNCF）
def d_rail(p, q):
    """法国铁路度量：巴黎位于原点 (0, 0)，异射线点必须经原点中转。"""
    norm_p = np.hypot(p[..., 0], p[..., 1])
    norm_q = np.hypot(q[..., 0], q[..., 1])
    cross = np.abs(p[..., 0] * q[..., 1] - p[..., 1] * q[..., 0])
    dot = p[..., 0] * q[..., 0] + p[..., 1] * q[..., 1]
    same_ray = (cross < 1e-12) & (dot >= 0)
    euclid = np.hypot(p[..., 0] - q[..., 0], p[..., 1] - q[..., 1])
    return np.where(same_ray, euclid, norm_p + norm_q)

center = np.array([1.2, 0.0])
r = 1.6
test_pts = [
    ("同射线点 (2.5, 0.0)", np.array([2.5, 0.0])),
    ("近原点异射线点 (0.0, 0.3)", np.array([0.0, 0.3])),
    ("近中心异射线点 (1.2, 0.2)", np.array([1.2, 0.2])),
]
print(f"法国铁路度量（巴黎在原点，球心 x0 = (1.2, 0), 半径 r = {r}）：")
for label, pt in test_pts:
    d2 = np.linalg.norm(pt - center, 2)
    dr = float(d_rail(pt, center))
    print(f"  {label:22s} | d_2 = {d2:.3f} ({'在内' if d2 < r else '在外'}) | d_rail = {dr:.3f} ({'在内' if dr < r else '在外'})")

# 2. 2D 混合集合 E 的内部 / 闭包 / 边界 / 聚点 / 孤立点数值探针判别
# E = {0 < x^2 + y^2 < 1} U {(x, 0) : 1 <= x <= 2} U {(2.5, 0)}
def in_E(x, y):
    r2 = x * x + y * y
    in_punctured_disk = (r2 > 0.0) & (r2 < 1.0)
    in_segment = (np.abs(y) < 1e-12) & (x >= 1.0) & (x <= 2.0)
    in_isolated = (np.abs(x - 2.5) < 1e-12) & (np.abs(y) < 1e-12)
    return in_punctured_disk | in_segment | in_isolated

def classify_point_numeric(px, py, radii=(1e-1, 1e-2, 1e-3, 1e-4)):
    """沿收缩开球 B(p, r) 密集采样，依据拓扑定义判别内点/聚点/闭包/边界/孤立点。"""
    angles = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    fracs = np.linspace(0.05, 0.99, 25)
    cos_a, sin_a = np.cos(angles), np.sin(angles)
    member = bool(in_E(px, py))

    all_hit_E_punctured = True
    all_hit_Ec = True
    exists_ball_subset_E = False
    for rad in radii:
        rr = (rad * fracs)[:, None]
        xs = px + rr * cos_a[None, :]
        ys = py + rr * sin_a[None, :]
        xs_line = px + np.concatenate([-rad * fracs, rad * fracs])
        ys_line = np.full_like(xs_line, py)
        all_x = np.concatenate([xs.ravel(), xs_line])
        all_y = np.concatenate([ys.ravel(), ys_line])
        mask = in_E(all_x, all_y)
        if not np.any(mask):
            all_hit_E_punctured = False
        if not np.any(~mask):
            all_hit_Ec = False
        if member and (not np.any(~mask)):
            exists_ball_subset_E = True

    is_interior = exists_ball_subset_E
    is_limit = all_hit_E_punctured
    is_closure = member or is_limit
    is_boundary = is_closure and ((not member) or all_hit_Ec)
    is_isolated = member and (not is_limit)
    return {
        "in_E": member, "int": is_interior, "cl": is_closure,
        "bd": is_boundary, "limit": is_limit, "isolated": is_isolated,
    }

probe_points = [
    ("内点 (0.3, 0.4)", 0.3, 0.4),
    ("挖空原点 (0.0, 0.0)", 0.0, 0.0),
    ("圆周边界 (0.0, 1.0)", 0.0, 1.0),
    ("连接点 (1.0, 0.0)", 1.0, 0.0),
    ("线段中点 (1.5, 0.0)", 1.5, 0.0),
    ("孤立点 (2.5, 0.0)", 2.5, 0.0),
    ("外点 (1.8, 1.2)", 1.8, 1.2),
]

print("\n2D 混合集合 E = {0 < x^2+y^2 < 1} U ([1,2]x{0}) U {(2.5,0)} 拓扑点分类：")
print(f"{'测试点':18s} | {'∈E':3s} | {'int':4s} | {'cl':4s} | {'bd':4s} | {'聚点':4s} | {'孤立':4s}")
print("-" * 66)
for name, px, py in probe_points:
    res = classify_point_numeric(px, py)
    print(
        f"{name:18s} | {str(res['in_E'])[0]:^3s} | {str(res['int'])[0]:^4s} | "
        f"{str(res['cl'])[0]:^4s} | {str(res['bd'])[0]:^4s} | "
        f"{str(res['limit'])[0]:^4s} | {str(res['isolated'])[0]:^4s}"
    )

# 3. 开集无限交反例演示：V_n = (-1/n, 1 + 1/n)
print("\n开集无限交反例：V_n = (-1/n, 1 + 1/n)")
for N in [10, 100, 10000]:
    print(f"前 N = {N:5d} 个有限交 = ({-1/N:+.5f}, {1+1/N:.5f}) -> 端点 0 的最大内切球半径 = {1/N:.5f} > 0 (仍为开集)")
print("无穷交 ∩_{n=1}^∞ V_n = [0, 1] -> 端点 0 的最大内切球半径 = 0 (变为闭集，失去开性!)")

# 可视化：左图四种度量开球，右图 2D 混合集合拓扑解剖
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
ax = axes[0]
th = np.linspace(0, 2 * np.pi, 400)
ax.plot(1.2 + r * np.cos(th), r * np.sin(th), lw=2, label=r"$B_{d_2}(x_0, 1.6)$")
ax.plot([1.2 - r, 1.2, 1.2 + r, 1.2, 1.2 - r], [0, r, 0, -r, 0], "--", lw=1.8, label=r"$B_{d_1}(x_0, 1.6)$")
ax.plot([1.2 - r, 1.2 + r, 1.2 + r, 1.2 - r, 1.2 - r], [-r, -r, r, r, -r], ":", lw=1.8, label=r"$B_{d_\infty}(x_0, 1.6)$")
r_origin = r - np.linalg.norm(center)
ax.fill(r_origin * np.cos(th), r_origin * np.sin(th), color="crimson", alpha=0.25, label=r"$B_{d_{\mathrm{rail}}}(x_0, 1.6)$")
ax.plot(r_origin * np.cos(th), r_origin * np.sin(th), color="crimson", ls="--", lw=1.5)
ax.plot([0.0, 1.2 + r], [0.0, 0.0], color="crimson", lw=3.0)
ax.scatter([1.2], [0.0], color="black", zorder=5, s=35)
ax.set_aspect("equal")
ax.set_title("Open Balls Under 4 Metrics (x0=(1.2,0), r=1.6)")
ax.legend(fontsize=8, loc="upper left")
ax.grid(alpha=0.25)

ax2 = axes[1]
ax2.fill(np.cos(th), np.sin(th), color="steelblue", alpha=0.28, label="int(E): punctured open disk")
ax2.plot(np.cos(th), np.sin(th), color="darkorange", ls="--", lw=1.8, label="bd(E): circle + origin + segment + isolated")
ax2.plot([1.0, 2.0], [0.0, 0.0], color="darkorange", lw=3.0)
ax2.scatter([0.0], [0.0], facecolor="white", edgecolor="crimson", s=65, lw=2, zorder=6, label="puncture (0,0) in E' \\ E")
ax2.scatter([2.5], [0.0], color="crimson", s=55, zorder=6, label="isolated point (2.5, 0)")
ax2.set_aspect("equal")
ax2.set_xlim(-1.3, 2.8)
ax2.set_ylim(-1.3, 1.3)
ax2.set_title("Interior, Boundary, Closure & Isolated Point of E")
ax2.legend(fontsize=7.5, loc="upper right")
ax2.grid(alpha=0.25)

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
法国铁路度量（巴黎在原点，球心 x0 = (1.2, 0), 半径 r = 1.6）：
  同射线点 (2.5, 0.0)        | d_2 = 1.300 (在内) | d_rail = 1.300 (在内)
  近原点异射线点 (0.0, 0.3)     | d_2 = 1.237 (在内) | d_rail = 1.500 (在内)
  近中心异射线点 (1.2, 0.2)     | d_2 = 0.200 (在内) | d_rail = 2.417 (在外)

2D 混合集合 E = {0 < x^2+y^2 < 1} U ([1,2]x{0}) U {(2.5,0)} 拓扑点分类：
测试点                | ∈E  | int  | cl   | bd   | 聚点   | 孤立  
------------------------------------------------------------------
内点 (0.3, 0.4)      |  T  |  T   |  T   |  F   |  T   |  F  
挖空原点 (0.0, 0.0)    |  F  |  F   |  T   |  T   |  T   |  F  
圆周边界 (0.0, 1.0)    |  F  |  F   |  T   |  T   |  T   |  F  
连接点 (1.0, 0.0)     |  T  |  F   |  T   |  T   |  T   |  F  
线段中点 (1.5, 0.0)    |  T  |  F   |  T   |  T   |  T   |  F  
孤立点 (2.5, 0.0)     |  T  |  F   |  T   |  T   |  F   |  T  
外点 (1.8, 1.2)      |  F  |  F   |  F   |  F   |  F   |  F  

开集无限交反例：V_n = (-1/n, 1 + 1/n)
前 N =    10 个有限交 = (-0.10000, 1.10000) -> 端点 0 的最大内切球半径 = 0.10000 > 0 (仍为开集)
前 N =   100 个有限交 = (-0.01000, 1.01000) -> 端点 0 的最大内切球半径 = 0.01000 > 0 (仍为开集)
前 N = 10000 个有限交 = (-0.00010, 1.00010) -> 端点 0 的最大内切球半径 = 0.00010 > 0 (仍为开集)
无穷交 ∩_{n=1}^∞ V_n = [0, 1] -> 端点 0 的最大内切球半径 = 0 (变为闭集，失去开性!)
```

> [!note] 拓扑判别的精彩细节
> 1. **法国铁路度量的震撼几何**：点 `(1.2, 0.2)` 离球心 `(1.2, 0.0)` 欧氏距离近在咫尺（`0.200`），但因为不在同一条射线上，火车必须先跑 `1.2` 回巴黎再跑 `1.217` 出来，总距离高达 `2.417 > 1.6`，被踢出开球之外！反倒是欧氏距离远得多的 `(0.0, 0.3)` 因为离巴黎极近（`1.2 + 0.3 = 1.5 < 1.6`），轻松落进了开球！
> 2. **一表看透 2D 混合集合 $E$ 的全部拓扑身份**：
>    * 挖空原点 `(0, 0)` 不属于 $E$，却同时是**聚点、闭包点与边界点**；
>    * 一维线段上的 `(1.5, 0)` 虽属于 $E$ 且是聚点，但在二维平面里任意小圆盘都会探到线段上下方的空地，所以它**绝不是内点**，整条线段全属于边界 $\partial E$；
>    * 孤立点 `(2.5, 0)` 属于 $E$ 也是边界点，却**不是聚点**！

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 求出下列实直线 $\mathbb{R}$ 子集的内部 $\operatorname{int}(E)$、导集 $E'$、闭包 $\overline{E}$ 与边界 $\partial E$：
   * (a) $E_1 = \{1/n : n \in \mathbb{N}\}$；
   * (b) $E_2 = (0, 1) \cup \{2\}$；
   * (c) $E_3 = \mathbb{Q} \cap [0, 1]$；
   * (d) $E_4 = \mathbb{Z}$。
2. 给出 $\mathbb{R}$ 中两个子集 $A, B$ 的具体例子，分别使下列严格包含成立：
   * (a) $\overline{A \cap B} \subsetneq \overline{A} \cap \overline{B}$；
   * (b) $\operatorname{int}(A) \cup \operatorname{int}(B) \subsetneq \operatorname{int}(A \cup B)$。

### B. 严格证明
3. **（闭包与内部的补集对偶）** 在任意度量空间 $(X, d)$ 中，证明对一切子集 $E \subseteq X$ 均有：

$$
\bigl(\operatorname{int}(E)\bigr)^c = \overline{E^c}, \qquad \bigl(\overline{E}\bigr)^c = \operatorname{int}(E^c).
$$

   > [!tip]- 思路提示
   > 直接对“存在 $r > 0$ 使 $B(x, r) \subseteq E$”取逻辑否定：恰好得到“对任意 $r > 0$ 均有 $B(x, r) \cap E^c \neq \emptyset$”，这正是 $x \in \overline{E^c}$ 的定义！

4. **（导集 $E'$ 永远是闭集！）** 在任意度量空间 $(X, d)$ 中，证明对**任意**子集 $E \subseteq X$，其聚点集 $E'$ 必然是闭集（即 $(E')' \subseteq E'$）。

   > [!tip]- 思路提示
   > 任取 $x \in (E')'$ 与 $r > 0$。先找 $y \in (B(x, r) \setminus \{x\}) \cap E'$；再取小半径 $\delta = \min(d(x, y), \, r - d(x, y)) > 0$，保证 $B(y, \delta) \subseteq B(x, r) \setminus \{x\}$；最后利用 $y \in E'$ 在 $B(y, \delta)$ 中抓出一个 $z \in E$，自然有 $z \in (B(x, r) \setminus \{x\}) \cap E$！

5. **（等价范数诱导完全相同的拓扑！）** 设 $\|\cdot\|_a$ 与 $\|\cdot\|_b$ 是向量空间 $V$ 上两个等价的范数（$c \|x\|_a \le \|x\|_b \le C \|x\|_a$）。证明子集 $U \subseteq V$ 在 $(V, \|\cdot\|_a)$ 中是开集 $\iff U$ 在 $(V, \|\cdot\|_b)$ 中是开集。

   > [!tip]- 思路提示
   > 只要证明任意一个范数的开球内部总能塞进另一个范数的更小开球：$B_a(x, r / C) \subseteq B_b(x, r)$ 且 $B_b(x, c r) \subseteq B_a(x, r)$！

6. **（挑战题：$\mathbb{R}$ 中开集的结构定理）** 证明：实直线 $\mathbb{R}$ 中的每一个非空开集 $U$，都可以唯一地表示为**至多可数个两两不相交的开区间之并**！（提示：对每个 $x \in U$，考虑包含 $x$ 的最大开区间 $(a_x, b_x) \subseteq U$，再在每个不相交开区间里挑一个有理数来数个数！）

### C. 计算建模实验
7. **（点到集合的距离函数 $d(x, E)$ 与闭包判别）** 定义点 $x$ 到非空集合 $E$ 的距离 $d(x, E) := \inf_{y \in E} d(x, y)$。
   * (a) 理论证明：$x \in \overline{E} \iff d(x, E) = 0$，且函数 $x \mapsto d(x, E)$ 满足 $1$-Lipschitz 性质 $|d(x, E) - d(z, E)| \le d(x, z)$；
   * (b) 用 Python 在二维网格 $[-2, 3] \times [-2, 2]$ 上计算并绘制本节混合集合 $E$ 的距离场热力图 $d_2(x, E)$ 与等高线图，观察零等高线 $\{x : d_2(x, E) = 0\}$ 如何精准勾勒出 $\overline{E}$（自动把挖空原点 $(0, 0)$ 和单位圆周全部补齐！）。

---

## 下节预告

在实数轴上，开区间 $(0, 1)$ 看似有界，却容不下 $\min_{x \in (0,1)} x$；无穷区间 $[0, \infty)$ 看似闭合，却容不下 $\max_{x \ge 0} x$。究竟是一种什么样的超级拓扑性质，能把“闭”和“有界”拧成一股无坚不摧的绳索，保证任意连续函数必达最值、任意矩阵必有最大奇异值？

请进入整个分析学最核心、最璀璨的拓扑概念：[[ma-ch03-s03-compactness-and-heine-borel|第 3.3 节：紧致性与 Heine-Borel 定理]]！
