---
title: "2.1 多面体、半空间与凸包"
book: continuous-optimization
part: "Part I"
chapter: "02"
section: "01"
type: section
mastery: todo
aliases:
  - "Polyhedra and Halfspaces"
  - "Convex Hull"
  - "Polytopes"
  - "Carathéodory Theorem"
  - "多面体、半空间与凸包"
prerequisites:
  - "[[co-ch01-s02-standard-form-and-modeling-grammar]]"
  - "[[la-ch01-s02-vectors-dot-products-and-geometry]]"
  - "[[la-ch03-s02-independence-span-and-basis]]"
  - "[[ma-ch03-s02-open-closed-and-limit-points]]"
bridges:
  - "[[co-ch02-s02-extreme-points-vertices-and-bfs]]"
  - "[[co-ch02-s04-fundamental-theorem-and-minkowski-weyl]]"
  - "[[co-ch05-s01-affine-convex-sets-and-cones]]"
  - "[[ma-ch14-s01-convex-sets-and-separating-hyperplane]]"
  - "[[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap]]"
tags:
  - math/continuous-optimization
  - math/polyhedral-geometry
  - math/convexity
  - math/linear-programming
updated: 2026-12-12
---

# 第 2 章 第 1 节：多面体、半空间与凸包（Polyhedra, Halfspaces, and Convex Hulls）

> [!quote] Günter M. Ziegler，《Lectures on Polytopes》
> “每一个凸多胞体都同时拥有两副面孔：从外部看，它是有限个闭半空间一层层切削出来的几何体；从内部看，它是有限个顶点张拉出来的凸包。整个多面体几何的魅力，就在于这两副面孔之间永不停歇的对话。”

---

## 1. 历史与现实引子：在求解器诞生前半个世纪的纯几何伏笔

在 [[co-ch01-s04-industrial-and-ml-lp-models|第 1 章]] 里，我们已经把炼油调和、多期排产、债券匹配和电网调度统统写成了形如 $Ax \le b$ 或 $Ax = b, \; x \ge 0$ 的线性规划，并把它们丢给了 HiGHS 求解器。然而你有没有想过：**这个约束集合在 $n$ 维空间里究竟长什么样？为什么线性规划绝不会像非线性优化那样把人困死在局部极小值的泥潭里？**

答案并不始于 1947 年的空军排程，而要追溯到半个世纪前三位纯数学与力学先驱看似毫无交集的工作：

1. **赫尔曼·闵可夫斯基（Hermann Minkowski，1896）**：这位日后启迪爱因斯坦建立四维时空的几何巨匠，在研究数论中的格点分布时写下名著《数的几何（*Geometrie der Zahlen*）》。为了给高维空间中的凸体建立严格理论，他首次系统剖析了**有限个线性不等式交集**（多面体）的边界与支撑结构，并证明了有界多面体可以由它的极点凸组合完整复原。
2. **久拉·法卡斯（Gyula Farkas，1894–1902）**：匈牙利数学家与物理学家法卡斯原本在研究经典分析力学中的**单边约束虚功原理**（例如绳索只能拉不能推、桌面只能向上托举不能向下吸附）。为了回答“一组线性不等式何时有解”，他提出了一套线性不等式相容性理论，铸就了日后线性对偶的基石——[[co-ch04-s03-farkas-lemma-and-zero-sum-games|Farkas 引理]]。
3. **康斯坦丁·卡拉西奥多里（Constantin Carathéodory，1907、1911）**：希腊裔德国数学家卡拉西奥多里在研究解析函数泰勒系数（三角矩问题）时，意外碰到一个棘手的几何难题：假如平面上有一百万个点，某个点落在它们围成的**凸包**里面，它必须写成全部一百万个点的加权平均吗？他给出了一个震动凸分析的惊人结论——**在 $\mathbb{R}^n$ 中，无论生成点有几百万个甚至无穷多个，凸包里的任意一点都只需要至多 $n + 1$ 个点的凸组合就能精确表示！**

直到 20 世纪中叶线性规划横空出世，人们才恍然大悟：Minkowski、Farkas 与 Carathéodory 为数论、力学和复分析打造的几何工具，竟然天衣无缝地拼成了现代优化的底层舞台。

纵观本章乃至整本 [[co-moc|《连续优化》]]，描述一个多面体永远存在**两种互补视角**：

* **外部切割视角（H-Representation / 半空间交）**：拿一整块无限大的 $\mathbb{R}^n$ 空间，用 $m$ 把平直的“刀”（闭半空间 $a_i^T x \le b_i$）一刀一刀切下去，留下的实体就是多面体 $P = \{x : Ax \le b\}$。
* **内部生成视角（V-Representation / 顶点凸包）**：在空间里钉下有限个顶点 $v_1, \dots, v_p$，像给木桩绷上一张弹性保鲜膜一样把它们紧紧包裹起来，内部全部加权平均点构成凸包 $\operatorname{conv}(V)$。

本节我们将正式建立这两套语言，严格证明**多面体恒为闭凸集**与 **Carathéodory 定理**，并用 Python 亲手完成从 5 顶点凸组合压缩到 3 顶点三角形的构造性降维！

---

## 2. 背景补给站：点积、线性相关与闭集速查

> [!info]- 背景补给（线代与数分速查）：读懂本节证明所需的 4 个核心工具
> 1. **内积与法向量几何**（详参 [[la-ch01-s02-vectors-dot-products-and-geometry|《线性代数》第 1.2 节]]）：对非零向量 $a \in \mathbb{R}^n$ 与两点 $x, x_0 \in \mathbb{R}^n$，$a^T (x - x_0) = 0$ 表示位移向量 $x - x_0$ 与 $a$ **正交（垂直）**；而 $a^T (x - x_0) < 0$ 表示 $x - x_0$ 与 $a$ 的夹角为钝角（落在背离 $a$ 指向的那一侧）。
> 2. **鸽笼原理的线性代数版本**（详参 [[la-ch03-s02-independence-span-and-basis|《线性代数》第 3.2 节]]）：在 $d$ 维向量空间 $\mathbb{R}^d$ 中，**任何 $k > d$ 个向量必然线性相关**——也就是说，对任意 $u_1, \dots, u_k \in \mathbb{R}^d$（$k > d$），必存在不全为零的实数 $\mu_1, \dots, \mu_k$ 使得 $\sum_{i=1}^k \mu_i u_i = 0$。这是 Carathéodory 定理证明里唯一用到的线性代数引擎！
> 3. **闭集的序列判别与连续函数原像**（详参 [[ma-ch03-s02-open-closed-and-limit-points|《数学分析》第 3.2 节]]）：集合 $C \subseteq \mathbb{R}^n$ 是**闭集（Closed Set）**，当且仅当 $C$ 中任意收敛点列 $\{x^{(k)}\}$ 的极限 $x^*$ 仍落在 $C$ 内；等价地，任何连续函数 $f: \mathbb{R}^n \to \mathbb{R}$ 下闭区间 $(-\infty, b]$ 的原像 $\{x : f(x) \le b\}$ 必为闭集，且**任意多个闭集的交仍是闭集**。
> 4. **与数学分析的凸几何交汇**：本节讨论有限半空间交构成的多面体；在 [[ma-ch14-s01-convex-sets-and-separating-hyperplane|《数学分析》第 14.1 节]] 与本书 [[co-ch05-s01-affine-convex-sets-and-cones|第 5.1 节]] 中，我们将把凸集推广到包含光滑边界（如球体、椭球与半正定锥）的一般闭凸集，并建立超平面分离定理。

---

## 3. 直觉与核心定义：从一刀切开的半空间到张拉成型的凸包

### 3.1 超平面与闭半空间：高维空间里的“直刀”

在 2 维平面里，方程 $2x_1 + 3x_2 = 16$ 是一条直线，把平面一分为二；在 3 维空间里，$a_1 x_1 + a_2 x_2 + a_3 x_3 = b$ 是一张无限延展的平直切面。在任意 $n$ 维欧氏空间 $\mathbb{R}^n$ 中，这种把空间一分为二的平直边界称为**超平面**。

> [!abstract] 定义 2.1.1（超平面与闭半空间 / Hyperplane and Closed Halfspace）
> 给定非零法向量 $a \in \mathbb{R}^n \setminus \{0\}$ 与标量 $b \in \mathbb{R}$：
> 1. **超平面（Hyperplane）** 定义为集合：
>
> $$
> H = \bigl\{x \in \mathbb{R}^n : a^T x = b\bigr\}.
> $$
>
> 2. **闭半空间（Closed Halfspace）** 定义为由该超平面切出的一侧（含边界）：
>
> $$
> H^- = \bigl\{x \in \mathbb{R}^n : a^T x \le b\bigr\}, \qquad H^+ = \bigl\{x \in \mathbb{R}^n : a^T x \ge b\bigr\}.
> $$

**几何直觉三连问**：
* **法向量 $a$ 指向哪里？** 在超平面 $H$ 上任取一点 $x_0$（满足 $a^T x_0 = b$），则 $a^T x \le b \iff a^T (x - x_0) \le 0$。因此，$a$ 始终是**垂直于超平面 $H$、指向 $H^-$ 外部（即 $H^+$ 内部）的外法向量**。
* **常数 $b$ 控制什么？** 保持 $a$ 不变、增大 $b$，相当于把超平面沿法向量 $a$ 的正方向平行推移；原点到超平面 $H$ 的欧氏距离恰好等于 $\frac{|b|}{\|a\|_2}$。
* **为什么必须是“闭”半空间？** 如果把 $a^T x \le b$ 换成严格不等式 $a^T x < b$（开半空间），在优化问题 $\min \{x : x > 0\}$ 中就会出现下确界 $0$ 永远取不到的灾难。因此，线性规划的约束天生使用闭半空间。

---

### 3.2 多面体与多胞体：有限个闭半空间的交

> [!abstract] 定义 2.1.2（多面体与多胞体 / Polyhedron and Polytope）
> 1. **多面体（Polyhedron）** 是 $\mathbb{R}^n$ 中**有限个闭半空间的交集**，即存在矩阵 $A \in \mathbb{R}^{m \times n}$ 与向量 $b \in \mathbb{R}^m$，使得：
>
> $$
> P = \bigl\{x \in \mathbb{R}^n : Ax \le b\bigr\} = \bigcap_{i=1}^m \bigl\{x \in \mathbb{R}^n : a_i^T x \le b_i\bigr\},
> $$
>
> 其中 $a_i^T$ 表示矩阵 $A$ 的第 $i$ 行。
> 2. 若多面体 $P$ 还是**有界的（Bounded）**——即存在半径 $R > 0$ 使 $P \subseteq \{x \in \mathbb{R}^n : \|x\|_2 \le R\}$——则称 $P$ 为**多胞体（Polytope）**。

> [!note] 为什么等式约束、$\ge$ 约束与标准型统统都是 $Ax \le b$ 的特例？
> 任何混合线性约束系统：
>
> $$
> P = \bigl\{x \in \mathbb{R}^n : A_1 x \le b_1, \; A_2 x \ge b_2, \; A_3 x = b_3\bigr\}
> $$
>
> 都只需把 $A_2 x \ge b_2$ 改写成 $(-A_2) x \le -b_2$，并把等式 $A_3 x = b_3$ 拆成两条反方向不等式 $A_3 x \le b_3$ 与 $(-A_3) x \le -b_3$，即可等价合并为一个纯粹的 $Ax \le b$ 系统！
> 特别地，[[co-ch01-s02-standard-form-and-modeling-grammar|第 1.2 节]] 中的**标准型可行域** $P_{\text{std}} = \{x \in \mathbb{R}^n : Ax = b, \; x \ge 0\}$，等价于由 $2m + n$ 个闭半空间 $Ax \le b$、$-Ax \le -b$、$-I x \le 0$ 相交而成的多面体。

**重要辨析——多面体（Polyhedron）vs 多胞体（Polytope）**：
* 2 维正方形 $[0, 1]^2$、3 维正四面体与立方体都是**有界**的，它们既是多面体，也是**多胞体**。
* 非负象限 $\mathbb{R}^n_{\ge 0} = \{x : -I x \le 0\}$、一条无界射线、整个 $\mathbb{R}^n$（空约束集）或饮食问题中的最小成本可行域 $\{x \ge 0 : Ax \ge b\}$ 都向无穷远处延伸，它们是**无界多面体**，但**不是**多胞体。
* **反例**：单位欧氏圆盘 $B = \{x \in \mathbb{R}^2 : x_1^2 + x_2^2 \le 1\}$ 是紧凸集，但它**不是多面体**——因为圆周上处处弯曲，需要**无穷多条**切线半空间相交才能精确围出圆盘，有限条直线切出来的永远是多边形！

---

### 3.3 四种组合与四种包：从线性、仿射到凸与锥

现在切换视角——不再从外部拿刀切，而是从内部拿点来“混合生成”。给出一组点 $v_1, \dots, v_k \in \mathbb{R}^n$ 和一组系数 $\lambda_1, \dots, \lambda_k \in \mathbb{R}$，根据我们对系数 $\lambda_i$ 施加的不同约束，几何上会生长出四大家族。对照记忆下面这张总表，能帮你打通整本线性代数与凸优化的脉络：

| 组合类型 | 表达式 $\sum_{i=1}^k \lambda_i v_i$ 的系数约束 | 几何含义（对两点 $v_1, v_2$） | 对应的“包（Hull）” |
| :--- | :--- | :--- | :--- |
| **线性组合（Linear）** | $\lambda_i \in \mathbb{R}$ 无任何限制 | 过原点与 $v_1, v_2$ 的二维平面（子空间） | 线性张成 $\operatorname{span}(S)$ |
| **仿射组合（Affine）** | $\sum_{i=1}^k \lambda_i = 1$（可正可负） | 穿过 $v_1, v_2$ 的**无限长直线** | 仿射包 $\operatorname{aff}(S)$ |
| **凸组合（Convex）** | $\sum_{i=1}^k \lambda_i = 1$ 且 $\lambda_i \ge 0$ | 连接 $v_1, v_2$ 的**闭线段** | 凸包 $\operatorname{conv}(S)$ |
| **锥组合（Conic）** | $\lambda_i \ge 0$（对和无限制） | 从原点出发夹在 $v_1, v_2$ 间的**扇形凸锥** | 锥包 $\operatorname{cone}(S)$ |

> [!abstract] 定义 2.1.3（凸集、凸组合、凸包与仿射包）
> 1. **凸集（Convex Set）**：集合 $C \subseteq \mathbb{R}^n$ 称为凸集，如果对任意两点 $x, y \in C$ 与任意 $\lambda \in [0, 1]$，连接两点的整条线段均落在 $C$ 内：
>
> $$
> \lambda x + (1 - \lambda) y \in C.
> $$
>
> 2. **凸包（Convex Hull）**：对任意非空集合 $S \subseteq \mathbb{R}^n$，定义 $S$ 的凸包 $\operatorname{conv}(S)$ 为包含 $S$ 的**所有凸集的交集**（即包含 $S$ 的最小凸集）。
> 3. **仿射集与仿射包（Affine Set and Affine Hull）**：若集合 $M \subseteq \mathbb{R}^n$ 对任意两点 $x, y \in M$ 与任意 $\theta \in \mathbb{R}$ 均满足 $\theta x + (1 - \theta) y \in M$（即过任意两点的整条直线都在 $M$ 内），则称 $M$ 为仿射集（实质上是线性子空间的平移 $x_0 + V$）。包含 $S$ 的最小仿射集称为 $S$ 的**仿射包** $\operatorname{aff}(S)$，它等于 $S$ 中所有有限点的仿射组合全体：
>
> $$
> \operatorname{aff}(S) = \left\{\sum_{i=1}^k \theta_i v_i \;\middle|\; k \ge 1, \; v_i \in S, \; \theta_i \in \mathbb{R}, \; \sum_{i=1}^k \theta_i = 1\right\}.
> $$

*(注：仿射包将在 [[co-ch02-s03-degeneracy-and-polyhedral-dimension|第 2.3 节]] 用来严格定义多面体的有效维数 $\dim(P)$；而锥包 $\operatorname{cone}(S)$ 将在 [[co-ch02-s04-fundamental-theorem-and-minkowski-weyl|第 2.4 节]] 中与凸包合体，诞生伟大的 Minkowski-Weyl 表示定理！)*

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 多面体的拓扑与凸性基石

> [!abstract] 定理 2.1.1（多面体恒为闭凸集）
> 任意多面体 $P = \{x \in \mathbb{R}^n : Ax \le b\}$（$A \in \mathbb{R}^{m \times n}, \; b \in \mathbb{R}^m$）必同时是 $\mathbb{R}^n$ 中的**闭集**与**凸集**。

> [!example]- 正式证明（点击展开自测——兼顾“半空间交”与“直接验证”两路思路）
> **一、证明 $P$ 是凸集**：
> 任取 $x, y \in P$ 与 $\lambda \in [0, 1]$。由定义，有 $Ax \le b$ 且 $Ay \le b$。
> 因为 $\lambda \ge 0$ 且 $1 - \lambda \ge 0$，将两不等式分别乘以非负标量后逐分量相加，利用矩阵乘法线性性得：
>
> $$
> A\bigl(\lambda x + (1 - \lambda) y\bigr) = \lambda (Ax) + (1 - \lambda) (Ay) \le \lambda b + (1 - \lambda) b = b.
> $$
>
> 故 $\lambda x + (1 - \lambda) y \in P$，即 $P$ 为凸集。
>
> **二、证明 $P$ 是闭集**：
> 对每一行 $i \in \{1, \dots, m\}$，线性泛函 $f_i(x) = a_i^T x$ 满足 $|f_i(x) - f_i(y)| = |a_i^T(x - y)| \le \|a_i\|_2 \|x - y\|_2$（Cauchy-Schwarz 不等式），故 $f_i: \mathbb{R}^n \to \mathbb{R}$ 处处连续。
> 设 $\{x^{(k)}\}_{k=1}^\infty \subseteq P$ 是收敛于 $x^* \in \mathbb{R}^n$ 的任意点列。对每个 $k \ge 1$ 与每个 $i = 1, \dots, m$，均有 $a_i^T x^{(k)} \le b_i$。两端令 $k \to \infty$，由连续性与极限保序性立刻得：
>
> $$
> a_i^T x^* = \lim_{k \to \infty} a_i^T x^{(k)} \le b_i, \qquad \forall i = 1, \dots, m.
> $$
>
> 从而 $Ax^* \le b$，即 $x^* \in P$。因此 $P$ 包含其所有极限点，是 $\mathbb{R}^n$ 中的闭集。
> *(等价拓扑视角：每个闭半空间 $H_i^- = f_i^{-1}((-\infty, b_i])$ 都是连续函数下闭集的原像，故为闭集；多面体 $P = \bigcap_{i=1}^m H_i^-$ 作为有限个闭凸集的交集，自然仍是闭凸集。)* $\blacksquare$

*(顺手收获一条推论：任何**多胞体**（有界多面体）在 $\mathbb{R}^n$ 中既闭又有界，由 [[ma-ch03-s03-compactness-and-heine-borel|Heine-Borel 定理]] 必为**紧集（Compact Set）**，因此任何连续函数在非空多胞体上必然取到全局最大值与最小值！)*

---

### 4.2 凸包的内外等价刻画

定义 2.1.3 用“包含 $S$ 的所有凸集的交”这一外部抽象语言定义了 $\operatorname{conv}(S)$，但实际计算时我们想直接拿 $S$ 里的点做加权平均。下面这条定理把两者画上等号：

> [!abstract] 定理 2.1.2（凸包的有限凸组合刻画）
> 对任意非空集合 $S \subseteq \mathbb{R}^n$，其凸包 $\operatorname{conv}(S)$ 严格等于 $S$ 中所有**有限个点**的凸组合全体：
>
> $$
> \operatorname{conv}(S) = \mathcal{K}(S) := \left\{\sum_{i=1}^k \lambda_i v_i \;\middle|\; k \ge 1, \; v_i \in S, \; \lambda_i \ge 0, \; \sum_{i=1}^k \lambda_i = 1\right\}.
> $$

> [!example]- 正式证明（点击展开自测）
> 我们双向证明 $\operatorname{conv}(S) \subseteq \mathcal{K}(S)$ 与 $\mathcal{K}(S) \subseteq \operatorname{conv}(S)$：
>
> 1. **证明 $\operatorname{conv}(S) \subseteq \mathcal{K}(S)$**：
>    显然对任意 $v \in S$，取 $k=1, \lambda_1 = 1$ 即知 $v \in \mathcal{K}(S)$，故 $S \subseteq \mathcal{K}(S)$。
>    再证 $\mathcal{K}(S)$ 本身是凸集：任取 $x = \sum_{i=1}^k \lambda_i v_i \in \mathcal{K}(S)$，$y = \sum_{j=1}^l \mu_j w_j \in \mathcal{K}(S)$，以及 $\theta \in [0, 1]$。于是：
>
> $$
> \theta x + (1 - \theta) y = \sum_{i=1}^k (\theta \lambda_i) v_i + \sum_{j=1}^l \bigl((1 - \theta) \mu_j\bigr) w_j.
> $$
>
>    所有系数 $\theta \lambda_i \ge 0$、$(1 - \theta)\mu_j \ge 0$，且系数总和为 $\theta \sum \lambda_i + (1 - \theta) \sum \mu_j = \theta + (1 - \theta) = 1$，故 $\theta x + (1 - \theta) y \in \mathcal{K}(S)$！
>    既然 $\mathcal{K}(S)$ 是一个包含 $S$ 的凸集，而 $\operatorname{conv}(S)$ 是所有包含 $S$ 的凸集的交集，必有 $\operatorname{conv}(S) \subseteq \mathcal{K}(S)$。
>
> 2. **证明 $\mathcal{K}(S) \subseteq \operatorname{conv}(S)$**：
>    只需对参与组合的点数 $k \ge 1$ 施用数学归纳法，证明任意凸集 $C \supseteq S$ 都包含 $S$ 中任意 $k$ 个点的凸组合。
>    * **基例 $k = 1$**：$1 \cdot v_1 = v_1 \in S \subseteq C$，显然成立。
>    * **归纳步**：假设对 $k - 1$ 个点成立。考虑 $x = \sum_{i=1}^k \lambda_i v_i$（$\lambda_i \ge 0, \; \sum_{i=1}^k \lambda_i = 1$）。若 $\lambda_k = 1$，则其余权重全为 $0$，$x = v_k \in C$；若 $\lambda_k < 1$，则 $1 - \lambda_k > 0$，改写为：
>
> $$
> x = (1 - \lambda_k) \underbrace{\left(\sum_{i=1}^{k-1} \frac{\lambda_i}{1 - \lambda_k} v_i\right)}_{:= \, y} + \lambda_k v_k.
> $$
>
>    括号内 $y$ 的 $k - 1$ 个系数均非负且之和为 $\frac{\sum_{i=1}^{k-1} \lambda_i}{1 - \lambda_k} = 1$，由归纳假设有 $y \in C$。又 $v_k \in S \subseteq C$ 且 $\lambda_k \in [0, 1]$，由 $C$ 的凸性知 $x = (1 - \lambda_k) y + \lambda_k v_k \in C$。
>    取 $C = \operatorname{conv}(S)$，即得 $\mathcal{K}(S) \subseteq \operatorname{conv}(S)$。
>
> 综上，$\operatorname{conv}(S) = \mathcal{K}(S)$。 $\blacksquare$

---

### 4.3 本节高潮：Carathéodory 定理（凸组合的维数瘦身奇迹）

定理 2.1.2 告诉我们，凸包里的点总能写成**有限个**生成点的凸组合——但这“有限个”可能是 $100$ 个，也可能是 $10^9$ 个！Carathéodory 定理瞬间把数量上限锁死在了空间维数 $n + 1$：

> [!abstract] 定理 2.1.3（Carathéodory 定理 / Carathéodory's Theorem）
> 设 $S \subseteq \mathbb{R}^n$ 为任意非空集合。若 $x \in \operatorname{conv}(S)$，则存在至多 **$n + 1$** 个点 $v_1, \dots, v_k \in S$（其中 $1 \le k \le n + 1$）及非负标量 $\lambda_1, \dots, \lambda_k \ge 0$ 满足 $\sum_{i=1}^k \lambda_i = 1$，使得：
>
> $$
> x = \sum_{i=1}^k \lambda_i v_i.
> $$

> [!tip] 草稿思维（Scratchwork：当点数 $k > n + 1$ 时，怎样精准“踢掉”一个多余的点？）
> 设 $x = \sum_{i=1}^k \lambda_i v_i$（所有 $\lambda_i > 0, \; \sum_{i=1}^k \lambda_i = 1$），如果 $k \le n + 1$ 我们已经赢了。现在假设 **$k > n + 1$**（比如 2 维平面里用了 5 个点来凑一个点），目标是在保持加权结果 $x$ 不变的前提下，把至少一个点的权重削减成 $0$！
>
> **第一步：去哪里找一个“不改变质心位置，也不改变总权重”的调仓方向 $\mu = (\mu_1, \dots, \mu_k)$？**
> 我们希望调整权重 $\lambda_i' = \lambda_i - \alpha \mu_i$，要使新组合依然满足 $\sum \lambda_i' v_i = x$ 且 $\sum \lambda_i' = 1$，就必须要求偏移量 $\mu$ 同时满足：
>
> $$
> \sum_{i=1}^k \mu_i v_i = 0 \qquad \text{且} \qquad \sum_{i=1}^k \mu_i = 0.
> $$
>
> 把这两个方程竖着叠在一起，看每个列向量 $\tilde{v}_i = \begin{pmatrix} v_i \\ 1 \end{pmatrix} \in \mathbb{R}^{n+1}$！
> 上面的方程组瞬间变成：
>
> $$
> \sum_{i=1}^k \mu_i \begin{pmatrix} v_i \\ 1 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \end{pmatrix} \in \mathbb{R}^{n+1}.
> $$
>
> **灵光一闪！** 我们手里有 $k$ 个生活在 $n + 1$ 维空间 $\mathbb{R}^{n+1}$ 里的向量 $\tilde{v}_1, \dots, \tilde{v}_k$。既然 $k > n + 1$，由 [[la-ch03-s02-independence-span-and-basis|线性相关性基本定理]]，它们**必然线性相关**！所以一定存在**不全为零**的解 $\mu = (\mu_1, \dots, \mu_k) \ne 0$！
> *(等价看法：从 $v_1$ 出发作 $k - 1$ 个差向量 $v_2 - v_1, \dots, v_k - v_1 \in \mathbb{R}^n$。因为 $k - 1 > n$，必有不全为零的 $\mu_2, \dots, \mu_k$ 使 $\sum_{i=2}^k \mu_i (v_i - v_1) = 0$，再令 $\mu_1 = -\sum_{i=2}^k \mu_i$ 即得同一组 $\mu$！)*
>
> **第二步：步长 $\alpha$ 迈多大，才能刚好踢掉一个点又不让任何权重变负？**
> 因为 $\mu \ne 0$ 且 $\sum_{i=1}^k \mu_i = 0$，所以 $\mu$ 里**必定既有正分量，也有负分量**！（全正或全负之和不可能等于 $0$。）
> 当我们把 $\alpha$ 从 $0$ 开始慢慢增大，沿 $\lambda_i(\alpha) = \lambda_i - \alpha \mu_i$ 移动：
> * 对 $\mu_i \le 0$ 的分量，$\lambda_i(\alpha)$ 不减反增，永远保持正数；
> * 对 $\mu_i > 0$ 的分量，$\lambda_i(\alpha)$ 不断缩小，会在 $\alpha = \lambda_i / \mu_i$ 处撞上零墙！
>
> 谁最先撞墙？当然是比值最小的那个！立刻取**最小比值步长**：
>
> $$
> \alpha^* = \min\left\{\frac{\lambda_i}{\mu_i} : 1 \le i \le k, \; \mu_i > 0\right\} > 0.
> $$
>
> 在 $\alpha^*$ 处，所有新权重依然非负，至少一个分量精确归零被踢出局，点数从 $k$ 严格降到 $\le k - 1$！反复操作直到 $k \le n + 1$ 即可！
>
> **剧透**：这个 $\min\{\lambda_i / \mu_i : \mu_i > 0\}$ 并不是孤立的巧合——到了 [[co-ch03-s01-simplex-geometry-and-reduced-costs|第 3.1 节]]，你会认出它正是**单纯形法换基的最小比值检验（Minimum Ratio Test）**！

> [!example]- 正式证明（线性相关降维严格证明，点击展开自测）
> 由定理 2.1.2，既然 $x \in \operatorname{conv}(S)$，必存在某个正整数 $k \ge 1$、点集 $v_1, \dots, v_k \in S$ 与权重 $\lambda_1, \dots, \lambda_k \ge 0$ 满足 $\sum_{i=1}^k \lambda_i = 1$ 且 $x = \sum_{i=1}^k \lambda_i v_i$。
>
> 在所有能够表示 $x$ 的有限凸组合中，选取**使用点数 $k$ 最小**的一组表示 $x = \sum_{i=1}^k \lambda_i v_i$。显然在这组最小表示中，所有权重都严格为正：$\lambda_i > 0$（$\forall i = 1, \dots, k$），否则可直接删去零权重项使 $k$ 更小。
>
> 我们用反证法证明 $k \le n + 1$。假设 $k > n + 1$，则构造 $k$ 个增广向量：
>
> $$
> \tilde{v}_i = \begin{pmatrix} v_i \\ 1 \end{pmatrix} \in \mathbb{R}^{n+1}, \qquad i = 1, \dots, k.
> $$
>
> 因为在 $\mathbb{R}^{n+1}$ 中共有 $k > n + 1$ 个向量，它们必然线性相关，故存在不全为零的实数 $\mu_1, \dots, \mu_k \in \mathbb{R}$ 使得 $\sum_{i=1}^k \mu_i \tilde{v}_i = 0$，拆开写即：
>
> $$
> \sum_{i=1}^k \mu_i v_i = 0 \qquad \text{且} \qquad \sum_{i=1}^k \mu_i = 0.
> $$
>
> 由于 $\mu_1, \dots, \mu_k$ 不全为零而其和为零，故下标集合 $I^+ := \{i \in \{1, \dots, k\} : \mu_i > 0\}$ 必然**非空**。定义正步长：
>
> $$
> \alpha^* := \min_{i \in I^+} \frac{\lambda_i}{\mu_i} > 0,
> $$
>
> 并记达到该最小值的某一下标为 $j^* \in I^+$（即 $\lambda_{j^*} / \mu_{j^*} = \alpha^*$）。现构造新权重：
>
> $$
> \lambda_i' := \lambda_i - \alpha^* \mu_i, \qquad i = 1, \dots, k.
> $$
>
> 逐条核验以下四项性质：
> 1. **非负性**：若 $i \notin I^+$（即 $\mu_i \le 0$），则 $\lambda_i' = \lambda_i - \alpha^* \mu_i \ge \lambda_i > 0$；若 $i \in I^+$（即 $\mu_i > 0$），由 $\alpha^*$ 的最小性有 $\alpha^* \le \lambda_i / \mu_i$，从而 $\lambda_i' = \lambda_i - \alpha^* \mu_i \ge 0$。
> 2. **归一化**：$\sum_{i=1}^k \lambda_i' = \sum_{i=1}^k \lambda_i - \alpha^* \sum_{i=1}^k \mu_i = 1 - \alpha^* \cdot 0 = 1$。
> 3. **保持 $x$ 不变**：$\sum_{i=1}^k \lambda_i' v_i = \sum_{i=1}^k \lambda_i v_i - \alpha^* \sum_{i=1}^k \mu_i v_i = x - \alpha^* \cdot 0 = x$。
> 4. **严格降维**：对下标 $j^*$，有 $\lambda_{j^*}' = \lambda_{j^*} - \frac{\lambda_{j^*}}{\mu_{j^*}} \mu_{j^*} = 0$。
>
> 删去权重为零的项 $v_{j^*}$ 后，我们得到了用至多 $k - 1$ 个 $S$ 中元素对 $x$ 的凸组合表示，这与 $k$ 的最小性矛盾！因此必有 $k \le n + 1$。 $\blacksquare$

> [!warning] 上界 $n + 1$ 还能再压小吗？不能！
> 考虑 $\mathbb{R}^n$ 中的标准 $n$-单纯形顶点集 $S = \{0, e_1, e_2, \dots, e_n\}$（共 $n + 1$ 个仿射无关的点）。其重心 $x = \frac{1}{n+1}(0 + e_1 + \dots + e_n) = \left(\frac{1}{n+1}, \dots, \frac{1}{n+1}\right)$ 严格落在 $n$-单纯形内部，**绝不可能**由其中任意 $n$ 个顶点凸组合出来（因为任意 $n$ 个顶点张成的凸包都落在单纯形的某一个边界超平面上，而重心不落在任何边界上）。
> * 在 1 维直线上：$n + 1 = 2$（区间内任意点只需左右 2 个端点）；
> * 在 2 维平面上：$n + 1 = 3$（任意多边形或圆盘内任意点只需某个三角形的 3 个顶点）；
> * 在 3 维空间里：$n + 1 = 4$（只需某个四面体的 4 个顶点）。

---

## 5. 现实应用与 Python 计算实战

多面体的双重视角与 Carathéodory 定理绝不只是黑板上的美学游戏，它们直接支撑了多个工业与科学核心场景：

* **色彩科学（CIE 1931 色域与 RGB 三原色）**：人眼可见光在色度平面上是一个 **2 维凸区域**。根据 Carathéodory 定理，该 2 维区域里任何一种由无穷多单色光混合而成的颜色，只要落在 3 个原色点围成的三角形内部，就一定只需 **红、绿、蓝 $2 + 1 = 3$ 种原色** 的非负加权混合即可精确复现——这正是手机与显示器采用 RGB 三色像素的几何底层原理！
* **金融组合稀疏化与风险对冲**：假如市场上有 $5000$ 只股票，但基金经理只关心 $n = 10$ 个核心风险因子（预期收益、行业敞口、久期、通胀敏感度等）。Carathéodory 定理保证：任何由 $5000$ 只股票凑出来的 $10$ 维因子配置点，都存在一个**最多只持有 $11$ 只股票**的稀疏组合，达到分毫不差的同等因子暴露！
* **机器人避障与图形学碰撞检测**：在自动驾驶与机械臂运动规划中，把障碍物近似成顶点的凸包（V-表示）并转为半空间交（H-表示），即可直接通过线性规划或 [[ma-ch14-s01-convex-sets-and-separating-hyperplane|超平面分离]] 在微秒级判断两物体是否碰撞。

### Python 实战：H-表示 vs V-表示对照 + 亲手实现 Carathéodory 降维算法

下面我们构造一个干净的 2D 凸五边形 $P$，同时写出它的 **5 条半空间不等式（H-表示）** 与 **5 个顶点（V-表示）**：

$$
P = \left\{(x_1, x_2) \in \mathbb{R}^2 \;\middle|\; \begin{aligned}
x_2 &\ge 0, & 2x_1 - x_2 &\le 8, & 2x_1 + 3x_2 &\le 16, \\
-x_1 + 2x_2 &\le 6, & x_1 &\ge 0
\end{aligned}\right\},
$$

其 5 个顶点依次为 $v_0=(0,0), \; v_1=(4,0), \; v_2=(5,2), \; v_3=(2,4), \; v_4=(0,3)$。
我们的程序依次完成三项实测：
1. 调用 `scipy.spatial.ConvexHull` 从 V-表示自动反推出半空间方程，并与 `scipy.optimize.linprog` 在 4 个不同目标方向上比对 H-表示与 V-表示的最优值；
2. 构造 5 个顶点的等权重心 $x = \frac{1}{5}\sum_{i=0}^4 v_i = (2.2, 1.8)$，用**逐行忠实还原定理 2.1.3 证明**的 `caratheodory_reduce` 算法，把 5 点凸组合自动降维压缩为 3 点三角形凸组合；
3. 画出半空间多边形、5 个顶点与最终捕获目标点 $x$ 的 3 顶点 Carathéodory 三角形！

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
from scipy.linalg import null_space

# 1. 同一 2D 五边形的两种等价表示：H-表示 (Ax <= b) 与 V-表示 (顶点集合 V)
A = np.array([
    [ 0.0, -1.0],  # x2 >= 0
    [ 2.0, -1.0],  # 2x1 - x2 <= 8
    [ 2.0,  3.0],  # 2x1 + 3x2 <= 16
    [-1.0,  2.0],  # -x1 + 2x2 <= 6
    [-1.0,  0.0],  # x1 >= 0
])
b = np.array([0.0, 8.0, 16.0, 6.0, 0.0])

V = np.array([
    [0.0, 0.0],
    [4.0, 0.0],
    [5.0, 2.0],
    [2.0, 4.0],
    [0.0, 3.0],
])

# 2. 用 scipy.spatial.ConvexHull 从顶点反推出半空间方程，并与 H-表示比对
hull = ConvexHull(V)
print("=== ConvexHull 从 V-表示反推的归一化半空间 (n^T x <= d) ===")
for eq in hull.equations:
    n_vec, offset = eq[:2] + 0.0, -eq[2] + 0.0
    print(f"  {n_vec[0]:+.4f} x1 {n_vec[1]:+.4f} x2 <= {offset:+.4f}")

# 对比 4 组线性目标下 H-表示 (linprog) 与 V-表示 (min c^T v) 的最优值
print("\n=== H-表示 (linprog) vs V-表示 (顶点枚举) 最优值对照 ===")
test_dirs = [
    np.array([-1.0, -1.0]),
    np.array([-3.0, -1.0]),
    np.array([ 1.0, -2.0]),
    np.array([ 2.0,  1.0]),
]
for c in test_dirs:
    res = linprog(c, A_ub=A, b_ub=b, bounds=(None, None), method="highs")
    v_opt = float(np.min(V @ c))
    print(f"  c = {c.tolist()} -> H-rep = {res.fun:+.4f}, V-rep = {v_opt:+.4f}, 误差 = {abs(res.fun - v_opt):.2e}")

# 3. Caratheodory 定理构造性降维算法：把 5 点凸组合压缩为至多 3 点 (= 2+1)
def caratheodory_reduce(points, weights, tol=1e-12):
    pts = np.array(points, dtype=float)
    w = np.array(weights, dtype=float)
    idx = np.arange(len(w))
    d = pts.shape[1]

    keep = w > tol
    pts, w, idx = pts[keep], w[keep], idx[keep]
    step = 0
    print(f"\n=== Caratheodory 降维过程 (维数 n={d}, 目标点数 <= {d + 1}) ===")
    print(f"  初始 (k={len(w)}): 顶点下标 {idx.tolist()}, 权重 = {np.round(w, 4).tolist()}")

    while len(w) > d + 1:
        step += 1
        # 构造升维矩阵 M = [v_1 ... v_k; 1 ... 1] in R^{(d+1) x k}
        M = np.vstack([pts.T, np.ones((1, len(w)))])
        mu = null_space(M)[:, 0]
        if np.max(mu) <= tol:
            mu = -mu
        # 最小比值步长，确保新权重非负且至少一个归零
        pos = mu > tol
        alpha = np.min(w[pos] / mu[pos])
        w = w - alpha * mu
        keep = w > tol
        pts, w, idx = pts[keep], w[keep], idx[keep]
        print(f"  第 {step} 步 (k={len(w)}): 顶点下标 {idx.tolist()}, 权重 = {np.round(w, 4).tolist()}")

    return idx, pts, w

w_init = np.full(len(V), 1.0 / len(V))  # 5 个顶点的均匀凸组合
x_target = w_init @ V
sel_idx, sel_pts, sel_w = caratheodory_reduce(V, w_init)
x_recon = sel_w @ sel_pts
print(f"  原目标点 x = {np.round(x_target, 4).tolist()}, 3 点重构 = {np.round(x_recon, 6).tolist()}, 误差 = {np.linalg.norm(x_target - x_recon):.2e}")
print(f"  权重之和 = {np.sum(sel_w):.6f}, 全部非负 = {bool(np.all(sel_w >= 0))}")

# 4. 可视化：半空间交 (H-表示)、顶点凸包 (V-表示) 与 Caratheodory 三角形
fig, ax = plt.subplots(figsize=(6.5, 5.2))
poly_closed = np.vstack([V, V[0]])
ax.fill(V[:, 0], V[:, 1], alpha=0.20, color="steelblue", label="Polytope P (H-rep = V-rep)")
ax.plot(poly_closed[:, 0], poly_closed[:, 1], "o-", color="navy", lw=2)

# 绘制 Caratheodory 3 点三角形
tri_closed = np.vstack([sel_pts, sel_pts[0]])
ax.fill(sel_pts[:, 0], sel_pts[:, 1], alpha=0.35, color="orange",
        label=f"Caratheodory triangle (vertices {sel_idx.tolist()})")
ax.plot(tri_closed[:, 0], tri_closed[:, 1], "--", color="darkorange", lw=2)

for i, (vx, vy) in enumerate(V):
    ax.annotate(f"$v_{i}({vx:.0f},{vy:.0f})$", (vx, vy), xytext=(6, 5), textcoords="offset points", fontsize=9)
ax.scatter([x_target[0]], [x_target[1]], color="crimson", s=70, zorder=6,
           label=f"Target $x=({x_target[0]:.1f},{x_target[1]:.1f})$")

ax.set_xlim(-0.8, 6.2); ax.set_ylim(-0.6, 4.8)
ax.set_xlabel(r"$x_1$"); ax.set_ylabel(r"$x_2$")
ax.set_title("H-Representation vs V-Representation & Caratheodory Decomposition")
ax.legend(loc="upper right", fontsize=8.5); ax.grid(alpha=0.25)
plt.tight_layout(); plt.show()
```

**实测输出解读**：

```text
=== ConvexHull 从 V-表示反推的归一化半空间 (n^T x <= d) ===
  +0.5547 x1 +0.8321 x2 <= +4.4376
  +0.0000 x1 -1.0000 x2 <= +0.0000
  +0.8944 x1 -0.4472 x2 <= +3.5777
  -1.0000 x1 +0.0000 x2 <= +0.0000
  -0.4472 x1 +0.8944 x2 <= +2.6833

=== H-表示 (linprog) vs V-表示 (顶点枚举) 最优值对照 ===
  c = [-1.0, -1.0] -> H-rep = -7.0000, V-rep = -7.0000, 误差 = 0.00e+00
  c = [-3.0, -1.0] -> H-rep = -17.0000, V-rep = -17.0000, 误差 = 0.00e+00
  c = [1.0, -2.0] -> H-rep = -6.0000, V-rep = -6.0000, 误差 = 0.00e+00
  c = [2.0, 1.0] -> H-rep = +0.0000, V-rep = +0.0000, 误差 = 0.00e+00

=== Caratheodory 降维过程 (维数 n=2, 目标点数 <= 3) ===
  初始 (k=5): 顶点下标 [0, 1, 2, 3, 4], 权重 = [0.2, 0.2, 0.2, 0.2, 0.2]
  第 1 步 (k=4): 顶点下标 [0, 2, 3, 4], 权重 = [0.2604, 0.4339, 0.0152, 0.2904]
  第 2 步 (k=3): 顶点下标 [0, 2, 3], 权重 = [0.3875, 0.325, 0.2875]
  原目标点 x = [2.2, 1.8], 3 点重构 = [2.2, 1.8], 误差 = 0.00e+00
  权重之和 = 1.000000, 全部非负 = True
```

> [!important] 读懂这组漂亮数字里的两重验证
> 1. **单位法向量完全吻合**：第一条反推半空间 `+0.5547 x1 + 0.8321 x2 <= 4.4376` 两边同乘 $\sqrt{2^2 + 3^2} = \sqrt{13} \approx 3.6056$，分毫不差地还原出 $2x_1 + 3x_2 \le 16$！4 组目标向量下，基于半空间的 `linprog` 与基于顶点的枚举结果误差均为 `0.00e+00`。
> 2. **两步精确瘦身**：原重心 $x = (2.2, 1.8)$ 用了全部 5 个顶点。第 1 步沿零空间方向消元把 $v_1$ 踢出；第 2 步再把 $v_4$ 踢出，最终精确停在 3 个顶点 $v_0=(0,0), \; v_2=(5,2), \; v_3=(2,4)$ 上！手算复核：$0.3875(0,0) + 0.325(5,2) + 0.2875(2,4) = (1.625 + 0.575, \; 0.65 + 1.15) = (2.2, 1.8)$，分毫不差！

---

## 6. 分层思考题（Exercises）

### A. 几何直觉与概念辨析
1. 为什么任意多个（甚至不可数无穷多个）凸集的交集一定是凸集，但两个凸集的**并集**通常不是凸集？请用 $\mathbb{R}^2$ 里最简单的反例说明；并进一步检验：两个凸集的**闵可夫斯基和（Minkowski Sum）** $C_1 + C_2 := \{x + y : x \in C_1, \; y \in C_2\}$ 是凸集吗？
   > [!tip]- 思路提示
   > 并集反例只需两个互不相交的单点 $\{0\} \cup \{1\}$。验证 $C_1 + C_2$ 的凸性时，把 $\lambda(x_1 + y_1) + (1 - \lambda)(x_2 + y_2)$ 重新配对写成 $[\lambda x_1 + (1-\lambda)x_2] + [\lambda y_1 + (1-\lambda)y_2]$ 即可！
2. 观察 $\mathbb{R}^2$ 中的开集 $S = \{(x_1, x_2) : x_1^2 + x_2^2 < 1\} \cup \{(1, 0)\}$ 与闭集 $T = \{(x_1, x_2) : x_1 x_2 \ge 1, \; x_1 > 0\} \cup \{(0, 0)\}$：
   * **(a)** 有限个点的凸包一定是闭集吗？（是，事实上是紧集！）
   * **(b)** 一般**闭集** $T$ 的凸包 $\operatorname{conv}(T)$ 一定是闭集吗？请用上面的双曲线加原点集合 $T$ 检验极限点 $(1, 0)$ 是否落在 $\operatorname{conv}(T)$ 里！
   > [!tip]- 思路提示
   > 在集合 $T$ 中，点 $p_k = (k, 1/k) \in T$ 与原点 $(0, 0) \in T$ 的凸组合 $\frac{1}{k} p_k + (1 - \frac{1}{k})(0, 0) = (1, 1/k^2) \in \operatorname{conv}(T)$ 收敛到 $(1, 0)$，但 $\operatorname{conv}(T)$ 里除原点外所有点都满足 $x_2 > 0$！这说明**无界闭集的凸包未必封闭**；然而只要集合 $S$ 是**紧集**，借助 Carathéodory 定理就能严格证明 $\operatorname{conv}(S)$ 必为紧集（见第 4 题）！

### B. 严格证明
3. **（锥版 Carathéodory 定理 / Conic Carathéodory Theorem）** 设 $S \subseteq \mathbb{R}^n$ 为非空集合，定义其锥包为 $\operatorname{cone}(S) = \{\sum_{i=1}^k \lambda_i v_i : k \ge 1, \; v_i \in S, \; \lambda_i \ge 0\}$。请仿照定理 2.1.3 的线性相关降维技巧，严格证明：若 $x \in \operatorname{cone}(S)$，则 $x$ 可表示为 $S$ 中**至多 $n$ 个**（注意不再是 $n + 1$ 个！）点的非负线性组合！
   > [!tip]- 思路提示
   > 锥组合不需要满足 $\sum \lambda_i = 1$，因此无需把 $v_i$ 增广到 $\mathbb{R}^{n+1}$！只要 $k > n$，向量 $v_1, \dots, v_k \in \mathbb{R}^n$ 本身就已线性相关，存在非零 $\mu$ 使 $\sum_{i=1}^k \mu_i v_i = 0$。若所有 $\mu_i \le 0$，把 $\mu$ 整体取反即可保证至少一个 $\mu_i > 0$，随后用完全相同的最小比值步长 $\alpha^* = \min\{\lambda_i / \mu_i : \mu_i > 0\}$ 消去至少一项！
4. **（紧集的凸包仍是紧集）** 结合 Carathéodory 定理与 [[ma-ch02-s03-subsequences-and-bolzano-weierstrass|Bolzano-Weierstrass 定理]]（或紧集的连续像仍是紧集），严格证明：若 $S \subseteq \mathbb{R}^n$ 是紧集（有界闭集），则 $\operatorname{conv}(S)$ 也是 $\mathbb{R}^n$ 中的紧集。
   > [!tip]- 思路提示
   > 定义标准 $n$-单纯形 $\Delta_n = \{\lambda \in \mathbb{R}^{n+1} : \lambda \ge 0, \; \sum_{i=1}^{n+1} \lambda_i = 1\}$，以及连续映射 $\Phi: \Delta_n \times S^{n+1} \to \mathbb{R}^n$，满足 $\Phi(\lambda, v_1, \dots, v_{n+1}) = \sum_{i=1}^{n+1} \lambda_i v_i$。由 Carathéodory 定理，恰好有 $\operatorname{conv}(S) = \Phi(\Delta_n \times S^{n+1})$！而紧集的有限笛卡尔积仍是紧集，连续映射把紧集映为紧集——一行秒杀！
5. **（线性变换保凸与保多面体初探）** 证明若 $C \subseteq \mathbb{R}^n$ 是凸集，且 $T(x) = M x + d$ 是仿射映射（$M \in \mathbb{R}^{p \times n}, d \in \mathbb{R}^p$），则像集 $T(C) = \{Mx + d : x \in C\}$ 与原像 $T^{-1}(D) = \{x \in \mathbb{R}^n : Mx + d \in D\}$（对凸集 $D \subseteq \mathbb{R}^p$）均为凸集；并且对任何 $S \subseteq \mathbb{R}^n$，有 $T(\operatorname{conv}(S)) = \operatorname{conv}(T(S))$。

### C. Python 建模实验
6. 修改本节 Python 代码，把实验升维到 **3D 空间**（$n = 3$）：在单位球面上随机均匀采样 $50$ 个点作为 $S$，取这 $50$ 个点的随机正权重凸组合得到内部点 $x_0$，调用上面的 `caratheodory_reduce(points, weights)` 把 $50$ 点凸组合一路压缩，观察并验证：
   * **(a)** 经过多少步迭代后点数降至 $\le 4$（$n + 1 = 4$）？
   * **(b)** 重构误差 $\|\sum_{i=1}^4 \lambda_i v_i - x_0\|_2$ 是否保持在机器精度 $10^{-15}$ 级别？
   * **(c)** 比较不同顺序排列 $S$ 时得到的 4 顶点四面体是否唯一？（答案：一般不唯一！Carathéodory 表示保证**存在性**，不保证唯一性。）

---

## 下节预告

现在我们已经认识了线性规划的舞台——多面体 $P = \{x : Ax \le b\}$，也体验了 H-表示（半空间交）与 V-表示（顶点凸包）的奇妙呼应。但一个最核心的问题悬而未决：**电脑眼里只有冰冷的矩阵 $A$ 和向量 $b$，它根本“看不见”多面体的几何尖角！怎样把几何直觉里的“尖角（极点 / 顶点）”精确翻译成计算机能算出来的线性代数方程？**

下一节 [[co-ch02-s02-extreme-points-vertices-and-bfs|第 2.2 节：极点、顶点与基本可行解]] 将为你架起整本线性规划最辉煌的一座桥梁——严格证明“**顶点 $\iff$ 极点 $\iff$ 基本可行解（BFS）**”三位一体等价定理！
