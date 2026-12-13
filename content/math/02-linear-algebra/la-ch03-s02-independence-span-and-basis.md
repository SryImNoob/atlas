---
title: "3.2 线性无关、张成、基与维数"
book: linear-algebra
part: "Part I"
chapter: "03"
section: "02"
type: section
mastery: todo
aliases:
  - "Linear Independence"
  - "Span"
  - "Basis"
  - "Dimension"
  - "Steinitz Exchange Lemma"
  - "Grassmann Dimension Formula"
  - "Numerical Rank"
  - "线性无关"
  - "张成"
  - "基"
  - "维数"
  - "Steinitz 替换引理"
  - "维数公式"
prerequisites:
  - "[[la-ch02-s01-gaussian-elimination-and-rref]]"
  - "[[la-ch03-s01-abstract-vector-spaces-and-subspaces]]"
bridges:
  - "[[la-ch09-s01-svd-and-eckart-young]]"
  - "[[do-ch09-s01-matroid-axioms-and-examples]]"
  - "[[la-ch04-s01-linear-maps-kernel-and-image]]"
  - "[[la-ch12-s02-condition-number-and-backward-stability]]"
tags:
  - math/linear-algebra
  - math/basis
  - math/dimension
  - math/steinitz-lemma
  - math/numerical-rank
updated: 2026-12-12
---

# 第 3 章 第 2 节：线性无关、张成、基与维数——Steinitz 替换引理与数值秩陷阱（Linear Independence, Span, Basis & Dimension）

> [!quote] Sheldon Axler（*Linear Algebra Done Right*）
> “基是向量空间的最小骨架——它不能多一根多余的肋骨（线性无关），也不能少一根承重的主梁（张成全空间）。而整个线性代数维数理论之所以屹立不倒，全靠一条朴素到令人惊叹的铁律：任何线性无关组的长度，永远不会超过任何张成集的长度。”

---

## 1. 历史与现实引子：怎么证明 $\mathbb{R}^3$ 不可能被 2 个向量张成？

每个学过中学几何的人都脱口而出：“平面是 2 维的，我们生活的空间是 3 维的，三次多项式有 4 个自由度。”

**等等——停下来像数学家一样追问一句：你怎么严格证明，世界上不存在某种狡猾的选取方式，能挑出 2 个向量就张成整个 $\mathbb{R}^3$，或者在 $\mathbb{R}^3$ 里硬塞进 4 个互不冗余的线性无关向量？** 更进一步，在 [[la-ch03-s01-abstract-vector-spaces-and-subspaces|第 3.1 节]] 的抽象向量空间（多项式、微分方程解空间、函数空间）里，如果两位数学家各自挑了一组“完美坐标系（基）”，凭什么保证他们俩挑出来的基向量个数**一定完全相等**？

在 19 世纪，Hermann Grassmann（1844）虽然已经直觉地写下了“维数不变性”和“子空间维数公式”，但真正把“任意域上抽象向量空间维数唯一性”打磨成滴水不漏、且彻底脱离行列式与坐标计算的纯代数基石的，是德国代数学家 **恩斯特·施泰尼茨（Ernst Steinitz, 1871–1928）**！他在 1910 年发表的划时代论文《域的代数理论》（*Algebraische Theorie der Körper*）中，提炼出了今天无处不在的**施泰尼茨替换引理（Steinitz Exchange Lemma）**。

更令人拍案叫绝的跨学科奇迹发生在 25 年后：1935 年，美国数学家 **Hassler Whitney** 敏锐地发现，Steinitz 替换引理里的“独立集合可逐个交换扩充”性质，不仅对向量空间的线性无关组成立，而且对图论里“不含圈的边集（森林）”也完全成立！他顺势创立了**拟阵理论（Matroid Theory）**（直通 [[do-ch09-s01-matroid-axioms-and-examples|《离散优化》第 9.1 节：拟阵公理与例子]]）——这正是 Kruskal 最小生成树等贪心算法能达到全局最优的终极密码！

而到了现代科学计算时代，这一节还有第二条必须亲手拆解的现实暗线：**“线性无关”在纯数学里是非黑即白的（要么无关、要么相关），但在 64 位浮点计算机里却是连续渐变的！** 教材里经常教人“算行列式 $\det(A) \ne 0$ 判线性无关”，这在工程计算里是一个臭名昭著的**灾难性陷阱**——本节第 5 部分的 Python 实验将亲手演示如何用 **SVD 奇异值阈值**取代行列式，并揪出单项式基 $\{1, x, \dots, x^{n-1}\}$ 在 Hilbert 矩阵里崩溃的惊人真相！

---

## 2. 背景补给站：齐次方程解与有限维直觉

> [!info]- 背景补给（前置概念速查）：阅读本节前确认这 3 条工具
> 1. **线性组合与齐次方程**：给定域 $\mathbb{F}$ 上向量空间 $V$ 中的有限个向量 $v_1, \dots, v_k$，形如 $c_1 v_1 + c_2 v_2 + \dots + c_k v_k$（$c_i \in \mathbb{F}$）的向量称为它们的**线性组合（Linear Combination）**。当 $V = \mathbb{R}^m$ 且 $A = [v_1, \dots, v_k] \in \mathbb{R}^{m \times k}$ 时，等式 $c_1 v_1 + \dots + c_k v_k = \mathbf{0}$ 精确等价于齐次线性方程组 $Ac = \mathbf{0}$（衔接 [[la-ch02-s01-gaussian-elimination-and-rref|第 2.1 节]]：仅有零解 $\iff$ 无自由变量 $\iff$ 每列皆主元列！）。
> 2. **数学归纳法（Mathematical Induction）**：Steinitz 替换引理的灵魂是对已换入向量的个数 $k = 0, 1, \dots, m$ 做有限步归纳，每一步只做一个干净的“插进 1 个新向量、踢出 1 个旧向量”的局部手术。
> 3. **SVD 奇异值预告（衔接 [[la-ch09-s01-svd-and-eckart-young|第 9.1 节]]）**：对任意矩阵 $A \in \mathbb{R}^{m \times n}$，奇异值 $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_{\min(m,n)} \ge 0$ 衡量了 $A$ 在各正交主轴方向上的缩放倍率。最小奇异值与最大奇异值之比 $\sigma_{\min} / \sigma_{\max}$ 精确刻画了列向量离“线性相关”有多近！

---

## 3. 直觉与核心定义：张成、线性无关与基的等价刻画

### 3.1 张成空间（Span）：用原材料能拼出的全部版图

> [!note] 定义 3.2.1（张成 / Span 与有限维空间）
> 设 $S$ 是向量空间 $V$ 的子集。由 $S$ 中有限个向量的所有线性组合构成的集合，称为 $S$ 的**张成空间（Span）**，记作 $\operatorname{span}(S)$：
>
> $$
> \operatorname{span}(S) := \left\{ \sum_{i=1}^k c_i v_i : k \ge 1, \; c_i \in \mathbb{F}, \; v_i \in S \right\}, \qquad \text{约定 } \operatorname{span}(\varnothing) := \{\mathbf{0}\}.
> $$
>
> * 若 $\operatorname{span}(S) = V$，则称 $S$ **张成（Spans / Generates）** $V$，称 $S$ 为 $V$ 的一个**张成集（Spanning Set）**；
> * 若存在**有限**子集 $S \subseteq V$ 使得 $\operatorname{span}(S) = V$，则称 $V$ 是**有限维（Finite-Dimensional）**向量空间；否则称为**无限维（Infinite-Dimensional）**向量空间（如全体多项式空间 $\mathcal{P}(\mathbb{R})$ 与连续函数空间 $C([a, b])$）。

容易用子空间判别法验证：$\operatorname{span}(S)$ 不仅是 $V$ 的子空间，而且是**包含 $S$ 的最小子空间**——任何包含 $S$ 的子空间 $W$ 都必然满足 $\operatorname{span}(S) \subseteq W$。

---

### 3.2 线性无关（Linear Independence）：零冗余的刚性结构

张成关心的是“**够不够用**”（能不能拼出全空间），而线性无关关心的是“**有没有废话**”（是不是每个向量都不可替代）！

> [!note] 定义 3.2.2（线性无关与线性相关 / Linear Independence & Dependence）
> 设 $v_1, v_2, \dots, v_k$ 是向量空间 $V$ 中的有限个向量。
> * 若方程
>
> $$
> c_1 v_1 + c_2 v_2 + \dots + c_k v_k = \mathbf{0} \qquad (c_1, \dots, c_k \in \mathbb{F})
> $$
>
>   **仅有平凡解** $c_1 = c_2 = \dots = c_k = 0$，则称向量组 $(v_1, \dots, v_k)$ **线性无关（Linearly Independent）**；
> * 反之，若存在**不全为零**的标量 $c_1, \dots, c_k \in \mathbb{F}$ 使得 $c_1 v_1 + \dots + c_k v_k = \mathbf{0}$，则称它们**线性相关（Linearly Dependent）**。
> * *(约定：空集 $\varnothing$ 线性无关；任意无穷集 $S$ 称为线性无关，如果它的每一个有限子集都线性无关。)*

**极其有用的直观等价表述——线性相关引理（Linear Dependence Lemma）**：
只要 $v_1 \ne \mathbf{0}$，有序向量组 $(v_1, \dots, v_k)$ 线性相关，**当且仅当**存在某个位置 $j \in \{2, \dots, k\}$，使得 $v_j$ 是排在它**前面**的向量 $v_1, \dots, v_{j-1}$ 的线性组合！而且**踢掉这个冗余的 $v_j$ 后，剩余向量的张成空间一丝不变**！（为什么？取非平凡关系 $\sum c_i v_i = \mathbf{0}$ 中最后一个非零系数 $c_j \ne 0$，立刻解出 $v_j = -\sum_{i=1}^{j-1} \frac{c_i}{c_j} v_i$！这条不起眼的小引理，正是下面 Steinitz 替换引理最锋利的手术刀！）

---

### 3.3 基（Basis）的四大等价刻画

把“够用（张成）”与“零冗余（线性无关）”合二为一，就诞生了线性代数最完美的坐标系——**基（Basis）**：

> [!note] 定义 3.2.3 与命题 3.2.4（基的定义与等价刻画 / Basis Characterizations）
> 设 $V$ 是有限维向量空间，$B = (v_1, \dots, v_n)$ 是 $V$ 中的有限有序向量组。以下四个条件**两两等价**，满足其一即称 $B$ 为 $V$ 的一组**基（Basis）**：
> 1. **（标准定义）** $B$ 线性无关，且 $\operatorname{span}(B) = V$；
> 2. **（唯一坐标表示）** 对任意 $v \in V$，存在**唯一**的一组标量 $(c_1, \dots, c_n) \in \mathbb{F}^n$ 使得 $v = c_1 v_1 + \dots + c_n v_n$；
> 3. **（极小张成集）** $B$ 张成 $V$，且删去 $B$ 中任意一个向量后不再张成 $V$；
> 4. **（极大线性无关组）** $B$ 线性无关，且往 $B$ 中再添入 $V$ 的任意一个向量后必定线性相关。

*(快速心算校验 (1) $\iff$ (2)：存在性 $\iff$ 张成 $V$；唯一性 $\iff$ 若 $\sum c_i v_i = \sum d_i v_i$ 则 $\sum (c_i - d_i) v_i = \mathbf{0} \implies c_i = d_i$ $\iff$ 线性无关！)*

**四大经典空间的常见基**：
* $\mathbb{R}^n$ 的标准基：$e_1, e_2, \dots, e_n$（单位矩阵 $I_n$ 的各列）；
* $\mathcal{P}_n(\mathbb{R})$ 的**单项式基**：$\{1, x, x^2, \dots, x^n\}$（共 $n + 1$ 个向量！）；以及数值插值更爱的**拉格朗日基（Lagrange Basis）** $\ell_j(x) = \prod_{k \ne j} \frac{x - x_k}{x_j - x_k}$（给定 $n+1$ 个互异节点 $x_0, \dots, x_n$，同样恰好 $n+1$ 个向量！）；
* $\mathbb{R}^{m \times n}$ 的矩阵单位基：$\{E_{ij}\}_{1 \le i \le m,\, 1 \le j \le n}$（第 $(i, j)$ 格为 $1$ 其余全 $0$，共 $mn$ 个向量）；
* 简谐振子 $y'' + \omega^2 y = 0$ 解空间的基：$\{\cos(\omega t), \; \sin(\omega t)\}$（共 $2$ 个向量！）。

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 整个维数理论的核动力引擎：Steinitz 替换引理

现在直面开篇的终极难题：**凭什么任何线性无关组的长度都绝不可能超过任何张成集的长度？** 下面就是 1910 年 Steinitz 写下的传世名篇——

> [!abstract] 定理 3.2.5（Steinitz 替换引理 / Steinitz Exchange Lemma）
> 设 $V$ 是域 $\mathbb{F}$ 上的向量空间。若 $L = \{u_1, u_2, \dots, u_m\}$ 是 $V$ 中的**线性无关组**，$S = \{w_1, w_2, \dots, w_n\}$ 是 $V$ 的**有限张成集**（即 $\operatorname{span}(S) = V$），则必有：
> 1. **$m \le n$**（线性无关组的长度 $\le$ 张成集的长度）；
> 2. 适当重新编号 $S$ 中的元素后，用 $u_1, \dots, u_m$ 替换掉 $S$ 的前 $m$ 个元素所得的混合集合
>
> $$
> \{u_1, u_2, \dots, u_m, \; w_{m+1}, \dots, w_n\}
> $$
>
>    依然张成整个 $V$！

> [!tip] 草稿思维（Scratchwork：一场“逐张换牌”的稳赢游戏！）
> 想象你手里握着 $n$ 张旧牌 $w_1, \dots, w_n$，它们合起来能张成整个 $V$。现在桌上有 $m$ 张极其精锐的线性无关新牌 $u_1, \dots, u_m$。我们的策略极其简单：**一张一张把新牌插进手牌，同时每插进一张新牌，就精准踢掉一张旧牌 $w_j$，始终保持手里的牌张成全空间 $V$！**
>
> * **第 1 步**：把 $u_1$ 插到手牌最前面，构成 $(u_1, w_1, \dots, w_n)$。因为原来的 $w_1, \dots, w_n$ 已经张成 $V$，所以 $u_1$ 肯定能被它们线性表出——整个新牌组必然**线性相关**！并且因为 $u_1$ 自己线性无关（$u_1 \ne \mathbf{0}$），套用线性相关引理，必定有某张**旧牌** $w_j$ 成了排在它前面那些牌的线性组合！把这张冗余的旧牌踢出去，手牌变成 $\{u_1, \text{其余 } n-1 \text{ 张旧牌}\}$，张成能力一分未减！
> * **第 $k$ 步（最精彩的一击！）**：假设我们已经成功换进了 $k-1$ 张新牌，手里是 $\{u_1, \dots, u_{k-1}, w_k, \dots, w_n\}$ 且仍张成 $V$。
>   * **悬念 1**：此时手里还有剩下的旧牌吗？（万一 $k - 1 = n$，旧牌已经全被换光了怎么办？）不可能！因为一旦旧牌换光，手里只剩 $\{u_1, \dots, u_n\}$ 就已经张成 $V$ 了，那还没出场的第 $n+1$ 张新牌 $u_{n+1}$ 必然能被 $u_1, \dots, u_n$ 线性表出——**直接撞碎 $L$ 线性无关的前提**！这就自动封死了 $m > n$ 的可能！
>   * **悬念 2**：把 $u_k$ 插进 $(u_1, \dots, u_{k-1}, u_k, w_k, \dots, w_n)$ 后，一定能踢掉一张**旧牌 $w_j$**，而不是误伤前面的新牌 $u_1, \dots, u_k$ 吗？**绝对不会误伤！** 因为排在前面的 $(u_1, \dots, u_k)$ 是线性无关组的一部分，它们自己内部根本没有任何冗余！所以在线性相关引理找出来的那个“能被前面表出的冗余元素”，**绝对只能落在后半段的旧牌 $w_k, \dots, w_n$ 当中**！
>
> 一路换完 $m$ 张新牌，每次消耗恰好 1 张旧牌，旧牌总数 $n$ 必然 $\ge m$，同时收工得到新张成集 $\{u_1, \dots, u_m, w_{m+1}, \dots, w_n\}$！

> [!example]- 正式证明（完整严格数学归纳法，点击展开自测）
> 我们对非负整数 $k \in \{0, 1, \dots, m\}$ 归纳证明以下强化命题 $P(k)$：
> > **$P(k)$**：$k \le n$，且在对 $w_1, \dots, w_n$ 适当重排后，集合 $B_k := \{u_1, \dots, u_k, w_{k+1}, \dots, w_n\}$ 满足 $\operatorname{span}(B_k) = V$。
>
> **基础情形（$k = 0$）**：显然 $0 \le n$，且 $B_0 = \{w_1, \dots, w_n\} = S$ 满足 $\operatorname{span}(B_0) = V$，故 $P(0)$ 成立。
>
> **归纳步骤**：设 $1 \le k \le m$，并假设 $P(k - 1)$ 成立：即 $k - 1 \le n$，且（重排后）
>
> $$
> \operatorname{span}\{u_1, \dots, u_{k-1}, \; w_k, \dots, w_n\} = V.
> $$
>
> **第一步：排除 $k - 1 = n$ 的情形（从而必有 $k \le n$）**。
> 反设 $k - 1 = n$，则此时 $B_{k-1} = \{u_1, \dots, u_n\}$ 已张成整个 $V$。因为 $k \le m$，故 $u_k \in L$ 存在，且 $u_k \in V = \operatorname{span}\{u_1, \dots, u_n\}$，即存在标量 $a_1, \dots, a_n \in \mathbb{F}$ 使得 $u_k = \sum_{i=1}^n a_i u_i$，整理为
>
> $$
> a_1 u_1 + \dots + a_n u_n + (-1) u_k = \mathbf{0},
> $$
>
> 其中 $u_k$ 的系数 $-1 \ne 0$，这与 $L = \{u_1, \dots, u_m\}$ 线性无关矛盾！因此必有 $k - 1 < n$，即 **$k \le n$**，说明剩余旧向量 $\{w_k, \dots, w_n\}$ 至少还有一个元素。
>
> **第二步：构造替换并保持张成**。
> 因 $u_k \in V = \operatorname{span}(B_{k-1})$，存在标量 $\alpha_1, \dots, \alpha_{k-1}, \beta_k, \dots, \beta_n \in \mathbb{F}$ 使得
>
> $$
> u_k = \sum_{i=1}^{k-1} \alpha_i u_i + \sum_{j=k}^n \beta_j w_j.
> $$
>
> 断言：**系数 $\beta_k, \dots, \beta_n$ 不可能全为零！** 否则将得到 $u_k = \sum_{i=1}^{k-1} \alpha_i u_i$，这再次与 $\{u_1, \dots, u_k\} \subseteq L$ 的线性无关性矛盾！
>
> 因此至少存在某个下标 $r \in \{k, \dots, n\}$ 使得 $\beta_r \ne 0$。不妨交换 $w_k$ 与 $w_r$ 的编号，使 $\beta_k \ne 0$。于是可以将 $w_k$ 显式解出为 $B_k := \{u_1, \dots, u_k, w_{k+1}, \dots, w_n\}$ 的线性组合：
>
> $$
> w_k = \frac{1}{\beta_k} u_k - \sum_{i=1}^{k-1} \frac{\alpha_i}{\beta_k} u_i - \sum_{j=k+1}^n \frac{\beta_j}{\beta_k} w_j \in \operatorname{span}(B_k).
> $$
>
> 现在检验 $B_{k-1}$ 中的每一个元素都落在 $\operatorname{span}(B_k)$ 中：
> * $u_1, \dots, u_{k-1}$ 与 $w_{k+1}, \dots, w_n$ 本身就在 $B_k$ 中；
> * 被踢出的 $w_k$ 刚刚已证落在 $\operatorname{span}(B_k)$ 中。
>
> 因 $\operatorname{span}(B_k)$ 是子空间且包含整个 $B_{k-1}$，故
>
> $$
> V = \operatorname{span}(B_{k-1}) \subseteq \operatorname{span}(B_k) \subseteq V \implies \operatorname{span}(B_k) = V.
> $$
>
> 至此 $P(k)$ 得证！由数学归纳法，$P(m)$ 成立：即 **$m \le n$**，且 $\{u_1, \dots, u_m, w_{m+1}, \dots, w_n\}$ 张成 $V$。 $\blacksquare$

---

### 4.2 维数唯一性、基扩充定理与拟阵交换桥梁

手握 Steinitz 替换引理，整个有限维线性代数的地基瞬间多米诺骨牌般全盘贯通！

> [!abstract] 推论 3.2.6（维数唯一性定理、基扩充/删减定理与半边判别法）
> 设 $V$ 是域 $\mathbb{F}$ 上的有限维向量空间：
> 1. **（维数唯一性 / Invariance of Dimension）** $V$ 的任意两组基 $B_1, B_2$ 所含向量个数**完全相等**。定义这一唯一不变量为 $V$ 的**维数（Dimension）**，记作 $\dim V$（约定 $\dim \{\mathbf{0}\} = 0$）；
> 2. **（基扩充与删减定理）** $V$ 中任意线性无关组 $L$ 都可扩充为 $V$ 的一组基；$V$ 的任意有限张成集 $S$ 都可删减为 $V$ 的一组基；
> 3. **（半边够用判别法）** 若已知 $\dim V = n$，则对任意**恰好含 $n$ 个向量**的向量组 $B = (v_1, \dots, v_n)$，以下三条等价：
>    * $B$ 线性无关 $\iff$ $B$ 张成 $V$ $\iff$ $B$ 是 $V$ 的一组基！
> 4. **（子空间维数单调性）** 若 $U$ 是 $V$ 的子空间，则 $U$ 也是有限维的，且 $\dim U \le \dim V$；等号成立 **当且仅当** $U = V$。

> [!example]- 正式证明（一步到位的 Steinitz 连锁推理，点击展开自测）
> **1. 维数唯一性**：设 $B_1$ 含 $m$ 个向量，$B_2$ 含 $n$ 个向量，两者均为 $V$ 的基。把 $B_1$ 看作线性无关组、$B_2$ 看作张成集，由 Steinitz 替换引理得 $m \le n$；反过来把 $B_2$ 看作线性无关组、$B_1$ 看作张成集，得 $n \le m$。故 $m = n$！
>
> **2. 基删减与基扩充**：
> * **删减**：设 $S = \{w_1, \dots, w_n\}$ 张成 $V$。从 $S$ 出发，只要当前集合仍线性相关，由线性相关引理必可删去一个冗余向量而不改变其张成空间。集合有限，至多删 $n$ 步必停在一个既张成 $V$ 又线性无关的子集，即为 $V$ 的基（这也顺手证明了**每个有限维空间都必存在基**！）。
> * **扩充**：设 $L = \{u_1, \dots, u_m\}$ 线性无关，$S = \{w_1, \dots, w_n\}$ 是 $V$ 的一组基。由 Steinitz 替换引理，得到混合张成集 $M = \{u_1, \dots, u_m, w_{m+1}, \dots, w_n\}$。从左到右扫描 $M$ 并逐个删去可被前面向量线性表出的冗余向量：因前 $m$ 个元素 $\{u_1, \dots, u_m\}$ 线性无关，它们**一个都不会被删掉**；扫描结束留下的正是包含 $L$ 的一组基！
>
> **3. 半边够用判别法**：设 $\dim V = n$，$|B| = n$。
> * 若 $B$ 线性无关，将其扩充为基 $B'$；因 $|B'| = \dim V = n = |B|$，一个都加不进去，故 $B = B'$ 本身就是基！
> * 若 $B$ 张成 $V$，将其删减为基 $B''$；因 $|B''| = \dim V = n = |B|$，一个都不能删，故 $B = B''$ 本身就是基！
>
> **4. 子空间维数单调性**：若 $U = \{\mathbf{0}\}$ 显然成立；若 $U \ne \{\mathbf{0}\}$，在 $U$ 中不断挑选不在已有线性无关组张成空间内的向量，由 Steinitz 引理，线性无关组长度绝不可能超过 $\dim V$，故过程必在某步 $d \le \dim V$ 停止，所得极大线性无关组即是 $U$ 的基，故 $\dim U = d \le \dim V$。若 $\dim U = \dim V$，则 $U$ 的基已是 $V$ 中含 $\dim V$ 个向量的线性无关组，由第 3 条知它自动张成整个 $V$，从而 $U = V$！ $\blacksquare$

> [!tip] 跨书桥梁：从 Steinitz 替换引理直通《离散优化》的拟阵交换公理！
> 从推论 3.2.6 立刻能拎出一条极其优美的组合推论（详见思考题第 4 题）：如果 $I_1, I_2 \subseteq V$ 都是线性无关组，且 $|I_1| < |I_2|$，那么**一定存在某个元素 $x \in I_2 \setminus I_1$，使得 $I_1 \cup \{x\}$ 仍然线性无关**！
>
> 1935 年，Hassler Whitney 把这条性质抽离出来命名为**独立扩充公理（Exchange / Augmentation Axiom）**，创立了**拟阵（Matroid）**（详见 [[do-ch09-s01-matroid-axioms-and-examples|《离散优化》第 9.1 节：拟阵公理与例子]]）。令人惊叹的是，线性代数里的“列向量线性无关”和图论里的“边集不含圈”共享**一模一样**的拟阵结构——正因为如此，[[do-ch09-s02-rado-edmonds-greedy-theorem|Rado-Edmonds 定理]] 证明了按权值从大到小贪心选最大权基（线性基或最小生成树）永远能拿到全局最优解！

---

### 4.3 子空间维数公式（Grassmann's Dimension Formula）

集合论里有个家喻户晓的容斥公式：$|A \cup B| = |A| + |B| - |A \cap B|$。在线性代数里，把集合并集换成子空间之和 $U + W$，把元素个数换成维数 $\dim$，容斥公式竟然丝毫不差地活了过来！

> [!abstract] 定理 3.2.7（子空间维数公式 / Grassmann's Dimension Formula）
> 设 $U, W$ 是有限维向量空间 $V$ 的两个子空间，则：
>
> $$
> \dim(U + W) = \dim U + \dim W - \dim(U \cap W).
> $$
>
> 特别地，当 $U \cap W = \{\mathbf{0}\}$（即直和 $U \oplus W$）时，有 $\dim(U \oplus W) = \dim U + \dim W$。

> [!tip] 草稿思维（Scratchwork：把交集的基当“共享底座”，分别向两边长出翅膀！）
> 要数清 $U + W$ 的维数，关键在于**绝不能重复数到交集 $U \cap W$ 里的自由度**！
> 1. 先挑出重叠区域 $U \cap W$ 的一组基 $\{z_1, \dots, z_k\}$（共 $k$ 个）；
> 2. 把它当底座，用基扩充定理分别往两个方向各自长出独享翅膀：
>    * 添上 $\{u_1, \dots, u_p\}$ 扩充成 $U$ 的基（$\dim U = k + p$）；
>    * 添上 $\{w_1, \dots, w_q\}$ 扩充成 $W$ 的基（$\dim W = k + q$）。
> 3. 把三拨人合体：$B = \{z_1, \dots, z_k, \; u_1, \dots, u_p, \; w_1, \dots, w_q\}$，总数恰好是 $k + p + q = (k+p) + (k+q) - k = \dim U + \dim W - \dim(U \cap W)$！
> 4. 显然 $B$ 张成 $U + W$；只需验算 $B$ 线性无关！写下线性组合等于 $\mathbf{0}$，**把带 $w$ 的项移到等号右边**：
>
> $$
> \sum a_i z_i + \sum b_j u_j = -\sum c_\ell w_\ell.
> $$
>
>    左边在 $U$ 里，右边在 $W$ 里——于是这位“两面派”必然落进交集 $U \cap W$！用底座 $z_1, \dots, z_k$ 表示它，先逼死全部 $c_\ell = 0$，再一举逼死全部 $a_i, b_j = 0$！

> [!example]- 正式证明（点击展开自测）
> 记 $k = \dim(U \cap W)$，$m = \dim U$，$n = \dim W$。取 $U \cap W$ 的一组基 $\{z_1, \dots, z_k\}$（若 $k = 0$ 则取空集）。
>
> 由基扩充定理（推论 3.2.6(2)）：
> * 将 $\{z_1, \dots, z_k\}$ 扩充为 $U$ 的一组基 $\{z_1, \dots, z_k, u_1, \dots, u_{m-k}\}$；
> * 将 $\{z_1, \dots, z_k\}$ 扩充为 $W$ 的一组基 $\{z_1, \dots, z_k, w_1, \dots, w_{n-k}\}$。
>
> 考察由 $k + (m - k) + (n - k) = m + n - k$ 个向量组成的集合：
>
> $$
> B := \{z_1, \dots, z_k, \; u_1, \dots, u_{m-k}, \; w_1, \dots, w_{n-k}\}.
> $$
>
> **第一步：证明 $B$ 张成 $U + W$**。
> 任取 $v \in U + W$，写 $v = u + w$（$u \in U, \; w \in W$）。因为 $u$ 是 $\{z_i, u_j\}$ 的线性组合，$w$ 是 $\{z_i, w_\ell\}$ 的线性组合，相加即知 $v \in \operatorname{span}(B)$。又 $B \subseteq U \cup W \subseteq U + W$，故 $\operatorname{span}(B) = U + W$。
>
> **第二步：证明 $B$ 线性无关**。
> 设存在标量 $a_i, b_j, c_\ell \in \mathbb{F}$ 使得
>
> $$
> \sum_{i=1}^k a_i z_i + \sum_{j=1}^{m-k} b_j u_j + \sum_{\ell=1}^{n-k} c_\ell w_\ell = \mathbf{0}.
> $$
>
> 令 $x := \sum_{\ell=1}^{n-k} c_\ell w_\ell$。一方面，$w_\ell \in W \implies x \in W$；另一方面，移项得
>
> $$
> x = -\sum_{i=1}^k a_i z_i - \sum_{j=1}^{m-k} b_j u_j \in U.
> $$
>
> 因此 $x \in U \cap W = \operatorname{span}\{z_1, \dots, z_k\}$，故存在标量 $d_1, \dots, d_k \in \mathbb{F}$ 使得 $x = \sum_{i=1}^k d_i z_i$。结合 $x$ 的定义得
>
> $$
> \sum_{i=1}^k d_i z_i - \sum_{\ell=1}^{n-k} c_\ell w_\ell = \mathbf{0}.
> $$
>
> 但 $\{z_1, \dots, z_k, w_1, \dots, w_{n-k}\}$ 是 $W$ 的一组基（线性无关！），故必有 $d_1 = \dots = d_k = 0$ 且 **$c_1 = \dots = c_{n-k} = 0$**！
>
> 将全部 $c_\ell = 0$ 代回原线性组合方程，剩下的 $\sum_{i=1}^k a_i z_i + \sum_{j=1}^{m-k} b_j u_j = \mathbf{0}$ 恰好是 $U$ 的一组基的线性组合，故必有 **$a_1 = \dots = a_k = 0$ 且 $b_1 = \dots = b_{m-k} = 0$**！
>
> 因此 $B$ 线性无关且张成 $U + W$，是 $U + W$ 的一组基，从而
>
> $$
> \dim(U + W) = |B| = m + n - k = \dim U + \dim W - \dim(U \cap W). \qquad \blacksquare
> $$

> [!important] 跨书绝杀应用：维数交集鸽巢原理 $\implies$ Eckart-Young 定理 3 行神证！
> 从 Grassmann 维数公式立得一条在全书反复立功的“**子空间鸽巢推论**”：若有限维空间 $V$ 的两个子空间满足 **$\dim U + \dim W > \dim V$**，由于 $\dim(U + W) \le \dim V$，立刻迫出：
>
> $$
> \dim(U \cap W) = \dim U + \dim W - \dim(U + W) \ge \dim U + \dim W - \dim V \ge 1!
> $$
>
> 也就是说，**这两个子空间在 $V$ 里挤不下，交集 $U \cap W$ 必含非零向量**！（几何直觉：三维空间里两张过原点的 2 维平面 $2 + 2 > 3$，必然交出至少一条 1 维直线！）
>
> 回看 [[la-ch09-s01-svd-and-eckart-young|第 9.1 节：奇异值分解与 Eckart-Young 最佳低秩逼近定理]] 的核心证明：为什么任何秩 $\le k$ 的矩阵 $B$ 都不可能比截断 SVD 逼近误差 $\sigma_{k+1}$ 更小？全凭这一招——令 $U = \operatorname{span}\{v_1, \dots, v_{k+1}\}$（维数 $k+1$）与 $W = \mathcal{N}(B)$（维数 $\ge n - k$），两者之和 $(k+1) + (n-k) = n + 1 > n$，硬生生挤出一个同时满足 $Bx = \mathbf{0}$ 且 $\|Ax\|_2 \ge \sigma_{k+1}$ 的单位向量 $x \in U \cap W$，三行终结全场！

---

## 5. 现实应用与计算建模：为何数值上绝不能用行列式判线性无关？SVD 与子空间交集基实战

如果你在网上搜“怎么用 Python 判断一组向量是否线性无关”，依然能看到大量危险教程写着 `abs(np.linalg.det(A)) > 1e-10`。**在真实数值计算中，用行列式判线性无关是头号大忌！**

原因极简却致命：行列式对列向量整体缩放极其敏感（$\det(\alpha I_n) = \alpha^n$）：
* **误报（False Negative）**：把完美的 20 维标准正交基整体缩小到 $0.1$ 倍（$A = 0.1 I_{20}$），它的 20 根列向量两两垂直、条件数 $\kappa_2 = 1.00$、**线性无关到不能再无关**——可它的行列式却是 $\det(A) = 10^{-20}$，瞬间被任何 `1e-10` 阈值误判为“线性相关”！
* **漏报（False Positive）**：拿两根夹角小到 $10^{-8}$ 弧度、几乎重合的近共线向量，只要把它们整体放大 $10^4$ 倍，$\det(B)$ 竟然稳稳等于 `1.00`，把灾难性的近线性相关伪装成“健康满秩”！
* **多项式基的噩梦（Hilbert 矩阵切片）**：理论上，单项式 $\{1, x, x^2, \dots, x^{n-1}\}$ 在 $L^2([0, 1])$ 中严格线性无关，其内积 Gram 矩阵正是经典的 **Hilbert 矩阵** $H_{ij} = \int_0^1 x^{i-1} x^{j-1}\,dx = \frac{1}{i + j - 1}$。但随着 $n$ 增长，曲线 $x^{10}$ 和 $x^{11}$ 在 $[0, 1]$ 上贴得难分难解，奇异值 $\sigma_{\min}/\sigma_{\max}$ 呈指数崩塌！

**工业界唯一信赖的黄金标准**：计算矩阵 $A$ 的奇异值分解（SVD），将**相对奇异值阈值** $\sigma_i > \max(m, n)\,\varepsilon_{\text{mach}}\,\sigma_1$ 作为有效非零奇异值个数（这正是 `np.linalg.matrix_rank` 的底层实现！）。此外，下面的实验 3 还演示了一套极为优雅的 **SVD 零空间法**，直接算出高维空间中两个子空间交集 $U \cap W$ 的精确标准正交基！

```python
import numpy as np
from scipy.linalg import hilbert
import matplotlib.pyplot as plt

# =========================================================
# 实验 1：为什么绝不能用 det(A) 判线性无关？SVD 奇异值 vs 行列式
# =========================================================
print("=== 实验 1：行列式陷阱 vs SVD 数值秩 ===")

# 案例 A：缩放后的完美正交矩阵 0.1 * I_20 —— 极度线性无关，但 det = 1e-20!
A_orth = 0.1 * np.eye(20)
s_orth = np.linalg.svd(A_orth, compute_uv=False)
print(
    f"案例 A (0.1 * I_20):      det = {np.linalg.det(A_orth):.2e} | "
    f"sigma_max/sigma_min = {s_orth[0]/s_orth[-1]:.2f} | "
    f"SVD 数值秩 = {np.linalg.matrix_rank(A_orth)}/20"
)

# 案例 B：近共线向量放大后的矩阵 —— 几乎线性相关，但 det = 1.0!
eps = 1e-8
B_collinear = 1e4 * np.array([[1.0, 1.0], [1.0, 1.0 + eps]])
s_col = np.linalg.svd(B_collinear, compute_uv=False)
print(
    f"案例 B (近共线 2x2):      det = {np.linalg.det(B_collinear):.2e} | "
    f"sigma_max/sigma_min = {s_col[0]/s_col[-1]:.2e} | "
    f"sigma_min/sigma_max = {s_col[-1]/s_col[0]:.2e}"
)

# 案例 C：Hilbert 矩阵切片 H_n (单项式基 1, x, ..., x^{n-1} 的内积矩阵)
print("\n=== 实验 2：Hilbert 矩阵 H_n (理论满秩 n，数值上却迅速崩塌为近线性相关) ===")
ns = [4, 6, 8, 10, 12, 14, 16]
hilb_ranks = []
for n in ns:
    H = hilbert(n)
    sv = np.linalg.svd(H, compute_uv=False)
    r_num = int(np.linalg.matrix_rank(H))
    ratio = sv[-1] / sv[0]
    hilb_ranks.append(r_num)
    print(
        f"  H_{n:2d}: 理论秩 = {n:2d} | SVD 数值秩 = {r_num:2d} | "
        f"sigma_min/sigma_max = {ratio:.2e} | det = {np.linalg.det(H):.2e}"
    )

# =========================================================
# 实验 3：利用 SVD 精确计算两个子空间的交集基 U ∩ W 与和空间基 U + W
# 验证 Grassmann 维数公式：dim(U + W) = dim(U) + dim(W) - dim(U ∩ W)
# =========================================================
def subspace_sum_and_intersection(B_U, B_W, tol=1e-10):
    """输入张成矩阵 B_U (d x p) 与 B_W (d x q)，返回 U+W 与 U∩W 的标准正交基。"""
    # 1. 正交化各自基
    U_u, s_u, _ = np.linalg.svd(B_U, full_matrices=False)
    Q_U = U_u[:, s_u > tol * s_u[0]]
    U_w, s_w, _ = np.linalg.svd(B_W, full_matrices=False)
    Q_W = U_w[:, s_w > tol * s_w[0]]

    # 2. 和空间 U + W 的标准正交基：对 [Q_U, Q_W] 做 SVD
    U_sum, s_sum, _ = np.linalg.svd(np.hstack([Q_U, Q_W]), full_matrices=False)
    Q_sum = U_sum[:, s_sum > tol * s_sum[0]]

    # 3. 交空间 U ∩ W：求 M = [Q_U, -Q_W] 的右零空间 (Q_U * alpha = Q_W * beta)
    M = np.hstack([Q_U, -Q_W])
    _, s_m, Vt_m = np.linalg.svd(M, full_matrices=True)
    r_m = int(np.sum(s_m > tol * s_m[0]))
    V_null = Vt_m[r_m:].T  # 每一列是 [alpha; beta]
    if V_null.shape[1] == 0:
        Q_inter = np.zeros((B_U.shape[0], 0))
    else:
        alpha = V_null[:Q_U.shape[1], :]
        raw_inter = Q_U @ alpha
        U_i, s_i, _ = np.linalg.svd(raw_inter, full_matrices=False)
        Q_inter = U_i[:, s_i > tol * s_i[0]]
    return Q_U, Q_W, Q_sum, Q_inter

# 构造 R^5 中两个 3 维子空间 U, W（无显式公共列，但藏着非平凡交集方向 (1, 1, 1, 0, 1)^T！）
B_U = np.array([
    [1.0,  0.0,  1.0],
    [1.0,  1.0,  0.0],
    [0.0,  1.0,  1.0],
    [1.0,  0.0, -1.0],
    [0.0,  1.0,  1.0],
])
B_W = np.array([
    [ 2.0,  0.0,  1.0],
    [ 1.0,  1.0,  0.0],
    [ 3.0, -1.0,  0.0],
    [ 1.0, -1.0,  1.0],
    [ 1.0,  1.0, -1.0],
])

Q_U, Q_W, Q_sum, Q_inter = subspace_sum_and_intersection(B_U, B_W)
dim_U, dim_W = Q_U.shape[1], Q_W.shape[1]
dim_sum, dim_inter = Q_sum.shape[1], Q_inter.shape[1]

# 校验交集基向量确实同时落在 U 与 W 中（正交投影残差应 ~ 1e-16）
res_in_U = np.linalg.norm(Q_inter - Q_U @ (Q_U.T @ Q_inter))
res_in_W = np.linalg.norm(Q_inter - Q_W @ (Q_W.T @ Q_inter))

print("\n=== 实验 3：R^5 中子空间交 U ∩ W 精确基与 Grassmann 维数公式验证 ===")
print(f"dim(U) = {dim_U}, dim(W) = {dim_W}, dim(U + W) = {dim_sum}, dim(U ∩ W) = {dim_inter}")
print(f"Grassmann 公式校验: dim(U) + dim(W) - dim(U ∩ W) = {dim_U + dim_W - dim_inter} == dim(U + W) = {dim_sum}")
print(f"交空间 U ∩ W 标准正交基（按列）:\n{np.round(Q_inter, 6)}")
print(f"基向量属于 U 的投影残差 = {res_in_U:.2e} | 属于 W 的投影残差 = {res_in_W:.2e}")

# 绘图：Hilbert 奇异值指数崩塌 vs 数值秩平台
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
sv_H16 = np.linalg.svd(hilbert(16), compute_uv=False)
axes[0].semilogy(range(1, 17), sv_H16 / sv_H16[0], "o-", color="crimson", lw=2, label=r"Hilbert $H_{16}$ ($\sigma_i/\sigma_1$)")
axes[0].semilogy(range(1, 17), np.ones(16), "s--", color="royalblue", lw=2, label=r"Scaled orthogonal $0.1\,I_{16}$")
axes[0].axhline(np.finfo(float).eps * 16, color="black", linestyle=":", lw=1.5, label=r"Numerical rank cutoff ($\approx 16\varepsilon_{\mathrm{mach}}$)")
axes[0].set_xlabel("Index i"); axes[0].set_ylabel(r"Normalized Singular Value $\sigma_i / \sigma_1$")
axes[0].set_title("SVD Spectrum: Orthogonal vs Hilbert Monomials")
axes[0].grid(alpha=0.3); axes[0].legend(fontsize=8)

axes[1].plot(ns, ns, "--", color="gray", lw=1.8, label="Exact algebraic rank (n)")
axes[1].plot(ns, hilb_ranks, "o-", color="darkorange", lw=2.2, label="SVD numerical rank in float64")
axes[1].set_xlabel("Matrix size n"); axes[1].set_ylabel("Rank")
axes[1].set_title(r"Hilbert $H_n$: Exact Rank vs Float64 Numerical Rank")
axes[1].set_xticks(ns); axes[1].grid(alpha=0.3); axes[1].legend(fontsize=8)

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 实验 1：行列式陷阱 vs SVD 数值秩 ===
案例 A (0.1 * I_20):      det = 1.00e-20 | sigma_max/sigma_min = 1.00 | SVD 数值秩 = 20/20
案例 B (近共线 2x2):      det = 1.00e+00 | sigma_max/sigma_min = 4.00e+08 | sigma_min/sigma_max = 2.50e-09

=== 实验 2：Hilbert 矩阵 H_n (理论满秩 n，数值上却迅速崩塌为近线性相关) ===
  H_ 4: 理论秩 =  4 | SVD 数值秩 =  4 | sigma_min/sigma_max = 6.45e-05 | det = 1.65e-07
  H_ 6: 理论秩 =  6 | SVD 数值秩 =  6 | sigma_min/sigma_max = 6.69e-08 | det = 5.37e-18
  H_ 8: 理论秩 =  8 | SVD 数值秩 =  8 | sigma_min/sigma_max = 6.55e-11 | det = 2.74e-33
  H_10: 理论秩 = 10 | SVD 数值秩 = 10 | sigma_min/sigma_max = 6.24e-14 | det = 2.16e-53
  H_12: 理论秩 = 12 | SVD 数值秩 = 11 | sigma_min/sigma_max = 5.53e-17 | det = 2.55e-78
  H_14: 理论秩 = 14 | SVD 数值秩 = 11 | sigma_min/sigma_max = 1.62e-18 | det = -2.39e-106
  H_16: 理论秩 = 16 | SVD 数值秩 = 12 | sigma_min/sigma_max = 3.31e-18 | det = 5.93e-136

=== 实验 3：R^5 中子空间交 U ∩ W 精确基与 Grassmann 维数公式验证 ===
dim(U) = 3, dim(W) = 3, dim(U + W) = 5, dim(U ∩ W) = 1
Grassmann 公式校验: dim(U) + dim(W) - dim(U ∩ W) = 5 == dim(U + W) = 5
交空间 U ∩ W 标准正交基（按列）:
[[0.5]
 [0.5]
 [0.5]
 [0. ]
 [0.5]]
基向量属于 U 的投影残差 = 5.51e-16 | 属于 W 的投影残差 = 1.75e-16
```

> [!important] 实测结果揭示的三条数值线性代数金律
> 1. **行列式彻底失灵**：在实验 1 中，完美正交的 $0.1\,I_{20}$ 行列式小至 `1.00e-20`，而病入膏肓的近共线矩阵 `B_collinear`（$\kappa_2 = 4 \times 10^8$！）行列式却高达 `1.00`！唯独 **SVD 相对奇异值比 $\sigma_{\min}/\sigma_{\max}$** 对整体缩放完全免疫，一眼戳穿真相！
> 2. **Hilbert 矩阵的指数崩塌**：在实验 2 中，哪怕 $H_{14}$ 理论上严格对称正定满秩，在 `float64` 里不仅 SVD 数值秩已经坍塌成 `11/14`，连行列式计算都因灾难性舍入抵消居然算出了**负数 `-2.39e-106`**！这也是为什么高阶数值逼近绝不能死抱着单项式基 $\{1, x, \dots, x^n\}$，而必须改用 [[la-ch07-s02-orthogonal-polynomials-and-fourier|Legendre / Chebyshev 正交多项式基]]！
> 3. **精确揪出隐藏交集**：在实验 3 中，$B_U$ 与 $B_W$ 肉眼看不出任何一条公共列向量，但求解 $M = [Q_U, \; -Q_W]$ 的 SVD 零空间，精准挖出了隐藏在 5 维空间里的公共方向 $q = (0.5, 0.5, 0.5, 0, 0.5)^T = \frac{1}{2}(1, 1, 1, 0, 1)^T$（你可以手算核验：$B_U [1, 1, 1]^T = B_W [1, 1, 0]^T = (2, 2, 2, 0, 2)^T$！），并且投影残差死守在 `10^{-16}` 机器精度！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（多项式与 $\mathbb{R}^4$ 中的基与坐标）**
   * (a) 检验多项式组 $p_1(x) = 1 + x$，$p_2(x) = x + x^2$，$p_3(x) = 1 + x^2$ 是否构成 $\mathcal{P}_2(\mathbb{R})$ 的一组基；若是，求多项式 $q(x) = 2 - x + 3x^2$ 在该基下的坐标；
   * (b) 给定 3 个互异节点 $x_0 = -1, \; x_1 = 0, \; x_2 = 1$，写出 $\mathcal{P}_2(\mathbb{R})$ 的**拉格朗日插值基** $\ell_0(x), \ell_1(x), \ell_2(x)$（满足 $\ell_i(x_j) = \delta_{ij}$），用两行说明为什么它们必然线性无关并构成基！
   > [!tip]- 思路提示
   > (a) 写出单项式基下的系数矩阵 $\begin{pmatrix} 1 & 0 & 1 \\ 1 & 1 & 0 \\ 0 & 1 & 1 \end{pmatrix}$，消元可见 3 个主元，线性无关且维数恰好为 $3$，故必是基；(b) 若 $c_0 \ell_0(x) + c_1 \ell_1(x) + c_2 \ell_2(x) \equiv 0$，依次代入 $x = x_0, x_1, x_2$ 立刻逼出 $c_0 = c_1 = c_2 = 0$！

2. **（手算子空间交与和验证 Grassmann 公式）** 在 $\mathbb{R}^4$ 中，设 $U = \operatorname{span}\{(1, 1, 0, 0)^T, \; (0, 1, 1, 0)^T\}$，$W = \operatorname{span}\{(0, 0, 1, 1)^T, \; (1, 0, 0, -1)^T\}$。求 $U \cap W$ 与 $U + W$ 各自的一组基与维数，并验证 Grassmann 维数公式。
   > [!tip]- 思路提示
   > 解 $a(1,1,0,0)^T + b(0,1,1,0)^T = c(0,0,1,1)^T + d(1,0,0,-1)^T$：第 4 分量给出 $c = d$，第 1 分量得 $a = d$，第 2 分量得 $b = -a = -d$，第 3 分量得 $b = c \implies -d = d \implies d = 0$！故 $U \cap W = \{\mathbf{0}\}$，$U \oplus W = \mathbb{R}^4$！

### B. 严格证明

3. **（线性相关引理 / Axler's Linear Dependence Lemma）** 设 $(v_1, \dots, v_k)$ 是向量空间 $V$ 中的线性相关向量组，且 $v_1 \ne \mathbf{0}$。严格证明：存在某个下标 $j \in \{2, \dots, k\}$，使得：
   * (a) $v_j \in \operatorname{span}(v_1, \dots, v_{j-1})$；
   * (b) 从该向量组中删去 $v_j$ 后，剩余向量的张成空间与原张成空间完全相等。
   > [!tip]- 思路提示
   > 取非平凡关系 $c_1 v_1 + \dots + c_k v_k = \mathbf{0}$ 中**最大**的满足 $c_j \ne 0$ 的下标 $j$。由 $v_1 \ne \mathbf{0}$ 知 $j \ge 2$，移项除以 $c_j$ 即得 (a)；再将 $v_j$ 的表达式代入任意线性组合即得 (b)。

4. **（从 Steinitz 引理推导拟阵交换公理！）** 设 $I_1, I_2$ 是向量空间 $V$ 中的两个有限线性无关组，且 $|I_1| < |I_2|$。利用 Steinitz 替换引理证明：必存在向量 $x \in I_2 \setminus I_1$，使得 $I_1 \cup \{x\}$ 仍然线性无关！
   > [!tip]- 思路提示
   > 反证！如果对**每一个** $x \in I_2$ 都有 $I_1 \cup \{x\}$ 线性相关，那么每个 $x \in I_2$ 都落在 $W := \operatorname{span}(I_1)$ 中！于是 $I_2$ 是子空间 $W$ 中的线性无关组，而 $I_1$ 是 $W$ 的张成集——套用 Steinitz 替换引理立刻得出 $|I_2| \le |I_1|$，与 $|I_1| < |I_2|$ 矛盾！

5. **（无限维证明 & 三子空间容斥公式失效反例！）**
   * (a) 证明全体实系数多项式空间 $\mathcal{P}(\mathbb{R})$ 是无限维的；
   * (b) 集合论中三个集合满足 $|A \cup B \cup C| = |A| + |B| + |C| - |A \cap B| - |B \cap C| - |C \cap A| + |A \cap B \cap C|$。请举出 $\mathbb{R}^2$ 中三个子空间 $U, V, W$ 的反例，证明**三子空间维数并不满足这一容斥等式**！
   > [!tip]- 思路提示
   > (a) 若存在有限张成集 $\{p_1, \dots, p_n\}$，设最高次数 $D = \max_i \deg(p_i)$，则 $x^{D+1}$ 无法被它们线性表出（或直接用 $\{1, x, \dots, x^k\}$ 线性无关且 $k$ 任意大，套 Steinitz 引理推出矛盾！）；
   > (b) 取 $\mathbb{R}^2$ 中三条互异过原点直线 $U, V, W$：左边 $\dim(U+V+W) = 2$，右边 $1 + 1 + 1 - 0 - 0 - 0 + 0 = 3 \ne 2$！

### C. Python 建模实验

6. **拯救多项式基：单项式基 vs 正交多项式基的奇异值大比拼**：
   * 在区间 $[-1, 1]$ 上取 200 个等距采样点 $t_1, \dots, t_{200}$，分别构造 $200 \times 13$ 的**范德蒙矩阵** $V_{\text{mono}}$（第 $j$ 列为 $t^j$，$j = 0, \dots, 12$）与**切比雪夫多项式矩阵** $V_{\text{cheb}}$（第 $j$ 列为 $T_j(t) = \cos(j \arccos t)$，$j = 0, \dots, 12$）。
   * 分别用 `np.linalg.svd` 计算两者的奇异值谱、条件数 $\sigma_1 / \sigma_{13}$ 与 `matrix_rank`，并思考：明明它们张成的是**完全同一个 13 维多项式空间 $\mathcal{P}_{12}([-1, 1])$**，为什么在计算机浮点数世界里，换一组基能让条件数暴降 5 个数量级以上？

---

## 下节预告

至此，抽象向量空间、子空间、基、维数、Steinitz 替换引理与 Grassmann 维数公式已全部收入囊中。

接下来，我们终于要登上第一卷（Part I）的最高峰——[[la-ch03-s03-rank-nullity-and-four-subspaces|第 3.3 节：秩-零化度与 Strang 四个基本子空间]]！把一个普通 $m \times n$ 矩阵 $A$ 放进刚学会的维数显微镜下，你会瞬间看见 Gilbert Strang 誉为“**线性代数基本定理**”的惊人对称画卷：行秩为什么永远等于列秩？四个基本子空间如何两两正交互补并把输入输出空间严丝合缝地一分为二？而它又如何直接演化出优化理论中的 Fredholm 择一定理与 Farkas 引理？
