---
title: "3.3 秩-零化度与四个基本子空间"
book: linear-algebra
part: "Part I"
chapter: "03"
section: "03"
type: section
mastery: todo
aliases:
  - "Fundamental Theorem of Linear Algebra"
  - "Four Fundamental Subspaces"
  - "Rank-Nullity Theorem"
  - "Row Space"
  - "Column Space"
  - "Nullspace"
  - "Left Nullspace"
  - "Fredholm Alternative"
  - "秩-零化度定理"
  - "四个基本子空间"
  - "线性代数基本定理"
  - "行秩等于列秩"
  - "Fredholm 择一定理"
prerequisites:
  - "[[la-ch02-s01-gaussian-elimination-and-rref]]"
  - "[[la-ch03-s01-abstract-vector-spaces-and-subspaces]]"
  - "[[la-ch03-s02-independence-span-and-basis]]"
bridges:
  - "[[la-ch04-s01-linear-maps-kernel-and-image]]"
  - "[[la-ch06-s01-orthogonal-complements-and-projections]]"
  - "[[la-ch09-s01-svd-and-eckart-young]]"
  - "[[co-ch04-s03-farkas-lemma-and-zero-sum-games]]"
  - "[[ma-ch14-s01-convex-sets-and-separating-hyperplane]]"
tags:
  - math/linear-algebra
  - math/four-subspaces
  - math/rank-nullity
  - math/orthogonality
  - math/fredholm-alternative
updated: 2026-12-12
---

# 第 3 章 第 3 节：秩-零化度定理与 Strang 四个基本子空间（Rank-Nullity & the Four Fundamental Subspaces）

> [!quote] Gilbert Strang（*The Fundamental Theorem of Linear Algebra*, *American Mathematical Monthly*, 1993）
> “如果你把整个线性代数压缩成**唯一一幅画**，那就是四个基本子空间的几何大图：任意一个 $m \times n$ 矩阵 $A$，都把输入空间 $\mathbb{R}^n$ 正交劈成行空间与零空间，把输出空间 $\mathbb{R}^m$ 正交劈成列空间与左零空间——而在行空间与列空间之间，$A$ 竟是一个完美可逆的一一对应！”

---

## 1. 历史与现实引子：把一百年矩阵定理画进一幅全景图

19 世纪末至 20 世纪初，矩阵代数中陆续诞生了三条看似彼此独立的重量级定理：
1. **费迪南·弗罗贝尼乌斯（Ferdinand Georg Frobenius, 1879）** 正式定义了矩阵的**秩（Rank）**，并揭示了令人称奇的对称性：对任意长方形矩阵，横着数最大线性无关**行**数，永远不多不少正好等于竖着数最大线性无关**列**数（**行秩 = 列秩**）；
2. **詹姆斯·西尔维斯特（James Joseph Sylvester, 1884）** 引入了**零化度（Nullity）**一词，刻画了“矩阵丢掉的自由度（零空间维数）与保留下来的独立维度（秩）之和恒等于列数 $n$”；
3. **埃里克·弗雷德霍姆（Erik Ivar Fredholm, 1903）** 在研究积分方程时发现了著名的 **Fredholm 择一定理（Fredholm Alternative）**：线性方程 $Ax = b$ 要么有解，要么必然存在一个与 $A$ 的每一列都垂直却与 $b$ 不垂直的“不可行见证向量 $y$”——这两件事有且仅有一件发生！

在很长一段时间里，传统教材把这几条定理拆散在行列式、齐次方程组、向量内积等不同章节里讲，学生背得支离破碎。直到 1993 年，MIT 传奇教授 **Gilbert Strang** 在《美国数学月刊》发表了轰动全球数学教育界的名篇《线性代数基本定理》（*The Fundamental Theorem of Linear Algebra*），把上述百年成果一锅端进了一幅震撼人心的几何蓝图：**四个基本子空间（The Four Fundamental Subspaces）**！

更深远的是，这幅图并不只统治线性代数：
* 往后翻到 [[la-ch09-s01-svd-and-eckart-young|第 9.1 节：奇异值分解（SVD）]]，你会看到 $A = U\Sigma V^T$ 正是为这四个基本子空间一次性配齐了**最完美的标准正交基**；
* 跨过书架打开《连续优化》的 [[co-ch04-s03-farkas-lemma-and-zero-sum-games|第 4.3 节：Farkas 引理与零和博弈]]，你会恍然大悟：线性规划强对偶的核心心脏 **Farkas 引理**，本质上就是把本节 **Fredholm 择一定理**里的无约束 $x \in \mathbb{R}^n$ 加上非负约束 $x \ge 0$ 后长出来的锥几何升级版！

---

## 2. 背景补给站：RREF 主元结构、点积与正交补

> [!info]- 背景补给（前置概念速查）：解锁四子空间全景前确认这 3 块拼图
> 1. **RREF 与特解（衔接 [[la-ch02-s01-gaussian-elimination-and-rref|第 2.1 节]]）**：对任意 $A \in \mathbb{R}^{m \times n}$，有限次初等行变换等价于左乘一个**可逆方阵** $E \in \mathbb{R}^{m \times m}$ 使其化为唯一的行最简阶梯形 $R = E A$。设 $R$ 有 $r$ 个主元列、$n - r$ 个自由列，则令每个自由变量依次取 $1$（其余自由变量取 $0$）得到的 $n - r$ 个**特解（Special Solutions）**恰好张成整个零空间 $\mathcal{N}(A)$。
> 2. **矩阵乘法的行/列视图（衔接 [[la-ch01-s03-matrix-multiplication-four-views|第 1.3 节]]）**：
>    * $Ax$ 是 $A$ 的各**列**以 $x$ 为系数的线性组合；
>    * $y^T A = (A^T y)^T$ 是 $A$ 的各**行**以 $y$ 为系数的线性组合！
> 3. **正交补空间（Orthogonal Complement，预告 [[la-ch06-s01-orthogonal-complements-and-projections|第 6.1 节]]）**：对 $\mathbb{R}^k$ 的任意子空间 $S$，定义所有与 $S$ 中每个向量都垂直的向量集合为 $S$ 的**正交补**：
>
> $$
> S^\perp := \{v \in \mathbb{R}^k : v^T s = 0, \; \forall s \in S\}.
> $$
>
>    容易验证 $S^\perp$ 恒为 $\mathbb{R}^k$ 的子空间，且 $S \cap S^\perp = \{\mathbf{0}\}$（因为若 $v$ 同时属于两者，则 $v^T v = \|v\|_2^2 = 0 \implies v = \mathbf{0}$！）。

---

## 3. 直觉与核心定义：四个基本子空间与全景映射图

给定任意一个 $m \times n$ 实矩阵 $A \in \mathbb{R}^{m \times n}$，它本质上是一个把输入空间 $\mathbb{R}^n$ 映入输出空间 $\mathbb{R}^m$ 的线性机器 $x \mapsto Ax$。围绕着 $A$ 及其转置 $A^T \in \mathbb{R}^{n \times m}$，天然生长出四个最核心的子空间：

> [!note] 定义 3.3.1（矩阵 $A \in \mathbb{R}^{m \times n}$ 的四个基本子空间 / Four Fundamental Subspaces）
> 1. **列空间（Column Space / Range）**：$A$ 的所有列张成的子空间，即所有可达输出的集合：
>
> $$
> \mathcal{C}(A) := \{Ax : x \in \mathbb{R}^n\} \subseteq \mathbb{R}^m.
> $$
>
> 2. **零空间（Nullspace / Kernel）**：被 $A$ 彻底压扁成零向量的输入集合：
>
> $$
> \mathcal{N}(A) := \{x \in \mathbb{R}^n : Ax = \mathbf{0}\} \subseteq \mathbb{R}^n.
> $$
>
> 3. **行空间（Row Space）**：$A$ 的所有行（写成列向量即 $A^T$ 的列！）张成的子空间：
>
> $$
> \mathcal{C}(A^T) := \{A^T y : y \in \mathbb{R}^m\} \subseteq \mathbb{R}^n.
> $$
>
> 4. **左零空间（Left Nullspace）**：从左侧乘在 $A$ 上把 $A$ 消成零行（$y^T A = \mathbf{0}^T$）的向量集合，即 $A^T$ 的零空间：
>
> $$
> \mathcal{N}(A^T) := \{y \in \mathbb{R}^m : A^T y = \mathbf{0}\} = \{y \in \mathbb{R}^m : y^T A = \mathbf{0}^T\} \subseteq \mathbb{R}^m.
> $$

请把下面这幅 **Strang 线性代数基本定理全景映射图** 刻进脑海——它就是整本书最核心的“世界地图”！

```mermaid
flowchart LR
    subgraph Domain["输入空间 R^n = C(A^T) ⊕ N(A)"]
        Row["行空间 C(A^T)<br/>dim = r"]
        Null["零空间 N(A)<br/>dim = n - r"]
        Row -.-|"正交补 (⊥)"| Null
    end

    subgraph Codomain["输出空间 R^m = C(A) ⊕ N(A^T)"]
        Col["列空间 C(A)<br/>dim = r"]
        LNull["左零空间 N(A^T)<br/>dim = m - r"]
        Col -.-|"正交补 (⊥)"| LNull
    end

    Row ==>|"A 在此是严格双射 (一一且满射!)"| Col
    Null -->|"A 压扁为 0"| Zero["{ 0 }"]
```

*(读图心法：任意输入向量 $x \in \mathbb{R}^n$ 都唯一正交拆成 $x = x_r + x_n$，其中 $x_r \in \mathcal{C}(A^T)$、$x_n \in \mathcal{N}(A)$。经过矩阵 $A$ 作用时，零空间分量 $x_n$ 灰飞烟灭（$Ax_n = \mathbf{0}$），而行空间分量 $x_r$ 被**一对一、无损地**送进列空间 $\mathcal{C}(A)$！换言之，任何矩阵 $A$ 剥掉零空间后，本质上都是一个 $r \times r$ 的**可逆双射**！)*

先把四个基本子空间的维数、RREF 手算求基法与 [[la-ch09-s01-svd-and-eckart-young|SVD 标准正交基]] 汇总成一张速查总表（紧接着我们在第 4 节逐条严格证明！）：

| 基本子空间 | 所在空间 | 维数 | 从 $EA = R$（RREF）读取基的方法 | 由 SVD（$A = U\Sigma V^T$）直接给出的标准正交基 |
| :--- | :---: | :---: | :--- | :--- |
| **列空间 $\mathcal{C}(A)$** | $\mathbb{R}^m$ | $r$ | **原矩阵 $A$** 中对应 $R$ 主元位置的 $r$ 列 | $U$ 的前 $r$ 列 $\{u_1, \dots, u_r\}$ |
| **左零空间 $\mathcal{N}(A^T)$** | $\mathbb{R}^m$ | $m - r$ | 变换阵 $E$ 中对应 $R$ 底部 $m - r$ 个**全零行**的各行（转置） | $U$ 的后 $m - r$ 列 $\{u_{r+1}, \dots, u_m\}$ |
| **行空间 $\mathcal{C}(A^T)$** | $\mathbb{R}^n$ | $r$ | $R$ 的前 $r$ 个**非零行**（转置） | $V$ 的前 $r$ 列 $\{v_1, \dots, v_r\}$ |
| **零空间 $\mathcal{N}(A)$** | $\mathbb{R}^n$ | $n - r$ | 令自由变量逐一取 $1$ 其余取 $0$ 算出的 $n - r$ 个特解 | $V$ 的后 $n - r$ 列 $\{v_{r+1}, \dots, v_n\}$ |

> [!warning] 初学者最高频的致命失误：千万别拿 RREF $R$ 的列当 $\mathcal{C}(A)$ 的基！
> 初等行变换（左乘可逆阵 $E$）只做行的线性组合，因此**保持行空间 $\mathcal{C}(A^T)$ 与零空间 $\mathcal{N}(A)$ 严格不变**，但它会**彻底改变列空间 $\mathcal{C}(A)$ 与左零空间 $\mathcal{N}(A^T)$**！
>
> 举个极简例子：$A = \begin{pmatrix} 1 & 2 \\ 2 & 4 \end{pmatrix}$ 的列空间是直线 $\operatorname{span}\{(1, 2)^T\}$；做完行消元得到 $R = \begin{pmatrix} 1 & 2 \\ 0 & 0 \end{pmatrix}$，而 $R$ 的列空间却变成了水平 $x$ 轴 $\operatorname{span}\{(1, 0)^T\}$——已经完全不是同一个子空间！
> **真正被行变换严格保留的，是各列之间的线性依赖关系**（因为 $Ac = \mathbf{0} \iff EAc = Rc = \mathbf{0}$！）：既然 $R$ 的主元列线性无关且张成 $R$ 的所有列，那么**原矩阵 $A$ 对应位置的主元列**就必然线性无关且张成 $A$ 的所有列！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 线性代数基本定理（第一部分）：行秩 = 列秩与秩-零化度定理

> [!abstract] 定理 3.3.2（行秩 = 列秩 & 秩-零化度定理 / Rank-Nullity Theorem）
> 设 $A \in \mathbb{R}^{m \times n}$ 是任意矩阵，其行最简阶梯形 $R = EA$ 有 $r$ 个主元。则：
> 1. **（行秩 = 列秩）** 行空间维数严格等于列空间维数，且同等于主元个数 $r$：
>
> $$
> \dim \mathcal{C}(A^T) = \dim \mathcal{C}(A) = r =: \operatorname{rank}(A).
> $$
>
> 2. **（秩-零化度定理）** 列空间维数（秩）与零空间维数（零化度）之和恒等于列数 $n$；同理对 $A^T$ 之和恒等于行数 $m$：
>
> $$
> \operatorname{rank}(A) + \dim \mathcal{N}(A) = n, \qquad \operatorname{rank}(A^T) + \dim \mathcal{N}(A^T) = m.
> $$
>
> 3. **（四子空间维数总账）** $\dim \mathcal{C}(A) = \dim \mathcal{C}(A^T) = r$，$\dim \mathcal{N}(A) = n - r$，$\dim \mathcal{N}(A^T) = m - r$。

> [!tip] 草稿思维（Scratchwork：两种神仙视角看懂“为什么行秩一定等于列秩”！）
> 一张 $1000 \times 5$ 的极瘦长矩阵，横向有 1000 条 5 维行向量，纵向只有 5 条 1000 维列向量——凭什么横向最多能挑出的无关行数，永远一分不差等于纵向最多能挑出的无关列数？
> * **视角一（RREF 阶梯计数法）**：把 $A$ 消成 $R$，盯着那 $r$ 个台阶上的主元 `1` 看！
>   * **横着看行**：因为每行主元 `1` 所在的列里，其余行全是 `0`，所以 $R$ 的前 $r$ 行绝对线性无关，且底部全零行不贡献任何东西 $\implies \dim \mathcal{C}(A^T) = \dim \mathcal{C}(R^T) = r$！
>   * **竖着看列**：行消元不改变列之间的依赖方程 $Ac = \mathbf{0} \iff Rc = \mathbf{0}$。在 $R$ 里，主元列之间显然无关，而每个自由列都是前面主元列的组合——把这份完全相同的依赖关系翻译回原矩阵 $A$，瞬间得出 $A$ 的 $r$ 个主元列恰好是 $\mathcal{C}(A)$ 的一组基 $\implies \dim \mathcal{C}(A) = r$！
> * **视角二（3 行绝美无消元 CR 分解证法！）**：根本不用高斯消元！设列秩 $\dim \mathcal{C}(A) = r$，把 $\mathcal{C}(A)$ 的一组基排成瘦矩阵 $C \in \mathbb{R}^{m \times r}$。于是 $A$ 的每一列都能写成 $C$ 的列的线性组合，把组合系数排成胖矩阵 $F \in \mathbb{R}^{r \times n}$，就有 **$A = C F$**！
>   现在**横着读** $A = CF$（矩阵乘法的行视角！）：$A$ 的**每一行**都是 $F$ 的那区区 $r$ 个行的线性组合！所以 $\operatorname{row\ rank}(A) \le r = \operatorname{col\ rank}(A)$！
>   把这句对一切矩阵都成立的不等式套到转置 $A^T$ 上：$\operatorname{col\ rank}(A) = \operatorname{row\ rank}(A^T) \le \operatorname{col\ rank}(A^T) = \operatorname{row\ rank}(A)$！两头夹击，直接相等！

> [!example]- 正式证明（含 RREF 证明、CR 无消元短证与抽象基扩充版秩-零化度证明，点击展开自测）
> **第一部分：证明行秩 = 列秩 = 主元数 $r$**。
> * **（证法 A：经由 RREF）** 设 $R = EA$（$E \in \mathbb{R}^{m \times m}$ 可逆）有 $r$ 个非零行，其主元列号为 $p_1 < p_2 < \dots < p_r$。
>   1. **行空间**：因为 $R = EA$ 的每一行都是 $A$ 各行的线性组合，故 $\mathcal{C}(R^T) \subseteq \mathcal{C}(A^T)$；又 $A = E^{-1} R$，反向同理得 $\mathcal{C}(A^T) \subseteq \mathcal{C}(R^T)$，因此 $\mathcal{C}(A^T) = \mathcal{C}(R^T)$。$R$ 的前 $r$ 行 $r_1^T, \dots, r_r^T$ 显然张成 $\mathcal{C}(R^T)$；又若 $\sum_{i=1}^r c_i r_i^T = \mathbf{0}^T$，考察该向量在第 $p_k$ 列的分量：由于 RREF 在第 $p_k$ 列仅第 $k$ 行为 $1$、其余行全为 $0$，立刻得 $c_k = 0$（对一切 $k = 1, \dots, r$）。故 $R$ 的前 $r$ 行构成 $\mathcal{C}(A^T)$ 的基，$\dim \mathcal{C}(A^T) = r$。
>   2. **列空间**：因 $E$ 可逆，对任意 $c \in \mathbb{R}^n$ 有 $Ac = \mathbf{0} \iff EAc = Rc = \mathbf{0}$。
>      * 先证 $A$ 的 $r$ 个主元列 $a_{p_1}, \dots, a_{p_r}$ 线性无关：若 $\sum_{k=1}^r c_k a_{p_k} = \mathbf{0}$，等价于对应 $R$ 的主元列满足 $\sum_{k=1}^r c_k r_{p_k} = \mathbf{0}$。而 $r_{p_1}, \dots, r_{p_r}$ 恰为标准单位向量 $e_1, \dots, e_r \in \mathbb{R}^m$，显然线性无关，故 $c_1 = \dots = c_r = 0$。
>      * 再证它们张成 $\mathcal{C}(A)$：对 $A$ 的任意自由列 $a_q$，在 $R$ 中第 $q$ 列底部 $m - r$ 个分量全为 $0$，故 $r_q = \sum_{k=1}^r R_{kq} e_k = \sum_{k=1}^r R_{kq} r_{p_k}$，即向量 $c$（仅在 $p_k$ 处为 $R_{kq}$、$q$ 处为 $-1$）满足 $Rc = \mathbf{0}$；从而亦满足 $Ac = \mathbf{0}$，即 $a_q = \sum_{k=1}^r R_{kq} a_{p_k} \in \operatorname{span}\{a_{p_1}, \dots, a_{p_r}\}$！
>      因此 $\{a_{p_1}, \dots, a_{p_r}\}$ 是 $\mathcal{C}(A)$ 的基，$\dim \mathcal{C}(A) = r = \dim \mathcal{C}(A^T)$！
> * **（证法 B：纯概念 3 行 $A = CF$ 分解）** 设 $c = \dim \mathcal{C}(A)$，取 $\mathcal{C}(A)$ 的基组成 $C \in \mathbb{R}^{m \times c}$。每列 $a_j = C f_j$，拼成 $A = CF$（$F \in \mathbb{R}^{c \times n}$）。逐行观察：$A$ 的每一行均为 $F$ 的 $c$ 个行的线性组合，故 $\mathcal{C}(A^T) \subseteq \mathcal{C}(F^T)$，从而 $\dim \mathcal{C}(A^T) \le \dim \mathcal{C}(F^T) \le c = \dim \mathcal{C}(A)$。将此普遍不等式应用于 $A^T$，得 $\dim \mathcal{C}(A) = \dim \mathcal{C}((A^T)^T) \le \dim \mathcal{C}(A^T)$。两不等式合并即得 $\dim \mathcal{C}(A^T) = \dim \mathcal{C}(A)$！
>
> **第二部分：证明秩-零化度定理 $\dim \mathcal{C}(A) + \dim \mathcal{N}(A) = n$**。
> *(给出普适于第 4 章抽象线性映射的基扩充证法！)*
> 设 $k = \dim \mathcal{N}(A)$，取 $\mathcal{N}(A)$ 的一组基 $\{v_1, \dots, v_k\}$（若 $k = 0$ 取空集）。由推论 3.2.6(2)（基扩充定理），将其扩充为 $\mathbb{R}^n$ 的一组基 $\{v_1, \dots, v_k, w_1, \dots, w_{n-k}\}$。断言 $\{A w_1, \dots, A w_{n-k}\}$ 是 $\mathcal{C}(A)$ 的一组基：
> * **张成 $\mathcal{C}(A)$**：任取 $b = Ax \in \mathcal{C}(A)$，将 $x$ 在该基下展开为 $x = \sum_{i=1}^k \alpha_i v_i + \sum_{j=1}^{n-k} \beta_j w_j$。因 $A v_i = \mathbf{0}$，得 $b = Ax = \sum_{j=1}^{n-k} \beta_j (A w_j) \in \operatorname{span}\{A w_1, \dots, A w_{n-k}\}$。
> * **线性无关**：若 $\sum_{j=1}^{n-k} \beta_j (A w_j) = \mathbf{0}$，即 $A\!\left(\sum_{j=1}^{n-k} \beta_j w_j\right) = \mathbf{0}$，则 $\sum_{j=1}^{n-k} \beta_j w_j \in \mathcal{N}(A) = \operatorname{span}\{v_1, \dots, v_k\}$。从而存在 $\alpha_1, \dots, \alpha_k$ 使得
>
> $$
> \sum_{j=1}^{n-k} \beta_j w_j - \sum_{i=1}^k \alpha_i v_i = \mathbf{0}.
> $$
>
>   因 $\{v_1, \dots, v_k, w_1, \dots, w_{n-k}\}$ 是 $\mathbb{R}^n$ 的基（线性无关），必有全部 $\beta_j = 0$（及 $\alpha_i = 0$）！
>
> 故 $\dim \mathcal{C}(A) = n - k = n - \dim \mathcal{N}(A)$，即 $\operatorname{rank}(A) + \dim \mathcal{N}(A) = n$！将此式应用于 $A^T \in \mathbb{R}^{n \times m}$ 并利用 $\operatorname{rank}(A^T) = \operatorname{rank}(A) = r$，立得 $\dim \mathcal{N}(A^T) = m - r$。 $\blacksquare$

---

### 4.2 线性代数基本定理（第二部分）：正交补定理、双射结构与 Fredholm 择一定理

算清了四个基本子空间的维数之后，更深邃的几何奇迹降临了：它们在 $\mathbb{R}^n$ 和 $\mathbb{R}^m$ 里并不是歪斜相交的，而是**严格垂直（互为正交补）**！

> [!abstract] 定理 3.3.3（正交补定理、行空间双射与 Fredholm 择一定理）
> 设 $A \in \mathbb{R}^{m \times n}$ 是任意实矩阵，则：
> 1. **（两对正交补与正交直和）**
>
> $$
> \mathcal{N}(A) = \mathcal{C}(A^T)^\perp, \qquad \mathcal{N}(A^T) = \mathcal{C}(A)^\perp,
> $$
>
>    且反向亦成立：$\mathcal{C}(A^T) = \mathcal{N}(A)^\perp$、$\mathcal{C}(A) = \mathcal{N}(A^T)^\perp$。从而输入与输出空间分别有正交直和分解：
>
> $$
> \mathbb{R}^n = \mathcal{C}(A^T) \oplus \mathcal{N}(A), \qquad \mathbb{R}^m = \mathcal{C}(A) \oplus \mathcal{N}(A^T).
> $$
>
> 2. **（行空间到列空间的同构双射与极小范数解）** 将线性映射 $x \mapsto Ax$ 限制在行空间上，得到 $A|_{\mathcal{C}(A^T)} : \mathcal{C}(A^T) \to \mathcal{C}(A)$，它是**一一且满射的双射（Bijection）**！对每个 $b \in \mathcal{C}(A)$，方程 $Ax = b$ 在行空间中存在**唯一解 $x_r \in \mathcal{C}(A^T)$**，且 $x_r$ 在所有满足 $Ax = b$ 的解中具有**严格最小的欧氏 2-范数** $\|x_r\|_2$！
> 3. **（Fredholm 择一定理 / Fredholm Alternative）** 对给定的 $A \in \mathbb{R}^{m \times n}$ 与 $b \in \mathbb{R}^m$，以下两套系统**有且仅有一套有解**：
>    * **(I)** 存在 $x \in \mathbb{R}^n$ 使得 $Ax = b$；
>    * **(II)** 存在 $y \in \mathbb{R}^m$ 使得 $A^T y = \mathbf{0}$ 且 $y^T b \ne 0$（不可行证书！）。

> [!tip] 草稿思维（Scratchwork：为什么正交补只有一行、却威力无穷？）
> * **为什么 $\mathcal{N}(A) = \mathcal{C}(A^T)^\perp$ 只有一行？**
>   写开 $Ax = \mathbf{0}$：它的第 $i$ 个分量正是（$A$ 的第 $i$ 行）$\cdot x = 0$！所以 $x \in \mathcal{N}(A) \iff x$ 与 $A$ 的每一行都垂直 $\iff x$ 与行空间 $\mathcal{C}(A^T)$ 里的一切向量（各行的线性组合 $A^T y$）都垂直！用代数一行验算：$(A^T y)^T x = y^T (Ax) = 0$！
> * **为什么直和立刻封盘？**
>   因为 $\mathcal{C}(A^T) \perp \mathcal{N}(A)$，它们的交集必为 $\{\mathbf{0}\}$；而刚刚证完的定理 3.3.2 告诉我们 $\dim \mathcal{C}(A^T) + \dim \mathcal{N}(A) = r + (n - r) = n = \dim \mathbb{R}^n$！套用 [[la-ch03-s02-independence-span-and-basis|Grassmann 维数公式]]，立刻锁定 $\dim(\mathcal{C}(A^T) + \mathcal{N}(A)) = n$，所以 $\mathcal{C}(A^T) \oplus \mathcal{N}(A) = \mathbb{R}^n$！
> * **为什么行空间里的解 $x_r$ 范数最小？**
>   任何其他解都形如 $x = x_r + x_n$（$x_n \in \mathcal{N}(A)$）。因为 $x_r \perp x_n$，**勾股定理**直接拍板：
>
> $$
> \|x\|_2^2 = \|x_r + x_n\|_2^2 = \|x_r\|_2^2 + \|x_n\|_2^2 \ge \|x_r\|_2^2!
> $$
>
>   只要 $x_n \ne \mathbf{0}$，严格大于！这正是 [[la-ch09-s02-pseudoinverse-and-polar-decomposition|Moore-Penrose 广义逆 $A^+ b$]] 的全部几何灵魂！

> [!example]- 正式证明（点击展开自测）
> **证明第 1 部分（正交补与正交直和）**：
> * 先证 $\mathcal{N}(A) = \mathcal{C}(A^T)^\perp$：
>   * 若 $x \in \mathcal{N}(A)$，则 $Ax = \mathbf{0}$。对任意行空间向量 $w = A^T y \in \mathcal{C}(A^T)$（$y \in \mathbb{R}^m$），有 $w^T x = (A^T y)^T x = y^T (Ax) = y^T \mathbf{0} = 0$，故 $x \in \mathcal{C}(A^T)^\perp$。
>   * 反之，若 $x \in \mathcal{C}(A^T)^\perp$，则对一切 $y \in \mathbb{R}^m$ 有 $0 = (A^T y)^T x = y^T (Ax)$。特别取 $y = Ax \in \mathbb{R}^m$，得 $\|Ax\|_2^2 = (Ax)^T (Ax) = 0 \implies Ax = \mathbf{0}$，即 $x \in \mathcal{N}(A)$！
>   故 $\mathcal{N}(A) = \mathcal{C}(A^T)^\perp$。将 $A$ 替换为 $A^T$，立得 $\mathcal{N}(A^T) = \mathcal{C}(A)^\perp$。
> * 再证直和 $\mathbb{R}^n = \mathcal{C}(A^T) \oplus \mathcal{N}(A)$ 及双向正交补 $\mathcal{C}(A^T) = \mathcal{N}(A)^\perp$：
>   因 $\mathcal{N}(A) = \mathcal{C}(A^T)^\perp$，若 $z \in \mathcal{C}(A^T) \cap \mathcal{N}(A)$，则 $z^T z = \|z\|_2^2 = 0 \implies z = \mathbf{0}$，故 $\mathcal{C}(A^T) \cap \mathcal{N}(A) = \{\mathbf{0}\}$。由 Grassmann 维数公式与定理 3.3.2：
>
> $$
> \dim\bigl(\mathcal{C}(A^T) + \mathcal{N}(A)\bigr) = \dim \mathcal{C}(A^T) + \dim \mathcal{N}(A) - 0 = r + (n - r) = n = \dim \mathbb{R}^n.
> $$
>
>   由推论 3.2.6(4)（子空间维数相等即全等），得 $\mathbb{R}^n = \mathcal{C}(A^T) \oplus \mathcal{N}(A)$。
>   最后验证 $\mathcal{C}(A^T) = \mathcal{N}(A)^\perp$：显然 $\mathcal{C}(A^T) \subseteq \mathcal{N}(A)^\perp$。任取 $v \in \mathcal{N}(A)^\perp$，按直和写 $v = v_r + v_n$（$v_r \in \mathcal{C}(A^T), \; v_n \in \mathcal{N}(A)$）。两边与 $v_n$ 做点积：$0 = v^T v_n = v_r^T v_n + v_n^T v_n = 0 + \|v_n\|_2^2 \implies v_n = \mathbf{0}$，故 $v = v_r \in \mathcal{C}(A^T)$！同理得 $\mathbb{R}^m = \mathcal{C}(A) \oplus \mathcal{N}(A^T)$ 及 $\mathcal{C}(A) = \mathcal{N}(A^T)^\perp$。
>
> **证明第 2 部分（行空间到列空间的双射与极小范数解）**：
> * **满射**：任取 $b \in \mathcal{C}(A)$，存在 $x \in \mathbb{R}^n$ 使 $Ax = b$。将 $x$ 正交拆分为 $x = x_r + x_n$（$x_r \in \mathcal{C}(A^T), \; x_n \in \mathcal{N}(A)$），则 $A x_r = A(x_r + x_n) = Ax = b$。故限制映射满射！
> * **单射**：若 $x_r, x'_r \in \mathcal{C}(A^T)$ 满足 $A x_r = A x'_r$，则 $x_r - x'_r \in \mathcal{C}(A^T) \cap \mathcal{N}(A) = \{\mathbf{0}\}$，故 $x_r = x'_r$。从而 $A|_{\mathcal{C}(A^T)} : \mathcal{C}(A^T) \to \mathcal{C}(A)$ 为严格双射！
> * **严格极小范数**：对任意满足 $Ax = b$ 的解 $x$，令 $x_n = x - x_r \in \mathcal{N}(A)$。因 $x_r \perp x_n$，由勾股定理得 $\|x\|_2^2 = \|x_r\|_2^2 + \|x_n\|_2^2 \ge \|x_r\|_2^2$，且等号成立当且仅当 $x_n = \mathbf{0}$（即 $x = x_r$）。
>
> **证明第 3 部分（Fredholm 择一定理）**：
> * **互斥性（不可能同时成立）**：若 (I) 与 (II) 同时成立，则 $y^T b = y^T (Ax) = (A^T y)^T x = \mathbf{0}^T x = 0$，与 $y^T b \ne 0$ 矛盾！
> * **穷尽性（必有一成立）**：若 (I) 不成立，即 $b \notin \mathcal{C}(A)$。由第 1 部分知 $\mathcal{C}(A) = \mathcal{N}(A^T)^\perp$，故 $b \notin \mathcal{N}(A^T)^\perp$——按正交补定义，这恰意味着存在 $y \in \mathcal{N}(A^T)$（即 $A^T y = \mathbf{0}$）使得 $y^T b \ne 0$，即 (II) 成立！ $\blacksquare$

> [!important] 跨书桥梁：Fredholm 择一定理 $\longrightarrow$ 优化界的 Farkas 引理！
> 请细细品味 Fredholm 择一定理的哲学味：当一个线性方程组 $Ax = b$ **无解**时，你不必把全宇宙的 $x \in \mathbb{R}^n$ 穷举一遍来向老板证明“真解不出来”——你只需要掏出一个**左零空间向量 $y \in \mathcal{N}(A^T)$**，让老板当场算两步乘法：$y^T A = \mathbf{0}^T$ 且 $y^T b \ne 0$，矛盾铁证如山，一秒盖棺定论！
>
> 在《连续优化》[[co-ch04-s03-farkas-lemma-and-zero-sum-games|第 4.3 节：Farkas 引理与零和博弈]] 中，我们把方程组加上非负限制 $Ax = b, \; x \ge 0$：此时列空间 $\mathcal{C}(A)$ 收缩为凸锥 $\{Ax : x \ge 0\}$，而不可行证书也相应升级为 $A^T y \ge 0, \; y^T b < 0$（[[ma-ch14-s01-convex-sets-and-separating-hyperplane|超平面分离定理]]！）。可以说，**Fredholm 择一定理是 Farkas 引理的线性子空间原型**！

---

### 4.3 完整 $3 \times 4$ 手算示范：一步不漏读出全部四个基本子空间

为了把定理变成肌肉记忆，让我们亲手解剖下面这个 $3 \times 4$ 矩阵：

$$
A = \begin{pmatrix} 1 & 2 & 1 & 3 \\ 2 & 4 & 3 & 8 \\ 1 & 2 & 2 & 5 \end{pmatrix}.
$$

**步骤 1：对增广矩阵 $[A \mid I_3]$ 同步做初等行变换，一次性拿到 $R$ 与变换阵 $E$（$EA = R$）！**

$$
\left[\begin{array}{cccc|ccc}
1 & 2 & 1 & 3 & 1 & 0 & 0 \\
2 & 4 & 3 & 8 & 0 & 1 & 0 \\
1 & 2 & 2 & 5 & 0 & 0 & 1
\end{array}\right]
\xrightarrow{\substack{R_2 \leftarrow R_2 - 2R_1 \\ R_3 \leftarrow R_3 - R_1}}
\left[\begin{array}{cccc|ccc}
1 & 2 & 1 & 3 & 1 & 0 & 0 \\
0 & 0 & 1 & 2 & -2 & 1 & 0 \\
0 & 0 & 1 & 2 & -1 & 0 & 1
\end{array}\right]
\xrightarrow{\substack{R_3 \leftarrow R_3 - R_2 \\ R_1 \leftarrow R_1 - R_2}}
\left[\begin{array}{cccc|ccc}
\mathbf{1} & 2 & 0 & 1 & 3 & -1 & 0 \\
0 & 0 & \mathbf{1} & 2 & -2 & 1 & 0 \\
0 & 0 & 0 & 0 & 1 & -1 & 1
\end{array}\right] = [R \mid E].
$$

**步骤 2：直接从 $R$、原矩阵 $A$ 与 $E$ 读取全部四个基本子空间的基与维数**（主元在第 $1, 3$ 列，自由变量为 $x_2, x_4$，故 $r = 2, \; m = 3, \; n = 4$）：

1. **行空间 $\mathcal{C}(A^T) \subseteq \mathbb{R}^4$（$\dim = r = 2$）**：取 $R$ 的前 2 个非零行（转置为列向量）：

$$
r_1 = \begin{pmatrix} 1 \\ 2 \\ 0 \\ 1 \end{pmatrix}, \qquad r_2 = \begin{pmatrix} 0 \\ 0 \\ 1 \\ 2 \end{pmatrix}.
$$

2. **零空间 $\mathcal{N}(A) \subseteq \mathbb{R}^4$（$\dim = n - r = 2$）**：由 $Rx = \mathbf{0}$ 得 $x_1 = -2x_2 - x_4$、$x_3 = -2x_4$，分别令 $(x_2, x_4) = (1, 0)$ 和 $(0, 1)$ 得 2 个特解：

$$
n_1 = \begin{pmatrix} -2 \\ 1 \\ 0 \\ 0 \end{pmatrix}, \qquad n_2 = \begin{pmatrix} -1 \\ 0 \\ -2 \\ 1 \end{pmatrix}.
$$

   *(即时正交心算：$r_1^T n_1 = -2 + 2 = 0$，$r_1^T n_2 = -1 + 1 = 0$，$r_2^T n_1 = 0$，$r_2^T n_2 = -2 + 2 = 0$——$\mathcal{C}(A^T) \perp \mathcal{N}(A)$ 全中！)*

3. **列空间 $\mathcal{C}(A) \subseteq \mathbb{R}^3$（$\dim = r = 2$）**：取**原矩阵 $A$** 的第 $1, 3$ 主元列（**切忌取 $R$ 的列！**）：

$$
c_1 = \begin{pmatrix} 1 \\ 2 \\ 1 \end{pmatrix}, \qquad c_2 = \begin{pmatrix} 1 \\ 3 \\ 2 \end{pmatrix}.
$$

4. **左零空间 $\mathcal{N}(A^T) \subseteq \mathbb{R}^3$（$\dim = m - r = 1$）**：读 $E$ 中对应 $R$ 底部全零行（第 3 行）的那一行：$1 \cdot (\text{row}_1) - 1 \cdot (\text{row}_2) + 1 \cdot (\text{row}_3) = \mathbf{0}^T$，故基向量为：

$$
y_1 = \begin{pmatrix} 1 \\ -1 \\ 1 \end{pmatrix}.
$$

   *(即时正交心算：$y_1^T c_1 = 1 - 2 + 1 = 0$，$y_1^T c_2 = 1 - 3 + 2 = 0$——$\mathcal{N}(A^T) \perp \mathcal{C}(A)$ 全中！同时立得方程 $Ax = b$ 有解的充要条件恰好是 $b_1 - b_2 + b_3 = 0$！如果取 $b = (1, 0, 0)^T$，立刻有 $y_1^T b = 1 \ne 0$，一秒判死刑无解！)*

---

## 5. 现实应用与计算建模：Python 提取任意矩阵四子空间标准正交基与双射还原

手算时我们用 RREF，但在数值计算世界（参见 [[la-ch02-s04-numerical-pivoting-and-stability|第 2.4 节]] 与 [[la-ch03-s02-independence-span-and-basis|第 3.2 节]]），直接做 RREF 在浮点噪声面前容易丧失正交性甚至误判零行。工程上最可靠、一步到位的武器是 **完整奇异值分解 `np.linalg.svd(A, full_matrices=True)`**（衔接 [[la-ch09-s01-svd-and-eckart-young|第 9.1 节]]）！

下面代码实现了通用的 `four_subspaces_svd(A)` 函数，并在刚才手算的 $3 \times 4$ 矩阵以及一个随机生成的 $5 \times 7$ 秩 3 矩阵上完成 4 项高精度检验：
1. 自动提取四个基本子空间的**标准正交基**，验证两对正交补内积误差 $< 10^{-15}$；
2. 对任意输入向量 $x$ 做唯一正交分解 $x = x_r + x_n$，验证勾股定理与 $Ax = A x_r$；
3. **验证行空间 $\to$ 列空间的完美双射**：仅凭输出 $b = Ax$，直接通过 $x_{r,\text{rec}} = V_r \Sigma_r^{-1} U_r^T b$ 精准逆还原出极小范数行空间解 $x_r$（误差 $\sim 10^{-15}$！）；
4. 用单位左零空间证书 $y \in \mathcal{N}(A^T)$ 现场检验 Fredholm 择一定理！

```python
import numpy as np


def four_subspaces_svd(A, tol=None):
    """利用完整 SVD 提取任意 m x n 矩阵四个基本子空间的标准正交基。"""
    U, s, Vt = np.linalg.svd(A, full_matrices=True)
    if tol is None:
        tol = max(A.shape) * np.finfo(float).eps * (s[0] if len(s) > 0 else 1.0)
    r = int(np.sum(s > tol))
    Q_col = U[:, :r]          # 列空间 C(A) 标准正交基 (m x r)
    Q_left_null = U[:, r:]    # 左零空间 N(A^T) 标准正交基 (m x (m-r))
    Q_row = Vt[:r, :].T       # 行空间 C(A^T) 标准正交基 (n x r)
    Q_null = Vt[r:, :].T      # 零空间 N(A) 标准正交基 (n x (n-r))
    return r, s[:r], Q_col, Q_left_null, Q_row, Q_null


# =========================================================
# 实验 1：手算示范矩阵 A (3 x 4, rank = 2) —— 四大子空间与正交性检验
# =========================================================
A = np.array([
    [1.0, 2.0, 1.0, 3.0],
    [2.0, 4.0, 3.0, 8.0],
    [1.0, 2.0, 2.0, 5.0],
])
m, n = A.shape
r, sr, Q_col, Q_lnull, Q_row, Q_null = four_subspaces_svd(A)

print("=== 实验 1：3x4 示范矩阵四个基本子空间标准正交基与正交补校验 ===")
print(f"矩阵维度: {m}x{n}, 秩 r = {r}")
print(f"维数核验: dim C(A)={Q_col.shape[1]}, dim N(A^T)={Q_lnull.shape[1]} (和={m}); "
      f"dim C(A^T)={Q_row.shape[1]}, dim N(A)={Q_null.shape[1]} (和={n})")
print(f"正交性 ||Q_row^T Q_null||_F    = {np.linalg.norm(Q_row.T @ Q_null):.2e}")
print(f"正交性 ||Q_col^T Q_lnull||_F   = {np.linalg.norm(Q_col.T @ Q_lnull):.2e}")
print(f"零空间校验 ||A Q_null||_F      = {np.linalg.norm(A @ Q_null):.2e}")
print(f"左零空间校验 ||A^T Q_lnull||_F = {np.linalg.norm(A.T @ Q_lnull):.2e}")

# =========================================================
# 实验 2：唯一正交分解 x = x_row + x_null 与行空间 -> 列空间双射还原
# =========================================================
x = np.array([3.0, -1.0, 2.0, 4.0])
x_row = Q_row @ (Q_row.T @ x)
x_null = Q_null @ (Q_null.T @ x)
b = A @ x

# 仅从输出 b = Ax 逆推回行空间中的唯一解 x_row_rec (即 A 在行空间上的逆映射!)
x_row_rec = Q_row @ ((Q_col.T @ b) / sr)

print("\n=== 实验 2：正交分解 x = x_row + x_null 与行空间双射逆还原 ===")
print(f"原向量 x       = {x}")
print(f"行空间分量 x_r = {np.round(x_row, 6)}  (||x_r||_2 = {np.linalg.norm(x_row):.6f})")
print(f"零空间分量 x_n = {np.round(x_null, 6)}  (||x_n||_2 = {np.linalg.norm(x_null):.6f})")
print(f"重构残差 ||x - (x_r + x_n)||_2 = {np.linalg.norm(x - (x_row + x_null)):.2e}")
print(f"正交内积 |x_r^T x_n|           = {abs(x_row @ x_null):.2e}")
print(f"勾股定理校验 ||x_r||^2+||x_n||^2 - ||x||^2 = {np.linalg.norm(x_row)**2 + np.linalg.norm(x_null)**2 - np.linalg.norm(x)**2:.2e}")
print(f"映射等价 ||A x - A x_r||_2     = {np.linalg.norm(b - A @ x_row):.2e}")
print(f"双射逆还原误差 ||x_r_rec - x_r||_2 = {np.linalg.norm(x_row_rec - x_row):.2e}  (极小范数唯一解!)")

# =========================================================
# 实验 3：Fredholm 择一定理 —— 可解 vs 不可解证书 y ∈ N(A^T)
# =========================================================
b_ok = b.copy()
b_bad = np.array([1.0, 0.0, 0.0])
y_cert = Q_lnull[:, 0]  # 单位左零空间证书（平行于手算的 (1, -1, 1)^T / sqrt(3)）

print("\n=== 实验 3：Fredholm 择一定理检验 ===")
print(f"左零空间单位证书 y = {np.round(y_cert, 6)}  (||A^T y||_2 = {np.linalg.norm(A.T @ y_cert):.2e})")
print(f"相容向量 b_ok  = {b_ok}: y^T b_ok  = {y_cert @ b_ok:.2e}  => 落在 C(A) 中，方程有解!")
print(f"矛盾向量 b_bad = {b_bad}: y^T b_bad = {y_cert @ b_bad:+.6f} != 0 => 证书敲定 Ax = b_bad 无解!")

# =========================================================
# 实验 4：随机 5x7 秩 3 矩阵的泛化检验
# =========================================================
rng = np.random.default_rng(42)
M_big = rng.standard_normal((5, 3)) @ rng.standard_normal((3, 7))
rb, srb, Qc, Ql, Qr, Qn = four_subspaces_svd(M_big)
x_big = rng.standard_normal(7)
xr_big = Qr @ (Qr.T @ x_big)
xr_big_rec = Qr @ ((Qc.T @ (M_big @ x_big)) / srb)

print("\n=== 实验 4：随机 5x7 秩 3 矩阵泛化校验 ===")
print(f"测得秩 r = {rb} | 四子空间维数 = ({Qc.shape[1]}, {Ql.shape[1]}, {Qr.shape[1]}, {Qn.shape[1]})")
print(f"双正交补最大残差 = {max(np.linalg.norm(Qr.T @ Qn), np.linalg.norm(Qc.T @ Ql)):.2e}")
print(f"行空间双射还原误差 ||x_r_rec - x_r||_2 = {np.linalg.norm(xr_big_rec - xr_big):.2e}")
```

**实测输出解读**：
```text
=== 实验 1：3x4 示范矩阵四个基本子空间标准正交基与正交补校验 ===
矩阵维度: 3x4, 秩 r = 2
维数核验: dim C(A)=2, dim N(A^T)=1 (和=3); dim C(A^T)=2, dim N(A)=2 (和=4)
正交性 ||Q_row^T Q_null||_F    = 3.61e-16
正交性 ||Q_col^T Q_lnull||_F   = 3.51e-16
零空间校验 ||A Q_null||_F      = 7.33e-16
左零空间校验 ||A^T Q_lnull||_F = 2.69e-15

=== 实验 2：正交分解 x = x_row + x_null 与行空间双射逆还原 ===
原向量 x       = [ 3. -1.  2.  4.]
行空间分量 x_r = [0.192308 0.384615 1.923077 4.038462]  (||x_r||_2 = 4.493585)
零空间分量 x_n = [ 2.807692 -1.384615  0.076923 -0.038462]  (||x_n||_2 = 3.131724)
重构残差 ||x - (x_r + x_n)||_2 = 2.43e-15
正交内积 |x_r^T x_n|           = 4.44e-15
勾股定理校验 ||x_r||^2+||x_n||^2 - ||x||^2 = 1.07e-14
映射等价 ||A x - A x_r||_2     = 1.02e-14
双射逆还原误差 ||x_r_rec - x_r||_2 = 6.85e-15  (极小范数唯一解!)

=== 实验 3：Fredholm 择一定理检验 ===
左零空间单位证书 y = [ 0.57735 -0.57735  0.57735]  (||A^T y||_2 = 2.69e-15)
相容向量 b_ok  = [15. 40. 25.]: y^T b_ok  = 1.24e-14  => 落在 C(A) 中，方程有解!
矛盾向量 b_bad = [1. 0. 0.]: y^T b_bad = +0.577350 != 0 => 证书敲定 Ax = b_bad 无解!

=== 实验 4：随机 5x7 秩 3 矩阵泛化校验 ===
测得秩 r = 3 | 四子空间维数 = (3, 2, 3, 4)
双正交补最大残差 = 1.88e-16
行空间双射还原误差 ||x_r_rec - x_r||_2 = 7.29e-16
```

> [!important] 实测结果背后的核心洞察
> 1. **机器精度级正交分解**：两对正交补的内积 Frobenius 范数低至 `3.61e-16` 与 `3.51e-16`（随机 $5 \times 7$ 矩阵低至 `1.88e-16`），连带输入 $x = (3, -1, 2, 4)^T$（长度 $\sqrt{30} \approx 5.477$）被精准劈成行空间极小范数分量 $\|x_r\|_2 = 4.4936$ 与零空间静默分量 $\|x_n\|_2 = 3.1317$，且 $4.493585^2 + 3.131724^2 = 30.000000$ 精准吻合勾股定理！
> 2. **双射逆还原与广义逆的血缘**：尽管矩阵 $A$ 根本不可逆（它甚至是 $3 \times 4$ 的长方形欠定矩阵！），但只要把视野锁定在**行空间 $\to$ 列空间**，公式 `Q_row @ ((Q_col.T @ b) / sr)` 就能以 `6.85e-15` 的惊人精度，把行空间里唯一那根极小范数解 $x_r$ 原封不动还原出来——记下这行公式，它就是第 9.2 节 **Moore-Penrose 伪逆 $A^+ = V_r \Sigma_r^{-1} U_r^T$** 的真身！
> 3. **与手算严丝合缝**：实验 3 中 SVD 自动吐出的左零空间单位基 `y = [0.57735, -0.57735, 0.57735]`，正是我们 4.3 节手算向量 $(1, -1, 1)^T$ 除以长度 $\sqrt{3} \approx 1.73205$ 后的精确单位化结果！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（秩-1 外积阵与瘦矩阵的四子空间全景）** 写出下列两个矩阵的全部四个基本子空间的基与维数，并验证两对正交补关系：
   * (a) 秩一外积矩阵 $A = u v^T = \begin{pmatrix} 1 \\ 2 \\ -1 \end{pmatrix} \begin{pmatrix} 3 & -1 & 2 & 1 \end{pmatrix} \in \mathbb{R}^{3 \times 4}$；
   * (b) $B = \begin{pmatrix} 1 & 2 & 0 \\ 2 & 4 & 1 \\ -1 & -2 & 1 \\ 0 & 0 & 2 \end{pmatrix} \in \mathbb{R}^{4 \times 3}$。
   > [!tip]- 思路提示
   > (a) 根本无需消元！$\mathcal{C}(A) = \operatorname{span}\{u\}$（1 维），$\mathcal{C}(A^T) = \operatorname{span}\{v\}$（1 维），$\mathcal{N}(A) = \{v\}^\perp$（3 维），$\mathcal{N}(A^T) = \{u\}^\perp$（2 维）！

2. **（四子空间高频概念辨析 True / False）** 判断下列命题真假，若假请给最简反例：
   * (a) 是否存在一个 $3 \times 5$ 实矩阵，其零空间维数 $\dim \mathcal{N}(A) = 1$？
   * (b) 若方阵 $A \in \mathbb{R}^{n \times n}$ 满足 $A^2 = O$，则必有 $\mathcal{C}(A) \subseteq \mathcal{N}(A)$，且 $\operatorname{rank}(A) \le n / 2$！
   * (c) 对任意实方阵 $A$，列空间 $\mathcal{C}(A)$ 与零空间 $\mathcal{N}(A)$ 一定互相正交。
   * (d) 若两矩阵 $A, B \in \mathbb{R}^{m \times n}$ 行等价（$B = EA$），则它们必具有完全相同的左零空间。
   > [!tip]- 思路提示
   > * (a) **假**！因为 $\operatorname{rank}(A) \le \min(3, 5) = 3$，故 $\dim \mathcal{N}(A) = 5 - \operatorname{rank}(A) \ge 2$；
   > * (b) **真**！$A(Ax) = \mathbf{0} \implies \mathcal{C}(A) \subseteq \mathcal{N}(A) \implies r \le n - r \implies r \le n/2$；
   > * (c) **假**！垂直于 $\mathcal{N}(A)$ 的是**行空间** $\mathcal{C}(A^T)$ 而不是列空间！反例：$A = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}$，$\mathcal{C}(A) = \mathcal{N}(A) = \operatorname{span}\{e_1\}$ 甚至完全重合！
   > * (d) **假**！$y^T B = \mathbf{0}^T \iff (E^T y)^T A = \mathbf{0}^T$，左零空间变了（除非 $E$ 恰好保持它不变）。

### B. 严格证明

3. **（矩阵乘积与和的秩不等式）** 设矩阵尺寸匹配，严格证明：
   * (a) **（乘积降秩）** $\operatorname{rank}(AB) \le \min\bigl(\operatorname{rank}(A), \; \operatorname{rank}(B)\bigr)$；
   * (b) **（秩的次可加性）** $\operatorname{rank}(A + B) \le \operatorname{rank}(A) + \operatorname{rank}(B)$。
   > [!tip]- 思路提示
   > (a) $\mathcal{C}(AB) \subseteq \mathcal{C}(A) \implies \operatorname{rank}(AB) \le \operatorname{rank}(A)$；同时 $\mathcal{C}((AB)^T) = \mathcal{C}(B^T A^T) \subseteq \mathcal{C}(B^T) \implies \operatorname{rank}(AB) \le \operatorname{rank}(B)$！
   > (b) 注意 $\mathcal{C}(A + B) \subseteq \mathcal{C}(A) + \mathcal{C}(B)$，再套用 Grassmann 维数公式 $\dim(\mathcal{C}(A) + \mathcal{C}(B)) \le \dim \mathcal{C}(A) + \dim \mathcal{C}(B)$！

4. **（Gram 矩阵保秩神定理——最小二乘与 SVD 的地基！）** 设 $A \in \mathbb{R}^{m \times n}$ 是任意**实**矩阵。
   * (a) 证明：$\mathcal{N}(A^T A) = \mathcal{N}(A)$；
   * (b) 由此利用秩-零化度定理证明：$\operatorname{rank}(A^T A) = \operatorname{rank}(A) = \operatorname{rank}(A A^T)$；
   * (c) **复数陷阱警示**：如果把实矩阵换成**复矩阵** $A \in \mathbb{C}^{m \times n}$ 而仍只用普通转置 $A^T$（不取共轭转置 $A^H = \overline{A}^T$），举一个 $2 \times 1$ 复矩阵反例说明 $\operatorname{rank}(A^T A) = \operatorname{rank}(A)$ 会瞬间失效！
   > [!tip]- 思路提示
   > (a) $Ax = \mathbf{0} \implies A^T A x = \mathbf{0}$ 显然；反向只需左乘 $x^T$：$A^T A x = \mathbf{0} \implies x^T A^T A x = \|Ax\|_2^2 = 0 \implies Ax = \mathbf{0}$！
   > (c) 取 $A = \begin{pmatrix} 1 \\ i \end{pmatrix} \in \mathbb{C}^{2 \times 1}$，$\operatorname{rank}(A) = 1$，但 $A^T A = 1^2 + i^2 = 0$，秩跌成 $0$！（所以复空间必须用共轭转置 $A^H A$！）

5. **（秩的等价刻画：最小秩一分解层数）** 结合 [[la-ch01-s03-matrix-multiplication-four-views|第 1.3 节]] 矩阵乘法的外积视角，证明：非零矩阵 $A \in \mathbb{R}^{m \times n}$ 的秩等于 $r$，**当且仅当** $r$ 是能把 $A$ 写成若干秩一矩阵之和 $A = \sum_{k=1}^r u_k v_k^T$ 的**最小正整数**！
   > [!tip]- 思路提示
   > 上界：将 $A = CF$（$C \in \mathbb{R}^{m \times r}, \; F \in \mathbb{R}^{r \times n}$）按列行外积展开即得 $r$ 个秩一矩阵之和；下界：对任意 $s$ 项和 $A = \sum_{k=1}^s u_k v_k^T$ 反复套用第 3(b) 题次可加性得 $r = \operatorname{rank}(A) \le \sum_{k=1}^s 1 = s$！

### C. Python 建模实验

6. **预告最小二乘法：当观测值 $b$ 带着噪声掉出列空间 $\mathcal{C}(A)$ 时！**
   * 取本节示范矩阵 $A$ 与真输入 $x_{\text{true}} = (1, 0, 2, 0)^T$，构造带测量噪声的观测向量 $b_{\text{noisy}} = A x_{\text{true}} + 0.3\, u_{\text{lnull}}$（其中 $u_{\text{lnull}} \in \mathcal{N}(A^T)$ 是单位左零空间向量）。
   * 写 Python 脚本把 $b_{\text{noisy}}$ 按正交直和 $\mathbb{R}^3 = \mathcal{C}(A) \oplus \mathcal{N}(A^T)$ 拆成 $b_{\text{noisy}} = b_{\text{col}} + b_{\text{lnull}}$；验证方程 $Ax = b_{\text{noisy}}$ 严格无解（Fredholm 证书非零），而将其正交投影到列空间后，$Ax = b_{\text{col}}$ 立即可解，并且算出的极小范数解竟然与 `np.linalg.lstsq(A, b_noisy, rcond=None)[0]` 完全吻合至 $10^{-15}$！（这就提前推开了 [[la-ch06-s02-least-squares-and-normal-equations|第 6.2 节：最小二乘法]] 的大门！）

---

## 下节预告

至此，四个基本子空间的纯数学殿堂已完美落成。但也许你心里还在嘀咕：“$\mathcal{N}(A)$、$\mathcal{C}(A)$、$\mathcal{N}(A^T)$、$\mathcal{C}(A^T)$ 在真实物理世界里到底对应什么活生生的现象？”

下一节 [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff|第 3.4 节：图关联矩阵与基尔霍夫定律]] 是 Gilbert Strang 教材里**最负盛名、拍案叫绝的压轴应用章**：我们把任意电路/电网/管网写进一张只有 $+1, -1, 0$ 的**图关联矩阵 $A$**，你会亲眼目睹——四个基本子空间瞬间化身为**连通分量、生成树、电路基尔霍夫电流定律（KCL）与电压定律（KVL）**，甚至顺手两行秒杀平面图**欧拉公式 $V - E + F = 2$**，直接引出称霸现代科学计算的**加权图拉普拉斯方程 $A^T C A x = f$**！
