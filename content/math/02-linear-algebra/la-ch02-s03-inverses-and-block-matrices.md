---
title: "2.3 逆矩阵、分块矩阵与舒尔补"
book: linear-algebra
part: "Part I"
chapter: "02"
section: "03"
type: section
mastery: todo
aliases:
  - "Matrix Inverse"
  - "Invertible Matrix Theorem"
  - "Gauss-Jordan Inversion"
  - "Block Matrix Inversion"
  - "Schur Complement"
  - "Sherman-Morrison-Woodbury"
  - "逆矩阵"
  - "可逆矩阵等价条件"
  - "分块求逆公式"
  - "舒尔补"
  - "Woodbury 矩阵求逆引理"
prerequisites:
  - "[[la-ch01-s03-matrix-multiplication-four-views]]"
  - "[[la-ch02-s01-gaussian-elimination-and-rref]]"
  - "[[la-ch02-s02-elementary-matrices-and-lu]]"
bridges:
  - "[[la-ch05-s01-determinant-as-signed-volume]]"
  - "[[la-ch08-s05-spectral-theorem-and-quadratic-forms]]"
  - "[[pr-ch04-s02-multivariate-gaussian-and-ellipsoids]]"
  - "[[co-ch07-s03-semidefinite-programming-and-lmi]]"
tags:
  - math/linear-algebra
  - math/inverses
  - math/block-matrices
  - math/schur-complement
updated: 2026-12-11
---

# 第 2 章 第 3 节：逆矩阵、Gauss-Jordan 算法、分块求逆与舒尔补（Inverses, Block Matrices & the Schur Complement）

> [!quote] Roger Horn & Fuzhen Zhang（*The Schur Complement and Its Applications*）
> “如果你把整个 20 世纪的线性代数、多元统计学与现代控制论放在一台 X 光机下扫描，你会反复看到同一块骨骼结构的影子——那就是**舒尔补（Schur Complement）** $S = D - C A^{-1} B$。”

---

## 1. 历史与现实引子：从凯莱的“倒数梦”到舒尔 1917 年的万能瑞士军刀

1858 年，凯莱（Arthur Cayley）刚发明矩阵乘法，立刻顺藤摸瓜提出了一个自然的问题：实数世界里，只要 $a \ne 0$ 就有倒数 $a^{-1}$ 能把方程 $ax = b$ 一步改写成 $x = a^{-1} b$；矩阵世界里，能不能也定义一个**逆矩阵（Inverse Matrix）** $A^{-1}$，让方程组 $Ax = b$ 写成漂亮的 $x = A^{-1} b$？

可以——但矩阵世界远比实数诡谲得多：
* 一个非零矩阵完全可能**不可逆**（比如所有列都塌陷在同一条直线上的矩阵，一旦把三维空间压扁成二维平面，信息就永久丢失，再也“倒带”不回去了！）；
* 即便方阵 $A$ 确实可逆，**在现代科学计算里，为了解 $Ax = b$ 去显式算出 $A^{-1}$ 却几乎是头号工程禁忌**！为什么？（我们在第 5 节亲手实测：显式求逆不仅慢 3 倍、精度更差，还会把原本只有 $0.6\%$ 非零元素的稀疏物理矩阵炸成 **$100\%$ 全稠密的内存灾难**！）

那么，如果解方程不用显式求逆，我们为什么还要如此郑重地研究逆矩阵与**分块求逆**？
答案藏在 **1917 年**德国代数学家**伊赛·舒尔（Issai Schur, 1875–1941）**一篇看似不起眼的论文《关于幂级数的注记》里。为了化简 $2 \times 2$ 分块矩阵的消元与求逆，舒尔对左下角整块子矩阵做了一次“宏观高斯消元”，结果在右下角剩下的块里蹦出了一个神秘表达式：

$$
S = D - C A^{-1} B.
$$

最初大家只当它是分块行列式的一个巧妙恒等式（直到 1968 年才由 Emilie Haynsworth 正式命名为**舒尔补 / Schur Complement**）。谁也没想到，一百年后的今天，这个公式竟成了跨越三大帝国的超级枢纽：
1. **线性代数与科学计算**：高斯消元每消去一列（或一块变量），剩下的子矩阵**逐字逐句就是舒尔补**；有限元工程里的“静力凝聚（Static Condensation）”和矩阵低秩更新（**Woodbury 公式**）全靠它！
2. **🎲 概率论与人工智能**：在 [[pr-ch04-s02-multivariate-gaussian-and-ellipsoids|多元高斯分布（Multivariate Gaussian）]]、**卡尔曼滤波（Kalman Filter）**与**高斯过程回归（Gaussian Processes）**中，观测到部分变量 $X_1$ 后，未观测变量 $X_2 \mid X_1$ 剩余的条件协方差矩阵**恰好就是舒尔补** $\Sigma_{22} - \Sigma_{21}\Sigma_{11}^{-1}\Sigma_{12}$！
3. **📈 凸优化与现代控制论**：在 [[co-ch07-s03-semidefinite-programming-and-lmi|半定规划（SDP）与线性矩阵不等式（LMI）]] 中，舒尔补把棘手的非线性二次矩阵约束 $B^T A^{-1} B \preceq D$ 瞬间转化成凸求解器最爱的线性矩阵不等式 $\begin{pmatrix} A & B \\ B^T & D \end{pmatrix} \succeq 0$！

---

## 2. 背景补给站：逆矩阵基本法则与分块矩阵规则

> [!info]- 背景补给（逆矩阵与分块运算速查）：阅读本节前确认这 4 条规则
> 1. **逆矩阵的定义（仅对方阵定义双边逆）**：设 $A \in \mathbb{R}^{n \times n}$。若存在方阵 $B \in \mathbb{R}^{n \times n}$ 使得
>
> $$
> AB = BA = I_n,
> $$
>
>    则称 $A$ **可逆（Invertible / Non-singular）**，称 $B$ 为 $A$ 的**逆矩阵**；否则称 $A$ **不可逆（Singular / 奇异）**。
> 2. **唯一性（2 行即证！）**：若 $B$ 与 $C$ 都是 $A$ 的逆矩阵，则利用乘法结合律立得
>
> $$
> B = B I_n = B(AC) = (BA)C = I_n C = C.
> $$
>
>    因此逆矩阵只要存在就**绝对唯一**，可无歧义地记作 $A^{-1}$！
> 3. **“穿脱鞋法则”（反序律）与转置法则**：
>    * 若 $A, B \in \mathbb{R}^{n \times n}$ 皆可逆，则 $AB$ 可逆，且 $(AB)^{-1} = B^{-1} A^{-1}$！（检验：$(AB)(B^{-1}A^{-1}) = A(BB^{-1})A^{-1} = A I_n A^{-1} = I_n$，反之亦然。）
>    * 若 $A$ 可逆，则 $(A^{-1})^{-1} = A$，且 $A^T$ 可逆并满足 $(A^T)^{-1} = (A^{-1})^T$（检验：$A^T (A^{-1})^T = (A^{-1} A)^T = I_n^T = I_n$！）。
> 4. **分块矩阵乘法与转置（回顾 [[la-ch01-s03-matrix-multiplication-four-views|第 1.3 节视角 ⑤]]）**：
>    将矩阵切成尺寸兼容的子块后，分块乘法规则与标量乘法形式相同（切记子块**不可交换顺序**！），而分块矩阵的转置不仅要把块的位置转置，还要把**每个子块内部也取转置**：
>
> $$
> \begin{pmatrix} A & B \\ C & D \end{pmatrix}^T = \begin{pmatrix} A^T & C^T \\ B^T & D^T \end{pmatrix}.
> $$

---

## 3. 直觉与核心定义：可逆矩阵等价刻画、Gauss-Jordan 与舒尔补

### 3.1 为什么对**方阵**而言，“单边逆”自动就是“双边逆”？

初学逆矩阵时，很多细心的读者都会心生疑问：定义要求同时检验 $AB = I_n$ **和** $BA = I_n$ 两个等式——可矩阵乘法不是不可交换吗？有没有可能存在两个方阵满足 $AB = I_n$，但反过来乘 $BA \ne I_n$？

> [!warning] 长方形矩阵里确实会“只在一边可逆”，但方阵绝不会！
> 对长方形矩阵，单边逆确实存在而不双向！例如：
>
> $$
> A = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \end{pmatrix} \in \mathbb{R}^{2 \times 3}, \qquad B = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix} \in \mathbb{R}^{3 \times 2}.
> $$
>
> 算一下：$AB = I_2$，但 $BA = \operatorname{diag}(1, 1, 0) \ne I_3$！
>
> **然而一旦 $A, B$ 都是 $n \times n$ 方阵，奇迹就发生了**：只要 $AB = I_n$ 成立，就**必然自动推出** $BA = I_n$！这构成了下面“可逆矩阵等价定理（第一弹）”最关键的逻辑枢纽。

---

### 3.2 Gauss-Jordan 消元求逆：把 $[A \mid I_n]$ 同步打磨成 $[I_n \mid A^{-1}]$

如果方阵 $A$ 可逆，怎么系统化地算出 $A^{-1}$？回忆 [[la-ch02-s02-elementary-matrices-and-lu|第 2.2 节]]：**一系列初等行变换等价于在左边乘以一个可逆矩阵 $E = E_k \cdots E_2 E_1$**。

现在把 $A$ 和单位矩阵 $I_n$ 并排拼成一个 $n \times 2n$ 的超级增广矩阵 $[A \mid I_n]$，对它不断做初等行变换（左乘 $E$），直到左半边变成单位矩阵 $I_n$：

$$
E \begin{bmatrix} A & I_n \end{bmatrix} = \begin{bmatrix} EA & E I_n \end{bmatrix} = \begin{bmatrix} I_n & E \end{bmatrix}.
$$

盯住左半边：$EA = I_n$！既然 $E$ 是 $A$ 的左逆，对 $n \times n$ 方阵而言它必然就是 $A$ 的双边逆 $E = A^{-1}$！于是右半边同步长出来的矩阵 $E I_n$ **一字不差就是 $A^{-1}$**！

**手算示范（例 2.3.1）**：用 Gauss-Jordan 消元求 $A = \begin{pmatrix} 1 & 2 & 0 \\ 2 & 5 & 1 \\ 0 & 1 & 2 \end{pmatrix}$ 的逆矩阵：
$$\begin{aligned}
\left[\begin{array}{ccc|ccc} 1 & 2 & 0 & 1 & 0 & 0 \\ 2 & 5 & 1 & 0 & 1 & 0 \\ 0 & 1 & 2 & 0 & 0 & 1 \end{array}\right]
&\xrightarrow{R_2 \leftarrow R_2 - 2R_1}
\left[\begin{array}{ccc|ccc} 1 & 2 & 0 & 1 & 0 & 0 \\ 0 & 1 & 1 & -2 & 1 & 0 \\ 0 & 1 & 2 & 0 & 0 & 1 \end{array}\right]
\xrightarrow{R_3 \leftarrow R_3 - R_2}
\left[\begin{array}{ccc|ccc} 1 & 2 & 0 & 1 & 0 & 0 \\ 0 & 1 & 1 & -2 & 1 & 0 \\ 0 & 0 & 1 & 2 & -1 & 1 \end{array}\right] \\
&\xrightarrow{R_2 \leftarrow R_2 - R_3}
\left[\begin{array}{ccc|ccc} 1 & 2 & 0 & 1 & 0 & 0 \\ 0 & 1 & 0 & -4 & 2 & -1 \\ 0 & 0 & 1 & 2 & -1 & 1 \end{array}\right]
\xrightarrow{R_1 \leftarrow R_1 - 2R_2}
\left[\begin{array}{ccc|ccc} 1 & 0 & 0 & 9 & -4 & 2 \\ 0 & 1 & 0 & -4 & 2 & -1 \\ 0 & 0 & 1 & 2 & -1 & 1 \end{array}\right].
\end{aligned}$$
立刻读出 $A^{-1} = \begin{pmatrix} 9 & -4 & 2 \\ -4 & 2 & -1 \\ 2 & -1 & 1 \end{pmatrix}$（注意：对称阵的逆也自动是对称阵！）。如果消元途中左半边出现了全零行（无法化成 $I_n$），就当场宣告 $A$ 不可逆！

> [!important] 为什么现代数值计算求解 $Ax = b$ 绝不先用 Gauss-Jordan 算 $A^{-1}$？
> 1. **FLOPs 多花整整 3 倍**：Gauss-Jordan 求 $A^{-1}$（等价于对 $I_n$ 的 $n$ 列分别做 LU 求解）需要约 **$2 n^3$ FLOPs**，而直接 $PA = LU$ 求解只需 **$\frac{2}{3} n^3$ FLOPs**！
> 2. **稀疏矩阵的“稠密填充灾难（Fill-in Catastrophe）”**：物理与图论中常见的百万维稀疏矩阵（如有限差分拉普拉斯矩阵），每行只有 3～5 个非零元，只需几兆字节内存；但它的逆矩阵 $A^{-1}$ 几乎永远是 **$100\%$ 填满非零元的稠密巨兽**（相当于物理上“拨动弹簧链一端，整条链上每个节点都会动”！），直接算 $A^{-1}$ 瞬间撑爆内存！
> 3. **数值精度损失**：显式求逆再乘 $b$ 通常比直接带选主元 LU 求解多引入一次舍入误差放大。

---

### 3.3 高斯消元的宏观化身：分块消元与舒尔补（Schur Complement）

现在，把视角从单个数字拉升到**整块子矩阵**！设方阵 $M \in \mathbb{R}^{(p+q) \times (p+q)}$ 分成 $2 \times 2$ 四个子块：

$$
M = \begin{pmatrix} A & B \\ C & D \end{pmatrix}, \qquad A \in \mathbb{R}^{p \times p},\; B \in \mathbb{R}^{p \times q},\; C \in \mathbb{R}^{q \times p},\; D \in \mathbb{R}^{q \times q},
$$

并且假设左上角“主元块” $A$ 可逆！

回忆标量 $2 \times 2$ 矩阵 $\begin{pmatrix} a & b \\ c & d \end{pmatrix}$ 的第一步高斯消元：用第 1 行的 $-\frac{c}{a} = -c a^{-1}$ 倍加到第 2 行，消掉左下角的 $c$，右下角变成 $d - c a^{-1} b$。
现在对分块矩阵 $M$ 做**完全一样的分块行消元**——只不过把除数 $a^{-1}$ 换成矩阵逆 $A^{-1}$，且严格守住矩阵乘法左右顺序，左乘分块下三角消元矩阵 $\begin{pmatrix} I_p & 0 \\ -C A^{-1} & I_q \end{pmatrix}$：

$$
\begin{pmatrix} I_p & 0 \\ -C A^{-1} & I_q \end{pmatrix} \begin{pmatrix} A & B \\ C & D \end{pmatrix} = \begin{pmatrix} A & B \\ -C A^{-1} A + C & D - C A^{-1} B \end{pmatrix} = \begin{pmatrix} A & B \\ 0 & \underbrace{D - C A^{-1} B}_{S} \end{pmatrix}!
$$

> [!note] 定义 2.3.2（舒尔补 / Schur Complement）
> 设 $M = \begin{pmatrix} A & B \\ C & D \end{pmatrix}$ 且左上块 $A$ 可逆，称 $q \times q$ 矩阵
>
> $$
> S = M / A := D - C A^{-1} B
> $$
>
> 为子块 $A$ 在 $M$ 中的**舒尔补（Schur Complement）**。
>
> 对称地，若右下块 $D$ 可逆，则称 $p \times p$ 矩阵 $M / D := A - B D^{-1} C$ 为子块 $D$ 在 $M$ 中的舒尔补。

**震撼洞见：普通高斯消元的本质就是在递归计算舒尔补！**
拿一个普通 $n \times n$ 矩阵，把它的左上角 $1 \times 1$ 主元切出来作为块 $A = (a_{11})$，第一行右侧是 $b^T$，第一列下方是 $c$，右下角 $(n-1) \times (n-1)$ 子阵是 $D$：

$$
\begin{pmatrix} a_{11} & b^T \\ c & D \end{pmatrix} \xrightarrow{\text{第 1 步高斯消元}} \begin{pmatrix} a_{11} & b^T \\ 0 & D - \frac{1}{a_{11}} c b^T \end{pmatrix}.
$$

看见了吗？第 1 步高斯消元之后右下角剩下的待消元子矩阵 $D - c a_{11}^{-1} b^T$，**正是 $a_{11}$ 的舒尔补**！而继续消元到第 $k$ 步后，右下角 $(n-k) \times (n-k)$ 剩余矩阵，**精准等于前 $k$ 阶顺序主子矩阵 $A_k$ 在 $A$ 中的舒尔补**（呼应 [[la-ch02-s02-elementary-matrices-and-lu|第 2.2 节定理 2.2.3]] 末尾蹦出的 $u_{nn} = a_{nn} - c^T A_{n-1}^{-1} b$）！

同样，解分块方程组 $\begin{pmatrix} A & B \\ C & D \end{pmatrix} \begin{pmatrix} x \\ y \end{pmatrix} = \begin{pmatrix} f \\ g \end{pmatrix}$ 时：
1. 由第一块方程直接把 $x$ 解出来表达成 $y$ 的函数：$x = A^{-1}(f - By)$；
2. 代入第二块方程 $Cx + Dy = g$，立刻得到**只含未知向量 $y$ 的消元约化方程**：

$$
\underbrace{(D - C A^{-1} B)}_{S} y = g - C A^{-1} f!
$$

这就是工程力学里的**静力凝聚（Static Condensation）**——把内部节点变量 $x$ 一口“消元”掉，留在边界变量 $y$ 上的有效刚度矩阵正是舒尔补 $S$！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 可逆矩阵等价定理（第一弹：基于 RREF 与初等矩阵的 6 条充要条件）

> [!abstract] 定理 2.3.3（可逆矩阵基本等价定理 / Invertible Matrix Theorem, Part I）
> 对任意 $n \times n$ 方阵 $A \in \mathbb{R}^{n \times n}$，以下 6 个命题两两等价：
> 1. $A$ **可逆**（存在双边逆 $A^{-1}$ 满足 $A A^{-1} = A^{-1} A = I_n$）；
> 2. 存在方阵 $B$ 满足**左逆** $BA = I_n$（或存在方阵 $C$ 满足**右逆** $AC = I_n$）；
> 3. 齐次方程组 $Ax = 0$ **仅有零解** $x = 0$；
> 4. 对**任意**右端项 $b \in \mathbb{R}^n$，非齐次方程组 $Ax = b$ 存在**唯一解**；
> 5. $\operatorname{RREF}(A) = I_n$（等价于 $A$ 有满主元个数 $r = n$）；
> 6. $A$ 可以表示为**有限个初等矩阵的乘积** $A = E_1 E_2 \cdots E_k$。

> [!tip] 草稿思维（Scratchwork：不依赖第 3 章，闭环打通全部 6 条等价！）
> 怎么避免任何循环论证，把 6 条命题串成一条严丝合缝的逻辑链？
> * 最精妙的核心引擎是 **$(3) \implies (5) \implies (6) \implies (1)$**：
>   * 若 $Ax = 0$ 仅有零解（无自由变量），按第 2.1 节定理 2.1.6，方阵 $A$ 的 $n$ 列全为主元列，故 $\operatorname{RREF}(A)$ 必为 $n \times n$ 单位矩阵 $I_n$！
>   * 既然一系列初等行变换把 $A$ 变成了 $I_n$，写成左乘就是 $(E_k \cdots E_1) A = I_n$！把每个初等矩阵按第 2.2 节显式求逆搬到右边，瞬间得 $A = E_1^{-1} \cdots E_k^{-1}$（有限个初等矩阵之积！），**而且它天生自带双边逆 $E_k \cdots E_1$**！
> * 剩下的“单边逆自动变双边逆”就成了囊中之物：
>   * 若有左逆 $BA = I_n$，则 $Ax = 0 \implies BAx = 0 \implies x = 0$，立即落入 $(3) \implies (1)$！于是 $A$ 存在双边逆 $A^{-1}$，右乘即得 $B = B(A A^{-1}) = (BA) A^{-1} = A^{-1}$！
>   * 若有右逆 $AC = I_n$，则把角色互换——$A$ 是 $C$ 的左逆！立刻推出 $C$ 可逆且 $C^{-1} = A$，从而 $A$ 也可逆且 $A^{-1} = C$！太绝了！

> [!example]- 正式证明（点击展开自测）
> 我们构建两环闭合的逻辑链：
>
> **主环 $(1) \implies (4) \implies (3) \implies (5) \implies (6) \implies (1)$**：
> * **$(1) \implies (4)$**：设 $A$ 可逆，任取 $b \in \mathbb{R}^n$。令 $x = A^{-1} b$，则 $Ax = A(A^{-1}b) = b$（存在性）；若另有 $Ax' = b$，左乘 $A^{-1}$ 得 $x' = A^{-1} A x' = A^{-1} b = x$（唯一性）。
> * **$(4) \implies (3)$**：在 $(4)$ 中取 $b = 0$，因 $x = 0$ 是 $Ax = 0$ 的解，由唯一性知其为唯一解。
> * **$(3) \implies (5)$**：令 $R = \operatorname{RREF}(A) \in \mathbb{R}^{n \times n}$。因 $Ax = 0$ 仅有零解，由定理 2.1.6，$R$ 不能有任何自由变量，故 $R$ 的主元个数 $r = n$。一个 $n \times n$ 矩阵处于 RREF 且拥有 $n$ 个首 $1$，其主元必占满全部 $n$ 行 $n$ 列主对角线且其余位置全为 $0$，即 $R = I_n$。
> * **$(5) \implies (6)$**：由 $\operatorname{RREF}(A) = I_n$，存在有限个初等矩阵 $F_1, \dots, F_k$ 使得 $F_k \cdots F_2 F_1 A = I_n$。由第 2.2 节定义 2.2.1，每个初等矩阵 $F_i$ 都存在显式双边逆 $E_i := F_i^{-1}$，且 $E_i$ 仍是初等矩阵。依次左乘 $E_k, \dots, E_1$ 得 $A = E_1 E_2 \cdots E_k$。
> * **$(6) \implies (1)$**：设 $A = E_1 E_2 \cdots E_k$，其中每个 $E_i$ 均为初等矩阵（有双边逆 $E_i^{-1}$）。令 $M = E_k^{-1} \cdots E_2^{-1} E_1^{-1}$，直接按结合律验算得 $AM = I_n$ 且 $MA = I_n$，故 $A$ 可逆且 $A^{-1} = M$。
>
> **单边逆分支 $(1) \iff (2)$**：
> * **$(1) \implies (2)$**：显然（取 $B = C = A^{-1}$）。
> * **$(2\text{ 左逆}) \implies (3)$**：设存在方阵 $B$ 使 $BA = I_n$。对任意满足 $Ax = 0$ 的向量 $x$，左乘 $B$ 得 $x = I_n x = (BA)x = B(Ax) = B0 = 0$，故 $(3)$ 成立（由主环即得 $(1)$ 成立，且 $B = B(A A^{-1}) = A^{-1}$）。
> * **$(2\text{ 右逆}) \implies (1)$**：设存在方阵 $C$ 使 $AC = I_n$。此时 $A$ 是方阵 $C$ 的左逆！对矩阵 $C$ 立即应用刚证好的“左逆蕴含可逆”，可知 $C$ 存在双边逆 $C^{-1}$ 且 $C^{-1} = A$。于是 $CA = C C^{-1} = I_n$，联合 $AC = I_n$ 即证 $A$ 可逆且 $A^{-1} = C$！ $\blacksquare$

*(注：随着全书推进，我们会在 [[la-ch03-s03-rank-nullity-and-four-subspaces|第 3.3 节（秩与线性无关）]]、[[la-ch05-s01-determinant-as-signed-volume|第 5.1 节（行列式非零）]]、[[la-ch08-s01-eigenvalues-characteristic-and-invariant-subspaces|第 8.1 节（0 不是特征值）]] 与 [[la-ch09-s01-svd-and-eckart-young|第 9.1 节（最小奇异值 $\sigma_n > 0$）]] 不断向这份大定理追加新条目！)*

---

### 4.2 分块 LDU 分解、Banachiewicz 分块求逆与 Woodbury 引理

下面这条定理是整节的高潮：它用三行极其漂亮的矩阵乘法，同时证明了**分块三角分解**、**舒尔补可逆性判据**与**分块求逆闭式公式**！

> [!abstract] 定理 2.3.4（分块 LDU 分解与 Banachiewicz 分块求逆定理）
> 设分块方阵 $M = \begin{pmatrix} A & B \\ C & D \end{pmatrix} \in \mathbb{R}^{(p+q) \times (p+q)}$ 的左上块 $A \in \mathbb{R}^{p \times p}$ 可逆，记其舒尔补 $S = D - C A^{-1} B \in \mathbb{R}^{q \times q}$。则：
> 1. **（分块 LDU / Aitken 分解）** 恒有如下精确矩阵分解：
>
> $$
> M = \begin{pmatrix} A & B \\ C & D \end{pmatrix} = \begin{pmatrix} I_p & 0 \\ C A^{-1} & I_q \end{pmatrix} \begin{pmatrix} A & 0 \\ 0 & S \end{pmatrix} \begin{pmatrix} I_p & A^{-1} B \\ 0 & I_q \end{pmatrix}.
> $$
>
> 2. **（可逆性等价）** $M$ 可逆 **当且仅当** 舒尔补 $S$ 可逆。
> 3. **（Banachiewicz 分块求逆公式）** 当 $S$ 可逆时，$M^{-1}$ 为：
>
> $$
> M^{-1} = \begin{pmatrix} A^{-1} + A^{-1} B S^{-1} C A^{-1} & -A^{-1} B S^{-1} \\ -S^{-1} C A^{-1} & S^{-1} \end{pmatrix}.
> $$

> [!tip] 草稿思维（Scratchwork：别硬背分块逆公式！3 秒钟现推！）
> 谁能死记硬背那张带着四个大长串的 $M^{-1}$ 公式？没人！高手记住的只有**分块消元两步曲**：
> 1. 先左乘 $\begin{pmatrix} I & 0 \\ -CA^{-1} & I \end{pmatrix}$ 消掉左下角的 $C$，变成 $\begin{pmatrix} A & B \\ 0 & S \end{pmatrix}$；
> 2. 再右乘 $\begin{pmatrix} I & -A^{-1} B \\ 0 & I \end{pmatrix}$ 消掉右上角的 $B$，彻底变成纯净的分块对角阵 $\begin{pmatrix} A & 0 \\ 0 & S \end{pmatrix}$！
>
> 把两个分块三角阵求逆（只需把非对角块变个负号！）搬到右边，就得到了定理第 1 项的分块 LDU 分解 $M = L_{\text{blk}} D_{\text{blk}} U_{\text{blk}}$！
> 然后按“穿脱鞋法则”整串倒序求逆：
>
> $$
> M^{-1} = U_{\text{blk}}^{-1} D_{\text{blk}}^{-1} L_{\text{blk}}^{-1} = \begin{pmatrix} I & -A^{-1} B \\ 0 & I \end{pmatrix} \begin{pmatrix} A^{-1} & 0 \\ 0 & S^{-1} \end{pmatrix} \begin{pmatrix} I & 0 \\ -C A^{-1} & I \end{pmatrix},
> $$
>
> 顺手把三个极简块矩阵乘开，Banachiewicz 公式自动掉进你怀里！不仅永远忘不掉，还顺便证明了 $M$ 可逆 $\iff D_{\text{blk}} = \operatorname{diag}(A, S)$ 可逆 $\iff S$ 可逆！

> [!example]- 正式证明（点击展开自测）
> **第 1 部分（分块 LDU 分解）**：
> 直接按分块矩阵乘法展开右侧三矩阵之积：
> $$\begin{aligned}
> \begin{pmatrix} I_p & 0 \\ C A^{-1} & I_q \end{pmatrix} \begin{pmatrix} A & 0 \\ 0 & S \end{pmatrix} \begin{pmatrix} I_p & A^{-1} B \\ 0 & I_q \end{pmatrix}
> &= \begin{pmatrix} A & 0 \\ C & S \end{pmatrix} \begin{pmatrix} I_p & A^{-1} B \\ 0 & I_q \end{pmatrix} \\
> &= \begin{pmatrix} A & A(A^{-1} B) \\ C & C A^{-1} B + S \end{pmatrix} = \begin{pmatrix} A & B \\ C & D \end{pmatrix} = M,
> \end{aligned}$$
> 其中最后一步代入 $S = D - C A^{-1} B$ 得 $C A^{-1} B + S = D$。
>
> **第 2 部分（可逆性等价）**：
> 记 $L_{\text{blk}} = \begin{pmatrix} I_p & 0 \\ C A^{-1} & I_q \end{pmatrix}$ 与 $U_{\text{blk}} = \begin{pmatrix} I_p & A^{-1} B \\ 0 & I_q \end{pmatrix}$。直接验算知两者恒可逆，且其显式逆分别为：
>
> $$
> L_{\text{blk}}^{-1} = \begin{pmatrix} I_p & 0 \\ -C A^{-1} & I_q \end{pmatrix}, \qquad U_{\text{blk}}^{-1} = \begin{pmatrix} I_p & -A^{-1} B \\ 0 & I_q \end{pmatrix}.
> $$
>
> 由 $M = L_{\text{blk}} \operatorname{diag}(A, S) U_{\text{blk}}$，因左、右两因子均可逆，故 $M$ 可逆当且仅当分块对角矩阵 $\operatorname{diag}(A, S)$ 可逆。而对任意 $v = (v_1, v_2)^T$，$\operatorname{diag}(A, S) v = 0 \iff A v_1 = 0$ 且 $S v_2 = 0$；因 $A$ 已知可逆（$A v_1 = 0 \iff v_1 = 0$），故 $\operatorname{diag}(A, S) v = 0$ 仅有零解当且仅当 $S v_2 = 0$ 仅有零解，由定理 2.3.3 即等价于 $S$ 可逆！
>
> **第 3 部分（分块求逆公式）**：
> 当 $S$ 可逆时，$\operatorname{diag}(A, S)^{-1} = \operatorname{diag}(A^{-1}, S^{-1})$。由穿脱鞋法则：
> $$\begin{aligned}
> M^{-1} &= U_{\text{blk}}^{-1} \begin{pmatrix} A^{-1} & 0 \\ 0 & S^{-1} \end{pmatrix} L_{\text{blk}}^{-1} \\
> &= \begin{pmatrix} I_p & -A^{-1} B \\ 0 & I_q \end{pmatrix} \begin{pmatrix} A^{-1} & 0 \\ 0 & S^{-1} \end{pmatrix} \begin{pmatrix} I_p & 0 \\ -C A^{-1} & I_q \end{pmatrix} \\
> &= \begin{pmatrix} A^{-1} & -A^{-1} B S^{-1} \\ 0 & S^{-1} \end{pmatrix} \begin{pmatrix} I_p & 0 \\ -C A^{-1} & I_q \end{pmatrix} \\
> &= \begin{pmatrix} A^{-1} + A^{-1} B S^{-1} C A^{-1} & -A^{-1} B S^{-1} \\ -S^{-1} C A^{-1} & S^{-1} \end{pmatrix}. \qquad \blacksquare
> \end{aligned}$$

---

### 4.3 舒尔补的神级推论：Sherman-Morrison-Woodbury 矩阵求逆引理

想象一个在信号处理、推荐系统与在线学习中天天遇到的场景：你已经辛辛苦苦算好了一个大矩阵 $A \in \mathbb{R}^{n \times n}$ 的逆 $A^{-1}$（或它的 LU 分解），突然系统被叠加了一个**低秩扰动** $U C V$（其中 $U \in \mathbb{R}^{n \times k},\; C \in \mathbb{R}^{k \times k},\; V \in \mathbb{R}^{k \times n}$，且秩 $k \ll n$，比如 $n = 10{,}000,\; k = 4$）。需要求 $(A + U C V)^{-1}$——难道要重头再花 $O(n^3)$ 算一遍吗？

**绝不用！** 用舒尔补对称地看同一个 $2 \times 2$ 分块矩阵，两行就能变出名震工程界的 **Woodbury 恒等式**！

> [!abstract] 推论 2.3.5（Sherman-Morrison-Woodbury 矩阵求逆引理）
> 设 $A \in \mathbb{R}^{n \times n}$ 与 $C \in \mathbb{R}^{k \times k}$ 可逆，$U \in \mathbb{R}^{n \times k}$，$V \in \mathbb{R}^{k \times n}$。若 $A + U C V$ 可逆（等价于小矩阵 $C^{-1} + V A^{-1} U \in \mathbb{R}^{k \times k}$ 可逆），则：
>
> $$
> (A + U C V)^{-1} = A^{-1} - A^{-1} U \bigl(C^{-1} + V A^{-1} U\bigr)^{-1} V A^{-1}.
> $$
>
> 特别地，当 $k = 1, C = (1)$ 时（秩一更新 $A + u v^T$），化简为经典的 **Sherman-Morrison 公式**：
>
> $$
> (A + u v^T)^{-1} = A^{-1} - \frac{A^{-1} u v^T A^{-1}}{1 + v^T A^{-1} u} \qquad (1 + v^T A^{-1} u \ne 0).
> $$

> [!example]- 正式证明（双舒尔补两行秒杀！点击展开自测）
> 构造 $(n + k) \times (n + k)$ 分块矩阵：
>
> $$
> M = \begin{pmatrix} A & U \\ -V & C^{-1} \end{pmatrix}.
> $$
>
> 用两种对称方式对 $M$ 计算 $M^{-1}$ 的**左上角 $n \times n$ 子块**：
> 1. **以左上块 $A$ 为主元块取舒尔补**：舒尔补为 $S_A = C^{-1} - (-V) A^{-1} U = C^{-1} + V A^{-1} U$。由定理 2.3.4 第 3 项，$(M^{-1})_{11} = A^{-1} + A^{-1} U S_A^{-1} (-V) A^{-1} = A^{-1} - A^{-1} U (C^{-1} + V A^{-1} U)^{-1} V A^{-1}$。
> 2. **对称地，以右下块 $C^{-1}$ 为主元块取舒尔补**：舒尔补为 $S_{C^{-1}} = A - U (C^{-1})^{-1} (-V) = A + U C V$。同理由对称分块求逆公式（留作思考题第 4 题），$(M^{-1})_{11} = S_{C^{-1}}^{-1} = (A + U C V)^{-1}$！
>
> 因逆矩阵唯一，两个左上角子块必然完全相等，立刻得 $(A + U C V)^{-1} = A^{-1} - A^{-1} U (C^{-1} + V A^{-1} U)^{-1} V A^{-1}$！ $\blacksquare$

---

### 4.4 两大重磅跨书桥梁：多元高斯条件分布 × 半定规划 LMI

请把下面这两座跨学科黄金桥梁铭记于心——它们把整套 HanVault 知识库的**线性代数、概率论与凸优化**焊接在了一起！

1. **🎲 概率论与统计学桥梁：[[pr-ch04-s02-multivariate-gaussian-and-ellipsoids|多元高斯条件协方差 = 舒尔补！]]**
   设联合高斯随机向量 $X = \begin{pmatrix} X_1 \\ X_2 \end{pmatrix} \sim \mathcal{N}\!\left(\begin{pmatrix} \mu_1 \\ \mu_2 \end{pmatrix},\, \Sigma\right)$，其对称正定协方差矩阵分块为 $\Sigma = \begin{pmatrix} \Sigma_{11} & \Sigma_{12} \\ \Sigma_{21} & \Sigma_{22} \end{pmatrix}$（$\Sigma_{21} = \Sigma_{12}^T$）。
   当我们观测到 $X_1 = x_1$ 的具体数值后，未观测部分 $X_2 \mid (X_1 = x_1)$ 依然服从多元高斯分布，而它的**条件协方差矩阵**恰好等于 $\Sigma_{11}$ 在 $\Sigma$ 中的舒尔补：

$$
\operatorname{Cov}(X_2 \mid X_1) = \Sigma_{22} - \Sigma_{21} \Sigma_{11}^{-1} \Sigma_{12}!
$$

   * **直觉诠释**：$\Sigma_{22}$ 是未做观测前 $X_2$ 的原始不确定性；观测 $X_1$ 带来的信息，正好帮你“高斯消元”掉了 $\Sigma_{21} \Sigma_{11}^{-1} \Sigma_{12}$ 这块半正定的方差缩减量！而且由 Banachiewicz 公式，**精度矩阵（协方差逆矩阵 $\Lambda = \Sigma^{-1}$）的右下角子块 $\Lambda_{22}$ 恰好就是条件协方差的逆 $S^{-1}$**！这正是概率图模型（Gaussian Markov Random Fields）里用 $\Sigma^{-1}$ 的零元素刻画条件独立性的代数根基！

2. **📈 连续优化与控制论桥梁：[[co-ch07-s03-semidefinite-programming-and-lmi|半定规划（SDP）与 LMI 的舒尔补转化]]**
   当分块矩阵对称（$C = B^T$、$A = A^T$、$D = D^T$）且左上块**对称正定**（$A \succ 0$，详见 [[la-ch08-s05-spectral-theorem-and-quadratic-forms|第 8.5 节正定矩阵]]）时，定理 2.3.4 的分块 LDU 自动变成极其对称的**合同分解（Congruence Factorization）**：

$$
M = \begin{pmatrix} A & B \\ B^T & D \end{pmatrix} = \underbrace{\begin{pmatrix} I_p & 0 \\ B^T A^{-1} & I_q \end{pmatrix}}_{L_{\text{blk}}} \begin{pmatrix} A & 0 \\ 0 & D - B^T A^{-1} B \end{pmatrix} \underbrace{\begin{pmatrix} I_p & A^{-1} B \\ 0 & I_q \end{pmatrix}}_{L_{\text{blk}}^T}!
$$

   对任意向量 $z \in \mathbb{R}^{p+q}$，令 $w = L_{\text{blk}}^T z = (w_1, w_2)^T$（因 $L_{\text{blk}}^T$ 可逆，$z$ 与 $w$ 一一对应），于是二次型立刻解耦：

$$
z^T M z = w_1^T A w_1 + w_2^T (D - B^T A^{-1} B) w_2.
$$

   由于 $A \succ 0$ 恒有 $w_1^T A w_1 \ge 0$，立刻诞生凸优化里使用频率最高的 **舒尔补半正定等价定理**：

$$
\begin{pmatrix} A & B \\ B^T & D \end{pmatrix} \succeq 0 \quad \Longleftrightarrow \quad D - B^T A^{-1} B \succeq 0 \qquad (\text{前提 } A \succ 0)!
$$

   *(应用一览：想在优化问题里限制二次约束 $\|Ax - b\|_2^2 \le t$，只要写成 $t - (Ax - b)^T I^{-1} (Ax - b) \ge 0$，立刻等价转化为关于 $(x, t)$ **完全线性**的半正定矩阵不等式 $\begin{pmatrix} I & Ax - b \\ (Ax - b)^T & t \end{pmatrix} \succeq 0$，直接塞进 SDP 求解器一键出全局最优解！)*

---

## 5. 现实应用与计算建模：求逆陷阱实测、舒尔补高斯更新与 Woodbury 加速

下面三组 Python 实验将把本节最重要的三个计算原则全部用真实数据钉在屏幕上：
1. **实验 1A & 1B**：实测稠密矩阵 `inv(A) @ b` vs `solve(A, b)` 的速度与误差差距，以及稀疏三对角矩阵求逆后的 **$100\%$ 稠密填充灾难**；
2. **实验 2**：用 Banachiewicz 公式精确验证分块求逆与多元高斯条件方差严格下降；
3. **实验 3**：对 $1200 \times 1200$ 矩阵施加秩 4 更新 $(A + UV) x = b$，实测复用旧 LU + Woodbury 公式对比暴力重解的数十倍提速！

```python
import time
import numpy as np
from scipy.linalg import solve, inv, lu_factor, lu_solve, solve_banded

rng = np.random.default_rng(42)
# 预热 LAPACK / BLAS 线程池
_ = solve(rng.standard_normal((200, 200)), np.ones(200))

# =========================================================
# 实验 1：为什么工程师绝不用 inv(A) @ b 解方程？
# 1A: 稠密矩阵 (1000x1000) —— inv(A) @ b vs solve(A, b)
# =========================================================
n = 1000
A = rng.standard_normal((n, n)) + 2.0 * np.eye(n)
x_true = rng.standard_normal(n)
b = A @ x_true

t0 = time.perf_counter()
x_inv = inv(A) @ b
t_inv = (time.perf_counter() - t0) * 1000.0

t0 = time.perf_counter()
x_solve = solve(A, b)
t_solve = (time.perf_counter() - t0) * 1000.0

print(f"=== 实验 1A：稠密矩阵 ({n}x{n}) 显式求逆 vs 直接 LU 求解 ===")
print(f"inv(A) @ b : 耗时 = {t_inv:6.2f} ms | 相对误差 = {np.linalg.norm(x_inv - x_true)/np.linalg.norm(x_true):.2e}")
print(f"solve(A,b) : 耗时 = {t_solve:6.2f} ms | 相对误差 = {np.linalg.norm(x_solve - x_true)/np.linalg.norm(x_true):.2e}")
print(f"直接求解比显式求逆快 {t_inv / t_solve:.2f}x（理论 FLOPs 比约 3 倍！）")

# 1B: 稀疏三对角矩阵（1D 热传导/弹簧链离散拉普拉斯阵）求逆的“稠密填充灾难”
m = 500
T = 2.0 * np.eye(m) - np.eye(m, k=1) - np.eye(m, k=-1)
T_inv = inv(T)
nnz_T = np.count_nonzero(np.abs(T) > 1e-12)
nnz_T_inv = np.count_nonzero(np.abs(T_inv) > 1e-12)

ab = np.zeros((3, m))
ab[0, 1:] = -1.0
ab[1, :] = 2.0
ab[2, :-1] = -1.0
b_tri = np.ones(m)

t0 = time.perf_counter()
x_tri_inv = inv(T) @ b_tri
t_tri_inv = (time.perf_counter() - t0) * 1000.0

t0 = time.perf_counter()
x_tri_band = solve_banded((1, 1), ab, b_tri)
t_tri_band = (time.perf_counter() - t0) * 1000.0

print(f"\n=== 实验 1B：稀疏三对角矩阵 ({m}x{m}) 求逆的“稠密填充灾难” ===")
print(f"原矩阵 T 非零元个数    : {nnz_T:7,d} / {m*m:,d} ({nnz_T/(m*m)*100:5.2f}%)")
print(f"逆矩阵 T^-1 非零元个数 : {nnz_T_inv:7,d} / {m*m:,d} ({nnz_T_inv/(m*m)*100:5.2f}% -> 100% 变稠密！)")
print(f"稠密 inv(T)@b 耗时 = {t_tri_inv:6.3f} ms | 带状 O(m) 求解耗时 = {t_tri_band:6.4f} ms (快 {t_tri_inv/t_tri_band:.0f}x)")
print(f"两者结果最大绝对差 = {np.max(np.abs(x_tri_inv - x_tri_band)):.2e}")

# =========================================================
# 实验 2：分块矩阵舒尔补求逆 + 多元高斯条件协方差验证
# =========================================================
G = rng.standard_normal((5, 5))
Sigma = G @ G.T + 2.0 * np.eye(5)
p = 3  # 观测前 3 维 X1，推断后 2 维 X2|X1 的条件协方差
A_blk, B_blk = Sigma[:p, :p], Sigma[:p, p:]
C_blk, D_blk = Sigma[p:, :p], Sigma[p:, p:]

# 舒尔补 S = D - C A^{-1} B
A_inv = inv(A_blk)
S = D_blk - C_blk @ A_inv @ B_blk
S_inv = inv(S)

# Banachiewicz 分块求逆公式组装 Sigma^{-1}
top_left = A_inv + A_inv @ B_blk @ S_inv @ C_blk @ A_inv
top_right = -A_inv @ B_blk @ S_inv
bot_left = -S_inv @ C_blk @ A_inv
bot_right = S_inv
Sigma_inv_block = np.block([[top_left, top_right], [bot_left, bot_right]])
Sigma_inv_direct = inv(Sigma)

print("\n=== 实验 2：舒尔补分块求逆 & 多元高斯条件协方差 ===")
print(f"分块求逆公式 vs 直接 inv(Sigma) 最大误差 : {np.max(np.abs(Sigma_inv_block - Sigma_inv_direct)):.2e}")
print(f"未观测 X1 前，X2 的边际方差 diag(D)      = {np.round(np.diag(D_blk), 4)}")
print(f"观测 X1 后，X2|X1 条件方差 diag(Schur S) = {np.round(np.diag(S), 4)}  (方差严格缩小！)")
print(f"精度矩阵 (Sigma^-1) 右下块求逆与舒尔补 S 的误差 = {np.max(np.abs(inv(Sigma_inv_direct[p:, p:]) - S)):.2e}")

# =========================================================
# 实验 3：Sherman-Morrison-Woodbury 秩-k 更新 —— 无需重算 O(N^3) LU！
# 已知 N=1200 基础系统的 LU 分解，现系统发生秩 k=4 结构变更 (A + U V) x = b
# =========================================================
N_w, k_w = 1200, 4
A_w = rng.standard_normal((N_w, N_w)) + 4.0 * np.eye(N_w)
lu_A = lu_factor(A_w)  # 离线预计算好基础系统 A 的 LU 分解
U_w = rng.standard_normal((N_w, k_w))
V_w = rng.standard_normal((k_w, N_w))
b_w = rng.standard_normal(N_w)

# 方案 A：从头对 (A + U V) 做 O(N^3) 求解
t0 = time.perf_counter()
x_full = solve(A_w + U_w @ V_w, b_w)
t_w_full = (time.perf_counter() - t0) * 1000.0

# 方案 B：Woodbury 公式 (A + U V)^{-1} b = A^{-1} b - A^{-1} U (I_k + V A^{-1} U)^{-1} (V A^{-1} b)
# 只需复用旧 LU 做 (k+1) 次 O(N^2) 回代 + 解一个 4x4 迷你方程组！
t0 = time.perf_counter()
Ainv_b = lu_solve(lu_A, b_w)
Ainv_U = lu_solve(lu_A, U_w)
cap = np.eye(k_w) + V_w @ Ainv_U       # 仅 4x4 舒尔电容矩阵！
z = solve(cap, V_w @ Ainv_b)
x_woodbury = Ainv_b - Ainv_U @ z
t_w_fast = (time.perf_counter() - t0) * 1000.0

print(f"\n=== 实验 3：Woodbury 公式求解秩-{k_w} 扰动方程 ({N_w}x{N_w}) ===")
print(f"暴力重解 solve(A + UV, b) : {t_w_full:7.2f} ms")
print(f"Woodbury 复用旧 LU 求解   : {t_w_fast:7.2f} ms  (实测快 {t_w_full / t_w_fast:.1f}x！)")
print(f"两方案解的最大相对误差    = {np.linalg.norm(x_full - x_woodbury)/np.linalg.norm(x_full):.2e}")
```

**实测输出解读**：
```text
=== 实验 1A：稠密矩阵 (1000x1000) 显式求逆 vs 直接 LU 求解 ===
inv(A) @ b : 耗时 = 150.91 ms | 相对误差 = 9.66e-13
solve(A,b) : 耗时 =  57.47 ms | 相对误差 = 4.77e-13
直接求解比显式求逆快 2.63x（理论 FLOPs 比约 3 倍！）

=== 实验 1B：稀疏三对角矩阵 (500x500) 求逆的“稠密填充灾难” ===
原矩阵 T 非零元个数    :   1,498 / 250,000 ( 0.60%)
逆矩阵 T^-1 非零元个数 : 250,000 / 250,000 (100.00% -> 100% 变稠密！)
稠密 inv(T)@b 耗时 = 14.956 ms | 带状 O(m) 求解耗时 = 0.4344 ms (快 34x)
两者结果最大绝对差 = 4.48e-09

=== 实验 2：舒尔补分块求逆 & 多元高斯条件协方差 ===
分块求逆公式 vs 直接 inv(Sigma) 最大误差 : 5.55e-17
未观测 X1 前，X2 的边际方差 diag(D)      = [6.6475 3.5099]
观测 X1 后，X2|X1 条件方差 diag(Schur S) = [4.5566 2.8383]  (方差严格缩小！)
精度矩阵 (Sigma^-1) 右下块求逆与舒尔补 S 的误差 = 4.44e-16

=== 实验 3：Woodbury 公式求解秩-4 扰动方程 (1200x1200) ===
暴力重解 solve(A + UV, b) :  160.14 ms
Woodbury 复用旧 LU 求解   :    6.88 ms  (实测快 23.3x！)
两方案解的最大相对误差    = 3.33e-13
```

> [!important] 记住这四条硬核工程铁律！
> 1. **实验 1A**：`solve(A, b)` 比 `inv(A) @ b` 不仅快 **2.63 倍**（紧贴理论 3 倍 FLOPs 比），连相对误差也缩小了一半（`4.77e-13` vs `9.66e-13`）！
> 2. **实验 1B**：原本仅占 **$0.60\%$** 非零元（1,498 个数）的三对角矩阵，一旦求逆立刻暴涨成 **$100.00\%$ 全稠密**（250,000 个非零元！）——而尊重稀疏结构的带状求解器只花 `0.43 ms`，比稠密求逆快 **34 倍**！
> 3. **实验 2**：Banachiewicz 公式与直接 `inv(Sigma)` 误差低至 **`5.55e-17`**（几乎就是 `float64` 单个字节舍入极限！）；同时亲眼验证了多元高斯条件方差从 `[6.6475, 3.5099]` 严格降至 `[4.5566, 2.8383]`！
> 4. **实验 3**：面对大系统里的低秩结构变更，Woodbury 公式让你彻底告别 $O(N^3)$ 重算，只解一个 $4 \times 4$ 小方程组就以 **`23.3x` 的实测提速**拿到 `3.33e-13` 精度的解！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（$2 \times 2$ 矩阵的逆与 Gauss-Jordan 演练）**
   * (a) 对一般 $2 \times 2$ 矩阵 $A = \begin{pmatrix} a & b \\ c & d \end{pmatrix}$，假定 $ad - bc \ne 0$，直接验证其逆矩阵为

$$
A^{-1} = \frac{1}{ad - bc} \begin{pmatrix} d & -b \\ -c & a \end{pmatrix}.
$$

   * (b) 用 Gauss-Jordan 消元法求下面 $3 \times 3$ 上三角矩阵的逆，并观察上三角矩阵的逆是否仍为上三角矩阵：

$$
U = \begin{pmatrix} 1 & 2 & 3 \\ 0 & 1 & 4 \\ 0 & 0 & 1 \end{pmatrix}.
$$
   > [!tip]- 思路提示
   > (b) 从第 3 行向上消去第 3 列，再用第 2 行消去第 2 列，三步即可得 $U^{-1} = \begin{pmatrix} 1 & -2 & 5 \\ 0 & 1 & -4 \\ 0 & 0 & 1 \end{pmatrix}$——注意右上角变成 $+5$ 而不是 $-3$！

2. **（分块三角矩阵的显式逆）** 设 $M = \begin{pmatrix} A & B \\ 0 & D \end{pmatrix}$ 为分块上三角矩阵，其中方阵 $A, D$ 皆可逆。利用定理 2.3.4（或直接验算）写出 $M^{-1}$ 的最简分块表达式！
   > [!tip]- 思路提示
   > 这里 $C = 0$，故舒尔补 $S = D - 0 = D$！代入 Banachiewicz 公式瞬间化简为 $M^{-1} = \begin{pmatrix} A^{-1} & -A^{-1} B D^{-1} \\ 0 & D^{-1} \end{pmatrix}$！

### B. 严格证明

3. **（乘积可逆性与不可逆因子）** 设 $A, B \in \mathbb{R}^{n \times n}$ 为两个方阵。
   * (a) 证明：若 $AB$ 可逆，则 $A$ 与 $B$ **两者都必须可逆**！
   * (b) 如果 $A \in \mathbb{R}^{m \times n}$、$B \in \mathbb{R}^{n \times m}$ 是**长方形**矩阵（$m < n$），命题 (a) 还成立吗？（举例说明！）
   > [!tip]- 思路提示
   > (a) 设 $C = (AB)^{-1}$。则 $(BC) \text{ 是 } A$ 的右逆（因为 $A(BC) = (AB)C = I_n$），同时 $(CA) \text{ 是 } B$ 的左逆（因为 $(CA)B = C(AB) = I_n$）！套用定理 2.3.3 的“单边逆自动即双边逆”两行秒杀！

4. **（以右下块 $D$ 为主元块的对称 Banachiewicz 公式）** 在定理 2.3.4 中，若改为假设右下块 $D \in \mathbb{R}^{q \times q}$ 可逆，记其舒尔补为 $\tilde{S} = M / D = A - B D^{-1} C$。请推导对应的分块 **UDL** 分解，并严格证明当 $\tilde{S}$ 可逆时：

$$
\begin{pmatrix} A & B \\ C & D \end{pmatrix}^{-1} = \begin{pmatrix} \tilde{S}^{-1} & -\tilde{S}^{-1} B D^{-1} \\ -D^{-1} C \tilde{S}^{-1} & D^{-1} + D^{-1} C \tilde{S}^{-1} B D^{-1} \end{pmatrix}.
$$

   *(这正是推论 2.3.5 中补全 Woodbury 引理证明的最后一块拼图！)*

5. **（著名的矩阵求逆恒等式与秩一奇异陷阱）**
   * (a) 设 $A = I_n + u v^T$（其中 $u, v \in \mathbb{R}^n$）。用 Sherman-Morrison 公式证明：$A$ 可逆 **当且仅当** $1 + v^T u \ne 0$！（提示：当 $1 + v^T u = 0$ 时，请直接找出 $Ax = 0$ 的一个非零解！）
   * (b) 设方阵 $N$ 满足 $N^k = 0$（称为**幂零矩阵 / Nilpotent Matrix**，如严格上三角矩阵）。利用等比级数求和思想证明 $I_n - N$ 必然可逆，并写出 $(I_n - N)^{-1}$ 的显式有限多项式公式！
   > [!tip]- 思路提示
   > (a) 当 $v^T u = -1$ 时，把 $x = u$ 代进去算算：$(I + u v^T) u = u + u(v^T u) = u - u = 0$！(b) 直接验证 $(I - N)(I + N + N^2 + \dots + N^{k-1}) = I - N^k = I$！

### C. Python 建模实验

6. **高斯过程 / 传感器网络的在线舒尔补更新实验**：
   * (a) 构造一个 $10 \times 10$ 的空间相关协方差矩阵 $\Sigma_{ij} = \exp\!\bigl(-|i - j|^2 / 8\bigr) + 0.05\,\delta_{ij}$（模拟一条直线上 10 个气象温度传感器的联合高斯分布）；
   * (b) 依次观测传感器 $0, 1, \dots, k-1$（$k = 1, 2, \dots, 9$），每一步用舒尔补 $S^{(k)} = \Sigma_{22} - \Sigma_{21}\Sigma_{11}^{-1}\Sigma_{12}$ 计算未观测到的最末端传感器 $9$ 的**条件方差**，打印出它随已观测传感器数量 $k$ 逐步下降的曲线，感受信息论中“每增加一条观测，条件方差必单调不增”的舒尔补几何本质！

---

## 下节预告

至此，在纯数学的理想国里，线性方程组似乎已经被我们彻底征服：只要找到非零主元，就能一路分解出 $PA = LU$ 完美出解！
**然而一旦你把这套算法敲进真实的 IEEE-754 浮点数计算机，一场骇人听闻的灾难正埋伏在暗处！** 哪怕面对一个完全良态、绝无奇异性的 $2 \times 2$ 小矩阵 $\begin{pmatrix} 10^{-16} & 1 \\ 1 & 1 \end{pmatrix}$，严格按教科书“非零就拿来当主元”消元算出来的答案竟然会错出 **$100\%$**！下一节 [[la-ch02-s04-numerical-pivoting-and-stability|第 2.4 节：数值线代初探——浮点崩溃、选主元与向后稳定性]] 将带你踏入 **Trefethen & Bau** 与图灵奖得主 **Wilkinson** 的数值线性代数殿堂！
