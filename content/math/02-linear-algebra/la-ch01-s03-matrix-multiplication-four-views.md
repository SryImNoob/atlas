---
title: "1.3 矩阵乘法的四种视角"
book: linear-algebra
part: "Part I"
chapter: "01"
section: "03"
type: section
mastery: todo
aliases:
  - "Matrix Multiplication"
  - "Four Views of Matrix Multiplication"
  - "Outer Product Expansion"
  - "Block Multiplication"
  - "矩阵乘法"
  - "秩一外积展开"
  - "分块矩阵乘法"
prerequisites:
  - "[[la-ch01-s01-history-nine-chapters-to-grassmann]]"
  - "[[la-ch01-s02-vectors-dot-products-and-geometry]]"
bridges:
  - "[[la-ch04-s01-linear-maps-kernel-and-image]]"
  - "[[la-ch09-s01-svd-and-eckart-young]]"
  - "[[la-ch14-s03-deep-learning-attention-and-lora]]"
  - "[[ma-ch10-s03-chain-rule-hessian-and-taylor]]"
tags:
  - math/linear-algebra
  - math/matrices
  - math/algorithms
  - math/low-rank
updated: 2026-12-10
---

# 第 1 章 第 3 节：矩阵乘法的四种视角——告别机械“行乘列”（Four Views of Matrix Multiplication）

> [!quote] Gilbert Strang（*Introduction to Linear Algebra*）
> “矩阵乘法绝不只是一套枯燥的‘行乘列’算术规则——当你学会从**列组合**、**行组合**、**秩一外积叠加**和**分块**这几种视角自由切换时，整本线性代数几乎所有矩阵分解（$LU, QR, Q\Lambda Q^T, U\Sigma V^T$）都会瞬间变得透明。”

---

## 1. 历史与现实引子：矩阵乘法为什么不是“对应元素相乘”？

几乎每一个初学线性代数的人，第一次看到矩阵乘法公式时都在心里发过同样的牢骚：
> “矩阵加法明明是对应元素相加 $(A+B)_{ij} = A_{ij} + B_{ij}$，为什么矩阵乘法不干脆定义成对应元素相乘，偏要发明一个反直觉的‘左边一行点乘右边一列’？！”

答案藏在 **1858 年凯莱（Arthur Cayley）** 的传世论文《矩阵理论回忆录》（*A Memoir on the Theory of Matrices*）里：**矩阵乘法根本不是凯莱拍脑袋编的，而是“线性变换的复合（Composition）”唯一逼出来的！**

亲手算一遍 $2 \times 2$ 变换的复合，一切豁然开朗：
* 先对输入向量 $x = (x_1, x_2)^T$ 施加第一个线性变换 $B$，得到中间结果 $y = Bx$：

$$
\begin{cases} y_1 = b_{11} x_1 + b_{12} x_2, \\ y_2 = b_{21} x_1 + b_{22} x_2. \end{cases}
$$

* 再把 $y$ 喂进第二个线性变换 $A$，得到最终输出 $z = Ay = A(Bx)$：

$$
\begin{cases} z_1 = a_{11} y_1 + a_{12} y_2, \\ z_2 = a_{21} y_1 + a_{22} y_2. \end{cases}
$$

* 把 $y_1, y_2$ 代入 $z_1$，按 $x_1, x_2$ 合并同类项：

$$
z_1 = a_{11}(b_{11}x_1 + b_{12}x_2) + a_{12}(b_{21}x_1 + b_{22}x_2) = \underbrace{(a_{11}b_{11} + a_{12}b_{21})}_{c_{11}} x_1 + \underbrace{(a_{11}b_{12} + a_{12}b_{22})}_{c_{12}} x_2!
$$

看出来了吗？！如果你希望用一个单一矩阵 $C = AB$ 直接表达“先做 $B$、再做 $A$”的复合变换——也就是让宇宙级等式

$$
(AB)x = A(Bx)
$$

对所有向量 $x$ 恒成立，那么 $C$ 的元素**别无选择**，只能是 $c_{ij} = \sum_k a_{ik} b_{kj}$！（顺带一提，对应元素相乘在数学里也存在，叫 **Hadamard 积** $A \odot B$，常用于深度学习的门控掩码，但它完全无法表达线性变换的复合。）

而在今天，矩阵乘法（在高性能计算界称为 **GEMM**：General Matrix Multiply）已经成为整个数字文明消耗算力最多的单一运算——从天气预报、物理引擎到 NVIDIA GPU Tensor Core 训练万亿参数大模型，归根结底都是在把巨大的矩阵乘法拆得更快、更省内存。**能不能跳出机械的“行乘列”，从结构上透视 $AB$，决定了你是“只会手算习题的学生”，还是真正驾驭线性代数与现代计算的高手。**

---

## 2. 背景补给站：维度匹配、转置反序律与秩一矩阵

> [!info]- 背景补给（矩阵基础记号速查）：阅读本节前确认这 4 条规则
> 1. **维度匹配（Dimension Compatibility）**：设 $A \in \mathbb{R}^{m \times p}$、$B \in \mathbb{R}^{p \times n}$。乘积 $C = AB$ 有定义，**当且仅当左矩阵的列数等于右矩阵的行数（内维匹配）**，乘积尺寸由外维决定：
>
> $$
> (m \times \cancel{p})(\cancel{p} \times n) \longrightarrow m \times n.
> $$
>
> 2. **单位矩阵（Identity Matrix）**：$n \times n$ 方阵 $I_n$ 主对角线全为 $1$、其余全为 $0$，满足对任意 $A \in \mathbb{R}^{m \times n}$ 有 $I_m A = A = A I_n$。
> 3. **转置（Transpose）与“穿脱鞋法则”**：把 $A \in \mathbb{R}^{m \times p}$ 的行与列互换得到 $A^T \in \mathbb{R}^{p \times m}$，即 $(A^T)_{ij} = A_{ji}$。特别记住乘积转置的**顺序翻转**：
>
> $$
> (AB)^T = B^T A^T.
> $$
>
>    *(就像早上先穿袜子再穿鞋，晚上脱的时候必须先脱鞋再脱袜子——我们将在第 4 节严格证明它！)*
> 4. **秩一矩阵 / 外积（Rank-1 Matrix / Outer Product）**：一个列向量 $u \in \mathbb{R}^{m \times 1}$ 乘以一个行向量 $v^T \in \mathbb{R}^{1 \times n}$，内维 $1 = 1$ 匹配，结果是一个 **$m \times n$ 矩阵** $u v^T$，其 $(i, j)$ 元素为 $u_i v_j$：
>
> $$
> u v^T = \begin{pmatrix} u_1 \\ \vdots \\ u_m \end{pmatrix}\begin{pmatrix} v_1 & \dots & v_n \end{pmatrix} = \begin{pmatrix} u_1 v_1 & \dots & u_1 v_n \\ \vdots & \ddots & \vdots \\ u_m v_1 & \dots & u_m v_n \end{pmatrix}.
> $$
>
>    别和内积 $u^T v$（$1 \times 1$ 标量）搞混了！外积 $u v^T$ 的每一列都是 $u$ 的倍数，每一行都是 $v^T$ 的倍数，是所有非零矩阵中最简单、信息最浓缩的“原子图层”。

---

## 3. 直觉与核心定义：透视 $C = AB$ 的五重境界

设 $A \in \mathbb{R}^{m \times p}$，$B \in \mathbb{R}^{p \times n}$。为了把各种拆解写得清清楚楚，我们同时给 $A$ 和 $B$ 的行、列命名：
* 把 $A$ 按**列**切分：$A = \begin{bmatrix} a_1 & a_2 & \dots & a_p \end{bmatrix}$（$a_k \in \mathbb{R}^m$）；按**行**切分：$A = \begin{bmatrix} \tilde{a}_1^T \\ \vdots \\ \tilde{a}_m^T \end{bmatrix}$（$\tilde{a}_i^T \in \mathbb{R}^{1 \times p}$）。
* 把 $B$ 按**列**切分：$B = \begin{bmatrix} b_1 & b_2 & \dots & b_n \end{bmatrix}$（$b_j \in \mathbb{R}^p$）；按**行**切分：$B = \begin{bmatrix} \tilde{b}_1^T \\ \vdots \\ \tilde{b}_p^T \end{bmatrix}$（$\tilde{b}_k^T \in \mathbb{R}^{1 \times n}$）。

下面我们用同一个具体例子贯穿全节，亲眼看看**五种截然不同的透视方式**如何算出完全相同的乘积：

$$
A = \begin{pmatrix} 1 & 2 \\ 3 & 0 \\ -1 & 4 \end{pmatrix} \in \mathbb{R}^{3 \times 2}, \qquad B = \begin{pmatrix} 2 & -1 \\ 1 & 3 \end{pmatrix} \in \mathbb{R}^{2 \times 2}.
$$

---

### 视角 ①：逐元素内积视角（Entrywise Row-dot-Column）

> [!note] 定义 1.3.1（逐元素内积视角）
> $C = AB$ 的第 $(i, j)$ 个元素，等于 $A$ 的第 $i$ 行与 $B$ 的第 $j$ 列的欧氏点积：
>
> $$
> C_{ij} = \tilde{a}_i^T b_j = \sum_{k=1}^p A_{ik} B_{kj} \qquad (1 \le i \le m,\; 1 \le j \le n).
> $$

* **手算示范**：例如第 $(3, 2)$ 个元素等于 $A$ 第 3 行 $(-1, 4)$ 点乘 $B$ 第 2 列 $(-1, 3)^T$：$(-1)(-1) + 4(3) = 13$。
* **点评**：它是判断单个元素值的标准定义，但如果只盯着它看，你就永远只见像素点、不见整幅画。

---

### 视角 ②：列视角（Column View）——线性代数最重要的一双眼睛！

先看最核心的特例——**矩阵乘列向量 $Ax$**：

$$
Ax = \begin{bmatrix} a_1 & a_2 & \dots & a_p \end{bmatrix} \begin{pmatrix} x_1 \\ x_2 \\ \vdots \\ x_p \end{pmatrix} = x_1 a_1 + x_2 a_2 + \dots + x_p a_p.
$$

**请把这句话刻在脑海里：$Ax$ 是 $A$ 各列的线性组合，组合权重由 $x$ 的分量给出！**

现在把 $x$ 换成并排站成一队的 $n$ 个列向量 $B = [b_1, b_2, \dots, b_n]$，立刻得到：

$$
AB = A \begin{bmatrix} b_1 & b_2 & \dots & b_n \end{bmatrix} = \begin{bmatrix} A b_1 & A b_2 & \dots & A b_n \end{bmatrix}.
$$

* **核心洞察**：**$AB$ 的第 $j$ 列等于 $A b_j$——即 $AB$ 的每一列，全都是 $A$ 各列的线性组合**（权重取自 $B$ 的第 $j$ 列）！
* **手算示范**：
  * 第 1 列：$A b_1 = 2\begin{pmatrix} 1 \\ 3 \\ -1 \end{pmatrix} + 1\begin{pmatrix} 2 \\ 0 \\ 4 \end{pmatrix} = \begin{pmatrix} 4 \\ 6 \\ 2 \end{pmatrix}$；
  * 第 2 列：$A b_2 = (-1)\begin{pmatrix} 1 \\ 3 \\ -1 \end{pmatrix} + 3\begin{pmatrix} 2 \\ 0 \\ 4 \end{pmatrix} = \begin{pmatrix} 5 \\ -3 \\ 13 \end{pmatrix}$。
* **威力预览**：既然 $AB$ 的每一列都逃不出 $A$ 各列张成的空间，我们不用算一个数就知道：$\mathcal{C}(AB) \subseteq \mathcal{C}(A)$，从而 $\operatorname{rank}(AB) \le \operatorname{rank}(A)$！而且**右乘一个矩阵 $B$，本质上是在对左矩阵 $A$ 做列操作**！

---

### 视角 ③：行视角（Row View）——高斯消元与行变换的引擎！

对称地，先看**行向量左乘矩阵 $y^T B$**：

$$
y^T B = \begin{pmatrix} y_1 & y_2 & \dots & y_p \end{pmatrix} \begin{bmatrix} \tilde{b}_1^T \\ \tilde{b}_2^T \\ \vdots \\ \tilde{b}_p^T \end{bmatrix} = y_1 \tilde{b}_1^T + y_2 \tilde{b}_2^T + \dots + y_p \tilde{b}_p^T.
$$

**$y^T B$ 是 $B$ 各行的线性组合！** 把 $m$ 个行向量上下叠成 $A$，立刻得到：

$$
AB = \begin{bmatrix} \tilde{a}_1^T \\ \vdots \\ \tilde{a}_m^T \end{bmatrix} B = \begin{bmatrix} \tilde{a}_1^T B \\ \vdots \\ \tilde{a}_m^T B \end{bmatrix}.
$$

* **核心洞察**：**$AB$ 的第 $i$ 行等于 $\tilde{a}_i^T B$——即 $AB$ 的每一行，全都是 $B$ 各行的线性组合**（权重取自 $A$ 的第 $i$ 行）！
* **手算示范**：
  * 第 1 行：$1\begin{pmatrix} 2 & -1 \end{pmatrix} + 2\begin{pmatrix} 1 & 3 \end{pmatrix} = \begin{pmatrix} 4 & 5 \end{pmatrix}$；
  * 第 2 行：$3\begin{pmatrix} 2 & -1 \end{pmatrix} + 0\begin{pmatrix} 1 & 3 \end{pmatrix} = \begin{pmatrix} 6 & -3 \end{pmatrix}$；
  * 第 3 行：$(-1)\begin{pmatrix} 2 & -1 \end{pmatrix} + 4\begin{pmatrix} 1 & 3 \end{pmatrix} = \begin{pmatrix} 2 & 13 \end{pmatrix}$。
* **威力预览**：**左乘一个矩阵 $E$（如 $EB$），本质上是在对右矩阵 $B$ 做行线性组合！** 第 2 章整个高斯消元与 $A = LU$ 分解（[[la-ch02-s02-elementary-matrices-and-lu|第 2.2 节]]），全部建立在这个视角之上！

---

### 视角 ④：列乘行外积视角（Rank-1 Outer Product Expansion）——通向 SVD 的任意门！

前三个视角要么盯一个元素、要么盯一列或一行。现在把 $A$ 切成 $p$ 根**列向量**、把 $B$ 切成 $p$ 条**行向量**，让第 $k$ 列撞上第 $k$ 行，每次撞出一整张 $m \times n$ 的**秩一矩阵（图层）**，再把 $p$ 张图层全部叠在一起：

$$
AB = \begin{bmatrix} a_1 & a_2 & \dots & a_p \end{bmatrix} \begin{bmatrix} \tilde{b}_1^T \\ \tilde{b}_2^T \\ \vdots \\ \tilde{b}_p^T \end{bmatrix} = \sum_{k=1}^p a_k \tilde{b}_k^T = (\text{col}_1 A)(\text{row}_1 B) + \dots + (\text{col}_p A)(\text{row}_p B).
$$

* **手算示范**（只需把 2 张 $3 \times 2$ 秩一图层相加！）：

$$
AB = \underbrace{\begin{pmatrix} 1 \\ 3 \\ -1 \end{pmatrix}\begin{pmatrix} 2 & -1 \end{pmatrix}}_{\text{第 1 张秩一图层}} + \underbrace{\begin{pmatrix} 2 \\ 0 \\ 4 \end{pmatrix}\begin{pmatrix} 1 & 3 \end{pmatrix}}_{\text{第 2 张秩一图层}} = \begin{pmatrix} 2 & -1 \\ 6 & -3 \\ -2 & 1 \end{pmatrix} + \begin{pmatrix} 2 & 6 \\ 0 & 0 \\ 4 & 12 \end{pmatrix} = \begin{pmatrix} 4 & 5 \\ 6 & -3 \\ 2 & 13 \end{pmatrix}!
$$

> [!tip] 重磅跨章剧透：你刚刚看到了全书“皇冠明珠”的骨架！
> 几乎所有现代数据科学与 AI 里的矩阵分解，本质上都是在用**视角 ④**把一张复杂的矩阵拆成若干张简单秩一图层的叠加：
> * **[[la-ch09-s01-svd-and-eckart-young|第 9.1 节：奇异值分解（SVD）]]**：$A = U \Sigma V^T = \sum_{i=1}^r \sigma_i u_i v_i^T$（按奇异值能量从大到小排队的秩一图像层！）；
> * **[[la-ch08-s05-spectral-theorem-and-quadratic-forms|第 8.5 节：对称谱分解]]**：$S = Q \Lambda Q^T = \sum_{i=1}^n \lambda_i q_i q_i^T$（正交投影矩阵之和！）；
> * **[[la-ch14-s03-deep-learning-attention-and-lora|第 14.3 节：大模型 LoRA 低秩微调]]**：$\Delta W = B A = \sum_{k=1}^r b_k a_k^T$（仅用 $r = 8$ 或 $16$ 张秩一图层微调千万级权重！）。

---

### 视角 ⑤：分块矩阵乘法（Block Matrix Multiplication）

如果把大矩阵 $A$ 和 $B$ 用横竖虚线切成更小的子矩阵块，只要 **$A$ 的列划分尺寸** 与 **$B$ 的行划分尺寸** 严格对齐，就可以把每个子矩阵当成“超级标量”一样照常相乘相加（**唯一铁律：子块乘法不能交换左右顺序！**）：

$$
\begin{pmatrix} A_{11} & A_{12} \\ A_{21} & A_{22} \end{pmatrix} \begin{pmatrix} B_{11} & B_{12} \\ B_{21} & B_{22} \end{pmatrix} = \begin{pmatrix} A_{11} B_{11} + A_{12} B_{21} & A_{11} B_{12} + A_{12} B_{22} \\ A_{21} B_{11} + A_{22} B_{21} & A_{21} B_{12} + A_{22} B_{22} \end{pmatrix}.
$$

分块乘法不仅是推导 **Schur 补**（[[la-ch02-s03-inverses-and-block-matrices|第 2.3 节]]）与分块三角阵的理论利器，更是现代数值库 **BLAS / cuBLAS** 把千万维矩阵切成能塞进 CPU L1/L2 高速缓存（或 GPU Shared Memory）的小块以榨干硬件算力的核心秘诀！

### 五种视角全景速查表

| 视角 | 核心公式 | 结构 / 几何直觉 | 主宰的后续主题 |
| :--- | :--- | :--- | :--- |
| **① 逐元素内积** | $C_{ij} = \tilde{a}_i^T b_j = \sum_{k=1}^p A_{ik} B_{kj}$ | 左行与右列的相似度投影 | 基础定义、Gram 矩阵 $X^T X$ |
| **② 列组合视角** | $\operatorname{col}_j(AB) = A b_j = \sum_k B_{kj} a_k$ | $AB$ 每列皆为 $A$ 各列的线性组合 | 列空间、[[la-ch03-s03-rank-nullity-and-four-subspaces\|四个基本子空间]] |
| **③ 行组合视角** | $\operatorname{row}_i(AB) = \tilde{a}_i^T B = \sum_k A_{ik} \tilde{b}_k^T$ | $AB$ 每行皆为 $B$ 各行的线性组合 | [[la-ch02-s01-gaussian-elimination-and-rref\|高斯消元]]、[[la-ch02-s02-elementary-matrices-and-lu\|LU 分解]] |
| **④ 秩一外积和** | $AB = \sum_{k=1}^p a_k \tilde{b}_k^T$ | 整张矩阵拆为 $p$ 张秩一图层之和 | [[la-ch09-s01-svd-and-eckart-young\|SVD 低秩逼近]]、[[la-ch14-s03-deep-learning-attention-and-lora\|LoRA 微调]] |
| **⑤ 分块乘法** | $(AB)_{IJ} = \sum_K A_{IK} B_{KJ}$ | 宏观子结构化繁为简 | [[la-ch02-s03-inverses-and-block-matrices\|Schur 补]]、高性能 BLAS GEMM |

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 外积展开恒等式与转置反序律

> [!abstract] 定理 1.3.2（外积展开恒等式与转置反序律 / Outer Product Identity & Transpose Rule）
> 设 $A \in \mathbb{R}^{m \times p}$，$B \in \mathbb{R}^{p \times n}$。则：
> 1. **（外积展开）** $AB = \sum_{k=1}^p a_k \tilde{b}_k^T$，其中 $a_k$ 是 $A$ 的第 $k$ 列，$\tilde{b}_k^T$ 是 $B$ 的第 $k$ 行；
> 2. **（转置反序律）** $(AB)^T = B^T A^T$。

> [!tip] 草稿思维（Scratchwork）
> 证明两个矩阵相等，最朴素也最无敌的方法就是**逐个比对它们第 $(i, j)$ 个元素**！
> * 对于外积和：第 $k$ 张秩一矩阵 $a_k \tilde{b}_k^T$ 的 $(i, j)$ 元素恰好是 $(a_k)_i (\tilde{b}_k^T)_j = A_{ik} B_{kj}$；把 $k$ 从 $1$ 加到 $p$，简直就是直接还原了 $(AB)_{ij}$ 的定义！
> * 对于转置：$(AB)^T$ 的 $(i, j)$ 元素是 $(AB)_{ji} = \sum_k A_{jk} B_{ki}$；而 $B^T A^T$ 的 $(i, j)$ 元素是 $\sum_k (B^T)_{ik} (A^T)_{kj} = \sum_k B_{ki} A_{jk}$——因为实数乘法可交换，两者一模一样！

> [!example]- 正式证明（点击展开自测）
> **1. 外积展开恒等式**：
> 任取 $1 \le i \le m$ 与 $1 \le j \le n$。由外积定义，秩一矩阵 $a_k \tilde{b}_k^T \in \mathbb{R}^{m \times n}$ 的第 $(i, j)$ 个元素为 $(a_k)_i (\tilde{b}_k^T)_j = A_{ik} B_{kj}$。按矩阵逐元素加法，和矩阵 $\sum_{k=1}^p a_k \tilde{b}_k^T$ 的第 $(i, j)$ 个元素为：
>
> $$
> \left(\sum_{k=1}^p a_k \tilde{b}_k^T\right)_{ij} = \sum_{k=1}^p (a_k \tilde{b}_k^T)_{ij} = \sum_{k=1}^p A_{ik} B_{kj} = (AB)_{ij}.
> $$
>
> 因所有位置 $(i, j)$ 元素相等，故 $AB = \sum_{k=1}^p a_k \tilde{b}_k^T$。
>
> **2. 转置反序律**：
> 先检查维度：$AB \in \mathbb{R}^{m \times n} \implies (AB)^T \in \mathbb{R}^{n \times m}$；同时 $B^T \in \mathbb{R}^{n \times p}$，$A^T \in \mathbb{R}^{p \times m}$，故 $B^T A^T \in \mathbb{R}^{n \times m}$，维度一致。
> 任取 $1 \le i \le n$ 与 $1 \le j \le m$，逐元素比对：
>
> $$
> \bigl((AB)^T\bigr)_{ij} = (AB)_{ji} = \sum_{k=1}^p A_{jk} B_{ki} = \sum_{k=1}^p B_{ki} A_{jk} = \sum_{k=1}^p (B^T)_{ik} (A^T)_{kj} = (B^T A^T)_{ij}.
> $$
>
> 故 $(AB)^T = B^T A^T$。 $\blacksquare$

---

### 4.2 矩阵乘法的结合律——以及为什么它一般不可交换！

> [!abstract] 定理 1.3.3（矩阵乘法结合律 / Associativity of Matrix Multiplication）
> 设 $A \in \mathbb{R}^{m \times p}$，$B \in \mathbb{R}^{p \times q}$，$C \in \mathbb{R}^{q \times n}$。则矩阵乘法满足结合律：
>
> $$
> (AB)C = A(BC).
> $$

> [!tip] 草稿思维（Scratchwork：两种证明，两种截然不同的数学美学！）
> * **思路 A（代数暴力展开）**：把 $((AB)C)_{ij}$ 和 $(A(BC))_{ij}$ 都展开成对 $k, \ell$ 的双重有限和 $\sum_{k=1}^p \sum_{\ell=1}^q A_{ik} B_{k\ell} C_{\ell j}$，交换有限求和次序即证。这绝对严密，但你可能会觉得像是在搬砖，没看出“它为什么本该成立”。
> * **思路 B（概念本质——复合函数结合律！）**：回到第 1 节凯莱的初心！矩阵 $A, B, C$ 分别代表线性映射 $T_A, T_B, T_C$。只要先验证一步 $(AB)x = A(Bx)$，那么 $(AB)C$ 和 $A(BC)$ 作用在**任意**向量 $x$ 上，算出来的都是
>
> $$
> (T_A \circ T_B) \circ T_C(x) = T_A\bigl(T_B(T_C(x))\bigr) = T_A \circ (T_B \circ T_C)(x)!
> $$
>
>   **一切函数复合都天然满足结合律**（不需要任何代数计算，纯逻辑恒等！）——因此矩阵乘法结合律不是凑巧的代数巧合，而是复合映射结合律的必然投影！

> [!example]- 正式证明（双版本：本质复合法 + 指标求和法，点击展开自测）
> **证法一（线性映射复合视角——推荐细品）**：
> 先证引理：对任意 $A \in \mathbb{R}^{m \times p}, B \in \mathbb{R}^{p \times q}$ 与任意 $x \in \mathbb{R}^q$，有 $(AB)x = A(Bx)$。
> 由列视角（视角 ②）及映射 $v \mapsto Av$ 的线性性：
>
> $$
> A(Bx) = A\!\left(\sum_{\ell=1}^q x_\ell b_\ell\right) = \sum_{\ell=1}^q x_\ell (A b_\ell) = \sum_{\ell=1}^q x_\ell \operatorname{col}_\ell(AB) = (AB)x.
> $$
>
> 现在对任意 $x \in \mathbb{R}^n$，连续两次应用上述引理：
>
> $$
> \bigl((AB)C\bigr)x = (AB)(Cx) = A\bigl(B(Cx)\bigr) = A\bigl((BC)x\bigr) = \bigl(A(BC)\bigr)x.
> $$
>
> 分别代入标准基向量 $x = e_1, \dots, e_n$，得到 $(AB)C$ 与 $A(BC)$ 的每一列完全相等，故 $(AB)C = A(BC)$。
>
> **证法二（双求和指标验证）**：
> 任取 $1 \le i \le m,\; 1 \le j \le n$：
>
> $$
> \begin{aligned} \bigl((AB)C\bigr)_{ij} &= \sum_{\ell=1}^q (AB)_{i\ell} C_{\ell j} = \sum_{\ell=1}^q \left(\sum_{k=1}^p A_{ik} B_{k\ell}\right) C_{\ell j} \\ &= \sum_{k=1}^p \sum_{\ell=1}^q A_{ik} B_{k\ell} C_{\ell j} = \sum_{k=1}^p A_{ik} \left(\sum_{\ell=1}^q B_{k\ell} C_{\ell j}\right) \\ &= \sum_{k=1}^p A_{ik} (BC)_{kj} = \bigl(A(BC)\bigr)_{ij}. \end{aligned}
> $$
>
> 故 $(AB)C = A(BC)$。 $\blacksquare$

> [!warning] 告别标量代数的三大致命陷阱！
> 从实数世界跨入矩阵世界，有三条习惯你必须**立刻戒掉**：
> 1. **一般不可交换（$AB \ne BA$）**：
>    * *几何直觉*：把手里的书平放桌上，比较“先绕竖直轴顺时针转 $90^\circ$，再向前翻转 $90^\circ$”和“先向前翻转 $90^\circ$，再绕竖直轴顺时针转 $90^\circ$”——书的最终朝向完全不同！
>    * *极简代数反例*：取水平剪切 $A = \begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}$ 与 $90^\circ$ 旋转 $B = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$，立刻算出
>
> $$
> AB = \begin{pmatrix} 1 & -1 \\ 1 & 0 \end{pmatrix} \ne \begin{pmatrix} 0 & -1 \\ 1 & 1 \end{pmatrix} = BA.
> $$
>
>    *(也因此，在矩阵代数里 $(A+B)^2 = A^2 + AB + BA + B^2$，千万不要写成 $A^2 + 2AB + B^2$！)*
> 2. **存在非零“零因子”**：$AB = 0$ **绝不意味着** $A = 0$ 或 $B = 0$！例如：
>
> $$
> A = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}, \quad B = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} \implies AB = \begin{pmatrix} 0 & 0 \\ 0 & 0 \end{pmatrix}, \quad \text{但 } BA = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix} \ne 0!
> $$
>
> 3. **没有普遍的消去律**：即使 $AB = AC$ 且 $A \ne 0$，也**不能**随便两边消掉 $A$ 推出 $B = C$！（只有在 $A$ 可逆时，才能通过左乘 $A^{-1}$ 消去。）

*(跨书预告：在《数学分析》[[ma-ch10-s03-chain-rule-hessian-and-taylor|第 10.3 节]] 中，多元复合函数的链式法则 $J_{F \circ G}(x) = J_F(G(x))\, J_G(x)$ 正是线性变换复合的局部版本——矩阵乘法顺序不可交换，正是因为复合函数 $F \circ G$ 与 $G \circ F$ 顺序不可交换！)*

---

## 5. 现实应用与计算建模：内存局部性、分块 BLAS 与千倍算力差

### 5.1 同样的 $AB$，为什么不同视角写出来的代码速度差 250 倍？

在纸面上，视角 ①～⑤ 算的都是同一个矩阵 $C = AB$，浮点乘加次数也都是相同的 $2N^3$ 次。但一旦放到真实计算机里，**硬件缓存（CPU L1/L2 Cache）和内存排布**会让不同写法的耗时天差地别：

* **行主序（Row-Major）内存布局**：在 C/C++ 和 Python NumPy 默认布局下，矩阵的一整**行**在物理内存里是紧挨着连续存放的，CPU 读一个数时会顺手把整条 64 字节缓存行（Cache Line）拉进 L1 缓存；而跨行读一**列** `M2[:, j]` 则每次都要在内存里大幅跳步，频繁触发缓存未命中（Cache Miss）！
* **访存带宽 vs 算术强度（BLAS Level 1 → 2 → 3）**：
  * **视角 ① 逐元素内积（Level 1）**：每算一个元素都要跨步读整列且 Python 调度 $N^2$ 次，最慢；
  * **视角 ④ 秩一外积和（Level 2）**：虽然外积向量化了，但每步 `C += outer(...)` 都要把整张 $N \times N$ 矩阵从内存读出来再写回去一次——$N = 512$ 时高达 $1\text{ GB}$ 内存流量，卡死在内存带宽上；
  * **视角 ② 列组合 vs 视角 ③ 行组合（Level 2）**：行组合连续读写整行 `C[i, :]`，比跨步读写整列 `C[:, j]` 更亲和行主序缓存；
  * **视角 ⑤ 分块 BLAS GEMM（Level 3，`M1 @ M2`）**：把矩阵切成能完整装进 L1/L2 缓存的 $b \times b$ 小子块（Tiling），数据读进缓存一次就被反复乘加几十次，再叠加 CPU SIMD 向量指令，速度直接飙升数百倍！

### 5.2 结合律的算力奇迹：$(U V^T) x$ vs $U (V^T x)$

结合律 $(AB)c = A(Bc)$ 在纯数学上只是平平无奇的等号，但在工程和深度学习里，**把括号打在哪里，直接决定你的程序是 0.05 毫秒秒出结果，还是慢一千倍甚至显存爆炸！**

来看大模型微调 **LoRA（Low-Rank Adaptation）**（[[la-ch14-s03-deep-learning-attention-and-lora|第 14.3 节]]）里的真实前向传播：一个隐藏维 $d = 4096$ 的权重增量被分解为两个极瘦的低秩矩阵 $U, V \in \mathbb{R}^{4096 \times 16}$（秩 $r = 16$），需要计算 $(U V^T) x$：
* **方案 A（先算矩阵乘积 $(U V^T) x$）**：先把 $U V^T$ 展开成硕大的 $4096 \times 4096$ 稠密矩阵（占内存 $128\text{ MB}$，耗费 $2 d^2 r \approx 5.37 \times 10^8$ FLOPs），再乘向量 $x$（$2 d^2 \approx 3.36 \times 10^7$ FLOPs），总计约 **$5.70 \times 10^8$ FLOPs**！
* **方案 B（利用结合律改打括号 $U (V^T x)$）**：先算 $z = V^T x \in \mathbb{R}^{16}$（仅 $2dr$ FLOPs），再算 $Uz \in \mathbb{R}^{4096}$（仅 $2dr$ FLOPs），总计只需 **$4dr = 262{,}144$ FLOPs**！

理论算力直接狂降

$$
\frac{2 d^2 r + 2 d^2}{4 d r} = \frac{d(r + 1)}{2r} = \frac{4096 \times 17}{32} = \mathbf{2{,}176\text{ 倍}}!
$$

### 5.3 Python 实战：四种视角等价验证 + 速度阶梯 + LoRA 括号千倍加速实测

```python
import time
import numpy as np

rng = np.random.default_rng(7)

# =========================================================
# 实验 1：用 4 种视角手写计算 C = AB，验证代数完全等价
# =========================================================
m, p, n = 40, 30, 35
A = rng.standard_normal((m, p))
B = rng.standard_normal((p, n))
C_ref = A @ B

# 视角 1：逐元素内积 (Row-dot-Column)
C_dot = np.zeros((m, n))
for i in range(m):
    for j in range(n):
        C_dot[i, j] = np.dot(A[i, :], B[:, j])

# 视角 2：列视角 —— AB 的第 j 列是 A 各列的线性组合
C_col = np.zeros((m, n))
for j in range(n):
    C_col[:, j] = A @ B[:, j]

# 视角 3：行视角 —— AB 的第 i 行是 B 各行的线性组合
C_row = np.zeros((m, n))
for i in range(m):
    C_row[i, :] = A[i, :] @ B

# 视角 4：列乘行外积叠加 —— sum_k (col_k A)(row_k B)
C_outer = np.zeros((m, n))
for k in range(p):
    C_outer += np.outer(A[:, k], B[k, :])

print("=== 实验 1：四种视角与 A @ B 的最大绝对误差 ===")
print(f"视角 1 (逐元素内积): max|diff| = {np.max(np.abs(C_dot   - C_ref)):.2e}")
print(f"视角 2 (列线性组合): max|diff| = {np.max(np.abs(C_col   - C_ref)):.2e}")
print(f"视角 3 (行线性组合): max|diff| = {np.max(np.abs(C_row   - C_ref)):.2e}")
print(f"视角 4 (秩一外积和): max|diff| = {np.max(np.abs(C_outer - C_ref)):.2e}")

# =========================================================
# 实验 2：512x512 矩阵乘法 —— 内存局部性与分块 BLAS 的速度差距
# =========================================================
N = 512
M1 = rng.standard_normal((N, N))
M2 = rng.standard_normal((N, N))

def bench(fn, repeats=3):
    best = float("inf")
    out = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        out = fn()
        best = min(best, time.perf_counter() - t0)
    return out, best * 1000.0  # 毫秒

def mul_dot():
    C = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            C[i, j] = np.dot(M1[i, :], M2[:, j])     # 视角 1：逐元素内积，跨步读列
    return C

def mul_outer():
    C = np.zeros((N, N))
    for k in range(N):
        C += np.outer(M1[:, k], M2[k, :])            # 视角 4：N 次全矩阵内存读写
    return C

def mul_col():
    C = np.zeros((N, N))
    for j in range(N):
        C[:, j] = M1 @ M2[:, j]                      # 视角 2：跨步读写列 (Row-Major 不友好)
    return C

def mul_row():
    C = np.zeros((N, N))
    for i in range(N):
        C[i, :] = M1[i, :] @ M2                      # 视角 3：连续读写行 (缓存局部性更佳)
    return C

_, t_dot   = bench(mul_dot,         repeats=1)
_, t_outer = bench(mul_outer,       repeats=3)
_, t_col   = bench(mul_col,         repeats=3)
_, t_row   = bench(mul_row,         repeats=3)
_, t_blas  = bench(lambda: M1 @ M2, repeats=10)

print(f"\n=== 实验 2：{N}x{N} 矩阵乘法不同实现耗时对比 ===")
print(f"视角 1 逐元素内积 (2层循环, 跨步列读) : {t_dot:8.2f} ms")
print(f"视角 4 秩一外积和 (1层循环, 高内存流) : {t_outer:8.2f} ms  (快 {t_dot / t_outer:5.1f}x)")
print(f"视角 2 列线性组合 (1层循环, 跨步列写) : {t_col:8.2f} ms  (快 {t_dot / t_col:5.1f}x)")
print(f"视角 3 行线性组合 (1层循环, 连续行写) : {t_row:8.2f} ms  (快 {t_dot / t_row:5.1f}x)")
print(f"视角 5 分块 BLAS  (M1 @ M2, L1/L2复用): {t_blas:8.3f} ms  (快 {t_dot / t_blas:5.0f}x)")

# =========================================================
# 实验 3：结合律的千倍算力奇迹 —— 神经网络低秩层 (U V^T) x vs U (V^T x)
# 模拟大模型单层隐藏维 d = 4096, LoRA 秩 r = 16
# =========================================================
d, r = 4096, 16
U = rng.standard_normal((d, r))
V = rng.standard_normal((d, r))
x = rng.standard_normal(d)

y_bad,  t_bad  = bench(lambda: (U @ V.T) @ x, repeats=5)
y_good, t_good = bench(lambda: U @ (V.T @ x), repeats=20)

flops_bad  = 2 * d * d * r + 2 * d * d
flops_good = 2 * d * r + 2 * d * r

print(f"\n=== 实验 3：低秩层 (U V^T) x vs U (V^T x)  (d={d}, r={r}) ===")
print(f"先乘矩阵 (U @ V.T) @ x : 理论运算 = {flops_bad:>11,d} FLOPs | 实测 = {t_bad:7.3f} ms")
print(f"先乘向量 U @ (V.T @ x) : 理论运算 = {flops_good:>11,d} FLOPs | 实测 = {t_good:7.4f} ms")
print(f"理论算力比 = {flops_bad / flops_good:,.1f}x | 实测加速比 = {t_bad / t_good:,.1f}x")
print(f"两种括号结果最大绝对误差 = {np.max(np.abs(y_bad - y_good)):.2e}")
```

**实测输出解读**：
```text
=== 实验 1：四种视角与 A @ B 的最大绝对误差 ===
视角 1 (逐元素内积): max|diff| = 8.88e-15
视角 2 (列线性组合): max|diff| = 1.07e-14
视角 3 (行线性组合): max|diff| = 8.88e-15
视角 4 (秩一外积和): max|diff| = 7.11e-15

=== 实验 2：512x512 矩阵乘法不同实现耗时对比 ===
视角 1 逐元素内积 (2层循环, 跨步列读) :  1046.90 ms
视角 4 秩一外积和 (1层循环, 高内存流) :   246.10 ms  (快   4.3x)
视角 2 列线性组合 (1层循环, 跨步列写) :    67.09 ms  (快  15.6x)
视角 3 行线性组合 (1层循环, 连续行写) :    47.09 ms  (快  22.2x)
视角 5 分块 BLAS  (M1 @ M2, L1/L2复用):    4.191 ms  (快   250x)

=== 实验 3：低秩层 (U V^T) x vs U (V^T x)  (d=4096, r=16) ===
先乘矩阵 (U @ V.T) @ x : 理论运算 = 570,425,344 FLOPs | 实测 =  49.610 ms
先乘向量 U @ (V.T @ x) : 理论运算 =     262,144 FLOPs | 实测 =  0.0475 ms
理论算力比 = 2,176.0x | 实测加速比 = 1,043.5x
两种括号结果最大绝对误差 = 1.31e-12
```

> [!important] 看懂这三组真实测出的数字！
> 1. **实验 1**：四种视角算出的矩阵与 `A @ B` 在 `float64` 精度下完全一致（差异仅 $10^{-14}$ 级别，源自浮点加法顺序差异）。
> 2. **实验 2**：同样的 $512 \times 512$ 乘法，连续行组合（`47.09 ms`）比跨步列组合（`67.09 ms`）快了约 **42%**；而底层分块 BLAS GEMM（`4.191 ms`）把数据留在高速缓存里反复复用，一举比逐元素内积（`1046.90 ms`）快了 **250 倍**！
> 3. **实验 3**：仅仅是挪动了一对括号，结果分毫不差（误差 `1.31e-12`），耗时却从 **`49.61 ms` 暴跌至 `0.0475 ms`**——实测加速超过 **1,000 倍**，还顺手省掉了 $128\text{ MB}$ 的中间显存！这正是为什么你在 PyTorch 里实现 LoRA 时，**绝不能**在推理前盲目展开临时大矩阵，而要严格计算 `U @ (V.T @ x)`！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（一题三算：三种视角手算乘积并洞察“低秩天花板”）** 设

$$
A = \begin{pmatrix} 1 & 0 \\ 2 & 1 \\ -1 & 3 \end{pmatrix} \in \mathbb{R}^{3 \times 2}, \qquad B = \begin{pmatrix} 2 & -1 & 4 \\ 0 & 3 & 1 \end{pmatrix} \in \mathbb{R}^{2 \times 3}.
$$

   分别用**列视角**、**行视角**与**视角 ④（两张 $3 \times 3$ 秩一外积图层之和）**手算 $AB \in \mathbb{R}^{3 \times 3}$。然后不用求行列式，仅凭列视角说明：为什么 $3 \times 2$ 矩阵乘以 $2 \times 3$ 矩阵得到的 $3 \times 3$ 方阵，永远不可能铺满整个 $\mathbb{R}^3$（必然不可逆）？
   > [!tip]- 思路提示
   > 按列视角，$AB$ 的 3 根列向量全都是 $A$ 那 **2 根**列向量的线性组合——它们全部被关在 $\mathbb{R}^3$ 里一张二维平面上，撑不起三维体积！
2. **（矩阵乘法的“动作直觉”）** 设置换矩阵 $P = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix}$、对角矩阵 $D = \begin{pmatrix} d_1 & 0 & 0 \\ 0 & d_2 & 0 \\ 0 & 0 & d_3 \end{pmatrix}$，以及任意 $3 \times 3$ 矩阵 $A$。**不要写求和符号**，直接用行视角和列视角各用一句话说出 $PA,\; AP,\; DA,\; AD$ 分别对 $A$ 做了什么操作？
   > [!tip]- 思路提示
   > **左乘管行，右乘管列！** $PA$ 交换 $A$ 的第 1、2 行，$AP$ 交换 $A$ 的第 1、2 列；$DA$ 把 $A$ 的第 $i$ 行乘以 $d_i$，$AD$ 把 $A$ 的第 $j$ 列乘以 $d_j$！

### B. 严格证明

3. **（几何构造零因子）** 构造两个非零 $2 \times 2$ 矩阵 $A, B$（要求所有元素都不全是 $0$，且不要直接照抄正文里的例子），使得 $AB = 0$，但 $BA \ne 0$。
   > [!tip]- 思路提示
   > 从列视角思考 $AB = 0$：只要让 $B$ 的每一列都被 $A$ 压成 $0$（例如令 $A$ 把所有向量投影到 $x$ 轴，$B$ 把所有向量映射到 $y$ 轴或令 $A$ 的行与 $B$ 的列处处垂直）即可轻松造出无穷多组反例！
4. **（迹的循环不变性与量子力学的有限维禁令）** 对方阵 $M \in \mathbb{R}^{m \times m}$，定义其**迹（Trace）**为主对角元素之和：$\operatorname{tr}(M) = \sum_{i=1}^m M_{ii}$。
   * (a) 设 $A \in \mathbb{R}^{m \times n}$、$B \in \mathbb{R}^{n \times m}$（注意 $AB$ 是 $m \times m$ 方阵，而 $BA$ 是 $n \times n$ 方阵！）。严格证明：

$$
\operatorname{tr}(AB) = \operatorname{tr}(BA).
$$

   * (b) 利用 (a) 一行证明：不存在任何有限维实（或复）方阵 $A, B \in \mathbb{C}^{n \times n}$ 满足海森堡正则对易关系 $AB - BA = I_n$！（这正是为什么量子力学的位置算符 $\hat{x}$ 与动量算符 $\hat{p}$ 必须在**无限维**函数空间上定义！）
   > [!tip]- 思路提示
   > (a) 直接写出 $\operatorname{tr}(AB) = \sum_{i=1}^m \sum_{k=1}^n A_{ik} B_{ki}$，交换两重有限求和次序并交换标量因子顺序，立刻变成 $\sum_{k=1}^n \sum_{i=1}^m B_{ki} A_{ik} = \operatorname{tr}(BA)$！(b) 两边取迹：左端 $\operatorname{tr}(AB - BA) = \operatorname{tr}(AB) - \operatorname{tr}(BA) = 0$，右端 $\operatorname{tr}(I_n) = n \ge 1$，矛盾！
5. **（分块上三角矩阵的乘积）** 设 $M = \begin{pmatrix} A & B \\ 0 & D \end{pmatrix}$ 与 $N = \begin{pmatrix} E & F \\ 0 & H \end{pmatrix}$ 是维度兼容的分块上三角矩阵（其中 $A, E$ 同尺寸方阵，$D, H$ 同尺寸方阵）。用分块矩阵乘法证明 $MN$ 仍是分块上三角矩阵，并写出它的四个子块表达式。

### C. Python 建模实验

6. **手写分块矩阵乘法（Tiled GEMM）与链式乘法优化**：
   * (a) 用 NumPy 切片手写一个分块矩阵乘法函数 `block_matmul(A, B, bs)`，把 $N \times N$ 矩阵切成 $bs \times bs$ 的小块按公式 $C_{IJ} = \sum_K A_{IK} B_{KJ}$ 累加（测试 $N = 256$、$bs \in \{16, 32, 64\}$），验证它与 `A @ B` 的最大绝对误差 $< 10^{-12}$，并比较不同块大小的耗时变化；
   * (b) 生成三个长方形矩阵 $A \in \mathbb{R}^{2000 \times 10}$、$B \in \mathbb{R}^{10 \times 2000}$、$C \in \mathbb{R}^{2000 \times 20}$，分别计算 `(A @ B) @ C` 与 `A @ (B @ C)`，对比理论 FLOPs 比值与实测加速比！

---

## 下节预告

现在你已经握住了观察线性系统的四副眼镜——尤其是**行视角（左乘做行组合）**与**分块视角**。从下一章 [[la-ch02-s01-gaussian-elimination-and-rref|第 2.1 节：高斯消元、行最简阶梯形（RREF）与主元/自由变量通解结构]] 开始，我们将把《九章算术》和高斯发明的消元术彻底矩阵化，不仅能秒解任何规模的线性方程组，还将顺手把矩阵 $A$ 分解成优雅的下三角与上三角乘积 $A = LU$！
