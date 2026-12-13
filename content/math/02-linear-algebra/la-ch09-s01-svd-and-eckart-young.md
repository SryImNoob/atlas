---
title: "9.1 奇异值分解与低秩逼近"
book: linear-algebra
part: "Part IV"
chapter: "09"
section: "01"
type: section
mastery: todo
aliases:
  - "Singular Value Decomposition"
  - "SVD"
  - "Eckart-Young Theorem"
  - "奇异值分解"
prerequisites:
  - "[[la-ch03-s03-rank-nullity-and-four-subspaces]]"
  - "[[la-ch08-s05-spectral-theorem-and-quadratic-forms]]"
bridges:
  - "[[ma-ch04-s03-continuous-functions-on-compact-sets]]"
  - "[[ma-ch09-s03-l2-convergence-and-parseval]]"
  - "[[ma-ch10-s01-multivariable-limits-and-continuity]]"
  - "[[la-ch14-s03-deep-learning-attention-and-lora]]"
tags:
  - math/linear-algebra
  - math/svd
  - math/low-rank
updated: 2026-12-10
---

# 第 9 章 第 1 节：奇异值分解与最佳低秩逼近（Singular Value Decomposition & the Eckart-Young Theorem）

> [!quote] Gilbert Strang（*Introduction to Linear Algebra*）
> “特征值分解只属于方阵，正交对角化甚至只属于对称阵；而奇异值分解（SVD）对**全世界每一个矩阵**都成立——它把线性代数里最核心的几何、四个基本子空间与数据压缩全部统一在了一张公式里。”

---

## 1. 历史与现实引子：从心理测验表到现代大模型 LoRA

我们在第 8 章刚体会过**谱定理（Spectral Theorem）**的威力：任何实对称矩阵都能找到一组互相垂直的特征向量，把线性变换彻底拆成沿正交轴的纯拉伸。

可现实世界几乎从不给你“实对称方阵”！
* 推荐系统里的“用户 × 电影评分矩阵”是 $1000\text{ 万} \times 5\text{ 万}$ 的长方形矩阵；
* 图像传感器拍出的灰度图是 $1080 \times 1920$ 的矩阵；
* 神经网络里的权重层 $W \in \mathbb{R}^{d_{\text{out}} \times d_{\text{in}}}$ 也常常不是方阵、更不对称。

长方形矩阵根本没有特征值，那它还能找到“天然的正交主轴”吗？

**答案是肯定的，而它的诞生跨越了三个截然不同的领域**：
1. **纯数学的几何发现（1873–1874）**：意大利几何学家**贝尔特拉米（Eugenio Beltrami）**与法国数学家**若尔当（Camille Jordan）**几乎同时独立发现了实方阵的奇异值分解——用两组不同的正交基，把任意双线性型化为对角形。
2. **物理学与心理学的跨界神作（1936）**：理论物理学家 **Carl Eckart** 与心理计量学家 **Gale Young** 面临一个极其接地气的难题：心理学实验测出了一张庞大的“受试者 × 题目得分”矩阵，怎么用一个**极低秩的简化模型**去最好地逼近这张充满噪声的大表？1936 年，他们发表了传世的 **Eckart-Young 定理**（其实德国分析学家 Erhard Schmidt 早在 1907 年就在积分算子的无限维空间里证明了它的分析学前身！）。
3. **数值计算革命与 AI 时代（1965–今天）**：1965 年，**Gene Golub 与 William Kahan** 设计出数值极其稳定的双对角化 SVD 算法，让计算机可以精准分解任意大矩阵。从那以后，SVD 成为 **PCA 主成分分析、图像压缩、信号去噪、搜索引擎语义检索（LSI）** 的底层引擎——直到今天，大语言模型中最火的参数高效微调技术 **LoRA（Low-Rank Adaptation）**，其数学信仰依然来自这一节要证明的核心事实：**现实世界的高维矩阵，本质上往往藏着极低秩的主结构。**

---

## 2. 背景补给站：正交矩阵、对称谱定理与两种矩阵范数

> [!info]- 背景补给（前置线性代数与分析学速查）：本节用到的 4 块基石
> 1. **正交矩阵（Orthogonal Matrix）**：方阵 $Q \in \mathbb{R}^{n \times n}$ 满足 $Q^T Q = Q Q^T = I_n$（列向量构成 $\mathbb{R}^n$ 的标准正交基）。它的几何意义是**刚体运动（旋转或反射）**，严格保持长度与夹角：对一切 $x \in \mathbb{R}^n$，有 $\|Qx\|_2 = \|x\|_2$。
> 2. **半正定与实对称谱定理（[[la-ch08-s05-spectral-theorem-and-quadratic-forms|第 8.5 节]]）**：对**任意**矩阵 $A \in \mathbb{R}^{m \times n}$，矩阵 $A^T A \in \mathbb{R}^{n \times n}$ 自动满足两件事：
>    * **实对称**：$(A^T A)^T = A^T A$；
>    * **半正定**：对一切 $x \in \mathbb{R}^n$，$x^T (A^T A) x = (Ax)^T (Ax) = \|Ax\|_2^2 \ge 0$。
>    因此由实对称谱定理，$A^T A$ 必有 $n$ 个**非负实特征值** $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_n \ge 0$，以及对应的标准正交特征向量基 $\{v_1, \dots, v_n\}$。
> 3. **维数公式 / 秩-零化度定理（[[la-ch03-s03-rank-nullity-and-four-subspaces|第 3.3 节]]）**：对任意 $B \in \mathbb{R}^{m \times n}$，$\operatorname{rank}(B) + \dim \mathcal{N}(B) = n$。如果两个子空间 $W_1, W_2 \subseteq \mathbb{R}^n$ 满足 $\dim W_1 + \dim W_2 > n$，它们的交集 $W_1 \cap W_2$ 必包含**非零向量**！（这正是下面证明 Eckart-Young 定理的神来之笔。）
> 4. **两种最常用的矩阵范数（[[la-ch12-s01-operator-norms-and-schatten-norms|第 12.1 节]]）**：
>    * **谱范数（算子 2-范数 / Spectral Norm）**：矩阵对单位向量的最大拉伸倍数
>
> $$
> \|A\|_2 = \max_{\|x\|_2 = 1} \|Ax\|_2.
> $$
>
>      *(跨书衔接：为什么“最大值”一定能取到？因为单位球面 $S^{n-1} = \{x : \|x\|_2 = 1\}$ 是有界闭集即紧集，连续函数 $x \mapsto \|Ax\|_2$ 在紧集上必达最大值——这正是《数学分析》[[ma-ch04-s03-continuous-functions-on-compact-sets|Weierstrass 极值定理]]！)*
>    * **Frobenius 范数（能量范数）**：把矩阵拉成一条长向量后的欧氏长度
>
> $$
> \|A\|_F = \sqrt{\sum_{i=1}^m \sum_{j=1}^n A_{ij}^2} = \sqrt{\operatorname{tr}(A^T A)}.
> $$
>
>    **关键不变性**：左乘或右乘正交矩阵**不改变**这两种范数：$\|U A V^T\|_2 = \|A\|_2$ 且 $\|U A V^T\|_F = \|A\|_F$。

---

## 3. 几何直觉：任何线性变换都是一次“旋转 → 拉伸 → 再旋转”

在写公式之前，先在脑子里建立一幅永远忘不掉的几何图像。

随便拿一个矩阵 $A \in \mathbb{R}^{m \times n}$，把输入空间 $\mathbb{R}^n$ 里的**单位球面**（2D 里就是单位圆 $\|x\|_2 = 1$）扔进 $A$ 里做映射，输出空间 $\mathbb{R}^m$ 里会得到什么图形？

答案是一个**超椭球（Hyperellipsoid）**！
* 那些在输入空间里**互相垂直**、经过 $A$ 映射之后在输出空间里**依然互相垂直**的特殊单位方向，就是**右奇异向量（Right Singular Vectors）** $v_1, v_2, \dots, v_n$；
* 它们被映射到输出空间超椭球的各条**半主轴**，方向单位向量是**左奇异向量（Left Singular Vectors）** $u_1, u_2, \dots, u_r$，而半主轴的长度就是**奇异值（Singular Values）** $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_r > 0$！

用一句方程写出来，就是整节最核心的关系：

$$
A v_i = \sigma_i u_i \quad (i = 1, \dots, r), \qquad A v_i = 0 \quad (i = r+1, \dots, n).
$$

把它拼成矩阵，就是 $A V = U \Sigma$；由于 $V$ 正交（$V^{-1} = V^T$），立刻得到：

$$
A = U \Sigma V^T.
$$

看它的动作拆解，对任意输入向量 $x$：
1. **$V^T x$**：在输入空间做一次**旋转/反射**，把坐标对齐到主轴基 $\{v_i\}$；
2. **$\Sigma (V^T x)$**：沿着各条正交主轴做纯粹的**独立缩放**（乘以 $\sigma_i$，并把维度从 $n$ 嵌入/投影到 $m$）；
3. **$U (\Sigma V^T x)$**：在输出空间做一次**旋转/反射**，把拉伸后的椭球摆到最终朝向。

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 奇异值分解存在性定理（Existence of SVD）

> [!abstract] 定理 9.1.1（奇异值分解定理 / Singular Value Decomposition）
> 设 $A \in \mathbb{R}^{m \times n}$ 是任意实矩阵，秩为 $r = \operatorname{rank}(A)$。则存在：
> * 正交矩阵 $U = [u_1, \dots, u_m] \in \mathbb{R}^{m \times m}$；
> * 正交矩阵 $V = [v_1, \dots, v_n] \in \mathbb{R}^{n \times n}$；
> * 对角形矩阵 $\Sigma \in \mathbb{R}^{m \times n}$，其主对角线前 $r$ 个元素为严格正实数 $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_r > 0$，其余位置全为 $0$，
>
> 使得：
>
> $$
> A = U \Sigma V^T = \sum_{i=1}^r \sigma_i u_i v_i^T.
> $$
>
> 其中 $\sigma_1, \dots, \sigma_r$ 由 $A$ **唯一确定**，称为 $A$ 的非零**奇异值（Singular Values）**。

> [!tip] 草稿思维（Scratchwork：怎么从零构造出 $U, \Sigma, V$？）
> 假装我们已经有了 $A = U \Sigma V^T$，把它两边做个“自乘”来倒推 $V$ 和 $\Sigma$：
>
> $$
> A^T A = (V \Sigma^T U^T)(U \Sigma V^T) = V (\Sigma^T \Sigma) V^T.
> $$
>
> 看见了吗？！$U^T U = I_m$ 自动消掉了！剩下的 $A^T A = V (\Sigma^T \Sigma) V^T$ 正是实对称半正定矩阵 $A^T A$ 的**正交谱分解**！
> * 这直接暴露了构造秘诀：
>   1. 先对实对称半正定矩阵 $A^T A$ 用谱定理，拿到非负特征值 $\lambda_1 \ge \dots \ge \lambda_r > 0 = \lambda_{r+1} = \dots = \lambda_n$ 和标准正交特征向量 $v_1, \dots, v_n$；
>   2. 令 $\sigma_i = \sqrt{\lambda_i}$；
>   3. 对于 $i \le r$，想要 $A v_i = \sigma_i u_i$，那就直接**定义** $u_i = \frac{1}{\sigma_i} A v_i$！
>   4. 唯一需要验算的悬念是：**这样定义出来的 $u_1, \dots, u_r$ 真的自动两两正交且为单位向量吗？** 算一下内积 $u_i^T u_j$ 就大功告成了！

> [!example]- 正式证明（点击展开自测）
> 矩阵 $A^T A \in \mathbb{R}^{n \times n}$ 实对称且半正定。由实对称谱定理（[[la-ch08-s05-spectral-theorem-and-quadratic-forms|第 8.5 节]]），存在 $\mathbb{R}^n$ 的标准正交基 $\{v_1, \dots, v_n\}$ 及降序排列的非负实特征值 $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_n \ge 0$，使得
>
> $$
> A^T A v_i = \lambda_i v_i \quad (i = 1, \dots, n).
> $$
>
> **步骤 1：确认正特征值个数恰好等于 $r = \operatorname{rank}(A)$。**
> 对任意 $x \in \mathbb{R}^n$，有 $A^T A x = 0 \iff x^T A^T A x = \|Ax\|_2^2 = 0 \iff Ax = 0$。故 $\mathcal{N}(A^T A) = \mathcal{N}(A)$，由秩-零化度定理得 $\operatorname{rank}(A^T A) = \operatorname{rank}(A) = r$。因此恰好有 $r$ 个严格正特征值：
>
> $$
> \lambda_1 \ge \dots \ge \lambda_r > 0, \qquad \lambda_{r+1} = \dots = \lambda_n = 0.
> $$
>
> 令 $\sigma_i = \sqrt{\lambda_i} > 0$（$1 \le i \le r$）。当 $i > r$ 时，$\|A v_i\|_2^2 = v_i^T A^T A v_i = \lambda_i = 0$，故 $A v_i = 0$。
>
> **步骤 2：构造标准正交组 $\{u_1, \dots, u_r\}$。**
> 对 $i = 1, \dots, r$，定义 $u_i = \frac{1}{\sigma_i} A v_i \in \mathbb{R}^m$。对任意 $1 \le i, j \le r$，计算内积：
>
> $$
> u_i^T u_j = \frac{1}{\sigma_i \sigma_j} (A v_i)^T (A v_j) = \frac{1}{\sigma_i \sigma_j} v_i^T (A^T A v_j) = \frac{\lambda_j}{\sigma_i \sigma_j} (v_i^T v_j) = \frac{\sigma_j^2}{\sigma_i \sigma_j} \delta_{ij} = \delta_{ij}.
> $$
>
> 因此 $\{u_1, \dots, u_r\}$ 恰好是 $\mathbb{R}^m$ 中的**标准正交向量组**！
>
> **步骤 3：扩充为 $\mathbb{R}^m$ 的标准正交基并验证分解。**
> 若 $r < m$，用 Gram-Schmidt 正交化将 $\{u_1, \dots, u_r\}$ 扩充为 $\mathbb{R}^m$ 的标准正交基 $\{u_1, \dots, u_r, u_{r+1}, \dots, u_m\}$。令 $U = [u_1, \dots, u_m]$、$V = [v_1, \dots, v_n]$，令 $\Sigma \in \mathbb{R}^{m \times n}$ 仅在 $(i, i)$（$1 \le i \le r$）处为 $\sigma_i$，其余为 $0$。
>
> 逐列比较 $AV$ 与 $U\Sigma$：
> * 前 $r$ 列：$(AV)_i = A v_i = \sigma_i u_i = (U\Sigma)_i$；
> * 后 $n - r$ 列：$(AV)_i = A v_i = 0 = (U\Sigma)_i$。
> 故 $AV = U\Sigma$。右乘 $V^T$（因 $V$ 正交，$V V^T = I_n$）得
>
> $$
> A = U \Sigma V^T = \sum_{i=1}^r \sigma_i u_i v_i^T.
> $$
>
> 最后，若 $A = \tilde{U}\tilde{\Sigma}\tilde{V}^T$ 是任意 SVD，则 $A^T A = \tilde{V}(\tilde{\Sigma}^T \tilde{\Sigma})\tilde{V}^T$，说明 $\tilde{\sigma}_i^2$ 必为 $A^T A$ 的非零特征值，故奇异值 $\sigma_1 \ge \dots \ge \sigma_r$ 唯一确定。 $\blacksquare$

### SVD 与 Strang 四个基本子空间的完美大一统

由上面的证明，SVD 顺手把 [[la-ch03-s03-rank-nullity-and-four-subspaces|四个基本子空间]] 的**标准正交基**一次性全交给了你：

| 基本子空间 | 维数 | 由 SVD 直接给出的标准正交基 | 几何角色 |
| :--- | :---: | :--- | :--- |
| 列空间 $\mathcal{C}(A) \subseteq \mathbb{R}^m$ | $r$ | $\{u_1, \dots, u_r\}$ | 输出椭球所在的子空间 |
| 左零空间 $\mathcal{N}(A^T) \subseteq \mathbb{R}^m$ | $m - r$ | $\{u_{r+1}, \dots, u_m\}$ | 与列空间正交的不可达方向 |
| 行空间 $\mathcal{C}(A^T) \subseteq \mathbb{R}^n$ | $r$ | $\{v_1, \dots, v_r\}$ | 真正被映射到非零输出的输入方向 |
| 零空间 $\mathcal{N}(A) \subseteq \mathbb{R}^n$ | $n - r$ | $\{v_{r+1}, \dots, v_n\}$ | 被 $A$ 彻底压扁成 $0$ 的输入方向 |

### 手算全过程示范（非方阵 $3 \times 2$，整数奇异值！）

求非方阵 $A = \begin{pmatrix} 3 & 2 \\ 2 & 3 \\ 2 & -2 \end{pmatrix}$ 的完整奇异值分解：

1. **算 $A^T A$**：

$$
A^T A = \begin{pmatrix} 3 & 2 & 2 \\ 2 & 3 & -2 \end{pmatrix}\begin{pmatrix} 3 & 2 \\ 2 & 3 \\ 2 & -2 \end{pmatrix} = \begin{pmatrix} 17 & 8 \\ 8 & 17 \end{pmatrix}.
$$

2. **求特征值与右奇异向量**：特征方程 $(17 - \lambda)^2 - 64 = 0 \implies \lambda_1 = 25, \; \lambda_2 = 9$。
   于是奇异值 $\sigma_1 = 5, \; \sigma_2 = 3$；对应单位特征向量为：

$$
v_1 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ 1 \end{pmatrix}, \qquad v_2 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \end{pmatrix}.
$$

3. **算左奇异向量并补全 $\mathcal{N}(A^T)$**：

$$
u_1 = \frac{1}{5} A v_1 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ 1 \\ 0 \end{pmatrix}, \qquad u_2 = \frac{1}{3} A v_2 = \frac{1}{3\sqrt{2}}\begin{pmatrix} 1 \\ -1 \\ 4 \end{pmatrix}.
$$

   再找一个与 $u_1, u_2$ 都正交的单位向量（即左零空间基）：解 $x_1 + x_2 = 0$ 且 $x_1 - x_2 + 4x_3 = 0$，取 $(2, -2, -1)^T$ 归一化得 $u_3 = \frac{1}{3}\begin{pmatrix} 2 \\ -2 \\ -1 \end{pmatrix}$。
4. **写出完整分解**：

$$
A = \underbrace{\begin{pmatrix} \frac{1}{\sqrt{2}} & \frac{1}{3\sqrt{2}} & \frac{2}{3} \\ \frac{1}{\sqrt{2}} & -\frac{1}{3\sqrt{2}} & -\frac{2}{3} \\ 0 & \frac{4}{3\sqrt{2}} & -\frac{1}{3} \end{pmatrix}}_{U} \underbrace{\begin{pmatrix} 5 & 0 \\ 0 & 3 \\ 0 & 0 \end{pmatrix}}_{\Sigma} \underbrace{\begin{pmatrix} \frac{1}{\sqrt{2}} & \frac{1}{\sqrt{2}} \\ \frac{1}{\sqrt{2}} & -\frac{1}{\sqrt{2}} \end{pmatrix}}_{V^T} = 5 u_1 v_1^T + 3 u_2 v_2^T.
$$

   你可以心算验证：只保留第一项 $A_1 = 5 u_1 v_1^T = \begin{pmatrix} 2.5 & 2.5 \\ 2.5 & 2.5 \\ 0 & 0 \end{pmatrix}$ 时，残差 $A - A_1 = 3 u_2 v_2^T$ 的谱范数正好是 $\sigma_2 = 3$！

---

### 4.2 最佳低秩逼近定理（Eckart-Young-Mirsky Theorem）

把 $A = \sum_{i=1}^r \sigma_i u_i v_i^T$ 看作 $r$ 张**秩一图层（Rank-1 Layers）**的叠加，且按重要性 $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_r$ 排好了队。

如果我只允许你保留最多 $k$ 层（即找一个秩不超过 $k$ 的矩阵 $B$ 来压缩 $A$），**直接“咔嚓”砍掉后面小奇异值得到的截断 SVD $A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$，真的是全世界最优的压缩方案吗？** 难道不存在某种狡猾的非正交组合，比截断 SVD 误差更小？

> [!abstract] 定理 9.1.2（Eckart-Young-Mirsky 最佳低秩逼近定理）
> 设 $A = \sum_{i=1}^r \sigma_i u_i v_i^T \in \mathbb{R}^{m \times n}$，令 $1 \le k < r$，并定义截断 SVD 矩阵 $A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$（显然 $\operatorname{rank}(A_k) = k$）。那么对**任意**满足 $\operatorname{rank}(B) \le k$ 的矩阵 $B \in \mathbb{R}^{m \times n}$，同时有：
> 1. **（谱范数最优）** $\|A - B\|_2 \ge \|A - A_k\|_2 = \sigma_{k+1}$；
> 2. **（Frobenius 范数最优）** $\|A - B\|_F \ge \|A - A_k\|_F = \sqrt{\sum_{i=k+1}^r \sigma_i^2}$。

> [!tip] 草稿思维（Scratchwork：3 行证明谱范数版的核心妙招！）
> 要证 $\|A - B\|_2 \ge \sigma_{k+1}$，按谱范数定义 $\|A - B\|_2 = \max_{\|x\|_2 = 1} \|(A - B)x\|_2$，我们只需要**抓出一个特定的单位向量 $x$**，满足 $\|(A - B)x\|_2 \ge \sigma_{k+1}$ 就赢了！
>
> 怎么让讨厌的陌生矩阵 $B$ 彻底消失？**让 $x$ 落进 $B$ 的零空间 $\mathcal{N}(B)$ 里**，这样 $Bx = 0$，瞬间变成算 $\|Ax\|_2$！
> 又怎么保证 $\|Ax\|_2 \ge \sigma_{k+1}$？如果 $x$ 同时落在前 $k+1$ 个右奇异向量张成的子空间 $W = \operatorname{span}\{v_1, \dots, v_{k+1}\}$ 里，那么 $A$ 对 $W$ 里**任何一个单位向量**的拉伸倍数都至少是 $\sigma_{k+1}$！
>
> **最后只剩一个问题**：$\mathcal{N}(B)$ 和 $W$ 一定有非零交集吗？数一数维数！
> * $\dim W = k + 1$；
> * 因为 $\operatorname{rank}(B) \le k$，由秩-零化度定理，$\dim \mathcal{N}(B) = n - \operatorname{rank}(B) \ge n - k$；
> * 两者的维数之和 $\ge (k + 1) + (n - k) = n + 1 > n$！
> 它们在 $n$ 维空间里**挤不下，必然相交于至少一条非零直线**！收工！

> [!example]- 正式证明（谱范数版严格证明，点击展开自测）
> **第一步：计算截断 SVD 的误差 $\|A - A_k\|_2$。**
> 由于 $A - A_k = \sum_{i=k+1}^r \sigma_i u_i v_i^T = U \Sigma_{\text{tail}} V^T$（其中 $\Sigma_{\text{tail}}$ 对角元为 $0, \dots, 0, \sigma_{k+1}, \dots, \sigma_r$）。由谱范数的正交不变性，
>
> $$
> \|A - A_k\|_2 = \|\Sigma_{\text{tail}}\|_2 = \max_{\|y\|_2 = 1} \sqrt{\sum_{i=k+1}^r \sigma_i^2 y_i^2} = \sigma_{k+1}
> $$
>
> （当 $y = e_{k+1}$，即原空间 $x = v_{k+1}$ 时取到等号）。
>
> **第二步：证明任意 $\operatorname{rank}(B) \le k$ 均有 $\|A - B\|_2 \ge \sigma_{k+1}$。**
> 考虑两个子空间：$W = \operatorname{span}\{v_1, \dots, v_{k+1}\} \subseteq \mathbb{R}^n$ 与 $\mathcal{N}(B) \subseteq \mathbb{R}^n$。
> 因 $\{v_1, \dots, v_{k+1}\}$ 标准正交，故 $\dim W = k + 1$。由秩-零化度定理，$\dim \mathcal{N}(B) = n - \operatorname{rank}(B) \ge n - k$。因此：
>
> $$
> \dim W + \dim \mathcal{N}(B) \ge (k + 1) + (n - k) = n + 1 > n.
> $$
>
> 由子空间维数公式 $\dim(W \cap \mathcal{N}(B)) = \dim W + \dim \mathcal{N}(B) - \dim(W + \mathcal{N}(B)) \ge (n+1) - n = 1$，必存在**单位向量** $x \in W \cap \mathcal{N}(B)$（$\|x\|_2 = 1$）。
>
> 因为 $x \in W$，可写成 $x = \sum_{i=1}^{k+1} \alpha_i v_i$，且 $\sum_{i=1}^{k+1} \alpha_i^2 = \|x\|_2^2 = 1$。又因为 $x \in \mathcal{N}(B)$ 有 $Bx = 0$，于是：
>
> $$
> \|A - B\|_2^2 \ge \|(A - B)x\|_2^2 = \|Ax\|_2^2 = \left\|\sum_{i=1}^{k+1} \alpha_i \sigma_i u_i\right\|_2^2 = \sum_{i=1}^{k+1} \alpha_i^2 \sigma_i^2 \ge \sigma_{k+1}^2 \sum_{i=1}^{k+1} \alpha_i^2 = \sigma_{k+1}^2,
> $$
>
> 其中倒数第二步利用了 $\{u_1, \dots, u_{k+1}\}$ 标准正交（勾股定理）以及 $\sigma_1 \ge \dots \ge \sigma_{k+1}$。两边开方即得 $\|A - B\|_2 \ge \sigma_{k+1} = \|A - A_k\|_2$。 $\blacksquare$
>
> *(注：Frobenius 范数版的完整证明利用 Weyl 奇异值不等式 $\sigma_{i+j-1}(X+Y) \le \sigma_i(X) + \sigma_j(Y)$，留作思考题第 4 题，并在 [[la-ch08-s06-rayleigh-quotient-and-courant-fischer|第 8.6 节：Courant-Fischer 定理]] 提供配套工具。)*

> [!tip] 跨书深层共鸣：有限维 SVD ↔ 无限维傅里叶级数
> 对比一下：
> * 在有限维矩阵空间，**Eckart-Young 定理**说：保留前 $k$ 个奇异值分量的截断 SVD，是能量（Frobenius 范数）意义下的最佳秩 $k$ 逼近；
> * 在《数学分析》[[ma-ch09-s03-l2-convergence-and-parseval|第 9.3 节]] 的无限维函数空间 $L^2[-\pi, \pi]$ 里，保留前 $k$ 项三角基的**傅里叶部分和**，是 $L^2$ 能量意义下的最佳逼近，其能量守恒 $\sum c_k^2 = \|f\|_{L^2}^2$（Parseval 等式）与 SVD 的 $\|A\|_F^2 = \sum_{i=1}^r \sigma_i^2$ 简直是同一个灵魂！

---

## 5. 现实应用与 Python 建模实战：几何可视化、图像压缩与 LoRA 直觉

在工程世界里，SVD 至少同时在做 4 件大事：
1. **图像与矩阵压缩**：存储原矩阵 $A \in \mathbb{R}^{m \times n}$ 需要 $mn$ 个浮点数；存储截断 SVD $A_k$ 只需存 $k$ 组 $(u_i, \sigma_i, v_i)$，共 $k(m + n + 1)$ 个数。当 $k \ll \min(m, n)$ 时压缩率高达 10 倍以上。
2. **自动降噪（Spectral Denoising）**：真实信号往往集中在少数大奇异值里，而随机白噪声的能量均匀铺在所有小奇异值上——截断 SVD 在压缩的同时，天然把大部分噪声滤掉了！
3. **数值病态诊断（条件数）**：方阵 $A$ 的 2-范数条件数 $\kappa_2(A) = \sigma_1 / \sigma_n$（[[la-ch12-s02-condition-number-and-backward-stability|第 12.2 节]]）直接告诉你：输入端 $10^{-16}$ 的微小舍入误差，经过 $A^{-1}$ 最多会被放大多少倍。
4. **大模型微调（LoRA）**：微调一个 $4096 \times 4096$ 的 Transformer 权重矩阵需要更新 $1677\text{ 万}$ 个参数；LoRA 假设权重更新量 $\Delta W \approx B A$ 是低秩的（比如秩 $k = 8$），只需训练 $2 \times 4096 \times 8 \approx 6.5\text{ 万}$ 个参数（不到 **0.4%**！），背后正是低秩近似的思想。

### Python 实战：2D 几何椭球映射 + 120×120 含噪图像低秩逼近与定理验证

下面代码无需任何外部图片文件，在 Mac 终端直接运行即可（需安装 `numpy` 与 `matplotlib`）：

```python
import numpy as np
import matplotlib.pyplot as plt

# =========================================================
# 实验 1：可视化 2D 非对称矩阵的 SVD 几何意义（单位圆 -> 旋转椭圆）
# =========================================================
A2 = np.array([[2.0, 1.0],
               [0.5, 1.5]])
U2, s2, Vt2 = np.linalg.svd(A2)
V2 = Vt2.T

print(f"2x2 矩阵奇异值: sigma_1 = {s2[0]:.4f}, sigma_2 = {s2[1]:.4f}")
print(f"条件数 kappa_2(A2) = sigma_1 / sigma_2 = {s2[0] / s2[1]:.4f}")

theta = np.linspace(0, 2 * np.pi, 300)
circle = np.vstack([np.cos(theta), np.sin(theta)])
ellipse = A2 @ circle

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
axes[0].plot(circle[0], circle[1], lw=1.8)
axes[0].quiver([0, 0], [0, 0], V2[0], V2[1], angles="xy", scale_units="xy",
               scale=1, color=["crimson", "navy"])
axes[0].set_aspect("equal"); axes[0].set_xlim(-1.5, 1.5); axes[0].set_ylim(-1.5, 1.5)
axes[0].grid(alpha=0.25); axes[0].set_title(r"输入空间 $\mathbb{R}^2$：单位圆与右奇异向量 $v_1, v_2$")

axes[1].plot(ellipse[0], ellipse[1], lw=1.8)
axes[1].quiver([0, 0], [0, 0], s2 * U2[0], s2 * U2[1], angles="xy", scale_units="xy",
               scale=1, color=["crimson", "navy"])
axes[1].set_aspect("equal"); axes[1].set_xlim(-2.8, 2.8); axes[1].set_ylim(-2.8, 2.8)
axes[1].grid(alpha=0.25); axes[1].set_title(r"输出空间 $\mathbb{R}^2$：椭圆与主轴 $\sigma_1 u_1, \sigma_2 u_2$")
plt.tight_layout(); plt.show()

# =========================================================
# 实验 2：对含噪声的 120x120 图像矩阵做 SVD 压缩，数值验证 Eckart-Young 定理
# =========================================================
rng = np.random.default_rng(42)
n = 120
grid = np.linspace(-3, 3, n)
X, Y = np.meshgrid(grid, grid)
R = np.sqrt(X**2 + Y**2)

# 构造带有清晰几何结构 + 轻微高斯白噪声的 120x120 图像矩阵
img = (
    np.exp(-0.3 * R**2) * np.cos(2.5 * R)
    + 0.4 * np.sin(1.8 * X) * np.cos(1.2 * Y)
    + 0.25 * ((np.abs(X - 1.2) < 0.35) & (np.abs(Y + 0.8) < 1.1)).astype(float)
    + 0.03 * rng.standard_normal((n, n))
)

U, s, Vt = np.linalg.svd(img, full_matrices=False)
total_energy = np.sum(s**2)

print("\n前 10 个奇异值（注意在第 5~6 个之后的“悬崖”——那里是信号与噪声的分界线！）:")
print(np.round(s[:10], 4))

print("\n--- Eckart-Young 定理数值验证 ---")
for k in [1, 3, 6, 12, 25]:
    Ak = (U[:, :k] * s[:k]) @ Vt[:k, :]
    err_2 = np.linalg.norm(img - Ak, ord=2)
    err_f = np.linalg.norm(img - Ak, ord="fro")
    theory_2 = s[k]                           # 理论谱范数误差 = sigma_{k+1}
    theory_f = np.sqrt(np.sum(s[k:]**2))      # 理论 Frobenius 误差
    energy_pct = np.sum(s[:k]**2) / total_energy * 100
    storage_pct = (k * (2 * n + 1)) / (n * n) * 100
    print(
        f"k={k:2d} | ||A-Ak||_2={err_2:.6f} (σ_{k+1}={theory_2:.6f}) | "
        f"||A-Ak||_F={err_f:.6f} (理论={theory_f:.6f}) | "
        f"保留能量={energy_pct:5.2f}% | 存储仅需={storage_pct:5.2f}%"
    )
```

**实测输出解读**：
```text
2x2 矩阵奇异值: sigma_1 = 2.5583, sigma_2 = 0.9772
条件数 kappa_2(A2) = sigma_1 / sigma_2 = 2.6180

前 10 个奇异值（注意在第 5~6 个之后的“悬崖”——那里是信号与噪声的分界线！）:
[32.3585 21.0574 11.3166  5.2734  2.1828  0.6322  0.6151  0.5933  0.585   0.5761]

--- Eckart-Young 定理数值验证 ---
k= 1 | ||A-Ak||_2=21.057428 (σ_2=21.057428)  | ||A-Ak||_F=24.820484 (理论=24.820484) | 保留能量=62.96% | 存储仅需= 1.67%
k= 3 | ||A-Ak||_2=5.273391  (σ_4=5.273391)   | ||A-Ak||_F=6.676441  (理论=6.676441)  | 保留能量=97.32% | 存储仅需= 5.02%
k= 6 | ||A-Ak||_2=0.615055  (σ_7=0.615055)   | ||A-Ak||_F=3.406135  (理论=3.406135)  | 保留能量=99.30% | 存储仅需=10.04%
k=12 | ||A-Ak||_2=0.544238  (σ_13=0.544238)  | ||A-Ak||_F=3.093493  (理论=3.093493)  | 保留能量=99.42% | 存储仅需=20.08%
k=25 | ||A-Ak||_2=0.461308  (σ_26=0.461308)  | ||A-Ak||_F=2.490992  (理论=2.490992)  | 保留能量=99.63% | 存储仅需=41.84%
```
> [!important] 看见“谱悬崖”了吗？
> 仅用 **10.04%** 的存储量（$k = 6$），我们就留住了整张图像 **99.30%** 的能量！再往后从 $k = 6$ 到 $k = 25$，存储量暴涨 4 倍，能量只多了 0.33%——因为 $s_6 \approx 0.63$ 之后全是平缓拖尾的高斯白噪声地板（随机矩阵理论里的 Marchenko-Pastur 分布特征）。**低秩截断不仅省空间，还顺手完成了降噪！**

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练
1. **（对称阵的 SVD vs 特征值分解）** 设实对称矩阵 $A \in \mathbb{R}^{n \times n}$ 的特征值为 $\lambda_1, \dots, \lambda_n$（可能有负数！）。它的奇异值 $\sigma_i$ 和特征值 $\lambda_i$ 是什么关系？如果 $\lambda_j < 0$，左右奇异向量 $u_j$ 和 $v_j$ 之间相差一个什么符号？
2. **（手算 SVD）** 对非方阵 $A = \begin{pmatrix} 1 & 1 & 0 \\ 0 & 1 & 1 \end{pmatrix}$ 手动求完整 SVD（$U, \Sigma, V$），并写出它的四个基本子空间的标准正交基。
   > [!tip]- 思路提示
   > 这是“胖矩阵”（$2 \times 3$），算 $2 \times 2$ 的 $A A^T = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$ 比算 $3 \times 3$ 的 $A^T A$ 快得多！先求出 $u_1, u_2$ 和 $\sigma_1 = \sqrt{3}, \sigma_2 = 1$，再用 $v_i = \frac{1}{\sigma_i} A^T u_i$ 算出前两个右奇异向量，最后补一个正交向量 $v_3 \in \mathcal{N}(A)$。

### B. 严格证明
3. **（最小奇异值与矩阵可逆的距离）** 设 $A \in \mathbb{R}^{n \times n}$ 是可逆方阵，奇异值为 $\sigma_1 \ge \dots \ge \sigma_n > 0$。利用 Eckart-Young 定理（取 $k = n - 1$）证明：

$$
\min_{\det(B) = 0} \|A - B\|_2 = \sigma_n.
$$

   *(极其深刻的几何含义：最小奇异值 $\sigma_n$ 恰好等于 $A$ 到“奇异（不可逆）矩阵集合”的精确距离！)*
4. **（能量守恒与 Frobenius 范数）** 证明对任意矩阵 $A \in \mathbb{R}^{m \times n}$，都有 $\|A\|_F^2 = \sum_{i=1}^r \sigma_i^2$，且若 $A$ 为方阵，有 $|\det(A)| = \prod_{i=1}^n \sigma_i$（用几何“超椭球体积”解释这个等式！）。
5. **（为什么不能用 $A^T A$ 做高精度数值计算？）** 虽然定理 9.1.1 的证明从 $A^T A$ 出发非常优美，但在数值计算中直接算 $A^T A$ 求特征值往往是大忌。请结合条件数证明 $\kappa_2(A^T A) = \kappa_2(A)^2$，并说明当 $\kappa_2(A) = 10^9$ 时，在 `float64`（精度约 $10^{-16}$）下显式构造 $A^T A$ 会发生什么灾难？（提示：对比 [[ma-ch01-s03-completeness-and-supremum|《数学分析》第 1.3 节]] 的 `float64` 机器精度！）

### C. Python 建模实验
6. 修改实验 2 的代码，额外保存一份**无噪声的纯净原图 `img_clean`**，然后画出横轴 $k = 1, 2, \dots, 40$、纵轴为**重建图相对纯净原图的真实误差** $\|A_k - \text{img\_clean}\|_F$ 的曲线。观察这条曲线是不是先下降、在 $k \approx 5\text{–}6$ 达到最低点、随后**反而上升**？——用 SVD 亲眼见证机器学习里的“**欠拟合 → 最佳低秩 → 过拟合噪声**”U 形曲线！

---

## 下节预告

一旦手里有了 SVD，哪怕矩阵不是方阵、甚至不可逆，我们也能定义出它最完美的“伪逆矩阵” $A^+ = V \Sigma^+ U^T$。下一节 [[la-ch09-s02-pseudoinverse-and-polar-decomposition|第 9.2 节：Moore-Penrose 广义逆与极分解]] 将展示如何用 SVD 一锤定音解决所有欠定/超定最小二乘问题，并揭示矩阵与复数极坐标 $z = r e^{i\theta}$ 之间惊人的类比。
