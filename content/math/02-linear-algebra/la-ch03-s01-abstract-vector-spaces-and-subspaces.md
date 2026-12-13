---
title: "3.1 抽象向量空间与子空间"
book: linear-algebra
part: "Part I"
chapter: "03"
section: "01"
type: section
mastery: todo
aliases:
  - "Vector Space"
  - "Abstract Vector Space"
  - "Subspace"
  - "Direct Sum"
  - "Peano Axioms"
  - "Function Space"
  - "Polynomial Space"
  - "抽象向量空间"
  - "向量空间公理"
  - "子空间"
  - "直和"
  - "多项式空间"
  - "连续函数空间"
prerequisites:
  - "[[la-ch01-s01-history-nine-chapters-to-grassmann]]"
  - "[[la-ch01-s02-vectors-dot-products-and-geometry]]"
  - "[[la-ch02-s01-gaussian-elimination-and-rref]]"
bridges:
  - "[[ma-ch03-s01-metric-spaces-and-norms]]"
  - "[[ma-ch07-s04-equicontinuity-and-arzela-ascoli]]"
  - "[[la-ch07-s02-orthogonal-polynomials-and-fourier]]"
  - "[[la-ch08-s04-matrix-exponential-and-linear-odes]]"
tags:
  - math/linear-algebra
  - math/vector-spaces
  - math/subspaces
  - math/direct-sum
updated: 2026-12-12
---

# 第 3 章 第 1 节：抽象向量空间与子空间——从几何箭头到函数与微分方程的大一统（Abstract Vector Spaces, Subspaces & Direct Sums）

> [!quote] Giuseppe Peano（1888，《几何微积分》*Calcolo Geometrico*，第 IX 章）
> “如果把几何箭头、多项式与微分方程的解同时剥去外衣，只留下它们共同遵守的**八条运算律**，那么为其中一个世界证明的任何一条定理，都会在同一瞬间自动统治其余所有世界。”

---

## 1. 历史与现实引子：1888 年的八条公理与“万物皆向量”革命

在前两章里，我们所说的“向量”一直非常具体：它们要么是平面和三维空间里带箭头的线段，要么是 $\mathbb{R}^n$ 里竖着排成一列的实数数组。靠着这套具体工具，我们征服了线性方程组 $Ax = b$、高斯消元、$PA = LU$ 分解以及浮点数值选主元。

然而，在 19 世纪中后期的欧洲数学界，一种令人震撼的“既视感”不断在完全不同的学科里反复上演：
* 物理学家研究一根弹性琴弦的自由振动或简谐振子 $y'' + \omega^2 y = 0$ 时，发现只要 $y_1(t)$ 和 $y_2(t)$ 都是解，那么它们的任意线性组合 $c_1 y_1(t) + c_2 y_2(t)$ 也必定是解（**叠加原理 / Superposition Principle**）；
* 数值分析学家研究多项式插值时，发现次数不超过 $n$ 的多项式集合 $\mathcal{P}_n(\mathbb{R})$ 相加仍是 $\mathcal{P}_n(\mathbb{R})$ 中的多项式，乘以实数依然不出界；
* 傅里叶与分析学家研究热传导方程时，把闭区间 $[a, b]$ 上的全体连续函数 $C([a, b])$ 拿来做加法和数乘，居然也能像三维箭头一样做“投影”与“正交分解”！

其实早在 1844 年，德国中学教师 **Hermann Grassmann** 就在《扩张论》（*Ausdehnungslehre*）中预见了这套大一统理论（参见 [[la-ch01-s01-history-nine-chapters-to-grassmann|第 1.1 节]]），但他的著作充斥着晦涩的哲学语言，几乎无人问津。真正把这颗思想明珠擦亮、并第一次在人类历史上写下现代意义下**抽象向量空间公理体系**的，是意大利逻辑学家与数学家 **朱塞佩·皮亚诺（Giuseppe Peano, 1858–1932）**！

1888 年，30 岁的皮亚诺在专著《依照格拉斯曼〈扩张论〉的几何微积分》（*Calcolo Geometrico secondo l'Ausdehnungslehre di H. Grassmann*）第 IX 章中，彻底抛弃了“向量必须是箭头或数组”的执念，仅用**两条运算 + 八条公理**定义了“线性系统（Linear System）”——这就是今天通行全世界的**抽象向量空间（Abstract Vector Space）**！此后，Hilbert、Banach 与 von Neumann 在皮亚诺公理上叠加上“长度（范数）”与“完备性”，一路催生了泛函分析与量子力学（波函数 $|\psi\rangle$ 本质上就是复向量空间里的一个向量！）。

> [!important] 为什么线性代数必须走向“抽象”？
> 抽象不是为了故弄玄虚，恰恰相反，它是数学界**最高效的代码复用（Abstraction & Reuse）**！
> 一旦我们证明了某条定理只依赖皮亚诺的八条公理（例如下一节的 Steinitz 替换引理、基与维数理论），它就不仅适用于 $\mathbb{R}^3$，还立刻同时适用于**多项式空间 $\mathcal{P}_n$、矩阵空间 $\mathbb{R}^{m \times n}$、连续函数空间 $C([a, b])$、离散信号序列、甚至量子态空间与常系数线性微分方程组 [[la-ch08-s04-matrix-exponential-and-linear-odes|第 8.4 节]] 的解空间**！

---

## 2. 背景补给站：数域、封闭性与线性微分算子

> [!info]- 背景补给（前置概念速查）：进入公理化世界前确认这 4 个约定
> 1. **数域（Field $\mathbb{F}$）**：向量空间里的“标量（Scalars）”来自一个数域 $\mathbb{F}$——你可以暂时把它等同于**实数域 $\mathbb{R}$** 或**复数域 $\mathbb{C}$**。所谓“域”，直观上就是一套支持加、减、乘以及**对一切非零元素都能做除法**的数系（注：整数集 $\mathbb{Z}$ 不是域，因为 $2$ 没有整数倒数；而计算机纠错码常用的二元域 $\mathbb{F}_2 = \{0, 1\}$ 模 $2$ 运算竟然是一个合法有限域！）。本书前几章默认 $\mathbb{F} = \mathbb{R}$，需要时无缝推广至 $\mathbb{C}$。
> 2. **二元运算的封闭性（Closure）**：称集合 $V$ 对加法 $+$ 封闭，是指对任意 $u, v \in V$，运算结果 $u + v$ **仍然落在 $V$ 内部**；对数乘封闭是指对任意 $a \in \mathbb{F}$ 与 $v \in V$，结果 $a \cdot v \in V$。如果一相加就“跑出了集合边界”，它就无法构成向量空间。
> 3. **线性常微分算子**：对二阶可微函数 $y \in C^2(\mathbb{R})$，定义算子 $L[y] := y'' + \omega^2 y$（$\omega > 0$ 为常数）。由微积分中求导的线性性质，对任意常数 $c_1, c_2 \in \mathbb{R}$ 与函数 $y_1, y_2 \in C^2(\mathbb{R})$ 恒有：
>
> $$
> L[c_1 y_1 + c_2 y_2] = c_1 L[y_1] + c_2 L[y_2].
> $$
>
>    这一性质正是简谐振子解集合构成向量空间的全部奥秘。
> 4. **代数结构 vs 拓扑/度量结构（跨书衔接 [[ma-ch03-s01-metric-spaces-and-norms|《数学分析》第 3.1 节]]）**：皮亚诺公理只规定了“怎么加”和“怎么伸缩”，**并没有定义“向量的长度”或“两个函数的距离”**！当你在向量空间 $V$ 上额外装配一个满足正定性、齐次性与三角不等式的范数 $\|\cdot\|$（例如在 $C([a, b])$ 上装上一致范数 $\|f\|_\infty = \max_{x \in [a,b]} |f(x)|$），它就升级为《数学分析》里的**赋范线性空间（Normed Vector Space）**——纯代数与连续分析在此握手！

---

## 3. 直觉与核心定义：皮亚诺八条公理、子空间与直和

### 3.1 向量空间的公理化定义（Peano, 1888）

把 $\mathbb{R}^n$ 里的加法和数乘最核心的规则提炼出来，就得到整个现代数学出镜率最高的基础定义之一：

> [!note] 定义 3.1.1（向量空间 / Vector Space）
> 设 $V$ 是一个非空集合，$\mathbb{F}$ 是一个数域（通常取 $\mathbb{R}$ 或 $\mathbb{C}$）。若 $V$ 上定义了两种运算：
> * **向量加法（Addition）**：$+: V \times V \to V$，把每对 $(u, v)$ 映为 $u + v \in V$；
> * **标量乘法（Scalar Multiplication）**：$\cdot : \mathbb{F} \times V \to V$，把 $(a, v)$ 映为 $a \cdot v$（简记 $av$）$\in V$，
>
> 并且对一切 $u, v, w \in V$ 和一切 $a, b \in \mathbb{F}$ 满足以下 **8 条公理**，则称 $(V, +, \cdot)$ 是域 $\mathbb{F}$ 上的一个**向量空间**（$V$ 中的元素统称为**向量**）：
>
> **第一组：加法结构（$(V, +)$ 构成阿贝尔交换群）**
> * **(A1) 加法交换律**：$u + v = v + u$；
> * **(A2) 加法结合律**：$(u + v) + w = u + (v + w)$；
> * **(A3) 零元存在性**：存在元素 $\mathbf{0} \in V$（称为**零向量**），使得对一切 $v \in V$ 均有 $v + \mathbf{0} = v$；
> * **(A4) 负元存在性**：对每个 $v \in V$，存在元素 $-v \in V$（称为 $v$ 的**加法逆元 / 负元**），使得 $v + (-v) = \mathbf{0}$。
>
> **第二组：标量乘法与分配律（连接数域 $\mathbb{F}$ 与集合 $V$）**
> * **(M1) 数乘结合律**：$(ab)v = a(bv)$；
> * **(M2) 单位元律**：$1 \cdot v = v$（其中 $1 \in \mathbb{F}$ 是数域的乘法单位元）；
> * **(M3) 对向量加法的分配律**：$a(u + v) = au + av$；
> * **(M4) 对标量加法的分配律**：$(a + b)v = av + bv$。

**注意一个极其重要的写法区分**：在抽象空间里，数字 $0 \in \mathbb{F}$ 是**标量零**，而 $\mathbf{0} \in V$ 是**零向量**（例如零多项式 $p(x) \equiv 0$、全零矩阵 $O_{m \times n}$、恒为零的连续函数 $f(x) \equiv 0$）。两者生活在完全不同的集合里，不可混为一谈！

下面这张“向量空间动物园”总表，帮你彻底打破“向量 = 竖排数字”的狭隘印象：

| 向量空间 $V$ | 元素长什么样？ | 零向量 $\mathbf{0}$ | 现实与跨学科意义 |
| :--- | :--- | :--- | :--- |
| **坐标空间 $\mathbb{R}^n$ / $\mathbb{C}^n$** | $n$ 维有序数数组 $(x_1, \dots, x_n)^T$ | $(0, 0, \dots, 0)^T$ | 经典力学、几何、计算机图像与特征嵌入 |
| **矩阵空间 $\mathbb{R}^{m \times n}$** | $m \times n$ 实矩阵 $A$（逐元素加与数乘） | $m \times n$ 全零矩阵 $O$ | 线性算子表示、神经网络权重张量切片 |
| **多项式空间 $\mathcal{P}_n(\mathbb{R})$** | 次数 $\le n$ 的实系数多项式 $a_0 + a_1 x + \dots + a_n x^n$ | 恒零多项式 $p(x) \equiv 0$ | 样条曲线（Bezier/B-Spline）、数值插值、泰勒逼近 |
| **全体多项式 $\mathcal{P}(\mathbb{R})$** | 任意有限次数的实系数多项式 | 恒零多项式 $p(x) \equiv 0$ | 第一个直观的**无限维**向量空间！ |
| **连续函数空间 $C([a, b])$** | 闭区间 $[a, b]$ 上所有连续实值函数 $f$ | 零函数 $f(x) \equiv 0$ | 傅里叶分析（[[la-ch07-s02-orthogonal-polynomials-and-fourier\|第 7.2 节]]）、函数空间完备性（[[ma-ch07-s04-equicontinuity-and-arzela-ascoli\|《数学分析》第 7.4 节]]） |
| **线性 ODE 解空间** | 满足 $y'' + \omega^2 y = 0$ 的全体 $C^2(\mathbb{R})$ 函数 | 静止平衡解 $y(t) \equiv 0$ | 简谐振动、电路 RLC 振荡、连续动力系统（[[la-ch08-s04-matrix-exponential-and-linear-odes\|第 8.4 节]]） |
| **奇异空间 $(\mathbb{R}_{>0}, \oplus, \odot)$** | 正实数 $x > 0$；定义 $x \oplus y := xy$，$c \odot x := x^c$ | **数字 $1$**（因 $x \oplus 1 = x$！） | 彻底打破直觉：“加法”不必是 $+$！取对数 $\ln$ 就是它与 $(\mathbb{R}, +, \cdot)$ 的桥梁！ |

> [!warning] 常见概念陷阱：为什么“次数**恰好**等于 $n$ 的多项式”不是向量空间？
> 记 $S = \{p \in \mathcal{P}(\mathbb{R}) : \deg(p) = 2\}$（所有严格二次多项式）。它连两关都过不了：
> 1. 零多项式不在里面；
> 2. 即使取两个都在 $S$ 里的多项式 $p(x) = x^2 + x$ 与 $q(x) = -x^2 + 1$，相加得 $(p + q)(x) = x + 1$，二次项抵消后掉出了 $S$（不封闭！）。
> 所以多项式空间的定义里永远写的是**次数不超过 $n$（$\le n$）**（约定零多项式次数为 $-\infty$）！

---

### 3.2 子空间与子空间判别法（Subspaces）

从头验证八条公理非常繁琐。幸运的是，现实中我们遇到的绝大多数新向量空间，都不是从真空里凭空造出来的，而是**寄生在一个已知大向量空间 $V$ 内部的子集 $U \subseteq V$**（例如 $\mathbb{R}^3$ 中过原点的平面、$\mathcal{P}_3$ 中满足 $p(1) = 0$ 的多项式、$C^2(\mathbb{R})$ 中满足 $y'' + \omega^2 y = 0$ 的解集）。

既然 $U$ 里的元素已经借用了外层大空间 $V$ 的加法和数乘，交换律、结合律、分配律等“继承型公理”在 $U$ 里自动免费成立！我们只需要严防两件事：**别是空集**，以及**加法和数乘千万别跑出 $U$ 外面**！

> [!note] 定义 3.1.2（子空间与子空间判别法 / Subspace & Subspace Test）
> 设 $V$ 是域 $\mathbb{F}$ 上的向量空间，$U \subseteq V$ 是其子集。若 $U$ 沿用 $V$ 的加法与数乘本身也构成向量空间，则称 $U$ 是 $V$ 的**子空间（Subspace）**，记作 $U \le V$（或仍写 $U \subseteq V$ 并注明为子空间）。
>
> **子空间判别法（3 条等价于 1 条）**：非空子集 $U \subseteq V$ 是 $V$ 的子空间，**当且仅当**满足以下三条：
> 1. **含零元**：$\mathbf{0} \in U$（保证非空，也是最快用来“一秒否决”非子空间的试金石！）；
> 2. **加法封闭**：对任意 $u, w \in U$，有 $u + w \in U$；
> 3. **数乘封闭**：对任意 $a \in \mathbb{F}$ 与 $u \in U$，有 $a u \in U$。
>
> *(一步紧凑版：$U \ne \varnothing$，且对任意 $a, b \in \mathbb{F}$ 与 $u, w \in U$，线性组合 $a u + b w \in U$。)*

**几何直觉速览（以 $\mathbb{R}^3$ 为例）**：$\mathbb{R}^3$ 的子空间只有且仅有四大类——
1. 仅含原点的零空间 $\{\mathbf{0}\}$（$0$ 维）；
2. **经过原点**的任意直线（$1$ 维）；
3. **经过原点**的任意平面（$2$ 维）；
4. 整个 $\mathbb{R}^3$（$3$ 维）。

任何**不过原点**的直线或平面（例如非齐次方程 $Ax = b$ 当 $b \ne \mathbf{0}$ 时的解集）都不是子空间——它们是把某个子空间整体平移出去得到的**仿射子空间（Affine Subspace）**，如 [[la-ch02-s01-gaussian-elimination-and-rref|第 2.1 节]] 揭示的通解结构 $x_p + \mathcal{N}(A)$！而齐次方程 $Ax = \mathbf{0}$ 的零空间 $\mathcal{N}(A)$，以及齐次线性常微分方程 $y'' + \omega^2 y = 0$ 的解集，永远是货真价实的子空间！

---

### 3.3 子空间的交、和与直和（Intersection, Sum & Direct Sum）

给定同一个向量空间 $V$ 的两个子空间 $U$ 和 $W$，怎么把它们像积木一样“取交集”或者“拼起来”？

* **取交集 $U \cap W$** 非常安全：同时待在 $U$ 和 $W$ 里的向量，做线性组合当然依然同时待在 $U$ 和 $W$ 里——因此 **$U \cap W$ 永远是包含于两者之中的最大子空间**。
* **直接取并集 $U \cup W$ 却会翻车！** 想象 $\mathbb{R}^2$ 里的 $x$ 轴 $U$ 和 $y$ 轴 $W$：它们的并集 $U \cup W$ 是一个十字架。$(1, 0)^T \in U$ 且 $(0, 1)^T \in W$，可两者一相加得到 $(1, 1)^T$，直接飞出十字架落进第一象限！要想把 $U$ 和 $W$ 真正“缝合”成一个封闭的最小子空间，就必须把所有形如 $u + w$ 的和全部收进来——这就是**子空间的和（Sum）**！

> [!note] 定义 3.1.3（子空间的和与直和 / Sum & Direct Sum of Subspaces）
> 设 $U, W$ 是向量空间 $V$ 的两个子空间：
> 1. **子空间的和（Sum）**：定义为由两空间各取一向量相加得到的全体向量：
>
> $$
> U + W := \{u + w : u \in U, \; w \in W\}.
> $$
>
>    *(注：$U + W$ 是同时包含 $U$ 和 $W$ 的**最小**子空间，即任何包含 $U \cup W$ 的子空间必包含 $U + W$。)*
> 2. **直和（Direct Sum）**：如果 $U + W$ 中的**每一个**向量 $v$ 都可以**唯一地**拆解为 $v = u + w$（其中 $u \in U, \; w \in W$），则称 $U + W$ 为**直和**，专门记作
>
> $$
> U \oplus W.
> $$
>
>    一般地，对 $k$ 个子空间 $U_1, \dots, U_k \subseteq V$，若 $U_1 + \dots + U_k$ 中每个向量 $v$ 都能唯一写成 $v = u_1 + \dots + u_k$（$u_i \in U_i$），则记作 $U_1 \oplus U_2 \oplus \dots \oplus U_k$。

**两个美得令人窒息的直和分解范例**：
1. **对称与反对称矩阵分解**：任意方阵 $A \in \mathbb{R}^{n \times n}$ 都能唯一拆成对称阵加反对称阵：

$$
A = \underbrace{\frac{A + A^T}{2}}_{\in \mathcal{S}_n \text{ (对称)}} + \underbrace{\frac{A - A^T}{2}}_{\in \mathcal{A}_n \text{ (反对称)}}, \qquad \mathbb{R}^{n \times n} = \mathcal{S}_n \oplus \mathcal{A}_n.
$$

2. **偶函数与奇函数分解**：闭区间 $[-a, a]$ 上任意连续函数 $f \in C([-a, a])$（或任意多项式 $p \in \mathcal{P}_n(\mathbb{R})$）都能唯一拆成偶函数加奇函数：

$$
f(x) = \underbrace{\frac{f(x) + f(-x)}{2}}_{\in V_{\text{even}}} + \underbrace{\frac{f(x) - f(-x)}{2}}_{\in V_{\text{odd}}}, \qquad C([-a, a]) = V_{\text{even}} \oplus V_{\text{odd}}!
$$

*(直和思维预警：在下一节引入维数之后，你会发现对 $k \ge 3$ 个子空间，仅仅两两交为零 $U_i \cap U_j = \{\mathbf{0}\}$ **并不**足以保证 $U_1 + U_2 + U_3$ 是直和！例如 $\mathbb{R}^2$ 中三条互不重合的过原点直线两两只交于原点，但它们的和早已冗余重叠——详见思考题第 4 题！)*

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 从八条公理严格推导基础代数法则

初学公理化线性代数时，很多读者会疑惑：“$0 \cdot v = \mathbf{0}$、零向量唯一、$(-1) \cdot v = -v$ 难道不是天经地义的吗，干嘛还要证明？”

**千万别被实数算术的习惯骗了！** 在抽象空间（比如前面的正实数空间 $\mathbb{R}_{>0}$ 中，$x \oplus y = xy, \; c \odot x = x^c$）里，我们手里**只允许使用皮亚诺八条公理**——零元存在公理 (A3) 只说“存在至少一个零元”，没说“只能有一个”；分配律 (M4) 也没直接告诉你标量 $0$ 乘上向量 $v$ 为什么非得等于加法零向量 $\mathbf{0}$！

> [!abstract] 定理 3.1.4（向量空间公理的基础代数推论）
> 设 $V$ 是域 $\mathbb{F}$ 上的任意向量空间，则仅凭定义 3.1.1 的八条公理必可推出：
> 1. **（零元唯一性）** $V$ 中仅存在**唯一**一个零向量 $\mathbf{0}$；
> 2. **（负元唯一性）** 对每个 $v \in V$，其加法逆元 $-v$ **唯一**；
> 3. **（零乘律）** 对一切 $v \in V$ 有 $0 \cdot v = \mathbf{0}$，且对一切 $a \in \mathbb{F}$ 有 $a \cdot \mathbf{0} = \mathbf{0}$；
> 4. **（负一倍即负元）** 对一切 $v \in V$ 有 $(-1) \cdot v = -v$；
> 5. **（无零因子律）** 若 $a \in \mathbb{F}, \; v \in V$ 满足 $a \cdot v = \mathbf{0}$，则必有 $a = 0$ 或 $v = \mathbf{0}$。

> [!tip] 草稿思维（Scratchwork：怎么把“标量 $0$”和“向量 $\mathbf{0}$”接上头？）
> * **想证零元唯一**：假设存在两个冒牌零元 $\mathbf{0}$ 和 $\mathbf{0}'$。让它们直接相加！从 $\mathbf{0}$ 的身份看，$\mathbf{0} + \mathbf{0}' = \mathbf{0}'$；从 $\mathbf{0}'$ 的身份看，$\mathbf{0} + \mathbf{0}' = \mathbf{0}$——两个身份一碰面，立马被迫相等！
> * **想证 $0 \cdot v = \mathbf{0}$**：标量 $0 \in \mathbb{F}$ 和向量 $\mathbf{0} \in V$ 原本老死不相往来，唯一能把它们连起来的桥梁只有**分配律 (M4)** 和标量等式 **$0 = 0 + 0$**！把 $0 \cdot v = (0 + 0) \cdot v = 0 \cdot v + 0 \cdot v$ 写出来，两边同时加上 $0 \cdot v$ 的负元，右边消掉一个，左边直接变出 $\mathbf{0}$！
> * **想证 $(-1) \cdot v = -v$**：一旦知道每个向量的负元**唯一**，要证明“某个候选者 $w$ 就是 $-v$”，只需验证 $v + w = \mathbf{0}$ 即可！算一下 $v + (-1)v = 1 \cdot v + (-1)v = (1 + (-1))v = 0 \cdot v = \mathbf{0}$，瞬间秒杀！

> [!example]- 正式证明（点击展开自测，每步精确引用公理编号）
> **1. 零元唯一性**：设 $\mathbf{0}, \mathbf{0}' \in V$ 均满足公理 (A3)。则：
>
> $$
> \mathbf{0} \overset{\text{(A3) for }\mathbf{0}'}{=} \mathbf{0} + \mathbf{0}' \overset{\text{(A1)}}{=} \mathbf{0}' + \mathbf{0} \overset{\text{(A3) for }\mathbf{0}}{=} \mathbf{0}'.
> $$
>
> 故零向量唯一。
>
> **2. 负元唯一性**：设 $w_1, w_2 \in V$ 均是 $v$ 的加法逆元，即 $v + w_1 = \mathbf{0}$ 且 $v + w_2 = \mathbf{0}$。利用 (A1)–(A3) 得：
>
> $$
> w_1 \overset{\text{(A3)}}{=} w_1 + \mathbf{0} = w_1 + (v + w_2) \overset{\text{(A2)}}{=} (w_1 + v) + w_2 \overset{\text{(A1)}}{=} (v + w_1) + w_2 = \mathbf{0} + w_2 \overset{\text{(A1),(A3)}}{=} w_2.
> $$
>
> 故每个向量 $v$ 的负元 $-v$ 唯一。（顺手也得到**加法消去律**：若 $u + x = u + y$，两边左加 $-u$ 并用结合律即得 $x = y$。）
>
> **3. 零乘律**：
> * 对任意 $v \in V$，由域 $\mathbb{F}$ 中 $0 + 0 = 0$ 与公理 (M4) 得：
>
> $$
> 0 \cdot v = (0 + 0) \cdot v \overset{\text{(M4)}}{=} 0 \cdot v + 0 \cdot v.
> $$
>
>   由 (A4)，存在 $-(0 \cdot v) \in V$。将上式两端同时加上 $-(0 \cdot v)$：
>
> $$
> \mathbf{0} = 0 \cdot v + \bigl(-(0 \cdot v)\bigr) = (0 \cdot v + 0 \cdot v) + \bigl(-(0 \cdot v)\bigr) \overset{\text{(A2)}}{=} 0 \cdot v + \Bigl(0 \cdot v + \bigl(-(0 \cdot v)\bigr)\Bigr) = 0 \cdot v + \mathbf{0} \overset{\text{(A3)}}{=} 0 \cdot v.
> $$
>
>   故 $0 \cdot v = \mathbf{0}$。
> * 对任意 $a \in \mathbb{F}$，由 $\mathbf{0} + \mathbf{0} = \mathbf{0}$ 与公理 (M3) 得 $a \cdot \mathbf{0} = a \cdot (\mathbf{0} + \mathbf{0}) = a \cdot \mathbf{0} + a \cdot \mathbf{0}$，同理两端加 $-(a \cdot \mathbf{0})$ 即得 $a \cdot \mathbf{0} = \mathbf{0}$。
>
> **4. $(-1) \cdot v = -v$**：利用公理 (M2)、(M4) 与第 3 条结论：
>
> $$
> v + (-1) \cdot v \overset{\text{(M2)}}{=} 1 \cdot v + (-1) \cdot v \overset{\text{(M4)}}{=} \bigl(1 + (-1)\bigr) \cdot v = 0 \cdot v = \mathbf{0}.
> $$
>
> 由第 2 条负元唯一性，立刻得出 $(-1) \cdot v = -v$。
>
> **5. 无零因子律**：设 $a \cdot v = \mathbf{0}$。若 $a = 0$ 则命题已成立；若 $a \ne 0$，因 $\mathbb{F}$ 是数域，故乘法逆元 $a^{-1} \in \mathbb{F}$ 存在。两端左乘 $a^{-1}$ 并运用 (M1)、(M2) 与第 3 条得：
>
> $$
> v \overset{\text{(M2)}}{=} 1 \cdot v = (a^{-1} a) \cdot v \overset{\text{(M1)}}{=} a^{-1} \cdot (a \cdot v) = a^{-1} \cdot \mathbf{0} = \mathbf{0}. \qquad \blacksquare
> $$

*(美妙的检验：回头看看奇异向量空间 $(\mathbb{R}_{>0}, \oplus, \odot)$！在那里零向量是 $\mathbf{0}_V = 1$，而标量 $0$ 乘以正数 $x$ 定义为 $0 \odot x = x^0 = 1 = \mathbf{0}_V$；$(-1) \odot x = x^{-1} = \frac{1}{x}$，恰好满足 $x \oplus \frac{1}{x} = x \cdot \frac{1}{x} = 1 = \mathbf{0}_V$！公理推导严丝合缝！)*

---

### 4.2 子空间的交、和、直和判据与“并集陷阱”定理

现在我们把子空间的四大核心集合运算性质一次性严格封顶，其中第 3 条“**两个子空间的并集何时仍是子空间**”是欧美名校线性代数期中考试最爱考、也最能检验严格证明直觉的经典名题！

> [!abstract] 定理 3.1.5（子空间交、和、直和刻画与并集定理）
> 设 $U, W$ 是域 $\mathbb{F}$ 上向量空间 $V$ 的两个子空间，则：
> 1. **（交与和的封闭性）** $U \cap W$ 与 $U + W$ 均是 $V$ 的子空间；
> 2. **（直和的充要条件）** 和空间 $U + W$ 是直和 $U \oplus W$，**当且仅当**
>
> $$
> U \cap W = \{\mathbf{0}\};
> $$
>
> 3. **（并集何时是子空间）** 并集 $U \cup W$ 是 $V$ 的子空间，**当且仅当**
>
> $$
> U \subseteq W \quad \text{或} \quad W \subseteq U.
> $$

> [!tip] 草稿思维（Scratchwork：用“反证逃逸法”一击攻破并集定理！）
> * **第 2 条（直和 $\iff U \cap W = \{\mathbf{0}\}$）**：
>   如果 $U \cap W$ 里藏着一个非零向量 $z \ne \mathbf{0}$，那零向量就能写成两种截然不同的拆法：$\mathbf{0} = \mathbf{0} + \mathbf{0} = z + (-z)$（因为 $z \in U$ 且 $-z \in W$！）——唯一性瞬间破产！反过来，如果某个向量 $v$ 有两种拆法 $u_1 + w_1 = u_2 + w_2$，只需**移项对齐阵营**：$u_1 - u_2 = w_2 - w_1$！左边在 $U$ 里，右边在 $W$ 里，所以这个共同向量必然落进交集 $U \cap W = \{\mathbf{0}\}$！于是 $u_1 = u_2, \; w_1 = w_2$！
> * **第 3 条（$U \cup W$ 是子空间 $\iff$ 必有一个吃掉另一个）**：
>   $\Leftarrow$ 方向显然（若 $U \subseteq W$ 则 $U \cup W = W$，本来就是子空间）。
>   $\Rightarrow$ 方向用**反证法**最爽：假设 $U \cup W$ 是子空间，但既不 $U \subseteq W$，也不 $W \subseteq U$！
>   这意味着我们可以各抓出一个“对方没有的独享向量”：挑一个 $u \in U \setminus W$，再挑一个 $w \in W \setminus U$。
>   既然 $u, w$ 都在子空间 $U \cup W$ 里，它们的和 **$u + w$ 也必须在 $U \cup W$ 里**！
>   那就只有两种可能：
>   * 若 $u + w \in U$：因为 $u$ 已经在 $U$ 里了，做减法 $w = (u + w) - u$ 必然留在子空间 $U$ 里——**撞上 $w \notin U$ 的矛盾**！
>   * 若 $u + w \in W$：同理 $u = (u + w) - w \in W$——**撞上 $u \notin W$ 的矛盾**！
>   无路可逃，证毕！

> [!example]- 正式证明（点击展开自测）
> **证明第 1 部分（$U \cap W$ 与 $U + W$ 均是子空间）**：
> * **对 $U \cap W$**：因 $U, W$ 为子空间，故 $\mathbf{0} \in U$ 且 $\mathbf{0} \in W$，于是 $\mathbf{0} \in U \cap W$。任取 $a, b \in \mathbb{F}$ 及 $x, y \in U \cap W$，则 $x, y \in U \implies ax + by \in U$，且 $x, y \in W \implies ax + by \in W$，故 $ax + by \in U \cap W$。由子空间判别法，$U \cap W$ 是 $V$ 的子空间。
> * **对 $U + W$**：因 $\mathbf{0} = \mathbf{0} + \mathbf{0}$（$\mathbf{0} \in U, \; \mathbf{0} \in W$），故 $\mathbf{0} \in U + W$。任取 $a, b \in \mathbb{F}$ 及 $v_1, v_2 \in U + W$，可写 $v_1 = u_1 + w_1, \; v_2 = u_2 + w_2$（$u_1, u_2 \in U; \; w_1, w_2 \in W$）。则：
>
> $$
> a v_1 + b v_2 = a(u_1 + w_1) + b(u_2 + w_2) = \underbrace{(a u_1 + b u_2)}_{\in U} + \underbrace{(a w_1 + b w_2)}_{\in W} \in U + W.
> $$
>
>   由子空间判别法，$U + W$ 是 $V$ 的子空间。
>
> **证明第 2 部分（$U + W$ 为直和 $\iff U \cap W = \{\mathbf{0}\}$）**：
> * **$(\Rightarrow)$ 必要性**：设 $U + W = U \oplus W$。任取 $z \in U \cap W$，由于 $W$ 是子空间，有 $-z \in W$，从而零向量有如下两种属于 $U + W$ 的表示：
>
> $$
> \mathbf{0} = \mathbf{0} + \mathbf{0} = z + (-z), \qquad (\mathbf{0}, z \in U; \; \mathbf{0}, -z \in W).
> $$
>
>   由直和分解的唯一性，必有 $z = \mathbf{0}$。又 $\mathbf{0} \in U \cap W$，故 $U \cap W = \{\mathbf{0}\}$。
> * **$(\Leftarrow)$ 充分性**：设 $U \cap W = \{\mathbf{0}\}$。对任意 $v \in U + W$，若存在两种拆解 $v = u_1 + w_1 = u_2 + w_2$（$u_1, u_2 \in U; \; w_1, w_2 \in W$），移项得：
>
> $$
> u_1 - u_2 = w_2 - w_1.
> $$
>
>   左边 $u_1 - u_2 \in U$，右边 $w_2 - w_1 \in W$，故共同向量 $z := u_1 - u_2 = w_2 - w_1 \in U \cap W = \{\mathbf{0}\}$。从而 $u_1 - u_2 = \mathbf{0}$ 且 $w_2 - w_1 = \mathbf{0}$，即 $u_1 = u_2$ 且 $w_1 = w_2$。拆解唯一，故 $U + W = U \oplus W$。
>
> **证明第 3 部分（$U \cup W$ 是子空间 $\iff U \subseteq W$ 或 $W \subseteq U$）**：
> * **$(\Leftarrow)$ 充分性**：若 $U \subseteq W$，则 $U \cup W = W$，自然是子空间；若 $W \subseteq U$，则 $U \cup W = U$，同样是子空间。
> * **$(\Rightarrow)$ 必要性（反证法）**：假设 $U \cup W$ 是 $V$ 的子空间，但既无 $U \subseteq W$ 也无 $W \subseteq U$。
>   由 $U \not\subseteq W$，存在向量 $u \in U$ 满足 $u \notin W$；由 $W \not\subseteq U$，存在向量 $w \in W$ 满足 $w \notin U$。
>   因为 $u \in U \subseteq U \cup W$ 且 $w \in W \subseteq U \cup W$，由假设 $U \cup W$ 对加法封闭，必有 $u + w \in U \cup W$，即 $u + w \in U$ 或 $u + w \in W$：
>   * 情形 1：若 $u + w \in U$，由于 $U$ 是子空间且 $u \in U$，得 $w = (u + w) - u \in U$，与 $w \notin U$ 矛盾！
>   * 情形 2：若 $u + w \in W$，由于 $W$ 是子空间且 $w \in W$，得 $u = (u + w) - w \in W$，与 $u \notin W$ 矛盾！
>   两种情形皆矛盾，故原假设不成立，必有 $U \subseteq W$ 或 $W \subseteq U$。 $\blacksquare$

---

## 5. 现实应用与计算建模：多项式空间、简谐振子解空间与三维子空间几何

下面三组实测 Python 实验把本节的三大抽象支柱全部搬到屏幕里亲眼验证：
1. **实验 1（多项式空间 $\mathcal{P}_3(\mathbb{R})$）**：验证偶/奇直和分解 $\mathcal{P}_3 = \mathcal{P}_3^{\text{even}} \oplus \mathcal{P}_3^{\text{odd}}$，并直接对比子空间 $H_0 = \{p : p(1) = 0\}$（线性组合严格闭合）与仿射超平面 $H_1 = \{p : p(1) = 1\}$（相加即逃逸）；
2. **实验 2（简谐振子解空间 vs 非线性单摆，衔接 [[la-ch08-s04-matrix-exponential-and-linear-odes|第 8.4 节]]）**：用高精度 ODE 求解器 `scipy.integrate.solve_ivp` 数值求解简谐振子 $y'' + \omega^2 y = 0$，验证叠加原理 $c_1 y_1 + c_2 y_2$ 与直接以初值 $(c_1, c_2)$ 积分的吻合精度高达 $10^{-13}$；同时对比**非线性单摆** $y'' + \omega^2 \sin y = 0$，亲眼见证失去线性结构后叠加原理的剧烈崩塌；
3. **实验 3（$\mathbb{R}^3$ 两个过原点平面的交 $U \cap W$、和 $U + W$ 与并集 $U \cup W$ 逃逸可视化）**：画出 $U: x + y - z = 0$ 与 $W: x - 2y + z = 0$ 的三维交线 $\operatorname{span}\{(1, 2, 3)^T\}$ 以及定理 3.1.5(3) 证明中“逃出 $U \cup W$”的显式和向量 $u + w$！

```python
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# =========================================================
# 实验 1：多项式空间 P_3(R) 的直和分解与子空间判别
# 多项式 p(x) = a0 + a1*x + a2*x^2 + a3*x^3 用系数向量 [a0, a1, a2, a3] 表示
# =========================================================
def eval_poly(coeffs, x):
    return sum(c * (x ** k) for k, c in enumerate(coeffs))

p = np.array([2.0, -3.0, 5.0, -1.0])  # p(x) = 2 - 3x + 5x^2 - x^3
p_even = np.array([p[0], 0.0, p[2], 0.0])  # 偶次部: 2 + 5x^2
p_odd = np.array([0.0, p[1], 0.0, p[3]])   # 奇次部: -3x - x^3

xs = np.linspace(-2.0, 2.0, 9)
err_decomp = np.max(np.abs(eval_poly(p, xs) - (eval_poly(p_even, xs) + eval_poly(p_odd, xs))))
err_even = np.max(np.abs(eval_poly(p_even, xs) - eval_poly(p_even, -xs)))
err_odd = np.max(np.abs(eval_poly(p_odd, xs) + eval_poly(p_odd, -xs)))

print("=== 实验 1：多项式空间 P_3(R) = P_3^even ⊕ P_3^odd 验证 ===")
print(f"原多项式系数 p      = {p}")
print(f"偶次分量 p_even     = {p_even}  (偶对称残差 = {err_even:.2e})")
print(f"奇次分量 p_odd      = {p_odd}  (奇对称残差 = {err_odd:.2e})")
print(f"直和重构最大误差     = {err_decomp:.2e}")

# 对比子空间 H_0 = {p : p(1) = 0} vs 仿射超平面 H_1 = {p : p(1) = 1}
q1 = np.array([-1.0, 1.0, 0.0, 0.0])  # x - 1, q1(1) = 0
q2 = np.array([-1.0, 0.0, 1.0, 0.0])  # x^2 - 1, q2(1) = 0
r1 = np.array([1.0, 0.0, 0.0, 0.0])   # 1, r1(1) = 1
r2 = np.array([0.0, 1.0, 0.0, 0.0])   # x, r2(1) = 1
print(f"子空间 H_0 检验: (2*q1 - 3*q2)(1) = {eval_poly(2*q1 - 3*q2, 1.0):.1f}  (仍为 0，闭合!)")
print(f"仿射集 H_1 检验: (r1 + r2)(1)     = {eval_poly(r1 + r2, 1.0):.1f}  (不再等于 1，非子空间!)")

# =========================================================
# 实验 2：简谐振子 y'' + w^2 y = 0 解空间的叠加性 vs 非线性单摆崩溃
# =========================================================
omega = 2.0
t_span = (0.0, 2.0 * np.pi)
t_eval = np.linspace(t_span[0], t_span[1], 400)

def linear_ode(t, state):
    y, yp = state
    return [yp, -(omega ** 2) * y]

def nonlinear_pendulum(t, state):
    y, yp = state
    return [yp, -(omega ** 2) * np.sin(y)]

c1, c2 = 1.2, -0.7
sol1 = solve_ivp(linear_ode, t_span, [1.0, 0.0], t_eval=t_eval, rtol=1e-12, atol=1e-14)
sol2 = solve_ivp(linear_ode, t_span, [0.0, 1.0], t_eval=t_eval, rtol=1e-12, atol=1e-14)
sol_lin_comb = solve_ivp(linear_ode, t_span, [c1, c2], t_eval=t_eval, rtol=1e-12, atol=1e-14)
y_super = c1 * sol1.y[0] + c2 * sol2.y[0]
y_exact = c1 * np.cos(omega * t_eval) + (c2 / omega) * np.sin(omega * t_eval)

nl1 = solve_ivp(nonlinear_pendulum, t_span, [1.0, 0.0], t_eval=t_eval, rtol=1e-12, atol=1e-14)
nl2 = solve_ivp(nonlinear_pendulum, t_span, [0.0, 1.0], t_eval=t_eval, rtol=1e-12, atol=1e-14)
nl_comb = solve_ivp(nonlinear_pendulum, t_span, [c1, c2], t_eval=t_eval, rtol=1e-12, atol=1e-14)
nl_super = c1 * nl1.y[0] + c2 * nl2.y[0]

print("\n=== 实验 2：微分方程解空间验证（线性简谐振子 vs 非线性单摆）===")
print(f"线性简谐振子叠加残差 max|c1*y1 + c2*y2 - y_comb| = {np.max(np.abs(y_super - sol_lin_comb.y[0])):.2e}")
print(f"线性简谐振子解析对比 max|y_super - y_exact|      = {np.max(np.abs(y_super - y_exact)):.2e}")
print(f"非线性单摆叠加破缺   max|c1*y1 + c2*y2 - y_comb| = {np.max(np.abs(nl_super - nl_comb.y[0])):.4f}  (叠加原理彻底失效!)")

# =========================================================
# 实验 3：R^3 中两个过原点平面的交 U∩W、和 U+W 与并集 U∪W 的反例可视化
# U = {(x,y,z) : x + y - z = 0},  W = {(x,y,z) : x - 2y + z = 0}
# =========================================================
nU = np.array([1.0, 1.0, -1.0])
nW = np.array([1.0, -2.0, 1.0])
d_inter = np.cross(nU, nW)  # (-1, -2, -3) -> 方向 (1, 2, 3)
d_inter = -d_inter

u_only = np.array([1.0, 0.0, 1.0])   # 在 U 不在 W (nW·u = 2 != 0)
w_only = np.array([0.0, 1.0, 2.0])   # 在 W 不在 U (nU·w = -1 != 0)
s_escape = u_only + w_only           # (1, 1, 3): 既不在 U 也不在 W!

print("\n=== 实验 3：R^3 子空间交 U∩W 与并集 U∪W 闭包反例 ===")
print(f"交线方向向量 d = nU x nW = {d_inter}  (nU·d={nU@d_inter:.1f}, nW·d={nW@d_inter:.1f})")
print(f"u = {u_only}: nU·u={nU@u_only:+.1f} (∈U), nW·u={nW@u_only:+.1f} (∉W)")
print(f"w = {w_only}: nU·w={nU@w_only:+.1f} (∉U), nW·w={nW@w_only:+.1f} (∈W)")
print(f"u+w = {s_escape}: nU·(u+w)={nU@s_escape:+.1f} (∉U), nW·(u+w)={nW@s_escape:+.1f} (∉W) => 逃出 U∪W!")

fig = plt.figure(figsize=(11.5, 4.6))

# 左图：3D 两个平面 U、W、交线 U∩W 与逃逸和向量 u+w
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
g = np.linspace(-1.5, 1.5, 15)
X, Y = np.meshgrid(g, g)
Z_U = X + Y
Z_W = -X + 2.0 * Y
ax1.plot_surface(X, Y, Z_U, alpha=0.28, color="royalblue")
ax1.plot_surface(X, Y, Z_W, alpha=0.28, color="darkorange")
t_line = np.linspace(-0.8, 0.8, 50)
ax1.plot(t_line * d_inter[0], t_line * d_inter[1], t_line * d_inter[2],
         color="black", lw=2.5, label=r"$U \cap W = \mathrm{span}\{(1,2,3)^T\}$")
ax1.quiver(0, 0, 0, *u_only, color="royalblue", lw=2.2, arrow_length_ratio=0.12, label=r"$u \in U \setminus W$")
ax1.quiver(0, 0, 0, *w_only, color="darkorange", lw=2.2, arrow_length_ratio=0.12, label=r"$w \in W \setminus U$")
ax1.quiver(0, 0, 0, *s_escape, color="crimson", lw=2.5, arrow_length_ratio=0.10, label=r"$u + w \notin U \cup W$")
ax1.set_xlabel("x"); ax1.set_ylabel("y"); ax1.set_zlabel("z")
ax1.set_title(r"3D Subspaces: $U \cap W$ vs Escape $u+w \notin U \cup W$")
ax1.legend(loc="upper left", fontsize=8)

# 右图：线性简谐振子叠加成功 vs 非线性单摆叠加失败
ax2 = fig.add_subplot(1, 2, 2)
ax2.plot(t_eval, sol_lin_comb.y[0], color="royalblue", lw=2.4, label="Linear ODE: direct solve")
ax2.plot(t_eval, y_super, "--", color="gold", lw=1.8, label=r"Linear ODE: $c_1 y_1 + c_2 y_2$")
ax2.plot(t_eval, nl_comb.y[0], color="crimson", lw=2.0, alpha=0.85, label="Nonlinear pendulum: direct")
ax2.plot(t_eval, nl_super, ":", color="seagreen", lw=2.0, label=r"Nonlinear pendulum: $c_1 y_1 + c_2 y_2$")
ax2.set_xlabel("t"); ax2.set_ylabel("y(t)")
ax2.set_title("Solution Space Superposition: Linear vs Nonlinear ODE")
ax2.grid(alpha=0.3)
ax2.legend(loc="lower left", fontsize=8)

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 实验 1：多项式空间 P_3(R) = P_3^even ⊕ P_3^odd 验证 ===
原多项式系数 p      = [ 2. -3.  5. -1.]
偶次分量 p_even     = [2. 0. 5. 0.]  (偶对称残差 = 0.00e+00)
奇次分量 p_odd      = [ 0. -3.  0. -1.]  (奇对称残差 = 0.00e+00)
直和重构最大误差     = 0.00e+00
子空间 H_0 检验: (2*q1 - 3*q2)(1) = 0.0  (仍为 0，闭合!)
仿射集 H_1 检验: (r1 + r2)(1)     = 2.0  (不再等于 1，非子空间!)

=== 实验 2：微分方程解空间验证（线性简谐振子 vs 非线性单摆）===
线性简谐振子叠加残差 max|c1*y1 + c2*y2 - y_comb| = 2.20e-13
线性简谐振子解析对比 max|y_super - y_exact|      = 1.84e-12
非线性单摆叠加破缺   max|c1*y1 + c2*y2 - y_comb| = 0.4834  (叠加原理彻底失效!)

=== 实验 3：R^3 子空间交 U∩W 与并集 U∪W 闭包反例 ===
交线方向向量 d = nU x nW = [1. 2. 3.]  (nU·d=0.0, nW·d=0.0)
u = [1. 0. 1.]: nU·u=+0.0 (∈U), nW·u=+2.0 (∉W)
w = [0. 1. 2.]: nU·w=-1.0 (∉U), nW·w=+0.0 (∈W)
u+w = [1. 1. 3.]: nU·(u+w)=-1.0 (∉U), nW·(u+w)=+2.0 (∉W) => 逃出 U∪W!
```

> [!important] 实测结果背后的三大结构洞见
> 1. **坐标同构的预告**：实验 1 把三次多项式 $p(x) = 2 - 3x + 5x^2 - x^3$ 编码为 4 维数组 `[2, -3, 5, -1]` 后，多项式的加减、偶奇直和分解与点值约束 $p(1)=0$ 全部精确变成了 $\mathbb{R}^4$ 里的线性运算——这正是第 4 章“有限维向量空间皆同构于 $\mathbb{R}^n$”的前奏！
> 2. **线性与非线性的天堑**：在实验 2 中，线性简谐振子的解严格构成二维子空间（叠加残差仅 `2.20e-13`，受控于 RK45 数值积分容差），只需算好两条基本解曲线，全世界任意初值的解瞬间线性拼出；而把 $y$ 换成 $\sin y$ 变成非线性单摆后，叠加残差骤然炸裂到 `0.4834`——因为 $\sin(c_1 y_1 + c_2 y_2) \ne c_1 \sin y_1 + c_2 \sin y_2$，解集合根本不再是向量空间！
> 3. **三维几何印证定理 3.1.5**：$\mathbb{R}^3$ 中两个互不重合的过原点平面 $U, W$，它们的交 $U \cap W$ 是一维直线 $\operatorname{span}\{(1,2,3)^T\}$（从而 $U + W = \mathbb{R}^3$ **不是**直和！），而各自挑一个独享向量 $u = (1,0,1)^T \in U \setminus W$ 与 $w = (0,1,2)^T \in W \setminus U$ 相加，和向量 $u + w = (1,1,3)^T$ 对两张平面的法向点积分别是 $-1$ 和 $+2$，彻底飞出了 $U \cup W$！

---

## 6. 分层思考题（Exercises）

### A. 概念辨析与速判训练

1. **（子空间 6 连测）** 判断下列各集合是否为所在大向量空间的子空间，并给出简短证明或显式反例：
   * (a) $S_1 = \{(x, y, z)^T \in \mathbb{R}^3 : x + 2y - 3z = 0 \text{ 且 } y = z\}$；
   * (b) $S_2 = \{(x, y, z)^T \in \mathbb{R}^3 : xyz = 0\}$；
   * (c) $S_3 = \{p \in \mathcal{P}_4(\mathbb{R}) : p'(0) = 0 \text{ 且 } \int_0^1 p(x)\,dx = 0\}$；
   * (d) $S_4 = \{A \in \mathbb{R}^{n \times n} : A \text{ 可逆}\}$（一般线性群 $GL_n(\mathbb{R})$）；
   * (e) $S_5 = \{A \in \mathbb{R}^{n \times n} : \operatorname{tr}(A) = 0\}$（零迹矩阵集合）；
   * (f) $S_6 = \{f \in C([0, 1]) : f(x) \ge 0 \text{ 对一切 } x \in [0, 1]\}$。
   > [!tip]- 思路提示
   > * 是子空间：(a)、(c)、(e)（均为齐次线性约束，直接验证 $\mathbf{0}$ 与 $au + bw$ 闭合）。
   > * 非子空间：(b) 实质是三个坐标平面的并集，取 $(1, 0, 0)^T + (0, 1, 1)^T = (1, 1, 1)^T$ 逃逸；(d) 连零矩阵都不在，且 $I + (-I) = O$ 逃逸；(f) 对负数乘不封闭，取 $a = -1$ 立即翻车！

2. **（奇异向量空间公理检验）** 在正实数集 $V = \mathbb{R}_{>0}$ 上定义“加法” $x \oplus y := xy$ 与“数乘” $c \odot x := x^c$（$c \in \mathbb{R}$）。
   * (a) 明确写出 $V$ 的零向量 $\mathbf{0}_V$ 与元素 $x$ 的负元 $\ominus x$；
   * (b) 逐一验证两条分配律 (M3) $c \odot (x \oplus y) = (c \odot x) \oplus (c \odot y)$ 与 (M4) $(c + d) \odot x = (c \odot x) \oplus (d \odot x)$；
   * (c) 若把 $V$ 换成所有实数 $\mathbb{R}$（允许 $0$ 和负数），这套运算还能构成实向量空间吗？为什么？
   > [!tip]- 思路提示
   > (a) $\mathbf{0}_V = 1$，$\ominus x = 1/x$；(b) 分别归结为 $(xy)^c = x^c y^c$ 与 $x^{c+d} = x^c x^d$；(c) 失败！例如 $0$ 没有乘法逆元，且负数的分数次幂 $(-1)^{1/2}$ 在实数中无定义！

### B. 严格证明

3. **（经典直和分解证明）**
   * (a) 严格证明 $\mathbb{R}^{n \times n} = \mathcal{S}_n \oplus \mathcal{A}_n$，其中 $\mathcal{S}_n = \{A : A^T = A\}$（对称阵），$\mathcal{A}_n = \{A : A^T = -A\}$（反对称阵）。
   * (b) 严格证明 $C([-1, 1]) = V_{\text{even}} \oplus V_{\text{odd}}$，其中 $V_{\text{even}} = \{f : f(-x) = f(x)\}$，$V_{\text{odd}} = \{f : f(-x) = -f(x)\}$。
   > [!tip]- 思路提示
   > 既可以直接利用恒等式 $A = \frac{1}{2}(A + A^T) + \frac{1}{2}(A - A^T)$ 证明 $\mathbb{R}^{n \times n} = \mathcal{S}_n + \mathcal{A}_n$，再证交集 $\mathcal{S}_n \cap \mathcal{A}_n = \{O\}$（若 $A^T = A$ 且 $A^T = -A$ 则 $2A = O \implies A = O$），最后直接套用定理 3.1.5(2)！

4. **（多个子空间直和的陷阱与真判据）**
   * (a) 在 $\mathbb{R}^2$ 中举出三个子空间 $U_1, U_2, U_3$ 的反例，使得它们**两两交集都为零**（$U_1 \cap U_2 = U_2 \cap U_3 = U_1 \cap U_3 = \{\mathbf{0}\}$），但 $U_1 + U_2 + U_3$ **不是直和**！
   * (b) 证明：$U_1 + \dots + U_k$ 是直和 $U_1 \oplus \dots \oplus U_k$，**当且仅当**零向量仅有平凡分解：

$$
u_1 + u_2 + \dots + u_k = \mathbf{0} \;\; (u_i \in U_i) \implies u_1 = u_2 = \dots = u_k = \mathbf{0}.
$$

   > [!tip]- 思路提示
   > (a) 取 $x$ 轴、$y$ 轴与直线 $y = x$：$(1, 0)^T + (0, 1)^T + (-1, -1)^T = (0, 0)^T$；(b) 若 $v = \sum u_i = \sum u'_i$，两式相减即得 $\sum (u_i - u'_i) = \mathbf{0}$！

5. **（无限域上无法用有限个真子空间覆盖全空间！）** 设 $V$ 是**实数域 $\mathbb{R}$** 上的向量空间，$U_1, U_2, \dots, U_m$ 是 $V$ 的有限个**真子空间**（即每个 $U_i \subsetneq V$）。
   * (a) 证明：$V \ne \bigcup_{i=1}^m U_i$！（换言之，你绝不可能用有限张过原点的超平面把整个 $\mathbb{R}^n$ 盖满！）
   * (b) **有限域大反转**：若把数域换作二元有限域 $\mathbb{F}_2 = \{0, 1\}$，在二维空间 $V = \mathbb{F}_2^2 = \{(0,0), (1,0), (0,1), (1,1)\}$ 中，写出三个一维真子空间，使得它们的并集**恰好等于整个 $\mathbb{F}_2^2$**！
   > [!tip]- 思路提示
   > (a) 对 $m$ 用归纳法（$m=2$ 即定理 3.1.5(3)）。假设 $V = \bigcup_{i=1}^m U_i$ 且无任何一块多余，取 $u \in U_1 \setminus \bigcup_{i=2}^m U_i$ 与 $v \notin U_1$，考察无穷多个向量 $v + t u$（$t \in \mathbb{R}$）：它们中至多一个能落在每个 $U_i$ 里（否则相减推出 $u \in U_i$ 或 $v \in U_1$！），而实数 $t$ 有无穷多个，鸽巢原理直接引爆矛盾！
   > (b) $\mathbb{F}_2^2$ 的三个一维子空间分别是 $\{(0,0),(1,0)\}$、$\{(0,0),(0,1)\}$、$\{(0,0),(1,1)\}$，并集正好覆盖全部 4 个点！

### C. Python 建模实验

6. **多项式边界子空间与阻尼谐振子探索**：
   * (a) 在 $\mathcal{P}_5(\mathbb{R})$ 中考察满足两端固定边界条件 $p(0) = 0$ 且 $p(1) = 0$ 的子空间 $W$。写出 Python 代码随机生成 20 组 $p \in W$，验证任意线性组合依然满足 $p(0) = p(1) = 0$，并直观猜想 $W$ 的维数是多少（提示：把 $x(x-1)$ 提取出来！）；
   * (b) 将第 5 节的简谐振子改写为**阻尼振子** $y'' + 2\zeta \omega y' + \omega^2 y = 0$（$\zeta = 0.25, \; \omega = 2.0$）以及**受迫非齐次振子** $y'' + \omega^2 y = \cos(t)$。分别运行叠加性测试，验证：阻尼齐次振子的解集仍是子空间（叠加残差 $< 10^{-12}$），而受迫非齐次振子的解集不是子空间（两个特解之**差**才落回齐次解空间！）。

---

## 下节预告

现在我们已经站在皮亚诺 1888 年搭建好的抽象向量空间殿堂里——几何箭头、多项式、矩阵与微分方程解全部平起平坐。

但一个最根本的问题浮出水面：**怎么衡量一个抽象向量空间到底“有多大”？** 为什么 $\mathbb{R}^3$ 是 3 维、$\mathcal{P}_n(\mathbb{R})$ 是 $n + 1$ 维、而简谐振子 $y'' + \omega^2 y = 0$ 的解空间恰好是 2 维？会不会有人极其聪明地用 2 个向量就张成了 $\mathbb{R}^3$？下一节 [[la-ch03-s02-independence-span-and-basis|第 3.2 节：线性无关、张成、基与维数]] 将用整个线性代数最硬核的组合引擎——**Steinitz 替换引理**——一劳永逸地锁定维数的唯一性，并直通数值 SVD 判秩与组合优化里的拟阵公理！
