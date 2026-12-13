---
title: "4.2 强对偶定理与影子价格"
book: continuous-optimization
part: "Part I"
chapter: "04"
section: "02"
type: section
mastery: todo
aliases:
  - "Strong Duality Theorem"
  - "强对偶定理"
  - "Complementary Slackness"
  - "Shadow Price"
prerequisites:
  - "[[co-ch03-s02-simplex-tableau-and-pivoting]]"
  - "[[co-ch04-s01-deriving-the-dual-and-economics]]"
bridges:
  - "[[co-ch04-s03-farkas-lemma-and-zero-sum-games]]"
  - "[[co-ch04-s04-dual-simplex-and-sensitivity-analysis]]"
  - "[[ma-ch14-s01-convex-sets-and-separating-hyperplane]]"
  - "[[ma-ch10-s05-extrema-and-lagrange-multipliers]]"
tags:
  - math/continuous-optimization
  - math/duality
  - math/optimization
updated: 2026-12-10
---

# 第 4 章 第 2 节：弱对偶、强对偶与互补松弛（Weak Duality, Strong Duality, and Complementary Slackness）

> [!quote] George Dantzig 回忆 1947 年秋天拜访冯·诺依曼
> “我花了一分钟在黑板上写下线性规划的数学模型。冯·诺依曼只看了一眼，立刻说：‘哦，是这个啊！’然后接下来的一个半小时里，他直接站着对我口述了一整套关于对偶性的数学讲座——我当时连笔记本都来不及掏。”

---

## 1. 历史与现实引子：一次改变运筹学与经济学的拜访

1947 年 10 月，年轻的数学家**乔治·丹齐格（George Dantzig）**刚为美国空军的后勤调度问题发明了单纯形法，急切地想听听当时数学界头号大脑的意见。他乘车前往普林斯顿高等研究院，敲开了**约翰·冯·诺依曼（John von Neumann）**的办公室门。

丹齐格本以为要花半天解释自己的新模型。没想到他刚在黑板上写完线性目标和不等式约束，冯·诺依曼瞬间脱口而出：这和他早年建立的**二人零和博弈极小极大定理（Minimax Theorem）**骨子里是同一件事！冯·诺依曼当场在黑板上写出了与原问题镜像对称的**对偶问题（Dual Problem）**，并猜想两者的最优值完全相等。

几乎在同一时代的大洋彼岸，苏联数学家兼经济学家**列昂尼德·康托罗维奇（Leonid Kantorovich）**早在 1939 年为胶合板厂做排产规划时，就独立发现了这组神秘的对偶变量，并称之为“**客观决定的估值（Objectively Determined Valuations）**”——也就是现代经济学中鼎鼎大名的**影子价格（Shadow Prices）**。这项洞察后来为康托罗维奇赢得了 **1975 年诺贝尔经济学奖**。

为什么对偶理论被公认为线性规划乃至整个现代优化的皇冠明珠？因为它同时回答了三个震撼人心的问题：
1. **数学证明层面**：你怎么向老板**百分百证明**你找到的调度方案已经达到理论极限，绝不可能还有更赚钱的方案？（靠对偶解给出铁证如山的上界！）
2. **经济学层面**：工厂/云集群里哪项资源才是真正的瓶颈？多买 1 单位该资源最多愿意出多少钱？（对偶最优解直接报出精确的边际价格！）
3. **算法工程层面**：为什么现代工业求解器能用 [[co-ch04-s04-dual-simplex-and-sensitivity-analysis|对偶单纯形法]] 和 [[co-ch12-s03-primal-dual-interior-point-methods|原始-对偶内点法]] 在几秒内解出百万变量规划？核心引擎全是对偶性。

---

## 2. 背景补给站：矩阵转置、内积与基矩阵

> [!info]- 背景补给（线性代数速查）：本节用到的 4 个关键工具
> 1. **列向量与内积**：本书默认向量 $c, x \in \mathbb{R}^n$、$b, y \in \mathbb{R}^m$ 都是**列向量**。两个同维向量的内积写成 $c^T x = \sum_{j=1}^n c_j x_j$，它是一个标量（$1 \times 1$ 矩阵），因此转置等于自身：$(c^T x)^T = x^T c = c^T x$。
> 2. **矩阵乘积的转置律**：$(Ax)^T = x^T A^T$，从而 $y^T (Ax) = (y^T A) x = (A^T y)^T x$。这是下面弱对偶证明里唯一用到的代数恒等式！
> 3. **向量不等式**：写 $u \le v$ 表示**逐分量成立**（对所有 $i$ 有 $u_i \le v_i$）。如果 $u \le v$ 且向量 $w \ge 0$（所有分量非负），那么做内积保持不等号方向：$w^T u \le w^T v$。
> 4. **基矩阵（Basis Matrix）**：把不等式 $Ax \le b$ 加上松弛变量 $s \ge 0$ 写成标准等式 $\tilde{A}\tilde{x} = b$（其中 $\tilde{A} = [A \;\; I]$ 行满秩为 $m$）。单纯形法每一步挑出 $m$ 个线性无关的列组成 $m \times m$ 可逆方阵 $B$，称为**基矩阵**；其余列组成 $N$。对应的变量拆为基变量 $\tilde{x}_B = B^{-1} b \ge 0$ 与非基变量 $\tilde{x}_N = 0$。

---

## 3. 经济学直觉：AI 算力云集群的“资源收购博弈”

在进入抽象符号前，先看一个具体到可以直接心算的现实模型——后面我们还会用它贯穿证明与 Python 实验。

### 原问题（Primal Problem）：云厂商的排产最大化
一家 AI 算力云服务商对外出售两种按小时计费的算力套餐：
* $x_1$：**大模型训练集群（Training Pods）**，每套每小时净收益 $5$ 千元；
* $x_2$：**在线推理集群（Inference Pods）**，每套每小时净收益 $4$ 千元。

机房受限于三项稀缺资源：
1. **高端 GPU 卡池**（共 $100$ 张）：每套训练耗 $2$ 张，每套推理耗 $1$ 张 $\implies 2x_1 + x_2 \le 100$；
2. **高速互联带宽**（共 $80$ 单位）：训练和推理每套各耗 $1$ 单位 $\implies x_1 + x_2 \le 80$；
3. **高功耗训练机架上限**（最多部署 $40$ 套训练集群）：$x_1 \le 40$。

于是服务商要解的**原问题 $(P)$** 是：
$$\begin{aligned}
\max \quad & z = 5x_1 + 4x_2 \\
\text{s.t.} \quad & 2x_1 + x_2 \le 100 \\
& x_1 + x_2 \le 80 \\
& x_1 \le 40 \\
& x_1, x_2 \ge 0.
\end{aligned}$$

### 对偶问题（Dual Problem）：外部收购商的“打包买断报价”
现在想象一位竞争对手想**把你机房里的全部资源一次性打包租走**，他分别给每张 GPU 卡、每单位带宽、每个训练机架配额报出单价 $y_1, y_2, y_3 \ge 0$（千元/单位）。

要想让你愿意把资源租给他而不是自己跑业务，他的报价必须满足一条底线：**打包卖掉生产 1 套产品所需的资源，拿到的租金不能少于你自己生产这套产品赚的利润！**
* 对 1 套训练集群（耗 $2$ 卡 + $1$ 带宽 + $1$ 机架，利润 $5$）：$2y_1 + y_2 + y_3 \ge 5$；
* 对 1 套推理集群（耗 $1$ 卡 + $1$ 带宽 + $0$ 机架，利润 $4$）：$y_1 + y_2 \ge 4$。

而收购商当然想花**最少的总收购费** $w = 100y_1 + 80y_2 + 40y_3$ 把你全部资源买断。于是他要解的**对偶问题 $(D)$** 自然诞生了：
$$\begin{aligned}
\min \quad & w = 100y_1 + 80y_2 + 40y_3 \\
\text{s.t.} \quad & 2y_1 + y_2 + y_3 \ge 5 \\
& y_1 + y_2 \ge 4 \\
& y_1, y_2, y_3 \ge 0.
\end{aligned}$$

写成一般矩阵形式，我们得到经典的**对称对偶对（Symmetric Primal-Dual Pair）**：

| 原问题 $(P)$ | 对偶问题 $(D)$ |
| :--- | :--- |
| $\max \; c^T x$ | $\min \; b^T y$ |
| $\text{s.t.} \; Ax \le b, \quad x \ge 0$ | $\text{s.t.} \; A^T y \ge c, \quad y \ge 0$ |

*(注：一般等式约束、无符号约束变量的对偶转换规则总表见 [[co-ch04-s01-deriving-the-dual-and-economics|第 4.1 节]]。)*

---

## 4. 三大核心定理：草稿思维 + 严密证明

### 4.1 弱对偶定理（Weak Duality Theorem）：三行改变世界的代数

> [!abstract] 定理 4.2.1（弱对偶定理 / Weak Duality Theorem）
> 设 $x$ 是原问题 $(P)$ 的任意可行解，$y$ 是对偶问题 $(D)$ 的任意可行解，则必有：
>
> $$
> c^T x \le b^T y.
> $$

> [!tip] 经济学直觉
> 既然收购商的定价保证了“卖原料永远比自己加工划算”，那么他买断你全部原料的总出价 $b^T y$，当然**不可能低于**你用这些原料能赚到的利润 $c^T x$！

> [!example]- 正式证明（点击展开自测——短到令人拍案叫绝）
> 因为 $x$ 对 $(P)$ 可行，有 $Ax \le b$ 且 $x \ge 0$；因为 $y$ 对 $(D)$ 可行，有 $A^T y \ge c$ 且 $y \ge 0$。
> 直接连用两次“非负向量内积保序”：
>
> $$
> c^T x \overset{(A^T y \ge c, \, x \ge 0)}{\le} (A^T y)^T x = y^T A x \overset{(Ax \le b, \, y \ge 0)}{\le} y^T b = b^T y.
> $$
>
> 证毕。 $\blacksquare$

**弱对偶立刻送出 3 条极其实用的免费推论**：
1. **最优性铁证（Optimality Certificate）**：如果某天你碰巧凑出一对可行解 $(x^*, y^*)$ 满足 $c^T x^* = b^T y^*$，**立刻停手**——$x^*$ 必是原问题全局最优解，$y^*$ 必是对偶全局最优解！（因为对任意可行 $x$，都有 $c^T x \le b^T y^* = c^T x^*$。）
2. **无界推不可行**：如果原问题 $(P)$ 无界（利润能冲到 $+\infty$），对偶问题 $(D)$ 必然**不可行**（否则随便一个可行 $y$ 都会给利润封顶 $b^T y$）。
3. **反之亦然**：如果对偶问题 $(D)$ 无界（目标冲向 $-\infty$），原问题 $(P)$ 必然不可行。

---

### 4.2 强对偶定理（Strong Duality Theorem）：零间隙的奇迹

弱对偶只说 $c^T x^* \le b^T y^*$，中间会不会存在一道永远合不拢的“对偶间隙（Duality Gap）”？
*(预告：在 [[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap|《离散与组合优化》第 5.1 节]] 中，这个间隙真的会出现！)*

但在**线性规划**的世界里，奇迹发生了——只要一方有有限最优解，对偶间隙严格为零！

> [!abstract] 定理 4.2.2（强对偶定理 / Strong Duality Theorem）
> 如果原问题 $(P)$ 存在有限最优解 $x^*$，那么对偶问题 $(D)$ 也必然存在有限最优解 $y^*$，并且两者的最优目标值**严格相等**：
>
> $$
> c^T x^* = b^T y^*.
> $$

> [!tip] 草稿思维（Scratchwork：对偶最优解藏在单纯形表的哪里？）
> 怎样凭空“变”出一个满足 $A^T y^* \ge c$、$y^* \ge 0$ 且 $b^T y^* = c^T x^*$ 的向量 $y^*$？
>
> 回想我们在 [[co-ch03-s02-simplex-tableau-and-pivoting|第 3.2 节：单纯形法]] 里学过的东西！把原问题引入松弛变量 $s \ge 0$ 变成标准等式形式：
>
> $$
> \max \; \tilde{c}^T \tilde{x} \quad \text{s.t.} \quad \tilde{A} \tilde{x} = b, \; \tilde{x} \ge 0, \qquad \text{其中 } \tilde{A} = [A \;\; I], \;\; \tilde{c} = \begin{pmatrix} c \\ 0 \end{pmatrix}.
> $$
>
> 既然原问题有有限最优解，用带 Bland 防循环规则的单纯形法（[[co-ch03-s03-cycling-and-anti-cycling-rules|第 3.3 节]]），它一定会在有限步内停在某个最优基 $B$ 上！
> 单纯形法在最优基 $B$ 停机的**充要条件**是什么？所有变量的检验数（Reduced Costs，对于最大化问题）都**非正**：
>
> $$
> \tilde{c}^T - c_B^T B^{-1} \tilde{A} \le 0^T \iff (c_B^T B^{-1}) \tilde{A} \ge \tilde{c}^T.
> $$
>
> **屏住呼吸看括号里那个向量**：令
>
> $$
> (y^*)^T = c_B^T B^{-1}, \quad \text{即 } y^* = (B^{-1})^T c_B.
> $$
>
> 把 $\tilde{A} = [A \;\; I]$ 和 $\tilde{c}^T = [c^T \;\; 0^T]$ 拆开代回上面那个不等式：
> * 前半段（对应 $A$）：$(y^*)^T A \ge c^T \iff A^T y^* \ge c$！
> * 后半段（对应单位阵 $I$）：$(y^*)^T I \ge 0^T \iff y^* \ge 0$！
> * 再算目标值：$b^T y^* = (y^*)^T b = c_B^T (B^{-1} b) = c_B^T \tilde{x}_B^* = c^T x^*$！
>
> **天哪！单纯形法最终表里的单纯形乘子 $c_B^T B^{-1}$，竟然就是我们要找的对偶最优解！**

> [!example]- 正式证明（基于最优单纯形基的构造性证明，点击展开自测）
> 为原问题 $(P)$ 引入松弛变量 $s \in \mathbb{R}^m_{\ge 0}$，改写为等价的标准等式型线性规划：
>
> $$
> \max \; \tilde{c}^T \tilde{x} \quad \text{s.t.} \quad \tilde{A}\tilde{x} = b, \;\; \tilde{x} \ge 0,
> $$
>
> 其中 $\tilde{x} = \begin{pmatrix} x \\ s \end{pmatrix} \in \mathbb{R}^{n+m}$，$\tilde{A} = [A \;\; I_m] \in \mathbb{R}^{m \times (n+m)}$，$\tilde{c} = \begin{pmatrix} c \\ 0 \end{pmatrix} \in \mathbb{R}^{n+m}$。注意 $\tilde{A}$ 因含 $I_m$ 自动行满秩（$\operatorname{rank}(\tilde{A}) = m$）。
>
> 由于 $(P)$ 存在有限最优解，由 [[co-ch02-s04-fundamental-theorem-and-minkowski-weyl|线性规划基本定理]] 与 [[co-ch03-s03-cycling-and-anti-cycling-rules|Bland 规则有限终止定理]]，单纯形法必终止于某个最优基 $B \in \mathbb{R}^{m \times m}$（可逆），对应的最优基本可行解满足 $\tilde{x}_B^* = B^{-1}b \ge 0$、$\tilde{x}_N^* = 0$，最优值为 $z^* = c_B^T \tilde{x}_B^* = c_B^T B^{-1} b$。
>
> 根据最大化型单纯形法的最优性条件，对所有列均有检验数 $\bar{c}^T = \tilde{c}^T - c_B^T B^{-1} \tilde{A} \le 0^T$，即：
>
> $$
> c_B^T B^{-1} \tilde{A} \ge \tilde{c}^T.
> $$
>
> 现在定义向量 $y^* = (B^{-1})^T c_B \in \mathbb{R}^m$（即 $(y^*)^T = c_B^T B^{-1}$）。将 $\tilde{A} = [A \;\; I_m]$ 与 $\tilde{c}^T = [c^T \;\; 0^T]$ 分块代入上式，立刻得到：
>
> $$
> \begin{bmatrix} (y^*)^T A & (y^*)^T I_m \end{bmatrix} \ge \begin{bmatrix} c^T & 0^T \end{bmatrix} \implies \begin{cases} A^T y^* \ge c, \\ y^* \ge 0. \end{cases}
> $$
>
> 这证明了 **$y^*$ 是对偶问题 $(D)$ 的可行解**。
>
> 接着计算 $y^*$ 的对偶目标值：
>
> $$
> b^T y^* = (y^*)^T b = c_B^T B^{-1} b = c_B^T \tilde{x}_B^* = \tilde{c}^T \tilde{x}^* = c^T x^*.
> $$
>
> 结合定理 4.2.1（弱对偶定理），对 $(D)$ 的任意可行解 $y$ 都有 $b^T y \ge c^T x^* = b^T y^*$，因此 $y^*$ 必是 $(D)$ 的最优解，且两者的最优值严格相等。 $\blacksquare$

> [!tip] 跨书深层视角：还有一条不依赖单纯形法的纯几何证明！
> 上面的证明优雅地把算法和定理合二为一。但如果你不想依赖任何算法，只想用纯数学分析证明强对偶，怎么做？在下一节 [[co-ch04-s03-farkas-lemma-and-zero-sum-games|第 4.3 节：Farkas 引理]] 中，我们会直接调用《数学分析》里的 [[ma-ch14-s01-convex-sets-and-separating-hyperplane|超平面分离定理（Separating Hyperplane Theorem）]]，给出一条完全独立于算法的纯几何证明——这也正是强对偶能推广到一般凸优化 KKT 条件（[[co-ch08-s03-kkt-conditions-and-fenchel-duality|第 8.3 节]]）的原因。

**手算验证我们的 AI 算力集群例子**：
在 $(P)$ 里，GPU 约束 $2x_1 + x_2 = 100$ 与带宽约束 $x_1 + x_2 = 80$ 相交于 $x^* = (20, 60)$，此时机架松弛量 $s_3^* = 40 - 20 = 20 > 0$，最优利润 $z^* = 5(20) + 4(60) = 340$。
此时基变量为 $(x_1, x_2, s_3)$，对应基矩阵与逆矩阵为：

$$
B = \begin{pmatrix} 2 & 1 & 0 \\ 1 & 1 & 0 \\ 1 & 0 & 1 \end{pmatrix}, \qquad B^{-1} = \begin{pmatrix} 1 & -1 & 0 \\ -1 & 2 & 0 \\ -1 & 1 & 1 \end{pmatrix}, \qquad c_B = \begin{pmatrix} 5 \\ 4 \\ 0 \end{pmatrix}.
$$

立刻算出对偶最优解：

$$
(y^*)^T = c_B^T B^{-1} = \begin{pmatrix} 5 & 4 & 0 \end{pmatrix} \begin{pmatrix} 1 & -1 & 0 \\ -1 & 2 & 0 \\ -1 & 1 & 1 \end{pmatrix} = \begin{pmatrix} 1 & 3 & 0 \end{pmatrix}.
$$

验证对偶最优值：$w^* = 100(1) + 80(3) + 40(0) = 340 = z^*$！严丝合缝！

---

### 4.3 互补松弛定理（Complementary Slackness）：免费商品价格为零

把弱对偶链条里的“$\le$”全部逼成“$=$”，立刻蹦出一条既能快速验算、又有深刻经济学含义的定理：

> [!abstract] 定理 4.2.3（互补松弛定理 / Complementary Slackness）
> 设 $x^*$ 是 $(P)$ 的可行解，$y^*$ 是 $(D)$ 的可行解。那么 $x^*$ 与 $y^*$ **同时达到最优**，当且仅当以下两组互补条件同时成立：
> 1. **原约束与对偶变量互补**：对每个资源 $i = 1, \dots, m$，
>
> $$
> y_i^* \bigl(b_i - (Ax^*)_i\bigr) = 0.
> $$
>
> 2. **对偶约束与原变量互补**：对每个产品 $j = 1, \dots, n$，
>
> $$
> x_j^* \bigl((A^T y^*)_j - c_j\bigr) = 0.
> $$

> [!example]- 正式证明（点击展开自测）
> 回看弱对偶的不等式链：
>
> $$
> c^T x^* \le (A^T y^*)^T x^* = (y^*)^T A x^* \le (y^*)^T b.
> $$
>
> 由强对偶定理，$x^*, y^*$ 同为最优 $\iff c^T x^* = b^T y^*$ $\iff$ 上式两个不等号**同时取等**，即：
>
> $$
> (y^*)^T (b - Ax^*) = 0 \quad \text{且} \quad (x^*)^T (A^T y^* - c) = 0.
> $$
>
> 注意由可行性，向量 $y^* \ge 0$、$b - Ax^* \ge 0$、$x^* \ge 0$、$A^T y^* - c \ge 0$。**一串非负数之和等于 $0$，当且仅当每一项都等于 $0$**！由此即得两式逐分量成立。 $\blacksquare$

**把它翻译成人话（经济学与运维决策金律）**：
1. **如果第 $i$ 项资源还有剩余（$b_i - (Ax^*)_i > 0$），它的影子价格必为 $y_i^* = 0$**。
   * 在我们的机房例子里，训练机架上限 $40$ 只用了 $20$，还空着 $20$ 个机架，所以 $y_3^* = 0$。花钱多扩建训练机架配额，总收益一分钱都不会涨！
2. **如果某个产品生产了正数量（$x_j^* > 0$），它的资源影子成本必刚好等于单位利润（$(A^T y^*)_j = c_j$）**；反之，如果某产品的资源估值严格高于利润（$(A^T y^*)_j > c_j$），最优策略必定是**彻底停产**（$x_j^* = 0$）——造它是在糟蹋稀缺资源！

> [!warning] 常见坑点：原问题与对偶问题可能同时不可行！
> 很多初学者误以为“原问题不可行 $\implies$ 对偶问题一定无界”。错！一共有 **4 种**可能结局（3 种成立，1 种在非退化组合中也会出现）：
>
> | 原问题 $(P)$ | 对偶问题 $(D)$ | 是否可能？ |
> | :--- | :--- | :--- |
> | 有限最优 | 有限最优（且值相等） | 可能（强对偶） |
> | 无界 | 不可行 | 可能（弱对偶） |
> | 不可行 | 无界 | 可能（弱对偶） |
> | **不可行** | **不可行** | **可能！**（例如 $\max x_1$ s.t. $x_1 - x_2 \le -1, \; -x_1 + x_2 \le -1$） |

---

## 5. 现实世界应用与 Python 建模实战

影子价格（对偶变量）绝不只是课本概念，它每天都在默默为万亿级基础设施定价：

* **电力现货市场（节点边际电价 LMP）**：电网调度本质上是一个巨型直流最优潮流线性规划；每条输电线路拥堵约束对应的对偶变量 $y_i^*$，直接决定不同地区每度电的实时批发价格。
* **云计算与广告竞价**：数据中心把 CPU / 内存 / GPU / 带宽建模成线性资源约束，求解出的对偶变量即为内部计费的“边际稀缺成本”，自动引导任务避开拥堵节点。
* **供应链瓶颈诊断**：在数千种零部件的排产 LP 里，工程团队不需要靠猜——把对偶解 $y^*$ 从大到小排个序，排第一的约束就是最值得花钱扩容的瓶颈。

### Python 实战：用 SciPy（HiGHS 求解器）验证强对偶、互补松弛与影子价格

下面这段代码求解我们的 AI 算力集群模型，不仅验证强对偶与互补松弛，还会做**资源扰动实验**，让你亲眼看到影子价格怎么精确预测利润增量（以及超过有效区间后为什么会失效！）：

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import linprog

# 1. 原问题：max 5*x1 + 4*x2  <=>  min -5*x1 - 4*x2
c_primal = [-5.0, -4.0]
A_ub = [
    [2.0, 1.0],   # GPU 卡数 <= 100
    [1.0, 1.0],   # 高速带宽 <= 80
    [1.0, 0.0],   # 训练机架上限 <= 40
]
b_ub = [100.0, 80.0, 40.0]

res_p = linprog(c=c_primal, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
z_star = -res_p.fun
# 注意：linprog 求解的是 min(-z)，所以 marginals = d(-z)/db <= 0，取负号得 d(z)/db >= 0
shadow_prices = -res_p.ineqlin.marginals
slacks = res_p.ineqlin.residual

print(f"原问题最优解 x* = {res_p.x},  最优利润 z* = {z_star:.2f} 千元")
print(f"三项资源剩余量 (b - Ax*) = {slacks}")
print(f"HiGHS 直接给出的影子价格 = {shadow_prices}")

# 2. 显式求解对偶问题：min 100*y1 + 80*y2 + 40*y3  s.t.  A^T y >= [5, 4], y >= 0
res_d = linprog(
    c=b_ub,
    A_ub=-np.array(A_ub).T,
    b_ub=-np.array([5.0, 4.0]),
    bounds=(0, None),
    method="highs",
)
print(f"对偶问题最优解 y* = {res_d.x},  最优收购价 w* = {res_d.fun:.2f} 千元")
print(f"强对偶间隙 |z* - w*|     = {abs(z_star - res_d.fun):.2e}")
print(f"互补松弛检验 y_i * s_i   = {res_d.x * slacks}")

# 3. 扰动实验：验证影子价格的精确预测力（以及换基后的失效）
print("\n--- 资源扩容扰动实验 ---")
tests = [
    ("GPU +1 张",        [1, 0, 0]),
    ("带宽 +1 单位",     [0, 1, 0]),
    ("机架上限 +1 套",   [0, 0, 1]),
    ("带宽 +30（超区间）", [0, 30, 0]),
]
for label, delta in tests:
    r = linprog(c=c_primal, A_ub=A_ub, b_ub=np.array(b_ub) + delta, bounds=(0, None), method="highs")
    print(f"{label:18s} -> 新利润 = {-r.fun:6.2f}  (变化量 = {-r.fun - z_star:+6.2f})")

# 4. 可视化 2D 可行域、紧约束与最优等值线
x1 = np.linspace(0, 60, 400)
y_gpu, y_bw = 100 - 2 * x1, 80 - x1
y_feas = np.minimum(y_gpu, y_bw)
mask = (x1 <= 40) & (y_feas >= 0)

fig, ax = plt.subplots(figsize=(6.5, 5))
ax.fill_between(x1[mask], 0, y_feas[mask], alpha=0.22, label="可行域 (Feasible Region)")
ax.plot(x1, y_gpu, label=r"GPU: $2x_1 + x_2 = 100$ (紧约束, $y_1^*=1$)")
ax.plot(x1, y_bw, label=r"带宽: $x_1 + x_2 = 80$ (紧约束, $y_2^*=3$)")
ax.axvline(40, linestyle="--", color="gray", label=r"机架上限: $x_1 = 40$ (松弛, $y_3^*=0$)")
ax.plot(x1, (340 - 5 * x1) / 4, linestyle=":", color="crimson", label=r"最优目标线: $5x_1 + 4x_2 = 340$")
ax.scatter([20], [60], color="crimson", zorder=5, s=60)
ax.annotate(r"$x^*=(20, 60),\, z^*=340$", xy=(20, 60), xytext=(24, 66),
            arrowprops=dict(arrowstyle="->"))
ax.set_xlim(0, 55); ax.set_ylim(0, 105)
ax.set_xlabel(r"$x_1$（训练集群）"); ax.set_ylabel(r"$x_2$（推理集群）")
ax.legend(loc="upper right", fontsize=8.5); ax.grid(alpha=0.25)
plt.tight_layout(); plt.show()
```

**实测输出解读**：
```text
原问题最优解 x* = [20. 60.],  最优利润 z* = 340.00 千元
三项资源剩余量 (b - Ax*) = [ 0.  0. 20.]
HiGHS 直接给出的影子价格 = [1. 3. 0.]
对偶问题最优解 y* = [1. 3. 0.],  最优收购价 w* = 340.00 千元
强对偶间隙 |z* - w*|     = 0.00e+00
互补松弛检验 y_i * s_i   = [0. 0. 0.]

--- 资源扩容扰动实验 ---
GPU +1 张          -> 新利润 = 341.00  (变化量 =  +1.00)
带宽 +1 单位       -> 新利润 = 343.00  (变化量 =  +3.00)
机架上限 +1 套     -> 新利润 = 340.00  (变化量 =  +0.00)
带宽 +30（超区间） -> 新利润 = 400.00  (变化量 = +60.00)
```
> [!important] 为什么“带宽 +30”只涨了 $60$ 而不是 $30 \times 3 = 90$？
> 因为当带宽从 $80$ 增加到 $100$ 时，最优顶点沿着 GPU 边界一路滑到 $(0, 100)$，此时 $x_1$ 已经降到 $0$（换基了！）；再继续买超过 $100$ 的带宽就全变成闲置资源，影子价格瞬间跌回 $0$！——这就是下一章 [[co-ch04-s04-dual-simplex-and-sensitivity-analysis|第 4.4 节：对偶单纯形与灵敏度分析]] 要精确计算的边界。

---

## 6. 分层思考题（Exercises）

### A. 经济学与直觉辨析
1. 在上面的 AI 算力集群模型里，假设产品团队提出推出第 3 种产品“**微调套餐 $x_3$**”，每套耗 $1$ 张 GPU 卡、$2$ 单位带宽、$0$ 训练机架，单位利润为 $6.5$ 千元。**不重跑单纯形法**，只用已算出的影子价格 $y^* = (1, 3, 0)$，立刻判断值不值得生产 $x_3$？
   > [!tip]- 思路提示
   > 算一下生产 1 套 $x_3$ 消耗资源的影子成本：$1 \cdot y_1^* + 2 \cdot y_2^* = 1 + 6 = 7 > 6.5$。亏本！不值得生产（这就是 [[co-ch13-s01-dantzig-wolfe-and-column-generation|第 13.1 节：列生成]] 定价子问题的雏形）。
2. 某云厂商通过 LP 发现自己的“带宽影子价格”是 $3$ 千元/单位，而市场上租用额外带宽的单价是 $2$ 千元/单位。请解释为什么应该扩容，以及扩容有没有上限？

### B. 严格证明
3. **（利用互补松弛快速验证最优性）** 给定线性规划：

$$
\max \; 2x_1 + 4x_2 + 3x_3 \quad \text{s.t.} \quad \begin{cases} x_1 + 2x_2 + x_3 \le 10, \\ 2x_1 + x_2 + 2x_3 \le 12, \end{cases} \quad x_1, x_2, x_3 \ge 0.
$$

   有人声称 $x^* = (0, 4, 2)$ 是最优解。请写出它的对偶问题，并利用定理 4.2.3（互补松弛定理）**不跑单纯形法**直接判定他说的对不对。
4. **（无约束 / 等式型对偶的强对偶）** 对于标准等式型原问题 $\min \; c^T x \; \text{s.t.} \; Ax = b, \; x \ge 0$，其对偶问题是 $\max \; b^T y \; \text{s.t.} \; A^T y \le c$（$y$ 无符号限制）。请直接证明此形式下的弱对偶定理与互补松弛条件。
5. **（思考：退化陷阱）** 如果原问题的最优解 $x^*$ 处发生**退化（Degeneracy）**（即某个基变量取值恰好为 $0$），对偶最优解 $y^*$ 一定唯一吗？如果不唯一，“影子价格”在右端项增加和减少两个方向上会发生什么现象？

### C. Python 建模实验
6. 修改上面的 Python 代码，扫描带宽上限 $b_2 \in [40, 120]$，画出**最优利润函数 $v(b_2)$** 随 $b_2$ 变化的折线图。观察这条曲线：（a）它是凸函数还是凹函数？（b）每一段斜率正好等于什么？（c）它在哪些拐点处不可微？（这会直接把你带入 [[co-ch04-s04-dual-simplex-and-sensitivity-analysis|第 4.4 节：最优值函数]] 与《数学分析》的 [[ma-ch14-s02-subgradients-and-conjugates|第 14.2 节：次梯度]]！）

---

## 下节预告

刚才我们靠单纯形法的最优基证明了强对偶。如果抛开一切算法，只靠纯粹的凸几何直觉，强对偶究竟在说什么？下一节 [[co-ch04-s03-farkas-lemma-and-zero-sum-games|第 4.3 节：Farkas 引理与零和博弈]] 将用“点在凸锥外必能被一刀切开”的几何图像，给出强对偶最本质的证明。
