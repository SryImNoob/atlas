---
title: "1.1 优化的诞生与历史脉络"
book: continuous-optimization
part: "Part I"
chapter: "01"
section: "01"
type: section
mastery: todo
aliases:
  - "History of Optimization"
  - "Diet Problem"
  - "饮食问题"
  - "Global vs Local Minimum"
prerequisites:
  - "[[ma-ch01-s03-completeness-and-supremum]]"
  - "[[la-ch01-s02-vectors-dot-products-and-geometry]]"
bridges:
  - "[[co-ch01-s02-standard-form-and-modeling-grammar]]"
  - "[[co-ch02-s04-fundamental-theorem-and-minkowski-weyl]]"
  - "[[co-ch06-s01-convex-functions-epigraphs-and-jensen]]"
  - "[[ma-ch04-s03-continuous-functions-on-compact-sets]]"
  - "[[do-ch01-s01-history-euler-edmonds-karp]]"
tags:
  - math/continuous-optimization
  - math/linear-programming
  - math/history
  - math/optimization
updated: 2026-12-11
---

# 第 1 章 第 1 节：优化的诞生——从费马极值、康托罗维奇胶合板厂到丹齐格的空军排程

> [!quote] R. Tyrrell Rockafellar，1993 年 SIAM Review
> “事实上，优化中真正的分水岭并不在线性与非线性之间，而在**凸性与非凸性**之间。”
> *(In fact, the great watershed in optimization isn't between linearity and nonlinearity, but convexity and nonconvexity.)*

---

## 1. 历史与现实引子：四百年求索，从光线的捷径到现代算力世界

人类对“**最好、最快、最省**”的追问几乎与数学本身一样古老，但把这种直觉锻造成一门独立而强大的现代学科，经历了四次震撼人心的历史飞跃：

### 1.1 经典微积分与变分法（1637–1755）：没有不等式的优雅世界
1637 年，法国业余数学家**皮埃尔·德·费马（Pierre de Fermat）**在求曲线切线与极大极小值时，提出了天才的“拟等式法”（Adequality）——在极值点附近给自变量一个微小扰动 $e$，函数值的一阶变化量必须为零。半个世纪后，牛顿与莱布尼茨将其铸成微积分铁律 $f'(x^*) = 0$（见 [[ma-ch05-s02-mean-value-theorems|《数学分析》第 5.2 节：费马引理]]）。

1696 年 6 月，**约翰·伯努利（Johann Bernoulli）**在《教师学报》上向全欧洲数学家发出著名战书——**最速降线问题（Brachistochrone Problem）**：在重力作用下，质点沿哪条光滑曲线从高点 $A$ 滑到低点 $B$ 用时最短？（答案不是直线，而是摆线！）这道题催生了**欧拉-拉格朗日变分法（Euler-Lagrange Calculus of Variations）**，让人们第一次意识到优化的对象可以不止是几个数，甚至可以是整条函数曲线。欧拉甚至感叹：“宇宙中发生的一切，无不体现着某种极大或极小的法则。”

然而，经典微积分遇到一个致命软肋：**它只擅长处理光滑且无不等式边界的问题**。一旦面对“产能不能超上限、库存不能为负、营养不能低于标准”这类成百上千条**不等式约束**，最优解几乎总是卡在尖锐的“边界棱角”上，那里根本没有 $\nabla f(x^*) = 0$！

### 1.2 1939 康托罗维奇：列宁格勒胶合板厂里的隐秘革命
转折点来自工厂车间，而不是象牙塔。1938 年，苏联列宁格勒胶合板托拉斯（Plywood Trust）的工程师找上年轻的泛函分析专家**列昂尼德·康托罗维奇（Leonid Kantorovich）**求助：工厂有 8 台不同型号的旋切机，需要加工 5 种不同规格的木板，每台机器加工不同木板的效率各不相同，且成品必须按固定比例配套出厂——怎样排产才能让总套数最大？

康托罗维奇很快发现，这绝不只是胶合板厂的烦恼：钢铁下料、铁路调度、农作物轮作、运输配载，底层全都是**同一个数学结构**——在线性不等式约束下最大化线性目标！1939 年，他发表了划时代的小册子**《生产组织与计划中的数学方法》（*Mathematical Methods of Organizing and Planning Production*）**，不仅首次清晰定义了线性规划问题，还发明了“解乘子法（Resolving Multipliers）”——即今天经济学里鼎鼎大名的**影子价格**。遗憾的是，在当时的苏联计划经济体制下，这项工作被冷落了近二十年，直到 1975 年他才凭借此项开创性贡献荣获**诺贝尔经济学奖**。

### 1.3 1945 斯蒂格勒饮食问题：120 人天与 24 美分的传奇
1945 年，美国经济学家**乔治·斯蒂格勒（George Stigler，1982 年诺贝尔经济学奖得主）**提出了一个极具现实感的问题——**饮食问题（Diet Problem）**：在 1939 年美国市场上的 **77 种常见食物**中，如何搭配每日食谱，才能在满足美国国家研究委员会规定的 **9 种必需营养素**（热量、蛋白质、钙、铁、维生素 A/B1/B2/C、烟酸）最低摄入标准的前提下，让全年伙食费最便宜？

当时还没有现代通用优化算法，斯蒂格勒靠经济学直觉和繁琐的手工试错消元，删掉明显“性价比低”的食物，最后凑出一份**每年 39.93 美元**的食谱（主要由小麦粉、卷心菜、干海军豆、菠菜和炼乳组成），他在论文里坦诚写道：“目前似乎没有直接的方法可以求得这个极小值。”

仅仅两年后，1947 年秋天，美国国家标准局（NBS）的 **Jack Laderman** 决定拿这道 9 约束、77 变量的饮食问题，作为历史上第一次大规模检验刚诞生的**单纯形法**的试金石。他组织了 **9 位计算员**，每人一台**手摇台式机械计算器**，整整耗时 **120 人天（man-days）** 才算完那张庞大的单纯形表——最终求出的精确全局最优解是：**每年 39.69 美元**！

> [!tip] 历史回响：24 美分的震撼
> 斯蒂格勒纯靠直觉手算出的 39.93 美元，竟然离理论绝对极限 39.69 美元**只差 24 美分**！而今天，你在笔记本电脑上运行 5 行 Python 调用 HiGHS 求解器，求解这道曾经耗费 120 人天的经典饮食问题，只需要不到 **1 毫秒**——算力与算法的合力，在不到八十年里把人类决策速度提升了超过 **10 亿倍**！

### 1.4 1947 丹齐格与“Programming”的身世，以及凸性分水岭
二战结束后，年轻数学家**乔治·丹齐格（George Dantzig）**在美国空军五角大楼担任数学顾问，负责代号 **SCOOP**（Scientific Computation of Optimum Programs）的后勤计划项目：如何把数十万士兵的训练、部署、装备采购与物资补给编排成一个无冲突的时间表。

这里有一个极易被误解的词源典故：**Linear Programming（线性规划）里的“Programming”原本跟写计算机代码毫无关系！** 在 1940 年代的美国军方术语中，把庞大的训练、补给与调度方案表称为一个 **Program（规划方案）**；丹齐格最初只是想把军方的手工排程规则写成线性不等式，后来才在导师建议下把“寻找最优规划方案”命名为 **Linear Programming**。1947 年夏，丹齐格正式发明了**单纯形法（Simplex Method）**——这一算法被公认为“20 世纪十大算法”之一，也标志着现代数学优化的正式诞生。

随后的半个多世纪里，优化版图不断扩张：从线性规划（LP）跃迁到二次规划（QP）、二阶锥规划（SOCP）、半定规划（SDP），再到大规模一阶加速法与深度学习随机优化。1993 年，凸分析宗师 **Rockafellar** 写下了本节开头那句振聋发聩的总结：**真正决定一个连续优化问题“容易还是困难”的界线，并不是函数长得直不直（线性 vs 非线性），而是可行域与目标函数是不是凸的（凸 vs 非凸）！** 本节后半段，我们将亲手用五行证明揭开这句名言的数学心脏。

---

## 2. 背景补给站：实数空间、范数与确界回顾

> [!info]- 背景补给（数学分析与线性代数速查）：本节用到的 4 个前置概念
> 1. **欧氏空间与范数**：$\mathbb{R}^n$ 中的向量默认写为列向量 $x = (x_1, \dots, x_n)^T$，欧氏距离由 2-范数定义：$\|x - y\|_2 = \sqrt{\sum_{j=1}^n (x_j - y_j)^2}$。以 $x^*$ 为中心、半径 $\varepsilon > 0$ 的开球记为 $B(x^*, \varepsilon) = \{x \in \mathbb{R}^n : \|x - x^*\|_2 < \varepsilon\}$（见 [[ma-ch03-s01-metric-spaces-and-norms|《数学分析》第 3.1 节]]）。
> 2. **下确界 $\inf$ vs 最小值 $\min$**：集合 $S \subseteq \mathbb{R}$ 只要非空且有下界，就必定存在唯一最大下界 $\inf S$（见 [[ma-ch01-s03-completeness-and-supremum|《数学分析》第 1.3 节：实数完备性]]），但 $\inf S$ **不一定属于 $S$**！只有当存在某个 $x^* \in \mathcal{F}$ 使 $f(x^*) = \inf_{x \in \mathcal{F}} f(x)$ 时，我们才说最小值（$\min$）**可达（attained）**。
> 3. **紧集（Compact Set）**：在有限维空间 $\mathbb{R}^n$ 中，由 Heine-Borel 定理，集合 $\mathcal{F}$ 是紧集 $\iff$ $\mathcal{F}$ 既是**闭集**（包含自身所有极限点/边界点）又是**有界集**（能装进某个有限大球里）。
> 4. **最大化与最小化互换**：对任意函数 $f$ 与可行域 $\mathcal{F}$，恒有
>
> $$
> \max_{x \in \mathcal{F}} f(x) = -\min_{x \in \mathcal{F}} \bigl(-f(x)\bigr),
> $$
>
>    且两者取到最优的**决策变量集合完全相同**。因此优化理论通常只需针对“最小化问题”建立定理，最大化问题自动成立。

---

## 3. 核心概念与数学地基：优化问题的标准语法

### 3.1 一般数学优化问题的四大要素
几乎所有连续优化问题都可以写成下面这行统一的标准记号：
$$\begin{aligned}
\min_{x \in \mathbb{R}^n} \quad & f(x) \\
\text{s.t.} \quad & g_i(x) \le 0, \quad i = 1, \dots, m, \\
& h_k(x) = 0, \quad k = 1, \dots, p.
\end{aligned}$$
其中 “$\text{s.t.}$” 是 *subject to*（受约束于）的缩写。它包含四个核心组件：
1. **决策变量（Decision Variables）** $x = (x_1, \dots, x_n)^T \in \mathbb{R}^n$：我们可以自由调控的旋钮（如每种食物买几份、每台发电机发多少电、神经网络权重取何值）。
2. **目标函数（Objective Function）** $f: \mathbb{R}^n \to \mathbb{R}$：衡量方案优劣的标尺（成本、误差、能耗、负利润等）。
3. **约束条件（Constraints）** $g_i(x) \le 0$（不等式约束）与 $h_k(x) = 0$（等式约束）：物理定律、资源上限、守恒关系或业务底线。
4. **可行域（Feasible Region / Feasible Set）**：满足所有约束条件的决策向量全体，记为

$$
\mathcal{F} = \bigl\{x \in \mathbb{R}^n : g_i(x) \le 0 \; (\forall i), \; h_k(x) = 0 \; (\forall k)\bigr\}.
$$

   任意 $x \in \mathcal{F}$ 称为一个**可行解（Feasible Solution）**。

整个优化问题的**最优值（Optimal Value）**记为：

$$
p^* = \inf_{x \in \mathcal{F}} f(x).
$$

### 3.2 优化问题的四种可能结局（以及 LP 的三态律）
千万别一上来就默认“每个优化问题都有最优解”！根据可行域与目标函数的形态，一个一般优化问题可能落入以下 **4 种状态**：

| 状态 | 严格数学刻画 | 极简反例 / 例子 |
| :--- | :--- | :--- |
| **1. 不可行（Infeasible）** | $\mathcal{F} = \emptyset$（约束互相打架），按约定 $p^* = +\infty$ | $\min x \;\text{s.t.}\; x \le 1, \; x \ge 3$ |
| **2. 无界（Unbounded Below）** | $\mathcal{F} \ne \emptyset$ 且对任意 $M \in \mathbb{R}$ 存在 $x \in \mathcal{F}$ 使 $f(x) < M$，即 $p^* = -\infty$ | $\min (-x) \;\text{s.t.}\; x \ge 0$ |
| **3. 有限下确界但不可达** | $-\infty < p^* < +\infty$，但不存在 $x^* \in \mathcal{F}$ 使 $f(x^*) = p^*$ | $\min e^{-x} \;\text{s.t.}\; x \ge 0$（$p^* = 0$，永达不到）；或开集 $\min x \;\text{s.t.}\; x > 0$ |
| **4. 存在有限最优解（Optimal）** | 存在至少一个 $x^* \in \mathcal{F}$ 使得 $f(x^*) = p^*$（最优解可能唯一，也可能有无穷多个！） | $\min x^2 \;\text{s.t.}\; x \in [-1, 2]$（唯一最优 $x^*=0$） |

> [!important] 线性规划的“三态律”预览
> 注意上面的第 3 种讨厌状态（有下界但取不到最小值），在**线性规划（LP）**中**永远不会发生**！在第 2.4 节 [[co-ch02-s04-fundamental-theorem-and-minkowski-weyl|线性规划基本定理]] 中我们将严格证明：任意线性规划只可能有 **3 种结局**——**不可行**、**无界**、或**必在某个可行点（甚至某个极点）精确取到有限最优值**。

### 3.3 全局最优 vs 局部最优：决定算法生死的鸿沟

> [!abstract] 定义 1.1.1（全局极小值与局部极小值）
> 设 $x^* \in \mathcal{F}$ 为可行解：
> 1. 若对**所有** $x \in \mathcal{F}$ 均有 $f(x^*) \le f(x)$，称 $x^*$ 为**全局极小值点（Global Minimizer）**（若对所有 $x \in \mathcal{F} \setminus \{x^*\}$ 严格成立 $f(x^*) < f(x)$，称严格全局极小值点）。
> 2. 若存在半径 $\varepsilon > 0$，使得对所有满足 $\|x - x^*\|_2 < \varepsilon$ 的可行点 $x \in \mathcal{F} \cap B(x^*, \varepsilon)$ 均有 $f(x^*) \le f(x)$，称 $x^*$ 为**局部极小值点（Local Minimizer）**。

打个直观比喻：假设你在漆黑的群山中蒙眼找最低山谷，手里只有一根探路拐杖（只能感知脚边半径 $\varepsilon$ 的坡度）。你走到一个洼地底端，四周全都是上坡——你只能确定自己找到了一个**局部极小值**；但隔着一座山峰之外，可能藏着深得多的马里亚纳海沟（**全局极小值**）！绝大多数非凸优化算法都面临“掉进局部坑里爬不出来”的诅咒。

### 3.4 现代优化全景分类地图
按照目标函数、约束形态和变量连续性，整个优化宇宙（也是 HanVault 优化双子星的分工版图）分为四大阵营：
* **线性规划（LP）**：$f, g_i, h_k$ 全是线性/仿射函数——本书 Part I（第 1–4 章）主角。
* **凸优化（Convex Optimization）**：$\mathcal{F}$ 是凸集且 $f$ 是凸函数，涵盖 QP、SOCP、SDP——本书 Part II–IV（第 5–13 章）主角。
* **一般非凸连续优化（Non-Convex NLP）**：存在多个局部极值与鞍点，如深度神经网络训练——本书第 15 章压轴。
* **离散与组合优化（ILP / MIP / 图论 / 拟阵）**：部分或全部决策变量要求取整数或 $0/1$（如选址、排班、TSP），可行域天然离散非凸——请见姊妹教材 [[do-moc|🧩 《离散与组合优化》]]。

---

## 4. 两大核心存在性与结构定理：草稿思维 + 严密证明

### 4.1 什么时候保证一定存在全局最优解？

> [!abstract] 定理 1.1.1（Weierstrass 极值存在性定理）
> 设可行域 $\mathcal{F} \subseteq \mathbb{R}^n$ **非空、有界且闭**（即非空紧集），且目标函数 $f: \mathcal{F} \to \mathbb{R}$ 在 $\mathcal{F}$ 上连续。则优化问题 $\min_{x \in \mathcal{F}} f(x)$ 必然存在至少一个全局极小值点 $x^* \in \mathcal{F}$。

> [!tip] 几何直觉与反例警示（为什么三个条件缺一不可？）
> * 缺“**闭集**”：$\min x \;\text{s.t.}\; x \in (0, 1]$，可以无限逼近 $0$ 却永远踩不到 $0$。这就是为什么工业优化模型**永远只写 $\le, \ge, =$**，而不写严格不等式 $<$ 或 $>$！
> * 缺“**有界**”：$\min e^{-x} \;\text{s.t.}\; x \ge 0$，函数一路单调下降趋近 $0$，但点逃向无穷远。（当然，有界是*充分*非必要条件——本节后面的迷你饮食问题可行域无界，却依然有唯一有限最优解！）
> * 缺“**连续**”：令 $f(x) = x$（$x > 0$）但硬定义 $f(0) = 1$，在闭区间 $[0, 1]$ 上依然取不到下确界 $0$。

> [!example]- 正式证明（利用实数下确界与 Bolzano-Weierstrass 定理，点击展开自测）
> 详细拓扑证明见 [[ma-ch04-s03-continuous-functions-on-compact-sets|《数学分析》第 4.3 节]]，这里给出针对优化的序列论证：
> 1. 设 $p^* = \inf_{x \in \mathcal{F}} f(x)$（暂允许 $p^* = -\infty$）。由下确界定义，存在一列可行点 $\{x^{(k)}\}_{k=1}^\infty \subseteq \mathcal{F}$ 满足 $\lim_{k \to \infty} f(x^{(k)}) = p^*$。
> 2. 因为 $\mathcal{F}$ 有界，由 Bolzano-Weierstrass 定理，序列 $\{x^{(k)}\}$ 必存在一个收敛子列 $\{x^{(k_j)}\}_{j=1}^\infty$，设其极限为 $x^*$。
> 3. 因为 $\mathcal{F}$ 是闭集且所有 $x^{(k_j)} \in \mathcal{F}$，极限点必然仍在可行域内：$x^* \in \mathcal{F}$。
> 4. 最后由 $f$ 在 $x^*$ 处的连续性，有
>
> $$
> f(x^*) = \lim_{j \to \infty} f(x^{(k_j)}) = p^*.
> $$
>
> 这既排除了 $p^* = -\infty$（因为 $f(x^*) \in \mathbb{R}$ 有限），又直接证明了 $x^* \in \mathcal{F}$ 是全局极小值点。 $\blacksquare$

---

### 4.2 提前揭晓 Rockafellar 名言的数学心脏：凸优化中“局部即全局”

虽然我们会在 [[co-ch05-s01-affine-convex-sets-and-cones|第 5.1 节]] 和 [[co-ch06-s01-convex-functions-epigraphs-and-jensen|第 6.1 节]] 系统展开凸分析，但现在只需 2 行定义，就能立刻证出整个优化学科最值钱的一条定理！

* **凸集（Convex Set）**：集合 $\mathcal{F} \subseteq \mathbb{R}^n$ 中任意两点 $x, y \in \mathcal{F}$ 的连线段全落在 $\mathcal{F}$ 内，即对任意 $\theta \in [0, 1]$，有 $(1-\theta)x + \theta y \in \mathcal{F}$。
* **凸函数（Convex Function）**：函数 $f: \mathcal{F} \to \mathbb{R}$（$\mathcal{F}$ 为凸集）满足“割线永远在图像上方”，即对任意 $x, y \in \mathcal{F}$ 与 $\theta \in [0, 1]$，有

$$
f\bigl((1-\theta)x + \theta y\bigr) \le (1-\theta) f(x) + \theta f(y).
$$

  *(注：任意线性函数 $c^T x$ 满足上式取等号，任意线性不等式组 $Ax \le b$ 围出的多面体都是凸集，所以**所有线性规划都是凸优化的特例**！)*

> [!abstract] 定理 1.1.2（凸优化的局部即全局定理）
> 设可行域 $\mathcal{F} \subseteq \mathbb{R}^n$ 是凸集，目标函数 $f: \mathcal{F} \to \mathbb{R}$ 是凸函数。如果 $x^* \in \mathcal{F}$ 是一个**局部极小值点**，那么 $x^*$ 必定是**全局极小值点**！

> [!tip] 草稿思维（Scratchwork：怎么用反证法一步击穿？）
> 设想你正站在一个**局部极小值点** $x^*$ 上（在半径 $\varepsilon$ 小球内你是老大）。假如远方藏着一个更低的点 $y \in \mathcal{F}$，满足 $f(y) < f(x^*)$：
> * 既然 $\mathcal{F}$ 是**凸集**，从 $x^*$ 往 $y$ 拉一条笔直的绳子 $x(\theta) = (1-\theta)x^* + \theta y$，整条绳子全在可行域里！
> * 只要沿着绳子迈出极小的一步（选很小的 $\theta > 0$，让 $\|x(\theta) - x^*\|_2 = \theta \|y - x^*\|_2 < \varepsilon$），新点 $x(\theta)$ 既可行、又掉进你的 $\varepsilon$-邻域里！
> * 而既然 $f$ 是**凸函数**，沿绳子走一步的目标值严格压在两端连线之下：$f(x(\theta)) \le (1-\theta)f(x^*) + \theta f(y) < f(x^*)$！
> * 啪！这就和“$x^*$ 在 $\varepsilon$-邻域内最小”迎面相撞！

> [!example]- 正式证明（点击展开自测——全书最优雅的 5 行证明）
> 用反证法。设 $x^* \in \mathcal{F}$ 是局部极小值点，故存在 $\varepsilon > 0$，使得对任意 $x \in \mathcal{F} \cap B(x^*, \varepsilon)$ 均有 $f(x^*) \le f(x)$。
>
> 假设 $x^*$ 不是全局极小值点，则存在某个 $y \in \mathcal{F}$ 满足 $f(y) < f(x^*)$（从而必有 $y \ne x^*$，即 $\|y - x^*\|_2 > 0$）。
> 选取实数 $\theta \in (0, 1)$ 满足 $\theta < \dfrac{\varepsilon}{\|y - x^*\|_2}$，并构造凸组合点：
>
> $$
> x_\theta = (1 - \theta) x^* + \theta y.
> $$
>
> 1. **可行性**：因为 $x^*, y \in \mathcal{F}$ 且 $\mathcal{F}$ 为凸集，故 $x_\theta \in \mathcal{F}$。
> 2. **邻域性**：$\|x_\theta - x^*\|_2 = \|\theta(y - x^*)\|_2 = \theta \|y - x^*\|_2 < \varepsilon$，故 $x_\theta \in B(x^*, \varepsilon)$。
> 3. **严格下降**：由 $f$ 的凸性与 $\theta > 0, \; f(y) < f(x^*)$，得
>
> $$
> f(x_\theta) \le (1 - \theta) f(x^*) + \theta f(y) < (1 - \theta) f(x^*) + \theta f(x^*) = f(x^*).
> $$
>
> 这与 $x^*$ 是半径 $\varepsilon$ 内的局部极小值点矛盾！因此 $x^*$ 必为全局极小值点。 $\blacksquare$

正是这短短五行证明，撑起了 Rockafellar 的名言：只要一个问题是凸的，任何局部优化算法一旦停在局部最优，你就拿到了**宇宙级的全局最优保证**！

---

## 5. 现实应用与 Python 计算实战：求解经典迷你饮食问题

为了呼应 1945 年斯蒂格勒的饮食问题，同时让我们能用肉眼看清二维几何全貌，我们来建立一个精简但忠实的**迷你饮食规划模型（Mini Diet Problem）**：

假设我们用两种常见日常食物搭配每日营养基线：
* $x_1$：全麦燕麦片（份，每份 100g），售价 $1.5$ 元/份；
* $x_2$：纯牛奶（份，每份 250ml），售价 $2.5$ 元/份。

两种食物的营养含量与每日最低营养要求如下表：

| 营养指标 | 燕麦片（每份） | 纯牛奶（每份） | 每日最低需求 | 线性约束不等式 |
| :--- | :---: | :---: | :---: | :--- |
| 热量（kcal） | $400$ | $200$ | $\ge 2000$ | $400x_1 + 200x_2 \ge 2000$ |
| 蛋白质（g） | $12$ | $12$ | $\ge 72$ | $12x_1 + 12x_2 \ge 72$ |
| 钙质（mg） | $80$ | $240$ | $\ge 720$ | $80x_1 + 240x_2 \ge 720$ |
| **单价（元/份）** | **$1.5$** | **$2.5$** | **目标：最小化总花费** | $\min \; 1.5x_1 + 2.5x_2$ |

加上自然物理约束 $x_1 \ge 0, \; x_2 \ge 0$，这就是一个标准的二维线性规划！注意一个极好的几何特征：**它的可行域向右上方无限延伸（无界集！）**，但由于成本系数全为正，把等值线往左下角推，必然稳稳卡在可行域左下边界的某个尖角上！

### Python 实战：`scipy.optimize.linprog`（HiGHS）求解 + 2D 可行域与三态演示

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import linprog

# 1. 迷你饮食问题: min 1.5 x1 + 2.5 x2
# 注意 scipy.optimize.linprog 接收的是 A_ub @ x <= b_ub，故将 >= 约束两边同乘 -1
c_diet = [1.5, 2.5]
A_ub = [
    [-400.0, -200.0],   # 热量 >= 2000 kcal
    [ -12.0,  -12.0],   # 蛋白质 >= 72 g
    [ -80.0, -240.0],   # 钙质 >= 720 mg
]
b_ub = [-2000.0, -72.0, -720.0]

res = linprog(c=c_diet, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
x1_opt, x2_opt = res.x
# residual = b_ub - A_ub @ x = 实际摄入 - 最低需求（即各营养素的超额量）
surplus = res.ineqlin.residual

print(f"求解状态 status = {res.status} ({res.message})")
print(f"最优食谱: 燕麦片 x1* = {x1_opt:.2f} 份, 纯牛奶 x2* = {x2_opt:.2f} 份")
print(f"最低日花费 z* = {res.fun:.2f} 元")
print(f"营养超额量 [热量(kcal), 蛋白质(g), 钙质(mg)] = {np.round(surplus, 4)}")

# 2. 演示 LP 的另外两种结局：不可行 (status=2) 与 无界 (status=3)
res_infeas = linprog(c=[1, 1], A_ub=[[1, 1], [-1, -1]], b_ub=[2, -5], bounds=(0, None), method="highs")
res_unbdd  = linprog(c=[-1, -2], A_ub=[[1, -1]], b_ub=[1], bounds=(0, None), method="highs")
print(f"\n不可行样例 -> status = {res_infeas.status}: {res_infeas.message}")
print(f"无界样例   -> status = {res_unbdd.status}: {res_unbdd.message}")

# 3. 绘制 2D 可行域（无界多面体）、营养边界与成本等值线
x1 = np.linspace(0, 11, 400)
y_cal  = (2000 - 400 * x1) / 200     # 2x1 + x2 = 10
y_prot = (72 - 12 * x1) / 12         # x1 + x2 = 6
y_ca   = (720 - 80 * x1) / 240       # x1 + 3x2 = 9
y_lower = np.maximum.reduce([np.zeros_like(x1), y_cal, y_prot, y_ca])

fig, ax = plt.subplots(figsize=(6.8, 5.0))
ax.fill_between(x1, y_lower, 11, where=(y_lower <= 11), alpha=0.20,
                color="steelblue", label="Feasible Region (Unbounded)")
ax.plot(x1, y_cal,  lw=1.8, label=r"Calories: $400x_1 + 200x_2 = 2000$")
ax.plot(x1, y_prot, lw=1.8, label=r"Protein: $12x_1 + 12x_2 = 72$ (Active)")
ax.plot(x1, y_ca,   lw=1.8, label=r"Calcium: $80x_1 + 240x_2 = 720$ (Active)")

# 画出三条平行的成本等值线，展示目标向 -c 方向推进并卡在顶点 (4.5, 1.5)
for z_val, ls, alpha in [(18.0, "--", 0.45), (14.0, "--", 0.65), (10.5, ":", 1.0)]:
    ax.plot(x1, (z_val - 1.5 * x1) / 2.5, linestyle=ls, color="crimson", alpha=alpha,
            label=rf"Cost $1.5x_1 + 2.5x_2 = {z_val:.1f}$" if z_val == 10.5 else None)

ax.scatter([x1_opt], [x2_opt], color="crimson", s=70, zorder=6)
ax.annotate(r"Optimum $x^*=(4.5, 1.5),\, z^*=10.50$", xy=(x1_opt, x2_opt), xytext=(5.2, 4.0),
            arrowprops=dict(arrowstyle="->", color="crimson"))
ax.set_xlim(0, 10.5); ax.set_ylim(0, 10.5)
ax.set_xlabel(r"$x_1$ (Oats servings)"); ax.set_ylabel(r"$x_2$ (Milk servings)")
ax.set_title("Mini Diet Problem: Unbounded Polyhedron & Optimal Vertex")
ax.legend(loc="upper right", fontsize=8.5); ax.grid(alpha=0.25)
plt.tight_layout(); plt.show()
```

**实测输出解读**：
```text
求解状态 status = 0 (Optimization terminated successfully. (HiGHS Status 7: Optimal))
最优食谱: 燕麦片 x1* = 4.50 份, 纯牛奶 x2* = 1.50 份
最低日花费 z* = 10.50 元
营养超额量 [热量(kcal), 蛋白质(g), 钙质(mg)] = [100.   0.   0.]

不可行样例 -> status = 2: The problem is infeasible. (HiGHS Status 8: model_status is Infeasible; primal_status is None)
无界样例   -> status = 3: The problem is unbounded. (HiGHS Status 10: model_status is Unbounded; primal_status is Feasible)
```

> [!important] 从这 4 行输出里读出的优化直觉
> 1. 最优方案为 **4.5 份燕麦片 + 1.5 份纯牛奶**，总花费 **$10.50$ 元/天**。此时蛋白质刚好达标 $72\text{ g}$、钙质刚好达标 $720\text{ mg}$（两条**紧约束 / 有效约束**交汇出最优顶点！），而热量摄入 $2100\text{ kcal}$，比 $2000\text{ kcal}$ 门槛免费超额了 $100\text{ kcal}$（**松弛约束**）。
> 2. 虽然可行域向右上方无限敞开（不满足 Weierstrass 定理的有界假设），但成本向量 $c = (1.5, 2.5)^T$ 严格朝向第一象限，因此目标函数依然稳稳在边界极点 $(4.5, 1.5)$ 处取得唯一全局极小值！
> 3. 记住 `scipy.optimize.linprog` 的核心状态码：`0` = 有限最优，`2` = 不可行，`3` = 无界——写工业优化流水线时，**永远要检查 `res.status == 0`**，绝不能盲目读取 `res.x`！

---

## 6. 分层思考题（Exercises）

### A. 概念与历史直觉辨析
1. 为什么经典微积分的一阶必要条件 $\nabla f(x^*) = 0$ 在我们的迷你饮食问题里完全失效？（提示：算一下 $\nabla(1.5x_1 + 2.5x_2)$ 等于什么，它有没有可能在任何点等于零？）
2. 请分别举出一个**可行域无界但存在有限最优解**的例子，以及一个**可行域闭且目标有下界却不存在最优解**的例子（注意后者一定不能是线性规划！）。
3. 解释为什么斯蒂格勒 1945 年的手工解（39.93 美元/年）不可能比 1947 年单纯形法解（39.69 美元/年）更便宜？这体现了“任意可行解都是最小化问题最优值的上界”这一什么基本思想？

### B. 严格证明
4. **（凸优化的最优解集合必为凸集）** 延续定理 1.1.2 的假设：设 $\mathcal{F} \subseteq \mathbb{R}^n$ 为凸集，$f: \mathcal{F} \to \mathbb{R}$ 为凸函数。记全局最优解集合为

$$
\mathcal{X}^* = \bigl\{x \in \mathcal{F} : f(x) = p^*\bigr\}.
$$

   证明：$\mathcal{X}^*$ 必定是一个**凸集**。（特别地，如果一个线性规划有两个不同的最优解 $x^{(1)}$ 和 $x^{(2)}$，那么它们连线上的**无穷多个点**全都是最优解！）
5. **（严格凸函数的最优解唯一性）** 如果把凸函数定义中的不等号加强为严格不等号：对所有 $x \ne y$ 及 $\theta \in (0, 1)$ 均有 $f((1-\theta)x + \theta y) < (1-\theta)f(x) + \theta f(y)$（称为**严格凸函数**），证明：此时全局最优解如果存在，必**唯一**。
6. **（可行解不满足紧性时的反例构造）** 在一维非凸优化 $\min_{x \in \mathbb{R}} (x^4 - 3x^2 + 0.5x)$ 中，画出函数草图并找出所有局部极小值点与全局极小值点，说明为何从不同初值出发的局部下降算法会收敛到截然不同的结果。

### C. Python 建模实验
7. **扩充饮食问题与食谱多样性**：在上面的迷你饮食问题中加入第 3 种食物“鸡蛋（每份 $1.2$ 元，热量 $150\text{ kcal}$、蛋白质 $13\text{ g}$、钙 $50\text{ mg}$）”与第 4 种食物“西兰花（每份 $1.8$ 元，热量 $55\text{ kcal}$、蛋白质 $4\text{ g}$、钙 $90\text{ mg}$）”，用 `scipy.optimize.linprog` 重新求解。然后尝试加入现实中的**适口性上限**（如每天燕麦不超过 3 份、鸡蛋不超过 3 份），观察最优成本涨了多少——体会“加约束永远不会让最小化目标变更好”的普适单调律！

---

## 下节预告

刚才在写 `scipy.optimize.linprog` 代码时，你已经遇到了一件小麻烦：模型明明写的是 $\ge$ 约束，求解器却只认 $\le$，害得我们不得不手工乘 $-1$。而在真实工业场景里，一个模型可能同时混杂着 $\max/\min$、$\le/\ge/=$、可正可负的自由变量与各种上下界。下一节 [[co-ch01-s02-standard-form-and-modeling-grammar|第 1.2 节：线性规划的标准型与建模语法]] 将建立一套严密的“编译器级等价变换语法”，把世间一切线性规划无损压成同一副干净骨架！
