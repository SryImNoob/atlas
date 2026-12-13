---
title: "1.3 化非线为线性的建模技巧"
book: continuous-optimization
part: "Part I"
chapter: "01"
section: "03"
type: section
mastery: todo
aliases:
  - "Nonlinear to Linear Tricks"
  - "L1 Regression LP"
  - "Chebyshev Approximation"
  - "Charnes-Cooper Transformation"
  - "Epigraph Trick"
prerequisites:
  - "[[co-ch01-s02-standard-form-and-modeling-grammar]]"
  - "[[ma-ch03-s01-metric-spaces-and-norms]]"
  - "[[la-ch06-s02-least-squares-and-normal-equations]]"
bridges:
  - "[[co-ch06-s01-convex-functions-epigraphs-and-jensen]]"
  - "[[co-ch10-s01-proximal-operator-and-ista-fista]]"
  - "[[do-ch04-s01-binary-logic-and-big-m-tricks]]"
  - "[[la-ch14-s02-compressed-sensing-and-sparse-recovery]]"
tags:
  - math/continuous-optimization
  - math/linear-programming
  - math/modeling
  - math/machine-learning
updated: 2026-12-11
---

# 第 1 章 第 3 节：化非线为线性的建模艺术（Nonlinear-to-Linear Modeling Tricks）

> [!quote] Stephen Boyd & Lieven Vandenberghe，《Convex Optimization》
> “许多表面上充满绝对值、极大值或分式的‘非线性’难题，只要引入恰当的辅助变量抬升到高一维的上方图空间，就会瞬间卸下伪装，露出纯粹线性规划的真面目。”

---

## 1. 历史与现实引子：比高斯早半个世纪的 $L_1$ 回归，如何靠 LP 复活？

1757 年，克罗地亚博学家**罗杰·博斯科维奇（Roger Boscovich）**在测量地球子午线弧长以推断地球扁率时，遇到了一堆令人头疼的天文观测数据——里面夹杂着个别离谱的人为记录错误（离群点）。为了不让一两个坏点毁掉整条拟合直线，他与后来的**拉普拉斯（Laplace，1799）**提出：不要去最小化误差的平方和，而应该最小化**误差绝对值之和（Least Absolute Deviations, LAD / $L_1$ 回归）**：

$$
\min_{w, b} \sum_{i=1}^n \bigl|w x_i + b - y_i\bigr|.
$$

这套思路比**高斯（1801）**发明最小二乘法（$L_2$ 回归，见 [[la-ch06-s02-least-squares-and-normal-equations|《线性代数》第 6.2 节]]）还要早整整 44 年！然而接下来的一个半世纪里，$L_2$ 回归却一统江湖，把 $L_1$ 回归彻底压进故纸堆。为什么？因为绝对值函数 $|r|$ 在 $r = 0$ 处有一个尖锐的“折角”，**不可微**！微积分求导令导数为零的老办法彻底失效，手工计算 $L_1$ 回归几乎是不可能的任务。

转机出现在 1955 年：**Abraham Charnes、William Cooper 与 Robert Ferguson** 惊奇地发现，$L_1$ 回归根本不需要求导——只要给每个残差配一个辅助变量 $t_i \ge |w x_i + b - y_i|$，整道非光滑非线性难题瞬间变成了一个干干净净的**线性规划**！同样的“代数易容术”还陆续驯服了**切比雪夫（Chebyshev）极小极大逼近（$L_\infty$）**、工业中的**阶梯递增电价**、机器学习中的 **Hinge Loss 支持向量机**，以及 1962 年 Charnes & Cooper 攻克的**线性分式规划（最大化投入产出比 / ROI）**。

这一节是整本优化教材里**工业界与数据科学回报率最高的建模秘籍之一**——同时我们也会划出一条清晰的红线，告诉你**哪类非线性绝对不能这样线性化**，以及何时必须请出 [[do-ch04-s01-binary-logic-and-big-m-tricks|0-1 整数变量]]。

---

## 2. 背景补给站：三种经典向量范数与上方图（Epigraph）

> [!info]- 背景补给（数学分析速查）：读懂本节的 3 个几何构件
> 1. **向量的 $\ell_1, \ell_2, \ell_\infty$ 范数**（详参 [[ma-ch03-s01-metric-spaces-and-norms|《数学分析》第 3.1 节]]）：对残差向量 $r = (r_1, \dots, r_n)^T \in \mathbb{R}^n$：
>    * **$\ell_1$ 范数（曼哈顿范数）**：$\|r\|_1 = \sum_{i=1}^n |r_i|$，对大离群点只施加**线性惩罚**，天然稳健且诱导稀疏性。
>    * **$\ell_2$ 范数（欧氏范数）**：$\|r\|_2 = \sqrt{\sum_{i=1}^n r_i^2}$，平方项让大离群点的话语权呈二次方爆炸。
>    * **$\ell_\infty$ 范数（切比雪夫 / 最大范数）**：$\|r\|_\infty = \max_{1 \le i \le n} |r_i|$，只关心**最坏的那一个误差**，极度厌恶单点失控。
> 2. **函数的上方图（Epigraph）**：函数 $f: \mathbb{R}^n \to \mathbb{R}$ 的上方图定义为躺在函数图像之上（含图像本身）的全体点：
>
> $$
> \operatorname{epi}(f) = \bigl\{(x, t) \in \mathbb{R}^n \times \mathbb{R} : f(x) \le t\bigr\}.
> $$
>
>    最小化 $f(x)$ 永远等价于在上方图里找**海拔 $t$ 最低的点**：$\min_{x} f(x) \iff \min_{x, t} t \;\text{s.t.}\; f(x) \le t$！
> 3. **为什么“最小化若干条直线的最大值”是凸的？** 若干仿射函数 $a_k^T x + b_k$ 的逐点最大值 $f(x) = \max_k (a_k^T x + b_k)$，其上方图是有限个线性半空间 $a_k^T x + b_k \le t$ 的交集——一个**凸多面体**（详见 [[co-ch06-s01-convex-functions-epigraphs-and-jensen|第 6.1 节]]）！

---

## 3. 四大线性化秘籍与一条致命红线

### 3.1 秘籍一：最小化绝对值之和 $\min \sum w_j |x_j|$ 与 $L_1$ 鲁棒回归
假设我们要最小化带正权重的绝对值之和（例如投资组合换手率交易成本 $\sum_j c_j |x_j - x_j^{\text{old}}|$，或 $L_1$ 线性回归 $\min_{\theta} \|A\theta - y\|_1$）：

$$
\min_{x \in \mathcal{F}} \sum_{j=1}^p w_j |a_j^T x - b_j|, \qquad (w_j > 0).
$$

注意等式 $|u| = \max(u, -u)$。我们有**两种完全等价的 LP 写法**：

* **写法 A（上方图 Epigraph 法，最通用）**：为每个绝对值项引入一个辅助上界变量 $t_j$，把非光滑的 $|a_j^T x - b_j|$ 替换成 $t_j$ 和两条线性不等式：
  $$\begin{aligned}
  \min_{x, t} \quad & \sum_{j=1}^p w_j t_j \\
  \text{s.t.} \quad & a_j^T x - b_j \le t_j, \qquad -(a_j^T x - b_j) \le t_j, \quad j = 1, \dots, p, \\
  & x \in \mathcal{F}.
  \end{aligned}$$
* **写法 B（正负残差拆分法，贴合标准等式型）**：令残差 $a_j^T x - b_j = u_j - v_j$（其中 $u_j, v_j \ge 0$ 分别代表正偏差与负偏差），则最小化目标写成 $\sum_{j=1}^p w_j (u_j + v_j)$！
  * **为什么在最优解里不会同时出现 $u_j > 0$ 和 $v_j > 0$？** 因为如果两者都正，同时减去 $\delta = \min(u_j, v_j) > 0$，差值 $u_j - v_j$ 丝毫不变（约束完全不受影响），而目标函数 $\sum w_j (u_j + v_j)$ 却严格下降了 $2 w_j \delta > 0$！所以在最优解处必然强行压出 $u_j^* v_j^* = 0$，于是 $u_j^* + v_j^* = |u_j^* - v_j^*| = |a_j^T x^* - b_j|$！

> [!tip] 统计直觉：为什么 $L_1$ 回归不怕离群点？
> 考虑最简单的一维拟合（只估一个常数 $b$ 去拟合样本 $y_1, \dots, y_n$）：
> * **$\min_b \sum (y_i - b)^2$（$L_2$）** 的解是**样本均值** $\bar{y}$——只要把其中一个数据改成 $10^6$，均值立刻跟着飞上天！
> * **$\min_b \sum |y_i - b|$（$L_1$）** 的解是**样本中位数**——哪怕你把最大的那个数据改成 $10^{100}$，中位数纹丝不动！高维 $L_1$ 线性回归正是“中位数”在高维空间中的推广。

---

### 3.2 秘籍二：极小极大（Minimax）与 $L_\infty$ 切比雪夫逼近
工业与博弈中经常要**最小化最坏情况（Minimax）**：例如最小化多台机器的最大完工时间（Makespan）、最小化通信网络中最拥堵链路的最大负载率，或做切比雪夫最佳一致逼近 $\min_{\theta} \|A\theta - y\|_\infty = \min_{\theta} \max_{1 \le i \le n} |a_i^T \theta - y_i|$：

$$
\min_{x \in \mathcal{F}} \max_{i=1, \dots, m} (a_i^T x + b_i).
$$

只需引入**单个标量天花板变量 $t \in \mathbb{R}$**，强迫它压住所有项，再拼命把天花板往下拉：
$$\begin{aligned}
\min_{x, t} \quad & t \\
\text{s.t.} \quad & a_i^T x + b_i \le t, \quad i = 1, \dots, m, \\
& x \in \mathcal{F}.
\end{aligned}$$
对于 $\ell_\infty$ 回归 $\min_\theta \|A\theta - y\|_\infty$，只需把每条残差写成两面夹击 $-t \le a_i^T \theta - y_i \le t$（$i = 1, \dots, n$），整个问题只增加 **1 个**标量变量 $t$！

*(对称地，**极大极小（Maximin）** $\max_{x \in \mathcal{F}} \min_i (a_i^T x + b_i)$——例如追求“社会最弱势群体福利最大化”的公平资源分配——只需引入地板变量 $t$，最大化 $t$ 且要求 $a_i^T x + b_i \ge t$，完全同理！)*

---

### 3.3 秘籍三：一般分段线性凸函数（Piecewise-Linear Convex Functions）
上面两招其实是一个更宏大结构的特例！只要一个分段线性函数可以写成若干条仿射函数的**逐点最大值**：

$$
f(x) = \max_{k=1, \dots, K} \bigl(d_k^T x + e_k\bigr),
$$

或者它们带正权重的和 $\sum_{i=1}^p w_i f_i(x)$（$w_i > 0$），都可以直接套用上方图技巧完美线性化！看看三个无处不在的真实案例：
1. **阶梯递增电价 / 边际递增成本**：用电量 $x \ge 0$ 在 $[0, 100]$ 度内单价 $0.5$ 元，超过 $100$ 度后超出部分单价 $0.8$ 元，则总电费为

$$
C(x) = \max\bigl(0.5x, \; 50 + 0.8(x - 100)\bigr) = \max(0.5x, \; 0.8x - 30).
$$

   最小化电费只需引入 $t \ge 0.5x$ 且 $t \ge 0.8x - 30$！
2. **供应链非对称超储/缺货惩罚**：库存偏差 $r = x - d$，多备 1 件亏 $h > 0$（仓储费），少备 1 件亏 $p > 0$（违约金），则损失函数为 $\max(h r, -p r)$——依然是两条直线的极大值！
3. **机器学习分类器：线性 $L_1$-SVM 的 Hinge Loss**：给定二分类标签 $y_i \in \{-1, +1\}$ 与特征 $x_i$，软间隔合页损失 $\sum_i \max\bigl(0, \; 1 - y_i (w^T x_i + b)\bigr)$ 只需引入松弛变量 $\xi_i \ge 0$ 且 $\xi_i \ge 1 - y_i(w^T x_i + b)$，配上 $\ell_1$ 正则化 $\lambda \|w\|_1$，**整套线性支持向量机就能直接用单纯形法精确求解**！

---

### 3.4 秘籍四：线性分式规划（LFP）与 Charnes-Cooper 变换
在金融、能源与制造中，老板最常问的往往不是“绝对利润最大”，而是**效率比最大**（如投资回报率 ROI = 利润 / 投入资本、单位能耗产出比、数据包络分析 DEA 效率值）：
$$\begin{aligned}
\min_{x \in \mathbb{R}^n} \quad & \frac{c^T x + \alpha}{d^T x + \beta} \\
\text{s.t.} \quad & Ax \le b, \quad x \ge 0,
\end{aligned}$$
假设在非空有界可行域 $\mathcal{F} = \{x \ge 0 : Ax \le b\}$ 上，分母恒严格为正：$d^T x + \beta > 0$。

这个目标函数连凸函数都不是（它属于**拟线性函数 Quasilinear**——水平集是半空间！），看起来棘手极了。1962 年，**Charnes 与 Cooper** 施展了一招堪称魔术的**齐次化变量代换**：
令标量缩放因子 $t = \dfrac{1}{d^T x + \beta} > 0$，并定义新变量向量 $y = t x \in \mathbb{R}^n_+$！
瞬间发生三件事：
1. **目标变线性**：$\dfrac{c^T x + \alpha}{d^T x + \beta} = c^T (tx) + \alpha t = c^T y + \alpha t$！
2. **分母变等式**：$t(d^T x + \beta) = 1 \iff d^T y + \beta t = 1$！
3. **约束齐次化**：原不等式 $Ax \le b$ 两边同乘正数 $t > 0$，变成 $A(tx) \le b t \iff Ay - b t \le 0$！

于是整个非线性分式规划摇身一变，成了纯粹的**Charnes-Cooper 线性规划（CC-LP）**：
$$\begin{aligned}
\min_{y \in \mathbb{R}^n, \, t \in \mathbb{R}} \quad & c^T y + \alpha t \\
\text{s.t.} \quad & Ay - b t \le 0, \\
& d^T y + \beta t = 1, \\
& y \ge 0, \quad t \ge 0.
\end{aligned}$$
解出最优 $(y^*, t^*)$ 后，只需一步 $x^* = y^* / t^*$ 就能精确还原原分式规划的全局最优解！*(如果原问题是最大化分式，只需把 CC-LP 目标改成 $\max \; (c^T y + \alpha t)$ 即可！)*

---

### 3.5 红线警示：什么时候绝对不能线性化成纯 LP？

> [!danger] 建模红线（初学者最容易踩爆的三大死坑！）
> 上面的 Epigraph 秘籍之所以灵验，**全靠一个隐含方向：目标函数正在拼命“把辅助变量往下压（最小化凸函数）”或“往上顶（最大化凹函数）”！** 一旦方向反了，LP 线性化立刻崩溃：
>
> | 致命陷阱 | 强行套用 LP 技巧会发生什么？ | 几何本质与真正解法 |
> | :--- | :--- | :--- |
> | **1. 最大化绝对值** $\max |x|$ | 写 $\max t \;\text{s.t.}\; t \ge x, t \ge -x$，则 $t$ 毫无上界冲向 $+\infty$！写 $\max (u+v) \;\text{s.t.}\; x=u-v$，则 $u,v$ 同时冲向 $+\infty$！ | 最大化凸函数 $\iff$ 最小化**凹函数**，最优解分散在多面体不同边界，非凸！ |
> | **2. 最小化“数量折扣”分段凹成本**（买越多单价越便宜） | $C(x) = \min(10x, \; 100 + 6(x-10))$ 是 $\min$ 而非 $\max$；若强写 $t \ge \dots$ 会选错高价段，若写 $t \le \dots$ 在最小化时 $t \to -\infty$！ | 规模经济/固定启动费破坏了凸性！ |
> | **3. 反方向绝对值约束** $|x_1 - x_2| \ge 5$（要求两车间安全距离不小于 5 米） | 这是“$x_1 - x_2 \ge 5$ **或者** $x_2 - x_1 \ge 5$”的析取逻辑，绝不能写成“且”！ | 可行域是两块彻底断开的非凸区域！ |
>
> **唯一正道**：遇到以上三种非凸逻辑，连续线性规划在理论上**绝无可能**表达（因为 LP 可行域永远是凸集！），必须引入 $0\text{-}1$ 二进制决策变量与大 $M$ 约束，将其升级为混合整数线性规划（MILP）——请直接查阅姊妹教材 [[do-ch04-s01-binary-logic-and-big-m-tricks|《离散与组合优化》第 4.1 节：0-1 变量逻辑编码与大 M 技巧]]！

---

## 4. 两大核心等价定理：草稿思维 + 严密证明

### 4.1 通用 Epigraph 线性化等价定理

> [!abstract] 定理 1.3.1（分段线性凸目标的 Epigraph 等价定理）
> 设 $\mathcal{F} \subseteq \mathbb{R}^n$ 为任意可行域，对每个 $i = 1, \dots, p$ 给定正权重 $w_i > 0$ 与有限个仿射函数 $f_{ik}(x) = a_{ik}^T x + b_{ik}$（$k = 1, \dots, K_i$）。则原问题
>
> $$
> (P): \quad \min_{x \in \mathcal{F}} \sum_{i=1}^p w_i \max_{1 \le k \le K_i} \bigl(a_{ik}^T x + b_{ik}\bigr)
> $$
>
> 与引入辅助变量 $t = (t_1, \dots, t_p)^T \in \mathbb{R}^p$ 后的问题
>
> $$
> (P_{\text{epi}}): \quad \min_{x \in \mathcal{F}, \, t \in \mathbb{R}^p} \sum_{i=1}^p w_i t_i \quad \text{s.t.} \quad a_{ik}^T x + b_{ik} \le t_i \;\; (\forall i, k)
> $$
>
> **严格等价**：两者的最优值相等；若 $(x^*, t^*)$ 是 $(P_{\text{epi}})$ 的最优解，则必有 $t_i^* = \max_k (a_{ik}^T x^* + b_{ik})$，且 $x^*$ 是 $(P)$ 的最优解。
> *(特别地，取 $K_i = 2, \; f_{i1} = a_i^T x - b_i, \; f_{i2} = -(a_i^T x - b_i)$ 即得 $L_1$ 线性化；取 $p = 1$ 即得 Minimax 与 $L_\infty$ 线性化！)*

> [!example]- 正式证明（点击展开自测）
> 记 $F_i(x) = \max_{1 \le k \le K_i} (a_{ik}^T x + b_{ik})$。注意对任意 $(x, t)$，约束 $a_{ik}^T x + b_{ik} \le t_i \; (\forall k)$ 成立当且仅当 $F_i(x) \le t_i$。
> 1. **$(P_{\text{epi}})$ 下界不低于 $(P)$**：任取 $(P_{\text{epi}})$ 的可行解 $(x, t)$，有 $x \in \mathcal{F}$ 且 $t_i \ge F_i(x)$。由于所有权重 $w_i > 0$，得
>
> $$
> \sum_{i=1}^p w_i t_i \ge \sum_{i=1}^p w_i F_i(x) \ge \inf_{u \in \mathcal{F}} \sum_{i=1}^p w_i F_i(u).
> $$
>
> 2. **$(P_{\text{epi}})$ 上界不高于 $(P)$**：任取 $x \in \mathcal{F}$，令 $\hat{t}_i = F_i(x)$，显然 $(x, \hat{t})$ 对 $(P_{\text{epi}})$ 可行，且目标值恰好等于 $\sum_{i=1}^p w_i F_i(x)$。由此两式夹逼，立刻得出两问题最优值严格相等（且不可行/无界状态完全一致）。
> 3. **最优解压紧性**：若 $(x^*, t^*)$ 是 $(P_{\text{epi}})$ 的最优解，假设存在某个下标 $j$ 使 $t_j^* > F_j(x^*)$。则把 $t_j^*$ 替换为 $\hat{t}_j = F_j(x^*)$ 仍保持可行，但因 $w_j > 0$，目标值严格减少 $w_j(t_j^* - F_j(x^*)) > 0$，与 $(x^*, t^*)$ 最优矛盾！故对所有 $i$ 均有 $t_i^* = F_i(x^*)$，进而 $\sum_i w_i F_i(x^*) = \sum_i w_i t_i^*$ 达到 $(P)$ 的全局最优值。 $\blacksquare$

---

### 4.2 Charnes-Cooper 变换的严密证明（含教科书常漏的 $t=0$ 闭性关口！）

> [!abstract] 定理 1.3.2（Charnes-Cooper 变换等价定理，1962）
> 设线性分式规划 $(LFP)$ 的可行域 $\mathcal{F} = \{x \in \mathbb{R}^n : Ax \le b, \; x \ge 0\}$ **非空且有界**，且对任意 $x \in \mathcal{F}$ 恒有 $d^T x + \beta > 0$。则：
> 1. Charnes-Cooper 线性规划 $(CC\text{-}LP)$ 的任何可行解 $(y, t)$ 都必然自动满足 **$t > 0$**（绝不会落到 $t = 0$ 上！）；
> 2. 映射 $x = y / t$ 与 $(y, t) = \bigl(\frac{x}{d^T x + \beta}, \; \frac{1}{d^T x + \beta}\bigr)$ 在 $\mathcal{F}$ 与 $(CC\text{-}LP)$ 的可行域 $\mathcal{G}$ 之间建立**双射**，且严格保持目标函数值，从而两问题全局最优解一一对应！

> [!tip] 草稿思维（Scratchwork：为什么 $t \ge 0$ 里绝不会混进 $t = 0$ 的幽灵解？）
> 变换最初要求的是严格不等式 $t > 0$（因为要除以 $t$ 还原 $x = y / t$），但 LP 只能写闭约束 $t \ge 0$！万一求解器偷懒吐出一个 $t^* = 0$ 的解，我们就没法做除法了！
>
> **来看看反证法有多绝妙**：假设 $(y, 0)$ 是 $(CC\text{-}LP)$ 的可行解。代入约束：
> * $Ay - b \cdot 0 \le 0 \implies Ay \le 0$，且 $y \ge 0$；
> * $d^T y + \beta \cdot 0 = 1 \implies d^T y = 1 \implies y \ne 0$！
>
> 等一下！$Ay \le 0, \; y \ge 0, \; y \ne 0$ 是什么几何怪物？**它是一条沿着原可行域 $\mathcal{F}$ 可以无限走下去的“衰退方向 / 极射线（Recession Direction）”**！随便抓一个原可行点 $x_0 \in \mathcal{F}$，给它加上任意大的 $\lambda y$（$\lambda > 0$），你会发现 $A(x_0 + \lambda y) = Ax_0 + \lambda Ay \le b + 0 = b$，且 $x_0 + \lambda y \ge 0$——整条无穷长的射线全躺在 $\mathcal{F}$ 里！这就跟“$\mathcal{F}$ 有界”迎头撞毁！

> [!example]- 正式证明（点击展开自测）
> **第一步：证明 $\mathcal{G}$ 中绝无 $t = 0$ 的点**。
> 反证法：假设存在 $(y, 0) \in \mathcal{G}$，则满足 $Ay \le 0$、$y \ge 0$ 与 $d^T y = 1$。由 $d^T y = 1 \ne 0$ 知 $y \ne 0$（故 $\|y\|_2 > 0$）。因为 $\mathcal{F}$ 非空，任取一点 $x_0 \in \mathcal{F}$。对任意标量 $\lambda \ge 0$，构造 $x(\lambda) = x_0 + \lambda y$，则：
> * $x(\lambda) = x_0 + \lambda y \ge 0 + 0 = 0$；
> * $A x(\lambda) = A x_0 + \lambda A y \le b + 0 = b$。
> 故对一切 $\lambda \ge 0$ 均有 $x(\lambda) \in \mathcal{F}$。但随着 $\lambda \to +\infty$，有 $\|x(\lambda)\|_2 \ge \lambda \|y\|_2 - \|x_0\|_2 \to +\infty$，与 $\mathcal{F}$ 有界矛盾！因此对一切 $(y, t) \in \mathcal{G}$，必有 $t > 0$。
>
> **第二步：验证双射与保目标值**。
> * **前向映射** $\psi(x) = \bigl(\frac{x}{d^T x + \beta}, \; \frac{1}{d^T x + \beta}\bigr)$：对任意 $x \in \mathcal{F}$，因 $d^T x + \beta > 0$，故 $t = \frac{1}{d^T x + \beta} > 0$、$y = t x \ge 0$，且 $Ay - bt = t(Ax - b) \le 0$、$d^T y + \beta t = t(d^T x + \beta) = 1$，故 $\psi(x) \in \mathcal{G}$，且目标值
>
> $$
> c^T y + \alpha t = t(c^T x + \alpha) = \frac{c^T x + \alpha}{d^T x + \beta}.
> $$
>
> * **逆映射** $\phi(y, t) = y / t$：对任意 $(y, t) \in \mathcal{G}$，由第一步知 $t > 0$，故 $x = y / t \ge 0$ 良定义，且 $Ax = (Ay)/t \le (bt)/t = b$，故 $x \in \mathcal{F}$；再由 $d^T y + \beta t = 1$ 两边除以 $t$ 得 $d^T x + \beta = 1/t$，从而
>
> $$
> \frac{c^T x + \alpha}{d^T x + \beta} = \frac{(c^T y + \alpha t)/t}{1/t} = c^T y + \alpha t.
> $$
>
> 显然 $\phi(\psi(x)) = x$ 且 $\psi(\phi(y, t)) = (y, t)$，故两问题可行集双射、目标值恒等，最优解一一对应！ $\blacksquare$

---

## 5. 现实应用与 Python 实战：离群点上的 $L_2$ vs $L_1$ vs $L_\infty$ 回归大对决 + 分式规划实测

### 实战 A：含极端离群点数据的三种回归对比（SciPy HiGHS + CVXPY 双重验证）

我们在真实直线 $y = 2x + 1$ 叠加微小高斯噪声后，故意注入 **3 个高杠杆极端离群点**（模拟传感器异常尖峰），对比：
1. 普通最小二乘 **$L_2$ 回归**（`np.linalg.lstsq`）；
2. 手写 Epigraph LP 求解的 **$L_1$ 鲁棒回归**（并用 `cvxpy` 交叉校验）；
3. 手写 Minimax LP 求解的 **$L_\infty$ 切比雪夫逼近**（并用 `cvxpy` 交叉校验）。

### 实战 B：最大化投资回报率（ROI）的 Charnes-Cooper 分式规划
某高科技工厂安排两类产线 $x_1, x_2$，要最大化综合投入产出比：

$$
\max \; \frac{5x_1 + 3x_2 + 2}{2x_1 + 4x_2 + 6} \quad \text{s.t.} \quad x_1 + x_2 \le 8, \;\; 2x_1 + x_2 \le 12, \;\; x_1 \ge 1, \;\; x_2 \ge 0.
$$

我们先用 Charnes-Cooper LP 一步求得全局最优解，再请出非线性优化器 `scipy.optimize.minimize(..., method="SLSQP")` 独立校验！

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import linprog, minimize
import cvxpy as cp

print("=== 实战 A：含离群点数据上的 L2 vs L1 vs L∞ 拟合对比 ===")
rng = np.random.default_rng(42)
n = 25
x = np.linspace(0.5, 10.0, n)
y_true = 2.0 * x + 1.0
y = y_true + rng.normal(0.0, 0.35, size=n)

# 故意注入 3 个严重正向离群点（模拟高杠杆传感器异常尖峰）
y[18] += 14.0
y[21] += 18.0
y[23] += 16.0

A = np.column_stack([x, np.ones(n)])

# 1. 普通最小二乘 (L2 回归): min ||A theta - y||_2^2
theta_l2, *_ = np.linalg.lstsq(A, y, rcond=None)

# 2. L1 鲁棒回归 (LAD) — 手写 Epigraph 线性规划用 SciPy HiGHS 求解
# 变量向量: [w, b, t_1, ..., t_n]
c_l1 = np.concatenate([[0.0, 0.0], np.ones(n)])
I_n = np.eye(n)
A_ub_l1 = np.vstack([
    np.hstack([ A, -I_n]),
    np.hstack([-A, -I_n]),
])
b_ub_l1 = np.concatenate([y, -y])
bounds_l1 = [(None, None), (None, None)] + [(0.0, None)] * n
res_l1 = linprog(c=c_l1, A_ub=A_ub_l1, b_ub=b_ub_l1, bounds=bounds_l1, method="highs")
theta_l1 = res_l1.x[:2]

# CVXPY 独立交叉校验 L1
th_l1_cp = cp.Variable(2)
cp.Problem(cp.Minimize(cp.norm1(A @ th_l1_cp - y))).solve(solver=cp.HIGHS)
assert np.allclose(theta_l1, th_l1_cp.value, atol=1e-7)

# 3. L∞ Chebyshev 逼近 — 手写 Minimax 线性规划用 SciPy HiGHS 求解
# 变量向量: [w, b, t]
c_inf = np.array([0.0, 0.0, 1.0])
ones_col = np.ones((n, 1))
A_ub_inf = np.vstack([
    np.hstack([ A, -ones_col]),
    np.hstack([-A, -ones_col]),
])
b_ub_inf = np.concatenate([y, -y])
bounds_inf = [(None, None), (None, None), (0.0, None)]
res_inf = linprog(c=c_inf, A_ub=A_ub_inf, b_ub=b_ub_inf, bounds=bounds_inf, method="highs")
theta_inf = res_inf.x[:2]

# CVXPY 独立交叉校验 L∞
th_inf_cp = cp.Variable(2)
cp.Problem(cp.Minimize(cp.norm_inf(A @ th_inf_cp - y))).solve(solver=cp.HIGHS)
assert np.allclose(theta_inf, th_inf_cp.value, atol=1e-7)

print(f"真实规律          : y = {2.0:6.3f} x + {1.0:6.3f}")
for name, th in [("L2 最小二乘", theta_l2), ("L1 鲁棒回归 (LP)", theta_l1), ("L∞ Chebyshev (LP)", theta_inf)]:
    resid = A @ th - y
    print(f"{name:18s}: y = {th[0]:6.3f} x + {th[1]:6.3f} | "
          f"L1={np.sum(np.abs(resid)):6.2f}, L2={np.linalg.norm(resid):6.2f}, Linf={np.max(np.abs(resid)):6.2f}")

# 绘制三条拟合直线与离群点对比图
fig, ax = plt.subplots(figsize=(7.0, 4.6))
normal_mask = np.ones(n, dtype=bool)
normal_mask[[18, 21, 23]] = False
ax.scatter(x[normal_mask], y[normal_mask], color="steelblue", s=35, label="Normal observations")
ax.scatter(x[~normal_mask], y[~normal_mask], color="crimson", marker="x", s=85, linewidths=2, label="Outliers")
xx = np.linspace(0, 10.5, 200)
ax.plot(xx, 2.0 * xx + 1.0, "k--", alpha=0.6, label=r"True line: $y = 2x + 1$")
ax.plot(xx, theta_l1[0] * xx + theta_l1[1], color="forestgreen", lw=2.3,
        label=rf"$L_1$ LP: $y = {theta_l1[0]:.2f}x + {theta_l1[1]:.2f}$")
ax.plot(xx, theta_l2[0] * xx + theta_l2[1], color="darkorange", lw=2.0,
        label=rf"$L_2$ OLS: $y = {theta_l2[0]:.2f}x {theta_l2[1]:+.2f}$")
ax.plot(xx, theta_inf[0] * xx + theta_inf[1], color="purple", lw=1.9, linestyle="-.",
        label=rf"$L_\infty$ LP: $y = {theta_inf[0]:.2f}x + {theta_inf[1]:.2f}$")
ax.set_xlabel("x"); ax.set_ylabel("y")
ax.set_title(r"Robustness Showdown: $L_1$ vs $L_2$ vs $L_\infty$ Regression with Outliers")
ax.legend(loc="upper left", fontsize=8.5); ax.grid(alpha=0.25)
plt.tight_layout(); plt.show()

print("\n=== 实战 B：Charnes-Cooper 线性分式规划 ===")
# max (5 x1 + 3 x2 + 2) / (2 x1 + 4 x2 + 6)
# s.t. x1 + x2 <= 8, 2 x1 + x2 <= 12, x1 >= 1, x2 >= 0
# CC-LP 变量 [y1, y2, t] >= 0:
c_cc = [-5.0, -3.0, -2.0]  # 最大化转为最小化负值
A_ub_cc = [
    [ 1.0,  1.0,  -8.0],   # y1 + y2 - 8 t <= 0
    [ 2.0,  1.0, -12.0],   # 2 y1 + y2 - 12 t <= 0
    [-1.0,  0.0,   1.0],   # -y1 + t <= 0 (对应 x1 >= 1)
]
b_ub_cc = [0.0, 0.0, 0.0]
A_eq_cc = [[2.0, 4.0, 6.0]]  # 2 y1 + 4 y2 + 6 t = 1
b_eq_cc = [1.0]

res_cc = linprog(c=c_cc, A_ub=A_ub_cc, b_ub=b_ub_cc, A_eq=A_eq_cc, b_eq=b_eq_cc,
                 bounds=(0, None), method="highs")
y_star, t_star = res_cc.x[:2], res_cc.x[2]
x_star_lfp = y_star / t_star
ratio_star = -res_cc.fun

# 非线性求解器 SLSQP 独立交叉校验
obj_nl = lambda v: -(5 * v[0] + 3 * v[1] + 2) / (2 * v[0] + 4 * v[1] + 6)
cons_nl = [
    {"type": "ineq", "fun": lambda v: 8 - v[0] - v[1]},
    {"type": "ineq", "fun": lambda v: 12 - 2 * v[0] - v[1]},
]
res_nl = minimize(obj_nl, x0=[2.0, 2.0], bounds=[(1, None), (0, None)], constraints=cons_nl, method="SLSQP")

print(f"Charnes-Cooper LP 解: x* = {np.round(x_star_lfp, 6)}, t* = {t_star:.6f}, 最大比率 = {ratio_star:.6f}")
print(f"SLSQP 非线性校验解 : x* = {np.round(res_nl.x, 6)}, 最大比率 = {-res_nl.fun:.6f}")
print(f"两者最优比率偏差    : {abs(ratio_star - (-res_nl.fun)):.2e}")
```

**实测输出解读**：
```text
=== 实战 A：含离群点数据上的 L2 vs L1 vs L∞ 拟合对比 ===
真实规律          : y =  2.000 x +  1.000
L2 最小二乘       : y =  2.831 x + -1.456 | L1= 80.83, L2= 23.34, Linf= 12.89
L1 鲁棒回归 (LP)  : y =  2.043 x +  0.838 | L1= 53.05, L2= 27.50, Linf= 17.55
L∞ Chebyshev (LP) : y =  2.067 x +  9.173 | L1=208.95, L2= 41.94, Linf=  9.00

=== 实战 B：Charnes-Cooper 线性分式规划 ===
Charnes-Cooper LP 解: x* = [6. 0.], t* = 0.055556, 最大比率 = 1.777778
SLSQP 非线性校验解 : x* = [6. 0.], 最大比率 = 1.777778
两者最优比率偏差    : 0.00e+00
```

> [!important] 震撼直击痛点：三条拟合直线的性格差异
> * **$L_1$ 鲁棒回归（$y = 2.043x + 0.838$）**：面对 3 个高达 $+14 \sim +18$ 的暴力尖峰，居然几乎纹丝不动，精准还原出真实直线 $y = 2x + 1$！而且手写 Epigraph LP 与 `cvxpy` 给出的解严丝合缝！
> * **$L_2$ 最小二乘（$y = 2.831x - 1.456$）**：因为平方损失对右侧三个尖峰惊慌失措，整条直线被狠狠翘高，斜率飙到 $2.831$、截距摔到 $-1.456$！
> * **$L_\infty$ Chebyshev（$y = 2.067x + 9.173$）**：为了把最大单点误差压到极致（$9.00$，恰好平分那 $+18$ 的尖峰！），它把整条直线硬生生抬高了 $+8.2$ 个单位，悬空飘在 22 个正常数据点上方！**因此 $L_\infty$ 极适合“洁净无噪的函数逼近与最坏情况保障”，但绝不能直接用于含脏数据的统计回归！**
> * 在实战 B 中，Charnes-Cooper LP 直接一步求得精确全局最优 $x^* = (6, 0)^T$、最大效率比 $32 / 18 = 16 / 9 \approx 1.777778$，不仅与非线性求解器完美吻合，还自带全局最优保障（不依赖初值 `x0`）！

---

## 6. 分层思考题（Exercises）

### A. 建模直觉与红线辨析
1. 下面 4 个看似非线性的优化问题中，**哪些能无损改写成纯线性规划（LP），哪些必须动用 0-1 整数变量？** 请给出理由并写出可线性化题目的 LP 形式：
   * (a) $\min \; 2|x_1 - 3| + |x_2 + x_1| \;\text{s.t.}\; x_1 + x_2 \le 5$；
   * (b) $\min \; |x_1| - 3|x_2| \;\text{s.t.}\; -2 \le x_1, x_2 \le 2$；
   * (c) $\min \; c^T x \;\text{s.t.}\; |x_1| + |x_2| \le 4$；
   * (d) $\min \; c^T x \;\text{s.t.}\; |x_1| + |x_2| \ge 4$。
   > [!tip]- 思路提示
   > (a) 最小化正权绝对值之和，可线性化！(b) 最小化 $-3|x_2|$ 等价于最大化 $|x_2|$，触碰红线，需 0-1 变量！(c) $|x_1| + |x_2| \le 4$ 围出一个凸菱形（4 条线性不等式 $\pm x_1 \pm x_2 \le 4$，或用 $t_1 + t_2 \le 4, -t_j \le x_j \le t_j$），完全可线性化！(d) 挖掉中心菱形的外部是非凸集，需 0-1 变量！
2. 解释为什么在 $L_1$ 线性回归的 Epigraph LP 写法中，最优直线往往会**恰好精准穿过至少 2 个样本点**（在 $d$ 维回归中至少穿过 $d$ 个样本点）？（提示：想想第 2 章的多面体顶点 / 基本可行解，零残差 $r_i = 0$ 对应两条不等式同时紧！）

### B. 严格证明
3. **（正负拆分法线性化 $L_1$ 的严格证明）** 设 $w_j > 0$（$j=1,\dots,p$），证明：

$$
\min_{x \in \mathcal{F}} \sum_{j=1}^p w_j |a_j^T x - b_j| \quad \Longleftrightarrow \quad \min_{x \in \mathcal{F}, \, u, v \ge 0} \sum_{j=1}^p w_j (u_j + v_j) \;\;\text{s.t.}\;\; a_j^T x - b_j = u_j - v_j.
$$

   并严格证明：在任意最优解 $(x^*, u^*, v^*)$ 中，对每个 $j$ 必有 $u_j^* v_j^* = 0$。
4. **（一维 $L_1$ 极小点即中位数）** 给定实数样本 $y_1 \le y_2 \le \dots \le y_n$，证明函数 $g(b) = \sum_{i=1}^n |y_i - b|$ 在 $b^*$ 处取得全局最小值，当且仅当 $b^*$ 是这组数的中位数（当 $n$ 为奇数时唯一等于 $y_{(n+1)/2}$；当 $n$ 为偶数时是闭区间 $[y_{n/2}, y_{n/2+1}]$ 中的任意一点）。
5. **（思考：若分式规划的可行域 $\mathcal{F}$ 无界，Charnes-Cooper 里的 $t=0$ 意味着什么？）** 在定理 1.3.2 中我们假设了 $\mathcal{F}$ 有界以排除 $t = 0$。如果去掉有界性，假设 $(CC\text{-}LP)$ 的最优解取在 $(y^*, 0)$ 处（$t^* = 0$），请说明此时原分式规划 $(LFP)$ 的下确界等于 $c^T y^*$，且这个下确界是在沿着射线 $x_0 + \lambda y^*$（$\lambda \to +\infty$）趋向无穷远时**渐近逼近但可能永不可达**的！

### C. Python 建模实验
6. **用纯粹的线性规划训练一个软间隔线性分类器（$L_1$-SVM）**：随机生成两组二维近似线性可分的点云（类别 $y_i \in \{-1, +1\}$），写出优化模型

$$
\min_{w \in \mathbb{R}^2, \, b \in \mathbb{R}, \, \xi \ge 0} \; \|w\|_1 + C \sum_{i=1}^n \xi_i \quad \text{s.t.} \quad y_i(w^T x_i + b) \ge 1 - \xi_i,
$$

   将 $\|w\|_1$ 线性化后用 `scipy.optimize.linprog`（或 `cvxpy`）求解，画出分类超平面 $w^T x + b = 0$ 与两条间隔边界 $w^T x + b = \pm 1$，观察调节惩罚系数 $C$ 如何权衡“宽间隔”与“误分类容忍度”！

---

## 下节预告

手握标准型语法和四大线性化绝技，我们终于准备好走出纯数学沙盒，冲进真实世界的五大高价值主战场了！下一节 [[co-ch01-s04-industrial-and-ml-lp-models|第 1.4 节：全域经典建模实战]] 将手把手带你建立并实测求解**炼油混配、多期排产、金融债券现金流匹配、三节点电力直流最优潮流（DC-OPF）与边际递减广告预算分配**五大经典模型——你甚至会在电网拥堵里第一次亲眼目睹对偶影子价格如何“变出”比所有开机发电机都贵的节点电价！
