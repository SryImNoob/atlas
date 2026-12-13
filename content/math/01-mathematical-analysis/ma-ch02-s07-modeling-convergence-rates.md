---
title: "2.7 收敛阶、牛顿法与加速"
book: mathematical-analysis
part: "Part I"
chapter: "02"
section: "07"
type: section
mastery: todo
aliases:
  - "Convergence Rates"
  - "Newton-Raphson Method"
  - "Secant Method"
  - "Aitken Delta-Squared Process"
  - "Steffensen's Method"
  - "收敛阶"
  - "牛顿法二次收敛"
prerequisites:
  - "[[ma-ch02-s01-sequence-limits-and-algebra]]"
  - "[[ma-ch02-s04-cauchy-sequences-and-equivalences]]"
  - "[[ma-ch02-s06-conditional-convergence-and-rearrangement]]"
bridges:
  - "[[ma-ch01-s04-constructing-the-reals]]"
  - "[[ma-ch03-s05-complete-metric-spaces-and-baire]]"
  - "[[ma-ch05-s03-lhopital-and-taylor-expansions]]"
  - "[[co-ch09-s01-gradient-descent-and-line-search]]"
  - "[[co-ch11-s01-newton-method-and-quadratic-convergence]]"
  - "[[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient]]"
tags:
  - math/analysis
  - math/numerical-analysis
  - math/convergence-rates
  - math/modeling
updated: 2026-12-11
---

# 第 2 章 第 7 节：计算建模专题——收敛阶、牛顿法二次收敛与 Aitken 序列加速（Convergence Rates, Newton's Method & Aitken Acceleration）

> [!quote] Richard W. Hamming（1962，《科学家与工程师的数值方法》/ *Numerical Methods for Scientists and Engineers*）
> “计算的目的在于洞察，而不在于数字本身。”

---

## 1. 历史与现实引子：55 亿步 vs 3 步——“收敛”二字背后的天壤之别

在前六节中，我们费尽心血回答了一个纯理论的是非题：**序列或级数到底收不收敛？**

但当你走出理论教室、真正坐到工程工作站前，就会遭遇当头一棒——**在现实世界里，“理论上收敛”远远不够，“收敛得多快”才决定生死！** 看看下面两条同样收敛于圆周率 $\pi$ 的序列：
* **Leibniz 交错级数**：$4\left(1 - \frac{1}{3} + \frac{1}{5} - \frac{1}{7} + \dots\right) = \pi$。由 [[ma-ch02-s06-conditional-convergence-and-rearrangement|定理 2.6.4]] 可知它铁定收敛，误差上界为 $\frac{4}{2N+1}$。可如果你想把 $\pi$ 算准到 **10 位小数**（误差 $< 5 \times 10^{-10}$），需要累加足足 **40 亿项**！
* **牛顿-拉弗森法（Newton-Raphson Method）**解 $\sin x = 0$：从粗糙初值 $x_0 = 3$ 出发，仅仅迭代 **3 步**（$x_1 = 3.1425\dots \to x_2 = 3.1415926533\dots \to x_3 = 3.141592653589793\dots$），就瞬间砸穿了 64 位双精度浮点数的全部 16 位有效数字！

1669 年，26 岁的**艾萨克·牛顿（Isaac Newton）**在手稿《分析学》（*De analysi*）中，首次演示了用切线线性化迭代求解三次方程 $x^3 - 2x - 5 = 0$（这个方程后来成了数值分析史上最著名的“试金石”！），1690 年**约瑟夫·拉弗森（Joseph Raphson）**将其精炼为我们今天熟悉的简洁迭代式 $x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$。两百多年后，新西兰数值分析大师**亚历山大·艾特肯（Alexander Aitken，1926）**和丹麦精算师**约翰·斯特芬森（Johan Steffensen，1933）**更进一步证明：即便你手头只有一条慢吞吞的线性收敛序列，只需用一种神奇的**非线性外推公式（Aitken $\Delta^2$ 加速）**，无需知道导数，也能凭空把龟速序列火箭般推入**超线性乃至二次收敛**的轨道！

今天这一节，不仅是第 2 章的建模收官，更是连接《数学分析》与《连续优化》中 [[co-ch09-s01-gradient-descent-and-line-search|梯度下降收敛率]]、[[co-ch11-s01-newton-method-and-quadratic-convergence|优化牛顿法]] 以及 [[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient|拟牛顿法 BFGS]] 的核心桥梁！

---

## 2. 背景补给站：渐近记号、局部泰勒近似与不动点迭代

> [!info]- 背景补给（微积分先导与记号约定）：本节临时借用的两件工具
> 1. **渐近记号（Big-$O$ 与 little-$o$）**：设 $e_k > 0, \, \alpha_k > 0$ 且趋于 $0$。
>    * $e_k = O(\alpha_k)$ 表示存在常数 $M > 0$ 使最终有 $e_k \le M \alpha_k$；
>    * $e_k = o(\alpha_k)$ 表示 $\lim_{k\to\infty} \frac{e_k}{\alpha_k} = 0$（即 $e_k$ 比 $\alpha_k$ 衰减得严格更快）。
> 2. **局部二阶泰勒公式（Taylor's Theorem 预告）**：若函数 $f$ 在 $x^*$ 邻域内二阶连续可微（记作 $f \in C^2$），则对任意靠近 $x^*$ 的 $x$，存在介于 $x$ 与 $x^*$ 之间的中值 $\xi$，使得
>
> $$
> f(x^*) = f(x) + f'(x)(x^* - x) + \frac{1}{2} f''(\xi)(x^* - x)^2.
> $$
>
>    *(注：本节先以计算建模视角使用这条经典展开式推导牛顿法与割线法的精确误差阶；它的完整严密证明将在 [[ma-ch05-s03-lhopital-and-taylor-expansions|第 5.3 节：泰勒展开]] 中给出。)*
> 3. **不动点迭代（Fixed-Point Iteration）**：求解方程 $x = g(x)$ 的最直接迭代是 $x_{k+1} = g(x_k)$。若 $g$ 连续可微且在不动点 $x^*$ 处满足 $|g'(x^*)| < 1$，则局部满足 $|x_{k+1} - x^*| \approx |g'(x^*)|\,|x_k - x^*|$（回顾 [[ma-ch02-s04-cauchy-sequences-and-equivalences|第 2.4 节]] 的压缩序列！更一般的高维理论详见 [[ma-ch03-s05-complete-metric-spaces-and-baire|第 3.5 节：Banach 压缩映射定理]]）。

---

## 3. 直觉与核心定义：收敛阶的四级阶梯

### 3.1 收敛阶与渐近误差常数

> [!note] 定义 2.7.1（收敛阶与渐近误差常数 / Order of Convergence & Asymptotic Error Constant）
> 设序列 $(x_k)$ 收敛于 $x^*$，记误差 $e_k := |x_k - x^*|$，并设对充分大的 $k$ 有 $e_k > 0$。
> 1. 若存在实数 $p \ge 1$ 与正实数 $C > 0$，使得
>
> $$
> \lim_{k\to\infty} \frac{e_{k+1}}{e_k^p} = C
> $$
>
>    （若 $p = 1$ 则额外要求 $0 < C < 1$），则称 $(x_k)$ 以 **$p$ 阶收敛（Convergence of Order $p$）**，称 $C$ 为**渐近误差常数（Asymptotic Error Constant）**。
> 2. 由此可将绝大多数算法收敛速度划分为**四级阶梯**：
>    * **次线性收敛（Sublinear）**：$\lim_{k\to\infty} \frac{e_{k+1}}{e_k} = 1$，典型代表为多项式速率 $e_k = O(1/k)$ 或 $O(1/k^2)$（如 Leibniz 级数、光滑凸函数的 [[co-ch09-s01-gradient-descent-and-line-search|梯度下降收敛率]]）；
>    * **线性收敛（Linear / Geometric）**：$p = 1$ 且 $0 < C < 1$（误差满足 $e_k \approx c_0 C^k$，在半对数坐标图上是一条**笔直的斜线**！如二分法 $C = 0.5$、强凸梯度下降 $C = \frac{\kappa - 1}{\kappa + 1}$）；
>    * **超线性收敛（Superlinear）**：$\lim_{k\to\infty} \frac{e_{k+1}}{e_k} = 0$（涵盖所有 $p > 1$ 以及介于 $1$ 和 $2$ 之间的分数阶，如割线法 $p = \phi \approx 1.618$ 与拟牛顿法 [[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient|BFGS]]）；
>    * **二次收敛（Quadratic）**：$p = 2$，即 $e_{k+1} \approx C e_k^2$（在半对数坐标图上呈现**向下弯曲的瀑布式骤降**！如牛顿法与 Steffensen 法）。

### 3.2 直觉冲击：把误差压到 $10^{-15}$ 到底要多少步？

看看有效数字位数的增长方式，立刻明白四级阶梯有多悬殊：
* **次线性（$e_k = 1/k$）**：每多拿 **1 位**有效数字，计算量暴涨 **10 倍**！
* **线性（$e_{k+1} = C e_k$）**：每迭代一步，稳定多赚固定位数 $-\log_{10} C$ 位有效数字（例如二分法 $C = 0.5$，每 $3.32$ 步赚 $1$ 位）！
* **二次（$e_{k+1} \approx C e_k^2$）**：每迭代一步，**准确的有效数字位数直接翻倍**：$1 \text{ 位} \to 2 \text{ 位} \to 4 \text{ 位} \to 8 \text{ 位} \to 16 \text{ 位}$！

| 收敛类型 | 误差递推模型 | 有效数字增长规律 | 从 $e_0 = 0.1$ 冲到 $10^{-15}$ 约需步数 | 代表算法与跨书链接 |
| :--- | :--- | :--- | :---: | :--- |
| **次线性** | $e_k = 0.1 / k$ | 指数级耗时递增 | $\mathbf{10^{14}}$ 步 | Leibniz 级数、光滑凸 [[co-ch09-s01-gradient-descent-and-line-search\|梯度下降 O(1/k)]] |
| **慢线性** | $e_{k+1} = 0.9\, e_k$ | 每 22 步 $+1$ 位 | $\mathbf{306}$ 步 | 病态强凸梯度下降（$\kappa \approx 19$） |
| **标准线性** | $e_{k+1} = 0.5\, e_k$ | 每 3.3 步 $+1$ 位 | $\mathbf{47}$ 步 | 二分法（Bisection） |
| **超线性** | $e_{k+1} = 0.5\, e_k^{1.618}$ | 步步加速（$\times 1.618$） | $\mathbf{6\text{--}7}$ 步 | 割线法（Secant）、[[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient\|BFGS / L-BFGS]] |
| **二次收敛** | $e_{k+1} = 0.5\, e_k^2$ | **每步位数翻倍（$\times 2$）** | $\mathbf{4\text{--}5}$ 步 | 牛顿法、Steffensen 法、[[co-ch11-s01-newton-method-and-quadratic-convergence\|优化牛顿法]] |

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 牛顿-拉弗森法的局部二次收敛定理

求解非线性方程 $f(x) = 0$ 时，牛顿法的几何思想极度简洁：**在当前点 $(x_k, f(x_k))$ 处做一条切线，用切线近似曲线，把切线与 $x$ 轴的交点作为下一步 $x_{k+1}$！**
切线方程 $y = f(x_k) + f'(x_k)(x - x_k)$ 令 $y = 0$，立即解出**牛顿迭代格式**：

$$
x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}.
$$

> [!abstract] 定理 2.7.2（牛顿法局部二次收敛定理 / Local Quadratic Convergence of Newton's Method）
> 设 $x^*$ 是方程 $f(x) = 0$ 的**单根**（即 $f(x^*) = 0$ 且 **$f'(x^*) \neq 0$**），且 $f$ 在 $x^*$ 的某个闭邻域 $I = [x^* - r, \, x^* + r]$ 上二阶连续可微（$f \in C^2(I)$）。
> 则存在充分小的半径 $\delta \in (0, r]$，使得对任意初值 $x_0 \in [x^* - \delta, \, x^* + \delta]$，牛顿迭代序列 $x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$ 永不逃出该邻域并收敛于 $x^*$；若 $f''(x^*) \neq 0$ 且 $x_k \neq x^*$，则其**二次收敛**：
>
> $$
> \lim_{k\to\infty} \frac{|x_{k+1} - x^*|}{|x_k - x^*|^2} = \left|\frac{f''(x^*)}{2 f'(x^*)}\right|.
> $$

> [!tip] 草稿思维（Scratchwork：泰勒展开让一次误差项奇迹蒸发！）
> 想知道 $x_{k+1} - x^*$ 到底有多小？先把 $f(x^*) = 0$ 在当前点 $x_k$ 处做二阶泰勒展开：
>
> $$
> 0 = f(x^*) = f(x_k) + f'(x_k)(x^* - x_k) + \frac{1}{2} f''(\xi_k)(x^* - x_k)^2.
> $$
>
> 两边同除以 $f'(x_k)$（因为 $f'(x^*) \neq 0$ 且连续，在足够小的邻域里 $f'(x_k)$ 离 $0$ 很远！）：
>
> $$
> 0 = \frac{f(x_k)}{f'(x_k)} + (x^* - x_k) + \frac{f''(\xi_k)}{2 f'(x_k)}(x^* - x_k)^2.
> $$
>
> 瞪大眼睛看前两项！牛顿迭代正是 $x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$，于是把前两项移到左边：
>
> $$
> x_{k+1} - x^* = \left(x_k - \frac{f(x_k)}{f'(x_k)}\right) - x^* = \mathbf{\frac{f''(\xi_k)}{2 f'(x_k)}(x_k - x^*)^2}!!
> $$
>
> **一次误差项 $(x_k - x^*)$ 被切线精确对消归零了！** 剩下的误差一上来就是平方级！
> 怎么确保初值离 $x^*$ 足够近时绝对不发散？在紧邻域上记 $M = \frac{\max |f''|}{2 \min |f'|}$，我们有 $e_{k+1} \le M e_k^2$。只要把初始半径 $\delta$ 选成满足 **$M \delta < 1$**（比如 $q = M\delta < 1$），归纳立得 $e_{k+1} \le (M e_k) e_k \le q e_k < \delta$——不仅一步比一步小、永不逃出邻域，而且递推得到超指数级的 $M e_k \le (M e_0)^{2^k} \to 0$！

> [!example]- 正式证明（点击展开自测）
> 因 $f' \in C^1(I)$ 且 $f'(x^*) \neq 0$，由连续性存在 $r_1 \in (0, r]$ 使得对一切 $x \in I_1 := [x^* - r_1, \, x^* + r_1]$ 有 $|f'(x)| \ge \frac{1}{2}|f'(x^*)| > 0$。
> 记闭区间 $I_1$ 上的连续函数极值（闭区间连续函数有界，详见第 4.3 节）：
>
> $$
> m_1 := \min_{x \in I_1} |f'(x)| > 0, \qquad M_2 := \max_{x \in I_1} |f''(x)| < +\infty, \qquad K := \frac{M_2}{2 m_1} \ge 0.
> $$
>
> 选取半径 $\delta \in (0, r_1]$ 使得 $K \delta < 1$（若 $K = 0$ 则直接取 $\delta = r_1$），令 $q := K \delta \in [0, 1)$。
>
> **第 1 步（误差恒等式与局部不变收敛）**：
> 用数学归纳法证明对一切 $k \ge 0$ 均有 $x_k \in [x^* - \delta, \, x^* + \delta]$ 且 $e_{k+1} \le K e_k^2 \le q e_k$（其中 $e_k = |x_k - x^*|$）。
> 基例 $k = 0$ 由初值假设成立。设 $x_k \in [x^* - \delta, \, x^* + \delta] \subseteq I_1$，则 $f'(x_k) \neq 0$，故 $x_{k+1}$ 良定义。由泰勒公式，存在介于 $x_k$ 与 $x^*$ 之间的点 $\xi_k \in I_1$ 使得
>
> $$
> 0 = f(x^*) = f(x_k) + f'(x_k)(x^* - x_k) + \frac{1}{2} f''(\xi_k)(x^* - x_k)^2.
> $$
>
> 两边同除以 $f'(x_k)$ 并整理得精确误差公式：
>
> $$
> x_{k+1} - x^* = x_k - \frac{f(x_k)}{f'(x_k)} - x^* = \frac{f''(\xi_k)}{2 f'(x_k)}(x_k - x^*)^2.
> $$
>
> 取绝对值得：
>
> $$
> e_{k+1} = \left|\frac{f''(\xi_k)}{2 f'(x_k)}\right| e_k^2 \le K e_k^2 \le (K \delta) e_k = q e_k \le q \delta < \delta,
> $$
>
> 故 $x_{k+1} \in [x^* - \delta, \, x^* + \delta]$！归纳完成，且 $0 \le e_k \le q^k e_0 \to 0$，故 $\lim_{k\to\infty} x_k = x^*$。
>
> **第 2 步（精确二次收敛阶）**：
> 由于 $\xi_k$ 夹在 $x_k$ 与 $x^*$ 之间，由夹逼定理知 $\xi_k \to x^*$。又因 $f', f''$ 均连续且 $f'(x^*) \neq 0$，在精确误差公式两边除以 $e_k^2$（设 $e_k > 0$）并令 $k \to \infty$，得
>
> $$
> \lim_{k\to\infty} \frac{e_{k+1}}{e_k^2} = \lim_{k\to\infty} \left|\frac{f''(\xi_k)}{2 f'(x_k)}\right| = \left|\frac{f''(x^*)}{2 f'(x^*)}\right|. \qquad \blacksquare
> $$

> [!warning] 牛顿法的三大现实警报（一定要记住！）
> 1. **重根降阶灾难**：如果 $x^*$ 是 **$m$ 重根**（$m \ge 2$，即 $f'(x^*) = 0$，如 $f(x) = x^2$），牛顿迭代变成 $x_{k+1} = x_k - \frac{x_k^2}{2x_k} = \frac{1}{2} x_k$！二次收敛瞬间退化为**线性收敛**，收敛因子 $C = 1 - \frac{1}{m}$！（若已知重数 $m$，改写为修正牛顿法 $x_{k+1} = x_k - m \frac{f(x_k)}{f'(x_k)}$ 即可恢复二次收敛！）
> 2. **局部性风险**：牛顿法不是全局必收敛的！若初值选在平坦区或振荡区（例如 $f(x) = \arctan x$ 在 $|x_0| > 1.39$ 处），牛顿迭代会直接发散爆炸！因此在 [[co-ch11-s01-newton-method-and-quadratic-convergence|优化牛顿法]] 中必须配上线搜索（阻尼牛顿法）或信赖域保护。
> 3. **导数计算代价**：每步需要算一次 $f'(x_k)$（在高维优化里甚至是 $n \times n$ 的 Hessian 矩阵与线性方程组求解！）。于是自然引出了下面的免导数替代品——**割线法**！

---

### 4.2 割线法与神奇的黄金比例阶 $\phi = \frac{1+\sqrt{5}}{2} \approx 1.618$

如果不想（或无法）计算导数 $f'(x_k)$，最自然的想法是用前两步的函数值构造**差商（割线斜率）**代替导数：$f'(x_k) \approx \frac{f(x_k) - f(x_{k-1})}{x_k - x_{k-1}}$。代回牛顿公式，立刻得到**割线法（Secant Method）**：

$$
x_{k+1} = x_k - f(x_k) \frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})}.
$$

> [!abstract] 定理 2.7.3（割线法的黄金比例超线性收敛阶）
> 在与定理 2.7.2 相同的光滑单根假设（$f(x^*) = 0, \, f'(x^*) \neq 0, \, f''(x^*) \neq 0$）下，若初值 $x_0, x_1$ 充分靠近 $x^*$，则割线法收敛于 $x^*$，误差满足双项乘积渐近关系
>
> $$
> e_{k+1} \approx K e_k e_{k-1}, \qquad K = \left|\frac{f''(x^*)}{2 f'(x^*)}\right|,
> $$
>
> 且其收敛阶精确等于**黄金分割比（Golden Ratio）**：
>
> $$
> p = \phi = \frac{1 + \sqrt{5}}{2} \approx 1.618034, \qquad \lim_{k\to\infty} \frac{e_{k+1}}{e_k^\phi} = K^{\phi - 1} = K^{1/\phi}.
> $$

> [!tip] 草稿思维（Scratchwork：斐波那契指数与黄金比例从何而来？）
> 为什么求根算法里会凭空冒出古希腊美学的**黄金比例 $\phi = 1.618\dots$**？推导过程美得令人窒息！
> 记误差 $\varepsilon_k = x_k - x^*$（带符号）。把割线公式通分并利用 $f(x^*) = 0$：
>
> $$
> \varepsilon_{k+1} = \varepsilon_k - f(x_k)\frac{\varepsilon_k - \varepsilon_{k-1}}{f(x_k) - f(x_{k-1})} = \frac{\varepsilon_{k-1} f(x_k) - \varepsilon_k f(x_{k-1})}{f(x_k) - f(x_{k-1})}.
> $$
>
> 把 $f(x_k)$ 和 $f(x_{k-1})$ 都在根 $x^*$ 处展开到二阶：$f(x_k) = f'(x^*)\varepsilon_k + \frac{1}{2}f''(x^*)\varepsilon_k^2 + o(\varepsilon_k^2)$！代入分子分母：
> * 分子里一次项 $f'(x^*)\varepsilon_{k-1}\varepsilon_k - f'(x^*)\varepsilon_k\varepsilon_{k-1}$ **奇迹般彻底抵消**！留下二次主项 $\frac{1}{2}f''(x^*)\varepsilon_k \varepsilon_{k-1}(\varepsilon_k - \varepsilon_{k-1})$；
> * 分母的主项恰好是 $f'(x^*)(\varepsilon_k - \varepsilon_{k-1})$！
> * 分子分母的 $(\varepsilon_k - \varepsilon_{k-1})$ 一刀约光，只剩晶莹剔透的：
>
> $$
> \varepsilon_{k+1} \approx \frac{f''(x^*)}{2 f'(x^*)} \varepsilon_k \varepsilon_{k-1} \implies \mathbf{e_{k+1} \approx K \, e_k e_{k-1}}!
> $$
>
> **接下来解出阶数 $p$**：两边同乘 $K$ 并记 $d_k := K e_k \to 0$，递推变成纯洁的 $d_{k+1} \approx d_k d_{k-1}$！两边取负对数 $L_k := -\ln d_k > 0$：
>
> $$
> \mathbf{L_{k+1} \approx L_k + L_{k-1}}!!
> $$
>
> **天呐！误差的准确有效位数（$L_k$）竟然精确服从斐波那契数列（Fibonacci Sequence）！**
> 而斐波那契相邻项之比 $L_{k+1}/L_k$ 的极限正是黄金比例 $\phi$！用幂次 ansatz $e_{k+1} \sim C e_k^p$ 直接匹配指数也一眼得出：
>
> $$
> C(C e_{k-1}^p)^p = K (C e_{k-1}^p) e_{k-1} \implies C^{p+1} e_{k-1}^{p^2} = K C e_{k-1}^{p+1} \implies \begin{cases} p^2 = p + 1 \implies p = \frac{1 + \sqrt{5}}{2} = \phi, \\ C^p = K \implies C = K^{1/\phi} = K^{\phi - 1}! \end{cases}
> $$

> [!example]- 正式证明（误差关系与收敛阶，点击展开自测）
> 设 $x_k \to x^*$ 且 $\varepsilon_k = x_k - x^* \neq 0$。定义一阶差商 $f[x_k, x_{k-1}] = \frac{f(x_k) - f(x_{k-1})}{x_k - x_{k-1}}$。将 $f(x_k)$ 与 $f(x_{k-1})$ 在 $x^*$ 处作带 Peano 余项的二阶展开（因 $f \in C^2$ 且 $f(x^*) = 0$）：
>
> $$
> f(x_k) = f'(x^*)\varepsilon_k + \frac{1}{2}f''(x^*)\varepsilon_k^2 + o(\varepsilon_k^2), \qquad f(x_{k-1}) = f'(x^*)\varepsilon_{k-1} + \frac{1}{2}f''(x^*)\varepsilon_{k-1}^2 + o(\varepsilon_{k-1}^2).
> $$
>
> 计算分子（使用二阶差商恒等式更为严格：由中值定理与二阶差商性质，$\frac{\varepsilon_{k-1} f(x_k) - \varepsilon_k f(x_{k-1})}{\varepsilon_k - \varepsilon_{k-1}} = \varepsilon_k \varepsilon_{k-1} \frac{f[x_k, x^*] - f[x_{k-1}, x^*]}{x_k - x_{k-1}} = \varepsilon_k \varepsilon_{k-1} f[x_k, x_{k-1}, x^*]$！）：
>
> $$
> \varepsilon_{k+1} = \frac{\varepsilon_{k-1} f(x_k) - \varepsilon_k f(x_{k-1})}{f(x_k) - f(x_{k-1})} = \frac{f[x_k, x_{k-1}, x^*]}{f[x_k, x_{k-1}]} \, \varepsilon_k \varepsilon_{k-1}.
> $$
>
> 由 Rolle 定理的经典推论，存在 $\eta_k$ 位于 $\min(x_k, x_{k-1}, x^*)$ 与 $\max(x_k, x_{k-1}, x^*)$ 之间使 $f[x_k, x_{k-1}, x^*] = \frac{1}{2}f''(\eta_k)$，且存在 $\zeta_k$ 位于 $x_k, x_{k-1}$ 之间使 $f[x_k, x_{k-1}] = f'(\zeta_k)$。因此**精确等式**为：
>
> $$
> e_{k+1} = \left|\frac{f''(\eta_k)}{2 f'(\zeta_k)}\right| e_k e_{k-1} =: K_k \, e_k e_{k-1}, \qquad \lim_{k\to\infty} K_k = K = \left|\frac{f''(x^*)}{2 f'(x^*)}\right| > 0.
> $$
>
> 设 $r_k := \frac{e_{k+1}}{e_k^\phi}$。为证 $\lim r_k = K^{1/\phi}$，先选充分小邻域使 $K_k \le \overline{K}$ 且 $\overline{K} e_0 < 1, \, \overline{K} e_1 < 1$，确保 $e_k \to 0$。进一步对 $K_k$ 的任意 $\delta$-夹逼 $K - \delta \le K_k \le K + \delta$（$k \ge N$），令 $u_k = -\ln(\overline{K} e_k)$ 可证 $\lim_{k\to\infty} \frac{\ln e_{k+1}}{\ln e_k} = \phi$，进而将精确递推式改写为
>
> $$
> \frac{e_{k+1}}{e_k^\phi} = K_k \left(\frac{e_k}{e_{k-1}^\phi}\right)^{-1/\phi} \quad \text{（利用 } \phi - 1 = 1/\phi \text{，故 } e_k e_{k-1} / e_k^\phi = e_{k-1} / e_k^{1/\phi} = (e_k / e_{k-1}^\phi)^{-1/\phi}\text{！）}
> $$
>
> 令 $w_k := \ln\!\left(\frac{e_{k+1}}{e_k^\phi}\right) - \frac{1}{\phi}\ln K$，则上式化为：
>
> $$
> w_k = -\frac{1}{\phi} w_{k-1} + \ln\!\left(\frac{K_k}{K}\right)!
> $$
>
> 太美妙了！因压缩系数 $\left|-\frac{1}{\phi}\right| \approx 0.618 < 1$ 且扰动项 $\ln(K_k / K) \to 0$，简单的等比衰减递推立刻给出 $\lim_{k\to\infty} w_k = 0$，即
>
> $$
> \lim_{k\to\infty} \frac{e_{k+1}}{e_k^\phi} = K^{1/\phi}! \qquad \blacksquare
> $$

> [!tip] 令人惊喜的工程性价比：割线法有时竟然比牛顿法更省算力！
> 牛顿法每走 $1$ 步要计算 **2 次**函数评估（$f(x_k)$ 和 $f'(x_k)$），精度阶提升 $2$ 倍；而割线法每走 $1$ 步只需计算 **1 次**新函数值 $f(x_k)$（旧值直接复用！）！如果 $f'$ 和 $f$ 的计算耗时相当，同样的 2 次计算代价足够割线法连走 **2 步**，合并阶数高达 $\phi^2 = \phi + 1 \approx \mathbf{2.618} > 2$！这正是工业库（如 `scipy.optimize.brentq` 与高维拟牛顿法 [[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient|BFGS]]）对免导数/割线思想爱不释手的原因！

---

### 4.3 Aitken $\Delta^2$ 加速法与 Steffensen 无导数二次收敛法

现在想象一个常见场景：你手里有一条线性收敛的序列 $(x_n)$（比如某个不动点迭代 $x_{n+1} = g(x_n)$，或者一个收敛极慢的级数部分和），你连它的内部公式都不知道，只看得到屏幕上吐出的数字 $x_0, x_1, x_2, \dots$。能把它的收敛速度凭空加快几个数量级吗？

**能！这就是 1926 年 Alexander Aitken 发明的黑魔法——Aitken $\Delta^2$ 过程！**

> [!tip] 草稿思维（Scratchwork：三点消元法，10 秒推导出 Aitken 公式！）
> 假如一条序列近似按等比速度收敛到未知极限 $x^*$：
>
> $$
> x_n - x^* \approx C \lambda^n \qquad (0 < |\lambda| < 1).
> $$
>
> 看看连续三项 $x_n, x_{n+1}, x_{n+2}$：误差的相邻比值应该近似恒等于常数 $\lambda$！
>
> $$
> \frac{x_{n+2} - x^*}{x_{n+1} - x^*} \approx \lambda \approx \frac{x_{n+1} - x^*}{x_n - x^*}!
> $$
>
> 交叉相乘把 $x^*$ 当成未知数直接解出来（注意 $(x^*)^2$ 项在两边神奇地**直接消掉**了，变成一次方程！）：
>
> $$
> (x_{n+2} - x^*)(x_n - x^*) = (x_{n+1} - x^*)^2 \implies (x_n + x_{n+2} - 2 x_{n+1}) x^* = x_n x_{n+2} - x_{n+1}^2.
> $$
>
> 把分子配成差分形式 $\Delta x_n := x_{n+1} - x_n$ 与二阶差分 $\Delta^2 x_n := \Delta(\Delta x_n) = x_{n+2} - 2x_{n+1} + x_n$（写成与 $x_n$ 的修正量，更能避免大数相减的浮点灾难！）：
>
> $$
> \hat{x}_n := x_n - \frac{(x_{n+1} - x_n)^2}{x_{n+2} - 2 x_{n+1} + x_n} = x_n - \frac{(\Delta x_n)^2}{\Delta^2 x_n}!
> $$
>
> **震撼性质**：如果原序列是**纯粹的**等比序列 $x_n = x^* + C \lambda^n$，Aitken $\Delta^2$ 公式只用前 3 项就能**一步精准命中真极限 $x^*$（误差瞬间归零！）**；对一般渐近线性收敛序列，它虽然不能一步归零，却能把主误差项彻底撕碎！

> [!abstract] 定理 2.7.4（Aitken $\Delta^2$ 加速定理与 Steffensen 二次收敛法）
> 1. **（Aitken $\Delta^2$ 严格加速）** 设序列 $(x_n)$ 收敛于 $x^*$，记 $\varepsilon_n = x_n - x^* \neq 0$。若 $(x_n)$ 严格线性收敛，即存在常数 $\lambda \in (-1, 1) \setminus \{0\}$ 使得
>
> $$
> \lim_{n\to\infty} \frac{\varepsilon_{n+1}}{\varepsilon_n} = \lambda,
> $$
>
>    则对充分大的 $n$，Aitken 加速序列 $\hat{x}_n = x_n - \frac{(\Delta x_n)^2}{\Delta^2 x_n}$ 良定义，且严格快于原序列收敛于 $x^*$：
>
> $$
> \lim_{n\to\infty} \frac{\hat{x}_n - x^*}{x_n - x^*} = 0!
> $$
>
> 2. **（Steffensen 反馈加速法）** 设 $x^* = g(x^*)$ 是光滑函数 $g \in C^3$ 的不动点，且 $g'(x^*) \neq 1$（**甚至不要求 $|g'(x^*)| < 1$，只要初值足够近，连原本发散的不动点迭代都能被救活！**）。定义 **Steffensen 迭代**：从 $x_k$ 出发做两步普通迭代 $y_1 = g(x_k), \, y_2 = g(y_1)$，再用 Aitken 公式**反馈**生成下一步
>
> $$
> x_{k+1} = x_k - \frac{(y_1 - x_k)^2}{y_2 - 2 y_1 + x_k}.
> $$
>
>    则当 $x_0$ 充分靠近 $x^*$ 时，Steffensen 迭代**无需计算任何导数**，却享有与牛顿法同级的**局部二次收敛**（$e_{k+1} = O(e_k^2)$）！

> [!example]- 正式证明（Aitken 加速完整证明与 Steffensen 阶数提示，点击展开自测）
> **证明（1）Aitken $\Delta^2$ 加速定理**：
> 令 $\varepsilon_n = x_n - x^* \neq 0$，由已知可写出 $\frac{\varepsilon_{n+1}}{\varepsilon_n} = \lambda + \delta_n$，其中 $\lim_{n\to\infty} \delta_n = 0$。
> 先把一阶与二阶差分全用 $\varepsilon_n$ 表示：
>
> $$
> \Delta x_n = x_{n+1} - x_n = \varepsilon_{n+1} - \varepsilon_n = (\lambda - 1 + \delta_n)\,\varepsilon_n,
> $$
>
> $$\begin{aligned}
> \Delta^2 x_n &= x_{n+2} - 2x_{n+1} + x_n = \varepsilon_{n+2} - 2\varepsilon_{n+1} + \varepsilon_n \\
> &= \bigl[(\lambda + \delta_{n+1})(\lambda + \delta_n) - 2(\lambda + \delta_n) + 1\bigr]\,\varepsilon_n \\
> &= \bigl[(\lambda - 1)^2 + \eta_n\bigr]\,\varepsilon_n,
> \end{aligned}$$
> 其中 $\eta_n := (\lambda - 2)\delta_n + \lambda \delta_{n+1} + \delta_n \delta_{n+1} \to 0$（$n \to \infty$）。
> 因为 $\lambda \neq 1$，有 $(\lambda - 1)^2 > 0$，故对充分大的 $n$ 必有 $\Delta^2 x_n \neq 0$，即 $\hat{x}_n$ 良定义。
>
> 现在直接计算加速误差与原误差的比值：
> $$\begin{aligned}
> \frac{\hat{x}_n - x^*}{x_n - x^*} &= \frac{\varepsilon_n - \frac{(\Delta x_n)^2}{\Delta^2 x_n}}{\varepsilon_n} = 1 - \frac{(\Delta x_n / \varepsilon_n)^2}{\Delta^2 x_n / \varepsilon_n} \\
> &= 1 - \frac{(\lambda - 1 + \delta_n)^2}{(\lambda - 1)^2 + \eta_n}.
> \end{aligned}$$
> 令 $n \to \infty$，由于 $\delta_n \to 0$ 且 $\eta_n \to 0$，立即得到：
>
> $$
> \lim_{n\to\infty} \frac{\hat{x}_n - x^*}{x_n - x^*} = 1 - \frac{(\lambda - 1)^2}{(\lambda - 1)^2} = 1 - 1 = 0!
> $$
>
> **（2）Steffensen 二次收敛核心机制**：
> 把 Steffensen 步写成 $x_{k+1} = \Phi(x_k)$，并令 $f(x) := g(x) - x$（求不动点即求 $f(x) = 0$ 的根！）。代入 $y_1 = x + f(x)$ 与 $y_2 = g(x + f(x))$，惊人的恒等变形出现：
>
> $$
> \Phi(x) = x - \frac{[f(x)]^2}{g(x + f(x)) - g(x) - f(x)} = x - \frac{f(x)}{\dfrac{f(x + f(x)) - f(x)}{f(x)}}!
> $$
>
> **看清分母了吗？** 分母正是以步长 $h = f(x)$ 构造的 $f'(x)$ 的**自适应有限差分近似**！当 $x \to x^*$ 时，步长 $h = f(x) = O(e_k) \to 0$，于是有限差分近似 $f'(x)$ 的误差仅为 $O(h) = O(e_k)$，乘上牛顿步长 $\frac{f(x)}{f'(x)} = O(e_k)$ 后，额外引入的偏差恰好也是 $O(e_k^2)$——与牛顿法本身的二阶泰勒余项同阶！因此 Steffensen 法完美继承了牛顿法的**二次收敛**，却一滴导数都不需要算！ $\blacksquare$

---

## 5. 现实应用与计算建模：贯通优化算法、量化金融与历史基准竞赛

本节的收敛阶语言，将伴随你走完整个《连续优化》与《线性代数》计算世界：

1. **跨书桥梁一——一阶优化 vs 二阶优化的分水岭**：
   * 在 [[co-ch09-s01-gradient-descent-and-line-search|《连续优化》第 9.1 节：梯度下降收敛率]] 中，普通光滑凸问题下梯度下降只达到**次线性 $O(1/k)$** 收敛；加上 $\mu$-强凸性后跃升为**线性收敛** $e_k \le \left(\frac{\kappa - 1}{\kappa + 1}\right)^k e_0$（条件数 $\kappa = L/\mu$ 越大，$C$ 越贴近 $1$，收敛越慢如蜗牛！）。
   * 而在 [[co-ch11-s01-newton-method-and-quadratic-convergence|《连续优化》第 11.1 节：优化牛顿法]] 中，把寻找无约束极小值 $\min F(x)$ 转化为求解非线性方程组 $\nabla F(x) = 0$，高维牛顿法 $x_{k+1} = x_k - [\nabla^2 F(x_k)]^{-1} \nabla F(x_k)$ 正是本节定理 2.7.2 的高维翻版，同样享有惊人的**局部二次收敛**！
   * 当维度高达百万维、求 Hessian 逆太昂贵时，[[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient|拟牛顿法 BFGS / L-BFGS]] 用连续两步的梯度差构造高维“割线方程”，正是本节**割线法**的高维化身，斩获**超线性收敛**！
2. **量化金融实时引擎：隐含波动率（Implied Volatility）求解**：期权交易员每秒要根据市场报价反推成千上万份合约的 Black-Scholes 隐含波动率 $\sigma$（求解非线性单调方程 $\text{BS}(\sigma) - P_{\text{mkt}} = 0$）。因为 Vega $= \frac{\partial \text{BS}}{\partial \sigma}$ 有闭式解，交易系统普遍采用**牛顿-拉弗森法**，3–4 步即可达 $10^{-12}$ 精度，耗时不足微秒！
3. **序列加速在科学计算与物理中的奇效**：Aitken $\Delta^2$ 与其高阶推广（Shanks 变换、Wynn $\varepsilon$-算法、Anderson 加速）在量子化学自洽场（SCF）迭代、流体力学固定点求解器和级数求和中，常能把原本要跑几万步的缓慢迭代压缩到十几步！

### Python 实战：求解牛顿 1669 经典方程 $x^3 - 2x - 5 = 0$ 五大算法大决战 + 暴力加速 Leibniz 圆周率级数！

```python
import math
import numpy as np
from scipy.optimize import brentq
import matplotlib.pyplot as plt

# 历史基准问题：牛顿 1669 年经典三次方程 f(x) = x^3 - 2x - 5 = 0
def f(x):
    return x ** 3 - 2.0 * x - 5.0

def df(x):
    return 3.0 * x ** 2 - 2.0

def g(x):
    # 等价压缩不动点映射：x = (2x + 5)^(1/3)，在根处 g'(x*) ≈ 0.151959
    return (2.0 * x + 5.0) ** (1.0 / 3.0)

x_star = brentq(f, 2.0, 3.0, xtol=1e-15, rtol=1e-15)
print(f"高精度参考根 x* = {x_star:.16f}")
print(f"理论牛顿渐近误差常数 |f''(x*)/(2f'(x*))| = {abs(6*x_star / (2*df(x_star))):.6f}")
print(f"理论不动点线性压缩因子 |g'(x*)|          = {abs((2.0/3.0) * (2*x_star+5)**(-2.0/3.0)):.6f}\n")

# 1. 二分法（区间宽度严格线性衰减，C = 0.5）
a, b = 2.0, 3.0
hist_bis_width = [b - a]
hist_bis_mid = []
for _ in range(45):
    m = 0.5 * (a + b)
    hist_bis_mid.append(m)
    if f(m) < 0:
        a = m
    else:
        b = m
    hist_bis_width.append(b - a)

# 2. 简单不动点迭代（线性，C ≈ 0.151959）
hist_fp = [2.5]
for _ in range(20):
    hist_fp.append(g(hist_fp[-1]))

# 3. 割线法（超线性，黄金比例阶 φ = (1+√5)/2 ≈ 1.618034）
hist_sec = [3.0, 2.5]
for _ in range(10):
    x_prev, x_curr = hist_sec[-2], hist_sec[-1]
    denom = f(x_curr) - f(x_prev)
    if abs(denom) < 1e-16:
        break
    hist_sec.append(x_curr - f(x_curr) * (x_curr - x_prev) / denom)

# 4. 牛顿法（局部二次收敛，p = 2）
hist_newt = [2.5]
for _ in range(7):
    xk = hist_newt[-1]
    hist_newt.append(xk - f(xk) / df(xk))

# 5. Steffensen 迭代（无导数二次收敛，反馈 Aitken Δ²）
hist_stef = [2.5]
for _ in range(6):
    y0 = hist_stef[-1]
    y1 = g(y0)
    y2 = g(y1)
    denom = y2 - 2.0 * y1 + y0
    if abs(denom) < 1e-16:
        break
    hist_stef.append(y0 - (y1 - y0) ** 2 / denom)

def empirical_orders(errs):
    """利用连续三步单调误差估计经验收敛阶 p_hat = ln(e_{k+1}/e_k) / ln(e_k/e_{k-1})"""
    orders = []
    for i in range(1, len(errs) - 1):
        if errs[i - 1] > 1e-13 and errs[i] > 1e-13 and errs[i + 1] > 1e-15:
            r1 = errs[i + 1] / errs[i]
            r0 = errs[i] / errs[i - 1]
            if r0 > 0 and r1 > 0 and abs(math.log(r0)) > 1e-12:
                orders.append(math.log(r1) / math.log(r0))
    return orders

print("=== 实验 1：五大求根迭代法收敛速度与经验收敛阶对决 ===")
# 二分法以区间半宽上界 (b_k - a_k)/2 衡量保证精度
bis_err_bounds = [0.5 * w for w in hist_bis_width]
for name, errs in [
    ("二分法 (保证上界)", bis_err_bounds),
    ("不动点迭代 g(x)", [abs(x - x_star) for x in hist_fp]),
    ("割线法 (Secant)", [abs(x - x_star) for x in hist_sec[1:]]),  # 从第 1 步 x_1 计起
    ("牛顿法 (Newton)", [abs(x - x_star) for x in hist_newt]),
    ("Steffensen 加速", [abs(x - x_star) for x in hist_stef]),
]:
    hit_1e12 = next((i for i, e in enumerate(errs) if e < 1e-12), None)
    ords = empirical_orders(errs)
    p_est = ords[-1] if ords else float("nan")
    print(f"{name:18s} | 达 1e-12 步数 = {hit_1e12:2d} | 末期经验阶 p_hat ≈ {p_est:5.3f} | 第 4 步误差 = {errs[min(4, len(errs)-1)]:.3e}")

print("\n=== 实验 2：割线法逐代经验收敛阶逼近黄金比例 φ ≈ 1.618 ===")
sec_errs = [abs(x - x_star) for x in hist_sec[1:]]
for k, p_val in enumerate(empirical_orders(sec_errs), start=2):
    print(f"第 {k} 步：误差 e_k = {sec_errs[k]:.3e} | 经验阶 p_hat = {p_val:.4f}（理论 φ = {(1+math.sqrt(5))/2:.4f}）")

print("\n=== 实验 3：Aitken Δ² 加速线性不动点序列 ===")
fp_arr = np.array(hist_fp)
aitken_fp = fp_arr[:-2] - (fp_arr[1:-1] - fp_arr[:-2]) ** 2 / (fp_arr[2:] - 2.0 * fp_arr[1:-1] + fp_arr[:-2])
for k in range(1, 7):
    print(f"k = {k} | 原始误差 |x_k - x*| = {abs(fp_arr[k] - x_star):.3e}  ->  Aitken 误差 |x̂_k - x*| = {abs(aitken_fp[k] - x_star):.3e}")

print("\n=== 实验 4：迭代 Aitken Δ² 暴力加速极慢的 Leibniz 级数 π = 4*(1 - 1/3 + 1/5 - ...) ===")
n_leib = np.arange(1, 22, dtype=np.float64)
s0 = 4.0 * np.cumsum(((-1.0) ** (n_leib - 1)) / (2.0 * n_leib - 1.0))

def aitken_once(seq):
    d1 = seq[1:-1] - seq[:-2]
    d2 = seq[2:] - 2.0 * seq[1:-1] + seq[:-2]
    return seq[:-2] - (d1 ** 2) / d2

s1 = aitken_once(s0)
s2 = aitken_once(s1)
s3 = aitken_once(s2)
print(f"仅用 21 项原始 Leibniz 部分和 S_21 误差  = {abs(s0[-1] - math.pi):.3e}")
print(f"1 次 Aitken Δ² 加速后末项误差            = {abs(s1[-1] - math.pi):.3e}")
print(f"2 次嵌套 Aitken 加速后末项误差           = {abs(s2[-1] - math.pi):.3e}")
print(f"3 次嵌套 Aitken 加速后末项误差           = {abs(s3[-1] - math.pi):.3e}（等价于原始级数算约 55 亿项！）")

# 可视化误差衰减曲线
plt.figure(figsize=(8.5, 4.4))
for label, errs, marker in [
    ("二分法上界 (p=1, C=0.5)", bis_err_bounds[:25], "."),
    ("不动点迭代 (p=1, C=0.152)", [abs(x - x_star) for x in hist_fp[:18]], "s"),
    ("割线法 (p=φ≈1.618)", sec_errs, "^"),
    ("牛顿法 (p=2)", [abs(x - x_star) for x in hist_newt], "o"),
    ("Steffensen (无导数 p=2)", [abs(x - x_star) for x in hist_stef], "D"),
]:
    errs_clipped = np.maximum(errs, 1e-16)
    plt.semilogy(range(len(errs_clipped)), errs_clipped, marker=marker, ms=4, lw=1.6, label=label)
plt.xlabel("迭代步数 k")
plt.ylabel(r"绝对误差 $|x_k - x^*|$（对数坐标）")
plt.title(r"收敛阶全景竞赛：求解 $x^3 - 2x - 5 = 0$")
plt.legend(fontsize=8.5)
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
高精度参考根 x* = 2.0945514815423270
理论牛顿渐近误差常数 |f''(x*)/(2f'(x*))| = 0.562979
理论不动点线性压缩因子 |g'(x*)|          = 0.151959

=== 实验 1：五大求根迭代法收敛速度与经验收敛阶对决 ===
二分法 (保证上界)         | 达 1e-12 步数 = 39 | 末期经验阶 p_hat ≈ 1.000 | 第 4 步误差 = 3.125e-02
不动点迭代 g(x)         | 达 1e-12 步数 = 15 | 末期经验阶 p_hat ≈ 1.009 | 第 4 步误差 = 2.091e-04
割线法 (Secant)       | 达 1e-12 步数 =  6 | 末期经验阶 p_hat ≈ 1.619 | 第 4 步误差 = 2.499e-05
牛顿法 (Newton)       | 达 1e-12 步数 =  5 | 末期经验阶 p_hat ≈ 2.000 | 第 4 步误差 = 7.920e-12
Steffensen 加速      | 达 1e-12 步数 =  3 | 末期经验阶 p_hat ≈ 1.988 | 第 4 步误差 = 4.441e-16

=== 实验 2：割线法逐代经验收敛阶逼近黄金比例 φ ≈ 1.618 ===
第 2 步：误差 e_k = 2.513e-02 | 经验阶 p_hat = 1.5178（理论 φ = 1.6180）
第 3 步：误差 e_k = 1.786e-03 | 经验阶 p_hat = 1.5775（理论 φ = 1.6180）
第 4 步：误差 e_k = 2.499e-05 | 经验阶 p_hat = 1.6143（理论 φ = 1.6180）
第 5 步：误差 e_k = 2.511e-08 | 经验阶 p_hat = 1.6171（理论 φ = 1.6180）
第 6 步：误差 e_k = 3.526e-13 | 经验阶 p_hat = 1.6185（理论 φ = 1.6180）

=== 实验 3：Aitken Δ² 加速线性不动点序列 ===
k = 1 | 原始误差 |x_k - x*| = 5.988e-02  ->  Aitken 误差 |x̂_k - x*| = 6.989e-06
k = 2 | 原始误差 |x_k - x*| = 9.061e-03  ->  Aitken 误差 |x̂_k - x*| = 1.618e-07
k = 3 | 原始误差 |x_k - x*| = 1.376e-03  ->  Aitken 误差 |x̂_k - x*| = 3.739e-09
k = 4 | 原始误差 |x_k - x*| = 2.091e-04  ->  Aitken 误差 |x̂_k - x*| = 8.634e-11
k = 5 | 原始误差 |x_k - x*| = 3.177e-05  ->  Aitken 误差 |x̂_k - x*| = 1.994e-12
k = 6 | 原始误差 |x_k - x*| = 4.828e-06  ->  Aitken 误差 |x̂_k - x*| = 4.574e-14

=== 实验 4：迭代 Aitken Δ² 暴力加速极慢的 Leibniz 级数 π = 4*(1 - 1/3 + 1/5 - ...) ===
仅用 21 项原始 Leibniz 部分和 S_21 误差  = 4.759e-02
1 次 Aitken Δ² 加速后末项误差            = 3.115e-05
2 次嵌套 Aitken 加速后末项误差           = 7.474e-08
3 次嵌套 Aitken 加速后末项误差           = 3.658e-10（等价于原始级数算约 55 亿项！）
```

> [!note] 令人震撼的四重计算实证
> 1. **理论与实测丝丝入扣**：实验 1 与实验 2 中，经验收敛阶从二分法 `1.000` $\to$ 不动点 `1.009` $\to$ 割线法逐代精准爬向黄金比例 `1.5178 -> 1.5775 -> 1.6143 -> 1.6171 -> 1.6185` $\to$ 牛顿法 `2.000` $\to$ Steffensen `1.988`！
> 2. **Steffensen 绝杀**：免导数的 Steffensen 法仅仅 3 步就击穿 `1e-12`，第 4 步直接打到双精度机器极限 `4.441e-16`！
> 3. **把 55 亿项压缩进 21 项**：实验 4 堪称魔术——Leibniz 级数只算了微不足道的 **21 项**（原始精度连小数点后第 2 位都错得离谱，误差 `4.76e-2`），连续套用 3 次纯代数 Aitken $\Delta^2$ 变换后，误差竟暴跌 **8 个数量级**到 **`3.658e-10`**！靠硬加需要算约 **55 亿项**的苦力活，被三行数学外推在几微秒内轻松抹平！

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 判定下列收敛到 $0$ 的序列的收敛阶（次线性、线性、超线性还是二次），若为线性或二次则给出渐近误差常数 $C$：
   * (a) $e_k = \frac{1}{k^3}$；
   * (b) $e_k = 3^{-k}$；
   * (c) $e_k = \frac{1}{k!}$；
   * (d) $e_k = 10^{-2^k}$。
2. 解释为什么对于满足 $e_{k+1} = C e_k^2$ 的二次收敛算法，只要误差还没跨过阈值 $e_k < 1/C$，它看起来可能根本“没开始加速”（甚至刚开始的几步很慢），而一旦跨过 $e_k \ll 1/C$ 便会突然瀑布式收敛？（提示：在 [[co-ch11-s01-newton-method-and-quadratic-convergence|优化牛顿法]] 中，这正是著名的“阻尼阶段 vs 二次收敛阶段”！）

### B. 严格证明
3. **（巴比伦开方 = 牛顿法！）** 对 $f(x) = x^2 - c$（$c > 0$）写出牛顿迭代公式，验证它恰好就是第 2.2 节习题 4 中的 Heron / 巴比伦开方迭代 $x_{k+1} = \frac{1}{2}\left(x_k + \frac{c}{x_k}\right)$！并直接计算证明精确恒等式

$$
x_{k+1} - \sqrt{c} = \frac{(x_k - \sqrt{c})^2}{2 x_k},
$$

   从而不借用泰勒公式就严格证明其二次收敛常数恰为 $\frac{1}{2\sqrt{c}}$！
4. **（重根降阶证明与修正恢复）** 设 $f(x) = (x - x^*)^m h(x)$，其中整数 $m \ge 2$，$h \in C^2$ 且 $h(x^*) \neq 0$。
   * (a) 证明标准牛顿法 $x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$ 在 $x^*$ 附近退化为**线性收敛**，渐近误差常数恰为 $C = 1 - \frac{1}{m}$；
   * (b) 证明修正牛顿法 $x_{k+1} = x_k - m \frac{f(x_k)}{f'(x_k)}$（或对无重根函数 $u(x) := \frac{f(x)}{f'(x)}$ 应用标准牛顿法！）可以彻底恢复**局部二次收敛**！
   > [!tip]- 思路提示
   > 记 $g(x) = x - \frac{f(x)}{f'(x)}$。利用 $f'(x) = m(x - x^*)^{m-1} h(x) + (x - x^*)^m h'(x)$ 化简 $\frac{f(x)}{f'(x)} = \frac{x - x^*}{m + (x - x^*) h'(x)/h(x)}$，再计算 $g'(x^*) = 1 - \frac{1}{m}$ 即可！
5. **（牛顿三阶升级版：Halley 方法）** 1694 年天文学家埃德蒙·哈雷（Edmond Halley，哈雷彗星发现者！）在牛顿法基础上加入了二阶导数修正：

$$
x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k) - \dfrac{f(x_k) f''(x_k)}{2 f'(x_k)}}.
$$

   证明在单根处（$f \in C^3, \, f'(x^*) \neq 0$），Halley 方法具有**三次收敛（Cubic Convergence, $p = 3$）**——每步有效数字位数直接**翻三倍**！
   > [!tip]- 思路提示
   > 巧妙捷径：验证 Halley 方法其实等价于对函数 $F(x) = \frac{f(x)}{\sqrt{|f'(x)|}}$ 施用标准牛顿法，并检查 $F''(x^*) = 0$！
6. **（挑战题：Aitken $\Delta^2$ 把普通不动点迭代推上二次收敛阶的代数检验）** 若序列满足 $e_{n+1} = \lambda e_n + \mu e_n^2 + O(e_n^3)$（典型光滑不动点迭代 $x_{n+1} = g(x_n)$ 的误差展开，其中 $\lambda = g'(x^*) \neq 0, 1$），证明一次 Aitken 变换后误差量级直接从 $O(e_n)$ 暴降为 $|\hat{x}_n - x^*| = O(e_n^2)$！

### C. 计算建模实验
7. **（量化金融实战：Black-Scholes 隐含波动率求解器）** 欧式看涨期权的 Black-Scholes 定价公式为 $C(\sigma) = S_0 \Phi(d_1) - K e^{-rT} \Phi(d_2)$，其中 $d_1 = \frac{\ln(S_0/K) + (r + \sigma^2/2)T}{\sigma\sqrt{T}}$，$d_2 = d_1 - \sigma\sqrt{T}$，$\Phi$ 为标准正态分布 CDF，其导数（Vega）为 $C'(\sigma) = S_0 \sqrt{T}\,\phi(d_1)$（$\phi$ 为标准正态 PDF）。取参数 $S_0 = 100, K = 105, r = 0.05, T = 1.0$，市场报价 $P_{\text{mkt}} = 10.50$：
   * 用 Python（借助 `scipy.stats.norm`）分别实现**二分法**、**割线法**与**牛顿法**求解 $C(\sigma) - P_{\text{mkt}} = 0$ 至误差 $< 10^{-12}$；
   * 对比三种方法所需的迭代次数与经验收敛阶，并测试当期权深度虚值（如 $K = 180$，$C'(\sigma)$ 极小）时牛顿法是否会数值发散，尝试用“二分护航 + 牛顿冲刺”混合策略彻底解决它！

---

## 全章小结与下节预告

至此，**第 2 章《实数序列与数项级数》**圆满收官！回顾我们走过的七大里程碑：
* 在 [[ma-ch02-s01-sequence-limits-and-algebra|第 2.1 节]] 掌握了 $\varepsilon\text{-}N$ 对抗博弈、唯一性、夹逼与四则运算的精妙放缩技巧；
* 在 [[ma-ch02-s02-monotone-and-nested-intervals|第 2.2 节]] 借助单调有界与闭区间套定理，严格确立并剖析了复利常数 $e$ 及其无理性；
* 在 [[ma-ch02-s03-subsequences-and-bolzano-weierstrass|第 2.3 节]] 通过闭区间套二分法证明了 Bolzano-Weierstrass 定理，并锻造了万能望远镜 $\limsup / \liminf$；
* 在 [[ma-ch02-s04-cauchy-sequences-and-equivalences|第 2.4 节]] 证明了柯西收敛准则，并亲手将**实数完备性六大等价定理**焊接成严密闭环；
* 在 [[ma-ch02-s05-infinite-series-and-tests|第 2.5 节]] 与 [[ma-ch02-s06-conditional-convergence-and-rearrangement|第 2.6 节]] 构建了无穷级数的完整理论——从 Oresme 调和级数、Cauchy 凝聚、比值/根值与 Raabe 判别法，到分部求和、Abel/Dirichlet 判别法与震撼世界的 **Riemann 重排定理**；
* 在本节打通了纯分析与计算优化的动脉，定量刻画了从次线性到二次收敛的算法速度层级。

到目前为止，我们一直在一维实直线 $\mathbb{R}$ 上用绝对值 $|x - y|$ 衡量距离。但现代数学、物理与人工智能的战场是高维欧氏空间 $\mathbb{R}^n$、矩阵空间乃至无穷维函数空间 $C([a, b])$！如何把本章所有的极限、完备性、柯西列与紧致性思想推广到任意抽象空间？

请迈入第 3 章的宏大拓扑世界：[[ma-ch03-s01-metric-spaces-and-norms|第 3.1 节：从绝对值到一般度量与范数空间（$\ell_1, \ell_2, \ell_\infty$ 单位球几何与有限维等价性）]]！
