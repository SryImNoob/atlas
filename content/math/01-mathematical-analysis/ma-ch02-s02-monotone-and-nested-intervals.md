---
title: "2.2 单调有界、区间套与常数 e"
book: mathematical-analysis
part: "Part I"
chapter: "02"
section: "02"
type: section
mastery: todo
aliases:
  - "Monotone Convergence Theorem"
  - "Nested Intervals Property"
  - "Euler's Number e"
  - "单调有界定理"
  - "闭区间套定理"
prerequisites:
  - "[[ma-ch01-s03-completeness-and-supremum]]"
  - "[[ma-ch02-s01-sequence-limits-and-algebra]]"
bridges:
  - "[[ma-ch02-s04-cauchy-sequences-and-equivalences]]"
  - "[[ma-ch08-s03-rigorous-transcendental-functions]]"
  - "[[co-ch09-s01-gradient-descent-and-line-search]]"
  - "[[do-ch10-s03-nemhauser-wolsey-greedy-and-applications]]"
tags:
  - math/analysis
  - math/sequences
  - math/completeness
  - math/constants
updated: 2026-12-11
---

# 第 2 章 第 2 节：单调有界定理、闭区间套定理与复利极限常数 $e$（Monotone Sequences & Nested Intervals）

> [!quote] Leonhard Euler（1748，《无穷分析引论》/ *Introductio in analysin infinitorum*）
> “为了简洁起见，我们将始终用字母 $e$ 来表示这个数 $2.718281828459\dots$，它是自然对数的底，由无限分割复利与阶乘倒数之和共同生成。”

---

## 1. 历史与现实引子：1683 年巴塞尔银行里的“暴富幻梦”

1683 年，瑞士数学家**雅各布·伯努利（Jacob Bernoulli）**在研究金融放贷与复利问题时，提出了一个极具诱惑力的思想实验：

假设你在巴塞尔的一家慷慨银行存入 $1$ 瑞士法郎，年利率高达 $100\%$。
* 如果银行**每年结息一次**，年底你拿到：$1 + 1 = 2$ 法郎。
* 如果银行**每半年结息一次**（半年利率 $50\%$，利滚利），年底你拿到：$\left(1 + \frac{1}{2}\right)^2 = 2.25$ 法郎。
* 如果银行**每月结息一次**，年底你拿到：$\left(1 + \frac{1}{12}\right)^{12} \approx 2.6130$ 法郎。
* 如果银行**每天结息一次**，年底你拿到：$\left(1 + \frac{1}{365}\right)^{365} \approx 2.7146$ 法郎。
* 如果银行**每秒结息一次**（一年约 $3.15 \times 10^7$ 秒），年底你拿到：$\approx 2.7182818$ 法郎。

伯努利追问：**假如把复利结算频次 $n$ 无限细分，进入“连续复利（Continuous Compounding）”的极限境界，这笔存款 $\left(1 + \frac{1}{n}\right)^n$ 会涨成无穷大，还是会撞上一道神秘的天花板？**

这个问题瞬间暴露了 [[ma-ch02-s01-sequence-limits-and-algebra|第 2.1 节]] $\varepsilon\text{-}N$ 直接定义的最大短板：在那一节里，你必须**先猜出极限值 $L$**，才能拿 $|a_n - L| < \varepsilon$ 去验算！可面对 $\left(1 + \frac{1}{n}\right)^n$，事先没有任何有理数或根式能告诉你 $L$ 等于多少——实际上它是一个全新的**超越无理数**！

为了在不预先知道 $L$ 的前提下证明极限存在，我们必须请出 [[ma-ch01-s03-completeness-and-supremum|第 1.3 节]] 埋下的终极王牌——**实数完备性公理（确界原理）**。从它生发出的第一对孪生定理——**单调有界定理（Monotone Convergence Theorem, MCT）**与**闭区间套定理（Nested Intervals Property, NIP）**——不仅完美驯服了伯努利的复利常数 $e$，而且成为了连续优化算法（证明损失函数单调下降必有极限）与二分搜索算法的理论心脏。

---

## 2. 背景补给站：二项式展开、阶乘放缩与确界刻画

> [!info]- 背景补给（代数与前章衔接）：证明 $e$ 存在只需要三把初等小刀
> 1. **二项式定理（Binomial Theorem）**：对任意实数 $a, b$ 与正整数 $n$，
>
> $$
> (a + b)^n = \sum_{k=0}^n \binom{n}{k} a^{n-k} b^k, \qquad \binom{n}{k} = \frac{n(n-1)\cdots(n-k+1)}{k!}.
> $$
>
> 2. **阶乘与等比级数放缩**：对一切整数 $k \ge 1$，有 $k! = 1 \cdot 2 \cdot 3 \cdots k \ge 1 \cdot 2 \cdot 2 \cdots 2 = 2^{k-1}$，故 $\frac{1}{k!} \le \frac{1}{2^{k-1}}$。结合有限等比求和公式：
>
> $$
> \sum_{k=1}^n \frac{1}{2^{k-1}} = 1 + \frac{1}{2} + \frac{1}{4} + \dots + \frac{1}{2^{n-1}} = 2 - \frac{1}{2^{n-1}} < 2.
> $$
>
> 3. **上确界的 $\varepsilon$-刻画**（回顾 [[ma-ch01-s03-completeness-and-supremum|定理 1.3.3]]）：设 $s = \sup A$，则对任意 $\varepsilon > 0$，必存在某个元素 $a \in A$ 满足 $s - \varepsilon < a \le s$。

---

## 3. 直觉与核心定义：单调序列与收缩的套娃区间

### 3.1 单调性

> [!note] 定义 2.2.1（单调序列 / Monotone Sequences）
> 设 $(a_n)_{n=1}^\infty$ 是实数序列：
> * 若对一切 $n \in \mathbb{N}$ 有 $a_n \le a_{n+1}$，称 $(a_n)$ **单调递增（Increasing / Non-decreasing）**；若恒有 $a_n < a_{n+1}$，称**严格递增**。
> * 若对一切 $n \in \mathbb{N}$ 有 $a_n \ge a_{n+1}$，称 $(a_n)$ **单调递减（Decreasing / Non-increasing）**；若恒有 $a_n > a_{n+1}$，称**严格递减**。
> * 单调递增或单调递减的序列统称为**单调序列（Monotone Sequence）**。

> [!tip] 几何直觉
> 想象一只沿着数轴一直朝右爬、绝不回头的蜗牛（$a_1 \le a_2 \le a_3 \le \dots$），前面却矗立着一堵死墙（上界 $M$）。因为实数轴没有缝隙（完备性！），它既不能倒退、又穿不过墙，最终只能死死贴近某个确切的位置——也就是全体脚印集合 $\{a_n : n \in \mathbb{N}\}$ 的**上确界**！

### 3.2 闭区间套

> [!note] 定义 2.2.2（闭区间套 / Nested Closed Intervals）
> 一列非空有界闭区间 $I_n = [a_n, b_n]$（其中 $a_n \le b_n$）如果满足层层包含关系
>
> $$
> I_1 \supseteq I_2 \supseteq I_3 \supseteq \dots \supseteq I_n \supseteq I_{n+1} \supseteq \dots
> $$
>
> （即 $a_1 \le a_2 \le \dots \le a_n \le \dots \le b_n \le \dots \le b_2 \le b_1$），则称 $(I_n)_{n=1}^\infty$ 为一列**闭区间套**。

> [!warning] 为什么“闭”与“有界”缺一不可？两个致命反例！
> 1. **去掉“闭”字（开区间套会扑空！）**：令 $I_n = \left(0, \, \frac{1}{n}\right)$。显然 $I_1 \supseteq I_2 \supseteq \dots$，但它们的交集却是**空集** $\bigcap_{n=1}^\infty \left(0, \frac{1}{n}\right) = \emptyset$！（若存在 $x > 0$ 在交集里，由阿基米德性质取 $n > 1/x$ 就有 $x > 1/n$，矛盾；而 $0$ 本身根本不在任何一个开区间里！）
> 2. **去掉“有界”二字（无界闭区间套也会扑空！）**：令 $J_n = [n, \, +\infty)$。每个 $J_n$ 都是闭集且层层嵌套，但 $\bigcap_{n=1}^\infty [n, +\infty) = \emptyset$（同样由阿基米德性质，没有任何实数大于等于所有自然数！）。
> *(这一现象在 [[ma-ch03-s03-compactness-and-heine-borel|第 3.3 节：紧致性]] 中会升华为现代拓扑学的 **Cantor 交集定理**：嵌套的非空**紧集**之交必非空！)*

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 单调有界定理（MCT）

> [!abstract] 定理 2.2.3（单调有界定理 / Monotone Convergence Theorem, MCT）
> 设 $(a_n)$ 是实数轴上的单调序列：
> 1. 若 $(a_n)$ 单调递增且有上界，则 $(a_n)$ 收敛，且 $\lim_{n\to\infty} a_n = \sup\{a_n : n \in \mathbb{N}\}$；
> 2. 若 $(a_n)$ 单调递减且有下界，则 $(a_n)$ 收敛，且 $\lim_{n\to\infty} a_n = \inf\{a_n : n \in \mathbb{N}\}$。
> *(反之，若递增序列无上界，则 $a_n \to +\infty$；若递减序列无下界，则 $a_n \to -\infty$。)*

> [!tip] 草稿思维（Scratchwork）
> 以单调递增且有上界为例。把序列所有项放进集合 $A = \{a_n : n \in \mathbb{N}\}$。
> * $A$ 非空（$a_1 \in A$）且有上界 $\implies$ **完备性公理**立刻把唯一的候选极限交到我们手里：$s = \sup A$！
> * 怎么证明 $a_n \to s$？任给 $\varepsilon > 0$，由上确界的 $\varepsilon$-刻画，必然存在**某一项** $a_N$ 已经迈过了门槛 $s - \varepsilon$（即 $s - \varepsilon < a_N \le s$）。
> * 接下来就是**单调性**的高光时刻：既然序列只升不降，对所有 $n \ge N$ 都有 $s - \varepsilon < a_N \le a_n \le s < s + \varepsilon$！也就是说，只要有一项进门，后面的无穷多项就全部被关进 $(s - \varepsilon, s]$ 里再也出不来了！

> [!example]- 正式证明（点击展开自测）
> 仅证情形（1）（情形（2）只需对单调递增有上界的序列 $(-a_n)$ 应用情形（1）即可）。
>
> 令集合 $A = \{a_n : n \in \mathbb{N}\}$。因 $a_1 \in A$ 且 $(a_n)$ 有上界，由实数完备性公理，上确界 $s = \sup A \in \mathbb{R}$ 存在。
> 任取 $\varepsilon > 0$。由上确界的 $\varepsilon$-刻画（[[ma-ch01-s03-completeness-and-supremum|定理 1.3.3]]），存在某个自然数 $N \in \mathbb{N}$ 使得
>
> $$
> s - \varepsilon < a_N \le s.
> $$
>
> 因为 $(a_n)$ 单调递增，且 $s$ 是 $A$ 的上界，对一切 $n \ge N$ 均有
>
> $$
> s - \varepsilon < a_N \le a_n \le s < s + \varepsilon \implies |a_n - s| < \varepsilon.
> $$
>
> 由极限定义，$\lim_{n\to\infty} a_n = s = \sup\{a_n : n \in \mathbb{N}\}$。 $\blacksquare$

---

### 4.2 闭区间套定理（NIP）

> [!abstract] 定理 2.2.4（闭区间套定理 / Nested Intervals Property, NIP）
> 设 $I_n = [a_n, b_n]$（$n \in \mathbb{N}$）是一列闭区间套（$I_1 \supseteq I_2 \supseteq \dots$）。则：
> 1. 所有闭区间的公共交集非空：$\bigcap_{n=1}^\infty I_n \neq \emptyset$；
> 2. 若区间长度趋于零，即 $\lim_{n\to\infty} (b_n - a_n) = 0$，则交集中**有且仅有一个**公共点 $\xi \in \mathbb{R}$，且 $\lim_{n\to\infty} a_n = \lim_{n\to\infty} b_n = \xi$。

> [!tip] 草稿思维（Scratchwork）
> 把闭区间套的左右端点拆开看，画面无比清晰：
> * 左端点 $a_1 \le a_2 \le a_3 \le \dots$ **单调递增**，且被第一个右端点 $b_1$ 死死压住（有上界！）；
> * 右端点 $b_1 \ge b_2 \ge b_3 \ge \dots$ **单调递减**，且被第一个左端点 $a_1$ 稳稳托住（有下界！）。
>
> 两次调用 **MCT**，立刻得到 $\alpha = \lim a_n$ 与 $\beta = \lim b_n$ 都存在！而且对任意固定的 $m$ 和所有 $n \ge m$，都有 $a_n \le b_n \le b_m$，取极限（保序性！）就得 $\alpha \le b_m$，同时 $a_m \le \alpha$，说明整条闭区间 $[\alpha, \beta]$ 都静静地躺在每一个 $I_m$ 里面！一旦 $b_n - a_n \to 0$，就有 $\beta - \alpha = 0$，公共交集瞬间缩成唯一的独点 $\{\xi\}$！

> [!example]- 正式证明（点击展开自测）
> 由 $I_1 \supseteq I_2 \supseteq \dots \supseteq I_n \supseteq I_{n+1} \supseteq \dots$ 可知，对一切 $n \in \mathbb{N}$ 有
>
> $$
> a_1 \le a_n \le a_{n+1} \le b_{n+1} \le b_n \le b_1.
> $$
>
> 因此，$(a_n)$ 单调递增且有上界 $b_1$；$(b_n)$ 单调递减且有下界 $a_1$。由定理 2.2.3（单调有界定理），极限
>
> $$
> \alpha = \lim_{n\to\infty} a_n = \sup_n a_n, \qquad \beta = \lim_{n\to\infty} b_n = \inf_n b_n
> $$
>
> 均存在。又因对一切 $n$ 有 $a_n \le b_n$，由极限保序性（定理 2.1.6）得 $\alpha \le \beta$。
>
> **验证（1）交集非空**：对任意 $k \in \mathbb{N}$，有 $a_k \le \sup_n a_n = \alpha \le \beta = \inf_n b_n \le b_k$。因此 $[\alpha, \beta] \subseteq [a_k, b_k] = I_k$ 对一切 $k$ 成立，从而 $\alpha \in [\alpha, \beta] \subseteq \bigcap_{k=1}^\infty I_k \neq \emptyset$。
>
> **验证（2）长度趋零时的唯一性**：若 $\lim_{n\to\infty}(b_n - a_n) = 0$，则由四则运算法则得 $\beta - \alpha = \lim_{n\to\infty} b_n - \lim_{n\to\infty} a_n = 0$，记 $\xi = \alpha = \beta$。显然 $\xi \in \bigcap_{n=1}^\infty I_n$。若另有一点 $\eta \in \bigcap_{n=1}^\infty I_n$，则对一切 $n \in \mathbb{N}$ 均有 $a_n \le \eta \le b_n$，由夹逼定理立得 $\eta = \xi$。故交集唯一为 $\{\xi\}$。 $\blacksquare$

---

### 4.3 复利极限常数 $e$ 的存在性、级数等价性与无理性

现在我们正式解答雅各布·伯努利 1683 年的金融之问，并把 $e$ 的两大经典面孔——复利极限与阶乘级数——严密统一起来！

> [!abstract] 定理 2.2.5（自然常数 $e$ 的存在性与双重表示）
> 设 $x_n = \left(1 + \frac{1}{n}\right)^n$，$s_n = \sum_{k=0}^n \frac{1}{k!} = 1 + 1 + \frac{1}{2!} + \dots + \frac{1}{n!}$。则：
> 1. 序列 $(x_n)$ 严格单调递增且有上界 $3$，故极限 $e := \lim_{n\to\infty}\left(1 + \frac{1}{n}\right)^n \in (2, 3]$ 存在；
> 2. 阶乘部分和序列 $(s_n)$ 也单调递增且有上界 $3$，并且两者的极限完全相等：
>
> $$
> e = \lim_{n\to\infty}\left(1 + \frac{1}{n}\right)^n = \lim_{n\to\infty}\sum_{k=0}^n \frac{1}{k!} \approx 2.718281828459045\dots
> $$

> [!tip] 草稿思维（Scratchwork：展开后逐项比大小 + 神奇的“先固定 $m$ 再让 $n\to\infty$”双极限法！）
> 用二项式定理把 $x_n$ 展开，奇迹立刻显现：
>
> $$
> x_n = \sum_{k=0}^n \binom{n}{k} \frac{1}{n^k} = 1 + 1 + \sum_{k=2}^n \frac{1}{k!} \underbrace{\left(1 - \frac{1}{n}\right)\left(1 - \frac{2}{n}\right)\cdots\left(1 - \frac{k-1}{n}\right)}_{\text{每个括号都严格介于 } 0 \text{ 与 } 1 \text{ 之间！}}.
> $$
>
> 盯着这一行式子，**三个绝妙事实**同时跃入眼帘：
> 1. **为什么 $x_n < x_{n+1}$？** 把 $n$ 换成 $n+1$ 时：（i）求和多了最后一项正数；（ii）原来每一项里的每个因子 $1 - \frac{j}{n}$ 都严格变大成了 $1 - \frac{j}{n+1}$！于是 $x_n < x_{n+1}$ 一眼看穿！
> 2. **为什么 $x_n \le s_n < 3$？** 把每个小于 $1$ 的括号直接扔掉放大成 $1$，就得到 $x_n \le s_n$！而 $s_n = 1 + \sum_{k=1}^n \frac{1}{k!} \le 1 + \sum_{k=1}^n \frac{1}{2^{k-1}} = 3 - \frac{1}{2^{n-1}} < 3$！所以 $x_n$ 与 $s_n$ 都单调递增且被 $3$ 封顶，由 MCT 两者极限 $e := \lim x_n$ 和 $S := \lim s_n$ 均存在，且立刻有 $e \le S$！
> 3. **怎么证明反向不等式 $S \le e$？** 如果直接对 $x_n$ 整行令 $n \to \infty$，项数 $n$ 也在变多，四则运算法则只能管**有限多项**的和！
>    **分析学黄金套路（截断固定 $m$ 法）**：任取一个**固定的**整数 $m \ge 2$，然后只考虑 $n \ge m$，把 $x_n$ 展开式里第 $m$ 项后面的正项全部丢掉：
>
> $$
> x_n \ge 1 + 1 + \sum_{k=2}^m \frac{1}{k!}\left(1 - \frac{1}{n}\right)\cdots\left(1 - \frac{k-1}{n}\right).
> $$
>
>    太妙了！右边现在只有**固定的有限个（$m+1$ 个）加项**！固定 $m$，放心让 $n \to \infty$，每个括号都趋于 $1$，于是右边极限正好是 $s_m$！由保序性得 $e = \lim_{n\to\infty} x_n \ge s_m$。既然这对**一切** $m$ 成立，再令 $m \to \infty$，立得 $e \ge S$！夹在一起就是 $e = S$！

> [!example]- 正式证明（点击展开自测）
> 对任意 $n \in \mathbb{N}$，由二项式定理：
>
> $$
> x_n = \left(1 + \frac{1}{n}\right)^n = \sum_{k=0}^n \frac{n(n-1)\cdots(n-k+1)}{k!\,n^k} = 1 + 1 + \sum_{k=2}^n \frac{1}{k!}\prod_{j=1}^{k-1}\left(1 - \frac{j}{n}\right).
> $$
>
> **第 1 步（单调性与有界性）**：
> 对任意 $k \in \{2, \dots, n\}$ 和 $j \in \{1, \dots, k-1\}$，均有 $0 < 1 - \frac{j}{n} < 1 - \frac{j}{n+1} < 1$。因此，将 $n$ 换为 $n+1$ 时，上述展开式原有的每一项都严格增大（$k \ge 2$），且还多出一项正的 $k = n+1$ 项，故 $x_n < x_{n+1}$（特别地，$x_1 = 2 < x_2 = 2.25$）。
>
> 同时，放缩每个乘积因子 $\le 1$，得 $x_n \le \sum_{k=0}^n \frac{1}{k!} = s_n$。注意到 $s_n < s_{n+1}$ 且对一切 $k \ge 1$ 有 $k! \ge 2^{k-1}$，故
>
> $$
> x_n \le s_n = 1 + \sum_{k=1}^n \frac{1}{k!} \le 1 + \sum_{k=1}^n \frac{1}{2^{k-1}} = 1 + \left(2 - \frac{1}{2^{n-1}}\right) < 3.
> $$
>
> 由定理 2.2.3（单调有界定理），极限 $e := \lim_{n\to\infty} x_n$ 与 $S := \lim_{n\to\infty} s_n$ 均存在，且 $2 < e \le S \le 3$。
>
> **第 2 步（证明 $e = S$）**：
> 任意固定正整数 $m \ge 2$。对一切 $n \ge m$，舍去 $x_n$ 展开式中 $k > m$ 的正项，得
>
> $$
> x_n \ge 1 + 1 + \sum_{k=2}^m \frac{1}{k!}\prod_{j=1}^{k-1}\left(1 - \frac{j}{n}\right).
> $$
>
> 固定 $m$，令 $n \to \infty$。因右边是有限项的和与有限项的积，由四则运算法则（定理 2.1.7），右边的极限为 $1 + 1 + \sum_{k=2}^m \frac{1}{k!} = s_m$。由极限保序性（定理 2.1.6），得
>
> $$
> e = \lim_{n\to\infty} x_n \ge s_m.
> $$
>
> 由于上述不等式对一切 $m \ge 2$ 成立，令 $m \to \infty$ 再次应用保序性，得 $e \ge \lim_{m\to\infty} s_m = S$。结合第 1 步的 $e \le S$，最终得 $e = S$。 $\blacksquare$

---

> [!abstract] 定理 2.2.6（$e$ 的无理性 / Fourier 1815 经典证明）
> 自然常数 $e$ 是无理数（$e \notin \mathbb{Q}$）。

> [!tip] 草稿思维（Scratchwork：把整数夹在 $0$ 和 $1$ 之间的秒杀术！）
> 阶乘表示 $e = \sum_{k=0}^\infty \frac{1}{k!}$ 不仅收敛极快，还直接送给了我们一个紧致得吓人的余项估计：
>
> $$
> 0 < e - s_n = \frac{1}{(n+1)!} + \frac{1}{(n+2)!} + \dots < \frac{1}{(n+1)!}\left(1 + \frac{1}{n+1} + \frac{1}{(n+1)^2} + \dots\right) = \frac{1}{n! \cdot n}!
> $$
>
> 现在假设 $e = \frac{p}{q}$（$p, q \in \mathbb{N}$），把 $n$ 就取成这个分母 $q$，然后在不等式 $0 < e - s_q < \frac{1}{q! \cdot q}$ 两边同乘 $q!$！
> 看看中间发生了什么：$q! \cdot e = (q-1)! \cdot p$ 是**整数**，$q! \cdot s_q = \sum_{k=0}^q \frac{q!}{k!}$ 也是**整数**！于是两个整数之差被死死夹在了 $0$ 和 $\frac{1}{q} \le 1$ 之间——可 $0$ 和 $1$ 之间根本不存在整数！

> [!example]- 正式证明（点击展开自测）
> 先估计 $e - s_n$ 的上界。对任意固定的 $n \ge 1$ 和任意 $m > n$，利用 $(n+j)! \ge (n+1)! \cdot (n+1)^{j-1}$（$j \ge 1$），有
>
> $$
> s_m - s_n = \sum_{j=1}^{m-n} \frac{1}{(n+j)!} \le \frac{1}{(n+1)!} \sum_{j=0}^{m-n-1} \frac{1}{(n+1)^j} < \frac{1}{(n+1)!} \cdot \frac{1}{1 - \frac{1}{n+1}} = \frac{1}{n!\,n}.
> $$
>
> 令 $m \to \infty$，由于 $(s_m)$ 严格递增且等号取不到（$j \ge 2$ 时 $(n+2)! = (n+1)!(n+2) > (n+1)!(n+1)$），可得严格不等式：
>
> $$
> 0 < e - s_n < \frac{1}{n!\,n} \qquad (\forall n \in \mathbb{N}).
> $$
>
> 现用反证法：假设 $e \in \mathbb{Q}$，可写为 $e = \frac{p}{q}$，其中 $p, q \in \mathbb{N}$。在上式中取 $n = q$ 并两边同乘 $q!$，得到
>
> $$
> 0 < q!\,(e - s_q) < \frac{1}{q} \le 1.
> $$
>
> 然而，$q!\,e = q!\,\frac{p}{q} = (q-1)!\,p \in \mathbb{Z}$，且 $q!\,s_q = \sum_{k=0}^q \frac{q!}{k!} \in \mathbb{Z}$（因 $k \le q$ 时 $k!$ 整除 $q!$）。故 $q!\,(e - s_q)$ 必为一个严格介于 $0$ 与 $1$ 之间的整数，矛盾！因此 $e \notin \mathbb{Q}$。 $\blacksquare$

*(注：1873 年，法国数学家 Charles Hermite 进一步证明了 $e$ 甚至是**超越数**——它不是任何非零整系数多项式方程的根。另外，在 [[ma-ch08-s03-rigorous-transcendental-functions|第 8.3 节]] 中，我们将用幂级数把 $e^x = \sum_{k=0}^\infty \frac{x^k}{k!}$ 推广到全体实数并彻底摆脱几何循环论证。)*

---

## 5. 现实应用与计算建模：金融、优化与 IEEE-754 的复利断崖

单调有界定理与常数 $e$ 是横跨金融、连续优化与离散算法的通用货币：

1. **连续复利与金融衍生品定价**：若名义年利率为 $r$，一年复利 $n$ 次，期末终值为 $P\left(1 + \frac{r}{n}\right)^{nt} \to P e^{rt}$。无论是国债连续贴现、Black-Scholes 期权定价模型，还是无套利利率期限结构，底层极限都是本节的 $e$。
2. **跨书桥梁一——连续优化的下降引擎**：在 [[co-ch09-s01-gradient-descent-and-line-search|《连续优化》第 9.1 节：梯度下降与线搜索]] 中，每一步线搜索都保证目标函数值单调下降 $f(x_{k+1}) \le f(x_k)$。只要目标函数有下界（例如最小二乘或交叉熵损失 $\ge 0$），**单调有界定理（MCT）**便直接保证函数值序列 $f(x_k)$ 必收敛到某个有限极限 $f_\infty$！这是所有下降类优化算法收敛性分析的第一行证明。
3. **跨书桥梁二——离散组合优化中的 $(1 - 1/e)$ 魔数**：在 [[do-ch10-s03-nemhauser-wolsey-greedy-and-applications|《离散与组合优化》第 10.3 节：Nemhauser-Wolsey 次模贪心定理]] 中，用贪心算法求解传感器布设或社交影响力最大化时，每步剩余差距至少缩为原来的 $\left(1 - \frac{1}{k}\right)$，连乘 $k$ 步后由本节的变体极限 $\left(1 - \frac{1}{k}\right)^k \uparrow \frac{1}{e}$ 立刻锁死著名的 **$1 - \frac{1}{e} \approx 63.2\%$ 近似比下界**！
4. **数值计算的大坑——千万别用 `(1 + 1/n)**n` 算 $e$！**：在理论上 $x_n = (1 + 1/n)^n$ 单调递增逼近 $e$，但在计算机的 64 位浮点数（`float64`）里，当你把 $n$ 调大到 $10^8$ 以上时，计算 `1.0 + 1.0/n` 会丢失大量尾数有效位，再做 $n$ 次幂把舍入误差疯狂放大；一旦 $n \ge 10^{16}$，`1.0 + 1.0/n` 直接舍入成 `1.0`，于是 $1^{10^{16}} = 1.0$——整座理论大厦瞬间崩塌！相比之下，阶乘级数 $s_n = \sum_{k=0}^n \frac{1}{k!}$ 只用 **17 项**就轰穿了 `float64` 的机器精度！

### Python 实战：复利序列 vs 阶乘级数，亲眼见证 `float64` 数值断崖

```python
import math
import numpy as np
import matplotlib.pyplot as plt

true_e = math.e

print("=== 对比 1：复利序列 x_n = (1 + 1/n)^n vs 阶乘级数 s_n = sum(1/k!) ===")
print(f"{'n':>10} | {'x_n = (1+1/n)^n':>18} | {'|x_n - e|':>11} | {'s_n (n<=18)':>18} | {'|s_n - e|':>11}")
print("-" * 80)

# 预计算前 18 项阶乘部分和
s_vals = []
acc = 0.0
for k in range(19):
    acc += 1.0 / math.factorial(k)
    s_vals.append(acc)

for n in [1, 2, 5, 10, 12, 15, 17, 18]:
    xn = (1.0 + 1.0 / n) ** n
    sn = s_vals[n]
    print(f"{n:10d} | {xn:18.15f} | {abs(xn - true_e):11.3e} | {sn:18.15f} | {abs(sn - true_e):11.3e}")

print("\n=== 对比 2：IEEE-754 float64 中 (1 + 1/n)^n 的数值断崖 ===")
exps = np.arange(1, 18)
ns = 10.0 ** exps
xn_large = (1.0 + 1.0 / ns) ** ns
errs_large = np.abs(xn_large - true_e)

for exp, n_val, val, err in zip(exps, ns, xn_large, errs_large):
    if exp in [1, 3, 6, 8, 10, 12, 14, 15, 16, 17]:
        print(f"n = 10^{exp:<2d}  ->  (1 + 1/n)^n = {val:.15f}  |  |x_n - e| = {err:.3e}")

# 绘图展示“单调逼近理论”与“浮点精度断崖”
plt.figure(figsize=(8, 4.2))
plt.loglog(ns, errs_large, "o-", color="royalblue", label=r"实际浮点误差 $|(1+1/n)^n - e|$")
plt.loglog(ns[:9], true_e / (2.0 * ns[:9]), "--", color="seagreen", label=r"理论截断误差 $\approx e / (2n)$")
plt.axvline(1e8, color="darkorange", ls=":", label=r"最优平衡点 $n \approx 10^8$")
plt.axvline(1e16, color="crimson", ls=":", label=r"机器精度崩塌点 $1 + 1/n = 1$")
plt.xlabel("复利频次 n（对数坐标）")
plt.ylabel("绝对误差（对数坐标）")
plt.title(r"复利极限 $(1+1/n)^n \to e$ 在 float64 下的截断 vs 舍入权衡")
plt.legend(fontsize=8.5)
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 对比 1：复利序列 x_n = (1 + 1/n)^n vs 阶乘级数 s_n = sum(1/k!) ===
         n |    x_n = (1+1/n)^n |   |x_n - e| |        s_n (n<=18) |   |s_n - e|
--------------------------------------------------------------------------------
         1 |  2.000000000000000 |   7.183e-01 |  2.000000000000000 |   7.183e-01
         2 |  2.250000000000000 |   4.683e-01 |  2.500000000000000 |   2.183e-01
         5 |  2.488319999999999 |   2.300e-01 |  2.716666666666666 |   1.615e-03
        10 |  2.593742460100002 |   1.245e-01 |  2.718281801146385 |   2.731e-08
        12 |  2.613035290224676 |   1.052e-01 |  2.718281828286169 |   1.729e-10
        15 |  2.632878717727919 |   8.540e-02 |  2.718281828458995 |   5.018e-14
        17 |  2.642414375183110 |   7.587e-02 |  2.718281828459046 |   4.441e-16
        18 |  2.646425821097687 |   7.186e-02 |  2.718281828459046 |   4.441e-16

=== 对比 2：IEEE-754 float64 中 (1 + 1/n)^n 的数值断崖 ===
n = 10^1   ->  (1 + 1/n)^n = 2.593742460100002  |  |x_n - e| = 1.245e-01
n = 10^3   ->  (1 + 1/n)^n = 2.716923932235594  |  |x_n - e| = 1.358e-03
n = 10^6   ->  (1 + 1/n)^n = 2.718280469095753  |  |x_n - e| = 1.359e-06
n = 10^8   ->  (1 + 1/n)^n = 2.718281798347358  |  |x_n - e| = 3.011e-08
n = 10^10  ->  (1 + 1/n)^n = 2.718282053234788  |  |x_n - e| = 2.248e-07
n = 10^12  ->  (1 + 1/n)^n = 2.718523496037238  |  |x_n - e| = 2.417e-04
n = 10^14  ->  (1 + 1/n)^n = 2.716110034087023  |  |x_n - e| = 2.172e-03
n = 10^15  ->  (1 + 1/n)^n = 3.035035206549262  |  |x_n - e| = 3.168e-01
n = 10^16  ->  (1 + 1/n)^n = 1.000000000000000  |  |x_n - e| = 1.718e+00
n = 10^17  ->  (1 + 1/n)^n = 1.000000000000000  |  |x_n - e| = 1.718e+00
```

> [!note] 震撼的计算洞察
> 1. **同极限不同命**：$x_n$ 和 $s_n$ 理论极限分毫不差，但在 $n = 17$ 时，$x_{17}$ 连小数点后第一位都没对上（误差 $7.59 \times 10^{-2}$），而 $s_{17}$ 已经达到双精度极限 $4.44 \times 10^{-16}$！
> 2. **V 形精度谷底与崩塌悬崖**：$x_n$ 在 `float64` 中的误差在 $n = 10^8$（恰是机器精度 $\epsilon_{\text{mach}}^{-1/2} \approx 6.7 \times 10^7$ 附近！）达到最低谷 $3.01 \times 10^{-8}$；此后舍入误差反客为主，$n = 10^{15}$ 时甚至离谱地冲破了理论硬上界 $3$（算成 `3.035`！），到 $n = 10^{16}$ 则彻底跌回 `1.0`！（我们将在 [[ma-ch05-s05-numerical-differentiation-and-stability|第 5.5 节]] 深入剖析这种“截断误差 vs 舍入误差”的 U/V 形权衡定律。）

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 为什么在定理 2.2.3（单调有界定理）的证明中，“实数完备性公理”不可或缺？请在有理数域 $\mathbb{Q}$ 内举出一个严格递增且有上界的有理数序列 $(q_n)$，它在 $\mathbb{Q}$ 中**没有**极限。
2. 考察闭区间序列 $I_n = \left[1 - \frac{1}{n}, \, 2 + \frac{1}{n}\right]$。它满足闭区间套定理的条件（1），它的公共交集 $\bigcap_{n=1}^\infty I_n$ 是什么？为什么此时交集不止一个点？

### B. 严格证明
3. **（递归序列收敛性：套娃根号）** 定义递归序列：$a_1 = \sqrt{2}$，$a_{n+1} = \sqrt{2 + a_n}$（$n \ge 1$）。
   * (a) 用数学归纳法证明对一切 $n \in \mathbb{N}$ 均有 $a_n < 2$ 且 $a_n < a_{n+1}$；
   * (b) 由单调有界定理说明极限 $L = \lim_{n\to\infty} a_n$ 存在，并对递推式两边取极限求出 $L$。
   > [!tip]- 思路提示
   > 归纳证明 $a_n < 2$：$a_{n+1} = \sqrt{2 + a_n} < \sqrt{4} = 2$。单调性只需验证 $a_{n+1}^2 - a_n^2 = 2 + a_n - a_n^2 = (2 - a_n)(1 + a_n) > 0$！两边取极限得 $L = \sqrt{2 + L}$，结合 $L \ge \sqrt{2} > 0$ 解出 $L = 2$。
4. **（Heron / 巴比伦开方迭代的 MCT 证明）** 设 $c > 0$，任取初值 $x_1 > 0$，定义 $x_{n+1} = \frac{1}{2}\left(x_n + \frac{c}{x_n}\right)$。证明对一切 $n \ge 2$ 有 $x_n \ge \sqrt{c}$ 且 $x_{n+1} \le x_n$，从而由 MCT 证明 $\lim_{n\to\infty} x_n = \sqrt{c}$。
   > [!tip]- 思路提示
   > 对 $n \ge 1$，由均值不等式（AM-GM）得 $x_{n+1} = \frac{1}{2}\left(x_n + \frac{c}{x_n}\right) \ge \sqrt{x_n \cdot \frac{c}{x_n}} = \sqrt{c}$！于是从 $n \ge 2$ 起，$x_n^2 \ge c$，故 $x_{n+1} - x_n = \frac{c - x_n^2}{2x_n} \le 0$！
5. **（复利夹逼界与对偶序列）** 令 $x_n = \left(1 + \frac{1}{n}\right)^n$ 与 $y_n = \left(1 + \frac{1}{n}\right)^{n+1}$。
   * (a) 证明 $(y_n)$ 严格单调递减，且 $x_n < y_n$ 对一切 $n \in \mathbb{N}$ 成立；
   * (b) 证明闭区间套 $I_n = [x_n, y_n]$ 满足 $y_n - x_n \to 0$，其唯一公共点恰为 $e$！
   > [!tip]- 思路提示
   > 要证 $y_{n-1} > y_n$，计算比值 $\frac{y_{n-1}}{y_n} = \left(\frac{n^2}{n^2 - 1}\right)^n \cdot \frac{n}{n+1} = \left(1 + \frac{1}{n^2 - 1}\right)^n \cdot \frac{n}{n+1}$，利用 Bernoulli 不等式 $(1 + h)^n > 1 + nh$（$h > 0, n \ge 2$）即可得比值严格大于 $1$！
6. **（挑战题：证明 $\lim_{n\to\infty} \left(1 - \frac{1}{n}\right)^n = e^{-1}$）** 仅用本节结论与四则运算法则，无需对数或洛必达法则，证明对 $n \ge 2$：

$$
\lim_{n\to\infty}\left(1 - \frac{1}{n}\right)^n = \frac{1}{e}.
$$
   > [!tip]- 思路提示
   > 写倒数：$\left(1 - \frac{1}{n}\right)^{-n} = \left(\frac{n}{n-1}\right)^n = \left(1 + \frac{1}{n-1}\right)^{n-1} \cdot \left(1 + \frac{1}{n-1}\right) \to e \cdot 1 = e$！

### C. 计算建模实验
7. **（规避浮点断崖的工业公式 `log1p`）** 在现代科学计算库（NumPy / SciPy / PyTorch）中，为了避免计算 $\ln(1 + x)$（当 $|x| \ll 1$ 时）因 `1.0 + x` 丢失有效位而崩塌，专门提供了高精度函数 `np.log1p(x)`（直接用泰勒级数计算 $\ln(1+x)$）。在 Python 中对比：
   * 直接算 `(1.0 + 1.0/n) ** n`；
   * 改写为 `np.exp(n * np.log1p(1.0 / n))`；
   在 $n = 10^1, 10^4, 10^8, 10^{12}, 10^{16}$ 上分别输出两者的绝对误差，观察后者如何彻底抹平 `float64` 的数值断崖！

---

## 下节预告

单调有界定理固然威力无穷，但现实世界里绝大多数序列——比如 $\sin n$、振荡的梯度下降轨迹、或正负交错的金融收益——**既不单调，也不收敛**！如果一个序列只是**有界**（被关在有限区间 $[-M, M]$ 里），既不单调又来回乱窜，我们还能从中榨取出秩序吗？

下一节 [[ma-ch02-s03-subsequences-and-bolzano-weierstrass|第 2.3 节：子列、上下极限与 Bolzano-Weierstrass 定理]] 将利用本节的**闭区间套二分法**，证明一个在混沌中寻找秩序的奇迹定理——并且引出对**一切**序列都永远存在的广义极限：$\limsup$ 与 $\liminf$！
