---
title: "1.3 实数完备性与确界原理"
book: mathematical-analysis
part: "Part I"
chapter: "01"
section: "03"
type: section
mastery: todo
aliases:
  - "Completeness Axiom"
  - "确界原理"
  - "Supremum Property"
prerequisites:
  - "[[ma-ch01-s01-why-calculus-needed-rigor]]"
  - "[[ma-ch01-s02-sets-functions-and-cardinality]]"
bridges:
  - "[[ma-ch02-s04-cauchy-sequences-and-equivalences]]"
  - "[[ma-ch04-s03-continuous-functions-on-compact-sets]]"
  - "[[la-ch09-s01-svd-and-eckart-young]]"
  - "[[la-ch07-s01-inner-products-norms-and-riesz]]"
tags:
  - math/analysis
  - math/foundations
  - math/completeness
updated: 2026-12-10
---

# 第 1 章 第 3 节：实数的完备性与确界原理（Completeness and the Supremum Axiom）

> [!quote] Richard Dedekind（1872，《连续性与无理数》）
> “在有理数系中，虽然任意两个数之间都挤满了无穷多个有理数，但它本质上却像筛子一样布满了孔洞；微积分真正需要的那根线，必须没有任何裂缝。”

---

## 1. 历史与现实引子：从毕达哥拉斯的惊恐到 19 世纪的裂缝

公元前 5 世纪，古希腊毕达哥拉斯学派（Pythagoreans）信奉一条近乎宗教的信条：**“万物皆数”**——而他们心中的“数”，仅指整数和整数之比，也就是今天所说的**有理数（Rational Numbers, $\mathbb{Q}$）**。

然而，学派成员希帕索斯（Hippasus）盯着一个边长为 $1$ 的正方形，提出了一个毁灭性的问题：它的对角线长度 $x$ 满足 $x^2 = 2$，这个数能写成最简分数 $p/q$ 吗？

答案是否定的。短短几行反证法就击碎了“一切长度都能用分数度量”的信仰：如果 $(p/q)^2 = 2$ 且 $p, q$ 互质，那么 $p^2 = 2q^2$ 迫使 $p$ 是偶数；设 $p = 2k$，代回又得 $q^2 = 2k^2$，迫使 $q$ 也是偶数——与 $p, q$ 互质矛盾。

这就是**第一次数学危机**。但真正令人惊讶的是：在之后的整整两千年里，数学家虽然照常使用 $\sqrt{2}$、$\pi$ 和微积分，却一直靠“几何直觉”把数轴当成一条理所当然连续不断的直线。

直到 19 世纪，微积分进入深水区（参见 [[ma-ch01-s01-why-calculus-needed-rigor|第 1.1 节：为什么微积分需要严密化]]），人们才猛然发现：**如果不从公理上说清楚“实数轴为什么没有洞”，连“连续函数从负变正必过零点（介值定理）”和“有界递增数列必有极限”都根本无从证明！**

1872 年，德国数学家**戴德金（Richard Dedekind）**与**康托尔（Georg Cantor）**几乎同时给出了实数 $\mathbb{R}$ 的严格构造。而今天我们站在巨人的肩膀上，可以用一条无比简洁却威力无穷的公理，一举区分“有洞的 $\mathbb{Q}$”和“无洞的 $\mathbb{R}$”——这就是**完备性公理（Completeness Axiom）**，又称**确界原理（Least Upper Bound Property）**。

---

## 2. 背景补给站：有序域与界的概念

> [!info]- 背景补给（集合论与代数基础）：什么是“有序域”？最大元和上确界有什么区别？
> 1. **域（Field）**：一个集合配上加法和乘法，满足交换律、结合律、分配律，存在加法单位元 $0$、乘法单位元 $1$，以及加法逆元与非零元素的乘法逆元。有理数 $\mathbb{Q}$ 和实数 $\mathbb{R}$ 都是域，整数 $\mathbb{Z}$ 不是（因为 $2$ 没有整数倒数）。
> 2. **有序域（Ordered Field）**：在域上再配一个全序关系 $\le$，与加乘法相容（若 $a \le b$，则 $a+c \le b+c$；若 $a \le b$ 且 $c \ge 0$，则 $ac \le bc$）。**关键事实**：从纯代数和序规则来看，$\mathbb{Q}$ 和 $\mathbb{R}$ 满足**完全一样**的有序域公理！它们唯一的本质差异就是下面要讲的“完备性”。
> 3. **最大元（Maximum）vs 上确界（Supremum）**：
>    * 集合 $A = [0, 1]$ 有最大元 $1$，因为 $1 \in A$ 且 $1$ 不小于 $A$ 中所有元素。
>    * 集合 $B = (0, 1)$ **没有最大元**（你随便给一个 $x < 1$，我都能造出 $\frac{x+1}{2} \in B$ 比你更大），但 $B$ 依然紧贴着一道清晰的“天花板”——数字 $1$。这道“紧贴着集合、再也压不下去的天花板”，就是**上确界**。

---

## 3. 核心定义与完备性公理

### 3.1 上界、下界与确界

> [!note] 定义 1.3.1（有界性与确界 / Bounds, Supremum, and Infimum）
> 设 $A \subseteq \mathbb{R}$ 是非空实数集。
> 1. 若存在 $M \in \mathbb{R}$，使得对一切 $a \in A$ 都有 $a \le M$，则称 $M$ 是 $A$ 的一个**上界（Upper Bound）**，称 $A$ **有上界（Bounded Above）**。
> 2. 若实数 $s \in \mathbb{R}$ 同时满足以下两条，则称 $s$ 是 $A$ 的**上确界（Supremum / Least Upper Bound）**，记作 $s = \sup A$：
>    * **（上界性）** 对一切 $a \in A$，有 $a \le s$；
>    * **（最小性）** 若 $M$ 是 $A$ 的任意上界，则必有 $s \le M$。
> 3. 对称地，若存在 $m \in \mathbb{R}$ 使得对一切 $a \in A$ 都有 $m \le a$，称 $m$ 为**下界（Lower Bound）**；最大的下界称为**下确界（Infimum / Greatest Lower Bound）**，记作 $\inf A$。

> [!tip] 几何直觉
> 把集合 $A$ 想象成数轴上的一片沙粒。**上界**是你放在沙粒右侧的任何一块挡板；而**上确界 $\sup A$** 是你把挡板往左推，推到**刚巧死死抵住这片沙粒、再往左挪一丁点就会把某些沙粒挤到挡板右边**的那个唯一位置。至于 $\sup A$ 本身是不是沙粒之一（属于 $A$ 还是不属于 $A$），无所谓！

### 3.2 实数轴为何没有洞：完备性公理

> [!abstract] 公理 1.3.2（实数完备性公理 / Axiom of Completeness）
> **每一个非空且有上界的实数子集 $A \subseteq \mathbb{R}$，都在 $\mathbb{R}$ 中存在上确界 $\sup A \in \mathbb{R}$。**

*(注：在 [[ma-ch01-s04-constructing-the-reals|第 1.4 节]] 中，我们会用 Dedekind 分割把这条“公理”变成由 $\mathbb{Q}$ 构造出来的“定理”。对称地，由 $A$ 取负集 $-A = \{-a : a \in A\}$ 立即可知：每个非空有下界的实数子集也必存在下确界 $\inf A = -\sup(-A)$。)*

看看有理数 $\mathbb{Q}$ 为什么在这里“翻车”：考虑集合

$$
S = \{ r \in \mathbb{Q} : r^2 < 2 \}.
$$

显然 $S$ 非空（$1 \in S$）且有上界（$2$ 就是上界）。但在 $\mathbb{Q}$ 内部，它**没有最小有理上界**——你在 $\sqrt{2}$ 右边无论选多近的有理数，总能再挤进一个更小一点的有理数。完备性公理宣布：**在 $\mathbb{R}$ 里，这道裂缝被彻底封死了。**

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 实战中最常用的武器：上确界的 $\varepsilon$-刻画

直接用“对一切上界 $M$ 都有 $s \le M$”往往不好操作；分析学中真正高频使用的是下面这个等价刻画。

> [!abstract] 定理 1.3.3（上确界的 $\varepsilon$-刻画 / $\varepsilon$-Characterization of Supremum）
> 设 $s$ 是非空集合 $A \subseteq \mathbb{R}$ 的一个上界。那么 $s = \sup A$ **当且仅当**：
>
> $$
> \forall \varepsilon > 0, \quad \exists a \in A \text{ 使得 } s - \varepsilon < a \le s.
> $$

> [!tip] 草稿思维（Scratchwork）
> 怎么理解这句带着 $\varepsilon$ 的话？回到“挡板”的比喻：
> * “$s$ 是最小上界”等价于“任何比 $s$ 严格小的数，都**不再是** $A$ 的上界”。
> * 任何比 $s$ 严格小的数，都可以写成 $s - \varepsilon$（其中 $\varepsilon > 0$）。
> * “$s - \varepsilon$ 不是 $A$ 的上界”是什么意思？把“$\forall a \in A, \, a \le s - \varepsilon$”取否定，恰好就是“$\exists a \in A$ 使得 $a > s - \varepsilon$”！
> 一旦看透这层逻辑反转，证明几乎是自动写出来的。

> [!example]- 正式证明（点击展开自测）
> **（$\Rightarrow$ 必要性）** 假设 $s = \sup A$，任取 $\varepsilon > 0$。因为 $s - \varepsilon < s$，由 $s$ 是**最小**上界可知，$s - \varepsilon$ 不可能是 $A$ 的上界。因此必存在某个元素 $a \in A$ 使得 $a > s - \varepsilon$。又因 $s$ 是上界，自然有 $a \le s$，故 $s - \varepsilon < a \le s$。
>
> **（$\Leftarrow$ 充分性）** 已知 $s$ 是 $A$ 的上界，且满足上述 $\varepsilon$-性质。我们要证明 $s$ 小于等于 $A$ 的任何上界 $M$。
> 用反证法：假设存在一个上界 $M$ 满足 $M < s$。令 $\varepsilon = s - M > 0$。由已知条件，存在 $a \in A$ 使得
>
> $$
> a > s - \varepsilon = s - (s - M) = M,
> $$
>
> 这与“$M$ 是 $A$ 的上界”矛盾！因此必有 $s \le M$，故 $s = \sup A$。 $\blacksquare$

---

### 4.2 看似废话却必须证明的基石：阿基米德性质与有理数稠密性

> [!abstract] 定理 1.3.4（阿基米德性质与 $\mathbb{Q}$ 的稠密性 / Archimedean Property & Density of $\mathbb{Q}$）
> 1. **阿基米德性质（Archimedean Property）**：对任意实数 $x \in \mathbb{R}$，总存在自然数 $n \in \mathbb{N}$ 使得 $n > x$。（等价推论：对任意 $\varepsilon > 0$，总存在 $n \in \mathbb{N}$ 使得 $0 < \frac{1}{n} < \varepsilon$。）
> 2. **有理数的稠密性（Density of $\mathbb{Q}$ in $\mathbb{R}$）**：对任意两个实数 $a < b$，必存在有理数 $r \in \mathbb{Q}$ 使得 $a < r < b$。

> [!warning] 为什么“自然数集 $\mathbb{N}$ 无上界”不是废话？
> 在现代数理逻辑（非标准分析）里，存在满足全部有序域公理、但包含“无穷大元”的域——在那种域里，$\mathbb{N}$ 是有上界的！所以**自然数无上界并不是代数公理的推论，它恰恰是由实数完备性公理锁死的性质**。

> [!example]- 正式证明（点击展开自测）
> **证明（1）阿基米德性质**：
> 用反证法。假设 $\mathbb{N} = \{1, 2, 3, \dots\}$ 在 $\mathbb{R}$ 中有上界。因为 $\mathbb{N}$ 非空，由完备性公理，存在上确界 $\alpha = \sup \mathbb{N} \in \mathbb{R}$。
> 取 $\varepsilon = 1$，由定理 1.3.3（$\varepsilon$-刻画），必存在某个 $n \in \mathbb{N}$ 使得
>
> $$
> \alpha - 1 < n \implies \alpha < n + 1.
> $$
>
> 但 $n \in \mathbb{N}$ 意味着 $n + 1 \in \mathbb{N}$，这就与 $\alpha$ 是 $\mathbb{N}$ 的上界矛盾！因此 $\mathbb{N}$ 无上界，即对任意 $x \in \mathbb{R}$ 存在 $n \in \mathbb{N}$ 满足 $n > x$。取 $x = 1/\varepsilon$ 即得 $1/n < \varepsilon$。
>
> **证明（2）有理数稠密性**：
> 不妨设 $0 \le a < b$（若 $a < 0$，先平移加一个充分大的正整数即可）。
> 由于 $b - a > 0$，由阿基米德性质，存在 $n \in \mathbb{N}$ 使得 $\frac{1}{n} < b - a$，即 $na + 1 < nb$。
> 直观上，把区间 $(a, b)$ 放大 $n$ 倍后长度超过 $1$，里面必然落进至少一个整数 $m$！严谨地，取集合 $K = \{k \in \mathbb{N} : k > na\}$，由阿基米德性质 $K$ 非空；由自然数的良序性（Well-Ordering Principle），取 $K$ 的最小元素 $m$。
> 于是 $m > na$，且 $m - 1 \le na$（否则 $m - 1 \in K$，与最小性矛盾）。从而：
>
> $$
> na < m = (m - 1) + 1 \le na + 1 < nb \implies a < \frac{m}{n} < b.
> $$
>
> 令 $r = m/n \in \mathbb{Q}$ 即证毕。 $\blacksquare$

---

### 4.3 完备性的第一场硬仗：严格证明 $\sqrt{2}$ 存在于 $\mathbb{R}$ 中

古希腊人证明了 $\sqrt{2} \notin \mathbb{Q}$；现在我们用完备性公理亲手把 $\sqrt{2}$ 在 $\mathbb{R}$ 里“造”出来！这是整本《数学分析》里第一次真正展现分析学不等式放缩（Estimation）艺术的证明。

> [!abstract] 定理 1.3.5（$\sqrt{2}$ 的存在性）
> 存在唯一正实数 $\alpha \in \mathbb{R}$ 使得 $\alpha^2 = 2$。

> [!tip] 草稿思维（Scratchwork：人脑怎么想出那个神奇的 $\varepsilon$？）
> 思路非常自然：令集合 $S = \{ x \in \mathbb{R} : x > 0 \text{ 且 } x^2 < 2 \}$。
> $S$ 非空（$1 \in S$）且有上界（若 $x \ge 2$ 则 $x^2 \ge 4 > 2$，所以 $2$ 是上界）。由完备性公理，上确界 $\alpha = \sup S$ 必存在，且 $1 \le \alpha \le 2$。
>
> 我们要证明 $\alpha^2 = 2$，只需把 $\alpha^2 < 2$ 和 $\alpha^2 > 2$ 两种可能都反证毙掉：
> * **如果 $\alpha^2 < 2$**：我们要把 $\alpha$ 往右微调一点点变成 $\alpha + \varepsilon$，只要能保证 $(\alpha + \varepsilon)^2 < 2$，那么 $\alpha + \varepsilon \in S$，就打脸“$\alpha$ 是上界”了！
>   展开看看：
>
> $$
> (\alpha + \varepsilon)^2 = \alpha^2 + 2\alpha \varepsilon + \varepsilon^2.
> $$
>
>   为了让这项严格小于 $2$，我们需要 $2\alpha \varepsilon + \varepsilon^2 < 2 - \alpha^2$。讨厌的是既有一次项 $\varepsilon$ 又有二次项 $\varepsilon^2$！
>   **分析学经典招数**：先顺手规定 $0 < \varepsilon < 1$，这样 $\varepsilon^2 < \varepsilon$，于是
>
> $$
> 2\alpha \varepsilon + \varepsilon^2 < (2\alpha + 1)\varepsilon.
> $$
>
>   现在只要让 $(2\alpha + 1)\varepsilon < 2 - \alpha^2$，也就是取
>
> $$
> \varepsilon < \min\!\left(1, \, \frac{2 - \alpha^2}{2\alpha + 1}\right)
> $$
>
>   就稳赢了！（这就是教科书里那些“天外飞仙”式 $\min$ 表达式的真实出身！）
> * **如果 $\alpha^2 > 2$**：对称地，把 $\alpha$ 往左退一点点变成 $\alpha - \varepsilon$，只要保证 $(\alpha - \varepsilon)^2 > 2$，那么 $\alpha - \varepsilon$ 就会成为比 $\alpha$ 更小的上界，打脸“最小性”。
>   展开：$(\alpha - \varepsilon)^2 = \alpha^2 - 2\alpha\varepsilon + \varepsilon^2 > \alpha^2 - 2\alpha\varepsilon$（因为 $\varepsilon^2 > 0$ 直接白送！），所以只要 $2\alpha \varepsilon < \alpha^2 - 2$ 就够了！

> [!example]- 正式证明（点击展开自测）
> 令 $S = \{ x \in \mathbb{R} : x > 0, \; x^2 < 2 \}$。因为 $1 \in S$ 且任意 $x \in S$ 必满足 $x < 2$（否则 $x^2 \ge 4 > 2$），故 $S$ 非空有上界。由完备性公理，存在 $\alpha = \sup S \in \mathbb{R}$，且显然 $1 \le \alpha \le 2$。
>
> **情形 1：假设 $\alpha^2 < 2$。**
> 此时 $2 - \alpha^2 > 0$。由阿基米德性质，选取正数 $\varepsilon$ 满足
>
> $$
> 0 < \varepsilon < \min\!\left(1, \; \frac{2 - \alpha^2}{2\alpha + 1}\right).
> $$
>
> 因为 $0 < \varepsilon < 1$，有 $\varepsilon^2 < \varepsilon$，于是：
>
> $$
> (\alpha + \varepsilon)^2 = \alpha^2 + 2\alpha\varepsilon + \varepsilon^2 < \alpha^2 + (2\alpha + 1)\varepsilon < \alpha^2 + (2 - \alpha^2) = 2.
> $$
>
> 这说明 $\alpha + \varepsilon \in S$，与 $\alpha$ 是 $S$ 的上界矛盾！故 $\alpha^2 < 2$ 不成立。
>
> **情形 2：假设 $\alpha^2 > 2$。**
> 此时 $\alpha^2 - 2 > 0$。选取正数 $\varepsilon$ 满足
>
> $$
> 0 < \varepsilon < \min\!\left(\alpha, \; \frac{\alpha^2 - 2}{2\alpha}\right).
> $$
>
> 则 $\alpha - \varepsilon > 0$，且：
>
> $$
> (\alpha - \varepsilon)^2 = \alpha^2 - 2\alpha\varepsilon + \varepsilon^2 > \alpha^2 - 2\alpha\varepsilon > \alpha^2 - (\alpha^2 - 2) = 2.
> $$
>
> 于是对任意 $x \in S$，都有 $x^2 < 2 < (\alpha - \varepsilon)^2$；由于 $x > 0$ 且 $\alpha - \varepsilon > 0$，得 $x < \alpha - \varepsilon$。这意味着 $\alpha - \varepsilon$ 是 $S$ 的一个严格小于 $\alpha$ 的上界，与 $\alpha = \sup S$ 矛盾！故 $\alpha^2 > 2$ 不成立。
>
> 综合情形 1 与情形 2，必有 $\alpha^2 = 2$。唯一性显然：若 $\beta > 0$ 也满足 $\beta^2 = 2$，则 $(\alpha - \beta)(\alpha + \beta) = 0$，因 $\alpha + \beta > 0$ 故 $\alpha = \beta$。 $\blacksquare$

---

## 5. 现实应用与计算建模：计算机里的“离散裂缝”

你可能会问：*“现代工程师全靠计算机算浮点数，完备性公理这种纯理论，在现实计算里有什么用？”*

恰恰相反——**理解完备性，才能看透数值计算的底层边界**：

1. **二分法（Bisection Method）与优化收敛的合法性**：在工程里求解非线性方程 $f(x) = 0$ 或一维最优化时，二分法每步把区间砍半，产生一列不断收缩的闭区间 $[a_k, b_k]$。之所以 $a_k$ 与 $b_k$ 不会在最后“扑空”掉进裂缝，全靠实数完备性（以及它在第 2 章的等价化身——[[ma-ch02-s02-monotone-and-nested-intervals|闭区间套定理]]）。
2. **跨书桥梁——矩阵的“最大拉伸倍数”到底存不存在？**：在《线性代数》的 [[la-ch09-s01-svd-and-eckart-young|奇异值分解（SVD）]] 与《数学分析》的 [[ma-ch04-s03-continuous-functions-on-compact-sets|Weierstrass 极值定理]] 中，为什么任意矩阵在单位球面上的最大拉伸倍数（最大奇异值 $\sigma_1 = \max_{\|x\|_2 = 1}\|Ax\|_2$）一定存在且能取到？追根溯源，**确界存在性**正是第一块理论基石。
3. **IEEE-754 浮点数的“伪连续性”**：计算机里的 64 位浮点数（`float64`）只用 64 个比特表示数字，它甚至连 $\mathbb{Q}$ 都不如——它只是一个**有限离散集合 $\mathbb{F}$**！当二分法把区间缩到两个相邻浮点数之间时，就会撞上机器精度（Machine Epsilon）的硬墙，出现和有理数一样的“裂缝”。

### Python 实战：用二分法逼近 $\sup\{x : x^2 < 2\}$ 并亲眼看见 IEEE-754 的裂缝

下面这段轻量代码可以直接在 Mac 终端运行（需安装 `numpy` 和 `matplotlib`）：

```python
import numpy as np
import matplotlib.pyplot as plt

# 目标：用二分法构造性逼近 sup{x in R : x^2 < 2}
a, b = 1.0, 2.0
true_sqrt2 = np.sqrt(2.0)
errors = []

for k in range(1, 55):
    mid = (a + b) / 2.0
    errors.append(abs(mid - true_sqrt2))
    if mid * mid < 2.0:
        a = mid
    else:
        b = mid

print(f"54 次二分后：a = {a:.17f}")
print(f"             b = {b:.17f}")
print(f"区间宽度 b - a       = {b - a:.3e}")
print(f"float64 在 √2 处间距 = {np.spacing(true_sqrt2):.3e}")
print(f"a^2 - 2 = {a*a - 2.0:+.3e},  b^2 - 2 = {b*b - 2.0:+.3e}")
print(f"a 和 b 之间是否已无任何 float64？ {b == np.nextafter(a, np.inf)}")

# 绘制误差衰减曲线与机器精度硬墙
ks = np.arange(1, len(errors) + 1)
plt.figure(figsize=(7, 4))
plt.semilogy(ks, errors, "o-", markersize=3, label=r"实际误差 $|\mathrm{mid}_k - \sqrt{2}|$")
plt.semilogy(ks, 0.5 ** ks, "--", label=r"理论误差上界 $2^{-k}$")
plt.axhline(np.spacing(true_sqrt2), color="crimson", linestyle=":",
            label=r"IEEE-754 float64 间距 $\approx 2.22 \times 10^{-16}$")
plt.xlabel("迭代次数 k")
plt.ylabel("误差（对数坐标）")
plt.title("完备性理论收敛 vs 计算机浮点数离散极限")
plt.legend()
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
54 次二分后：a = 1.41421356237309492
             b = 1.41421356237309515
区间宽度 b - a       = 2.220e-16
float64 在 √2 处间距 = 2.220e-16
a^2 - 2 = -4.441e-16,  b^2 - 2 = +4.441e-16
a 和 b 之间是否已无任何 float64？ True
```
> [!note] 震撼的工程洞察
> 在实数 $\mathbb{R}$ 里，完备性保证存在唯一的精确解 $\sqrt{2}$；但在 64 位浮点数里，第 53 次迭代之后，$a$ 和 $b$ 已经是紧挨着的两个浮点数，`a^2 < 2 < b^2`，而两者之间**彻底没有任何浮点数存在**！这就是为什么数值算法必须设计合理的停机容差（如 `tol = 1e-12`），而不是傻等 `mid**2 == 2.0`。

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 举出一个非空有上界的实数集合 $A$，使得 $\sup A \notin A$；再举一个使得 $\sup A \in A$。
2. 设 $A = \{ (-1)^n \left(1 - \frac{1}{n}\right) : n \in \mathbb{N} \}$。求 $\sup A$ 和 $\inf A$，并用定理 1.3.3（$\varepsilon$-刻画）严格验证你的答案。

### B. 严格证明
3. **（和集的上确界）** 设 $A, B \subseteq \mathbb{R}$ 是非空有上界集合，定义 Minkowski 和集 $A + B = \{ a + b : a \in A, \, b \in B \}$。证明：

$$
\sup(A + B) = \sup A + \sup B.
$$
   > [!tip]- 思路提示
   > 分两步：（1）证明 $\sup A + \sup B$ 是 $A+B$ 的上界，得 $\sup(A+B) \le \sup A + \sup B$；（2）对任意 $\varepsilon > 0$，利用 $\varepsilon$-刻画在 $A$ 和 $B$ 里各找一个逼近到 $\varepsilon/2$ 以内的元素相加。
4. **（无理数的稠密性）** 借用定理 1.3.4（有理数稠密性）和 $\sqrt{2} \notin \mathbb{Q}$，证明任意两个不同实数 $a < b$ 之间必存在一个**无理数**。
   > [!tip]- 思路提示
   > 考虑把区间缩放到 $(a/\sqrt{2}, \, b/\sqrt{2})$，在里面挑一个非零有理数 $r$，再乘回 $\sqrt{2}$。
5. **（挑战题）** 模仿定理 1.3.5 的“草稿思维 + 放缩技巧”，利用完备性公理证明 $\sqrt[3]{2}$ 在 $\mathbb{R}$ 中存在。

### C. 计算建模实验
6. 修改上面的 Python 脚本，分别用单精度 `np.float32` 和双精度 `np.float64` 运行二分法逼近 $\sqrt{2}$。观察：（a）`float32` 在第几次迭代就撞上离散硬墙？（b）如果把停机条件错误地写成 `while a != b:`，在什么情况下程序会陷入死循环？（提示：检查 `(a + b) / 2.0` 在相邻两个浮点数上舍入后等于谁！）

---

## 下节预告

我们把“完备性”当成公理直接拿来用了，但严谨的数学家会追问：**凭什么相信满足完备性公理的有序域真的存在，不会自相矛盾？** 下一节 [[ma-ch01-s04-constructing-the-reals|第 1.4 节：实数的构造（Dedekind 分割与柯西等价类）]] 将亲手从有理数 $\mathbb{Q}$ 出发，把整个实数大厦一砖一瓦盖起来。
