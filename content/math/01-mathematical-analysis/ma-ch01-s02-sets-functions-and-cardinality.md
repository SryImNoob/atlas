---
title: "1.2 集合、映射与无穷基数"
book: mathematical-analysis
part: "Part I"
chapter: "01"
section: "02"
type: section
mastery: todo
aliases:
  - "Sets, Functions, and Cardinality"
  - "康托尔对角线法"
  - "Schröder-Bernstein Theorem"
prerequisites:
  - "[[ma-ch01-s01-why-calculus-needed-rigor]]"
bridges:
  - "[[ma-ch01-s03-completeness-and-supremum]]"
  - "[[ma-ch03-s04-connectedness-and-cantor-set]]"
  - "[[ma-ch04-s04-intermediate-value-and-monotonicity]]"
  - "[[ma-ch13-s01-why-riemann-fails]]"
  - "[[la-ch04-s01-linear-maps-kernel-and-image]]"
tags:
  - math/analysis
  - math/foundations
  - math/set-theory
  - math/cardinality
updated: 2026-12-10
---

# 第 1 章 第 2 节：集合、映射与康托尔的无穷阶梯（Sets, Functions, and Cardinality）

> [!quote] David Hilbert（1926，《论无穷》/ *Über das Unendliche*）
> “没有任何人能够把我们从康托尔为我们创造的乐园中驱逐出去。”

---

## 1. 历史与现实引子：康托尔 1874 年的惊雷、克罗内克的怒火与希尔伯特旅馆

1638 年，软禁中的**伽利略（Galileo Galilei）**在《关于两门新科学的对话》中抛出了一个令人头晕目眩的谜题：自然数集 $\{1, 2, 3, 4, \dots\}$ 里显然包含很多**不是**完全平方数的数（如 $2, 3, 5, 6, \dots$），但我们却能把每个自然数 $n$ 与它的平方 $n^2$ 完美地一一配对：

$$
1 \leftrightarrow 1, \quad 2 \leftrightarrow 4, \quad 3 \leftrightarrow 9, \quad 4 \leftrightarrow 16, \quad \dots
$$

“部分竟然和整体一样多！”伽利略被这个违背欧几里得公理的现象震住了，最终无奈地写下结论：“相等、大于、小于这些概念，只适用于有限，不适用于无穷。”

两百多年后，一位原本在研究**傅里叶级数唯一性**（参见 [[ma-ch01-s01-why-calculus-needed-rigor|第 1.1 节]]）的 29 岁德国数学家**格奥尔格·康托尔（Georg Cantor）**，却把伽利略避之不及的悖论变成了打开新大陆的钥匙。

1874 年，康托尔在《克雷勒杂志》（*Crelle's Journal*）上发表了一篇仅 5 页的划时代论文。他证明了两件震动整个数学界的事：
1. 看起来密密麻麻铺满数轴的有理数 $\mathbb{Q}$（甚至全体整系数多项式的根——代数数），居然可以与自然数 $\mathbb{N}$ 一一对应；
2. 而全体**实数 $\mathbb{R}$**，**绝对不可能**与自然数 $\mathbb{N}$ 一一对应！

这瞬间引发了数学史上最激烈的哲学战争。康托尔当年的老师、柏林学派权威**利奥波德·克罗内克（Leopold Kronecker）**信奉有限构造主义，留下一句名言：*“上帝创造了整数，其余一切都是人造的。”* 他痛斥康托尔的超限集合论是“数学的灾难”和“误导青年的科学骗局”，长期动用学术影响力打压康托尔的论文与晋升，直接加剧了康托尔晚年的精神崩溃。

但历史站在了康托尔一边。20 世纪最伟大的数学家之一**大卫·希尔伯特（David Hilbert）**高声捍卫康托尔的理论，并设计了著名的思想实验——**希尔伯特无穷旅馆（Hilbert's Hotel）**：
* 想象一座拥有**可数无穷多间客房**（编号 $1, 2, 3, \dots$）的旅馆，且**全部客满**。
* **来了 1 位新旅客**：经理让 $n$ 号房的客人搬去 $n+1$ 号房，$1$ 号房立刻空出！
* **来了可数无穷位新旅客**：经理让 $n$ 号房的客人搬去 $2n$ 号房，所有奇数房 $1, 3, 5, \dots$ 全部空出！
* **来了无穷辆大巴，每辆大巴上坐着无穷位旅客**：经理把老客人挪到质数 $2$ 的幂次房 $2^n$，第 $k$ 辆大巴的第 $m$ 位客人住进第 $k+1$ 个质数的幂次房 $p_{k+1}^m$——依然轻松住下！
* **但如果门外站着一排以“所有实数 $(0, 1)$”编号的旅客呢？** 康托尔证明：哪怕经理再神通广大，这座旅馆也**彻底无能为力**！

---

## 2. 背景补给站：集合运算、映射类型与等价关系

> [!info]- 背景补给（集合论通用语法）：并交补、单满双射、原像与等价关系
> 1. **集合运算与 De Morgan 律**：给定全集 $U$ 及其子集族 $\{A_\alpha\}_{\alpha \in I}$，补集记作 $A^c = U \setminus A$，笛卡尔积 $A \times B = \{(a, b) : a \in A, \, b \in B\}$，幂集 $\mathcal{P}(A) = \{E : E \subseteq A\}$（$A$ 的全体子集构成的集合）。对任意指标集 $I$（哪怕不可数！），恒有广义 **De Morgan 律**：
>
> $$
> \left(\bigcup_{\alpha \in I} A_\alpha\right)^c = \bigcap_{\alpha \in I} A_\alpha^c, \qquad \left(\bigcap_{\alpha \in I} A_\alpha\right)^c = \bigcup_{\alpha \in I} A_\alpha^c.
> $$
>
> 2. **映射（Function / Map）$f: A \to B$ 的三种基本性格**（在线代 [[la-ch04-s01-linear-maps-kernel-and-image|第 4.1 节]] 中同样是核心基石）：
>    * **单射（Injective / One-to-one）**：不同输入绝不撞车，即 $f(a_1) = f(a_2) \implies a_1 = a_2$。
>    * **满射（Surjective / Onto）**：靶集 $B$ 无一落空，即 $\forall b \in B, \, \exists a \in A$ 使得 $f(a) = b$。
>    * **双射（Bijective）**：既是单射又是满射。**核心等价性**：$f: A \to B$ 是双射 $\iff$ 存在唯一的**反函数（Inverse Function）** $f^{-1}: B \to A$ 满足 $f^{-1}(f(a)) = a$ 且 $f(f^{-1}(b)) = b$。
> 3. **像（Image）与原像（Preimage）的微妙差别**：对 $E \subseteq A, \, F \subseteq B$，定义 $f(E) = \{f(a) : a \in E\}$ 和 $f^{-1}(F) = \{a \in A : f(a) \in F\}$（注意原像记号 $f^{-1}(F)$ 不要求 $f$ 可逆！）。
>    * 原像极其“乖巧”：它完美保持一切并、交、补运算，例如 $f^{-1}(F_1 \cap F_2) = f^{-1}(F_1) \cap f^{-1}(F_2)$。
>    * 像却要小心：虽然 $f(E_1 \cup E_2) = f(E_1) \cup f(E_2)$，但一般只有 $f(E_1 \cap E_2) \subseteq f(E_1) \cap f(E_2)$（仅当 $f$ 是单射时等号恒成立）。
> 4. **等价关系（Equivalence Relation）**：集合 $X$ 上的二元关系 $\sim$ 若满足**自反性**（$x \sim x$）、**对称性**（$x \sim y \implies y \sim x$）与**传递性**（$x \sim y, y \sim z \implies x \sim z$），则称其为等价关系。它会将 $X$ 干净地划分为互不相交的**等价类（Equivalence Classes）**。下面定义的集合“等势关系”正是一个等价关系；而在 [[ma-ch01-s04-constructing-the-reals|第 1.4 节]] 中，我们还将用等价关系构造实数 $\mathbb{R}$。

---

## 3. 直觉与核心定义：用“一一对应”丈量无穷

怎么在不数数的情况下，判断剧院里的观众人数和座位数量一样多？只需让每位观众坐进一个座位：如果既没有两人挤一个座位（单射），也没有空座位（满射），那么观众和座位就一样多！

康托尔的天才在于把这一最原始的**一一配对（One-to-one Correspondence）**直觉，直接提升为比较任意集合（包括无穷集合）大小的严格标准。

> [!note] 定义 1.2.1（等势与基数比较 / Equinumerosity and Cardinality）
> 设 $A, B$ 为任意两个集合：
> 1. 若存在双射 $f: A \to B$，则称 $A$ 与 $B$ **等势（Equinumerous / Have the Same Cardinality）**，记作 $A \sim B$ 或 $|A| = |B|$。
> 2. 若存在单射 $f: A \to B$，则记作 $|A| \le |B|$（直观上：$B$ 的容量至少和 $A$ 一样大）。
> 3. 若 $|A| \le |B|$ 且 $A \not\sim B$（即存在从 $A$ 到 $B$ 的单射，但不存在双射），则记作 $|A| < |B|$（严格更小）。

> [!note] 定义 1.2.2（有限集、可数集与不可数集 / Finite, Countable, and Uncountable Sets）
> 约定自然数集 $\mathbb{N} = \{1, 2, 3, \dots\}$（需包含 $0$ 时记为 $\mathbb{N}_0 = \{0, 1, 2, \dots\}$）。
> 1. 若 $A = \emptyset$ 或存在 $n \in \mathbb{N}$ 使 $A \sim \{1, 2, \dots, n\}$，称 $A$ 为**有限集（Finite Set）**；否则称为**无限集（Infinite Set）**。
> 2. 若 $A \sim \mathbb{N}$，称 $A$ 为**可数无穷集（Countably Infinite / Denumerable）**，其基数记为 $\aleph_0$（阿列夫零，Aleph-null）。
> 3. 若 $A$ 是有限集或可数无穷集，统称 $A$ 为**至多可数集（Countable / At Most Countable）**；否则称 $A$ 为**不可数集（Uncountable Set）**。

> [!tip] 希尔伯特旅馆背后的数学真相
> 容易验证全体整数 $\mathbb{Z}$ 是可数无穷的：只需按“正负交替往外排”构造双射 $f: \mathbb{N} \to \mathbb{Z}$：
>
> $$
> f(n) = \begin{cases} \frac{n}{2}, & n \text{ 为偶数}, \\ -\frac{n - 1}{2}, & n \text{ 为奇数}, \end{cases} \quad \text{即 } 1 \mapsto 0, \; 2 \mapsto 1, \; 3 \mapsto -1, \; 4 \mapsto 2, \; 5 \mapsto -2, \dots
> $$
>
> 事实上，“**能与自己的某个真子集等势**”恰恰就是无穷集合与有限集合最本质的分水岭（戴德金无穷，Dedekind-Infinite）！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 密密麻麻的有理数，竟然和自然数一样多！

在数轴上，任意两个有理数之间都有无穷多个有理数（稠密性）；而自然数之间隔着宽度为 $1$ 的巨大空隙。直觉会大喊：“有理数肯定比自然数多得多！”但康托尔证明：你的直觉又错了一次。

先建立一个极为好用的基础工具：**任何自然数子集至多可数**（从而只要你能把集合 $A$ **单射**进 $\mathbb{N}$，就立刻证明了 $A$ 至多可数！）。

> [!abstract] 定理 1.2.3（$\mathbb{N} \times \mathbb{N}$ 与有理数集 $\mathbb{Q}$ 的可数性）
> 1. 若 $E \subseteq \mathbb{N}$ 是无限子集，则 $E \sim \mathbb{N}$。（推论：集合 $A$ 至多可数 $\iff$ 存在单射 $A \hookrightarrow \mathbb{N}$。）
> 2. 笛卡尔积 $\mathbb{N}_0 \times \mathbb{N}_0$ 是可数无穷的；特别地，**Cantor 配对函数**
>
> $$
> \pi(m, n) = \frac{(m + n)(m + n + 1)}{2} + n
> $$
>
>    构成 $\mathbb{N}_0 \times \mathbb{N}_0 \to \mathbb{N}_0$ 的显式双射。
> 3. **有理数集 $\mathbb{Q}$ 是可数无穷的**（$\mathbb{Q} \sim \mathbb{N}$）。更一般地，**可数个可数集合的并集仍然可数**。

> [!tip] 草稿思维（Scratchwork：两条路线看透 $\mathbb{Q}$ 的可数性）
> * **路线一（几何蛇形对角线 / Cantor 配对函数）**：把 $\mathbb{N}_0 \times \mathbb{N}_0$ 画成第一象限的二维网格点 $(m, n)$。千万不能一行一行扫（第一行就有无穷个，永远扫不到第二行！），而要**按斜对角线 $s = m + n = 0, 1, 2, 3, \dots$ 一层一层扫**！
>   * $s = 0$：$(0, 0)$（第 $0$ 号）
>   * $s = 1$：$(1, 0), (0, 1)$（第 $1, 2$ 号）
>   * $s = 2$：$(2, 0), (1, 1), (0, 2)$（第 $3, 4, 5$ 号）
>   在到达斜线 $m + n = s$ 之前，前面所有斜线总共已经排了 $1 + 2 + \cdots + s = \frac{s(s+1)}{2}$ 个点；在这条斜线上按 $n = 0, 1, \dots, s$ 依次递增，正好就给出了显式双射公式 $\pi(m, n) = \frac{s(s+1)}{2} + n$！
> * **路线二（质因数分解“秒杀单射法”）**：为了证明 $\mathbb{Q}$ 可数，我们甚至不必费劲去手工剔除 $\frac{1}{2} = \frac{2}{4} = \frac{3}{6}$ 的重复分数！把每个有理数唯一写成最简形式：
>   * 正有理数 $r = p/q$（$p, q \in \mathbb{N}$ 互质）$\mapsto 2^p 3^q \in \mathbb{N}$；
>   * 零 $0 \mapsto 1$；
>   * 负有理数 $-p/q$（$p, q \in \mathbb{N}$ 互质）$\mapsto 2^p 3^q 5 \in \mathbb{N}$。
>   由算术基本定理（质因数分解唯一性），这是一个把整个 $\mathbb{Q}$ 塞进 $\mathbb{N}$ 的**严格单射**！由于 $\mathbb{Q}$ 显然包含 $\mathbb{N}$ 因而无限，由结论（1）立刻得到 $\mathbb{Q} \sim \mathbb{N}$！清爽得令人拍案叫绝！

> [!example]- 正式证明（点击展开自测）
> **证明（1）**：设 $E \subseteq \mathbb{N}$ 为无限集。利用自然数的良序性（非空自然数子集必有最小元），递归定义映射 $f: \mathbb{N} \to E$：
> * 令 $f(1) = \min E$；
> * 已知 $f(1), \dots, f(k)$ 后，因 $E$ 无限，差集 $E \setminus \{f(1), \dots, f(k)\}$ 非空，令 $f(k+1) = \min\bigl(E \setminus \{f(1), \dots, f(k)\}\bigr)$。
>
> 显然 $f(1) < f(2) < f(3) < \cdots$ 严格递增，故 $f$ 是单射。下证满射：任取 $x \in E$，小于 $x$ 的自然数至多有 $x - 1$ 个，因 $f$ 严格递增，易由归纳法得 $f(k) \ge k$，故 $f(x+1) \ge x + 1 > x$。若 $x$ 从未被选为某次最小值，则 $x$ 会留在每次剩余集合中，迫使 $f(x+1) \le x$，矛盾！故 $f$ 是双射，$E \sim \mathbb{N}$。若存在单射 $g: A \to \mathbb{N}$，则 $A \sim g(A) \subseteq \mathbb{N}$，故 $A$ 要么有限，要么与 $\mathbb{N}$ 等势。
>
> **证明（2）**：令 $s = m + n$，$\pi(m, n) = T_s + n$，其中三角形数 $T_s = \frac{s(s+1)}{2}$。
> 注意 $T_{s+1} = T_s + s + 1$，故对固定的 $s$，当 $n$ 遍历 $\{0, 1, \dots, s\}$ 时，$\pi(m, n)$ 精确遍历整数区间 $[T_s, T_{s+1} - 1]$。不同 $s$ 对应的区间 $[T_s, T_{s+1} - 1]$ 互不相交且无裂缝地拼接成整个 $\mathbb{N}_0$：
> * **满射性**：对任意 $z \in \mathbb{N}_0$，取最大的非负整数 $s$ 使 $T_s \le z$（存在且唯一，因为 $T_s$ 严格递增趋于 $\infty$），则 $0 \le z - T_s < T_{s+1} - T_s = s + 1$，令 $n = z - T_s$、$m = s - n \ge 0$，即有 $\pi(m, n) = z$。
> * **单射性**：若 $\pi(m_1, n_1) = \pi(m_2, n_2) = z$，由区间不交性知必有 $s_1 = s_2$，进而 $n_1 = z - T_{s_1} = n_2$，故 $m_1 = s_1 - n_1 = m_2$。因此 $\pi$ 为双射。
>
> **证明（3）**：定义映射 $\phi: \mathbb{Q} \to \mathbb{N}$：令 $\phi(0) = 1$；对任意非零有理数 $r$，唯一表示为最简分数 $r = \pm \frac{p}{q}$（$p, q \in \mathbb{N}, \, \gcd(p, q) = 1$），规定
>
> $$
> \phi\!\left(+\frac{p}{q}\right) = 2^p 3^q, \qquad \phi\!\left(-\frac{p}{q}\right) = 2^p 3^q \cdot 5.
> $$
>
> 由正整数质因数分解的唯一性，$2, 3, 5$ 的指数唯一确定符号与 $(p, q)$，故 $\phi$ 是单射。因为 $\mathbb{N} \subseteq \mathbb{Q}$ 故 $\mathbb{Q}$ 无限，由（1）立得 $\mathbb{Q} \sim \mathbb{N}$。
>
> 最后，对可数个至多可数集 $\{A_k\}_{k \in \mathbb{N}}$，为每个 $A_k$ 选定单射 $g_k: A_k \to \mathbb{N}$。对 $x \in \bigcup_{k=1}^{\infty} A_k$，记 $k(x) = \min\{k \in \mathbb{N} : x \in A_k\}$，定义 $x \mapsto \pi\bigl(k(x) - 1, \, g_{k(x)}(x) - 1\bigr) + 1 \in \mathbb{N}$，容易验证它是单射，故 $\bigcup_{k=1}^{\infty} A_k$ 至多可数。 $\blacksquare$

---

### 4.2 康托尔对角线法：实数 $\mathbb{R}$ 严格多于自然数！

既然 $\mathbb{Z}$ 和 $\mathbb{Q}$ 都被收编进了 $\aleph_0$，是不是世界上所有的无穷集都是一样大的？1891 年，康托尔给出了数学史上最简洁、最具杀伤力的证明之一——**对角线论证（Diagonal Argument）**。

> [!abstract] 定理 1.2.4（$\mathbb{R}$ 的不可数性 / Uncountability of $\mathbb{R}$）
> 开区间 $(0, 1)$ 是不可数集合。从而实数集 $\mathbb{R}$ 不可数，且 $|\mathbb{N}| < |\mathbb{R}|$。

> [!tip] 草稿思维（Scratchwork：揪出教科书最常忽略的“$0.999\dots$ 陷阱”！）
> 反证法思路无比大胆：假设你宣称自己已经把 $(0, 1)$ 里的所有实数一个不漏地排成了一张无穷清单 $x_1, x_2, x_3, \dots$，并展开成十进制小数：
>
> $$
> \begin{aligned} x_1 &= 0.\mathbf{d_{11}} d_{12} d_{13} d_{14} \dots \\ x_2 &= 0.d_{21} \mathbf{d_{22}} d_{23} d_{24} \dots \\ x_3 &= 0.d_{31} d_{32} \mathbf{d_{33}} d_{34} \dots \\ &\;\;\vdots \end{aligned}
> $$
>
> 我们想要当场造出一个新实数 $y = 0.b_1 b_2 b_3 \dots \in (0, 1)$，让它在第 $n$ 位小数上故意跟第 $n$ 个数 $x_n$ 唱反调（$b_n \neq d_{nn}$）。这样 $y$ 跟清单里的每一个 $x_n$ 都至少在第 $n$ 位上不同，岂不就打脸“清单包罗万象”了吗？
>
> **等等！严谨的分析学家必须立刻拉响警报！**
> 两个**外观不同的小数展开**，有没有可能代表**同一个实数**？**有！** 例如：
>
> $$
> 0.500000\dots = 0.499999\dots
> $$
>
> 如果你随便把对角线数字加 $1$（比如 $8 \to 9$，或 $9 \to 0$），万一你造出的 $y$ 刚好是 $0.499999\dots$，而清单里恰好早就列着 $0.500000\dots$，那“数字位不同”就**推不出“实数不同”**，证明就会出现致命漏洞！
>
> **一招封喉的完美修补**：
> 只要强制规定我们构造的新数 $y$ 的每一位数字**只从 $\{3, 7\}$ 中挑选**（绝对不出现 $0$ 和 $9$！）：
>
> $$
> b_n = \begin{cases} 7, & \text{若 } d_{nn} = 3, \\ 3, & \text{若 } d_{nn} \neq 3. \end{cases}
> $$
>
> 既然 $y$ 既不以无限个 $0$ 结尾，也不以无限个 $9$ 结尾，它的十进制表示就是**绝对唯一**的！而且 $y$ 显然落在 $(0.3, 0.8) \subset (0, 1)$ 里。这样 $y$ 绝无可能与任何 $x_n$ 撞车！

> [!example]- 正式证明（点击展开自测）
> 用反证法。假设开区间 $(0, 1)$ 是可数的（显然 $(0, 1)$ 无限，故若可数必存在满射 $n \mapsto x_n$ 将 $\mathbb{N}$ 映到 $(0, 1)$）。
>
> 对每个 $n \in \mathbb{N}$，为 $x_n \in (0, 1)$ 选定一个十进制小数展开（若有双表示，任选其一，例如选不含无限循环 $9$ 的展开）：
>
> $$
> x_n = 0.d_{n1} d_{n2} d_{n3} \dots, \qquad d_{nk} \in \{0, 1, \dots, 9\}.
> $$
>
> 现在按如下规则构造序列 $(b_n)_{n=1}^{\infty}$：
>
> $$
> b_n = \begin{cases} 7, & \text{若 } d_{nn} = 3, \\ 3, & \text{若 } d_{nn} \neq 3, \end{cases}
> $$
>
> 并定义实数 $y = \sum_{n=1}^{\infty} \frac{b_n}{10^n} = 0.b_1 b_2 b_3 \dots$（该正项级数每项被 $\frac{7}{10^n}$ 控制，且 $0.3 < y < 0.8$，故 $y \in (0, 1)$；严格收敛性将在第 2 章由单调有界定理保证）。
>
> 宣称对一切 $n \in \mathbb{N}$，均有 $y \neq x_n$。事实上，两个实数 $u = 0.u_1 u_2 \dots$ 与 $v = 0.v_1 v_2 \dots$ 具有不同十进制展开却数值相等，**当且仅当**其中一个在某位之后全为 $0$、另一个在同一位之后全为 $9$（这是因为如果首次出现差异的第 $k$ 位满足 $|u_k - v_k| \ge 2$，或虽差 $1$ 但后续位不构成 $000\dots$ 与 $999\dots$ 的极端组合，则 $|u - v| > 0$）。由于 $b_k \in \{3, 7\}$ 对一切 $k$ 成立，$y$ 既不以无限个 $0$ 结尾也不以无限个 $9$ 结尾，因此 $y$ 的十进制展开唯一。
>
> 然而，对任意 $n \in \mathbb{N}$，第 $n$ 位上必有 $b_n \neq d_{nn}$，故 $y$ 与 $x_n$ 的展开不同，从而 $y \neq x_n$。这与列表 $\{x_n\}_{n \in \mathbb{N}}$ 包含全部 $(0, 1)$ 矛盾！
>
> 因此 $(0, 1)$ 不可数。又因 $(0, 1) \subseteq \mathbb{R}$，若 $\mathbb{R}$ 可数则其子集 $(0, 1)$ 也必至多可数，矛盾！故 $\mathbb{R}$ 不可数。显然恒等嵌入 $\mathbb{N} \hookrightarrow \mathbb{R}$ 是单射，故 $|\mathbb{N}| < |\mathbb{R}|$。 $\blacksquare$

---

### 4.3 康托尔幂集定理：无穷之上，还有永无止境的更高无穷！

难道宇宙中只有“可数（$\mathbb{N}$）”和“连续统（$\mathbb{R}$）”这两种无穷吗？康托尔用一条极其抽象却仅有 5 行的定理证明：**不存在“最大的无穷”！**

> [!abstract] 定理 1.2.5（康托尔幂集定理 / Cantor's Power Set Theorem）
> 对**任意**集合 $A$（有限或无限），恒有严格不等式
>
> $$
> |A| < |\mathcal{P}(A)|.
> $$
>
> 也就是说，永远不存在从 $A$ 到其幂集 $\mathcal{P}(A)$ 的满射。

> [!tip] 草稿思维（Scratchwork：把对角线“提纯”成罗素式的自指构造）
> * $|A| \le |\mathcal{P}(A)|$ 几乎白送：把每个元素 $a \in A$ 映到单元素子集 $\{a\} \in \mathcal{P}(A)$，显然是单射！
> * 怎么证明不存在满射 $f: A \to \mathcal{P}(A)$？设想 $f$ 给每个成员 $a \in A$ 分配了一个“俱乐部名单” $f(a) \subseteq A$。那么成员 $a$ 只有两种可能：要么 $a$ 在自己分到的名单里（$a \in f(a)$），要么不在（$a \notin f(a)$）。
> * 现在把所有**不在自己名单里**的“叛逆者”聚在一起，组建一个新集合：
>
> $$
> B := \{ a \in A : a \notin f(a) \} \in \mathcal{P}(A).
> $$
>
> * 如果 $f$ 是满射，就必须有某个 $a_0 \in A$ 对应这份“叛逆者名单”，即 $f(a_0) = B$。此时只需问一句灵魂拷问：**$a_0$ 到底属不属于 $B$？** 无论答“是”还是“否”，立刻自相矛盾！
> * 仔细看，这正是前面小数对角线法的终极抽象版！由此我们得到了永无尽头的**康托尔无穷阶梯（Cantor's Hierarchy of Infinities）**：
>
> $$
> |\mathbb{N}| < |\mathcal{P}(\mathbb{N})| < |\mathcal{P}(\mathcal{P}(\mathbb{N}))| < |\mathcal{P}(\mathcal{P}(\mathcal{P}(\mathbb{N})))| < \cdots
> $$

> [!example]- 正式证明（点击展开自测）
> 首先，映射 $\iota: A \to \mathcal{P}(A), \; a \mapsto \{a\}$ 显然是单射（因为 $\{a_1\} = \{a_2\} \implies a_1 = a_2$），故 $|A| \le |\mathcal{P}(A)|$。
>
> 其次，任取一个映射 $f: A \to \mathcal{P}(A)$，我们证明 $f$ 绝不是满射。构造 $A$ 的子集
>
> $$
> B = \{ a \in A : a \notin f(a) \}.
> $$
>
> 显然 $B \in \mathcal{P}(A)$。反设存在 $a_0 \in A$ 使得 $f(a_0) = B$，考察逻辑命题 $a_0 \in B$：
> * 若 $a_0 \in B$，按 $B$ 的定义有 $a_0 \notin f(a_0) = B$，矛盾；
> * 若 $a_0 \notin B$，则 $a_0 \notin f(a_0)$，按 $B$ 的定义反推得 $a_0 \in B$，矛盾！
>
> 两种情况皆矛盾，故不存在 $a_0 \in A$ 使 $f(a_0) = B$，即 $f$ 不是满射，从而不可能存在 $A$ 到 $\mathcal{P}(A)$ 的双射。故 $|A| < |\mathcal{P}(A)|$。 $\blacksquare$

---

### 4.4 比较无穷的终极神器：Schröder-Bernstein 定理

在实际证明中，要直接手搓两个复杂集合之间的双射往往极难（例如证明 $[0, 1] \sim (0, 1)$，或者证明 $\mathbb{R} \sim \mathcal{P}(\mathbb{N})$）；但要分别找一个单射 $A \hookrightarrow B$ 和 $B \hookrightarrow A$ 却往往轻而易举！

对于有限数，$a \le b$ 且 $b \le a$ 当然推出 $a = b$。但对无穷集合，**两个方向各有一个单射，真能自动拼出一个双射吗？** 答案是肯定的——这就是集合论中无比优美的 **Schröder-Bernstein 定理**。

> [!abstract] 定理 1.2.6（施罗德-伯恩斯坦定理 / Schröder-Bernstein Theorem）
> 设 $A, B$ 是任意集合。如果存在单射 $f: A \to B$ 和单射 $g: B \to A$，则必存在**双射** $h: A \to B$（即 $|A| \le |B|$ 且 $|B| \le |A| \implies |A| = |B|$）。

> [!tip] 草稿思维（Scratchwork：一场跨越两个集合的“族谱寻根”！）
> 我们手头有两支单向箭头：$A \xrightarrow{\;f\;} B$ 和 $B \xrightarrow{\;g\;} A$。如果直接选 $h = f$，可能漏掉 $B$ 中某些点；如果选 $h = g^{-1}$，在 $A \setminus g(B)$ 上又没有定义！**能不能把 $A$ 切成两块，一块走 $f$，另一块走 $g^{-1}$，刚好严丝合缝？**
>
> 顺着 $g^{-1}$ 和 $f^{-1}$ 往回给每个点**追查族谱**：
> 从任意 $a \in A$ 出发，只要它在 $g(B)$ 中，就有唯一“父亲” $g^{-1}(a) \in B$；只要父亲在 $f(A)$ 中，就有唯一“祖父” $f^{-1}(g^{-1}(a)) \in A$……如此反复回溯，每个点 $a \in A$ 的祖先链只有三种结局：
> 1. **根在 $A$（$A$-起源）**：回溯在 $A$ 的“孤儿区” $C_0 := A \setminus g(B)$ 处戛然而止！这类点绝不能走 $g^{-1}$（根节点根本没有 $g^{-1}$！），所以整条链上的点**必须全部顺着走 $f$**！
> 2. **根在 $B$（$B$-起源）**：回溯在 $B$ 的“孤儿区” $B \setminus f(A)$ 处戛然而止！为了照顾 $B$ 里的这个孤儿，链上所有 $A$ 中的点**必须逆着走 $g^{-1}$**！
> 3. **永无止境（闭环或无穷回溯链）**：既不靠 $A$ 孤儿也不靠 $B$ 孤儿，整条链走 $f$ 或走 $g^{-1}$ 都可以完美配对！
>
> **奇迹发生了**：为了写出滴水不漏、完全不需要费力讨论“无限链”的形式化证明，我们只需把 **第 1 类（$A$-起源的所有后代）** 精确写成一个简单的并集：
>
> $$
> C_0 = A \setminus g(B), \qquad C_{n+1} = g\bigl(f(C_n)\bigr), \qquad C = \bigcup_{n=0}^{\infty} C_n.
> $$
>
> 然后令 $C$ 里的点全走 $f$，$A \setminus C$ 里的点（涵盖了 $B$-起源和所有无穷链！）全走 $g^{-1}$！马上检验，双射性质如同齿轮咬合般严丝合缝！

> [!example]- 正式证明（点击展开自测）
> 递归定义 $A$ 的一列子集：
>
> $$
> C_0 = A \setminus g(B), \qquad C_{n+1} = g\bigl(f(C_n)\bigr) \quad (n = 0, 1, 2, \dots),
> $$
>
> 并令 $C = \bigcup_{n=0}^{\infty} C_n \subseteq A$。
>
> 定义映射 $h: A \to B$ 为：
>
> $$
> h(a) = \begin{cases} f(a), & \text{若 } a \in C, \\ g^{-1}(a), & \text{若 } a \in A \setminus C. \end{cases}
> $$
>
> **第 1 步（良定义性）**：若 $a \in A \setminus C$，则特别有 $a \notin C_0 = A \setminus g(B)$，因此 $a \in g(B)$。又因 $g: B \to A$ 是单射，存在唯一的 $b \in B$ 使得 $g(b) = a$，即 $g^{-1}(a)$ 良定义。
>
> **第 2 步（单射性）**：设 $a_1, a_2 \in A$ 且 $h(a_1) = h(a_2)$。
> * 若 $a_1, a_2 \in C$，则 $f(a_1) = f(a_2)$，由 $f$ 单射得 $a_1 = a_2$；
> * 若 $a_1, a_2 \notin C$，则 $g^{-1}(a_1) = g^{-1}(a_2)$，两边作用 $g$ 得 $a_1 = a_2$；
> * 若其中一个在 $C$ 中、另一个不在 $C$ 中（不妨设 $a_1 \in C, \, a_2 \notin C$），则 $f(a_1) = g^{-1}(a_2)$，两边作用 $g$ 得 $a_2 = g(f(a_1))$。因 $a_1 \in C$，必存在某个 $k \ge 0$ 使得 $a_1 \in C_k$，从而
>
> $$
> a_2 = g\bigl(f(a_1)\bigr) \in g\bigl(f(C_k)\bigr) = C_{k+1} \subseteq C,
> $$
>
>   与 $a_2 \notin C$ 矛盾！故混合情形不可能发生。由此 $h$ 是单射。
>
> **第 3 步（满射性）**：任取 $b \in B$，考察元素 $a = g(b) \in A$。
> * **情形 1**：若 $a \notin C$，则按定义有 $h(a) = g^{-1}(a) = g^{-1}(g(b)) = b$，找到原像 $a$。
> * **情形 2**：若 $a \in C$，由于 $a = g(b) \in g(B)$，故 $a \notin C_0 = A \setminus g(B)$。于是必存在某个 $k \ge 0$ 使得 $a \in C_{k+1} = g(f(C_k))$，即存在 $a' \in C_k \subseteq C$ 使得 $g(f(a')) = a = g(b)$。由 $g$ 的单射性得 $f(a') = b$。因为 $a' \in C$，按定义有 $h(a') = f(a') = b$，找到原像 $a'$！
>
> 综上，$h: A \to B$ 既是单射又是满射，为双射。 $\blacksquare$

> [!tip] 立即体验 Schröder-Bernstein 的威力：秒杀 $|\mathbb{R}| = |\mathcal{P}(\mathbb{N})|$
> 我们用两行就能证明实数集与自然数幂集等势（即连续统基数 $\mathfrak{c} = 2^{\aleph_0}$）：
> 1. 构造单射 $\mathcal{P}(\mathbb{N}) \hookrightarrow (0, 1)$：对任意子集 $S \subseteq \mathbb{N}$，映到十进制小数 $0.a_1 a_2 a_3 \dots$，其中 $n \in S$ 时取 $a_n = 7$，否则取 $a_n = 3$（避 $0$ 避 $9$ 保证绝对单射！）。
> 2. 构造单射 $(0, 1) \hookrightarrow \mathcal{P}(\mathbb{Q}) \sim \mathcal{P}(\mathbb{N})$：对任意实数 $x \in (0, 1)$，映到比它小的有理数集合 $\{q \in \mathbb{Q} : q < x\}$（由 [[ma-ch01-s03-completeness-and-supremum|第 1.3 节有理数稠密性]]，不同实数对应不同有理数子集，故单射！）。
>
> 由 Schröder-Bernstein 定理，立刻得 $(0, 1) \sim \mathcal{P}(\mathbb{N})$；而 $x \mapsto \frac{1}{\pi}\arctan x + \frac{1}{2}$ 给出 $\mathbb{R} \sim (0, 1)$，故 $|\mathbb{R}| = |\mathcal{P}(\mathbb{N})| = 2^{\aleph_0}$！

---

## 5. 现实应用与计算建模：直通图灵不可计算性

康托尔的无穷阶梯绝不是象牙塔里的哲学游戏——它在 60 年后直接催生了现代计算机科学的理论地基！

1936 年，**艾伦·图灵（Alan Turing）**在定义通用计算机（图灵机）时，直接把康托尔的基数论证搬进了计算世界，得到了一个令人震撼的结论：

> [!warning] 计算理论的基数悬崖：为什么几乎所有实数与数学问题都“不可计算”？
> 1. **全宇宙所有可能写出的程序只有可数个（$\aleph_0$）**：无论你用 Python、C++ 还是图灵机，任何合法程序本质上都是一段**有限长度**的字符串（字母表有限，例如 ASCII 的 128 个字符）。长度为 $k$ 的字符串至多 $128^k$ 个（有限集）；所有有限长度字符串的并集是**可数个有限集之并**，由定理 1.2.3 可知，全体可能程序的集合**至多可数**！
> 2. **可计算实数（Computable Reals）只有可数个**：我们能写程序计算到任意精度的数（$\sqrt{2}, \pi, e$、一切代数数、甚至所有有明确算法定义的常数），每个至少对应一段有限程序，因此总数只有 $\aleph_0$。
> 3. **但全体实数有 $2^{\aleph_0}$ 个，全体判定问题（函数 $\mathbb{N} \to \{0, 1\}$，即 $\mathcal{P}(\mathbb{N})$）也有 $2^{\aleph_0}$ 个！**
>
> 结论震耳欲聋：**在实数轴上随机扎一针，扎中一个人类永远无法用任何有限算法计算、甚至连有限段中文或公式都描述不出来的“不可计算实数”的概率是 100%！** 更进一步，图灵证明著名的**停机问题（Halting Problem）**不可判定，其核心逻辑正是把康托尔的对角线翻转施加在“所有程序列表”之上！

### Python 实战：Cantor 配对函数、Calkin-Wilf 有理数无重复枚举与对角线构造器

下面这段 Python 代码用精确整数和 `fractions.Fraction` 亲手实现本节三大构造（需安装 `numpy` 与 `matplotlib`）：
1. **Cantor 配对函数** $\pi(m, n)$ 及其基于 `math.isqrt` 的精确逆映射；
2. **Calkin-Wilf 序列**（无需剔除约分重复项，直接给出 $\mathbb{N} \leftrightarrow \mathbb{Q}^+$ 的无重复显式双射，算出祖冲之密率 $355/113$ 在全宇宙有理数里的精确编号！）；
3. **康托尔对角线反例构造器**（展示避 $0$ 避 $9$ 翻转法生成逃逸小数）。

```python
import math
from fractions import Fraction
import numpy as np
import matplotlib.pyplot as plt

# ==========================================
# 实验 1：Cantor 配对函数 π: N₀ × N₀ -> N₀ 及其精确整数逆映射
# ==========================================
def cantor_pair(m: int, n: int) -> int:
    s = m + n
    return s * (s + 1) // 2 + n

def cantor_unpair(z: int) -> tuple[int, int]:
    # 用整数平方根 isqrt 避免大整数下的浮点舍入误差
    w = (math.isqrt(8 * z + 1) - 1) // 2
    t = w * (w + 1) // 2
    n = z - t
    m = w - n
    return m, n

# 验证前 10,000 个自然数的双射往返零误差
all_ok = all(cantor_pair(*cantor_unpair(z)) == z for z in range(10000))
print("=== 实验 1：Cantor 配对函数双射验证 ===")
print("前 10,000 个索引往返完全一致？", all_ok)
print("前 10 项映射 z -> (m, n)：", [cantor_unpair(z) for z in range(10)])

# ==========================================
# 实验 2：Calkin-Wilf 序列（正有理数 Q⁺ 的无重复显式双射！）
# 递推公式：q_{n+1} = 1 / (2 * floor(q_n) - q_n + 1), q_1 = 1
# ==========================================
def calkin_wilf_list(count: int) -> list[Fraction]:
    seq = [Fraction(1, 1)]
    for _ in range(count - 1):
        q = seq[-1]
        seq.append(Fraction(1, 2 * (q.numerator // q.denominator) - q + 1))
    return seq

def calkin_wilf_index(p: int, q: int) -> int:
    """给定互质正整数 p, q，反向追踪 Calkin-Wilf 树得到精确索引 n (从 1 开始)"""
    bits = []
    while not (p == 1 and q == 1):
        if p < q:          # 来自左子节点 p / (p + q)
            bits.append("0")
            q -= p
        else:              # 来自右子节点 (p + q) / q
            bits.append("1")
            p -= q
    bits.append("1")       # 根节点 1/1 对应最高位 1
    return int("".join(reversed(bits)), 2)

cw520 = calkin_wilf_list(520)
print("\n=== 实验 2：Calkin-Wilf 正有理数无重复枚举 ===")
print("前 15 个正有理数：", ", ".join(f"{r.numerator}/{r.denominator}" for r in cw520[:15]))
for p, q in [(3, 2), (22, 7), (355, 113)]:
    idx = calkin_wilf_index(p, q)
    print(f"最简分数 {p}/{q} 在 Q⁺ 枚举中的精确编号 n = {idx}")
print(f"反向校验：序列第 519 项确实等于 22/7？ {cw520[518] == Fraction(22, 7)}")

# ==========================================
# 实验 3：康托尔对角线反例构造器（避 0 避 9 翻转规则）
# ==========================================
def decimal_digits(frac: Fraction, k: int) -> list[int]:
    """精确提取真分数 frac in (0, 1) 的前 k 位十进制小数（无浮点误差）"""
    digits = []
    rem = frac.numerator % frac.denominator
    for _ in range(k):
        rem *= 10
        digits.append(rem // frac.denominator)
        rem %= frac.denominator
    return digits

# 取前 8 个落在 (0, 1) 内的 Calkin-Wilf 有理数构造 8x8 小数矩阵
sample_q = [r for r in calkin_wilf_list(30) if r < 1][:8]
K = len(sample_q)
table = [decimal_digits(r, K) for r in sample_q]
diag_orig = [table[i][i] for i in range(K)]
# 避开 0 和 9，消除无限循环 9 的十进制歧义
diag_new = [7 if d == 3 else 3 for d in diag_orig]

print("\n=== 实验 3：康托尔对角线反例构造器 ===")
for i, (r, digs) in enumerate(zip(sample_q, table)):
    s = "".join(f"[{d}]" if j == i else f" {d} " for j, d in enumerate(digs))
    print(f"r_{i+1} = {str(r):>4s} = 0.{s}...")
print(f"提取对角线数字：{''.join(map(str, diag_orig))}")
print(f"翻转后逃逸小数：0.{''.join(map(str, diag_new))}...  (与列表每一项至少差 1 位！)")

# 可视化：左图 Cantor 配对蛇形路径，右图对角线翻转矩阵
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))

pts = [cantor_unpair(z) for z in range(28)]
xs, ys = zip(*pts)
axes[0].plot(xs, ys, "-o", markersize=5, color="steelblue")
for z, (px, py) in enumerate(pts[:15]):
    axes[0].text(px + 0.12, py + 0.12, str(z), fontsize=8)
axes[0].set_title(r"Cantor 配对函数 $\pi(m, n)$ 枚举路径")
axes[0].set_xlabel("m")
axes[0].set_ylabel("n")
axes[0].grid(alpha=0.3)

mat = np.array(table)
im = axes[1].imshow(mat, cmap="Blues", vmin=0, vmax=9, alpha=0.55)
for i in range(K):
    for j in range(K):
        color = "crimson" if i == j else "black"
        weight = "bold" if i == j else "normal"
        axes[1].text(j, i, str(mat[i, j]), ha="center", va="center",
                     color=color, fontweight=weight, fontsize=10)
axes[1].set_title("对角线矩阵（红字被翻转为 " + "".join(map(str, diag_new)) + "）")
axes[1].set_xlabel("小数位次 j")
axes[1].set_ylabel("枚举编号 i")

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 实验 1：Cantor 配对函数双射验证 ===
前 10,000 个索引往返完全一致？ True
前 10 项映射 z -> (m, n)： [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]

=== 实验 2：Calkin-Wilf 正有理数无重复枚举 ===
前 15 个正有理数： 1/1, 1/2, 2/1, 1/3, 3/2, 2/3, 3/1, 1/4, 4/3, 3/5, 5/2, 2/5, 5/3, 3/4, 4/1
最简分数 3/2 在 Q⁺ 枚举中的精确编号 n = 5
最简分数 22/7 在 Q⁺ 枚举中的精确编号 n = 519
最简分数 355/113 在 Q⁺ 枚举中的精确编号 n = 67107847
反向校验：序列第 519 项确实等于 22/7？ True

=== 实验 3：康托尔对角线反例构造器 ===
r_1 =  1/2 = 0.[5] 0  0  0  0  0  0  0 ...
r_2 =  1/3 = 0. 3 [3] 3  3  3  3  3  3 ...
r_3 =  2/3 = 0. 6  6 [6] 6  6  6  6  6 ...
r_4 =  1/4 = 0. 2  5  0 [0] 0  0  0  0 ...
r_5 =  3/5 = 0. 6  0  0  0 [0] 0  0  0 ...
r_6 =  2/5 = 0. 4  0  0  0  0 [0] 0  0 ...
r_7 =  3/4 = 0. 7  5  0  0  0  0 [0] 0 ...
r_8 =  1/5 = 0. 2  0  0  0  0  0  0 [0]...
提取对角线数字：53600000
翻转后逃逸小数：0.37333333...  (与列表每一项至少差 1 位！)
```

> [!note] 代码背后的精妙数学连接
> 1. **欧几里得算法与有理数二叉树**：在 Calkin-Wilf 树里，节点 $\frac{p}{q}$ 的左子节点是 $\frac{p}{p+q}$、右子节点是 $\frac{p+q}{q}$；因此把任何最简分数 $\frac{p}{q}$ 反向辗转相减（类似求最大公约数的欧几里得算法！），每一步走左写 `0`、走右写 `1`，拼出的二进制数恰好就是它在全宇宙正有理数里的唯一身份证号——例如阿基米德约率 $\frac{22}{7}$ 排在第 `519` 位，祖冲之密率 $\frac{355}{113}$ 排在第 `67,107,847` 位！
> 2. **为什么逆配对函数必须用 `math.isqrt`**：当 $z \gtrsim 10^{15}$ 时，浮点平方根 `math.sqrt(8 * z + 1)` 会因 `float64` 仅 53 位尾数而出现 $\pm 1$ 的舍入偏差导致双射崩坏；而 Python 的整数平方根 `math.isqrt` 在任意大整数下都保证数学上精确无误！

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. “有理数集 $\mathbb{Q}$ 在实数轴上处处稠密（任意小的区间里都有无穷多个有理数）”，但本节又证明了“$\mathbb{Q}$ 仅仅是可数无穷，而 $\mathbb{R}$ 不可数”。这两件事听起来似乎打架，请用自己的语言清晰解释它们为何**毫无矛盾**。
2. 判断下列集合分别是有限集、可数无穷集还是不可数集，并简要说明理由：
   * (a) $S_1 = \{ x \in \mathbb{R} : x^2 \in \mathbb{Q} \}$；
   * (b) $S_2 = \mathbb{Z}[x]$（全体整系数多项式构成的集合）；
   * (c) $S_3$：实数轴上所有两两互不相交的非空开区间构成的集合族 $\mathcal{I}$。（提示：在每个开区间里挑一个有理数！）

### B. 严格证明
3. **（两种方式证明 $[0, 1] \sim (0, 1)$）**
   * (a) 直接构造一个从 $[0, 1]$ 到 $(0, 1)$ 的**显式双射**；
   * (b) 利用定理 1.2.6（Schröder-Bernstein 定理）给出两行极简证明。
   > [!tip]- 思路提示
   > 对 (a)，借用希尔伯特旅馆把两个多出来的端点 $0, 1$ 塞进序列 $\left\{\frac{1}{2}, \frac{1}{3}, \frac{1}{4}, \dots\right\}$ 的前两位：$0 \mapsto \frac{1}{2}, \, 1 \mapsto \frac{1}{3}, \, \frac{1}{n} \mapsto \frac{1}{n+2}$（$n \ge 2$），其余点保持不动！对 (b)，选 $f(x) = \frac{1}{4} + \frac{1}{2}x$ 与恒等嵌入 $g(x) = x$。
4. **（康托尔 1874 年原始大定理：超越数不仅存在，而且不可数！）**
   称实数 $\alpha$ 为**代数数（Algebraic Number）**，如果存在不全为零的整数 $a_0, a_1, \dots, a_n \in \mathbb{Z}$ 使得 $a_n \alpha^n + \cdots + a_1 \alpha + a_0 = 0$；不是代数数的实数称为**超越数（Transcendental Number）**（如 $\pi, e$）。
   证明：全体代数数构成的集合 $\mathbb{A}$ 是可数无穷的，并由此立即推论**全体超越数集合不可数**！
   > [!tip]- 思路提示
   > 对每个正整数 $H \in \mathbb{N}$，考虑“高度（次数加系数绝对值之和）”不超过 $H$ 的整系数多项式集合 $P_H = \{ a_n x^n + \cdots + a_0 : n + |a_n| + \cdots + |a_0| \le H \}$。证明每个 $P_H$ 都是有限集，而每个非零 $n$ 次多项式至多有 $n$ 个实根；最后利用“可数个有限集之并至多可数”！
5. **（挑战题：正方形里的点和线段一样多！）** 利用 Schröder-Bernstein 定理，证明单位区间 $[0, 1]$ 与单位正方形 $[0, 1] \times [0, 1]$ 等势（这个结论连康托尔本人在 1877 年证出来时都写信给戴德金惊呼：“*我看到了，但我简直不敢相信！*”）。
   > [!tip]- 思路提示
   > 显然 $x \mapsto (x, 0)$ 是单射 $[0, 1] \hookrightarrow [0, 1]^2$。反方向构造单射 $[0, 1]^2 \hookrightarrow [0, 1]$：为每个 $x, y \in [0, 1]$ 统一选取不含无限循环 $9$ 的十进制展开（约定 $1 = 1.000\dots$ 或先缩放到 $(0, 1)$ 内部！），然后把两者的小数位**交错穿插**：
>
> $$
> (0.a_1 a_2 a_3 \dots, \; 0.b_1 b_2 b_3 \dots) \longmapsto 0.a_1 b_1 a_2 b_2 a_3 b_3 \dots
> $$
>
   > 为什么这一定是单射？（关键检查：交错后的小数会不会出现无限循环 $9$？只要原始 $x, y$ 都不以无限循环 $9$ 结尾，奇偶位就绝不可能同时从某处起全为 $9$！）

### C. 计算建模实验
6. 扩展本节 Python 代码中的 Calkin-Wilf 实验：编写一个**反向解码器** `calkin_wilf_nth(n: int) -> Fraction`，输入任意正整数 $n$（哪怕 $n = 10^{18}$！），仅通过 $n$ 的二进制表示（从次高位到最低位，遇 `0` 往左子走、遇 `1` 往右子走），在 $O(\log n)$ 时间内直接算出第 $n$ 个正有理数，并与 `calkin_wilf_index` 互相检验 $n = 67107847$ 是否精确还原出 $\frac{355}{113}$！

---

## 下节预告

现在我们已经掌握了集合、映射与基数这套现代数学的通用语法，并惊人地发现实数 $\mathbb{R}$ 在“数量级”上远远凌驾于有理数 $\mathbb{Q}$ 之上。但微积分真正依赖的不仅仅是“元素更多”，而是数轴必须**没有任何裂缝**——请进入 [[ma-ch01-s03-completeness-and-supremum|第 1.3 节：实数的完备性与确界原理]]，认识撑起整座分析大厦的那条核心公理！
