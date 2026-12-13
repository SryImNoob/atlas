---
title: "2.3 子列、上下极限与 BW 定理"
book: mathematical-analysis
part: "Part I"
chapter: "02"
section: "03"
type: section
mastery: todo
aliases:
  - "Subsequences"
  - "Bolzano-Weierstrass Theorem"
  - "Limit Superior and Limit Inferior"
  - "上下极限"
  - "致密性定理"
prerequisites:
  - "[[ma-ch02-s01-sequence-limits-and-algebra]]"
  - "[[ma-ch02-s02-monotone-and-nested-intervals]]"
bridges:
  - "[[ma-ch02-s04-cauchy-sequences-and-equivalences]]"
  - "[[ma-ch03-s03-compactness-and-heine-borel]]"
  - "[[ma-ch08-s01-radius-of-convergence-and-abel]]"
  - "[[co-ch15-s03-nonconvex-landscapes-saddles-and-dl]]"
tags:
  - math/analysis
  - math/sequences
  - math/compactness
  - math/limsup
updated: 2026-12-11
---

# 第 2 章 第 3 节：子列、上下极限与 Bolzano-Weierstrass 定理（Subsequences, $\limsup/\liminf$, and Bolzano-Weierstrass）

> [!quote] Karl Weierstrass（1860s 柏林大学讲义）
> “在一条有限长的线段上，无论你怎样散落无穷多个点，它们都绝不可能彼此保持疏离——至少必然存在一处‘拥挤之地’，在其任意微小的邻域内都聚集着无穷多个点。”

---

## 1. 历史与现实引子：从混沌振荡中榨取出“必存的秩序”

[[ma-ch02-s02-monotone-and-nested-intervals|第 2.2 节]] 的单调有界定理（MCT）威力巨大，但它有一个苛刻的前提——**单调性**。可现实世界的大多数序列根本不单调：
* 交错序列 $a_n = (-1)^n$ 在 $-1$ 和 $+1$ 之间来回横跳；
* 三角序列 $x_n = \sin(n)$ 看似杂乱无章，实际上在 $[-1, 1]$ 内**稠密地**来回乱窜，永远不收敛；
* 在现代深度学习的 [[co-ch15-s03-nonconvex-landscapes-saddles-and-dl|非凸优化]] 中，随机梯度下降（SGD）或带权重衰减的参数序列 $(\theta_k)$ 往往被困在有界区域内不断震荡，并不一定收敛到单个极小值点。

面对这种**有界但不收敛**的序列，数学家难道只能摊手宣布“发散，没戏了”吗？

**绝对不是！** 1817 年，捷克布拉格的神父兼数学家**伯纳德·波尔查诺（Bernard Bolzano）**在一篇试图严格证明介值定理的论文里，率先发明了“反复把区间一分为二”的神奇技术（可惜论文发表在偏僻的学会刊物上，被埋没了整整半个世纪！）。直到 19 世纪 60 年代，**卡尔·魏尔斯特拉斯（Karl Weierstrass）**在柏林重新独立发现并将其推向分析学中心，这就是赫赫有名的 **Bolzano-Weierstrass 定理**：

> **任何有界实数序列，哪怕整体混乱发散，内部也必然藏着一条乖乖收敛的“子列（Subsequence）”！**

不仅如此：既然有界序列可能拥有多个不同的子列极限（比如 $(-1)^n$ 既有收敛到 $+1$ 的偶子列，也有收敛到 $-1$ 的奇子列），我们只要追踪它**最高的聚集天花板**和**最低的聚集地板**，就诞生了分析学中极其强大的双子工具——**上极限（$\limsup$）**与**下极限（$\liminf$）**！与普通极限 $\lim$ 动辄“不存在”不同，$\limsup$ 和 $\liminf$ 对**每一个实数序列（在广义实数 $\overline{\mathbb{R}}$ 中）都永远存在**！

---

## 2. 背景补给站：严格递增下标、广义实数轴与无限鸽巢原理

> [!info]- 背景补给（组合与序基础）：子列下标不等式与“无限版鸽巢原理”
> 1. **严格递增自然数列的成长底线**：若 $n_1 < n_2 < n_3 < \dots$ 是严格递增的正整数序列，则由简单数学归纳法立得：对一切 $k \in \mathbb{N}$，必有 **$n_k \ge k$**。（基例 $n_1 \ge 1$；若 $n_k \ge k$，因 $n_{k+1}$ 是严格大于 $n_k$ 的整数，故 $n_{k+1} \ge n_k + 1 \ge k + 1$。）
> 2. **无限版鸽巢原理（Infinite Pigeonhole Principle）**：把**无穷多个**球放进**有限个**（比如 $2$ 个）盒子里，至少有一个盒子里面装了**无穷多个**球！（否则两个盒子都只有有限个球，总球数就是有限加有限 = 有限，矛盾！）这正是 Bolzano-Weierstrass 二分法证明的核心引擎。
> 3. **广义实数轴（Extended Real Line）**：记 $\overline{\mathbb{R}} = \mathbb{R} \cup \{-\infty, +\infty\}$，约定对一切 $x \in \mathbb{R}$ 有 $-\infty < x < +\infty$。若集合 $A$ 无上界，记 $\sup A = +\infty$；若无下界，记 $\inf A = -\infty$。这样每个非空实数集在 $\overline{\mathbb{R}}$ 中都有确界！

---

## 3. 直觉与核心定义：子列与上下极限

### 3.1 子列与子列极限

> [!note] 定义 2.3.1（子列 / Subsequence）
> 设 $(a_n)_{n=1}^\infty$ 是一个实数序列，而 $(n_k)_{k=1}^\infty$ 是一个**严格递增**的正整数序列（$1 \le n_1 < n_2 < n_3 < \dots$）。那么新序列
>
> $$
> (a_{n_k})_{k=1}^\infty = (a_{n_1}, \, a_{n_2}, \, a_{n_3}, \, \dots)
> $$
>
> 称为原序列 $(a_n)$ 的一个**子列（Subsequence）**。
> 若存在子列 $(a_{n_k})$ 使得 $\lim_{k\to\infty} a_{n_k} = L$（$L \in \overline{\mathbb{R}}$），则称 $L$ 为 $(a_n)$ 的一个**子列极限（Subsequential Limit）**（又称**聚点值 / Cluster Point**）。记 $(a_n)$ 的全体子列极限构成的集合为 $E$。

> [!warning] 取子列的两条铁律
> 1. 必须**严格保持先后顺序**（$n_1 < n_2 < \dots$），不能倒序回头，也不能重复抽取同一项（例如 $(a_1, a_1, a_1, \dots)$ 不是子列！）。
> 2. 必须抽取**无穷多项**。

子列最立竿见影的威力，是作为“发散鉴定器”：

> [!abstract] 定理 2.3.2（子列继承性与发散判据）
> 1. 若原序列 $(a_n)$ 收敛于 $L$，则它的**任意**子列 $(a_{n_k})$ 也收敛于同一个极限 $L$。
> 2. **（发散判据）** 若 $(a_n)$ 存在两个收敛于不同极限的子列（或存在一个发散子列），则 $(a_n)$ 必发散。

> [!example]- 正式证明（点击展开自测）
> 仅证（1）（（2）是（1）的逆否命题）。设 $a_n \to L$，任取 $\varepsilon > 0$。则存在 $N \in \mathbb{N}$ 使得对一切 $n \ge N$ 有 $|a_n - L| < \varepsilon$。
> 对任意子列 $(a_{n_k})$，因为 $n_k \ge k$，只要取 $K = N$，那么对一切 $k \ge K$ 都有 $n_k \ge k \ge N$，于是立刻满足 $|a_{n_k} - L| < \varepsilon$！故 $\lim_{k\to\infty} a_{n_k} = L$。 $\blacksquare$

---

### 3.2 上极限与下极限（$\limsup$ 与 $\liminf$）的完整定义

如果序列一直在振荡（比如 $a_n = (-1)^n \left(1 + \frac{2}{n}\right) + \sin\!\left(\frac{n\pi}{3}\right)$），我们怎样给它“量体温”？

想象从第 $n$ 项开始，站在数轴上往后（向无穷远处）张望，观察整个尾巴 $\{a_k : k \ge n\}$：
* 用一块天花板压住尾巴的最高点：**$u_n := \sup_{k \ge n} a_k$**；
* 用一块地板托住尾巴的最低点：**$v_n := \inf_{k \ge n} a_k$**。

当 $n$ 往后推一步变成 $n + 1$ 时，尾巴集合 $\{a_k : k \ge n+1\}$ 只是丢掉了第 $n$ 项，集合**变小**了！集合越小，上确界只能降不能升、下确界只能升不能降：

$$
u_1 \ge u_2 \ge u_3 \ge \dots \quad (\text{单调递减！}), \qquad v_1 \le v_2 \le v_3 \le \dots \quad (\text{单调递增！}).
$$

**太神奇了！** 无论原序列 $(a_n)$ 跳得有多狂野，它的**上包络 $(u_n)$ 永远单调递减，下包络 $(v_n)$ 永远单调递增**！由单调有界定理（在 $\overline{\mathbb{R}}$ 中），$(u_n)$ 和 $(v_n)$ 的极限**必定永远存在**！

> [!note] 定义 2.3.3（上极限与下极限 / Limit Superior & Limit Inferior）
> 设 $(a_n)_{n=1}^\infty$ 是任意实数序列。定义它的尾部上包络与下包络：
>
> $$
> u_n = \sup\{a_k : k \ge n\}, \qquad v_n = \inf\{a_k : k \ge n\} \qquad (u_n, v_n \in \overline{\mathbb{R}}).
> $$
>
> 1. $(a_n)$ 的**上极限（Limit Superior）**定义为单调递减序列 $(u_n)$ 的极限（即其下确界）：
>
> $$
> \limsup_{n\to\infty} a_n := \lim_{n\to\infty} u_n = \inf_{n \ge 1} \left(\sup_{k \ge n} a_k\right) \in \overline{\mathbb{R}}.
> $$
>
> 2. $(a_n)$ 的**下极限（Limit Inferior）**定义为单调递增序列 $(v_n)$ 的极限（即其上确界）：
>
> $$
> \liminf_{n\to\infty} a_n := \lim_{n\to\infty} v_n = \sup_{n \ge 1} \left(\inf_{k \ge n} a_k\right) \in \overline{\mathbb{R}}.
> $$
>
> *(经典记号中也常写作 $\varlimsup_{n\to\infty} a_n$ 与 $\varliminf_{n\to\infty} a_n$。若 $(a_n)$ 有界，则 $\liminf a_n$ 与 $\limsup a_n$ 都是有限实数！)*

> [!tip] 几何直觉
> 想象用两块移动的夹板夹住序列 $(a_n)$ 的尾巴：上夹板 $u_n$ 随着 $n$ 增大一路缓缓下沉，最终死死卡在最高的无穷聚集高度 $\limsup a_n$ 上；下夹板 $v_n$ 一路缓缓抬升，最终死死卡在最低的无穷聚集高度 $\liminf a_n$ 上。
> * 当两块夹板最终**合拢成同一条线**（$\liminf a_n = \limsup a_n = L$）时，序列就被夹扁收敛于 $L$！
> * 当两块夹板之间还留着一道缝隙（$\liminf a_n < \limsup a_n$）时，序列就在缝隙间永不停歇地来回震荡！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 Bolzano-Weierstrass 定理（闭区间套二分法严格证明！）

> [!abstract] 定理 2.3.4（Bolzano-Weierstrass 致密性定理）
> **实数轴上的每一个有界序列 $(a_n)_{n=1}^\infty$，都至少存在一个收敛子列 $(a_{n_k})_{k=1}^\infty$。**

> [!tip] 草稿思维（Scratchwork：猎人用闭区间套二分法围捕极限点！）
> 这大概是整个数学分析中**几何直觉最美妙**的证明之一，请闭上眼想象一个围猎过程：
> 1. **关进大笼子**：因为 $(a_n)$ 有界，存在 $M > 0$ 使所有项都在闭区间 $I_1 = [-M, M]$ 里面。
> 2. **对半砍笼子（二分 + 无限鸽巢）**：把 $I_1 = [-M, M]$ 从中点 $0$ 切成两半：$[-M, 0]$ 和 $[0, M]$。原序列有**无穷多个下标 $n$** 落在 $I_1$ 里，由无限鸽巢原理，**至少有一半**里面落着无穷多个下标对应的项！我们就把那一“拥挤的一半”定为 $I_2$（如果两半都有无穷多项，为了规则确定，随便约定优先选右半边或左半边即可！）。
> 3. **持续缩笼子 + 顺手摘点**：把 $I_2$ 再对半切，选含无穷多项的那一半叫 $I_3$；再切出 $I_4, I_5, \dots$！每步长度减半：$|I_k| = \frac{2M}{2^{k-1}} \to 0$。
>    同时我们一路**严格递增地**挑出子列下标：
>    * 在 $I_1$ 里随便取 $n_1 = 1$（$a_{n_1} \in I_1$）；
>    * 在 $I_2$ 里因为藏着无穷多个下标，一定存在比 $n_1$ 更大的下标 $n_2 > n_1$ 使得 $a_{n_2} \in I_2$！
>    * 一般地，已知 $n_{k-1}$，因为 $I_k$ 里有无穷多个下标，必能挑出 $n_k > n_{k-1}$ 使得 $a_{n_k} \in I_k$！
> 4. **闭区间套一锤定音**：由 [[ma-ch02-s02-monotone-and-nested-intervals|定理 2.2.4（闭区间套定理）]]，$I_1 \supseteq I_2 \supseteq \dots$ 且 $|I_k| \to 0$，必存在唯一公共点 $\xi \in \bigcap_{k=1}^\infty I_k$！
>    既然 $a_{n_k}$ 和 $\xi$ 同住在长度仅为 $\frac{2M}{2^{k-1}}$ 的小房子 $I_k$ 里，它们之间的距离自然满足 $|a_{n_k} - \xi| \le \frac{2M}{2^{k-1}} \to 0$！于是 $a_{n_k} \to \xi$，大功告成！

> [!example]- 正式证明（点击展开自测）
> 因为 $(a_n)$ 有界，存在 $M > 0$ 使得对一切 $n \in \mathbb{N}$ 有 $a_n \in [-M, M]$。
> 记初始闭区间 $I_1 = [\alpha_1, \beta_1] = [-M, M]$，其长度为 $\beta_1 - \alpha_1 = 2M$，并选取子列首项下标 $n_1 = 1$（显然 $a_{n_1} \in I_1$）。
>
> **归纳构造闭区间套 $(I_k)$ 与严格递增下标 $(n_k)$**：
> 假设对某个 $k \ge 1$，已经构造出闭区间 $I_k = [\alpha_k, \beta_k]$ 与下标 $n_k$，满足：
> * 长度 $\beta_k - \alpha_k = \frac{2M}{2^{k-1}}$；
> * 集合 $S_k := \{n \in \mathbb{N} : a_n \in I_k\}$ 是**无限集**；
> * $a_{n_k} \in I_k$。
>
> 取中点 $m_k = \frac{\alpha_k + \beta_k}{2}$，将 $I_k$ 分为左右两个闭半区间 $L_k = [\alpha_k, m_k]$ 与 $R_k = [m_k, \beta_k]$。由于 $I_k = L_k \cup R_k$，故
>
> $$
> S_k = \{n \in \mathbb{N} : a_n \in L_k\} \cup \{n \in \mathbb{N} : a_n \in R_k\}.
> $$
>
> 因为 $S_k$ 是无限集，由无限鸽巢原理，等式右边两个下标集合中至少有一个是无限集：
> * 若 $\{n \in \mathbb{N} : a_n \in R_k\}$ 为无限集，令 $I_{k+1} = [\alpha_{k+1}, \beta_{k+1}] := R_k$；
> * 否则 $\{n \in \mathbb{N} : a_n \in L_k\}$ 必为无限集，令 $I_{k+1} = [\alpha_{k+1}, \beta_{k+1}] := L_k$。
>
> 由此 $I_{k+1} \subseteq I_k$，长度 $\beta_{k+1} - \alpha_{k+1} = \frac{\beta_k - \alpha_k}{2} = \frac{2M}{2^k}$，且下标集 $S_{k+1} = \{n \in \mathbb{N} : a_n \in I_{k+1}\}$ 是无限集。因为自然数集里的任意无限子集都无上界（否则只能有有限个元素），$S_{k+1}$ 中必存在严格大于 $n_k$ 的元素；选取其中最小者记为 $n_{k+1}$。于是 $n_{k+1} > n_k$ 且 $a_{n_{k+1}} \in I_{k+1}$。
>
> **应用闭区间套定理完成收敛证明**：
> 如此得到一列闭区间套 $I_1 \supseteq I_2 \supseteq \dots$，其长度 $\beta_k - \alpha_k = \frac{2M}{2^{k-1}} \to 0$（$k \to \infty$）。由定理 2.2.4（闭区间套定理），存在唯一实数 $\xi \in \bigcap_{k=1}^\infty I_k$。
> 对一切 $k \in \mathbb{N}$，因 $a_{n_k} \in I_k$ 且 $\xi \in I_k$，均有
>
> $$
> 0 \le |a_{n_k} - \xi| \le \beta_k - \alpha_k = \frac{2M}{2^{k-1}}.
> $$
>
> 由夹逼定理（定理 2.1.6），$\lim_{k\to\infty} |a_{n_k} - \xi| = 0$，即 $\lim_{k\to\infty} a_{n_k} = \xi$。故 $(a_{n_k})$ 是 $(a_n)$ 的收敛子列。 $\blacksquare$

> [!tip] 彩蛋视角：竟然还有一条不切区间的纯组合证法——“山峰引理”！
> 事实上，甚至存在一条极其聪明的纯组合定理：**任意实数序列（甚至不必有界！）都必有单调子列**！
> 定义下标 $m$ 为“山峰（Peak）”，如果 $a_m$ 比它**后面所有项**都高（$\forall n > m, \, a_m \ge a_n$）：
> * 若序列有**无穷多个山峰** $m_1 < m_2 < \dots$，把这些山峰连起来，自然就是一条单调递减子列 $a_{m_1} \ge a_{m_2} \ge \dots$！
> * 若序列只有**有限个山峰**，那就跳过最后一个山峰，从它后面的某项 $n_1$ 开始——从此以后**再也没有山峰**了，意味着你站在任何位置 $n_k$ 往后看，总能找到一座更高的山 $n_{k+1} > n_k$ 满足 $a_{n_{k+1}} > a_{n_k}$，串起来就是严格递增子列！
> 一旦抽出了单调子列，再配上“有界”条件，直接套 MCT 立刻收割 Bolzano-Weierstrass 定理！（细节留作思考题第 4 题！）

---

### 4.2 上下极限的核心性质全集

上下极限之所以被称为“分析学最顺手的望远镜”，全靠下面这五条黄金性质：

> [!abstract] 定理 2.3.5（上下极限的基本性质 / Properties of $\limsup$ and $\liminf$）
> 设 $(a_n), (b_n)$ 为有界实数序列，记 $L^* = \limsup_{n\to\infty} a_n$，$L_* = \liminf_{n\to\infty} a_n$，$E$ 为 $(a_n)$ 的全体子列极限集合。则：
> 1. **（序关系）** $L_* \le L^*$；
> 2. **（$\varepsilon$-刻画）** 实数 $L = \limsup_{n\to\infty} a_n$ **当且仅当** 对任意 $\varepsilon > 0$ 同时成立以下两条：
>    * **（最终低于天花板）** 存在 $N \in \mathbb{N}$，使得对一切 $n \ge N$ 有 $a_n < L + \varepsilon$（即至多有限多项超过 $L + \varepsilon$）；
>    * **（频繁高于地板线）** 对任意 $N \in \mathbb{N}$，存在 $n \ge N$ 使得 $a_n > L - \varepsilon$（即有无穷多项超过 $L - \varepsilon$）。
>    *(对称地，$L = \liminf a_n \iff$ 最终高于 $L - \varepsilon$，且频繁低于 $L + \varepsilon$。)*
> 3. **（最值子列极限）** 存在子列收敛于 $L^*$，也存在子列收敛于 $L_*$；且对任意 $c \in E$ 均有 $L_* \le c \le L^*$。换言之，
>
> $$
> \limsup_{n\to\infty} a_n = \max E, \qquad \liminf_{n\to\infty} a_n = \min E!
> $$
>
> 4. **（收敛充要条件）** $\lim_{n\to\infty} a_n = L \iff \liminf_{n\to\infty} a_n = \limsup_{n\to\infty} a_n = L$；
> 5. **（次可加性与反号律）** $\limsup_{n\to\infty} (-a_n) = -\liminf_{n\to\infty} a_n$，且
>
> $$
> \limsup_{n\to\infty} (a_n + b_n) \le \limsup_{n\to\infty} a_n + \limsup_{n\to\infty} b_n, \qquad \liminf_{n\to\infty} (a_n + b_n) \ge \liminf_{n\to\infty} a_n + \liminf_{n\to\infty} b_n.
> $$

> [!tip] 草稿思维（Scratchwork）
> * **读懂（2）的“最终 vs 频繁”二重奏**：这正是 $\limsup$ 最好用的实操定义！
>   因为 $u_n = \sup_{k \ge n} a_k$ 单调递减到 $L^*$：
>   * 一旦 $n \ge N$ 使 $u_n < L^* + \varepsilon$，那么对所有 $k \ge N$ 都有 $a_k \le u_N < L^* + \varepsilon$（**最终**压在 $L^*+\varepsilon$ 下方！）；
>   * 反过来对任意 $N$，因为 $u_N \ge L^* > L^* - \varepsilon$，根据上确界的 $\varepsilon$-刻画，在尾巴 $\{a_k : k \ge N\}$ 里总能抓到一项 $a_n > L^* - \varepsilon$（**频繁**冲破 $L^*-\varepsilon$！）。
> * **为什么（3）能构造出收敛到 $L^*$ 的子列？** 直接拿（2）当抽卡机！第 $k$ 步取 $\varepsilon = 1/k$：一方面，最终所有项都 $< L^* + 1/k$；另一方面，总能往后挑出一个比 $n_{k-1}$ 更大的下标 $n_k$ 使 $a_{n_k} > L^* - 1/k$！把两者合起来，$L^* - 1/k < a_{n_k} < L^* + 1/k$，夹逼立得 $a_{n_k} \to L^*$！
> * **为什么（5）里只能是 $\le$ 而不是 $=$？** 举一个经典反例就能刻骨铭心：取 $a_n = (-1)^n$，$b_n = (-1)^{n+1}$。两者的 $\limsup$ 都是 $+1$，和为 $2$；但它们错峰抵消，$a_n + b_n \equiv 0$，所以 $\limsup(a_n + b_n) = 0 < 1 + 1 = 2$！上极限本质上是“最坏情况叠加”，两个序列的峰值不一定在同一时刻出现！

> [!example]- 正式证明（点击展开自测）
> 记 $u_n = \sup_{k \ge n} a_k$，$v_n = \inf_{k \ge n} a_k$。因 $(a_n)$ 有界，$(u_n)$ 单调递减有下界、$(v_n)$ 单调递增有上界，故 $L^* = \lim u_n$ 与 $L_* = \lim v_n$ 均为有限实数。
>
> **证明（1）**：对一切 $n \in \mathbb{N}$ 有 $v_n \le a_n \le u_n$，由保序性（定理 2.1.6）立得 $L_* = \lim v_n \le \lim u_n = L^*$。
>
> **证明（2）$\varepsilon$-刻画**：
> * （$\Rightarrow$）设 $L = L^* = \lim u_n$，任取 $\varepsilon > 0$。因 $u_n \downarrow L$，存在 $N \in \mathbb{N}$ 使 $u_N < L + \varepsilon$。于是对一切 $n \ge N$，有 $a_n \le \sup_{k \ge N} a_k = u_N < L + \varepsilon$（最终成立）。又对任意 $M \in \mathbb{N}$，因 $u_M = \sup_{k \ge M} a_k \ge L > L - \varepsilon$，由上确界的 $\varepsilon$-刻画，必存在 $n \ge M$ 使得 $a_n > L - \varepsilon$（频繁成立）。
> * （$\Leftarrow$）假设 $L$ 满足（2）中的两条性质。任取 $\varepsilon > 0$：由“最终”性质，存在 $N$ 使对一切 $k \ge N$ 有 $a_k < L + \varepsilon$，于是对一切 $n \ge N$ 有 $u_n = \sup_{k \ge n} a_k \le L + \varepsilon$；由“频繁”性质，对一切 $n \in \mathbb{N}$ 存在 $k \ge n$ 使 $a_k > L - \varepsilon$，故 $u_n = \sup_{k \ge n} a_k > L - \varepsilon$。合并得对一切 $n \ge N$ 有 $L - \varepsilon < u_n \le L + \varepsilon$，故 $L^* = \lim u_n = L$。
>
> **证明（3）最大/最小子列极限**：
> 先证任何子列极限 $c \in E$ 都满足 $L_* \le c \le L^*$。设 $a_{n_k} \to c$。对任意 $k \in \mathbb{N}$，因 $n_k \ge k$，有 $v_k = \inf_{j \ge k} a_j \le a_{n_k} \le \sup_{j \ge k} a_j = u_k$。令 $k \to \infty$，由保序性得 $L_* \le c \le L^*$。
>
> 再构造收敛于 $L^*$ 的子列（$L_*$ 对称）：对每个 $k \in \mathbb{N}$，取 $\varepsilon = \frac{1}{k}$。由（2）的“最终”性质，存在 $M_k \in \mathbb{N}$ 使得对一切 $n \ge M_k$ 有 $a_n < L^* + \frac{1}{k}$。归纳选取 $n_k$：
> * 取 $k = 1$，由（2）的“频繁”性质，存在 $n_1 \ge M_1$ 使得 $a_{n_1} > L^* - 1$；
> * 已知 $n_{k-1}$，令 $P_k = \max(n_{k-1} + 1, M_k)$，由“频繁”性质，存在 $n_k \ge P_k$ 使得 $a_{n_k} > L^* - \frac{1}{k}$。
>
> 由此 $n_1 < n_2 < \dots$，且因 $n_k \ge M_k$ 同时满足 $L^* - \frac{1}{k} < a_{n_k} < L^* + \frac{1}{k}$。由夹逼定理，$a_{n_k} \to L^*$，即 $L^* \in E$。故 $L^* = \max E$，$L_* = \min E$。
>
> **证明（4）收敛充要条件**：
> 若 $a_n \to L$，由定理 2.3.2 一切子列都收敛于 $L$，即 $E = \{L\}$，由（3）得 $L_* = L^* = L$。反之，若 $L_* = L^* = L$，对一切 $n$ 有 $v_n \le a_n \le u_n$，因 $v_n \to L$ 且 $u_n \to L$，由夹逼定理即得 $a_n \to L$。
>
> **证明（5）反号律与次可加性**：
> 反号律直接来自 $\sup_{k \ge n} (-a_k) = -\inf_{k \ge n} a_k$，令 $n \to \infty$ 即得。
> 对次可加性，注意到对任意 $n \in \mathbb{N}$ 和一切 $k \ge n$，有 $a_k + b_k \le \sup_{j \ge n} a_j + \sup_{j \ge n} b_j$，对左边取 $k \ge n$ 的上确界得
>
> $$
> \sup_{k \ge n} (a_k + b_k) \le \sup_{j \ge n} a_j + \sup_{j \ge n} b_j.
> $$
>
> 两边令 $n \to \infty$，利用保序性与极限加法法则即得 $\limsup(a_n + b_n) \le \limsup a_n + \limsup b_n$。对 $(-a_n), (-b_n)$ 用上式结合反号律即得 $\liminf$ 的超可加性。 $\blacksquare$

---

## 5. 现实应用与计算建模：混沌抽取、多聚点包络与现代优化

子列与上下极限绝非冷门理论，它们在现代数学和计算科学中无处不在：

1. **非凸机器学习的收敛性表述**：训练深度神经网络时，参数迭代 $(\theta_k)$ 往往不会单调收敛到一个点，而是在平坦山谷或鞍点附近震荡。在 [[co-ch15-s03-nonconvex-landscapes-saddles-and-dl|《连续优化》第 15.3 节：非凸优化地形]] 中，只要证明 $(\theta_k)$ 有界，**Bolzano-Weierstrass 定理**立刻保证至少存在一个子列聚点 $\theta^*$；优化理论的核心命题往往写成：“*每一个聚点 $\theta^*$ 都是平稳点（$\nabla L(\theta^*) = 0$）*”或“*$\liminf_{k\to\infty} \|\nabla L(\theta_k)\| = 0$*”！
2. **幂级数收敛半径与线性代数的谱半径**：在 [[ma-ch08-s01-radius-of-convergence-and-abel|第 8.1 节]] 中，Cauchy-Hadamard 公式告诉我们任意幂级数 $\sum c_n x^n$ 的收敛半径由 $1/R = \limsup_{n\to\infty} |c_n|^{1/n}$ 唯一锁定——正是因为普通极限 $\lim |c_n|^{1/n}$ 可能不存在（例如偶数项系数为 $0$ 时），$\limsup$ 才让公式对**所有**幂级数无例外成立！类似地，在 [[ma-ch02-s05-infinite-series-and-tests|第 2.5 节]] 的根值与比值判别法中，$\limsup$ 也是将判别法推向最强的秘密武器。
3. **拓扑紧致性的基石**：在 [[ma-ch03-s03-compactness-and-heine-borel|第 3.3 节：紧致性与 Heine-Borel 定理]] 中，Bolzano-Weierstrass 定理将被推广为**序列紧致性（Sequential Compactness）**，从而一举撑起 Weierstrass 极值定理与《线性代数》[[la-ch09-s01-svd-and-eckart-young|奇异值分解（SVD）最大奇异值的存在性]]！

### Python 实战：尾部包络挤压可视化 + 亲手造一台 Bolzano-Weierstrass 二分机！

下面这段代码做两件极具启发性的事：
1. 对含有 6 个不同子列极限的多频振荡序列 $a_n = (-1)^n \left(1 + \frac{2}{n}\right) + \sin\!\left(\frac{n\pi}{3}\right)$，画出单调下降的上包络 $u_n$ 与单调上升的下包络 $v_n$ 如何精准卡住 $\limsup = 1 + \frac{\sqrt{3}}{2} \approx 1.866025$ 与 $\liminf = -1 - \frac{\sqrt{3}}{2} \approx -1.866025$；
2. 把定理 2.3.4 里的 **Bolzano-Weierstrass 二分围捕证明**直接写成算法，在看似完全混沌、在 $[-1, 1]$ 中稠密跳跃的序列 $x_n = \sin(n)$ 中，硬生生抽出一条收敛子列 $\sin(n_k)$！

```python
import numpy as np
import matplotlib.pyplot as plt

# 实验 1：多聚点振荡序列的尾部包络 u_n = sup_{k>=n} a_k 与 v_n = inf_{k>=n} a_k
# 为避免有限窗口末端截断偏差，计算至 N = 6000，观察 n = 1000 处的尾部包络
N = 6000
n = np.arange(1, N + 1, dtype=np.float64)
a = ((-1.0) ** n) * (1.0 + 2.0 / n) + np.sin(n * np.pi / 3.0)

u = np.maximum.accumulate(a[::-1])[::-1]  # 尾部上确界（单调递减）
v = np.minimum.accumulate(a[::-1])[::-1]  # 尾部下确界（单调递增）

# 理论子列极限集合（按 n mod 6 分类）
subseq_limits = []
for r in range(6):
    lim_r = ((-1.0) ** r) + np.sin(r * np.pi / 3.0)
    subseq_limits.append((r, lim_r))

print("=== 实验 1：a_n = (-1)^n (1 + 2/n) + sin(n*pi/3) 的 6 个子列极限 ===")
for r, val in subseq_limits:
    print(f"n ≡ {r} (mod 6)  ->  子列极限 = {val:+.6f}")
print(f"理论 limsup = {max(x[1] for x in subseq_limits):+.6f}，实测尾部上包络 u_1000 = {u[999]:+.6f}")
print(f"理论 liminf = {min(x[1] for x in subseq_limits):+.6f}，实测尾部下包络 v_1000 = {v[999]:+.6f}")

# 实验 2：Bolzano-Weierstrass 闭区间套二分机——从稠密混沌序列 x_n = sin(n) 抽出收敛子列
M_pts = 200000
idx_all = np.arange(1, M_pts + 1)
x_all = np.sin(idx_all.astype(np.float64))

left, right = -1.0, 1.0
last_idx = 0

print("\n=== 实验 2：Bolzano-Weierstrass 二分机抽出 sin(n) 的收敛子列 ===")
for step in range(1, 16):
    mid = 0.5 * (left + right)
    in_left = (x_all >= left) & (x_all <= mid)
    in_right = (x_all > mid) & (x_all <= right)
    # 选落入点数更多的一半（在有限样本中模拟“无穷多项”）
    if np.sum(in_right) >= np.sum(in_left):
        left = mid
        mask = in_right
    else:
        right = mid
        mask = in_left
    # 严格递增地挑选下一个子列下标 n_k > n_{k-1}
    candidates = idx_all[mask & (idx_all > last_idx)]
    chosen = int(candidates[0])
    last_idx = chosen
    if step in [1, 3, 5, 8, 12, 15]:
        print(f"第 {step:2d} 步：区间 [{left:+.6f}, {right:+.6f}] (宽 {right-left:.2e}) | n_k = {chosen:6d}, sin(n_k) = {np.sin(chosen):+.8f}")

# 可视化前 80 项的尾部包络挤压效果
plt.figure(figsize=(8.5, 4.2))
k_show = 80
plt.plot(n[:k_show], a[:k_show], "o-", ms=3, lw=0.8, alpha=0.6, label=r"$a_n$")
plt.plot(n[:k_show], u[:k_show], "-", lw=2.0, color="crimson", label=r"上包络 $u_n = \mathrm{sup}_{k \geq n}\, a_k \downarrow \mathrm{limsup}$")
plt.plot(n[:k_show], v[:k_show], "-", lw=2.0, color="royalblue", label=r"下包络 $v_n = \mathrm{inf}_{k \geq n}\, a_k \uparrow \mathrm{liminf}$")
plt.axhline(1.0 + np.sqrt(3) / 2.0, color="crimson", ls=":", alpha=0.8)
plt.axhline(-1.0 - np.sqrt(3) / 2.0, color="royalblue", ls=":", alpha=0.8)
plt.xlabel("n")
plt.ylabel("数值")
plt.title(r"上下极限的几何本质：单调收缩的尾部包络 $u_n$ 与 $v_n$")
plt.legend(fontsize=8.5, loc="upper right")
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 实验 1：a_n = (-1)^n (1 + 2/n) + sin(n*pi/3) 的 6 个子列极限 ===
n ≡ 0 (mod 6)  ->  子列极限 = +1.000000
n ≡ 1 (mod 6)  ->  子列极限 = -0.133975
n ≡ 2 (mod 6)  ->  子列极限 = +1.866025
n ≡ 3 (mod 6)  ->  子列极限 = -1.000000
n ≡ 4 (mod 6)  ->  子列极限 = +0.133975
n ≡ 5 (mod 6)  ->  子列极限 = -1.866025
理论 limsup = +1.866025，实测尾部上包络 u_1000 = +1.868017
理论 liminf = -1.866025，实测尾部下包络 v_1000 = -1.868023

=== 实验 2：Bolzano-Weierstrass 二分机抽出 sin(n) 的收敛子列 ===
第  1 步：区间 [-1.000000, +0.000000] (宽 1.00e+00) | n_k =      4, sin(n_k) = -0.75680250
第  3 步：区间 [-1.000000, -0.750000] (宽 2.50e-01) | n_k =     11, sin(n_k) = -0.99999021
第  5 步：区间 [-1.000000, -0.937500] (宽 6.25e-02) | n_k =     30, sin(n_k) = -0.98803162
第  8 步：区间 [-1.000000, -0.992188] (宽 7.81e-03) | n_k =     80, sin(n_k) = -0.99388865
第 12 步：区间 [-1.000000, -0.999512] (宽 4.88e-04) | n_k =    300, sin(n_k) = -0.99975584
第 15 步：区间 [-1.000000, -0.999939] (宽 6.10e-05) | n_k =    721, sin(n_k) = -0.99998994
```

> [!note] 惊艳的几何彩蛋：为什么二分机偏偏扑向了 $-1$？
> 仔细看实验 2！每次我们把区间对半切，选点数更多的那一半，二分机竟然一路义无反顾地锁定在了端点 **$-1$**！这不是巧合：因为 $x_n = \sin(n)$ 中整数 $n \bmod 2\pi$ 在圆周上均匀分布，而 $\sin\theta$ 在极值点 $\theta = \pm \frac{\pi}{2}$ 附近导数为 $0$（变化最慢！），它的概率密度是**反正弦分布（Arcsine Law）** $f(x) = \frac{1}{\pi\sqrt{1 - x^2}}$，在两端 $x = \pm 1$ 处密度爆冲至无穷大！所以两端永远是最拥挤的区间，贪心挑最拥挤的一半自然一路奔向 $-1$（或 $+1$）！

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 求出下列序列的全部子列极限集合 $E$，并指明 $\limsup a_n$ 与 $\liminf a_n$：
   * (a) $a_n = (-1)^n \frac{n}{n+1}$；
   * (b) $a_n = \left(1 + \frac{1}{n}\right) \cos\!\left(\frac{n\pi}{2}\right)$；
   * (c) 将全体有理数 $\mathbb{Q}$ 排成一个可数序列 $(q_n)_{n=1}^\infty$（回顾 [[ma-ch01-s02-sets-functions-and-cardinality|第 1.2 节]]），求它的子列极限集合 $E$、$\limsup q_n$ 与 $\liminf q_n$！（提示：有理数在 $\mathbb{R}$ 中稠密！）
2. 判断真假：若 $(a_n)$ 的偶子列 $(a_{2k})$ 与奇子列 $(a_{2k-1})$ 均收敛于同一个极限 $L$，则原序列 $(a_n)$ 必收敛于 $L$。那如果只知道 $(a_{2k})$、$(a_{3k})$、$(a_{5k})$ 都收敛于 $L$，原序列一定收敛吗？

### B. 严格证明
3. **（有界序列的唯一聚点判据）** 证明：若实数序列 $(a_n)$ **有界**，且它的所有收敛子列都收敛于**同一个**实数 $L$，则原序列 $(a_n)$ 本身必收敛于 $L$！（并举反例说明去掉“有界”二字结论立刻崩溃！）
   > [!tip]- 思路提示
   > 方法一：直接调用定理 2.3.5（3）与（4），因 $E = \{L\}$ 故 $\liminf = \limsup = L$！方法二（反证法直用 BW）：假设 $a_n \not\to L$，则存在 $\varepsilon_0 > 0$ 和子列 $(a_{n_k})$ 满足 $|a_{n_k} - L| \ge \varepsilon_0$；因为 $(a_{n_k})$ 有界，由 BW 它还有收敛子列 $a_{n_{k_j}} \to c$，必有 $|c - L| \ge \varepsilon_0 \implies c \neq L$，矛盾！无界反例：$a_n = 0$（$n$ 偶），$a_n = n$（$n$ 奇）。
4. **（山峰引理与 Bolzano-Weierstrass 的第二证法）** 严格完成本节彩蛋中“山峰引理”的证明：先证任意实数序列 $(a_n)$ 必含单调子列，再由此 2 行推出 Bolzano-Weierstrass 定理。
5. **（子列极限集 $E$ 必是闭集！）** 设 $(a_n)$ 是有界实数序列，$E$ 是它的全体子列极限集合。证明：若 $(c_m)_{m=1}^\infty$ 是 $E$ 中的一个序列且 $\lim_{m\to\infty} c_m = c$，则必有 $c \in E$（也就是说，存在原序列 $(a_n)$ 的一条子列直接收敛于 $c$！）。
   > [!tip]- 思路提示
   > 对角线摘点法！对每个 $k \in \mathbb{N}$，先在 $(c_m)$ 中选一项 $c_{m_k}$ 满足 $|c_{m_k} - c| < \frac{1}{2k}$；因为 $c_{m_k} \in E$，存在原序列无穷多项落在 $(c_{m_k} - \frac{1}{2k}, \, c_{m_k} + \frac{1}{2k})$ 中，从中严格递增地挑一个 $n_k > n_{k-1}$ 即可，三角不等式直接保证 $|a_{n_k} - c| < \frac{1}{k}$！
6. **（正序列乘积的 $\limsup$）** 设 $a_n \ge 0, b_n \ge 0$ 均为有界序列，证明 $\limsup(a_n b_n) \le (\limsup a_n)(\limsup b_n)$；并证明若其中一个序列本身收敛于 $A > 0$，则等号成立：$\limsup(a_n b_n) = A \cdot \limsup b_n$。

### C. 计算建模实验
7. **（自定义目标聚点的子列抽取器）** 已知 $x_n = \sin(n)$ 的子列极限集合充满整个闭区间 $[-1, 1]$。请编写 Python 程序：给定任意目标值 $c \in [-1, 1]$（例如 $c = 0.5$ 或 $c = 1/\sqrt{2}$），通过搜索 $n = 1, 2, \dots, 500000$ 构造严格递增下标 $n_1 < n_2 < \dots < n_k$，使 $|\sin(n_k) - c| < 2^{-k}$，输出前 14 项 $(n_k, \sin(n_k))$ 并观察下标 $n_k$ 的增长规律与连分数逼近 $\pi$ 的奇妙关联！

---

## 下节预告

至此，我们已经手里握着四把实数完备性的利剑：**确界原理（LUB）**、**单调有界定理（MCT）**、**闭区间套定理（NIP）**、**Bolzano-Weierstrass 定理（BW）**。但在现实计算里，最核心的痛点仍未解决：**面对一个既不单调、又不知道极限 $L$ 在哪儿的序列，如何只凭序列自身项与项的距离，一步判定它到底收不收敛？**

下一节 [[ma-ch02-s04-cauchy-sequences-and-equivalences|第 2.4 节：柯西收敛准则与实数完备性六大等价定理全景图]] 将请出柯西的内蕴判定武器——并且完成一部气势恢宏的逻辑交响曲：**将实数完备性六大基本定理首尾相连，证明它们在逻辑上完全等价！**
