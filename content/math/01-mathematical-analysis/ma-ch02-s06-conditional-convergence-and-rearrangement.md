---
title: "2.6 条件收敛与黎曼重排"
book: mathematical-analysis
part: "Part I"
chapter: "02"
section: "06"
type: section
mastery: todo
aliases:
  - "Absolute and Conditional Convergence"
  - "Leibniz Alternating Series Test"
  - "Abel and Dirichlet Tests"
  - "Riemann Rearrangement Theorem"
  - "黎曼重排定理"
prerequisites:
  - "[[ma-ch01-s02-sets-functions-and-cardinality]]"
  - "[[ma-ch02-s04-cauchy-sequences-and-equivalences]]"
  - "[[ma-ch02-s05-infinite-series-and-tests]]"
bridges:
  - "[[ma-ch07-s03-weierstrass-m-test-and-abel-dirichlet]]"
  - "[[ma-ch08-s01-radius-of-convergence-and-abel]]"
  - "[[ma-ch09-s02-dirichlet-fejer-and-convergence]]"
tags:
  - math/analysis
  - math/series
  - math/rearrangement
updated: 2026-12-11
---

# 第 2 章 第 6 节：绝对与条件收敛、Abel/Dirichlet 判别法与 Riemann 重排定理（Conditional Convergence & Rearrangement）

> [!quote] Bernhard Riemann（1854，教授资格论文《论函数用三角级数表示的可能性》）
> “无穷级数根本分裂为两个截然不同的王国：在第一个王国里，无论如何重排项的次序，级数之和岿然不动；而在第二个王国里，只要恰当地调换次序，同一个级数就能收敛到**任何预先指定的数值**！”

---

## 1. 历史与现实引子：当“加法交换律”在无穷世界轰然碎裂

小学一年级我们就深信不疑一条宇宙公理：**加法满足交换律**——$a + b = b + a$，无论怎么打乱顺序，同一堆数加起来的结果绝对不变。

1837 年，德国数学家**狄利克雷（Peter Gustav Lejeune Dirichlet）**盯着下面这条极简的**交错调和级数（Alternating Harmonic Series）**，却目睹了一桩足以让直觉崩塌的灵异事件：

$$
S = 1 - \frac{1}{2} + \frac{1}{3} - \frac{1}{4} + \frac{1}{5} - \frac{1}{6} + \frac{1}{7} - \frac{1}{8} + \dots = \ln 2 \approx 0.693147.
$$

现在，我们**不增不减、不改任何一项**，只是重新排个队——每次取 **1 个正项**，紧跟着取 **2 个负项**：
$$\begin{aligned}
T &= \left(1 - \frac{1}{2} - \frac{1}{4}\right) + \left(\frac{1}{3} - \frac{1}{6} - \frac{1}{8}\right) + \left(\frac{1}{5} - \frac{1}{10} - \frac{1}{12}\right) + \dots \\
&= \left(\frac{1}{2} - \frac{1}{4}\right) + \left(\frac{1}{6} - \frac{1}{8}\right) + \left(\frac{1}{10} - \frac{1}{12}\right) + \dots \\
&= \frac{1}{2}\left(1 - \frac{1}{2} + \frac{1}{3} - \frac{1}{4} + \frac{1}{5} - \frac{1}{6} + \dots\right) = \frac{1}{2} \ln 2!
\end{aligned}$$
**荒唐！同一批数，仅仅换了一下排队顺序，总和凭空缩水了一半！**

为什么会这样？1854 年，27 岁的**伯恩哈德·黎曼（Bernhard Riemann）**在研究傅里叶三角级数收敛性时，一针见血地揭开了真相：
* 有些级数（如 $\sum \frac{(-1)^{n-1}}{n^2}$）哪怕把所有负号全都撕掉变成绝对值，总和依然有限——这种坚不可摧的收敛叫做**绝对收敛（Absolute Convergence）**，加法交换律在这里依然神圣不可侵犯；
* 而另一些级数（如交错调和级数）本身收敛，撕掉负号后却瞬间爆炸到 $+\infty$——这种靠正负号在悬崖边缘走钢丝才勉强维持的平衡，叫做**条件收敛（Conditional Convergence）**！它的正项总储备是 $+\infty$，负项总储备是 $-\infty$——等于你同时坐拥两座取之不尽的无限金库（正库和负库），只要你灵活调节从两个金库里取钱的节奏，就能让账户余额精准停在**任何你指定的实数 $L$** 上！

而在通往黎曼重排定理的路上，我们还将顺手收服处理任意变号级数的三大实用王牌：**Leibniz 交错判别法**、**分部求和公式（Summation by Parts）**，以及统治傅里叶级数与幂级数的 **Dirichlet 判别法**与 **Abel 判别法**！

---

## 2. 背景补给站：双射重排、正负部拆解与离散分部积分

> [!info]- 背景补给（代数与映射基础）：用正负部拆解把变号级数剖开看
> 1. **重排的严格定义**：回顾 [[ma-ch01-s02-sets-functions-and-cardinality|第 1.2 节]] 的双射概念。给定级数 $\sum_{n=1}^\infty a_n$ 与任意一个双射（置换）$\sigma: \mathbb{N} \to \mathbb{N}$，称新级数 $\sum_{n=1}^\infty a_{\sigma(n)}$ 为原级数的一个**重排（Rearrangement）**。双射确保了原级数的每一项都在新级数中**出现且仅出现一次**。
> 2. **正部与负部拆解（Positive & Negative Parts）**：对任意实数 $a_n$，定义两个非负数：
>
> $$
> a_n^+ := \max(a_n, 0) = \frac{|a_n| + a_n}{2} \ge 0, \qquad a_n^- := \max(-a_n, 0) = \frac{|a_n| - a_n}{2} \ge 0.
> $$
>
>    立刻有两条恒等式（请务必牢记！）：
>
> $$
> a_n = a_n^+ - a_n^-, \qquad |a_n| = a_n^+ + a_n^-.
> $$
>
> 3. **分部求和 = 离散版分部积分**：回忆微积分里的分部积分 $\int u\,dv = uv - \int v\,du$。在离散世界里，差分 $\Delta b_k = b_k - b_{k+1}$ 对应导数，累加 $A_k = \sum_{j=1}^k a_j$ 对应原函数，两者一搭档，就把一个难算的乘积级数 $\sum a_k b_k$ 转化为“有界部分和 $\times$ 单调趋零差分”！

---

## 3. 直觉与核心定义：绝对收敛、条件收敛与正负部发散引理

### 3.1 绝对收敛与条件收敛

> [!note] 定义 2.6.1（绝对收敛与条件收敛 / Absolute vs. Conditional Convergence）
> 给定任意实数项级数 $\sum_{n=1}^\infty a_n$：
> 1. 若正项级数 $\sum_{n=1}^\infty |a_n|$ 收敛，则称 $\sum_{n=1}^\infty a_n$ **绝对收敛（Converges Absolutely）**；
> 2. 若 $\sum_{n=1}^\infty a_n$ 收敛，但 $\sum_{n=1}^\infty |a_n|$ 发散，则称 $\sum_{n=1}^\infty a_n$ **条件收敛（Converges Conditionally）**。

> [!abstract] 定理 2.6.2（绝对收敛必收敛）
> 若级数 $\sum_{n=1}^\infty a_n$ 绝对收敛，则它必收敛，且满足无穷三角不等式 $\left|\sum_{n=1}^\infty a_n\right| \le \sum_{n=1}^\infty |a_n|$。

> [!example]- 正式证明（点击展开自测）
> 由 $\sum |a_n|$ 收敛，根据级数柯西准则（定理 2.5.2），对任意 $\varepsilon > 0$ 存在 $N \in \mathbb{N}$，使得对一切 $n > m \ge N$ 有 $\sum_{k=m+1}^n |a_k| < \varepsilon$。由有限三角不等式：
>
> $$
> \left|\sum_{k=m+1}^n a_k\right| \le \sum_{k=m+1}^n |a_k| < \varepsilon.
> $$
>
> 再次应用级数柯西准则，知 $\sum a_n$ 收敛！最后对有限部分和不等式 $\left|\sum_{k=1}^N a_k\right| \le \sum_{k=1}^N |a_k|$ 令 $N \to \infty$（保序性）即得无穷三角不等式。 $\blacksquare$

### 3.2 揭示条件收敛脆弱本质的钥匙：正负部双发散引理

> [!abstract] 引理 2.6.3（条件收敛的正负部双发散引理）
> 设 $\sum_{n=1}^\infty a_n$ **条件收敛**，记 $a_n^+ = \max(a_n, 0)$ 与 $a_n^- = \max(-a_n, 0)$。则两个正项级数**同时发散至正无穷**：
>
> $$
> \sum_{n=1}^\infty a_n^+ = +\infty \qquad \text{且} \qquad \sum_{n=1}^\infty a_n^- = +\infty.
> $$

> [!example]- 正式证明（点击展开自测）
> 用反证法。记部分和 $A_N = \sum_{n=1}^N a_n$，$P_N = \sum_{n=1}^N a_n^+$，$Q_N = \sum_{n=1}^N a_n^-$，$T_N = \sum_{n=1}^N |a_n|$。由恒等式 $a_n^+ = \frac{|a_n| + a_n}{2}$ 与 $a_n^- = \frac{|a_n| - a_n}{2}$，得
>
> $$
> P_N = \frac{1}{2}(T_N + A_N), \qquad Q_N = \frac{1}{2}(T_N - A_N).
> $$
>
> 因为 $\sum a_n$ 条件收敛，$(A_N)$ 收敛于有限实数 $S$，而正项部分和 $T_N \to +\infty$。因此
>
> $$
> \lim_{N\to\infty} P_N = \lim_{N\to\infty} \frac{1}{2}(T_N + A_N) = +\infty, \qquad \lim_{N\to\infty} Q_N = \lim_{N\to\infty} \frac{1}{2}(T_N - A_N) = +\infty.
> $$
>
> （直观理解：若正部有限而负部无限，总和就会掉进 $-\infty$；若两者都有限，绝对值之和也就有限了！唯有正负两个无底洞互相角力，才撑起条件收敛！） $\blacksquare$

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 Leibniz 交错级数判别法与截断误差界

> [!abstract] 定理 2.6.4（Leibniz 交错级数判别法 / Alternating Series Test）
> 设正实数序列 $(b_n)_{n=1}^\infty$ 满足：（i）**单调递减**：$b_1 \ge b_2 \ge b_3 \ge \dots \ge 0$；（ii）**趋于零**：$\lim_{n\to\infty} b_n = 0$。
> 则交错级数 $\sum_{n=1}^\infty (-1)^{n-1} b_n = b_1 - b_2 + b_3 - b_4 + \dots$ **收敛**于某个实数 $S$，且对任意 $N \in \mathbb{N}$，前 $N$ 项截断误差满足极简洁的**首漏项上界**：
>
> $$
> |S - S_N| \le b_{N+1}.
> $$

> [!tip] 草稿思维（Scratchwork：左右来回跳步的闭区间套！）
> 画出部分和 $S_1, S_2, S_3, S_4, \dots$ 在数轴上的落点，一秒就能看懂全部证明！
> * 从 $0$ 起跳，往右迈一步 $b_1$ 到 $S_1 = b_1$；
> * 往左回退一步 $b_2 \le b_1$ 到 $S_2 = b_1 - b_2$；
> * 再往右迈一步 $b_3 \le b_2$ 到 $S_3$（没能超过 $S_1$！）；
> * 再往左回退一步 $b_4 \le b_3$ 到 $S_4$（没能退过 $S_2$！）……
> 看看这串落点：$S_2 \le S_4 \le S_6 \le \dots \le S_5 \le S_3 \le S_1$！
> **闭区间 $[S_{2k}, S_{2k-1}]$ 竟然天然构成一列闭区间套！** 且区间宽度 $S_{2k-1} - S_{2k} = b_{2k} \to 0$！由 [[ma-ch02-s02-monotone-and-nested-intervals|闭区间套定理（NIP）]]，它们立刻锁死唯一极限 $S$，而且 $S$ 永远被夹在相邻两个部分和 $S_N$ 与 $S_{N+1}$ 之间，于是 $|S - S_N| \le |S_{N+1} - S_N| = b_{N+1}$！

> [!example]- 正式证明（点击展开自测）
> 记部分和 $S_n = \sum_{k=1}^n (-1)^{k-1} b_k$。考察偶数部分和 $S_{2k}$ 与奇数部分和 $S_{2k-1}$：
> * $S_{2k+2} - S_{2k} = b_{2k+1} - b_{2k+2} \ge 0$，故 $(S_{2k})$ 单调递增；
> * $S_{2k+1} - S_{2k-1} = -b_{2k} + b_{2k+1} \le 0$，故 $(S_{2k-1})$ 单调递减；
> * $S_{2k-1} - S_{2k} = b_{2k} \ge 0$，故 $S_{2k} \le S_{2k-1}$。
>
> 由此闭区间 $I_k = [S_{2k}, S_{2k-1}]$ 满足 $I_1 \supseteq I_2 \supseteq \dots$，且长度 $S_{2k-1} - S_{2k} = b_{2k} \to 0$。由闭区间套定理（定理 2.2.4），存在唯一实数 $S \in \bigcap_{k=1}^\infty I_k$，且 $\lim_{k\to\infty} S_{2k} = \lim_{k\to\infty} S_{2k-1} = S$。因为奇偶两子列收敛到同一极限 $S$，故整条部分和序列 $(S_n)$ 收敛于 $S$。
>
> **误差界**：对任意 $N \in \mathbb{N}$，
> * 若 $N = 2k$ 为偶数，因 $S_{2k} \le S \le S_{2k+1}$，有 $0 \le S - S_{2k} \le S_{2k+1} - S_{2k} = b_{2k+1}$；
> * 若 $N = 2k - 1$ 为奇数，因 $S_{2k} \le S \le S_{2k-1}$，有 $0 \le S_{2k-1} - S \le S_{2k-1} - S_{2k} = b_{2k}$。
>
> 两种情形合并，统一得到 $|S - S_N| \le b_{N+1}$。 $\blacksquare$

*(立得推论：交错调和级数 $\sum \frac{(-1)^{n-1}}{n}$ 与 Leibniz 圆周率级数 $\sum \frac{(-1)^{n-1}}{2n-1}$ 均条件收敛！)*

---

### 4.2 分部求和公式（Summation by Parts）与 Dirichlet / Abel 判别法

如果一个级数不是规规矩矩地“一正一负”交替（例如三角级数 $\sum_{n=1}^\infty \frac{\sin(n\theta)}{n}$，符号随 $\sin(n\theta)$ 周期性大段正、大段负波动！），Leibniz 判别法就失效了。此时需要请出 19 世纪两位大师联手打造的通用杀器——**分部求和 + Dirichlet/Abel 判别法**！

> [!abstract] 引理 2.6.5（Abel 分部求和公式 / Summation by Parts）
> 设 $(a_k), (b_k)$ 为任意两个实数序列，记部分和 $A_n = \sum_{k=1}^n a_k$（约定 $A_0 = 0$）。则对任意满足 $1 \le m \le n$ 的整数，恒有：
>
> $$
> \sum_{k=m}^n a_k b_k = A_n b_n - A_{m-1} b_m + \sum_{k=m}^{n-1} A_k (b_k - b_{k+1}).
> $$

> [!example]- 正式证明（2 行代数验算，点击展开自测）
> 利用 $a_k = A_k - A_{k-1}$（对 $k \ge 1$ 成立），错位拆开求和即可：
> $$\begin{aligned}
> \sum_{k=m}^n a_k b_k &= \sum_{k=m}^n (A_k - A_{k-1}) b_k = \sum_{k=m}^n A_k b_k - \sum_{j=m-1}^{n-1} A_j b_{j+1} \\
> &= A_n b_n - A_{m-1} b_m + \sum_{k=m}^{n-1} A_k (b_k - b_{k+1}). \qquad \blacksquare
> \end{aligned}$$

---

> [!abstract] 定理 2.6.6（Dirichlet 判别法与 Abel 判别法）
> 考察乘积型级数 $\sum_{n=1}^\infty a_n b_n$：
> 1. **（Dirichlet 判别法）** 若（i）部分和序列 $A_n = \sum_{k=1}^n a_k$ **有界**（存在 $M > 0$ 使一切 $|A_n| \le M$），且（ii）$(b_n)$ **单调**且 $\lim_{n\to\infty} b_n = 0$，则级数 $\sum_{n=1}^\infty a_n b_n$ 收敛！
> 2. **（Abel 判别法）** 若（i）级数 $\sum_{n=1}^\infty a_n$ **收敛**，且（ii）$(b_n)$ **单调有界**，则级数 $\sum_{n=1}^\infty a_n b_n$ 收敛！

> [!tip] 草稿思维（Scratchwork：分部求和如何把“非正项尾巴”一刀化成裂项相消！）
> 看 Dirichlet 判别法怎么借用引理 2.6.5 一招制敌！
> 不妨设 $b_k \downarrow 0$（若是递增趋零，前面加个负号即可）。此时所有差分 $b_k - b_{k+1} \ge 0$ **全是非负的**！
> 对引理 2.6.5 直接套绝对值三角不等式，并用 $|A_k| \le M$ 统一压住：
> $$\begin{aligned}
> \left|\sum_{k=m}^n a_k b_k\right| &\le |A_n|\,b_n + |A_{m-1}|\,b_m + \sum_{k=m}^{n-1} |A_k|\,(b_k - b_{k+1}) \\
> &\le M b_n + M b_m + M \underbrace{\sum_{k=m}^{n-1} (b_k - b_{k+1})}_{\text{裂项相消 } = \, b_m - b_n!!} = \mathbf{2 M b_m}!!
> \end{aligned}$$
> **天呐！$M b_n$ 竟然干干净净地互相抵消了！** 整段柯西尾巴的绝对值被一把压在 $2M b_m$ 下面！随着 $m \to \infty$，$b_m \to 0$，直接满足级数柯西准则！
> 至于 Abel 判别法？只要令 $b = \lim_{n\to\infty} b_n$（由 MCT 存在！），把 $a_n b_n$ 写成 $a_n(b_n - b) + b a_n$——前一半 $(b_n - b)$ 单调趋于 $0$ 且 $\sum a_n$ 部分和有界（收敛必有界！），直接调用 Dirichlet；后一半 $b \sum a_n$ 显然收敛！三行证毕！
>
> **经典实战威力（预告第 9 章傅里叶分析！）**：考虑三角级数 $\sum_{n=1}^\infty \frac{\sin(n\theta)}{n}$（$\theta \notin 2\pi\mathbb{Z}$）。用积化和差（乘上 $2\sin\frac{\theta}{2}$ 裂项！）立得：
>
> $$
> \left|\sum_{k=1}^n \sin(k\theta)\right| = \left|\frac{\cos\frac{\theta}{2} - \cos\!\left(n + \frac{1}{2}\right)\theta}{2\sin\frac{\theta}{2}}\right| \le \frac{1}{\left|\sin\frac{\theta}{2}\right|} = M(\theta)!
> $$
>
> 部分和有界，配上 $\frac{1}{n} \downarrow 0$，Dirichlet 判别法一秒证明 $\sum_{n=1}^\infty \frac{\sin(n\theta)}{n}$ 对**一切实数 $\theta$** 全部收敛！（同理 $\sum_{n=1}^\infty \frac{\cos(n\theta)}{n}$ 对一切 $\theta \notin 2\pi\mathbb{Z}$ 全部收敛！）

> [!example]- 正式证明（点击展开自测）
> **（1）Dirichlet 判别法**：不妨设 $(b_n)$ 单调递减且 $b_n \to 0$（从而 $b_n \ge 0$ 且 $b_k - b_{k+1} \ge 0$；若单调递增趋零，只需考虑 $(-b_n)$）。已知存在 $M > 0$ 使得对一切 $k \ge 0$ 有 $|A_k| \le M$（含 $A_0 = 0$）。
> 任取 $\varepsilon > 0$。因 $b_n \to 0$，存在 $N \in \mathbb{N}$ 使对一切 $m \ge N$ 有 $b_m < \frac{\varepsilon}{2M}$。
> 对一切 $n \ge m \ge N$，由引理 2.6.5 与三角不等式：
> $$\begin{aligned}
> \left|\sum_{k=m}^n a_k b_k\right| &= \left|A_n b_n - A_{m-1} b_m + \sum_{k=m}^{n-1} A_k (b_k - b_{k+1})\right| \\
> &\le |A_n| b_n + |A_{m-1}| b_m + \sum_{k=m}^{n-1} |A_k| (b_k - b_{k+1}) \\
> &\le M b_n + M b_m + M \sum_{k=m}^{n-1} (b_k - b_{k+1}) \\
> &= M b_n + M b_m + M(b_m - b_n) = 2M b_m < \varepsilon.
> \end{aligned}$$
> 由级数柯西准则（定理 2.5.2），$\sum_{n=1}^\infty a_n b_n$ 收敛。
>
> **（2）Abel 判别法**：因 $(b_n)$ 单调有界，由 MCT（定理 2.2.3）存在有限极限 $b = \lim_{n\to\infty} b_n$。令 $c_n = b_n - b$，则 $(c_n)$ 单调且 $\lim_{n\to\infty} c_n = 0$。又因 $\sum a_n$ 收敛，其部分和序列 $(A_n)$ 必有界（定理 2.1.5）。由刚证毕的 Dirichlet 判别法，$\sum_{n=1}^\infty a_n c_n$ 收敛。最后由线性性，
>
> $$
> \sum_{n=1}^\infty a_n b_n = \sum_{n=1}^\infty a_n c_n + b \sum_{n=1}^\infty a_n
> $$
>
> 必收敛！ $\blacksquare$

*(顺便一提：在 [[ma-ch02-s06-conditional-convergence-and-rearrangement|本节]] 刚才的 Leibniz 判别法，其实只是 Dirichlet 判别法取 $a_k = (-1)^{k-1}$（部分和只在 $0, 1$ 间跳动，有界！）的特例！而在 [[ma-ch07-s03-weierstrass-m-test-and-abel-dirichlet|第 7.3 节]] 中，这两个判别法还会原封不动地升级为函数项级数一致收敛的利器！)*

---

### 4.3 两个王国的分水岭：绝对收敛重排不变性 vs Riemann 重排定理

> [!abstract] 定理 2.6.7（绝对收敛级数的无条件重排不变性 / Unconditional Convergence）
> 若级数 $\sum_{n=1}^\infty a_n$ **绝对收敛**于 $S$，则它的**任意**重排 $\sum_{n=1}^\infty a_{\sigma(n)}$ 也绝对收敛，且其和**仍严格等于 $S$**！

> [!tip] 草稿思维（Scratchwork：把前 $N$ 项全部网罗进来！）
> 给定 $\varepsilon > 0$，因为 $\sum |a_n|$ 收敛，存在一条界线 $N$，使得原级数从第 $N+1$ 项往后的**绝对值总尾巴** $\sum_{k=N+1}^\infty |a_k| < \frac{\varepsilon}{2}$，并且前 $N$ 项和 $S_N$ 已经离 $S$ 不到 $\frac{\varepsilon}{2}$。
> 现在看重排序列 $\sigma(1), \sigma(2), \dots$：因为 $\sigma: \mathbb{N} \to \mathbb{N}$ 是双射，原级数的前 $N$ 个下标 $\{1, 2, \dots, N\}$ 迟早会在重排里全部登场！记它们全部登场完毕的时刻为 $M = \max\{\sigma^{-1}(1), \sigma^{-1}(2), \dots, \sigma^{-1}(N)\}$。
> 一旦你加到第 $m \ge M$ 项，重排部分和 $T_m = \sum_{j=1}^m a_{\sigma(j)}$ 减去原部分和 $S_N$ 时，**前 $N$ 项 $a_1, \dots, a_N$ 全都精确对消掉了**！剩下的项全都是原下标 $> N$ 的“尾巴碎屑”，它们的绝对值总和自然不超过整条绝对尾巴 $\sum_{k=N+1}^\infty |a_k| < \frac{\varepsilon}{2}$！完美闭合！

> [!example]- 正式证明（点击展开自测）
> 设 $\sum_{n=1}^\infty a_n = S$ 且 $\sum_{n=1}^\infty |a_n| < \infty$，设 $\sigma: \mathbb{N} \to \mathbb{N}$ 为任意双射，记 $S_N = \sum_{k=1}^N a_k$ 与 $T_m = \sum_{j=1}^m a_{\sigma(j)}$。
> 任取 $\varepsilon > 0$。因 $\sum |a_n|$ 收敛，由级数柯西准则，存在 $N \in \mathbb{N}$ 使对一切 $q > p \ge N$ 有 $\sum_{k=p+1}^q |a_k| < \frac{\varepsilon}{2}$（从而 $\sum_{k=N+1}^\infty |a_k| \le \frac{\varepsilon}{2}$，更严密地可取 $<\frac{\varepsilon}{3}$）；同时可将 $N$ 选大使得 $|S_N - S| < \frac{\varepsilon}{2}$。
>
> 因 $\sigma$ 是双射，每个 $k \in \{1, \dots, N\}$ 都有唯一的原像 $\sigma^{-1}(k) \in \mathbb{N}$。令
>
> $$
> M := \max\bigl\{\sigma^{-1}(1), \, \sigma^{-1}(2), \, \dots, \, \sigma^{-1}(N)\bigr\}.
> $$
>
> 那么对一切 $m \ge M$，集合 $\{\sigma(1), \sigma(2), \dots, \sigma(m)\}$ 完整包含 $\{1, 2, \dots, N\}$，且元素互不重复。因此差值 $T_m - S_N$ 是有限个下标严格大于 $N$ 的互异项 $a_k$ 之和：
>
> $$
> |T_m - S_N| = \left|\sum_{\substack{1 \le j \le m \\ \sigma(j) > N}} a_{\sigma(j)}\right| \le \sum_{\substack{1 \le j \le m \\ \sigma(j) > N}} |a_{\sigma(j)}| \le \sum_{k=N+1}^{K_{\max}} |a_k| < \frac{\varepsilon}{2}
> $$
>
> （其中 $K_{\max} = \max\{\sigma(1), \dots, \sigma(m)\}$）。于是对一切 $m \ge M$：
>
> $$
> |T_m - S| \le |T_m - S_N| + |S_N - S| < \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon.
> $$
>
> 故 $\sum_{n=1}^\infty a_{\sigma(n)} = S$。（同理对正项级数 $\sum |a_{\sigma(n)}|$ 应用完全相同的包含论证可得其仍收敛，故仍绝对收敛。） $\blacksquare$

---

现在，压轴大戏登场——**Riemann 重排定理的完整构造性证明**！

> [!abstract] 定理 2.6.8（Riemann 重排定理 / Riemann Rearrangement Theorem）
> 设级数 $\sum_{n=1}^\infty a_n$ **条件收敛**。则：
> 1. 对**任意预先指定的实数 $L \in \mathbb{R}$**，都存在双射 $\sigma: \mathbb{N} \to \mathbb{N}$，使得重排级数收敛于 $L$：
>
> $$
> \sum_{n=1}^\infty a_{\sigma(n)} = L.
> $$
>
> 2. 同样存在双射 $\sigma_+, \sigma_-$ 分别使重排级数发散至 $+\infty$ 或 $-\infty$；甚至给定任意 $-\infty \le \alpha \le \beta \le +\infty$，都存在重排使部分和序列满足 $\liminf T_m = \alpha$ 且 $\limsup T_m = \beta$！

> [!tip] 草稿思维（Scratchwork：两座无穷金库之间的“锯齿爬坡算法”！）
> 怎么亲手造出这条精准命中目标 $L$ 的双射 $\sigma$？思路直观得像小学生玩跷跷板，但有**三个极其关键的严密性细节**必须咬死！
>
> 1. **先把全体下标无遗漏地切成两列**：
>    * 按原始出现顺序，把所有**非负项**（$a_n \ge 0$，**特意把 $0$ 归进这里**，确保原序列里任何一项 $0$ 都不会被漏掉！）抽出来排成队列 $(p_1, p_2, p_3, \dots)$；
>    * 按原始出现顺序，把所有**严格负项**（$a_n < 0$）抽出来排成队列 $(q_1, q_2, q_3, \dots)$。
>    由引理 2.6.3（正负部双发散）和定理 2.5.2（$a_n \to 0$），我们坐拥四大法宝：
>
> $$
> \sum_{k=1}^\infty p_k = +\infty, \qquad \sum_{j=1}^\infty q_j = -\infty, \qquad \lim_{k\to\infty} p_k = 0, \qquad \lim_{j\to\infty} q_j = 0!
> $$
>
> 2. **锯齿贪心逼近策略（Zigzag Construction）**：
>    * **第 1 轮爬坡**：从 $p$ 队头依次取 $p_1, p_2, \dots, p_{m_1}$，**刚一严格超过 $L$ 就立刻刹车**（取最小的正整数 $m_1$ 使 $P_1 = \sum_{k=1}^{m_1} p_k > L$）！为什么一定能超过？因为 $\sum p_k = +\infty$！
>    * **第 1 轮下坡**：紧接着从 $q$ 队头依次取 $q_1, \dots, q_{k_1}$，**刚一严格跌破 $L$ 就立刻刹车**（取最小正整数 $k_1$ 使 $P_1 + \sum_{j=1}^{k_1} q_j < L$）！为什么一定能跌破？因为 $\sum q_j = -\infty$！
>    * **第 $r$ 轮循环**：每次从上一轮剩下的队头接着取，**至少取 1 项**正项爬过 $L$ 立刻刹车，再**至少取 1 项**负项跌破 $L$ 立刻刹车！
> 3. **检验三大铁律，做到滴水不漏**：
>    * **真的是双射吗？** 每一轮至少从 $p$ 队和 $q$ 队各顺次消费 $1$ 项（不回头、不跳号），所以 $m_r \ge r \to \infty$ 且 $k_r \ge r \to \infty$——每一个 $p_k$ 和每一个 $q_j$ 都**迟早且恰好被使用一次**！双射铁证如山！
>    * **过冲量有多大？** 在第 $r$ 轮爬坡刚冲过 $L$ 的那一刹那（刚加上 $p_{m_r}$），加上它之前的那个部分和还 $\le L$！所以这次冲过头最多超出了 $p_{m_r}$：$0 < T_{\text{峰}, r} - L \le p_{m_r}$！同理，刚跌破 $L$ 时最多低了 $|q_{k_r}|$：$0 < L - T_{\text{谷}, r} \le |q_{k_r}|$！
>    * **中间过程不会跑飞吗？** 爬坡途中每加一个 $p \ge 0$ 部分和单调上升，全部夹在上一轮的谷底 $T_{\text{谷}, r-1}$ 和本轮的峰顶 $T_{\text{峰}, r}$ 之间；下坡途中单调下降，全部夹在峰顶和谷底之间！因为 $p_{m_r} \to 0$ 且 $|q_{k_r}| \to 0$，所有波峰和波谷统统贴死 $L$，夹逼立得整条重排部分和 $T_n \to L$！

> [!example]- 正式证明（点击展开自测）
> **（1）构造收敛到任意有限实数 $L \in \mathbb{R}$ 的重排**：
> 将原序列下标集 $\mathbb{N}$ 划分为两个不相交集合：$I_+ = \{n \in \mathbb{N} : a_n \ge 0\}$ 与 $I_- = \{n \in \mathbb{N} : a_n < 0\}$。
> 由引理 2.6.3，$\sum_{n \in I_+} a_n = \sum a_n^+ = +\infty$ 且 $\sum_{n \in I_-} (-a_n) = \sum a_n^- = +\infty$，故 $I_+$ 与 $I_-$ 均为无限集。
> 按自然升序将 $I_+$ 排为 $i_1 < i_2 < \dots$，记 $p_k = a_{i_k} \ge 0$；将 $I_-$ 排为 $j_1 < j_2 < \dots$，记 $q_\ell = a_{j_\ell} < 0$。因原级数收敛，由定理 2.5.2 知 $a_n \to 0$，故子列满足
>
> $$
> \lim_{k\to\infty} p_k = 0, \qquad \lim_{\ell\to\infty} q_\ell = 0, \qquad \sum_{k=1}^\infty p_k = +\infty, \qquad \sum_{\ell=1}^\infty q_\ell = -\infty.
> $$
>
> **归纳构造锯齿块下标 $0 = m_0 < m_1 < m_2 < \dots$ 与 $0 = k_0 < k_1 < k_2 < \dots$**：
> * **第 1 轮**：因 $\sum_{k=1}^\infty p_k = +\infty$，存在最小的正整数 $m_1 \ge 1$ 使得
>
> $$
> U_1 := \sum_{k=1}^{m_1} p_k > L.
> $$
>
>   （注：若 $p_1 > L$ 则 $m_1 = 1$；否则 $m_1 \ge 2$ 且 $U_1 - p_{m_1} \le L$。）
>   再因 $\sum_{\ell=1}^\infty q_\ell = -\infty$，存在最小的正整数 $k_1 \ge 1$ 使得
>
> $$
> V_1 := U_1 + \sum_{\ell=1}^{k_1} q_\ell < L.
> $$
>
> * **第 $r$ 轮（$r \ge 2$）**：已知 $V_{r-1} < L$，因剩余正项级数 $\sum_{k=m_{r-1}+1}^\infty p_k = +\infty$，存在最小的整数 $m_r > m_{r-1}$ 使得
>
> $$
> U_r := V_{r-1} + \sum_{k=m_{r-1}+1}^{m_r} p_k > L.
> $$
>
>   随后因剩余负项级数 $\sum_{\ell=k_{r-1}+1}^\infty q_\ell = -\infty$，存在最小的整数 $k_r > k_{r-1}$ 使得
>
> $$
> V_r := U_r + \sum_{\ell=k_{r-1}+1}^{k_r} q_\ell < L.
> $$
>
> 按如下顺序排列全部项：
>
> $$
> p_1, \dots, p_{m_1}, \; q_1, \dots, q_{k_1}, \; p_{m_1+1}, \dots, p_{m_2}, \; q_{k_1+1}, \dots, q_{k_2}, \; \dots
> $$
>
> **验证双射性**：因为 $m_r \ge r \to \infty$ 且 $k_r \ge r \to \infty$，集合 $I_+$ 中的每个下标 $i_k$ 与 $I_-$ 中的每个下标 $j_\ell$ 都出现且仅出现一次，而 $I_+ \sqcup I_- = \mathbb{N}$，故这定义了一个严格的双射 $\sigma: \mathbb{N} \to \mathbb{N}$。
>
> **验证收敛于 $L$**：对一切 $r \ge 2$，由 $m_r$ 的最小性可知 $U_r - p_{m_r} \le L < U_r$（当 $m_r = m_{r-1}+1$ 时 $U_r - p_{m_r} = V_{r-1} < L$，同样成立！），故
>
> $$
> 0 < U_r - L \le p_{m_r}.
> $$
>
> 对称地，由 $k_r$ 的最小性可知 $V_r < L \le V_r - q_{k_r} = V_r + |q_{k_r}|$，故
>
> $$
> 0 < L - V_r \le |q_{k_r}|.
> $$
>
> 考察第 $r$ 轮（$r \ge 2$）中的任意一个部分和 $T_n$：
> * 若 $T_n$ 落在第 $r$ 轮爬坡段（加 $p_k \ge 0$ 的过程中），则单调地满足 $V_{r-1} \le T_n \le U_r$，故 $|T_n - L| \le \max(L - V_{r-1}, \, U_r - L) \le \max(|q_{k_{r-1}}|, \, p_{m_r})$；
> * 若 $T_n$ 落在第 $r$ 轮下坡段（加 $q_\ell < 0$ 的过程中），则单调地满足 $V_r \le T_n \le U_r$，故 $|T_n - L| \le \max(U_r - L, \, L - V_r) \le \max(p_{m_r}, \, |q_{k_r}|)$。
>
> 任取 $\varepsilon > 0$。因 $p_k \to 0$ 且 $q_\ell \to 0$，且 $m_r \to \infty, \, k_r \to \infty$，存在 $R \ge 2$ 使对一切 $r \ge R$ 有 $p_{m_r} < \varepsilon$ 且 $|q_{k_{r-1}}| < \varepsilon$ 与 $|q_{k_r}| < \varepsilon$。于是从第 $R$ 轮开始的所有部分和 $T_n$ 均满足 $|T_n - L| < \varepsilon$！即 $\sum_{n=1}^\infty a_{\sigma(n)} = L$！
>
> **（2）构造发散至 $+\infty$ 的重排（3 行搞定！）**：
> 第 $r$ 轮时，从剩余正项队头取足够多项使当前累计和 $> r + |q_r|$，随后紧跟**唯一一项**负项 $q_r$！如此每一轮消耗完 $q_r$ 后总和仍严格大于 $r$，整个第 $r+1$ 轮爬坡期间部分和永远 $> r$，且所有 $p_k, q_r$ 均无一遗漏恰好使用一次，故部分和 $T_n \to +\infty$！（发散至 $-\infty$ 与在 $[\alpha, \beta]$ 间振荡的构造完全对称：把爬坡目标设为 $\beta$、下坡目标设为 $\alpha$ 即可！） $\blacksquare$

---

## 5. 现实应用与计算建模：晶体马德隆常数、傅里叶级数与并行求和顺序

条件收敛与重排绝不是纯数学家的魔术表演，它在物理学与高性能计算里真真切切地引发过深刻危机：

1. **凝聚态物理的马德隆常数（Madelung Constant）**：计算三维食盐（$\text{NaCl}$）晶格中一个钠离子受到无穷远处所有正负离子的静电势能，会导出三维条件收敛级数

$$
M = \sum_{(i,j,k) \neq (0,0,0)} \frac{(-1)^{i+j+k}}{\sqrt{i^2 + j^2 + k^2}}.
$$

   如果你按“半径递增的球壳”求和，级数居然**发散**！如果你按“边长递增的立方体壳”求和，它收敛到约 $-1.747565$；如果你按扁平长方体壳求和，会算出**完全不同的数值**！这正是 Riemann 重排定理在物理世界的回响（物理上对应晶体表面极化电荷不同，工程上采用 **Ewald 求和法**将其拆成两个绝对收敛的指数衰减级数！）。
2. **傅里叶分析与信号重建**：在 [[ma-ch09-s02-dirichlet-fejer-and-convergence|第 9.2 节：傅里叶级数收敛性]] 中，方波信号的傅里叶展开 $\frac{4}{\pi}\sum_{k=0}^\infty \frac{\sin((2k+1)x)}{2k+1}$ 正是一个条件收敛级数！Dirichlet 判别法保证它在非跳变点处处收敛，却也因为不是绝对收敛，才在跳变点催生了著名的 **Gibbs 过冲现象**。
3. **跨书桥梁——一致收敛与幂级数边界**：本节的 Abel 与 Dirichlet 判别法将在 [[ma-ch07-s03-weierstrass-m-test-and-abel-dirichlet|第 7.3 节]] 升级为函数项级数判别法，并直接支撑 [[ma-ch08-s01-radius-of-convergence-and-abel|第 8.1 节：Abel 径向极限定理]]（解释为什么由 $\ln(1+x) = \sum (-1)^{n-1}\frac{x^n}{n}$ 在边界 $x = 1$ 处能合法推出交错调和级数的精确和等于 $\ln 2$！）。

### Python 实战：亲手运行 Riemann 重排构造机，把交错调和级数精准“捏”成 $\pi$、$0$ 和 $-1.5$！

下面我们直接把定理 2.6.8 的构造性证明写成 Python 函数，喂给它原始和为 $\ln 2 \approx 0.693147$ 的交错调和级数，亲眼看着同一批数在你的指挥下精准奔向 $L = \pi$、$L = 0$ 与 $L = -1.5$，顺带验证 Dirichlet 的经典比例公式 $\ln 2 + \frac{1}{2}\ln(p/q)$！

```python
import math
import numpy as np
import matplotlib.pyplot as plt

def riemann_rearrange_alt_harmonic(target, max_terms=20000):
    """
    Riemann 重排定理构造性算法：
    将交错调和级数 1 - 1/2 + 1/3 - 1/4 + ... 重排使其收敛到任意目标实数 target。
    """
    pos_idx = 1  # 正项：1/1, 1/3, 1/5, ... -> 1 / (2*pos_idx - 1)
    neg_idx = 1  # 负项：-1/2, -1/4, -1/6, ... -> -1 / (2*neg_idx)
    s = 0.0
    history = []
    crossings = 0

    while len(history) < max_terms:
        # 爬坡阶段：持续加正项直到严格超过 target
        while s <= target and len(history) < max_terms:
            s += 1.0 / (2 * pos_idx - 1)
            pos_idx += 1
            history.append(s)
        if len(history) < max_terms:
            crossings += 1
        # 下坡阶段：持续加负项直到严格低于 target
        while s >= target and len(history) < max_terms:
            s -= 1.0 / (2 * neg_idx)
            neg_idx += 1
            history.append(s)
        if len(history) < max_terms:
            crossings += 1

    return np.array(history), pos_idx - 1, neg_idx - 1, crossings

print("=== 实验 1：Riemann 重排构造机（交错调和级数原始和 = ln 2 ≈ 0.693147） ===")
targets = [math.pi, 0.0, -1.5]
histories = {}
for L in targets:
    hist, n_pos, n_neg, cross = riemann_rearrange_alt_harmonic(L, max_terms=20000)
    histories[L] = hist
    # 理论正负项消耗比 p/q = exp(2*(L - ln 2))
    theory_ratio = math.exp(2.0 * (L - math.log(2.0)))
    print(
        f"目标 L = {L:+8.5f} | 20000 项后部分和 = {hist[-1]:+9.6f} | 误差 = {abs(hist[-1]-L):.3e} | "
        f"穿越 {cross:4d} 次 | 正/负项比 = {n_pos/n_neg:7.3f} (理论 {theory_ratio:7.3f})"
    )

print("\n=== 实验 2：Dirichlet 固定比例重排（每 p 个正项配 q 个负项） ===")
N_blocks = 20000
for p, q in [(1, 1), (1, 2), (4, 1), (1, 4)]:
    pos_terms = 1.0 / (2.0 * np.arange(1, p * N_blocks + 1) - 1.0)
    neg_terms = -1.0 / (2.0 * np.arange(1, q * N_blocks + 1))
    s_pq = float(np.sum(pos_terms) + np.sum(neg_terms))
    exact_pq = math.log(2.0) + 0.5 * math.log(p / q)
    print(f"p={p}, q={q} -> 实测部分和 = {s_pq:+.6f} | 理论值 ln(2) + 0.5*ln(p/q) = {exact_pq:+.6f}")

# 绘制前 1200 项重排轨迹
plt.figure(figsize=(8.5, 4.3))
for L, color, label in [
    (math.pi, "crimson", r"重排目标 $L = \pi \approx 3.1416$"),
    (0.0, "royalblue", r"重排目标 $L = 0$"),
    (-1.5, "seagreen", r"重排目标 $L = -1.5$"),
]:
    plt.plot(histories[L][:1200], color=color, lw=1.3, label=label)
    plt.axhline(L, color=color, ls=":", alpha=0.6)

# 同时画原始自然顺序
n_nat = np.arange(1, 1201)
s_nat = np.cumsum(((-1.0) ** (n_nat - 1)) / n_nat)
plt.plot(s_nat, color="black", ls="--", lw=1.1, label=r"自然顺序 $\ln 2 \approx 0.6931$")
plt.xlabel("已累加项数 N")
plt.ylabel("重排部分和")
plt.title("Riemann 重排定理实证：同一批数，指哪打哪")
plt.legend(fontsize=8.5, loc="center right")
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 实验 1：Riemann 重排构造机（交错调和级数原始和 = ln 2 ≈ 0.693147） ===
目标 L = +3.14159 | 20000 项后部分和 = +3.140884 | 误差 = 7.089e-04 | 穿越  296 次 | 正/负项比 = 134.135 (理论 133.873)
目标 L = +0.00000 | 20000 项后部分和 = -0.000016 | 误差 = 1.562e-05 | 穿越 7999 次 | 正/负项比 =   0.250 (理论   0.250)
目标 L = -1.50000 | 20000 项后部分和 = -1.499755 | 误差 = 2.450e-04 | 穿越  493 次 | 正/负项比 =   0.012 (理论   0.012)

=== 实验 2：Dirichlet 固定比例重排（每 p 个正项配 q 个负项） ===
p=1, q=1 -> 实测部分和 = +0.693135 | 理论值 ln(2) + 0.5*ln(p/q) = +0.693147
p=1, q=2 -> 实测部分和 = +0.346567 | 理论值 ln(2) + 0.5*ln(p/q) = +0.346574
p=4, q=1 -> 实测部分和 = +1.386282 | 理论值 ln(2) + 0.5*ln(p/q) = +1.386294
p=1, q=4 -> 实测部分和 = -0.000003 | 理论值 ln(2) + 0.5*ln(p/q) = +0.000000
```

> [!note] 惊人的定量规律：重排代价的指数爆炸！
> 仔细看实验 1 最后一列的**正/负项消耗比**：
> * 要让交错调和级数收敛到 $0$，每消耗 $1$ 个正项要配 $4$ 个负项（$p/q = \frac{1}{4} = 0.250$），与实验 2 的 $p=1, q=4$ 精确印证！
> * 要让它爬到 $\pi \approx 3.14159$，平均每吃 $1$ 个负项就得猛灌 $e^{2(\pi - \ln 2)} = \frac{1}{4} e^{2\pi} \approx \mathbf{133.873}$ 个正项（实测 `134.135`）！
> * **思考一下为什么这也能让人直观看到“发散的快慢”**：如果你想把交错调和级数重排到 $L = 100$，理论上完全可行——但为了首次越过 $100$，你需要先消耗约 $\frac{1}{4} e^{200} \approx 1.8 \times 10^{86}$ 个正项，比整个可观测宇宙里的原子总数还要多！数学存在性与计算可行性之间的鸿沟，在此展现得淋漓尽致。

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 判定下列级数是**绝对收敛**、**条件收敛**还是**发散**：
   * (a) $\sum_{n=1}^\infty \frac{(-1)^n}{\sqrt{n}}$；
   * (b) $\sum_{n=2}^\infty \frac{(-1)^n}{n (\ln n)^2}$；
   * (c) $\sum_{n=1}^\infty \frac{\cos(n^2)}{n^2}$；
   * (d) $\sum_{n=1}^\infty \frac{\sin(n)}{n}$。
2. 考察交错级数 $\sum_{n=1}^\infty (-1)^{n-1} b_n$，其中奇数项 $b_{2k-1} = \frac{1}{k}$，偶数项 $b_{2k} = \frac{1}{k^2}$。显然 $b_n > 0$ 且 $b_n \to 0$，但级数发散！请说明它违反了 Leibniz 判别法（定理 2.6.4）的哪一条，并严格证明其发散。

### B. 严格证明
3. **（Dirichlet 固定比例重排公式的严格证明！）** 利用第 2.5 节的 Euler-Mascheroni 渐近式 $H_N = \ln N + \gamma + o(1)$，严格证明：若将交错调和级数按“每取 $p$ 个正项紧跟 $q$ 个负项”重排，其收敛极限精确等于

$$
\ln 2 + \frac{1}{2} \ln\!\left(\frac{p}{q}\right).
$$
   > [!tip]- 思路提示
   > 写第 $N$ 块后的部分和：前 $pN$ 个奇数倒数之和 $= H_{2pN} - \frac{1}{2} H_{pN}$，减去前 $qN$ 个偶数倒数之和 $\frac{1}{2} H_{qN}$！代入 $H_M = \ln M + \gamma + o(1)$，所有 $\ln N$ 与 $\gamma$ 奇迹般全部抵消！
4. **（无条件收敛 = 绝对收敛）** 结合定理 2.6.7 与定理 2.6.8，简述为什么在实数域 $\mathbb{R}$ 中，**“级数的任意重排都收敛”当且仅当“该级数绝对收敛”**！
5. **（Dirichlet 判别法的经典三角应用）**
   * (a) 用三角积化和差恒等式证明：对任意 $\theta \notin 2\pi \mathbb{Z}$ 与任意 $n \in \mathbb{N}$，

$$
\sum_{k=1}^n \cos(k\theta) = \frac{\sin\!\left(\left(n + \frac{1}{2}\right)\theta\right) - \sin\frac{\theta}{2}}{2\sin\frac{\theta}{2}}, \qquad \left|\sum_{k=1}^n \cos(k\theta)\right| \le \frac{1}{\left|\sin\frac{\theta}{2}\right|};
$$

   * (b) 由此证明对任意 $p > 0$ 与 $\theta \notin 2\pi\mathbb{Z}$，级数 $\sum_{n=1}^\infty \frac{\cos(n\theta)}{n^p}$ 收敛；
   * (c) 进一步证明：当 $0 < p \le 1$ 时，$\sum_{n=1}^\infty \frac{\sin(n)}{n^p}$ **条件收敛**（提示：利用 $|\sin n| \ge \sin^2 n = \frac{1 - \cos(2n)}{2}$ 证明 $\sum \frac{|\sin n|}{n^p}$ 发散！）。
6. **（挑战题：有限位移重排不改条件收敛和）** 设 $\sum a_n$ 是任意收敛级数（哪怕只是条件收敛！），如果双射 $\sigma: \mathbb{N} \to \mathbb{N}$ 满足**有界位移条件**：存在常数 $K \in \mathbb{N}$ 使得对一切 $n \in \mathbb{N}$ 均有 $|\sigma(n) - n| \le K$。证明重排级数 $\sum a_{\sigma(n)}$ 仍收敛且和保持不变！
   > [!tip]- 思路提示
   > 比较 $T_m$ 与 $S_m$：因 $|\sigma(j) - j| \le K$，在差值 $T_m - S_m$ 里能幸存下来的项的下标全落在区间 $[m - K, \, m + K]$ 内——至多只有 $2K$ 项！而原级数收敛有 $a_n \to 0$，所以至多 $2K$ 个趋零项之和必趋于 $0$！

### C. 计算建模实验
7. **（振荡重排实验）** 修改本节的 `riemann_rearrange_alt_harmonic` 函数，实现定理 2.6.8（2）中的**双界振荡重排**：让重排部分和在 $\alpha = -1.0$ 与 $\beta = +2.0$ 之间来回震荡（每次爬坡越过 $\beta = +2.0$ 后转向，下坡跌破 $\alpha = -1.0$ 后再转向），绘制前 5000 项的部分和轨迹，并计算验证它的 $\limsup \approx +2.0$、$\liminf \approx -1.0$！

---

## 下节预告

至此，第 2 章关于序列与级数的纯理论大厦已经全线竣工！但在真实的科学与工程计算里，问“收不收敛”只是上半场；真正决定算法生死的下半场问题是：**收敛得有多快？需要算 50 亿步，还是只需 5 步？**

请进入本章收官的计算建模专题 [[ma-ch02-s07-modeling-convergence-rates|第 2.7 节：计算建模——收敛阶、牛顿法二次收敛与 Aitken 序列加速]]，打通从实分析序列极限到现代数值分析与连续优化算法（梯度下降 vs 牛顿法 vs 拟牛顿法）的高速公路！
