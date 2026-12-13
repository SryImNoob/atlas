---
title: "2.5 正项级数与敛散判别法"
book: mathematical-analysis
part: "Part I"
chapter: "02"
section: "05"
type: section
mastery: todo
aliases:
  - "Infinite Series"
  - "Convergence Tests"
  - "Harmonic Series"
  - "Cauchy Condensation Test"
  - "Raabe's Test"
  - "正项级数判别法"
prerequisites:
  - "[[ma-ch02-s02-monotone-and-nested-intervals]]"
  - "[[ma-ch02-s03-subsequences-and-bolzano-weierstrass]]"
  - "[[ma-ch02-s04-cauchy-sequences-and-equivalences]]"
bridges:
  - "[[ma-ch02-s06-conditional-convergence-and-rearrangement]]"
  - "[[ma-ch06-s04-improper-integrals-and-gamma]]"
  - "[[ma-ch08-s01-radius-of-convergence-and-abel]]"
  - "[[do-ch12-s01-greedy-and-metric-tsp-christofides]]"
tags:
  - math/analysis
  - math/series
  - math/convergence-tests
updated: 2026-12-11
---

# 第 2 章 第 5 节：正项级数与敛散判别全集（Infinite Series and Positive-Term Tests）

> [!quote] Niels Henrik Abel（1826，致导师 Holmboe 的信）
> “发散级数是魔鬼的发明，把任何证明建立在它们之上都是一种耻辱。只要动用发散级数，你可以从它推导出任何你想要的东西——这制造了无数荒谬与悖论。”

---

## 1. 历史与现实引子：1350 年的中世纪奇迹与“加不完的微尘”

把无穷多个正数加在一起，结果到底是有限的，还是无穷大？

早在微积分诞生前整整三百多年，大约公元 **1350 年**，法国巴黎大学的学者、后来出任利雪主教的**尼科尔·奥雷姆（Nicole Oresme）**，就盯上了数学史上最著名的一串分数——**调和级数（Harmonic Series）**：

$$
1 + \frac{1}{2} + \frac{1}{3} + \frac{1}{4} + \frac{1}{5} + \frac{1}{6} + \frac{1}{7} + \frac{1}{8} + \dots = \sum_{n=1}^\infty \frac{1}{n}.
$$

它的每一项都在稳步缩向零（第 1000 万项只剩 $10^{-7}$！），直观上你很可能会赌它最终停在某个有限数。然而奥雷姆用了一招至今仍让数学家拍案叫绝的**2 的幂次分组法**：

$$
1 + \frac{1}{2} + \underbrace{\left(\frac{1}{3} + \frac{1}{4}\right)}_{> \frac{1}{4} + \frac{1}{4} = \frac{1}{2}} + \underbrace{\left(\frac{1}{5} + \frac{1}{6} + \frac{1}{7} + \frac{1}{8}\right)}_{> 4 \times \frac{1}{8} = \frac{1}{2}} + \underbrace{\left(\frac{1}{9} + \dots + \frac{1}{16}\right)}_{> 8 \times \frac{1}{16} = \frac{1}{2}} + \dots
$$

每一组括号之和都严格大于 $\frac{1}{2}$！于是只要往后加 $2^k$ 项，总和就严格超过 $1 + \frac{k}{2} \to +\infty$！调和级数竟然**发散到正无穷**！

到了 18 世纪，欧拉（Leonhard Euler）以惊人的直觉用无穷级数算出了 $\sum_{n=1}^\infty \frac{1}{n^2} = \frac{\pi^2}{6}$（巴塞尔问题），但也引发了大量对发散级数（如 $1 - 1 + 1 - 1 + \dots$）的混乱争吵。直到 19 世纪 20 年代，柯西（Cauchy）和阿贝尔（Abel）痛下决心划清红线：**无穷级数根本不是字面意义上“把无穷个数同时加起来”——它严格地定义为“前 $N$ 项部分和序列 $(S_N)$ 的极限”！**

这一定义看似朴素，却直接把前四节磨砺好的全部序列工具——**单调有界定理（MCT）**、**上下极限（$\limsup/\liminf$）**与**柯西收敛准则（CC）**——无缝接入了无穷级数的战场。本节专攻**正项级数（$a_n \ge 0$）**，从最粗放的比较判别法，一路精雕细琢到打破比值极限等于 $1$ 僵局的 **Raabe 判别法**！

---

## 2. 背景补给站：部分和、等比级数与裂项相消

> [!info]- 背景补给（级数基本功）：两类能直接算出精确和的“黄金基准级数”
> 1. **几何（等比）级数（Geometric Series）**：对任意公比 $r \in \mathbb{R}$（$r \neq 1$），前 $N$ 项部分和为
>
> $$
> S_N = \sum_{n=0}^{N-1} r^n = \frac{1 - r^N}{1 - r}.
> $$
>
>    当 $|r| < 1$ 时 $r^N \to 0$，故级数收敛且 $\sum_{n=0}^\infty r^n = \frac{1}{1 - r}$；当 $|r| \ge 1$ 时通项 $r^n \not\to 0$，级数发散！**等比级数是比值判别法和根值判别法背后唯一的度量尺。**
> 2. **裂项相消级数（Telescoping Series）**：例如 $\sum_{n=1}^\infty \frac{1}{n(n+1)}$，因 $\frac{1}{n(n+1)} = \frac{1}{n} - \frac{1}{n+1}$，部分和瞬间坍缩为 $S_N = 1 - \frac{1}{N+1} \to 1$！（下面证明 Raabe 判别法时，我们将再次见证裂项相消的魔法！）
> 3. **尾部不变性与线性性**：改变级数前有限多项不影响级数敛散性（只改变和的值）；若 $\sum a_n = A$ 且 $\sum b_n = B$，则 $\sum (\alpha a_n + \beta b_n) = \alpha A + \beta B$。

---

## 3. 直觉与核心定义：无穷级数、柯西准则与正项结构优势

### 3.1 无穷级数的基本定义与必要条件

> [!note] 定义 2.5.1（无穷级数的收敛与发散 / Infinite Series）
> 给定实数序列 $(a_n)_{n=1}^\infty$，称形式表达式 $\sum_{n=1}^\infty a_n$ 为一个**数项级数**。定义它的第 $N$ 个**部分和（Partial Sum）**为
>
> $$
> S_N = \sum_{n=1}^N a_n = a_1 + a_2 + \dots + a_N.
> $$
>
> 若部分和序列 $(S_N)_{N=1}^\infty$ 收敛于有限实数 $S \in \mathbb{R}$，则称级数 $\sum_{n=1}^\infty a_n$ **收敛（Converges）**，并称 $S$ 为级数的**和**，记作 $\sum_{n=1}^\infty a_n = S$；否则称级数**发散（Diverges）**。

把 [[ma-ch02-s04-cauchy-sequences-and-equivalences|定理 2.4.3（柯西收敛准则）]] 直接翻译给部分和序列 $(S_N)$，立刻得到级数的内蕴判据与第一道安检门：

> [!abstract] 定理 2.5.2（级数的柯西准则与通项趋零必要条件）
> 1. **（级数柯西准则）** $\sum_{n=1}^\infty a_n$ 收敛 **当且仅当** 对任意 $\varepsilon > 0$，存在 $N \in \mathbb{N}$，使得对一切 $n > m \ge N$ 均有
>
> $$
> \left|\sum_{k=m+1}^n a_k\right| = |S_n - S_m| < \varepsilon.
> $$
>
> 2. **（通项趋零必要条件 / $n$-th Term Test）** 若 $\sum_{n=1}^\infty a_n$ 收敛，则必有 $\lim_{n\to\infty} a_n = 0$。（逆否命题：若 $a_n \not\to 0$，则 $\sum a_n$ **必然发散**！）

> [!example]- 正式证明（点击展开自测）
> （1）直接对部分和序列 $(S_N)$ 应用定理 2.4.3 即得（注意 $S_n - S_m = \sum_{k=m+1}^n a_k$）。
> （2）若 $\sum a_n$ 收敛于 $S$，则 $a_n = S_n - S_{n-1} \to S - S = 0$（或者在（1）中直接取 $n = m + 1$ 得 $|a_{m+1}| < \varepsilon$）。 $\blacksquare$

> [!warning] 千古第一易错坑：$a_n \to 0$ 绝不保证级数收敛！
> Oresme 在 1350 年已经用调和级数 $\sum \frac{1}{n}$ 给了最响亮的耳光：通项 $\frac{1}{n} \to 0$，但级数发散至 $+\infty$！通项趋零只是收敛的**安检门槛**，过不了门槛一定发散；过了门槛，真正的较量才刚刚开始——**你必须判断 $a_n$ 趋于零的速度够不够快！**

### 3.2 正项级数的终极结构优势：MCT 一剑封喉

如果级数的每一项都非负（$a_n \ge 0$，称为**正项级数 / Non-negative Series**），部分和序列满足 $S_{N+1} = S_N + a_{N+1} \ge S_N$——它**天生单调递增**！由 [[ma-ch02-s02-monotone-and-nested-intervals|定理 2.2.3（单调有界定理）]]，立刻得出：

> **正项级数 $\sum_{n=1}^\infty a_n$（$a_n \ge 0$）收敛 $\iff$ 其部分和序列 $(S_N)$ 有上界！**
> （若无上界，则只有一种死法：发散至 $+\infty$，不可能发生振荡！）

这正是正项级数拥有如此庞大“比较判别工具箱”的底层原因：**你根本不用去猜和是多少，只需想办法找一个更大的收敛级数压住它（证明有上界），或找一个更小的发散级数顶起它（证明无上界）！**

---

## 4. 核心定理：草稿思维 + 严密证明（正项级数判别全集）

### 4.1 比较判别法与极限比较判别法

> [!abstract] 定理 2.5.3（比较判别法与极限比较判别法 / Comparison & Limit Comparison Tests）
> 设 $a_n \ge 0, \, b_n > 0$（对充分大的 $n$ 成立）：
> 1. **（直接比较）** 若存在常数 $C > 0$ 与 $N_0 \in \mathbb{N}$ 使一切 $n \ge N_0$ 满足 $a_n \le C b_n$：
>    * 若 $\sum b_n$ 收敛，则 $\sum a_n$ 收敛；
>    * 若 $\sum a_n$ 发散，则 $\sum b_n$ 发散。
> 2. **（极限比较）** 设极限 $L = \lim_{n\to\infty} \frac{a_n}{b_n}$ 存在（允许 $L = +\infty$）：
>    * 若 $0 < L < +\infty$，则 $\sum a_n$ 与 $\sum b_n$ **同敛散**；
>    * 若 $L = 0$ 且 $\sum b_n$ 收敛，则 $\sum a_n$ 收敛；
>    * 若 $L = +\infty$ 且 $\sum b_n$ 发散，则 $\sum a_n$ 发散。

> [!example]- 正式证明（点击展开自测）
> **（1）直接比较**：由尾部不变性不妨设 $N_0 = 1$。记 $A_N = \sum_{n=1}^N a_n$，$B_N = \sum_{n=1}^N b_n$。则 $A_N \le C B_N$。若 $\sum b_n$ 收敛，则 $(B_N)$ 有上界 $M$，从而 $(A_N)$ 有上界 $CM$，由 MCT 知 $\sum a_n$ 收敛；逆否命题即为发散情形。
>
> **（2）极限比较**：
> * 当 $0 < L < +\infty$ 时，取 $\varepsilon = \frac{L}{2} > 0$，存在 $N_0$ 使一切 $n \ge N_0$ 有 $\frac{L}{2} < \frac{a_n}{b_n} < \frac{3L}{2}$，即 $\frac{L}{2} b_n < a_n < \frac{3L}{2} b_n$，两次调用（1）即得两者同敛散；
> * 当 $L = 0$ 时，取 $\varepsilon = 1$，存在 $N_0$ 使 $n \ge N_0$ 时 $a_n \le b_n$，由（1）即得；
> * 当 $L = +\infty$ 时，存在 $N_0$ 使 $n \ge N_0$ 时 $a_n \ge b_n$，由（1）即得。 $\blacksquare$

---

### 4.2 柯西凝聚判别法（Oresme 分组术的终极升华！）

Oresme 用 $2^k$ 分组秒杀了调和级数；470 年后，柯西发现这招对**任何单调递减正项级数**都百发百中！

> [!abstract] 定理 2.5.4（柯西凝聚判别法 / Cauchy Condensation Test）
> 设 $(a_n)_{n=1}^\infty$ **单调递减且非负**（$a_1 \ge a_2 \ge a_3 \ge \dots \ge 0$）。那么原级数与其“2 进制抽样加权级数”同敛散：
>
> $$
> \sum_{n=1}^\infty a_n \text{ 收敛} \iff \sum_{k=0}^\infty 2^k a_{2^k} \text{ 收敛}.
> $$

> [!tip] 草稿思维（Scratchwork：把第 $k$ 块打包成 $2^k$ 份！）
> 把原级数按 $2$ 的幂次分块：第 $k$ 块包含 $2^k$ 个元素，从 $a_{2^k}$ 到 $a_{2^{k+1}-1}$。
> 因为序列**单调递减**：
> * 块里**最大**的是头项 $a_{2^k}$，所以整块之和 $\le 2^k a_{2^k}$；
> * 块里**最小**的比下一块头项 $a_{2^{k+1}}$ 还大，所以整块之和 $\ge 2^k a_{2^{k+1}} = \frac{1}{2} \cdot 2^{k+1} a_{2^{k+1}}$！
> 也就是说，原级数的部分和与凝聚级数 $T_m = \sum_{k=0}^m 2^k a_{2^k}$ 之间只差一个常数因子 $2$！
>
> **立竿见影的核弹级推论（连微积分都不需要！）**：
> 1. **$p$-级数黄金标尺**：$\sum_{n=1}^\infty \frac{1}{n^p}$（$p > 0$）。凝聚后变成等比级数 $\sum_{k=0}^\infty 2^k \cdot \frac{1}{(2^k)^p} = \sum_{k=0}^\infty \left(2^{1-p}\right)^k$！它收敛 $\iff 2^{1-p} < 1 \iff \mathbf{p > 1}$！（三行证明整个 $p$-级数家族！）
> 2. **Bertrand 对数标尺**：$\sum_{n=2}^\infty \frac{1}{n (\ln n)^p}$。凝聚后变成 $\sum_{k=1}^\infty 2^k \cdot \frac{1}{2^k (k \ln 2)^p} = \frac{1}{(\ln 2)^p} \sum_{k=1}^\infty \frac{1}{k^p}$！立刻得出它收敛 $\iff \mathbf{p > 1}$！（例如 $\sum \frac{1}{n \ln n}$ 发散，$\sum \frac{1}{n (\ln n)^2}$ 收敛！）

> [!example]- 正式证明（点击展开自测）
> 记 $S_N = \sum_{n=1}^N a_n$，$T_m = \sum_{k=0}^m 2^k a_{2^k}$。因各项非负，只需证明 $(S_N)$ 有上界 $\iff$ $(T_m)$ 有上界。
>
> **（1）若 $\sum 2^k a_{2^k}$ 收敛**：对任意 $N \in \mathbb{N}$，取 $m$ 使 $N < 2^{m+1}$。按 $2^k$ 分块并利用 $a_n$ 单调递减：
> $$\begin{aligned}
> S_N &\le S_{2^{m+1}-1} = a_1 + (a_2 + a_3) + (a_4 + a_5 + a_6 + a_7) + \dots + \sum_{j=2^m}^{2^{m+1}-1} a_j \\
> &\le a_1 + 2 a_2 + 4 a_4 + \dots + 2^m a_{2^m} = T_m.
> \end{aligned}$$
> 因 $(T_m)$ 有上界，故 $(S_N)$ 有上界，$\sum a_n$ 收敛。
>
> **（2）若 $\sum a_n$ 收敛**：对任意 $m \ge 1$，把 $S_{2^m}$ 从 $a_3$ 开始向左靠齐分块：
> $$\begin{aligned}
> S_{2^m} &= a_1 + a_2 + (a_3 + a_4) + (a_5 + \dots + a_8) + \dots + \sum_{j=2^{m-1}+1}^{2^m} a_j \\
> &\ge \frac{1}{2} a_1 + a_2 + 2 a_4 + 4 a_8 + \dots + 2^{m-1} a_{2^m} = \frac{1}{2} \sum_{k=0}^m 2^k a_{2^k} = \frac{1}{2} T_m.
> \end{aligned}$$
> 于是 $T_m \le 2 S_{2^m}$。因 $(S_N)$ 有上界，故 $(T_m)$ 亦有上界，$\sum 2^k a_{2^k}$ 收敛。 $\blacksquare$

---

### 4.3 根值判别法（Cauchy）与比值判别法（d'Alembert）——完整 $\limsup/\liminf$ 版与强弱层次！

很多初等微积分教材只写普通极限 $\lim$ 版本，一遇到奇偶项跳动的级数就束手无策。在严密数学分析中，我们用 [[ma-ch02-s03-subsequences-and-bolzano-weierstrass|第 2.3 节]] 的 $\limsup$ 与 $\liminf$ 给出**最强无死角版本**！

> [!abstract] 定理 2.5.5（Cauchy 根值判别法与 d'Alembert 比值判别法）
> 设 $a_n > 0$（对一切 $n \in \mathbb{N}$）：
> 1. **（Cauchy 根值判别法 / Root Test）** 令 $\rho = \limsup_{n\to\infty} a_n^{1/n} \in [0, +\infty]$。
>    * 若 $\rho < 1$，则 $\sum a_n$ 收敛；
>    * 若 $\rho > 1$，则 $\sum a_n$ 发散；
>    * 若 $\rho = 1$，判别法失效（如 $\sum \frac{1}{n}$ 发散而 $\sum \frac{1}{n^2}$ 收敛，两者 $\rho$ 均为 $1$）。
> 2. **（d'Alembert 比值判别法 / Ratio Test）** 令 $r = \liminf_{n\to\infty} \frac{a_{n+1}}{a_n}$，$R = \limsup_{n\to\infty} \frac{a_{n+1}}{a_n}$。
>    * 若 $R < 1$，则 $\sum a_n$ 收敛；
>    * 若 $r > 1$，则 $\sum a_n$ 发散；
>    * 若 $r \le 1 \le R$，判别法失效。
> 3. **（强弱层次定理）** 对一切正数序列 $(a_n)$，恒有链式不等式
>
> $$
> \liminf_{n\to\infty} \frac{a_{n+1}}{a_n} \le \liminf_{n\to\infty} a_n^{1/n} \le \limsup_{n\to\infty} a_n^{1/n} \le \limsup_{n\to\infty} \frac{a_{n+1}}{a_n}.
> $$
>
>    因此：**凡是比值判别法能判定的级数，根值判别法必能判定；但反之不成立——根值判别法严格强于比值判别法！**

> [!tip] 草稿思维（Scratchwork：把 $\limsup < 1$ 夹进一条收敛等比级数里！）
> * **根值判别法为什么一眼看透？**
>   若 $\rho = \limsup a_n^{1/n} < 1$，就在 $\rho$ 和 $1$ 之间硬塞进一个严格小于 $1$ 的实数 $q$（比如取中点 $q = \frac{\rho + 1}{2} < 1$）！
>   由 $\limsup$ 的“最终低于天花板”性质（定理 2.3.5），从某项 $N$ 起，全部满足 $a_n^{1/n} < q \implies a_n < q^n$！直接拿收敛的等比级数 $\sum q^n$ 一压，秒杀！
>   若 $\rho > 1$，由“频繁高于地板线”性质，有**无穷多个** $n$ 满足 $a_n^{1/n} > 1 \implies a_n > 1$，连 $a_n \to 0$ 的安检门都过不去，直接发散！
> * **为什么根值严格强于比值？看一个震撼反例！**
>   构造奇偶跳级数：$a_1 = 1, \, a_2 = \frac{1}{2}, \, a_3 = \frac{1}{3}, \, a_4 = \frac{1}{2^2}, \, a_5 = \frac{1}{3^2}, \dots$，即 $a_{2k} = 2^{-k}, \, a_{2k+1} = 3^{-k}$。
>   * 用**比值法**：相邻项之比一会儿是 $\left(\frac{2}{3}\right)^k \to 0$，一会儿是 $\frac{1}{2}\left(\frac{3}{2}\right)^k \to +\infty$！于是 $r = 0 \le 1 \le +\infty = R$，比值判别法彻底瘫痪！
>   * 用**根值法**：$(a_{2k})^{1/(2k)} = \frac{1}{\sqrt{2}}$，$(a_{2k+1})^{1/(2k+1)} \to \frac{1}{\sqrt{3}}$，于是 $\rho = \limsup a_n^{1/n} = \frac{1}{\sqrt{2}} < 1$，一锤定音收敛！

> [!example]- 正式证明（点击展开自测）
> **（1）根值判别法**：
> * 若 $\rho < 1$，取 $q = \frac{\rho + 1}{2} \in (\rho, 1)$。由定理 2.3.5（2），存在 $N \in \mathbb{N}$ 使得对一切 $n \ge N$ 有 $a_n^{1/n} < q$，即 $0 < a_n < q^n$。因 $0 < q < 1$，等比级数 $\sum q^n$ 收敛，由比较判别法（定理 2.5.3）得 $\sum a_n$ 收敛。
> * 若 $\rho > 1$，取 $\varepsilon = \rho - 1 > 0$（或对 $\rho = +\infty$ 直接取阈值 $1$），由 $\limsup$ 定义存在无穷多个 $n$ 满足 $a_n^{1/n} > 1$，即 $a_n > 1$。故 $a_n \not\to 0$，由定理 2.5.2（2）知 $\sum a_n$ 发散。
>
> **（3）强弱层次不等式（顺带直接推出（2）比值判别法！）**：
> 我们证明 $\limsup a_n^{1/n} \le \limsup \frac{a_{n+1}}{a_n} = R$（左侧 $\liminf$ 不等式只需对倒数序列 $b_n = 1/a_n$ 应用右侧即得！）。
> 若 $R = +\infty$，不等式显然成立。设 $R < +\infty$，任取实数 $\beta > R$。由 $\limsup$ 性质，存在 $N \in \mathbb{N}$ 使对一切 $k \ge N$ 有 $\frac{a_{k+1}}{a_k} < \beta$。对任意 $n > N$ 连乘：
>
> $$
> a_n = a_N \cdot \frac{a_{N+1}}{a_N} \cdot \frac{a_{N+2}}{a_{N+1}} \cdots \frac{a_n}{a_{n-1}} < a_N \beta^{n - N} = \left(a_N \beta^{-N}\right) \beta^n.
> $$
>
> 两边开 $n$ 次方：
>
> $$
> a_n^{1/n} < \left(a_N \beta^{-N}\right)^{1/n} \cdot \beta.
> $$
>
> 令 $n \to \infty$，注意到对任意正常数 $C = a_N \beta^{-N} > 0$ 均有 $C^{1/n} \to 1$（第 2.1 节习题 5），故
>
> $$
> \limsup_{n\to\infty} a_n^{1/n} \le \lim_{n\to\infty} \left(a_N \beta^{-N}\right)^{1/n} \cdot \beta = \beta.
> $$
>
> 由于这对**一切** $\beta > R$ 成立，令 $\beta \downarrow R$ 即得 $\limsup a_n^{1/n} \le R$。
>
> **（2）比值判别法立得**：
> * 若 $R < 1$，由（3）得 $\rho = \limsup a_n^{1/n} \le R < 1$，由根值法立得 $\sum a_n$ 收敛！
> * 若 $r > 1$，由（3）得 $\rho \ge \liminf a_n^{1/n} \ge r > 1$，由根值法立得 $\sum a_n$ 发散！（事实上 $r > 1$ 时最终有 $a_{n+1} > a_n > 0$，通项递增更不可能趋于 $0$！） $\blacksquare$

---

### 4.4 积分判别法与 Euler-Mascheroni 常数 $\gamma$

*(注：本节先借用微积分中“连续单调函数曲线下面积”的几何直觉给出积分判别法及其惊艳推论；黎曼积分与反常积分的完备公理化构造将在 [[ma-ch06-s01-darboux-and-riemann-integrals|第 6.1 节]] 与 [[ma-ch06-s04-improper-integrals-and-gamma|第 6.4 节]] 中彻底夯实。)*

> [!abstract] 定理 2.5.6（积分判别法 / Integral Test 与 Euler-Mascheroni 常数）
> 设函数 $f: [1, +\infty) \to [0, +\infty)$ 连续且单调递减，令 $a_n = f(n)$。则对任意 $N \in \mathbb{N}$ 有面积夹逼不等式：
>
> $$
> \int_1^{N+1} f(x)\,dx \le \sum_{n=1}^N f(n) \le f(1) + \int_1^N f(x)\,dx.
> $$
>
> 由此可得：
> 1. 级数 $\sum_{n=1}^\infty f(n)$ 收敛 **当且仅当** 反常积分极限 $\lim_{N\to\infty} \int_1^N f(x)\,dx < +\infty$；
> 2. **（副产品瑰宝：Euler-Mascheroni 常数 $\gamma$）** 令 $f(x) = \frac{1}{x}$，序列 $c_N = H_N - \ln N = \sum_{n=1}^N \frac{1}{n} - \ln N$ 单调递减且有下界 $0$，从而收敛到著名的 **Euler-Mascheroni 常数**
>
> $$
> \gamma := \lim_{N\to\infty}\left(1 + \frac{1}{2} + \dots + \frac{1}{N} - \ln N\right) \approx 0.5772156649015329\dots
> $$

> [!example]- 正式证明（几何面积三明治与 $\gamma$ 的存在性，点击展开自测）
> 对每个整数区间 $[k, k+1]$（$k \ge 1$），因 $f$ 单调递减，对一切 $x \in [k, k+1]$ 有 $f(k+1) \le f(x) \le f(k)$，积分得
>
> $$
> f(k+1) \le \int_k^{k+1} f(x)\,dx \le f(k).
> $$
>
> 将右边不等式从 $k = 1$ 累加至 $N$，得 $\int_1^{N+1} f(x)\,dx \le \sum_{k=1}^N f(k)$；将左边不等式从 $k = 1$ 累加至 $N - 1$ 并两边加 $f(1)$，得 $\sum_{k=1}^N f(k) \le f(1) + \int_1^N f(x)\,dx$。因部分和与积分均随 $N$ 单调递增，由 MCT 两者同时有界或同时趋于 $+\infty$，证毕（1）。
>
> 对（2），取 $f(x) = \frac{1}{x}$，则 $\int_1^N \frac{dx}{x} = \ln N$。
> * **有下界**：由左侧不等式，$H_N \ge \int_1^{N+1} \frac{dx}{x} = \ln(N+1) > \ln N$，故 $c_N = H_N - \ln N > 0$；
> * **单调递减**：计算差值
>
> $$
> c_N - c_{N+1} = \ln(N+1) - \ln N - \frac{1}{N+1} = \int_N^{N+1} \frac{dx}{x} - \frac{1}{N+1} = \int_N^{N+1} \left(\frac{1}{x} - \frac{1}{N+1}\right) dx > 0!
> $$
>
> 由单调有界定理（定理 2.2.3），极限 $\gamma = \lim_{N\to\infty} c_N \in [0, 1]$ 存在！（有趣的是，至今数学界仍未证明 $\gamma$ 是有理数还是无理数，它是分析学最著名的未解之谜之一！） $\blacksquare$

---

### 4.5 打破 $\rho = 1$ 僵局的精密手术刀：Raabe 判别法！

当遇到类似 $\sum_{n=1}^\infty \left(\frac{(2n-1)!!}{(2n)!!}\right)^q$ 这种级数时，相邻项之比 $\frac{a_{n+1}}{a_n} = \left(\frac{2n+1}{2n+2}\right)^q \to 1$——**比值判别法和根值判别法全都给出 $1$，集体瞎眼！**

为什么它们瞎眼了？因为比值法只拿 $a_n$ 跟**指数衰减** $q^n$ 比快慢，而对于**多项式衰减** $n^{-p}$，$\frac{a_{n+1}}{a_n} = \left(\frac{n}{n+1}\right)^p = 1 - \frac{p}{n} + O\!\left(\frac{1}{n^2}\right)$，指数尺根本分辨不出 $1 - \frac{p}{n}$ 里的 $p$ 到底是 $0.5$ 还是 $1.5$！

1832 年，瑞士数学家**约瑟夫·路德维希·拉贝（Joseph Ludwig Raabe）**拿出了一把“放大 $n$ 倍的显微镜”——直接看 $\frac{a_n}{a_{n+1}} - 1 \approx \frac{p}{n}$ 乘上 $n$ 之后的系数！

> [!abstract] 定理 2.5.7（Raabe 判别法 / Raabe's Test）
> 设 $a_n > 0$，定义 **Raabe 统计量**
>
> $$
> R_n := n \left(\frac{a_n}{a_{n+1}} - 1\right).
> $$
>
> 1. 若存在常数 $r > 1$ 与 $N \in \mathbb{N}$，使得对一切 $n \ge N$ 有 $R_n \ge r$（特别地，若 $\liminf_{n\to\infty} R_n > 1$），则 $\sum_{n=1}^\infty a_n$ **收敛**；
> 2. 若存在 $N \in \mathbb{N}$，使得对一切 $n \ge N$ 有 $R_n \le 1$（特别地，若 $\limsup_{n\to\infty} R_n < 1$），则 $\sum_{n=1}^\infty a_n$ **发散**。

> [!tip] 草稿思维（Scratchwork：不借泰勒、不借对数，3 行裂项相消惊艳秒杀！）
> 很多教材为了证 Raabe 判别法，要费劲拿 $\left(1 + \frac{1}{n}\right)^p$ 的二项式展开去硬凑比较。其实有一个**惊为天人的纯代数 3 行神证**！
> 把条件 $n\left(\frac{a_n}{a_{n+1}} - 1\right) \ge r > 1$ 两边直接同乘 $a_{n+1}$：
>
> $$
> n a_n - n a_{n+1} \ge r a_{n+1} \iff \mathbf{n a_n - (n+1) a_{n+1} \ge (r - 1) a_{n+1}}!!
> $$
>
> 瞪大眼睛看左边：**$c_n - c_{n+1}$**（其中 $c_n := n a_n > 0$）！那是一个**完美的裂项相消（Telescoping）**！！
> 把它从 $n = N$ 加到 $M - 1$，中间项全部哗啦啦消光，只剩头尾：
>
> $$
> (r - 1)\sum_{n=N}^{M-1} a_{n+1} \le c_N - c_M < c_N = N a_N!
> $$
>
> 两边除以 $r - 1 > 0$，级数的部分和直接被常数 $\frac{N a_N}{r - 1}$ 死死封顶！由 MCT 立刻收敛！
>
> 反过来，如果 $R_n \le 1$，把同样的不等号翻过来：$n a_n - (n+1) a_{n+1} \le 0 \iff (n+1) a_{n+1} \ge n a_n$！也就是说 $c_n = n a_n$ 单调递增，从而 $n a_n \ge N a_N > 0 \implies a_n \ge \frac{N a_N}{n}$——直接拿调和级数一顶，立刻发散！

> [!example]- 正式证明（点击展开自测）
> 记 $c_n = n a_n > 0$。注意恒等变形：
>
> $$
> c_n - c_{n+1} = n a_n - (n+1) a_{n+1} = \left[n\left(\frac{a_n}{a_{n+1}} - 1\right) - 1\right] a_{n+1} = (R_n - 1) a_{n+1}.
> $$
>
> **（1）收敛情形**：若对一切 $n \ge N$ 有 $R_n \ge r > 1$，则对一切 $n \ge N$ 有
>
> $$
> (r - 1) a_{n+1} \le (R_n - 1) a_{n+1} = c_n - c_{n+1}.
> $$
>
> 对任意整数 $M > N$，将上式从 $n = N$ 累加至 $M - 1$，右边裂项相消：
>
> $$
> (r - 1) \sum_{n=N}^{M-1} a_{n+1} \le \sum_{n=N}^{M-1} (c_n - c_{n+1}) = c_N - c_M < c_N = N a_N.
> $$
>
> 因 $r - 1 > 0$，对一切 $M > N$ 均有
>
> $$
> \sum_{k=N+1}^M a_k < \frac{N a_N}{r - 1}.
> $$
>
> 由此正项级数 $\sum_{k=1}^\infty a_k$ 的部分和序列有上界，由 MCT 知级数收敛！
>
> **（2）发散情形**：若对一切 $n \ge N$ 有 $R_n \le 1$，则 $c_n - c_{n+1} = (R_n - 1) a_{n+1} \le 0$，即对一切 $n \ge N$ 有 $c_{n+1} \ge c_n$。归纳得对一切 $n \ge N$：
>
> $$
> n a_n = c_n \ge c_N = N a_N > 0 \implies a_n \ge \frac{N a_N}{n}.
> $$
>
> 因为调和级数 $\sum \frac{1}{n}$ 发散，由比较判别法（定理 2.5.3）得 $\sum a_n$ 发散！ $\blacksquare$

---

### 4.6 正项级数判别法“武器选型速查表”

| 级数特征 / 典型样貌 | 首选判别武器 | 判别尺度与适用要领 |
| :--- | :--- | :--- |
| 通项 $a_n \not\to 0$ | **通项发散判别**（定理 2.5.2） | 第一道秒杀安检，直接判发散 |
| 有理分式、根式多项式（如 $\frac{n+1}{n^3+2}$） | **极限比较判别法**（定理 2.5.3） | 抓最高次幂与 $p$-级数 $\sum \frac{1}{n^p}$ 比拟 |
| 含对数因子且单调递减（如 $\frac{1}{n(\ln n)^p}$） | **Cauchy 凝聚 / 积分判别法**（定理 2.5.4 / 2.5.6） | 凝聚把 $n$ 压成 $2^k$，瞬间消去 $\ln$！ |
| 含阶乘 $n!$、双阶乘、连乘或 $c^n$ | **d'Alembert 比值判别法**（定理 2.5.5） | 指数尺度，$R < 1$ 收敛，$r > 1$ 发散 |
| 含 $n$ 次幂结构（如 $(f(n))^n$）或奇偶跳变 | **Cauchy 根值判别法**（定理 2.5.5） | 严格强于比值法，直接开 $n$ 次方取 $\limsup$ |
| 比值极限恰为 $1$（如 Wallis 乘积级数） | **Raabe 判别法**（定理 2.5.7） | 多项式 $O(1/n)$ 显微镜，$R_n \ge r > 1$ 收敛，$R_n \le 1$ 发散 |

---

## 5. 现实应用与计算建模：悬空叠书悖论、集合覆盖与 `float32` 假收敛奇观

调和级数与正项级数判别法在物理、算法与数值工程中留下了无数令人拍案的印记：

1. **悬空叠书悖论（The Block-Stacking Problem）**：把 $N$ 张长度为 $1$ 的相同卡片依次错开叠在桌边，每张卡的质心刚好压在下方所有卡的边缘上。从上往下算，第 $k$ 张卡最多可向右伸出 $\frac{1}{2k}$ 的悬空距离！总悬空长度恰好等于 $\frac{1}{2} H_N = \frac{1}{2}\sum_{k=1}^N \frac{1}{k} \to +\infty$！这意味着理论上你可以用卡片搭出一座跨度任意宽（哪怕跨越太平洋！）的悬空大桥——但因为 $H_N \approx \ln N + \gamma$ 增长极其缓慢，仅仅让悬空长度达到 $10$ 张卡片宽，就需要 $N \approx e^{20 - \gamma} \approx 2.7 \times 10^8$ 张卡片！
2. **跨书桥梁——离散组合优化的调和近似比**：在 [[do-ch12-s01-greedy-and-metric-tsp-christofides|《离散与组合优化》第 12.1 节：集合覆盖（Set Cover）]] 中，贪心算法对 NP-难的集合覆盖问题的紧致近似比恰好就是第 $n$ 个调和数 $H_n = \ln n + \gamma + O(1/n)$！
3. **计算机里的荒诞剧——`float32` 下的调和级数“居然收敛了”！**：数学上 Oresme 早已证明 $\sum \frac{1}{n} = +\infty$，可你若用单精度浮点数（`float32`）从 $n = 1$ 开始顺次累加 `s += 1/n`，当部分和爬升到 $15.4$ 左右、步数走到 $n = 2^{21} = 2,097,152$ 时，通项 $1/n = 2^{-21} \approx 4.768 \times 10^{-7}$ 恰好跌到 `float32` 在 $15.4$ 处的**半个最小精度单位（$0.5 \cdot \text{ulp}$）**以下！从此 `s + 1/n` 在舍入后恒等于 `s`，哪怕你让超算跑一亿年，这台计算机都会坚信调和级数收敛于 `15.4036827`！

### Python 实战：Euler-Mascheroni $\gamma$、Wallis 级数的 Raabe 破局与 `float32` 调和假收敛

```python
import math
import numpy as np
import matplotlib.pyplot as plt

# 实验 1：Euler-Mascheroni 常数 γ = lim (H_N - ln N) 及其 O(1/2N) 渐近精度
gamma_exact = 0.5772156649015329
print("=== 实验 1：调和级数与对数的差值收敛到 Euler-Mascheroni 常数 γ ===")
for N in [10, 100, 1000, 10000, 100000]:
    ks = np.arange(1, N + 1, dtype=np.float64)
    H_N = float(np.sum(1.0 / ks))
    g_N = H_N - math.log(N)
    print(f"N = {N:6d} | H_N = {H_N:9.6f} | H_N - ln(N) = {g_N:.10f} | 误差 = {g_N - gamma_exact:.3e} (≈ 1/2N = {0.5/N:.3e})")

# 实验 2：Raabe 判别法破解比值判别法失效的 Wallis 型级数
# a_n = ((2n-1)!! / (2n)!!)^q，对任意 q 均有 a_{n+1}/a_n -> 1，但 Raabe 统计量 R_n -> q/2
print("\n=== 实验 2：Wallis 型级数 a_n = ((2n-1)!!/(2n)!!)^q 的 Raabe 判别法实证 ===")
n_arr = np.arange(1, 20001, dtype=np.float64)
# 用对数累加稳健计算 log((2n-1)!!/(2n)!!)
log_ratio = np.cumsum(np.log((2.0 * n_arr - 1.0) / (2.0 * n_arr)))
for q in [1.0, 2.0, 2.5, 3.0]:
    terms = np.exp(q * log_ratio)
    ratio_last = terms[-1] / terms[-2]
    raabe_last = (len(n_arr) - 1) * (terms[-2] / terms[-1] - 1.0)
    verdict = "收敛 (R > 1)" if q > 2.0 else ("发散 (R = 1 临界，渐近 ~ 1/(πn))" if q == 2.0 else "发散 (R < 1)")
    print(f"q = {q:3.1f} | 比值 a_N/a_{{N-1}} = {ratio_last:.6f} | Raabe R_N = {raabe_last:.6f} | S_20000 = {np.sum(terms):9.5f} | {verdict}")

# 实验 3：单精度 float32 下调和级数的“假收敛”奇观
# 当 1/n < 0.5 * ulp(S) 时，float32 加法彻底停滞！
s_f32 = np.float32(0.0)
stagnate_n = None
one32 = np.float32(1.0)
for k in range(1, 2_200_001):
    term = one32 / np.float32(k)
    new_s = s_f32 + term
    if new_s == s_f32:
        stagnate_n = k
        break
    s_f32 = new_s

H_true_at_stag = float(np.sum(1.0 / np.arange(1, stagnate_n + 1, dtype=np.float64)))
print("\n=== 实验 3：IEEE-754 float32 中的“调和级数假收敛”奇观 ===")
print(f"首次完全停滞步数 n = {stagnate_n:,} (此时 1/n = {1.0/stagnate_n:.3e}, 0.5*ulp(S) = {0.5*float(np.spacing(s_f32)):.3e})")
print(f"float32 永久冻住的值 = {float(s_f32):.7f}  |  同时刻真实 H_n (float64) = {H_true_at_stag:.7f}")

# 绘图对比 q = 1, 2, 2.5, 3 部分和走势
plt.figure(figsize=(8, 4.2))
ns_plot = np.arange(1, 5001)
for q, style in [(1.0, "--"), (2.0, "-."), (2.5, "-"), (3.0, "-")]:
    terms_q = np.exp(q * log_ratio[:5000])
    plt.plot(ns_plot, np.cumsum(terms_q), style, lw=1.6, label=f"q = {q} (Raabe 极限 {q/2:.2f})")
plt.ylim(0, 12)
plt.xlabel("项数 N")
plt.ylabel(r"部分和 $S_N$")
plt.title(r"Wallis 型级数：比值极限全为 $1$，Raabe 判别法一刀划清敛散")
plt.legend(fontsize=8.5)
plt.grid(alpha=0.25)
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 实验 1：调和级数与对数的差值收敛到 Euler-Mascheroni 常数 γ ===
N =     10 | H_N =  2.928968 | H_N - ln(N) = 0.6263831610 | 误差 = 4.917e-02 (≈ 1/2N = 5.000e-02)
N =    100 | H_N =  5.187378 | H_N - ln(N) = 0.5822073317 | 误差 = 4.992e-03 (≈ 1/2N = 5.000e-03)
N =   1000 | H_N =  7.485471 | H_N - ln(N) = 0.5777155816 | 误差 = 4.999e-04 (≈ 1/2N = 5.000e-04)
N =  10000 | H_N =  9.787606 | H_N - ln(N) = 0.5772656641 | 误差 = 5.000e-05 (≈ 1/2N = 5.000e-05)
N = 100000 | H_N = 12.090146 | H_N - ln(N) = 0.5772206649 | 误差 = 5.000e-06 (≈ 1/2N = 5.000e-06)

=== 实验 2：Wallis 型级数 a_n = ((2n-1)!!/(2n)!!)^q 的 Raabe 判别法实证 ===
q = 1.0 | 比值 a_N/a_{N-1} = 0.999975 | Raabe R_N = 0.499987 | S_20000 = 158.57990 | 发散 (R < 1)
q = 2.0 | 比值 a_N/a_{N-1} = 0.999950 | Raabe R_N = 0.999987 | S_20000 =   3.21867 | 发散 (R = 1 临界，渐近 ~ 1/(πn))
q = 2.5 | 比值 a_N/a_{N-1} = 0.999938 | Raabe R_N = 1.249992 | S_20000 =   0.92348 | 收敛 (R > 1)
q = 3.0 | 比值 a_N/a_{N-1} = 0.999925 | Raabe R_N = 1.500000 | S_20000 =   0.39066 | 收敛 (R > 1)

=== 实验 3：IEEE-754 float32 中的“调和级数假收敛”奇观 ===
首次完全停滞步数 n = 2,097,152 (此时 1/n = 4.768e-07, 0.5*ulp(S) = 4.768e-07)
float32 永久冻住的值 = 15.4036827  |  同时刻真实 H_n (float64) = 15.1333067
```

> [!note] 三重硬核发现
> 1. **精细渐近律**：实验 1 显示 $H_N - \ln N - \gamma$ 惊人地贴合 $\frac{1}{2N}$——在 $N = 10000$ 时误差 `5.000e-05` 与 `1/(2N)` 精确一致到 4 位有效数字！（这是著名的 Euler-Maclaurin 展开首项。）
> 2. **Raabe 判别法降维打击**：实验 2 中无论 $q = 1, 2, 2.5, 3$，比值全趋近 $1.0000$；但 Raabe 统计量 $R_n \to \frac{q}{2}$ 立刻像手术刀一样切分出 $q > 2$ 收敛、$q \le 2$ 发散（特别地，$q = 2$ 时 $R_n = n\left[\left(\frac{2n+2}{2n+1}\right)^2 - 1\right] = \frac{4n^2 + 3n}{(2n+1)^2} < 1$ 恒成立，由定理 2.5.7（2）直接判发散！）。
> 3. **浮点的隐形漂移**：实验 3 中 `float32` 不仅在 $n = 2^{21}$ 彻底冻住，而且在冻住之前因为成百万次单精度舍入偏置，竟然还把部分和凭空“算大”了 $+0.27$（`15.4037` vs 真实 `15.1333`）！这就是为什么大数吃小数的长级数求和必须**倒序从最小项往最大项加**或使用 **Kahan 补偿求和**！

---

## 6. 分层思考题（Exercises）

### A. 概念辨析
1. 判定下列正项级数的敛散性，并写明你选用的最简洁判别法：
   * (a) $\sum_{n=1}^\infty \frac{n^2 + 3}{n^4 - 2n + 5}$；
   * (b) $\sum_{n=2}^\infty \frac{1}{n (\ln n) (\ln \ln n)^p}$（讨论参数 $p > 0$）；
   * (c) $\sum_{n=1}^\infty \frac{n!}{n^n}$；
   * (d) $\sum_{n=1}^\infty \left(1 - \frac{1}{n}\right)^{n^2}$。
2. 为什么在柯西凝聚判别法（定理 2.5.4）中，**“$(a_n)$ 单调递减”**是绝对不能删掉的前提？请构造一个非负但非单调的级数，使 $\sum a_n$ 发散而 $\sum 2^k a_{2^k}$ 收敛（反之亦然）！

### B. 严格证明
3. **（单调收敛正项级数的精细速度：Abel-Pringsheim 定理）** 证明：若 $a_1 \ge a_2 \ge \dots \ge 0$ 且 $\sum_{n=1}^\infty a_n$ 收敛，则不仅 $a_n \to 0$，更必然有

$$
\lim_{n\to\infty} n a_n = 0!
$$

   *(注：再举反例说明去掉“单调递减”后即使 $\sum a_n$ 收敛，也不必有 $n a_n \to 0$！)*
   > [!tip]- 思路提示
   > 对偶数 $2m$，利用柯西准则（定理 2.5.2）与单调性：$m a_{2m} \le a_{m+1} + a_{m+2} + \dots + a_{2m} \to 0$，于是 $2m a_{2m} \to 0$！奇数项 $a_{2m+1} \le a_{2m}$ 顺手夹逼即得！
4. **（平方项与算术几何平均比较）** 设 $a_n \ge 0$ 且 $\sum a_n$ 收敛。证明下列两个级数也都必定收敛：
   * (a) $\sum_{n=1}^\infty a_n^2$；
   * (b) $\sum_{n=1}^\infty \frac{\sqrt{a_n}}{n}$。
   > [!tip]- 思路提示
   > (a) 因为 $a_n \to 0$，最终 $0 \le a_n < 1$，故 $a_n^2 \le a_n$！(b) 使用均值不等式 $\frac{\sqrt{a_n}}{n} \le \frac{1}{2}\left(a_n + \frac{1}{n^2}\right)$！
5. **（Kempner 缺“9”调和级数的惊奇收敛！）** 如果把调和级数 $\sum \frac{1}{n}$ 中所有十进制写法里**包含数字 `9`** 的分母统统删掉（例如删掉 $\frac{1}{9}, \frac{1}{19}, \frac{1}{90}, \dots$），剩下的级数竟然**收敛**（且和小于 $80$）！试严格证明它收敛！
   > [!tip]- 思路提示
   > 按十进制位数 $k$ 分块！不含数字 `9` 的 $k$ 位数共有 $8 \times 9^{k-1}$ 个（首位 1–8，其余 $k-1$ 位 0–8），每个数都 $\ge 10^{k-1}$！于是该块之和 $\le \frac{8 \times 9^{k-1}}{10^{k-1}} = 8 \left(\frac{9}{10}\right)^{k-1}$——这是一条收敛的等比级数！
6. **（挑战题：Raabe 判别法应用到一般超几何型级数）** 设 $a, b > 0$，利用 Raabe 判别法严格讨论级数

$$
\sum_{n=1}^\infty \frac{a(a+1)\cdots(a+n-1)}{b(b+1)\cdots(b+n-1)}
$$

   的敛散性（结论：$b - a > 1$ 收敛，$b - a \le 1$ 发散！）。

### C. 计算建模实验
7. **（拯救 `float32`：倒序求和与 Kahan 补偿求和对比）** 在实验 3 中，`float32` 顺次累加调和级数到 $N = 2,097,152$ 时误差已达 `+0.2704`。请编写 Python 代码，依然**严格只使用 `np.float32`**，分别实现：
   * (a) **倒序累加**（从 $k = 2,097,152$ 往回加到 $k = 1$）；
   * (b) **Kahan 补偿求和（Kahan Summation）**（用一个额外 `float32` 变量 `c` 记录每次加法被吞掉的低位舍入尘埃并在下一步补回）；
   与 `float64` 真值 `15.1333067` 对比误差，看看两种算法能把单精度误差压低几个数量级！

---

## 下节预告

一旦级数里的项不再全是正数——而是允许**正负交错**、彼此相互抵消时，一个诡异而迷人的新世界便轰然洞开：有的级数靠“自身足够小”收敛（绝对收敛），而另一些级数全靠“正负微妙抵消”才勉强稳住平衡（条件收敛）。

下一节 [[ma-ch02-s06-conditional-convergence-and-rearrangement|第 2.6 节：绝对与条件收敛、Abel/Dirichlet 判别法与 Riemann 重排定理]] 将带你亲历整个数学分析最颠覆三观的奇迹——**仅仅打乱加法顺序，就能让同一个无穷级数算出 $\pi$、算出 $0$、甚至算出任何你想要的实数！**
