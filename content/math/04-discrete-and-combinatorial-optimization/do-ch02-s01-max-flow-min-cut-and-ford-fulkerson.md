---
title: "2.1 最大流-最小割与增广路"
book: discrete-optimization
part: "Part I"
chapter: "02"
section: "01"
type: section
mastery: todo
aliases:
  - "Max-Flow Min-Cut Theorem"
  - "Ford-Fulkerson Algorithm"
  - "Residual Network"
  - "Augmenting Path"
  - "Integrality Theorem"
  - "最大流-最小割定理"
  - "残量网络"
  - "增广路"
  - "整数流定理"
prerequisites:
  - "[[do-ch01-s01-history-euler-edmonds-karp]]"
  - "[[do-ch01-s02-graphs-trees-and-minimum-spanning-trees]]"
  - "[[do-ch01-s03-shortest-paths-and-dynamic-programming]]"
  - "[[co-ch04-s02-strong-duality-theorem]]"
bridges:
  - "[[do-ch02-s02-edmonds-karp-dinic-and-push-relabel]]"
  - "[[do-ch02-s03-min-cost-flow-and-network-simplex]]"
  - "[[do-ch02-s04-flow-modeling-magic]]"
  - "[[do-ch05-s02-total-unimodularity-and-hoffman-kruskal]]"
  - "[[co-ch04-s02-strong-duality-theorem]]"
tags:
  - math/discrete-optimization
  - math/network-flows
  - math/max-flow-min-cut
  - math/duality
updated: 2026-12-12
---

# 第 2 章 第 1 节：最大流-最小割与增广路——从冷战铁路瓶颈到组合对偶的皇冠（Max-Flow Min-Cut and Ford-Fulkerson）

> [!quote] Lester R. Ford Jr. & Delbert R. Fulkerson（1962，《Flows in Networks》序言）
> “在一个错综复杂的运输网络里，你能从起点向终点运送的最大流量，恰好等于把起点与终点彻底割裂开所需切断的最小瓶颈容量。这不仅是一个关于管道与铁路的工程直觉，更是组合数学与线性对偶交汇处最璀璨的定理之一。”

---

## 1. 历史与现实引子：一份保密 44 年的冷战铁路报告

第 1 章的 [[do-ch01-s03-shortest-paths-and-dynamic-programming|最短路问题]] 处理的是“单个包裹怎么走最快”。但在真实世界里，工程师真正头疼的往往是**全局极限吞吐量**：
* 全球互联网骨干网从北美数据中心向亚洲边缘节点，每秒最多能同时承载多少 Tbps 的视频流量？
* 特高压输电网在保证每条输电线都不跳闸的前提下，从西部风电基地向东部负荷中心最多能送出多少万千瓦电力？
* 跨国供应链网络里，如果遭遇港口罢工或航道封锁，最脆弱的“咽喉断面”究竟藏在地图的哪几条边上？

### 1955–1956：冷战铁幕下的数学奇迹

网络流理论的诞生，源于冷战巅峰期一份高度机密的军事情报研究：

1. **1955 年 10 月 · Harris–Ross 绝密报告**：
   美国兰德公司（RAND Corporation）的概率论专家 **Theodore E. Harris** 与美国空军退役少将 **Frank S. Ross** 撰写了一份长达数十页的机密研究备忘录《*Fundamentals of a Method for Evaluating Rail Net Capacities*》（直到 1999 年 5 月才由五角大楼正式解密！）。他们把苏联本土通往东欧华约前线的庞大铁路网抽象成一张由 $44$ 个铁路枢纽和 $105$ 条带日运力上限的双向路段组成的图，核心任务极其冷酷：
   * **攻击方（空军轰炸）视角**：要彻底切断苏联本土向西欧前线的补给动脉，最少需要炸毁多少万吨/日运力的铁路桥梁？（即寻找**最小割 Minimum Cut**！）
   * **防守方（铁路调度）视角**：在轰炸之前，苏联铁路调度员把全部复线、编组站和支线调度到极致，每天最多能往前线送多少万吨军需物资？（即寻找**最大流 Maximum Flow**！）
   Harris 与 Ross 凭经验在地图上用红蓝铅笔反复试算后，惊奇地发现：他们找到的**最大调度方案总运量**与**最小轰炸切断总运力**竟然一吨不差地**完全相等**！
2. **1956 年 · Ford 与 Fulkerson 的世纪定理**：
   兰德公司的两位年轻数学家 **Lester R. Ford Jr.** 与 **Delbert R. Fulkerson** 接手了这个猜想。1956 年，他们在经典论文《*Maximal Flow through a Network*》中不仅严格证明了**最大流-最小割定理（Max-Flow Min-Cut Theorem）**，还发明了包含“反向退流弧”的**残量网络与增广路算法（Ford-Fulkerson Method）**。同一年，信息论大师 **Claude Shannon** 也与 Peter Elias、Amiel Feinstein 从通信信道容量视角独立证明了该定理！
3. **组合优化与连续对偶的大合流**：
   很快，数学家们意识到最大流-最小割绝非孤立的图论巧合——它正是 [[co-ch04-s02-strong-duality-theorem|《连续优化》第 4.2 节：线性规划强对偶定理]] 在图网络上开出的第一朵、也是最绚烂的离散之花，更是 [[do-ch05-s02-total-unimodularity-and-hoffman-kruskal|第 5.2 节：全幺模性]] 的开山原型！

---

## 2. 背景补给站：有向容量网络、割记号与 LP 对偶速查

> [!info]- 背景补给（网络流核心记号速查）：阅读本节前必须对齐的 4 个记号约定
> 1. **有向容量网络（Capacitated Flow Network）**：
>    记作 $N = (V, A, s, t, c)$，其中 $G = (V, A)$ 是有限有向图，$n = |V|$ 为顶点数，$m = |A|$ 为有向弧（Directed Arc）数；$s \in V$ 为**源点（Source）**，$t \in V$ 为**汇点（Sink）**（$s \neq t$）；$c: A \to \mathbb{R}_{\ge 0}$ 为每条弧的非负**容量（Capacity）**。
>    * *防歧义约定*：为记号简洁，本书默认无自环且暂假设若 $(u, v) \in A$ 则反弧 $(v, u)$ 不与它在同一下标混淆（工程实现中通过给每条原弧独立配对反向残量弧，天然兼容重边与双向反平行弧！）。
> 2. **顶点的出弧集与入弧集（割集记号 $\delta^+, \delta^-$）**：
>    对任意顶点子集 $S \subseteq V$，定义**离开 $S$ 的出割弧集**与**进入 $S$ 的入割弧集**：
>
> $$
> \delta^+(S) := \{\, (u, v) \in A : u \in S,\; v \notin S \,\}, \qquad \delta^-(S) := \{\, (u, v) \in A : u \notin S,\; v \in S \,\}.
> $$
>
>    当 $S = \{v\}$ 为单点集时，简记为 $\delta^+(v)$（$v$ 的全部出弧）与 $\delta^-(v)$（$v$ 的全部入弧）。
> 3. **任意集合上的流函数简记**：
>    对任意弧子集 $F \subseteq A$ 与流函数 $f: A \to \mathbb{R}$，定义 $f(F) := \sum_{e \in F} f(e)$。于是离开 $S$ 的总流出量写作 $f(\delta^+(S))$，进入 $S$ 的总流入量写作 $f(\delta^-(S))$，跨过割 $(S, V \setminus S)$ 的**净流出量（Net Flow）**记作
>
> $$
> f(S, V \setminus S) := f(\delta^+(S)) - f(\delta^-(S)).
> $$
>
> 4. **跨书接口：线性规划强对偶**：
>    在 [[co-ch04-s02-strong-duality-theorem|《连续优化》第 4.2 节]] 中我们证明：只要一个线性规划原始问题有有限最优解，其对偶问题必同样有有限最优解且二者目标值精确相等。本节第 4.3 小节将展示如何利用 LP 强对偶 + 随机阈值切割，不依赖任何增广路算法直接证出最大流-最小割定理！

---

## 3. 直觉与核心定义：流、割，以及“反悔退流”的惊天巧思

### 3.1 可行流与 $s$-$t$ 割的严格定义

> [!abstract] 定义 2.1.1（可行 $s$-$t$ 流 / Feasible $s$-$t$ Flow）
> 在容量网络 $N = (V, A, s, t, c)$ 中，一个实值函数 $f: A \to \mathbb{R}$ 称为**可行 $s$-$t$ 流**，如果它同时满足以下两条公理：
> 1. **容量限制（Capacity Constraints）**：每条弧上的流量非负且不超过管道上限，
>
> $$
> 0 \le f(e) \le c(e), \qquad \forall e \in A.
> $$
>
> 2. **流量守恒（Flow Conservation / 基尔霍夫定律）**：除源点 $s$ 与汇点 $t$ 外，每个中间枢纽“进多少、必须出多少”，既不能凭空造水也不能私自蓄水，
>
> $$
> \sum_{e \in \delta^-(v)} f(e) = \sum_{e \in \delta^+(v)} f(e), \qquad \forall v \in V \setminus \{s, t\}.
> $$
>
> 流 $f$ 的**流值（Value of Flow）**定义为从源点 $s$ 净流出的总量：
>
> $$
> |f| := f(\delta^+(s)) - f(\delta^-(s)) = \sum_{e \in \delta^+(s)} f(e) - \sum_{e \in \delta^-(s)} f(e).
> $$
>
> **最大流问题（Maximum Flow Problem）**即在所有可行 $s$-$t$ 流中寻找使 $|f|$ 达到最大的流 $f^*$。

> [!abstract] 定义 2.1.2（$s$-$t$ 割与割容量 / $s$-$t$ Cut and Cut Capacity）
> 将顶点集 $V$ 划分为两个不相交的非空子集 $(S, T)$（即 $S \cup T = V$ 且 $S \cap T = \emptyset$），如果满足 $s \in S$ 且 $t \in T$，则称 $(S, T)$ 为一个 **$s$-$t$ 割（$s$-$t$ Cut）**。该割的**容量（Capacity）**定义为**仅从 $S$ 指向 $T$ 的正向跨割弧容量之和**：
>
> $$
> c(S, T) := \sum_{e \in \delta^+(S)} c(e) = \sum_{\substack{(u, v) \in A \\ u \in S,\; v \in T}} c(u, v).
> $$
>
> **最小割问题（Minimum Cut Problem）**即在所有 $s$-$t$ 割中寻找使 $c(S, T)$ 达到最小的割 $(S^*, T^*)$。

> [!warning] 初学者第一大误区：为什么割容量 $c(S, T)$ 不算从 $T$ 指回 $S$ 的反向弧？
> 把 $S$ 想象成“黄河以北”，$T$ 想象成“黄河以南”，你要运送物资从北岸（$s$）到南岸（$t$）。
> * 每一条**北 $\to$ 南**的桥梁都是把物资送过河的正向运力，炸断它们就能卡死最大运量；
> * 至于**南 $\to$ 北**的桥梁，它只负责把物资往回运——从净运量 $f(\delta^+(S)) - f(\delta^-(S))$ 来看，任何经由南 $\to$ 北桥梁流回北岸的物资只会**抵消**你的净运力！为了把运力榨到极限，最优调度当然可以让南 $\to$ 北的桥全走 $0$ 流量。因此决定极限瓶颈的，**永远只有 $\delta^+(S)$ 的正向容量总和**！

### 3.2 为什么“纯正向贪心找路”必然翻车？

拿到一个容量网络，最朴素的想法是什么？
> “从 $f \equiv 0$ 出发，只要还能在原图里找到一条从 $s$ 到 $t$、每条边都还没满（$f(e) < c(e)$）的路径，就往这条路上多推一点流量，直到找不到为止！”

这个听起来天衣无缝的贪心策略，在一个**只有 $4$ 个顶点、$5$ 条边**的小网络里就会惨遭滑铁卢：
* 顶点：$s, a, b, t$；
* 弧集：$(s, a), (s, b), (a, b), (a, t), (b, t)$，每条弧容量全为 $1$。
* 显然，并行走 $s \to a \to t$ 和 $s \to b \to t$ 可以轻松送出 **$|f^*| = 2$** 单位的流！
* 但如果贪心算法第一步“倒霉地”挑中了折线路径 $s \to a \to b \to t$ 并推了 $1$ 单位流：
  * 此时 $(s, a)$、$(a, b)$、$(b, t)$ 全部满流；
  * 剩下的未满正向弧只剩 $(s, b)$ 和 $(a, t)$——从 $s$ 只能走到 $b$（出不去了），而 $a$ 虽能到 $t$ 却没人能到达 $a$！
  * **纯正向贪心彻底卡死在 $|f| = 1$，连真实最大流的一半都达不到！**

问题出在哪？出在刚才 $a \to b$ 占了不该占的通道，但纯正向策略**没有“反悔机制”**！如果我们在把新流量从 $s \to b$ 送进来之后，能对原来走 $a \to b$ 的那 $1$ 单位流说：“**兄弟你别去 $b$ 了，你从 $a$ 直接改道去 $t$；$b$ 原来要送到 $t$ 的那份任务，改由我刚从 $s \to b$ 送过来的这 $1$ 单位流接盘！**”

在数学上，这种**“把已有正向流 $(a, b)$ 撤销 $1$ 单位，改由上游新流顶替”**的路由重分配操作，等价于在一条虚拟的**反向退流弧 $(b, a)$** 上推送了 $1$ 单位流——顺着路径 $s \to b \to a \to t$ 走完之后：
* $(s, b)$ 从 $0$ 变成 $1$；
* $(a, b)$ 从 $1$ 减去 $1$ 归零（撤销了错误决策！）；
* $(a, t)$ 从 $0$ 变成 $1$；
* 净效果恰好把流值从 $1$ 升级成了完美的 $2$！

### 3.3 残量网络、增广路与 Ford-Fulkerson 通用方法

把上面的“反悔退流”思想彻底数学化，便诞生了组合优化史上最具创造力的数据结构之一——**残量网络（Residual Network）**。

> [!abstract] 定义 2.1.3（残量网络与增广路 / Residual Network & Augmenting Path）
> 给定容量网络 $N = (V, A, s, t, c)$ 与一个可行流 $f$，构造有向图 $G_f = (V, A_f)$ 及其**残量容量（Residual Capacity）** $c_f: A_f \to \mathbb{R}_{>0}$ 如下：对每一条原弧 $e = (u, v) \in A$，
> 1. **正向残量弧（Forward Residual Arc）**：若 $c(u, v) - f(u, v) > 0$，则在 $A_f$ 中加入弧 $(u, v)$，赋残量容量 $c_f(u, v) := c(u, v) - f(u, v)$（表示还可以再向前加推的余量）；
> 2. **反向退流弧（Backward Residual Arc）**：若 $f(u, v) > 0$，则在 $A_f$ 中加入反向弧 $(v, u)$，赋残量容量 $c_f(v, u) := f(u, v)$（表示最多可以反悔退回的已推流量）。
>
> 残量网络 $G_f$ 中任意一条从 $s$ 到 $t$ 的简单有向路径 $P$ 称为流 $f$ 的一条**增广路（Augmenting Path）**。路径 $P$ 的**瓶颈容量（Bottleneck Capacity）**定义为
>
> $$
> \Delta(P) := \min_{e \in P} c_f(e) > 0.
> $$
>
> **沿 $P$ 增广（Augmentation）**是指按如下法则更新原图流量得新函数 $f'$：
>
> $$
> f'(u, v) := \begin{cases} f(u, v) + \Delta(P), & \text{若正向弧 } (u, v) \in P, \\ f(u, v) - \Delta(P), & \text{若反向弧 } (v, u) \in P, \\ f(u, v), & \text{其他情况}. \end{cases}
> $$

容易直接核验：**增广后的 $f'$ 依然是严格合法的可行 $s$-$t$ 流，且流值严格增长为 $|f'| = |f| + \Delta(P)$！**（对路径上任一中间节点 $v$，分“正进正出、正进反出、反进正出、反进反出”四种情况检查，总入流与总出流的增量必然逐一抵消，保持流量守恒毫发无损！）

于是 **Ford-Fulkerson 通用方法** 仅用三行伪代码即可道尽：
1. 初始化零流 $f(e) \leftarrow 0$（对所有 $e \in A$）；
2. 只要残量网络 $G_f$ 中存在一条 $s \to t$ 增广路 $P$，就沿 $P$ 增广 $\Delta(P)$ 并更新 $G_f$；
3. 当 $G_f$ 中不再存在任何 $s \to t$ 路径时停止，输出 $f$。

*(注：为什么称它为“方法 Method”而非单一“算法 Algorithm”？因为第 2 步并没有规定**具体用什么策略**去挑选增广路 $P$！正如第 4.4 节将揭晓的，选路策略的好坏将决定它是神速飞奔还是陷入万劫不复的死循环！)*

---

## 4. 核心定理：草稿思维 + 双重视角严密证明

### 4.1 弱对偶引理：任意流值 $\le$ 任意割容量

> [!abstract] 引理 2.1.1（跨割净流恒等式与弱对偶引理 / Weak Duality Lemma）
> 设 $f$ 是网络 $N = (V, A, s, t, c)$ 的任意可行 $s$-$t$ 流，$(S, T)$ 是任意 $s$-$t$ 割。则：
> 1. **（跨割流值守恒）** 跨过割 $(S, T)$ 的净流出量恒等于总流值：
>
> $$
> |f| = f(S, T) = f(\delta^+(S)) - f(\delta^-(S)).
> $$
>
> 2. **（弱对偶不等式）** 任何可行流的值都不可能超过任何 $s$-$t$ 割的容量：
>
> $$
> |f| \le c(S, T).
> $$
>
> 3. **（互补松弛等号条件）** $|f| = c(S, T)$ 成立，**当且仅当**割上的每条正向弧全都满流（$\forall e \in \delta^+(S),\; f(e) = c(e)$）且每条反向弧全都空流（$\forall e \in \delta^-(S),\; f(e) = 0$）。

> [!tip] 草稿思维（Scratchwork：把 $S$ 里每个点的守恒方程暴力相加！）
> 物理上把 $S$ 想象成一个巨大的封闭黑箱，箱子里只有源点 $s$ 在往外抽水，其余所有点 $v \in S \setminus \{s\}$ 全都不产水也不蓄水——那整个黑箱流向外部世界 $T$ 的净水量，不就必然等于 $s$ 的产水量 $|f|$ 吗？
> 代数上只需把 $S$ 内所有顶点的“净流出量”加起来：对于任何**两端都在 $S$ 内部**的弧 $(u, v)$，它在 $u$ 的出弧和里出现一次 $+f(u,v)$，又在 $v$ 的入弧和里出现一次 $-f(u,v)$，**正负精准抵消！** 只有跨出边界的 $\delta^+(S)$ 和跨入边界的 $\delta^-(S)$ 留了下来！

> [!example]- 正式证明（点击展开自测）
> 对 $S$ 中所有顶点求和。由流量守恒（定义 2.1.1），对所有 $v \in S \setminus \{s\}$（注意 $t \notin S$），均有 $f(\delta^+(v)) - f(\delta^-(v)) = 0$，于是：
>
> $$
> |f| = f(\delta^+(s)) - f(\delta^-(s)) = \sum_{v \in S} \Bigl(\sum_{e \in \delta^+(v)} f(e) - \sum_{e \in \delta^-(v)} f(e)\Bigr).
> $$
>
> 考察网络中任意一条有向弧 $e = (u, w) \in A$ 在上述双层和中的总系数：
> * 若 $u \in S$ 且 $w \in S$（内部弧）：$e$ 贡献 $+f(e)$（在 $v=u$ 时）与 $-f(e)$（在 $v=w$ 时），净贡献为 $0$；
> * 若 $u \notin S$ 且 $w \notin S$（外部弧）：从未出现，贡献为 $0$；
> * 若 $u \in S$ 且 $w \notin S$（即 $e \in \delta^+(S)$）：仅在 $v=u$ 时出现，贡献 $+f(e)$；
> * 若 $u \notin S$ 且 $w \in S$（即 $e \in \delta^-(S)$）：仅在 $v=w$ 时出现，贡献 $-f(e)$。
>
> 汇总全部四类即得恒等式（1）：
>
> $$
> |f| = \sum_{e \in \delta^+(S)} f(e) - \sum_{e \in \delta^-(S)} f(e) = f(\delta^+(S)) - f(\delta^-(S)).
> $$
>
> 再利用容量限制 $f(e) \le c(e)$（对 $e \in \delta^+(S)$）和非负性 $f(e) \ge 0$（对 $e \in \delta^-(S)$），立得（2）：
>
> $$
> |f| = \sum_{e \in \delta^+(S)} f(e) - \sum_{e \in \delta^-(S)} f(e) \le \sum_{e \in \delta^+(S)} c(e) - 0 = c(S, T).
> $$
>
> 上述两处不等号同时取等，当且仅当 $\forall e \in \delta^+(S),\; f(e) = c(e)$ 且 $\forall e \in \delta^-(S),\; f(e) = 0$，此即（3）。 $\blacksquare$

---

### 4.2 最大流-最小割定理（第一证明：组合残量可达集 + 整数流定理）

弱对偶保证了 $\max_f |f| \le \min_{(S, T)} c(S, T)$。接下来就是本节最辉煌的高潮：**这个不等号永远没有缝隙，永远精确取等！**

> [!abstract] 定理 2.1.2（最大流-最小割定理 / Max-Flow Min-Cut Theorem, Ford–Fulkerson 1956）
> 设 $f$ 是容量网络 $N = (V, A, s, t, c)$ 中的一个可行 $s$-$t$ 流，则以下三个命题等价：
> 1. $f$ 是最大 $s$-$t$ 流；
> 2. 残量网络 $G_f$ 中不存在任何从 $s$ 到 $t$ 的增广路；
> 3. 存在一个 $s$-$t$ 割 $(S, T)$，使得 $|f| = c(S, T)$。
>
> 特别地，只要最大流存在（对任意有限容量网络均成立），必有强对偶恒等式：
>
> $$
> \max_{f \text{ 可行}} |f| \;=\; \min_{(S, T) \text{ 是 } s\text{-}t \text{ 割}} c(S, T).
> $$

> [!tip] 草稿思维（Scratchwork：从残量图里一刀劈出最小割！）
> 三环循环论证 $(1) \Rightarrow (2) \Rightarrow (3) \Rightarrow (1)$ 中：
> * $(1) \Rightarrow (2)$ 与 $(3) \Rightarrow (1)$ 都是一句话秒杀（有增广路就能加流；撞上某个割容量天花板就绝无可能更高！）；
> * **真正的魔术发生在 $(2) \Rightarrow (3)$**：既然 $G_f$ 里从 $s$ 再也走不到 $t$ 了，那干脆在残量图 $G_f$ 里从 $s$ 放一次洪水（BFS/DFS），把**所有能从 $s$ 走到的点**全划入集合 $S$，其余走不到的点划入 $T = V \setminus S$！
>   * $s$ 当然在 $S$ 里；因为走不到 $t$，所以 $t$ 铁定在 $T$ 里——$(S, T)$ 是合法的 $s$-$t$ 割！
>   * 现在检查任何跨越 $(S, T)$ 的原图弧：
>     * 正向弧 $e = (u, v) \in \delta^+(S)$（$u \in S, v \in T$）：如果它还没满（$f(e) < c(e)$），那它在残量图里就有正向弧 $(u, v)$，$s$ 既然能到 $u$ 就能顺着它走到 $v$，那 $v$ 就该在 $S$ 里才对，矛盾！**所以每条正向跨割弧必已 100% 满流 $f(e) = c(e)$！**
>     * 反向弧 $e = (v, u) \in \delta^-(S)$（$v \in T, u \in S$）：如果它还有正流量（$f(e) > 0$），那它在残量图里就有反向退流弧 $(u, v)$，$s$ 就能借着“退流”从 $u \in S$ 溜进 $v \in T$，矛盾！**所以每条反向跨割弧必已 100% 清空 $f(e) = 0$！**
>   * 直接套用引理 2.1.1（3），$|f| = c(S, T)$ 当场锁死！

> [!example]- 正式证明（点击展开自测）
> 我们按循环蕴含 $(1) \Rightarrow (2) \Rightarrow (3) \Rightarrow (1)$ 证明三个命题的等价性：
>
> * **$(1) \Rightarrow (2)$**：反证。若残量网络 $G_f$ 中存在从 $s$ 到 $t$ 的增广路 $P$，其瓶颈容量 $\Delta(P) = \min_{e \in P} c_f(e) > 0$，则沿 $P$ 增广得到的新流 $f'$ 仍为可行 $s$-$t$ 流，且满足 $|f'| = |f| + \Delta(P) > |f|$，与 $f$ 为最大流矛盾。
> * **$(2) \Rightarrow (3)$**：假设 $G_f$ 中不存在从 $s$ 到 $t$ 的有向路径。定义顶点子集
>
> $$
> S := \{\, v \in V : G_f \text{ 中存在从 } s \text{ 到 } v \text{ 的有向路径} \,\}, \qquad T := V \setminus S.
> $$
>
>   显然 $s \in S$（空路径），且由假设 $t \notin S$，故 $t \in T$，因此 $(S, T)$ 是一个合法的 $s$-$t$ 割。下面验证引理 2.1.1（3）的等号条件：
>   1. 任取正向跨割弧 $e = (u, v) \in \delta^+(S)$（即 $u \in S, v \in T$）。若 $f(u, v) < c(u, v)$，则正向残量容量 $c_f(u, v) = c(u, v) - f(u, v) > 0$，即 $(u, v) \in A_f$；接在 $G_f$ 中从 $s$ 到 $u$ 的路径之后即得从 $s$ 到 $v$ 的路径，推得 $v \in S$，与 $v \in T$ 矛盾！故必有 $f(u, v) = c(u, v)$。
>   2. 任取反向跨割弧 $e = (v, u) \in \delta^-(S)$（即 $v \in T, u \in S$）。若 $f(v, u) > 0$，则反向残量容量 $c_f(u, v) = f(v, u) > 0$，即反向退流弧 $(u, v) \in A_f$；同理可从 $s$ 经 $u$ 抵达 $v$，推得 $v \in S$，与 $v \in T$ 矛盾！故必有 $f(v, u) = 0$。
>
>   由此及引理 2.1.1（1），得
>
> $$
> |f| = \sum_{e \in \delta^+(S)} f(e) - \sum_{e \in \delta^-(S)} f(e) = \sum_{e \in \delta^+(S)} c(e) - 0 = c(S, T).
> $$
>
> * **$(3) \Rightarrow (1)$**：设存在 $s$-$t$ 割 $(S, T)$ 满足 $|f| = c(S, T)$。对任意其他可行流 $f'$，由弱对偶引理 2.1.1（2）有 $|f'| \le c(S, T) = |f|$，因此 $f$ 必为最大流（且同时证明 $(S, T)$ 必为最小割！）。
>
> 最后说明对任意有限实容量网络存在最大流：可行流集合 $K = \{f \in \mathbb{R}^A : 0 \le f \le c,\; \text{流量守恒}\}$ 是 $\mathbb{R}^A$ 中的非空有界闭集（紧集，因为零流 $0 \in K$ 且 $K \subseteq \prod_{e \in A} [0, c(e)]$），流值函数 $f \mapsto |f|$ 是线性连续函数，由 [[ma-ch03-s03-compactness-and-heine-borel|极值定理]] 必在 $K$ 上取到最大值 $f^*$，应用 $(1) \Rightarrow (3)$ 即得 $\max_f |f| = \min_{(S, T)} c(S, T)$。 $\blacksquare$

这份组合证明不仅给出了一种**线性时间 $O(|V|+|E|)$ 从任意最大流一键提取最小割**的构造法，还顺手送给我们离散优化史上最具威力的推论之一！

> [!abstract] 推论 2.1.3（整数流定理 / Integrality Theorem）
> 若容量网络 $N = (V, A, s, t, c)$ 中每条弧的容量均为非负整数（$\forall e \in A,\; c(e) \in \mathbb{Z}_{\ge 0}$），则：
> 1. Ford-Fulkerson 算法在任意增广路策略下均在**有限步**内终止（至多 $|f^*| \le \sum_{e \in \delta^+(s)} c(e)$ 次增广）；
> 2. 必存在一个**全局整数最大流** $f^*$，使得每条弧的流量皆为整数：$\forall e \in A,\; f^*(e) \in \mathbb{Z}_{\ge 0}$！

> [!example]- 正式证明（点击展开自测）
> 对增广轮数 $k$ 施数学归纳法：
> * 初始 $k = 0$ 时，$f^{(0)} \equiv 0$ 全为整数，且每条初始残量 $c_f(e) = c(e) \in \mathbb{Z}_{\ge 0}$ 均为整数；
> * 假设第 $k$ 轮流 $f^{(k)}$ 全为整数，则残量网络 $G_{f^{(k)}}$ 中每条正向残量 $c(e) - f^{(k)}(e)$ 与反向残量 $f^{(k)}(e)$ 均为**正整数**，从而任意增广路 $P$ 的瓶颈容量 $\Delta(P) = \min_{e \in P} c_{f^{(k)}}(e)$ 必为**正整数**（$\Delta(P) \ge 1$）！
> * 增广后新流 $f^{(k+1)}$ 仅做加减整数 $\Delta(P)$，故仍处处为整数，且流值每次严格增长至少 $+1$。
> * 由弱对偶，流值有有限上界 $|f| \le c(\{s\}, V \setminus \{s\}) = \sum_{e \in \delta^+(s)} c(e) < \infty$，故算法至多增广 $c(\{s\}, V \setminus \{s\})$ 轮必终止于某个无增广路的整数流 $f^*$。由定理 2.1.2，$f^*$ 必为全局最大流！ $\blacksquare$

> [!tip] 跨章节深水伏笔：为什么“不可分割的离散物体”不用整数规划就能天然得整数解？
> 想象你在调度**集装箱、飞机或外科医生**——你绝不能派“$0.37$ 架飞机”起飞！按理说强加整数约束 $f(e) \in \mathbb{Z}$ 通常会让问题瞬间变成 NP-难。但推论 2.1.3 告诉我们，**最大流问题天然白送整数解**！在第 5.2 节 [[do-ch05-s02-total-unimodularity-and-hoffman-kruskal|全幺模性与 Hoffman-Kruskal 定理]] 中，我们将从线性代数多面体的高维视角揭开背后更深层的真相：**有向图关联矩阵是全幺模矩阵，最大流 LP 可行多面体的每一个顶点本身就已经全是整数坐标！**

---

### 4.3 第二重视角：作为 LP 强对偶定理特例的最大流-最小割

如果你已经读过姊妹篇 [[co-ch04-s02-strong-duality-theorem|《连续优化》第 4.2 节：强对偶定理]]，一定会忍不住发问：“最大流本身不就是一个线性规划吗？它的 **LP 对偶问题** 究竟长什么样？能直接用 LP 强对偶证明最大流-最小割吗？”

答案不仅是可以，而且其证明手法——**连续对偶解的随机阈值舍入（Threshold Cut Rounding）**——正是现代近似算法与组合对偶的灵魂范式！

> [!abstract] 定理 2.1.4（最大流-最小割的线性规划强对偶证明）
> 将最大流写为如下原始线性规划 $(P)$：
>
> $$
> \begin{aligned}
> \max_{f \in \mathbb{R}^A} \quad & \sum_{e \in \delta^+(s)} f_e - \sum_{e \in \delta^-(s)} f_e \\
> \text{s.t.} \quad & \sum_{e \in \delta^+(v)} f_e - \sum_{e \in \delta^-(v)} f_e = 0, & \forall v \in V \setminus \{s, t\}, \\
> & 0 \le f_e \le c_e, & \forall e \in A.
> \end{aligned}
> $$
>
> 则其线性规划对偶问题 $(D)$（固定 $p_s = 1,\; p_t = 0$，引入顶点势能 $p_v \in \mathbb{R}$ 与弧松弛变量 $y_e \ge 0$）恰好是**最小割问题的分数松弛**：
>
> $$
> \begin{aligned}
> \min_{p, y} \quad & \sum_{e \in A} c_e y_e \\
> \text{s.t.} \quad & y_{uv} \ge p_u - p_v, & \forall (u, v) \in A, \\
> & p_s = 1,\quad p_t = 0,\quad y_e \ge 0, & \forall e \in A.
> \end{aligned}
> $$
>
> 并且由 [[co-ch04-s02-strong-duality-theorem|LP 强对偶定理]] 及随机阈值切割，$(D)$ 的最优值**精确等于**离散最小割容量 $\min_{(S, T)} c(S, T)$，从而直接推出 $\max_f |f| = \min_{(S, T)} c(S, T)$！

> [!tip] 草稿思维（Scratchwork：把连续的势能地形“随机水平切一刀”！）
> 先看 $(D)$ 的整数直觉：如果强行要求每个点 $v$ 只能取 $p_v \in \{0, 1\}$（取 $1$ 归入 $S$，取 $0$ 归入 $T$），那么 $p_u - p_v = 1$ 恰好发生在 $u \in S, v \in T$ 的跨割正向弧上，迫使 $y_{uv} = 1$，目标 $\sum c_e y_e$ 瞬间还原成割容量 $c(S, T)$！
> 但 LP 对偶允许 $p_v$ 取**连续小数**（比如 $p_a = 0.7, p_b = 0.3$），仿佛一座从海拔 $p_s = 1$ 缓降到海拔 $p_t = 0$ 的连绵山丘！怎么把连续山丘变成一个干脆的离散 $s$-$t$ 割，还保证割容量**一分钱都不涨**？
> **妙招：在 $(0, 1)$ 之间均匀随机挑一个“海平面高度” $\theta \sim \text{Uniform}(0, 1)$！**
> * 海拔 $\ge \theta$ 的陆地全划进 $S_\theta$（$s$ 海拔 $1$ 永在水上），海拔 $< \theta$ 的水下全划进 $T_\theta$（$t$ 海拔 $0$ 永在水底）；
> * 一条下坡弧 $(u, v)$ 什么时候恰好被海平面劈成两半？当且仅当 $\theta$ 落进开闭区间 $(p_v, p_u]$！这个事件发生的概率恰好是 $\max(0, p_u - p_v) \le y_{uv}$！
> * 对期望一加和：随机割的**平均容量**竟然 $\le \sum c_e y_e = \text{OPT}(D) = \text{OPT}(P)$！既然“平均数”都不超过 $\text{OPT}(P)$，那必然至少存在一个具体的海平面 $\theta^*$，切出的离散割容量 $\le \text{OPT}(P)$！配合弱对偶，等号天衣无缝！

> [!example]- 正式证明（点击展开自测）
> **第一步：推导对偶 LP $(D)$**。
> 为每个中间节点 $v \in V \setminus \{s, t\}$ 的守恒等式引入无约束乘子 $p_v \in \mathbb{R}$，为每条弧的容量上界 $c_e - f_e \ge 0$ 引入非负乘子 $y_e \ge 0$，并记常数 $p_s := 1,\; p_t := 0$。构造拉格朗日函数：
>
> $$
> \mathcal{L}(f, p, y) = \Bigl(\sum_{e \in \delta^+(s)} f_e - \sum_{e \in \delta^-(s)} f_e\Bigr) + \sum_{v \in V \setminus \{s, t\}} p_v \Bigl(\sum_{e \in \delta^+(v)} f_e - \sum_{e \in \delta^-(v)} f_e\Bigr) + \sum_{e \in A} y_e (c_e - f_e).
> $$
>
> 利用 $p_s = 1, p_t = 0$ 将前两项合并为对全体 $v \in V$ 的求和，再交换求和顺序整理每条弧 $e = (u, v)$ 的系数：
>
> $$
> \mathcal{L}(f, p, y) = \sum_{e \in A} c_e y_e + \sum_{e=(u,v) \in A} \bigl(p_u - p_v - y_{uv}\bigr) f_{uv}.
> $$
>
> 为使 $\sup_{f \ge 0} \mathcal{L}(f, p, y) < +\infty$，每条弧的系数必须满足 $p_u - p_v - y_{uv} \le 0$，即 $y_{uv} \ge p_u - p_v$；此时上确界恰好为 $\sum_{e \in A} c_e y_e$，此即对偶规划 $(D)$。
>
> **第二步：应用 LP 强对偶**。
> 原始问题 $(P)$ 可行（$f \equiv 0$）且有界（$|f| \le \sum_{e \in \delta^+(s)} c_e$），故由 [[co-ch04-s02-strong-duality-theorem|LP 强对偶定理]]，$(P)$ 与 $(D)$ 均存在最优解 $(f^*, p^*, y^*)$ 且
>
> $$
> |f^*| = \text{OPT}(P) = \text{OPT}(D) = \sum_{e \in A} c_e y^*_e.
> $$
>
> **第三步：随机阈值舍入（无损离散化）**。
> 先将最优势能截断到 $[0, 1]$：定义 $\tilde{p}_v := \min\bigl(1, \max(0, p^*_v)\bigr)$。易验 $\tilde{p}_s = 1, \tilde{p}_t = 0$，且截断映射 $x \mapsto \min(1, \max(0, x))$ 是 $1$-Lipschitz 单调不减函数，因此对一切 $(u, v) \in A$ 均有 $\max(0, \tilde{p}_u - \tilde{p}_v) \le \max(0, p^*_u - p^*_v) \le y^*_{uv}$。
>
> 现独立随机抽取阈值 $\theta \sim \text{Uniform}(0, 1)$，定义随机顶点划分
>
> $$
> S_\theta := \{\, v \in V : \tilde{p}_v \ge \theta \,\}, \qquad T_\theta := V \setminus S_\theta = \{\, v \in V : \tilde{p}_v < \theta \,\}.
> $$
>
> 因 $\theta \in (0, 1)$，必有 $\tilde{p}_s = 1 \ge \theta$ 且 $\tilde{p}_t = 0 < \theta$，故对几乎处处 $\theta$，$(S_\theta, T_\theta)$ 都是合法的 $s$-$t$ 割。
> 对任意有向弧 $e = (u, v) \in A$，事件 $e \in \delta^+(S_\theta)$ 发生当且仅当 $\tilde{p}_v < \theta \le \tilde{p}_u$。因为 $\tilde{p}_u, \tilde{p}_v \in [0, 1]$，该事件概率恰好为区间长度：
>
> $$
> \mathbb{P}\bigl(e \in \delta^+(S_\theta)\bigr) = \max(0, \tilde{p}_u - \tilde{p}_v) \le y^*_{uv}.
> $$
>
> 对割容量取数学期望并利用期望线性性：
>
> $$
> \mathbb{E}_{\theta}\bigl[c(S_\theta, T_\theta)\bigr] = \sum_{e=(u,v) \in A} c_e \, \mathbb{P}\bigl(e \in \delta^+(S_\theta)\bigr) \le \sum_{e \in A} c_e y^*_e = \text{OPT}(D) = |f^*|.
> $$
>
> 由概率法基本原理（平均数 $\le |f^*|$ 蕴含至少存在一个样本点 $\theta^* \in (0, 1)$ 不超过平均数），必存在确定性的 $s$-$t$ 割 $(S_{\theta^*}, T_{\theta^*})$ 满足 $c(S_{\theta^*}, T_{\theta^*}) \le |f^*|$。结合弱对偶引理 2.1.1（$c(S_{\theta^*}, T_{\theta^*}) \ge |f^*|$），立即证得
>
> $$
> c(S_{\theta^*}, T_{\theta^*}) = |f^*| = \max_f |f| = \min_{(S, T)} c(S, T). \quad \blacksquare
> $$

---

### 4.4 陷阱与反例：Ford-Fulkerson 的 $O(|E|\cdot U)$ 伪多项式噩梦与无理数死循环

推论 2.1.3 保证了整数容量下 Ford-Fulkerson 必定终止——但是**需要跑多久**？

> [!warning] 反例 2.1.5（经典 4 节点菱形反例：增广路选不好，算法退化成“蚂蚁搬家”！）
> 考察由 $4$ 个顶点 $\{s, a, b, t\}$ 构成的极简网络：
> * 四条外框弧 $(s, a), (s, b), (a, t), (b, t)$ 容量全为巨大整数 $U$（例如 $U = 10^9$）；
> * 中间仅有一条容量为 **$1$** 的脆弱横桥 $(a, b)$。
>
> 显然最大流为 $2U$——只要走两次直达路径 $s \to a \to t$（推 $U$）和 $s \to b \to t$（推 $U$），**仅需 $2$ 步**大功告成！
> 但如果 Ford-Fulkerson 倒霉地总是挑最长的残量路径：
> * 第 $1$ 步：走 $s \to a \to b \to t$，瓶颈是横桥 $(a, b)$ 的容量 $1$！流值 $+1$，横桥满流并诞生反向弧 $(b, a)$（容量 $1$）；
> * 第 $2$ 步：走 $s \to b \to a \to t$，顺着反向弧 $(b, a)$ 退流 $1$ 单位！流值又只 $+1$，横桥 $(a, b)$ 再次复原（容量 $1$）！
> * 如此往复震荡，整整消耗 **$2U = 2 \times 10^9$ 次增广**才把流量搬完！
>
> 在计算复杂性理论（见 [[do-ch01-s01-history-euler-edmonds-karp|第 1.1 节]]）中，表示整数 $U$ 只需要 $\log_2 U$ 个比特；复杂度 $O(|E|\cdot U)$ 是输入比特长度的**指数级**（伪多项式时间），面对大整数容量会当场卡死！

> [!caution] 更骇人的病态警示：无理数容量下 Ford-Fulkerson 甚至永不终止且不收敛于最大流！
> 1962 年 Ford 与 Fulkerson 本人（及 1995 年 Uri Zwick 给出的极简 $6$ 节点构造）证明了一个震撼数学界的事实：如果弧容量允许包含无理数（特别是黄金分割倒数 $r = \frac{\sqrt{5} - 1}{2} \approx 0.618$，满足 $r^2 = 1 - r$），存在一个恶意增广路序列，使得第 $k$ 步增广量按几何级数 $r^k$ 衰减，算法**运行无穷多步永不停止**，而且流值最终收敛于一个**严格小于真实最大流**（甚至不到真实最大流 $\frac{1}{4}$！）的错误极限！
>
> 怎么彻底根治这两个绝症？答案出奇地简单——**只要规定每次用 BFS 挑边数最少的增广路！** 这正是下一节 [[do-ch02-s02-edmonds-karp-dinic-and-push-relabel|Edmonds-Karp 与 Dinic 算法]] 的开场大戏！

---

## 5. 现实应用与计算建模：三方核对 + 2000 次震荡反例实测（Python 实战）

下面我们用纯 Python 手写支持自定义寻路策略的 `ford_fulkerson`，完成两项硬核实证：
1. **实验 A（7 节点补给网络四重验证）**：把 1955 铁路网的缩微版——7 节点 12 弧补给网同时送入①手写 `ford_fulkerson`（含残量可达集最小割提取）、②`networkx.maximum_flow` / `minimum_cut`、③`scipy.optimize.linprog` 原始最大流 LP、④`scipy.optimize.linprog` 对偶最小割松弛 LP，亲眼验证四个通道的数值与割集分毫不差！
2. **实验 B（经典 $U = 1000$ 菱形反例现场复现）**：在同一张 4 节点网络上，对比“反复穿桥的坏策略”与“BFS 最短增广路好策略”，亲眼见证 **2000 次增广 vs 2 次增广** 的 $1000\times$ 戏剧性落差！

```python
from collections import deque
import numpy as np
import networkx as nx
from scipy.optimize import linprog

# =========================================================
# 1. 手写 Ford-Fulkerson（支持任意增广路径策略 + 残量可达最小割提取）
# =========================================================
def build_residual(nodes, edges):
    """构建残量网络邻接表：每条原弧配对一条初始残量为 0 的反向退流弧。"""
    adj = {u: [] for u in nodes}
    for u, v, cap in edges:
        fwd_idx = len(adj[u])
        rev_idx = len(adj[v])
        adj[u].append([v, float(cap), rev_idx, True])   # [终点, 残量, 反向弧索引, 是否原弧]
        adj[v].append([u, 0.0, fwd_idx, False])
    return adj

def find_path_bfs(adj, s, t):
    """按最短边数（BFS）寻找残量增广路。"""
    parent = {s: None}
    q = deque([s])
    while q and t not in parent:
        u = q.popleft()
        for idx, (v, cap, _, _) in enumerate(adj[u]):
            if cap > 1e-12 and v not in parent:
                parent[v] = (u, idx)
                q.append(v)
    if t not in parent:
        return None
    path = []
    curr = t
    while parent[curr] is not None:
        u, idx = parent[curr]
        path.append((u, idx))
        curr = u
    path.reverse()
    return path

def find_path_dfs_longest(adj, s, t):
    """演示用坏策略：DFS 总是优先绕道中间节点（尽量挑最长的残量简单路径）。"""
    best_path = None
    visited = {s}
    path = []

    def dfs(u):
        nonlocal best_path
        if u == t:
            if best_path is None or len(path) > len(best_path):
                best_path = list(path)
            return
        for idx, (v, cap, _, _) in enumerate(adj[u]):
            if cap > 1e-12 and v not in visited:
                visited.add(v)
                path.append((u, idx))
                dfs(v)
                path.pop()
                visited.remove(v)

    dfs(s)
    return best_path

def ford_fulkerson(nodes, edges, s, t, path_finder=find_path_bfs):
    """Ford-Fulkerson 最大流主算法，返回最大流值、弧流量、最小割 (S, T) 与增广次数。"""
    adj = build_residual(nodes, edges)
    total_flow = 0.0
    augmentations = 0

    while True:
        path = path_finder(adj, s, t)
        if path is None:
            break
        bottleneck = min(adj[u][idx][1] for u, idx in path)
        for u, idx in path:
            v, _, rev_idx, _ = adj[u][idx]
            adj[u][idx][1] -= bottleneck
            adj[v][rev_idx][1] += bottleneck
        total_flow += bottleneck
        augmentations += 1

    # 从最终残量网络提取从 s 可达顶点集 S（定理 2.1.2 构造最小割！）
    S = {s}
    q = deque([s])
    while q:
        u = q.popleft()
        for v, cap, _, _ in adj[u]:
            if cap > 1e-12 and v not in S:
                S.add(v)
                q.append(v)
    T = set(nodes) - S

    # 还原每条原弧上的实际流量 f(u, v) = c(u, v) - c_f(u, v)
    cap_map = {(u, v): c for u, v, c in edges}
    flow_dict = {}
    for u in nodes:
        for v, rem_cap, _, is_orig in adj[u]:
            if is_orig:
                flow_dict[(u, v)] = cap_map[(u, v)] - rem_cap
    return total_flow, flow_dict, (S, T), augmentations

# =========================================================
# 2. 实验 A：7 节点工业铁路补给网——手写 FF vs NetworkX vs SciPy LP 三方核对
# =========================================================
nodes_rail = ["S", "A", "B", "C", "D", "E", "T"]
edges_rail = [
    ("S", "A", 16), ("S", "B", 13),
    ("A", "B", 10), ("A", "C", 12),
    ("B", "A", 4),  ("B", "D", 14),
    ("C", "B", 9),  ("C", "E", 7),  ("C", "T", 20),
    ("D", "C", 7),  ("D", "E", 4),
    ("E", "T", 10),
]

ff_val, ff_flow, (S_ff, T_ff), ff_iters = ford_fulkerson(nodes_rail, edges_rail, "S", "T")
cut_edges_ff = [(u, v, c) for u, v, c in edges_rail if u in S_ff and v in T_ff]
cut_cap_ff = sum(c for _, _, c in cut_edges_ff)

# NetworkX 核对
G_nx = nx.DiGraph()
for u, v, c in edges_rail:
    G_nx.add_edge(u, v, capacity=c)
nx_flow_val, _ = nx.maximum_flow(G_nx, "S", "T")
nx_cut_val, (S_nx, T_nx) = nx.minimum_cut(G_nx, "S", "T")

# SciPy LP 核对（原始最大流 LP + 对偶最小割松弛 LP）
m = len(edges_rail)
c_primal = np.zeros(m)
for idx, (u, v, _) in enumerate(edges_rail):
    if u == "S":
        c_primal[idx] = -1.0  # linprog 默认最小化，取负
    elif v == "S":
        c_primal[idx] = 1.0

internal_nodes = [v for v in nodes_rail if v not in ("S", "T")]
A_eq = np.zeros((len(internal_nodes), m))
for row, node in enumerate(internal_nodes):
    for col, (u, v, _) in enumerate(edges_rail):
        if u == node:
            A_eq[row, col] = 1.0
        elif v == node:
            A_eq[row, col] = -1.0
b_eq = np.zeros(len(internal_nodes))
bounds = [(0.0, float(cap)) for _, _, cap in edges_rail]

res_primal = linprog(c_primal, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
lp_primal_val = -res_primal.fun

# 对偶 LP: min sum c_e y_e  s.t. y_e - p_u + p_v >= 0, p_S = 1, p_T = 0, y_e >= 0
n_v = len(nodes_rail)
node_idx = {v: i for i, v in enumerate(nodes_rail)}
c_dual = np.concatenate([np.array([cap for _, _, cap in edges_rail], dtype=float), np.zeros(n_v)])
A_ub_dual = np.zeros((m, m + n_v))
for e_i, (u, v, _) in enumerate(edges_rail):
    A_ub_dual[e_i, e_i] = -1.0
    A_ub_dual[e_i, m + node_idx[u]] = 1.0
    A_ub_dual[e_i, m + node_idx[v]] = -1.0
b_ub_dual = np.zeros(m)
A_eq_dual = np.zeros((2, m + n_v))
A_eq_dual[0, m + node_idx["S"]] = 1.0
A_eq_dual[1, m + node_idx["T"]] = 1.0
b_eq_dual = np.array([1.0, 0.0])
bounds_dual = [(0.0, None)] * m + [(None, None)] * n_v
res_dual = linprog(c_dual, A_ub=A_ub_dual, b_ub=b_ub_dual, A_eq=A_eq_dual, b_eq=b_eq_dual,
                   bounds=bounds_dual, method="highs")
lp_dual_val = res_dual.fun

print("=== 1. 7 节点补给网络三方（含 LP 强对偶）精确核对 ===")
print(f"  手写 Ford-Fulkerson 最大流 : {ff_val:.1f}  (增广 {ff_iters} 次)")
print(f"  残量可达集提取的最小割容量 : {cut_cap_ff:.1f},  S = {sorted(S_ff)},  T = {sorted(T_ff)}")
print(f"  最小割瓶颈弧               : {[(u, v, c) for u, v, c in cut_edges_ff]}")
print(f"  NetworkX maximum_flow      : {nx_flow_val:.1f}")
print(f"  NetworkX minimum_cut       : {nx_cut_val:.1f},  S = {sorted(S_nx)},  T = {sorted(T_nx)}")
print(f"  SciPy 原始最大流 LP 最优值 : {lp_primal_val:.1f}")
print(f"  SciPy 对偶最小割 LP 最优值 : {lp_dual_val:.1f}")
assert abs(ff_val - nx_flow_val) < 1e-9
assert abs(ff_val - cut_cap_ff) < 1e-9
assert abs(ff_val - nx_cut_val) < 1e-9
assert abs(ff_val - lp_primal_val) < 1e-9
assert abs(ff_val - lp_dual_val) < 1e-9
assert S_ff == S_nx

# =========================================================
# 3. 实验 B：复现 O(U) 经典坏增广路反例（2000 次震荡 vs 2 次直达）
# =========================================================
U = 1000
bad_nodes = ["S", "A", "B", "T"]
bad_edges = [
    ("S", "A", U), ("S", "B", U),
    ("A", "B", 1),
    ("A", "T", U), ("B", "T", U),
]

val_bad, _, _, iters_bad = ford_fulkerson(
    bad_nodes, bad_edges, "S", "T", path_finder=find_path_dfs_longest
)
val_good, _, _, iters_good = ford_fulkerson(
    bad_nodes, bad_edges, "S", "T", path_finder=find_path_bfs
)

print("\n=== 2. 经典菱形反例（U = 1000，中间桥容量 = 1）：坏增广路 vs 好增广路 ===")
print(f"  坏策略（交替穿过中间桥退流）: 最大流 = {val_bad:.0f},  增广次数 = {iters_bad} 次!")
print(f"  好策略（BFS 最短增广路）    : 最大流 = {val_good:.0f},  增广次数 = {iters_good} 次!")
print(f"  迭代次数悬殊倍率            : {iters_bad / iters_good:.0f}x")
assert val_bad == 2 * U and val_good == 2 * U
assert iters_bad == 2 * U and iters_good == 2
```

**实测输出解读**：
```text
=== 1. 7 节点补给网络三方（含 LP 强对偶）精确核对 ===
  手写 Ford-Fulkerson 最大流 : 23.0  (增广 3 次)
  残量可达集提取的最小割容量 : 23.0,  S = ['A', 'B', 'D', 'S'],  T = ['C', 'E', 'T']
  最小割瓶颈弧               : [('A', 'C', 12), ('D', 'C', 7), ('D', 'E', 4)]
  NetworkX maximum_flow      : 23.0
  NetworkX minimum_cut       : 23.0,  S = ['A', 'B', 'D', 'S'],  T = ['C', 'E', 'T']
  SciPy 原始最大流 LP 最优值 : 23.0
  SciPy 对偶最小割 LP 最优值 : 23.0

=== 2. 经典菱形反例（U = 1000，中间桥容量 = 1）：坏增广路 vs 好增广路 ===
  坏策略（交替穿过中间桥退流）: 最大流 = 2000,  增广次数 = 2000 次!
  好策略（BFS 最短增广路）    : 最大流 = 2000,  增广次数 = 2 次!
  迭代次数悬殊倍率            : 1000x
```

> [!important] 读懂这组数字背后的工程启示
> 1. 在 7 节点补给网里，即使 $S \to A$（$16$）和 $S \to B$（$13$）的出发总运力高达 $29$、到达终点 $T$ 的最后两段总运力高达 $20 + 10 = 30$，整个网络真正的咽喉断面却隐藏在中段的三条弧 `A->C (12)`、`D->C (7)`、`D->E (4)` 上——它们之和 $12 + 7 + 4 = 23$ 精确卡死了全局极限吞吐量！而从 $T$ 指回 $S$ 的反向弧 `C->B (9)` 虽然容量高达 $9$，却被最小割自动归为零流量且完全不计入割容量！
> 2. 在 4 节点菱形反例里，仅仅把寻路策略从“偏向穿桥的 DFS”换成“最短边数 BFS”，迭代次数就从 **2000 次**瞬间腰斩到 **2 次**！这为我们马上要证明的 Edmonds-Karp 强多项式奇迹埋下了最震撼的伏笔！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（最小割是否唯一？怎么找出所有可能属于最小割的弧？）**
   构造一个只有 $4$ 个顶点的小网络，使它同时存在至少两个**不同**的最小 $s$-$t$ 割。
   * 设 $f^*$ 是任意最大流，我们在定理 2.1.2 中从 $s$ 在 $G_{f^*}$ 中正向 BFS 得到的 $S_{\min}$ 与从 $t$ 在 $G_{f^*}$ 中**反向** BFS 得到的 $T_{\min}$（令 $S_{\max} = V \setminus T_{\min}$）之间有什么包含关系？
   > [!tip]- 思路提示
   > 构造串联的两条等容边 $s \to a \to t$（容量皆为 $5$），则 $(\{s\}, \{a, t\})$ 与 $(\{s, a\}, \{t\})$ 都是容量为 $5$ 的最小割！一般地，对任意最小割 $(S, T)$，必有 $S_{\min} \subseteq S \subseteq S_{\max}$——因此**最小割唯一当且仅当 $S_{\min} = S_{\max}$**（即 $G_{f^*}$ 中没有任何既不能从 $s$ 到达、也不能到达 $t$ 的“中间孤岛顶点”）！
2. **（点容量与多源多汇的零成本归约）**
   真实网络里，不仅光缆有带宽上限（边容量），**路由器本身也有转发上限**（顶点容量 $c(v)$，要求流入 $v$ 的总流量 $\le c(v)$）；而且常常有多个发货仓 $s_1, \dots, s_p$ 和多个收货仓 $t_1, \dots, t_q$。请画出如何通过**“拆点技巧（Vertex Splitting）”**与**“超级源汇（Super-Source / Super-Sink）”**，把这种广义网络瞬间归约为本节的标准单源单汇边容量最大流问题！

### B. 严格证明

3. **（Menger 边连通度定理 = 最大流-最小割的经典特例！）**
   设 $G = (V, A)$ 是有向图，$s, t \in V$ 为两个不同顶点。用定理 2.1.2 与整数流推论 2.1.3 严格证明图论名著 **Menger 定理（边形式，1927）**：从 $s$ 到 $t$ 的**边不相交有向路径（Edge-Disjoint Directed Paths）**的最大条数，精确等于为了彻底断开 $s$ 到 $t$ 的连通性所需删除的**最少弧数**！
   > [!tip]- 思路提示
   > 给每条弧赋单位容量 $c(e) = 1$！由整数流定理 2.1.3，存在 $0$-$1$ 取值的整数最大流 $f^*$。把所有满足 $f^*(e) = 1$ 的弧取出来组成子图，不断从 $s$ 沿出度追踪一条到 $t$ 的简单路径并删去该路径的弧，即可把总流值 $|f^*|$ 分解成恰好 $|f^*|$ 条边不相交的 $s \to t$ 简单路径！而最小割容量恰好等于切断 $s$ 到 $t$ 所需删去的最少弧数。
4. **（最小割集合族的格结构 / Submodularity 剧透）**
   证明：对于容量网络中的任意两个顶点子集 $X, Y \subseteq V$，割容量函数 $g(X) := c(X, V \setminus X)$ 满足**次模不等式（Submodular Inequality）**：

$$
c(X, V \setminus X) + c(Y, V \setminus Y) \ge c(X \cap Y, V \setminus (X \cap Y)) + c(X \cup Y, V \setminus (X \cup Y)).
$$

   由此立即推论：**如果 $(S_1, T_1)$ 和 $(S_2, T_2)$ 都是最小 $s$-$t$ 割，那么 $(S_1 \cap S_2, T_1 \cup T_2)$ 与 $(S_1 \cup S_2, T_1 \cap T_2)$ 也必然都是最小 $s$-$t$ 割！**（这是第 10 章 [[do-ch10-s01-submodularity-and-diminishing-returns|次模优化]] 最经典的原型定理！）
   > [!tip]- 思路提示
   > 逐条弧 $e = (u, v)$ 统计它在左右两端的出现次数！只需分 $u, v$ 落入 Venn 图四个区域（$X \cap Y$、$X \setminus Y$、$Y \setminus X$、$V \setminus (X \cup Y)$）的 $16$ 种情况——唯一让左边严格大于右边的情形，就是从 $X \setminus Y$ 指向 $Y \setminus X$（或反过来）的弧：它在左边被算了 $1$ 次，在右边被算了 $0$ 次！其余情形左右完全相等！
5. **（关键扩容弧诊断）**
   假设你已经求出了网络的一个最大流 $f^*$。老板给你一笔预算，只允许你给**某一条**弧的容量增加 $+1$，希望让整个网络的最大流真正上升 $+1$。请用残量网络 $G_{f^*}$ 给出一条弧 $e = (u, v) \in A$ 能带来最大流严格提升的**充要条件**，并严格证明！

### C. Python 建模实验

6. **重现无理数容量不终止构造（Zwick 1995 / Ford-Fulkerson 病态实验）**：
   设黄金分割倒数 $r = (\sqrt{5} - 1)/2$。查阅或在草稿上验证 Ford-Fulkerson 经典的 10 节点（或 Zwick 6 节点）无理数容量网络：包含三条容量为 $1, r, r^2$ 的中心桥与若干大容 $M = 4$ 的外框弧。用浮点数高精度 `decimal.Decimal`（设为 50 位精度避免机器截断误差）配合循环增广序列，运行 40 轮观察残量容量如何以 $r^k$ 指数衰减却永不归零，并计算它收敛到的极限流值与真实最大流之间的惨烈差距！

---

## 下节预告

本节我们用“残量网络 + 反向退流”打开了网络流的大门，并用组合与 LP 强对偶双剑合璧证明了最大流-最小割定理；但同时也在 $U = 1000$ 的反例里亲眼看到了任意选增广路导致的 $2000$ 次震荡噩梦。

仅仅把找路方式换成 **BFS 最短增广路**，为什么就能一举消灭 $U$ 的依赖、将增广次数死死锁在强多项式 $|V||E|/2$ 以内？而苏联天才 Dinic 的**分层图阻塞流**与 Goldberg-Tarjan 的**预流推进山坡泄洪法**又是如何把最大流算力一次次推向巅峰的？下一节 [[do-ch02-s02-edmonds-karp-dinic-and-push-relabel|第 2.2 节：Edmonds-Karp、Dinic 与预流推进]] 将带你亲历这场持续半个世纪的算法加速狂飙！
