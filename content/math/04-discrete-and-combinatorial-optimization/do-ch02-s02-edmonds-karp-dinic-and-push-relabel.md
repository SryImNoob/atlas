---
title: "2.2 Edmonds-Karp、Dinic 与预流推进"
book: discrete-optimization
part: "Part I"
chapter: "02"
section: "02"
type: section
mastery: todo
aliases:
  - "Edmonds-Karp Algorithm"
  - "Dinic Algorithm"
  - "Dinitz Algorithm"
  - "Push-Relabel Algorithm"
  - "Blocking Flow"
  - "Level Graph"
  - "分层图"
  - "阻塞流"
  - "当前弧优化"
  - "预流推进"
prerequisites:
  - "[[do-ch01-s01-history-euler-edmonds-karp]]"
  - "[[do-ch01-s03-shortest-paths-and-dynamic-programming]]"
  - "[[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson]]"
bridges:
  - "[[do-ch02-s03-min-cost-flow-and-network-simplex]]"
  - "[[do-ch02-s04-flow-modeling-magic]]"
  - "[[do-ch03-s01-bipartite-matching-hall-and-konig]]"
tags:
  - math/discrete-optimization
  - math/network-flows
  - math/algorithms
  - math/complexity
updated: 2026-12-12
---

# 第 2 章 第 2 节：多项式最大流算法演进——Edmonds-Karp、Dinic 分层阻塞流与预流推进（Edmonds-Karp, Dinic, and Push-Relabel）

> [!quote] Yefim Dinitz（2006，回忆 1969 年在莫斯科发明 Dinic 算法的那个清晨）
> “在 Adel'son-Vel'skii 的算法课上，老师把 Ford-Fulkerson 漏洞百出的 $O(|E| U)$ 复杂度留成了随堂作业。那天我正好在赶去上课的公交车上，脑子里突然冒出把整张残量图按距离切成一摞‘分层蛋糕’、一次推满阻塞流的点子——那一刻我完全没想到，这道作业题会陪伴计算机科学整整半个世纪。”

---

## 1. 历史与现实引子：一场横跨半个世纪的最大流“速度竞赛”

在 [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson|第 2.1 节]] 结尾，我们亲手复现了一个令人冷汗直冒的灾难：在一张只有 $4$ 个顶点的网络里，由于选错了增广路，Ford-Fulkerson 足足震荡了 $2U = 2000$ 次（如果容量 $U = 10^9$，它就会活生生跑上 $20$ 亿次！）。而在真实的大规模工程里——比如双十一电商物流路由、百万像素图像的实时图割分割（[[do-ch02-s04-flow-modeling-magic|第 2.4 节]]）或数据中心 SDN 流量调度——我们需要的是**与容量数值大小完全无关的强多项式极速引擎**！

围绕着把最大流复杂度从伪多项式 $O(|E| U)$ 砸进真正的多项式殿堂，算法史上演了一场精彩绝伦的大西洋两岸竞速：

1. **1969–1972 · Edmonds & Karp 的强多项式破冰**：
   美国优化大师 **Jack Edmonds** 与 **Richard Karp** 证明了一个石破天惊的结论：只需把 Ford-Fulkerson 里“随便找条增广路”改成 **“用 BFS 找跳数（边数）最少的增广路”**，增广次数就瞬间从 $O(U)$ 跌落到**至多 $|V||E|/2$ 次**，总时间达到强多项式 **$O(|V||E|^2)$**——哪怕边容量高达 $10^{100}$ 甚至无理数，也绝不震荡、铁定收敛！
2. **1970 · 莫斯科的平行奇迹：Dinic 分层图与阻塞流**：
   由于冷战时期的学术铁幕，就在 Edmonds 与 Karp 的手稿还在审稿队列里排队时，苏联莫斯科的年轻研究生 **Yefim Dinitz**（英文转写常误拼为 **Dinic**）于 1970 年在《苏联科学院报告》发表了更猛的 **$O(|V|^2 |E|)$** 算法！他发现 Edmonds-Karp 每跑一次 $O(|E|)$ 的 BFS 竟然只推一条路就把整棵 BFS 树扔掉实在太浪费，不如沿着整张最短路有向无环图（**分层图 Level Graph**）一次性灌满一个**阻塞流（Blocking Flow）**！配上一行神来之笔的**当前弧优化（Current-Arc Optimization）**，Dinic 成为当今算法竞赛与工业稀疏网络里的常青霸主！
3. **1988 · Goldberg & Tarjan 的范式革命：预流推进（Push-Relabel）**：
   长达三十多年里，所有最大流算法都在“处处守恒 + 全局找路径”的框架里打转。1988 年，**Andrew Goldberg** 与图灵奖得主 **Robert Tarjan** 彻底砸碎旧框框，提出**预流推进算法（Push-Relabel / Preflow-Push）**——干脆暂时**打破中间节点的流量守恒**，给每个顶点赋予一个海拔高度 $h(v)$，把源点抬到山顶往外倾倒洪水，让每个节点只看自己邻居的海拔、纯局部地把盈余流水顺坡下推！标准版本 $O(|V|^2 |E|)$，配上最高标号策略直达 $O(|V|^2 \sqrt{|E|})$，在稠密图与并行硬件上所向披靡！
4. **21 世纪的史诗续章**：
   2013 年 **James Orlin** 实现了令人仰止的强多项式 **$O(|V||E|)$**；2022 年 **Chen, Kyng, Liu, Peng, Probst Gutenberg & Sachdeva** 融合内点法与动态树数据结构，震撼宣布了几乎线性时间 **$O(|E|^{1+o(1)})$** 的最大流（乃至最小费用流）理论突破！

---

## 2. 背景补给站：强多项式、残量跳数距离与阻塞流辨析

> [!info]- 背景补给（多项式最大流核心概念速查）：本节用到的 4 个关键预备概念
> 1. **弱多项式 vs 强多项式（Weakly vs Strongly Polynomial Time）**：
>    * **伪多项式（Pseudo-Polynomial）**：如 Ford-Fulkerson 的 $O(|E| U)$，时间随容量数值 $U$ 线性增长，随输入编码长度 $\log U$ **指数爆炸**；
>    * **弱多项式（Weakly Polynomial）**：如容量缩放法 $O(|E|^2 \log U)$，时间是 $|V|, |E|, \log U$ 的多项式；
>    * **强多项式（Strongly Polynomial）**：如 Edmonds-Karp 的 $O(|V||E|^2)$、Dinic 的 $O(|V|^2 |E|)$、Push-Relabel 的 $O(|V|^2 |E|)$，算术运算次数**只依赖于图规模 $|V|, |E|$，与容量 $U$ 的大小甚至是否有理完全无关**！
> 2. **残量网络中的无权最短路距离 $d_f(u, v)$**：
>    给定流 $f$ 及其残量网络 $G_f = (V, A_f)$，记 $d_f(u, v)$ 为在 $G_f$ 中把每条残量弧长度视作 $1$ 时，从 $u$ 到 $v$ 的**最少边数（跳数）**（不可达时记为 $+\infty$）。用一次广度优先搜索（BFS）即可在 $O(|V| + |E|)$ 时间内算出所有点的 $d_f(s, v)$。
> 3. **关键弧（Critical Edge）**：
>    在一次沿增广路 $P$ 的增广操作中，凡是残量容量恰好等于路径瓶颈 $\Delta(P) = \min_{e \in P} c_f(e)$ 的弧称为该次增广的**关键弧**。增广完成后，所有关键弧的残量清零，**立即从残量网络 $G_f$ 中消失**！
> 4. **分层图（Level Graph）与阻塞流（Blocking Flow）——致命辨析**：
>    * 给定残量网络 $G_f$，保留所有恰好沿最短路前进一层（满足 $d_f(s, v) = d_f(s, u) + 1$）的残量弧，构成一个无环分层子图 $L_f = (V, A_L)$，称为**分层图**。
>    * 分层图 $L_f$ 上的一个可行流 $g$ 称为**阻塞流（Blocking Flow）**，如果**$L_f$ 中每一条从 $s$ 到 $t$ 的路径都至少包含一条被 $g$ 饱和的弧**（即再也找不到任何只走 $L_f$ 正向弧的增广路！）。
>    * **千万别混淆**：**阻塞流 $\neq$ 最大流！** 阻塞流只是把当前分层图里所有正向通道全堵死了，但**允许反向退流后**在 $L_f$ 里可能还能增广出更大流量！（恰如第 2.1 节的 4 节点钻石反例：沿 $s \to a \to b \to t$ 推 $1$ 单位流就已经构成一个阻塞流，但它绝不是最大流！）Dinic 的绝妙之处在于：**根本不需要在分层图上求最大流，只求便宜得多的阻塞流，就足以逼着 $d_f(s, t)$ 至少严格涨 $+1$！**

---

## 3. 直觉与全景对比：最大流“三剑客”的核心武功

在进入硬核证明之前，我们先站在高空俯瞰本节三位主角如何各显神通：

| 算法 | 诞生年份 | 一般网络复杂度 | 单位容量 / 二分图 | 核心哲学与直觉 |
| :--- | :---: | :--- | :--- | :--- |
| **Ford-Fulkerson** | 1956 | $O(\|E\|\cdot \|f^*\|)$（伪多项式） | $O(\|V\|\|E\|)$ | 任意找增广路（可能陷入穿桥震荡） |
| **Edmonds-Karp** | 1972 | $O(\|V\|\|E\|^2)$（强多项式） | $O(\|V\|\|E\|)$ | 每次 BFS 找**跳数最少**增广路，残量距离只增不减 |
| **Dinic（当前弧）** | 1970 | $O(\|V\|^2 \|E\|)$（强多项式） | $O(\|E\|\sqrt{\|V\|})$ | 一次 BFS 切出**分层图**，DFS+当前弧一口气榨干**阻塞流** |
| **Push-Relabel** | 1988 | $O(\|V\|^2 \|E\|)$ / 最高标号 $O(\|V\|^2\sqrt{\|E\|})$ | $O(\|V\|^2\sqrt{\|E\|})$ | 放弃全局寻路与中途守恒，靠**海拔高度差**纯局部顺坡泄洪 |

### 一句话看透“三剑客”的升级密码

1. **Edmonds-Karp 如何治好 $U=1000$ 的震荡病？**
   在 4 节点菱形图上，$s \to a \to t$ 和 $s \to b \to t$ 长度只有 $2$，而绕道中轴桥的 $s \to a \to b \to t$ 长度是 $3$。BFS 只挑最短路径，根本不屑走那条长度为 $3$ 的陷阱桥，两步瞬间收工！
2. **Dinic 的“当前弧优化”为什么神乎其技？**
   在分层图里用 DFS 疯狂寻找可推流的 $s \to t$ 路径时，假设节点 $u$ 的前 $3$ 条出边刚刚都被 DFS 试过了——要么已经**完全满流**，要么下游通往 $t$ 的子图已经被彻底堵成**死胡同**！既然本阶段内绝不往分层图里加新正向边，这 $3$ 条边在本阶段余下的时间里**永远不可能再推出哪怕 $1$ 滴水**！给每个点配一个指针 `ptr[u]`，每次试完就 `ptr[u] += 1` 永久跳过，整张图每一条边在每个阶段至多被“撞墙淘汰”一次！
3. **Push-Relabel 的物理沙盘直觉**：
   把每个顶点想成一座水塔，高度 $h(v)$ 是水塔的海拔。开始时把源点水塔 $s$ 猛抬到海拔 $n = |V|$，其余水塔全在海拔 $0$，打开 $s$ 的全部水闸把所有出边灌满——于是相邻水塔瞬间蓄起了“盈余水（Excess $e(v) > 0$）”。接下来循环做两件极简的局部动作：
   * **顺坡推水（Push）**：如果我有盈余水，且旁边有个残量没满的邻居正好比我**低一格**（$h(u) = h(v) + 1$），就把水推过去！
   * **垫高水塔（Relabel）**：如果我有盈余水，却发现周围所有还能通水的邻居竟然全都跟我一样高甚至比我高（水倒不出去！），就把我自己原地抬高到“最矮可通邻居海拔 $+1$”，立刻就能顺坡泄洪！
   * 当所有中间水塔全部排空时，能送去 $t$ 的水全进了海拔 $0$ 的终点 $t$，送不下去的多余水因为沿途水塔一路被垫高到超过 $n$，最终沿着反向退流管**全部倒流回了海拔 $n$ 的源点 $s$**！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 Edmonds-Karp 定理：残量距离单调不减与 $|V||E|/2$ 增广上界

> [!abstract] 引理 2.2.1（最短路增广下的残量距离单调不减引理）
> 设 $f$ 是可行流，$P$ 是残量网络 $G_f$ 中一条**边数最少**的 $s \to t$ 增广路，沿 $P$ 增广得到新流 $f'$ 及新残量网络 $G_{f'}$。则对图中的**每一个顶点 $v \in V$**，均有：
>
> $$
> d_{f'}(s, v) \ge d_f(s, v), \qquad \text{以及对偶地} \qquad d_{f'}(v, t) \ge d_f(v, t).
> $$

> [!tip] 草稿思维（Scratchwork：抓出新图里“距离变短且离 $s$ 最近”的首犯 $v$！）
> 为什么沿最短路增广绝对不会变出“抄近道的捷径”？
> * 增广只干了两件事：删掉几条饱和弧（删边只会让距离变长，绝不会变短），以及**沿着 $P$ 反向塞入了几条新弧 $(x, y)$**！
> * 唯一可能造出捷径的嫌疑犯，就是这些**新生的反向弧 $(x, y)$**！可它们是从哪来的？是因为原弧 $(y, x)$ 刚刚躺在 $G_f$ 的**最短路 $P$** 上！既然 $(y, x)$ 是最短路上的正向步，在旧图里 $x$ 必比 $y$ **更远一步**：$d_f(s, x) = d_f(s, y) + 1$！
> * 那新生的反向弧 $(x, y)$ 是**开倒车**（从离 $s$ 更远的点 $x$ 退回更近的点 $y$）！开倒车怎么可能帮你抄近道呢？！
> * 把这个直觉变成严密反证：盯住违例集合 $\{v : d_{f'}(s, v) < d_f(s, v)\}$ 中新距离 $d_{f'}(s, v)$ **最小**的顶点 $v$，考察新图最短路最后一步 $(u, v)$：因为 $u$ 离 $s$ 更近，所以 $u$ 没违例（$d_{f'}(s, u) \ge d_f(s, u)$）；不管 $(u, v)$ 是旧图本来就有的弧还是新生的开倒车弧，带进去一算都会立刻导出 $d_{f'}(s, v) \ge d_f(s, v)$，当场打脸！

> [!example]- 正式证明（点击展开自测）
> 先证 $d_{f'}(s, v) \ge d_f(s, v)$。反证：假设存在顶点使不等式不成立，则非空违例集 $B := \{v \in V : d_{f'}(s, v) < d_f(s, v)\}$ 中必有至少一个顶点 $v$ 使得新距离 $d_{f'}(s, v)$ 达到最小（注意 $d_{f'}(s, v) < d_f(s, v) \le +\infty$，故 $v$ 在 $G_{f'}$ 中从 $s$ 有限可达）。
>
> 1. 显然 $v \neq s$（因 $d_{f'}(s, s) = 0 = d_f(s, s)$）。在 $G_{f'}$ 中取一条从 $s$ 到 $v$ 的最短路径，设该路径上进入 $v$ 的最后一条弧为 $(u, v) \in A_{f'}$，则
>
> $$
> d_{f'}(s, v) = d_{f'}(s, u) + 1.
> $$
>
> 2. 因 $d_{f'}(s, u) < d_{f'}(s, v)$，由 $v$ 的极小性知 $u \notin B$，即
>
> $$
> d_{f'}(s, u) \ge d_f(s, u).
> $$
>
> 3. 下面按弧 $(u, v) \in A_{f'}$ 的来源分两种情形：
>    * **情形一：$(u, v)$ 原本就在旧残量网络 $A_f$ 中**。则由旧图的三角不等式 $d_f(s, v) \le d_f(s, u) + 1$，结合上两式得
>
> $$
> d_f(s, v) \le d_f(s, u) + 1 \le d_{f'}(s, u) + 1 = d_{f'}(s, v),
> $$
>
>      与 $v \in B$（$d_{f'}(s, v) < d_f(s, v)$）矛盾！
>    * **情形二：$(u, v) \notin A_f$，它是本次增广新产生的反向弧**。这意味着反弧 $(v, u)$ 必然位于本次增广的最短路径 $P$ 上！由最短路最优子结构（[[do-ch01-s03-shortest-paths-and-dynamic-programming|定理 1.3.1]]），必有 $d_f(s, u) = d_f(s, v) + 1$。代入前两式得
>
> $$
> d_{f'}(s, v) = d_{f'}(s, u) + 1 \ge d_f(s, u) + 1 = d_f(s, v) + 2 > d_f(s, v),
> $$
>
>      同样与 $v \in B$ 矛盾！
>
> 两种情形皆矛盾，故 $B = \emptyset$，即对一切 $v \in V$ 均有 $d_{f'}(s, v) \ge d_f(s, v)$。
>
> **对偶结论 $d_{f'}(v, t) \ge d_f(v, t)$**：将残量网络中所有弧方向完全翻转（并交换 $s$ 与 $t$），原最短 $s \to t$ 增广路 $P$ 恰是翻转图的最短 $t \to s$ 增广路，直接应用前半部分即得 $d_{f'}(v, t) \ge d_f(v, t)$！ $\blacksquare$

手握这把双向单调利刃，我们就能一气呵成地证明 Edmonds-Karp 的精确上界 **$|V||E|/2$**！

> [!abstract] 定理 2.2.2（Edmonds-Karp 强多项式定理, 1972）
> 在 Ford-Fulkerson 方法中，若每次都通过 BFS 选取**边数最少**的残量增广路（Edmonds-Karp 算法），则：
> 1. 总增广次数**至多为 $\frac{|V||E|}{2}$**；
> 2. 每次 BFS 与路径更新耗时 $O(|E|)$（假设图连通或仅扫描从 $s$ 可达弧），故算法总时间复杂度为强多项式
>
> $$
> O\bigl(|V||E|^2\bigr).
> $$

> [!tip] 草稿思维（Scratchwork：每次“掉头用反弧”，全球 $s$-$t$ 最短距离暴涨 $+2$！）
> 每次增广至少会把一条**关键弧**打满踢出残量图。让我们盯住原图中的某一条弧 $e = (u, v) \in A$（连同它的反向退流孪生弧 $(v, u)$ 一起看作一对搭档）：
> * 假如在时刻 $t_1$，正向弧 $(u, v)$ 在一条最短增广路上当了一回关键弧（被踢出残量图）。当时它躺在最短路上，必满足
>
> $$
> d_1(s, t) = d_1(s, u) + 1 + d_1(v, t), \qquad d_1(s, v) = d_1(s, u) + 1, \qquad d_1(u, t) = d_1(v, t) + 1.
> $$
>
> * 之后如果想让这对搭档**再次**出现关键弧事件——无论是反向弧 $(v, u)$ 自己变成关键弧，还是 $(v, u)$ 先被用过一遍把 $(u, v)$ 重新复活再让 $(u, v)$ 变关键弧——中途**必然有某个更晚的时刻 $t_2$，反向弧 $(v, u)$ 躺在了最短 $s \to t$ 增广路上！**
> * 看看时刻 $t_2$ 的全球 $s \to t$ 最短距离 $d_2(s, t)$ 发生了什么神变：
>
> $$
> d_2(s, t) = d_2(s, v) + 1 + d_2(u, t) \ge \bigl(d_1(s, u) + 1\bigr) + 1 + \bigl(d_1(v, t) + 1\bigr) = d_1(s, t) + 2!
> $$
>
> **天呐！一对弧每连续发生两次关键饱和，整个图的 $s \to t$ 最短距离就至少硬生生飙升 $+2$！**
> 因为无环简单路径的长度最多只能从 $1$ 爬到 $|V| - 1$，步长 $\ge 2$ 最多只能迈 **$|V|/2$** 步！全图共有 $|E|$ 条原弧，所以总增广次数死死锁死在 $|V||E|/2$ 以内！

> [!example]- 正式证明（点击展开自测）
> 对原网络中的每条弧 $e = (u, v) \in A$，将其正向残量弧 $e^+ = (u, v)$ 与配对的反向残量弧 $e^- = (v, u)$ 统称为**弧对 $\{e^+, e^-\}$**。
>
> **核心主张**：设弧 $a \in \{e^+, e^-\}$ 在第 $k_1$ 次增广时被使用（出现在最短增广路 $P_{k_1}$ 上），而其反向搭档 $\bar{a}$ 在之后的第 $k_2 > k_1$ 次增广时被使用（出现在 $P_{k_2}$ 上）。则两次增广时的全图最短路长度满足
>
> $$
> d_{k_2}(s, t) \ge d_{k_1}(s, t) + 2.
> $$
>
> *主张之证明*：不妨设 $a = (u, v)$、$\bar{a} = (v, u)$。因为 $(u, v)$ 位于第 $k_1$ 轮的最短 $s \to t$ 路径上，必有
>
> $$
> d_{k_1}(s, v) = d_{k_1}(s, u) + 1, \qquad d_{k_1}(u, t) = d_{k_1}(v, t) + 1, \qquad d_{k_1}(s, t) = d_{k_1}(s, u) + 1 + d_{k_1}(v, t).
> $$
>
> 又因 $(v, u)$ 位于第 $k_2$ 轮的最短 $s \to t$ 路径上，由引理 2.2.1 反复递推知 $d_{k_2}(s, v) \ge d_{k_1}(s, v)$ 且 $d_{k_2}(u, t) \ge d_{k_1}(u, t)$，因此
>
> $$
> d_{k_2}(s, t) = d_{k_2}(s, v) + 1 + d_{k_2}(u, t) \ge d_{k_1}(s, v) + 1 + d_{k_1}(u, t) = \bigl(d_{k_1}(s, u) + 1\bigr) + 1 + \bigl(d_{k_1}(v, t) + 1\bigr) = d_{k_1}(s, t) + 2.
> $$
>
> **统计总关键饱和次数**：设弧对 $\{e^+, e^-\}$ 在算法全程中依次在轮次 $k_1 < k_2 < \dots < k_r$ 充当关键弧（被饱和而从残量图消失）。考察任意相邻两次 $k_i$ 与 $k_{i+1}$：
> * 若第 $k_i$ 次和第 $k_{i+1}$ 次饱和的是**互为反向的弧**（如先 $e^+$ 后 $e^-$），由核心主张立得 $d_{k_{i+1}}(s, t) \ge d_{k_i}(s, t) + 2$；
> * 若两次饱和的是**同一条弧**（如都是 $e^+$），因为 $e^+$ 在第 $k_i$ 轮饱和后即刻从残量图消失，在它重新出现并再次饱和之前，必然存在某中间轮次 $k^* \in (k_i, k_{i+1})$ 使用了反向弧 $e^-$！先后对 $(k_i, k^*)$ 和 $(k^*, k_{i+1})$ 应用核心主张，得 $d_{k_{i+1}}(s, t) \ge d_{k^*}(s, t) + 2 \ge d_{k_i}(s, t) + 4 \ge d_{k_i}(s, t) + 2$。
>
> 由此，数列 $d_{k_1}(s, t), d_{k_2}(s, t), \dots, d_{k_r}(s, t)$ 落在整数区间 $[1, |V| - 1]$ 内且相邻两项之差均 $\ge 2$，故
>
> $$
> 1 + 2(r - 1) \le d_{k_r}(s, t) \le |V| - 1 \implies r \le \frac{|V|}{2}.
> $$
>
> 每次增广至少产生 $1$ 条关键弧，全图共 $|E|$ 个原弧对，故总增广次数至多为
>
> $$
> \sum_{e \in A} \frac{|V|}{2} = \frac{|V||E|}{2}.
> $$
>
> 每次 BFS 寻路与沿路更新消耗 $O(|E|)$ 时间（孤立点可忽略），总时间复杂度为 $O(|V||E|^2)$。 $\blacksquare$

---

### 4.2 Dinic 算法：分层图阻塞流、当前弧优化与单位容量惊喜

Edmonds-Karp 在同一距离层 $d(s, t) = \ell$ 上可能会反复跑几百次 BFS、每次只挤出一条增广路。Dinic 拍案而起：**干嘛把所有长度为 $\ell$ 的路径拆成几百次 BFS 慢慢找？干脆一次 BFS 建出分层图 $L_f$，一口气在 $L_f$ 里推满一个阻塞流 $g$，直接把最短距离 $d(s, t)$ 踹到 $\ge \ell + 1$！**

> [!abstract] 引理 2.2.3（阻塞流严格推高分层距离引理）
> 设 $L_f$ 是当前残量网络 $G_f$ 的分层图，$g$ 是 $L_f$ 上的任意一个**阻塞流**，令 $f' = f + g$。则在新残量网络 $G_{f'}$ 中，从 $s$ 到 $t$ 的最短路长度**严格增加**：
>
> $$
> d_{f'}(s, t) \ge d_f(s, t) + 1.
> $$

> [!tip] 草稿思维（Scratchwork：想在新图走到 $t$，必须至少走一步“非前进层弧”！）
> 记住分层图 $L_f$ 的定义：它收集了 $G_f$ 里所有让层号恰好 $+1$ 的“下楼直梯弧”（$d_f(s, v) = d_f(s, u) + 1$）。
> * 除此之外，新残量图 $G_{f'}$ 里其它所有可能出现的弧——无论是旧图里的平层弧/倒退弧，还是阻塞流 $g$ 新造出来的反向弧——**每一条都满足层号增量 $d_f(s, v) - d_f(s, u) \le 0$**（平走或者倒退！）！
> * 现在看新图 $G_{f'}$ 里任意一条从 $s$ 到 $t$ 的最短路 $P'$：它有没有可能**全程都只走 $L_f$ 的直梯弧**？绝对不可能！因为 $g$ 是阻塞流，已经把 $L_f$ 里每一条 $s \to t$ 路径都至少卡断了一条边！
> * 所以 $P'$ 里**至少有一条弧不是直梯弧**（层号增量 $\le 0$），其余 $|P'| - 1$ 条弧每条最多让层号 $+1$。从第 $0$ 层爬到第 $d_f(s, t)$ 层，步数 $|P'|$ 怎么可能不至少是 $d_f(s, t) + 1$ 呢？！

> [!example]- 正式证明（点击展开自测）
> 若 $t$ 在 $G_{f'}$ 中不可达，则 $d_{f'}(s, t) = +\infty \ge d_f(s, t) + 1$，平凡成立。
> 否则，在 $G_{f'}$ 中取一条从 $s$ 到 $t$ 的最短有向路径 $P' = (s = v_0, v_1, \dots, v_k = t)$，其长度为 $k = d_{f'}(s, t)$。
>
> 首先检验 $P'$ 上每条弧 $(v_i, v_{i+1}) \in A_{f'}$ 在旧层号函数 $\ell(v) := d_f(s, v)$ 下的跃迁量 $\ell(v_{i+1}) - \ell(v_i)$：
> * 若 $(v_i, v_{i+1}) \in A_f$，由旧图三角不等式必有 $\ell(v_{i+1}) \le \ell(v_i) + 1$，且等号成立当且仅当 $(v_i, v_{i+1}) \in A_L$（是分层图弧）；
> * 若 $(v_i, v_{i+1}) \notin A_f$，则它必是沿阻塞流 $g$ 增广后新产生的反向弧，即反弧 $(v_{i+1}, v_i) \in A_L$，从而 $\ell(v_i) = \ell(v_{i+1}) + 1$，即 $\ell(v_{i+1}) - \ell(v_i) = -1 \le 0$。
>
> 其次，$P'$ 不可能全部由 $L_f$ 中在 $G_{f'}$ 里依然剩余正残量的弧构成——否则 $P'$ 就是 $L_f$ 上一条未被 $g$ 饱和的 $s \to t$ 路径，与 $g$ 是 $L_f$ 上的阻塞流矛盾！
>
> 因此，$P'$ 上至少存在一个下标 $j$ 使 $(v_j, v_{j+1}) \notin A_L$，从而 $\ell(v_{j+1}) - \ell(v_j) \le 0$；而其余 $k - 1$ 条弧均满足 $\ell(v_{i+1}) - \ell(v_i) \le 1$。将所有 $k$ 条弧的层号差累加，左侧伸缩相消：
>
> $$
> d_f(s, t) = \ell(t) - \ell(s) = \sum_{i=0}^{k-1} \bigl(\ell(v_{i+1}) - \ell(v_i)\bigr) \le (k - 1) \cdot 1 + 0 = k - 1.
> $$
>
> 移项立得 $d_{f'}(s, t) = k \ge d_f(s, t) + 1$。 $\blacksquare$

> [!abstract] 定理 2.2.4（Dinic 算法复杂度定理, 1970）
> 采用“BFS 建分层图 + 带**当前弧优化**的 DFS 寻找阻塞流”实现的 Dinic 算法：
> 1. 最多运行 **$|V| - 1$ 个阶段（Phases）**即终止并输出精确最大流；
> 2. 每个阶段寻找阻塞流的时间复杂度为 $O(|V||E|)$；
> 3. 一般容量网络上的总时间复杂度为强多项式
>
> $$
> O\bigl(|V|^2 |E|\bigr).
> $$
>
> **【进阶惊喜：单位容量网络与二分图】**
> 若网络中所有弧容量均为 $1$（单位容量网络），Dinic 复杂度自动坍缩至 $O\bigl(|E| \cdot \min(|V|^{2/3}, |E|^{1/2})\bigr)$；若进一步每个中间节点满足“入度 $\le 1$ 或出度 $\le 1$”（例如 [[do-ch03-s01-bipartite-matching-hall-and-konig|第 3.1 节]] 的二分图最大匹配网络！），Dinic 的总时间更是自动降维到惊人的 **$O(|E|\sqrt{|V|})$**（与 Hopcroft-Karp 算法同阶！）！

> [!example]- 正式证明（点击展开自测）
> **一般网络 $O(|V|^2|E|)$ 证明**：
> 1. **阶段数上界**：初始 $d_f(s, t) \ge 1$，由引理 2.2.3 每完成一个阶段 $d_f(s, t)$ 至少严格增 $+1$，而任何简单路径长度至多为 $|V| - 1$，故至多执行 $|V| - 1$ 个阶段后 $t$ 必在残量图中不可达，此时由定理 2.1.2 已得全局最大流。
> 2. **单阶段 $O(|V||E|)$ 势能摊还分析**：
>    在单个阶段内，每次对 `dfs(s, inf)` 的调用结果只有两种：
>    * **成功推进一条长度 $\le |V| - 1$ 的增广路**：沿路径更新流量耗时 $O(|V|)$，且**至少饱和 $L_f$ 中的一条弧**（该弧从此在本阶段不可再用）。全图至多有 $|E|$ 条分层弧，故本阶段成功推流至多发生 $|E|$ 次，总耗时 $O(|V||E|)$！
>    * **探测死胡同并推进当前弧指针 `ptr[u] += 1`**：当递归 `dfs(v, ...)` 返回 $0$（表示在当前分层图里经由弧 $(u, v)$ 已无法把任何水送到 $t$），算法将 `ptr[u]` 永久加 $1$，本阶段绝不再看这条弧！因为全图所有顶点的邻接表总长度为 $O(|E|)$，所以本阶段指针推进（含失败回溯）总次数严格受限于 $O(|E|)$！
>    * 将“建图 BFS $O(|E|)$ + 指针淘汰 $O(|E|)$ + 饱和推流 $O(|V||E|)$”相加，单阶段精确为 $O(|V||E|)$，乘以至多 $|V| - 1$ 个阶段即得总复杂度 $O(|V|^2|E|)$！
>
> **单位容量网络 $O(|E|\sqrt{|E|})$ 与简单单位网络 $O(|E|\sqrt{|V|})$ 证明精要**：
> * 单位容量下，每次成功推流都会饱和路径上的**全部**弧，单阶段无需重复经过同一条弧，故单阶段总耗时从 $O(|V||E|)$ 骤降为 **$O(|E|)$**！
> * 运行完前 $K$ 个阶段后，由引理 2.2.3 必有 $d_f(s, t) \ge K$，于是分层图至少有 $K$ 个非空顶点层 $V_0, V_1, \dots, V_K$（及相邻层间边集 $E_1, \dots, E_K$）：
>   * **边鸽巢原理（一般单位网络）**：$\sum_{i=1}^K |E_i| \le |E|$，故必存在某层间割边数 $|E_{i^*}| \le |E|/K$。该割的容量 $\le |E|/K$，即剩余最大流 $\le |E|/K$，后续每阶段至少增流 $+1$，最多再跑 $|E|/K$ 阶段！取 $K = \lceil \sqrt{|E|} \rceil$，总阶段数 $\le 2\sqrt{|E|}$，总时间 $O(|E|^{3/2})$！
>   * **点鸽巢原理（二分图等简单单位网络：每个中间点入度 $\le 1$ 或出度 $\le 1$）**：$\sum_{i=1}^{K-1} |V_i| \le |V|$，故必存在一层顶点数 $|V_{i^*}| \le |V|/K$；因每点最多承载 $1$ 单位流，剩余最大流 $\le |V|/K$！取 $K = \lceil \sqrt{|V|} \rceil$，总阶段数 $\le 2\sqrt{|V|}$，总时间 **$O(|E|\sqrt{|V|})$**！ $\blacksquare$

---

### 4.3 Push-Relabel（预流推进）：有效高度标号与正确性证明

现在我们把思维切换到一个彻底不同的平行宇宙——**不需要任何全局路径搜索，只靠局部高度差推流**的 Goldberg–Tarjan 预流推进法！

> [!abstract] 定义 2.2.5（预流与有效高度函数 / Preflow & Valid Height Labeling）
> 1. **预流（Preflow）**：函数 $f: A \to \mathbb{R}_{\ge 0}$ 满足容量约束 $0 \le f(e) \le c(e)$，并将守恒条件放宽为对所有中间节点允许非负**盈余（Excess）**：
>
> $$
> e_f(v) := \sum_{e \in \delta^-(v)} f(e) - \sum_{e \in \delta^+(v)} f(e) \ge 0, \qquad \forall v \in V \setminus \{s\}.
> $$
>
>    若某中间节点 $v \in V \setminus \{s, t\}$ 满足 $e_f(v) > 0$，称 $v$ 为**活跃节点（Active Vertex）**。
> 2. **有效高度函数（Valid Height Labeling）**：整数函数 $h: V \to \mathbb{Z}_{\ge 0}$ 称为关于预流 $f$ 的有效高度标号，如果满足：
>    * **边界海拔**：$h(s) = |V|$ 且 $h(t) = 0$；
>    * **缓坡约束（Steepness Condition）**：对残量网络 $G_f$ 中的**每一条**残量弧 $(u, v) \in A_f$，下坡落差不超过 $1$，即
>
> $$
> h(u) \le h(v) + 1, \qquad \forall (u, v) \in A_f.
> $$

**通用 Push-Relabel 算法**仅包含初始化和两条局部原子操作：
* **初始化**：令 $h(s) \leftarrow |V|$，其余 $h(v) \leftarrow 0$；把源点 $s$ 的所有出弧全部推满 $f(s, v) \leftarrow c(s, v)$（使出弧饱和从残量图消失，防止违背 $h(s) \le h(v)+1$！），其余弧置 $0$。
* **循环**（只要还存在活跃中间节点 $u \in V \setminus \{s, t\}$ 满足 $e_f(u) > 0$）：
  1. **`Push(u, v)`**：若存在残量弧 $(u, v) \in A_f$ 满足 $h(u) = h(v) + 1$，则沿 $(u, v)$ 推送 $\delta = \min\bigl(e_f(u),\; c_f(u, v)\bigr)$ 单位流（若 $\delta = c_f(u, v)$ 称为**饱和推进**，否则称为**非饱和推进**）。
  2. **`Relabel(u)`**：若不存在任何满足 $h(u) = h(v) + 1$ 的残量出弧 $(u, v) \in A_f$（即对所有残量出邻点均有 $h(u) \le h(v)$），则把 $u$ 原地拔高至

$$
h(u) \leftarrow 1 + \min_{(u, v) \in A_f} h(v).
$$

> [!abstract] 定理 2.2.6（Push-Relabel 高度有效性、无增广路与终止最优性定理）
> 在通用 Push-Relabel 算法运行全程中：
> 1. **（不变式保持）** 初始化以及每一次 `Push` 和 `Relabel` 操作都严格保持 $f$ 是合法预流、$h$ 是有效高度函数；
> 2. **（高度封锁引理）** 只要存在关于预流 $f$ 的有效高度函数 $h$，残量网络 $G_f$ 中就**绝不可能存在任何从 $s$ 到 $t$ 的有向路径**；
> 3. **（高度上界与有限终止）** 对任意活跃顶点 $u$，$G_f$ 中必存在从 $u$ 回到源点 $s$ 的有向路径；由此恒有 $h(u) \le 2|V| - 1$，且算法必在 $O(|V|^2|E|)$ 次操作内终止；
> 4. **（最优性）** 算法终止时（不再存在活跃节点），$f$ 必是一个合法的**全局最大 $s$-$t$ 流**！

> [!tip] 草稿思维（Scratchwork：三步把高度函数玩出魔术！）
> * **为什么有有效高度函数就一定没有 $s \to t$ 路？** 源点在海拔 $|V|$ 楼，终点在 $0$ 楼，而每走一条残量弧最多只能下一层楼（$h(u) - h(v) \le 1$）！整张图总共只有 $|V|$ 个顶点，任何简单路径最多只能走 $|V| - 1$ 步——你从 $|V|$ 楼往下走最多 $|V| - 1$ 层，连 $1$ 楼都下不去，**物理上绝无可能踩到 $0$ 楼的 $t$！**
> * **这不就跟 Ford-Fulkerson 彻底反过来了吗？**
>   * Ford-Fulkerson / EK / Dinic 维护的是 **“始终是合法可行流，努力消灭残量 $s \to t$ 路径”**（原始可行，追赶对偶最优）；
>   * Push-Relabel 维护的是 **“始终没有残量 $s \to t$ 路径（对偶一直满足最优封锁！），努力把盈余排干恢复流量守恒”**（对偶最优，追赶原始可行——像极了 [[co-ch04-s04-dual-simplex-and-sensitivity-analysis|对偶单纯形法]]！）！
> * **为什么高度不会无限涨上天？** 任何一个手头攒着多余水的活跃节点 $u$，这些水归根结底都是从 $s$ 推过来的——顺着已推流量的反向退流弧往回摸，必定有一条残量路径能摸回海拔 $|V|$ 的源点 $s$！最多走 $|V|-1$ 步，每步最多下 $1$ 层，所以 $u$ 的海拔最多涨到 $|V| + (|V| - 1) = 2|V| - 1$！

> [!example]- 正式证明（点击展开自测）
> **（1）不变式保持**：
> * *初始化*：源点所有出弧均已满流，故 $G_f$ 中不含从 $s$ 出发的弧；其余弧满足 $h(u) = 0 \le h(v) + 1$，有效！且 $e_f(v) = c(s, v) \ge 0$，预流合法！
> * *`Push(u, v)`*：推流 $\delta = \min(e_f(u), c_f(u, v))$ 显然保持 $0 \le f \le c$ 且 $e_{f'}(u) = e_f(u) - \delta \ge 0$、$e_{f'}(v) = e_f(v) + \delta \ge 0$。残量网络中最多新增一条反向弧 $(v, u)$，因为推进前有 $h(u) = h(v) + 1$，新弧满足 $h(v) = h(u) - 1 \le h(u) + 1$，缓坡约束完美保持！
> * *`Relabel(u)`*：注意活跃点 $u$ 必有 $e_f(u) > 0$，即至少有一条入流为正的原弧，故其反向退流弧必在 $A_f$ 中（因此 $\min_{(u,v)\in A_f} h(v)$ 取在非空集上，有限定义）。拔高后 $h'(u) = 1 + \min_{(u,v)\in A_f} h(v)$，故对所有残量出弧 $(u, v) \in A_f$ 自动满足 $h'(u) \le h(v) + 1$；对所有残量入弧 $(w, u) \in A_f$，因 $h'(u) > h(u)$，原有 $h(w) \le h(u) + 1 < h'(u) + 1$ 更加成立！
>
> **（2）高度封锁引理**：
> 反证。若 $G_f$ 中存在从 $s$ 到 $t$ 的简单路径 $P = (s = v_0, v_1, \dots, v_k = t)$，则边数 $k \le |V| - 1$。对 $P$ 上每条弧累加缓坡约束 $h(v_i) - h(v_{i+1}) \le 1$，左侧伸缩相消得
>
> $$
> |V| = h(s) - h(t) = \sum_{i=0}^{k-1} \bigl(h(v_i) - h(v_{i+1})\bigr) \le k \le |V| - 1,
> $$
>
> 矛盾！故 $G_f$ 中绝无 $s \to t$ 有向路径。
>
> **（3）高度上界 $h(u) \le 2|V| - 1$ 与终止性**：
> 设 $u \in V \setminus \{s, t\}$ 满足 $e_f(u) > 0$。令 $R := \{v \in V : G_f \text{ 中存在从 } u \text{ 到 } v \text{ 的有向路径}\}$。反证假设 $s \notin R$，令 $\bar{R} = V \setminus R$（于是 $s \in \bar{R},\; u \in R$）：
> * 对任意原弧 $(x, y) \in A$ 若 $x \in \bar{R}, y \in R$，若 $f(x, y) > 0$ 则反向残量弧 $(y, x) \in A_f$，这将把 $x$ 拉入 $R$，矛盾！故必有 $f(x, y) = 0$，即总流入 $R$ 的流量 $f(\delta^-(R)) = 0$！
> * 将 $R$ 内所有顶点的盈余定义求和（$s \notin R$，每点均有 $e_f(v) \ge 0$），内部弧两两抵消得
>
> $$
> 0 < e_f(u) \le \sum_{v \in R} e_f(v) = f(\delta^-(R)) - f(\delta^+(R)) = 0 - f(\delta^+(R)) \le 0,
> $$
>
>   矛盾！故必有 $s \in R$，即 $G_f$ 中存在从 $u$ 到 $s$ 的简单路径（长 $\le |V| - 1$）。沿该路径累加缓坡约束 $h(v_i) - h(v_{i+1}) \le 1$ 立得
>
> $$
> h(u) - h(s) \le |V| - 1 \implies h(u) \le 2|V| - 1.
> $$
>
> 由此可得三项精确计数（详细势能论证留作习题 4）：
> * 每个顶点 $v \notin \{s, t\}$ 每次 `Relabel` 高度至少 $+1$ 且永不下降，故每点至多 `Relabel` $2|V|-1$ 次，全图总 `Relabel` 次数 $< 2|V|^2$；
> * 同一条弧 $(u, v)$ 每连续两次饱和推进之间，必须先有一次反弧 $(v, u)$ 的推进，致使 $h(u) + h(v)$ 至少涨 $+2$，故总饱和推进次数 $\le 2|V||E|$；
> * 定义势函数 $\Phi := \sum_{v \text{ 活跃}} h(v) \ge 0$：每次非饱和推进使 $u$ 失活且最多激活低一格的 $v$，$\Phi$ **严格下降至少 $1$**；而全部 `Relabel` 与饱和推进对 $\Phi$ 的总抬升量分别至多为 $2|V|^2$ 与 $(2|V|-1)\cdot 2|V||E| = O(|V|^2|E|)$，因此非饱和推进次数严格受限于 $O(|V|^2|E|)$，算法必在 $O(|V|^2|E|)$ 时间内终止！
>
> **（4）终止最优性**：
> 算法终止时所有 $v \in V \setminus \{s, t\}$ 均有 $e_f(v) = 0$，即满足全部流量守恒约束，$f$ 成为合法可行 $s$-$t$ 流；又由（2）知 $G_f$ 中无 $s \to t$ 增广路，直接由 [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson|定理 2.1.2]] 断定 $f$ 必为全局最大流！ $\blacksquare$

---

## 5. 现实应用与计算建模：150 节点分层网络基准大对决（Python 实战）

理论复杂度告诉我们 Dinic（$O(|V|^2 |E|)$）在稠密或中大型分层网络上会碾压 Edmonds-Karp（$O(|V||E|^2)$），并且两者的残量距离都应当严格服从引理 2.2.1 与引理 2.2.3 的单调定律。

让我们亲手编写工业级整洁的 **`edmonds_karp`** 与带**当前弧优化**的 **`dinic`**，生成一张 **$150$ 节点、$1381$ 条弧的随机多层通信/物流网络**（含层内侧向重路由边与稀疏跨层捷径），实测三方精确核对（手写 EK vs 手写 Dinic vs `nx.maximum_flow`）与毫秒级速度对决！

```python
from collections import deque
import random
import time
import networkx as nx

# =========================================================
# 1. 手写 Edmonds-Karp（BFS 最短增广路 + 距离单调性监测）
# =========================================================
def edmonds_karp(n, edges, s, t):
    adj = [[] for _ in range(n)]
    for u, v, cap in edges:
        adj[u].append([v, cap, len(adj[v])])
        adj[v].append([u, 0, len(adj[u]) - 1])

    max_flow = 0
    augmentations = 0
    dist_history = []

    while True:
        parent = [None] * n
        dist = [-1] * n
        dist[s] = 0
        q = deque([s])
        while q and dist[t] == -1:
            u = q.popleft()
            for idx, (v, cap, _) in enumerate(adj[u]):
                if cap > 0 and dist[v] == -1:
                    dist[v] = dist[u] + 1
                    parent[v] = (u, idx)
                    q.append(v)
        if dist[t] == -1:
            break

        dist_history.append(dist[t])
        bottleneck = float("inf")
        curr = t
        while curr != s:
            u, idx = parent[curr]
            bottleneck = min(bottleneck, adj[u][idx][1])
            curr = u
        curr = t
        while curr != s:
            u, idx = parent[curr]
            rev_idx = adj[u][idx][2]
            adj[u][idx][1] -= bottleneck
            adj[curr][rev_idx][1] += bottleneck
            curr = u

        max_flow += bottleneck
        augmentations += 1

    is_monotone = all(dist_history[i] <= dist_history[i + 1] for i in range(len(dist_history) - 1))
    return max_flow, augmentations, dist_history, is_monotone

# =========================================================
# 2. 手写 Dinic（分层图 BFS + 阻塞流 DFS + 当前弧优化）
# =========================================================
def dinic(n, edges, s, t):
    adj = [[] for _ in range(n)]
    for u, v, cap in edges:
        adj[u].append([v, cap, len(adj[v])])
        adj[v].append([u, 0, len(adj[u]) - 1])

    max_flow = 0
    phases = 0
    dfs_pushes = 0
    phase_dists = []

    while True:
        # 阶段一：BFS 构建分层图 Level Graph
        level = [-1] * n
        level[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v, cap, _ in adj[u]:
                if cap > 0 and level[v] == -1:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[t] == -1:
            break

        phases += 1
        phase_dists.append(level[t])
        ptr = [0] * n  # 当前弧优化指针：本阶段内单调推进

        def dfs(u, pushed):
            nonlocal dfs_pushes
            if u == t or pushed == 0:
                return pushed
            while ptr[u] < len(adj[u]):
                idx = ptr[u]
                v, cap, rev_idx = adj[u][idx]
                if level[v] == level[u] + 1 and cap > 0:
                    tr = dfs(v, min(pushed, cap))
                    if tr > 0:
                        adj[u][idx][1] -= tr
                        adj[v][rev_idx][1] += tr
                        if u == s:
                            dfs_pushes += 1
                        return tr
                ptr[u] += 1  # 当前弧已榨干或不通向 t，本阶段永久跳过！
            return 0

        # 阶段二：在当前分层图上反复推流直至构成阻塞流
        while True:
            pushed = dfs(s, float("inf"))
            if pushed == 0:
                break
            max_flow += pushed

    strictly_increasing = all(phase_dists[i] < phase_dists[i + 1] for i in range(len(phase_dists) - 1))
    return max_flow, phases, dfs_pushes, phase_dists, strictly_increasing

# =========================================================
# 3. 构造 150 节点随机分层网络并开展基准对比
# =========================================================
def generate_layered_network(seed=2026):
    """150 节点分层网络：s(0) + 8 个中间层 + t(149)，含层内侧向边与跨层捷径。"""
    rng = random.Random(seed)
    n = 150
    s, t = 0, n - 1
    layer_sizes = [19, 19, 19, 19, 18, 18, 18, 18]  # sum = 148
    layers = [[s]]
    cur = 1
    for sz in layer_sizes:
        layers.append(list(range(cur, cur + sz)))
        cur += sz
    layers.append([t])

    edges = []
    seen = set()

    def add_edge(u, v, cap):
        if u != v and (u, v) not in seen:
            seen.add((u, v))
            edges.append((u, v, cap))

    for v in layers[1]:
        add_edge(s, v, rng.randint(50, 120))
    for u in layers[-2]:
        add_edge(u, t, rng.randint(50, 120))

    # 相邻层连接 + 层内重路由边 + 稀疏跨两层捷径（激发多阶段分层距离爬升）
    for li in range(1, len(layers) - 2):
        for u in layers[li]:
            for v in rng.sample(layers[li + 1], k=6):
                add_edge(u, v, rng.randint(4, 22))
            for v in rng.sample(layers[li], k=4):
                if u != v:
                    add_edge(u, v, rng.randint(5, 20))
            if li + 2 < len(layers) - 1 and rng.random() < 0.35:
                for v in rng.sample(layers[li + 2], k=2):
                    add_edge(u, v, rng.randint(2, 8))

    return n, edges, s, t

n_nodes, edges_bench, s_node, t_node = generate_layered_network(seed=2026)

t0 = time.perf_counter()
ek_flow, ek_augs, ek_dists, ek_mono = edmonds_karp(n_nodes, edges_bench, s_node, t_node)
ek_ms = (time.perf_counter() - t0) * 1000.0

t0 = time.perf_counter()
dinic_flow, dinic_phases, dinic_pushes, dinic_dists, dinic_strict = dinic(n_nodes, edges_bench, s_node, t_node)
dinic_ms = (time.perf_counter() - t0) * 1000.0

G_bench = nx.DiGraph()
for u, v, cap in edges_bench:
    G_bench.add_edge(u, v, capacity=cap)
t0 = time.perf_counter()
nx_flow, _ = nx.maximum_flow(G_bench, s_node, t_node)
nx_ms = (time.perf_counter() - t0) * 1000.0

print(f"=== 150 节点随机分层网络最大流基准实测（|V| = {n_nodes}, |E| = {len(edges_bench)}）===")
print(f"  Edmonds-Karp（BFS 增广） : 最大流 = {ek_flow}, 增广次数 = {ek_augs:4d}, 耗时 = {ek_ms:6.2f} ms")
print(f"  Dinic（分层图+当前弧）   : 最大流 = {dinic_flow}, 阶段数   = {dinic_phases:4d} (DFS 推流 {dinic_pushes} 次), 耗时 = {dinic_ms:6.2f} ms")
print(f"  NetworkX maximum_flow    : 最大流 = {nx_flow}, 耗时 = {nx_ms:6.2f} ms")
print(f"  Dinic 相对 EK 加速比     : {ek_ms / dinic_ms:.2f}x  (BFS 次数从 {ek_augs + 1} 次骤降至 {dinic_phases + 1} 次!)")
print(f"  EK 残量距离单调不减检验  : {ek_mono}  (dist(s,t): {ek_dists[0]} -> {ek_dists[-1]})")
print(f"  Dinic 阶段距离严格递增   : {dinic_strict}  (各阶段距离: {dinic_dists})")
assert ek_flow == dinic_flow == nx_flow
assert ek_mono and dinic_strict
```

**实测输出解读**：
```text
=== 150 节点随机分层网络最大流基准实测（|V| = 150, |E| = 1381）===
  Edmonds-Karp（BFS 增广） : 最大流 = 1234, 增广次数 =  501, 耗时 = 121.61 ms
  Dinic（分层图+当前弧）   : 最大流 = 1234, 阶段数   =   10 (DFS 推流 501 次), 耗时 =  11.97 ms
  NetworkX maximum_flow    : 最大流 = 1234, 耗时 =  39.56 ms
  Dinic 相对 EK 加速比     : 10.16x  (BFS 次数从 502 次骤降至 11 次!)
  EK 残量距离单调不减检验  : True  (dist(s,t): 6 -> 15)
  Dinic 阶段距离严格递增   : True  (各阶段距离: [6, 7, 8, 9, 10, 11, 12, 13, 14, 15])
```

> [!important] 实验数据中的三重神迹
> 1. **绝对精确一致**：手写 Edmonds-Karp、手写 Dinic 与 `NetworkX` 在 $150$ 节点、$1381$ 弧网络上算出的最大流全部精准锁定在 **`1234`**！
> 2. **定理的实时直播**：Edmonds-Karp 经历了 $501$ 次增广，$d_f(s, t)$ 从 $6$ 一路单调不减爬升到 $15$；而 Dinic 仅仅跑了 **$10$ 个阶段**，每个阶段的分层距离恰好严丝合缝地逐级跃迁：`[6, 7, 8, 9, 10, 11, 12, 13, 14, 15]`——引理 2.2.3 的完美视觉实证！
> 3. **十倍提速的本质**：两者实际上都推送了 $501$ 条路径，但 Edmonds-Karp 为此重扫了 $502$ 遍全图 BFS（耗时 `121.61 ms`），而带当前弧优化的 Dinic 只建了 $11$ 次分层图（耗时仅 **`11.97 ms`**），不仅把 EK 甩开 **$10\times$**，甚至比 `NetworkX` 内置的纯 Python 预流推进实现（`39.56 ms`）还快了 $3$ 倍以上！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（阻塞流 $\neq$ 最大流的构造检验）**
   请构造一张仅有 $6$ 个顶点的**分层有向无环图（所有 $s \to t$ 路径长度均为 $3$）**，使得图上存在一个流值为 $100$ 的**阻塞流**，而该图的真实最大流高达 $200$！再手算检查 Dinic 的下一个阶段是如何借助反向退流弧、在更长的分层距离 $d(s, t) = 5$ 上一举突破该阻塞的。
   > [!tip]- 思路提示
   > 设第 $0$ 层 $\{s\}$、第 $1$ 层 $\{a, x\}$、第 $2$ 层 $\{b, y\}$、第 $3$ 层 $\{t\}$，所有 $7$ 条边容量皆为 $100$：$(s, a), (s, x), (a, b), (a, y), (x, b), (b, t), (y, t)$。先沿中间路径 $s \to a \to b \to t$ 推满 $100$，此时 $(s, a)$ 与 $(b, t)$ 同时饱和，已经卡死了所有长度为 $3$ 的路径（构成流值 $100$ 的阻塞流！）。进入下一阶段后，反向退流弧 $(b, a)$ 现身，新分层图找到长度 $5 > 3$ 的路径 $s \to x \to b \to a \to y \to t$，再推 $100$，瞬间拿到全局最大流 $200$！
2. **（如果忘了当前弧优化 `ptr[u]`，Dinic 会退化多惨？）**
   把第 5 节 `dinic` 代码里的 `ptr[u]` 删掉，改成每次 DFS 都从 `for idx in range(len(adj[u]))` 从头扫描邻接表。请分析在最坏情况下，单阶段寻找阻塞流的复杂度会从 $O(|V||E|)$ 恶化到什么量级？

### B. 严格证明

3. **（容量缩放法 Capacity Scaling 的弱多项式证明）**
   除了 Edmonds-Karp（选最短路），另一条经典思路是 **“总是挑瓶颈容量最大的增广路”**（或设阈值 $\Delta = 2^{\lfloor \log_2 U \rfloor}$，只在残量 $\ge \Delta$ 的子图里找增广路，找不到时令 $\Delta \leftarrow \Delta / 2$ 直到 $\Delta < 1$）。严格证明容量缩放法共执行 $O(\log U)$ 个阶段，每个阶段至多增广 $O(|E|)$ 次，从而总时间复杂度为 $O(|E|^2 \log U)$！
   > [!tip]- 思路提示
   > 当 $\Delta$-阶段结束时，在残量 $\ge \Delta$ 的子图里 $s$ 到 $t$ 不可达，令 $S$ 为该子图从 $s$ 可达集，则跨越 $(S, V \setminus S)$ 的每条残量弧容量都严格 $< \Delta$！全图至多 $|E|$ 条边，故剩余最大流 $< |E|\cdot \Delta$。进入下一个 $\Delta/2$ 阶段时，每次增广至少推 $\Delta/2$ 流量，因此本阶段最多增广 $2|E|$ 次！
4. **（Push-Relabel 非饱和推进 $O(|V|^2|E|)$ 势能完整证明）**
   补全定理 2.2.6（3）末尾的势能分析细节：取势函数 $\Phi = \sum_{v \text{ 活跃}} h(v)$，严格核对以下三件事：
   * (a) 每次 `Relabel(u)` 令 $\Phi$ 增加恰好 $h'(u) - h(u)$，全程累计增量 $\le 2|V|^2$；
   * (b) 每次饱和推进 `Push(u, v)` 最多把原本不活跃的 $v$ 激活，使 $\Phi$ 增加至多 $h(v) \le 2|V| - 1$，全程累计增量 $\le 2|V|(2|V||E|)$；
   * (c) 每次**非饱和推进** `Push(u, v)` 必然让 $u$ 失活（$e_{f'}(u) = 0$），同时最多激活 $v$（而 $h(v) = h(u) - 1$），故 $\Phi$ 严格减少至少 $1$！由此得出非饱和推进总数 $= O(|V|^2|E|)$！
5. **（Push-Relabel 怎么从终止状态一键提取最小割？）**
   定理 2.2.6 证明了终止时必无 $s \to t$ 残量路。进一步证明：如果把所有高度满足 $h(v) \ge |V|$ 的顶点归入 $S$、高度 $< |V|$ 的归入 $T$，所得 $(S, T)$ 未必一定是最小割（为什么？反例是什么？）；但只需找到一个缺失的**海拔断层（Gap）** $k \in \{1, 2, \dots, |V| - 1\}$（使得没有任何顶点的高度等于 $k$），令 $S = \{v : h(v) > k\},\; T = \{v : h(v) < k\}$，则 $(S, T)$ **必为全局最小割**！（这就是工业 Push-Relabel 求解器里神级加速技 **Gap Heuristic** 的理论心脏！）

### C. Python 建模实验

6. **手写最高标号预流推进（Highest-Label Push-Relabel）与三强争霸**：
   按第 4.3 节的伪代码，自己实现一个带“优先弹出最高活跃节点（Highest-Label）”策略的 `push_relabel` 函数，把它加入第 5 节的 150 节点随机分层网络基准测试中（再额外测一张 150 节点**完全稠密随机图**），横向比较 `edmonds_karp`、`dinic` 与 `push_relabel` 在稀疏分层图 vs 稠密图上的真实速度消长，并断言三者流值完全一致！

---

## 下节预告

至此，我们已经能够以毫秒级速度在大型网络上榨出极限吞吐量。但现实世界的物流调度员、电力市场交易员和云路由架构师马上会提出一个更烧钱的终极问题：
> “不仅要把 $90$ 万吨货物从工厂送到客户手里，而且**每条高速公路的过路费与油耗各不相同**！怎么在满足所有供需与运力上限的前提下，把**总运费压到全宇宙最低**？”

下一节 [[do-ch02-s03-min-cost-flow-and-network-simplex|第 2.3 节：最小费用流与网络单纯形]] 将把**最短路、最大流、运输、指派**四大经典问题收编进一座大一统的宏伟殿堂——看“节点势能（影子价格）”如何把负权残量网驯服给 Dijkstra，以及 George Dantzig 如何把矩阵单纯形法简化成只需加减法的**生成树几何换基**！
