---
title: "1.3 最短路、DP 与外汇套利"
book: discrete-optimization
part: "Part I"
chapter: "01"
section: "03"
type: section
mastery: todo
aliases:
  - "Shortest Path"
  - "Dijkstra Algorithm"
  - "Bellman-Ford Algorithm"
  - "Floyd-Warshall"
  - "A* Search"
  - "Negative Cycle Detection"
  - "Currency Arbitrage"
  - "最短路"
  - "动态规划"
  - "负权圈检测"
  - "外汇套利"
prerequisites:
  - "[[do-ch01-s01-history-euler-edmonds-karp]]"
  - "[[do-ch01-s02-graphs-trees-and-minimum-spanning-trees]]"
bridges:
  - "[[do-ch02-s03-min-cost-flow-and-network-simplex]]"
  - "[[co-ch04-s02-strong-duality-theorem]]"
  - "[[do-ch11-s01-p-np-and-classic-reductions]]"
tags:
  - math/discrete-optimization
  - math/shortest-path
  - math/dynamic-programming
  - math/graph-theory
updated: 2026-12-11
---

# 第 1 章 第 3 节：最短路全景与动态规划——从导航路由到外汇无风险套利（Shortest Paths and Dynamic Programming）

> [!quote] Edsger W. Dijkstra（2001，接受《ACM 通讯》访谈回忆 1956 年的顿悟）
> “某天上午，我和年轻的未婚妻在阿姆斯特丹逛街逛累了，便在一家咖啡馆的露天座点了一杯咖啡歇脚。我顺手想了想能不能给鹿特丹到格罗宁根找出最短路线——手头既没有纸也没有笔，大约二十分钟，我就把最短路算法设计出来了。事后看，它之所以如此干净优美，恰恰是因为没纸没笔逼着我砍掉了一切不必要的复杂性。”

---

## 1. 历史与现实引子：咖啡馆里的 20 分钟，与外汇市场的毫秒套利

如果说最小生成树回答的是“怎么花最少的钱把城市全连成一张网”，那么**最短路问题（Shortest Path Problem）**回答的则是“网已经建好了，从起点 $s$ 到终点 $t$ 怎么走总代价最低？”

### 四段重塑现代数字世界的算法传奇

1. **1956 · Edsger W. Dijkstra 的阿姆斯特丹咖啡馆灵感**：
   1956 年，26 岁的荷兰计算机科学家 **Edsger Dijkstra** 为了在阿姆斯特丹数学中心的新电脑 ARMAC 落成典礼上向非专业人士展示计算机的威力，决定演示“自动规划荷兰 64 座城市间的最短公路路线”。他在咖啡馆里花 20 分钟构思出的算法（1959 年发表），今天驱动着全球互联网的 OSPF 路由器、手机地图导航与物流调度引擎。
2. **1955–1958 · Bellman 的最优性原理与 Bellman-Ford 动态规划**：
   几乎在同一时期，兰德公司的 **Richard Bellman**（1958）提出**动态规划（Dynamic Programming）**与**最优性原理（Principle of Optimality）**，与 **Alfonso Shimbel**（1955）、**Lester Ford Jr.**（1956）及 **Edward Moore**（1957）共同奠定了 **Bellman-Ford 算法**。它不仅能处理**负权边**（比如带补贴的航段、能量回收路段或对数汇率），还能精准探测图中是否存在总权小于 $0$ 的**负权圈（Negative Cycle）**——并直接成为早期互联网距离向量路由协议（RIP）的数学内核。
3. **1962 · Floyd-Warshall 全源最短路**：
   Bernard Roy（1959）、Stephen Warshall（1962）与 Robert Floyd（1962）发现了仅需**三层 `for` 循环、四行核心代码**就能一次算出任意两点间最短距离的动态规划算法。
4. **1968 · 斯坦福机器人 Shakey 与 A\* 启发式搜索**：
   1968 年，斯坦福研究院的 **Peter Hart、Nils Nilsson 与 Bertram Raphael** 为了让世界上第一台移动智能机器人 Shakey 在堆满障碍物的房间里快速寻路，给 Dijkstra 装上了“望远镜（启发函数 $h(v)$）”，发明了 **A\*（A-Star）算法**——如今它是游戏 AI、自动驾驶路径规划与大规模地图引擎的标配。

### 超越地图导航的杀手级现实场景：外汇市场无风险套利

最短路算法最令人拍案叫绝的跨界应用，潜伏在全球日交易量数万亿欧元/美元的**外汇（FX）市场**里！

假设市场上共有 $n$ 种货币（如 `USD`, `EUR`, `GBP`, `JPY`, `CHF`, `CNY`）。任意两种货币 $u \to v$ 之间存在即期汇率 $R(u, v) > 0$，表示用 $1$ 单位货币 $u$ 可以兑换 $R(u, v)$ 单位货币 $v$。如果你发现一条闭环兑换链 $c_1 \to c_2 \to \dots \to c_k \to c_1$，使得沿环一圈的**汇率连乘积严格大于 $1$**：

$$
R(c_1, c_2) \cdot R(c_2, c_3) \cdots R(c_k, c_1) > 1,
$$

恭喜你！你找到了一台**无风险套利（Risk-Free Arbitrage）印钞机**：投入 $100$ 万本金绕环兑换一圈，瞬间变回超过 $100$ 万同种货币！

怎么在毫秒之内从几十种货币错综复杂的报价矩阵里，抓出任意长度（不仅是 3 币种，哪怕 4 币种、5 币种！）的隐蔽套利环？只需对汇率取**负对数** $w(u, v) := -\ln R(u, v)$：

$$
\prod_{i=1}^k R(c_i, c_{i+1}) > 1 \iff \sum_{i=1}^k \ln R(c_i, c_{i+1}) > 0 \iff \sum_{i=1}^k \underbrace{\bigl(-\ln R(c_i, c_{i+1})\bigr)}_{w(c_i, c_{i+1})} < 0.
$$

**乘法化为加法，盈利化为负环！** 外汇无风险套利检测，在数学上精确等价于**有向带权图中的负权圈检测问题**！

---

## 2. 背景补给站：有向带权图、松弛操作与对数恒等式

> [!info]- 背景补给（有向图最短路与松弛记号速查）：本节用到的 4 个核心约定
> 1. **有向带权图（Weighted Directed Graph）**：
>    记作 $G = (V, A, w)$，其中 $n = |V|$ 为顶点数，$m = |A|$ 为有向弧（Directed Arc）数，每条有向弧 $(u, v) \in A$ 带实数权重 $w(u, v) \in \mathbb{R}$。一条有向路径（或游走）$P = (v_0, v_1, \dots, v_k)$ 的总权为 $w(P) = \sum_{i=0}^{k-1} w(v_i, v_{i+1})$。
> 2. **最短路距离 $\delta(s, v)$ 的精确定义**：
>    给定源点 $s \in V$，定义从 $s$ 到 $v$ 的**最短路距离**：
>
> $$
> \delta(s, v) := \begin{cases} \inf\{\, w(P) : P \text{ 是从 } s \text{ 到 } v \text{ 的有向游走} \,\}, & \text{若 } v \text{ 从 } s \text{ 可达}, \\ +\infty, & \text{若 } v \text{ 从 } s \text{ 不可达}. \end{cases}
> $$
>
>    * **关键辨析**：如果从 $s$ 可到达某个总权严格小于 $0$ 的有向圈（**负权圈 Negative-Weight Cycle**），且从该圈又能到达 $v$，那么只要在这个负圈上绕无限多圈，总权就能一路跌向 $-\infty$，此时 $\delta(s, v) = -\infty$，不存在有限最短路！反之，只要从 $s$ 出发**不可达任何负权圈**，任何游走里的非负圈删去都不增权，因此必存在一条**简单路径**（顶点数 $\le n$、边数 $\le n - 1$）精确达到 $\delta(s, v)$！
> 3. **松弛操作（Edge Relaxation）**：
>    几乎所有单源最短路算法（Dijkstra、Bellman-Ford、DAG 拓扑最短路）都维护每个顶点的距离**上界估计** $d[v]$（初值 $d[s] = 0$，其余 $d[v] = +\infty$）与前驱指针 $\pi[v]$。对有向边 $(u, v)$ 执行一次**松弛（Relax）**是指：
>
> $$
> \text{若 } d[u] + w(u, v) < d[v], \quad \text{则令 } d[v] \leftarrow d[u] + w(u, v),\;\; \pi[v] \leftarrow u.
> $$
>
>    为什么叫“松弛”？因为最短路必须满足三角不等式约束 $d[v] \le d[u] + w(u, v)$；如果发现该不等式被打破（过紧），就把 $d[v]$ 调低以“放松”矛盾！容易归纳验证：**松弛操作永远保持上界不变式 $d[v] \ge \delta(s, v)$**（且只要 $d[v] < +\infty$，就必存在一条从 $s$ 到 $v$ 权重等于 $d[v]$ 的实际路径）。
> 4. **对数乘法转加法恒等式**：
>    对任意正实数 $a, b > 0$，有 $\ln(ab) = \ln a + \ln b$，且 $x > 1 \iff \ln x > 0 \iff -\ln x < 0$。注意：由于 $R(u, v) > 1$ 时 $-\ln R(u, v) < 0$，外汇对数图天然充满大量**负权边**——这正是为什么必须请出 Bellman-Ford，而绝不能用 Dijkstra！

---

## 3. 直觉与算法全景：最短路家族的“四驾马车”

为什么最短路不像最小生成树那样“一个 Kruskal 打天下”？因为**有没有负权边**、**查单源还是全源**、**有没有空间几何启发信息**，会把最优算法引向截然不同的方向：

| 算法 | 问题类型 | 能否处理负权边？ | 能否检测负权圈？ | 时间复杂度（经典实现） | 核心思想 |
| :--- | :--- | :---: | :---: | :--- | :--- |
| **Dijkstra**（1956） | 单源最短路 | **不能**（必翻车！） | 不能 | $O\bigl((m + n)\log n\bigr)$（二叉堆） | 贪心波前扩张（如水流匀速漫过管道网） |
| **Bellman-Ford**（1958） | 单源最短路 | **能** | **能**（第 $n$ 轮松弛） | $O(nm)$ | 动态规划：按边数 $k = 0, 1, \dots, n-1$ 递推 |
| **Floyd-Warshall**（1962） | 全源最短路 | **能** | **能**（`dist[i][i] < 0`） | $O(n^3)$ | 动态规划：逐个解禁中转节点 $\{1, \dots, k\}$ |
| **A\* 搜索**（1968） | 点对点单目标 | 要求 $w_h \ge 0$ | 不能 | 取决于启发函数紧度（最坏同 Dijkstra） | 带目标导航势能 $h(v)$ 的定向 Dijkstra |

### 先看一眼：Dijkstra 遇到负权边为何瞬间翻车？

Dijkstra 的直觉极美：想象从源点 $s$ 注入高压水，水流沿着每条管道按边权（耗时）前进。**第一个被水流淹到的未访问节点 $u$**，它的到达时间必然已经锁死了——因为水流从其他还没被淹到的节点绕路过来，**绝不可能倒流时光**！

可一旦出现**负权边**，就相当于地图里出现了**时光倒流虫洞**！看下面这个只有 4 个顶点的迷你反例：
* 边集：$S \to A$（权 $2$），$S \to B$（权 $3$），$B \to A$（权 **$-2$**），$A \to T$（权 $5$）。
* Dijkstra 从 $S$ 出发，看到 $d[A] = 2 < d[B] = 3$，于是自信地**永久锁定** $A$ 的最短距离为 $2$，并由此推出 $d[T] = 2 + 5 = 7$；
* 紧接着它去扩展 $B$（距离 $3$），才惊觉经由虫洞 $B \to A$ 到达 $A$ 只需 $3 + (-2) = \mathbf{1} < 2$，进而 $S \to B \to A \to T$ 的真实最短距离是 **$\mathbf{6}$**！可为时已晚——标准 Dijkstra 早已把 $A$ 锁进“已确定集合 $S$”，彻底算错了！

### 顺带速览：Floyd-Warshall 与 A\* 的核心魔法

* **Floyd-Warshall 的四行动态规划方程**：
  将顶点编号为 $1, \dots, n$，记 $D^{(k)}[i][j]$ 为“只允许使用 $\{1, \dots, k\}$ 作为中间经过节点时，从 $i$ 到 $j$ 的最短路长”。状态转移只需问一个“要不要借道第 $k$ 号节点？”的二选一问题：

$$
D^{(k)}[i][j] = \min\!\Bigl(D^{(k-1)}[i][j],\; D^{(k-1)}[i][k] + D^{(k-1)}[k][j]\Bigr), \qquad k = 1, \dots, n.
$$

  循环结束后，若存在某个 $i$ 满足 $D^{(n)}[i][i] < 0$，则必存在经过 $i$ 的负权圈！
* **A\* 启发式搜索（带势能引导的 Dijkstra）**：
  当我们只想找从 $s$ 到**特定终点 $t$** 的最短路（例如从上海开车去北京），Dijkstra 会傻乎乎地往海南、新疆方向同心圆均匀扩张。A\* 引入一个对“$v$ 到终点 $t$ 剩余距离”的乐观估值函数 $h(v)$（比如直线欧氏距离或网格曼哈顿距离），按优先级 $f(v) = d[v] + h(v)$ 出队！
  * 若对一切 $v$ 都有 $0 \le h(v) \le \delta(v, t)$（从不高估真实剩余距离），称 $h$ 为**可采纳启发函数（Admissible Heuristic）**；
  * 若进一步对每条弧 $(u, v)$ 满足三角不等式 $h(u) \le w(u, v) + h(v)$（且 $h(t) = 0$），称 $h$ 为**一致/单调启发函数（Consistent Heuristic）**。下面命题 1.3.4 将用一行代数证明：一致启发下的 A\* 在数学上等价于在**非负重赋权图**上跑标准 Dijkstra，因此 **100% 保证精确最优**！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 最优子结构与三角不等式

> [!abstract] 定理 1.3.1（最优子结构与三角不等式 / Optimal Substructure & Triangle Inequality）
> 设 $G = (V, A, w)$ 为有向带权图。
> 1. **（最优子结构）** 若 $P = (v_0, v_1, \dots, v_k)$ 是从 $v_0$ 到 $v_k$ 的一条最短路径，则对任意 $0 \le i \le j \le k$，其子路径 $P_{ij} = (v_i, v_{i+1}, \dots, v_j)$ 必是从 $v_i$ 到 $v_j$ 的最短路径。
> 2. **（三角不等式）** 对任意源点 $s \in V$ 与任意有向边 $(u, v) \in A$，均有
>
> $$
> \delta(s, v) \le \delta(s, u) + w(u, v).
> $$
>
>    （按实数扩展约定：$\infty + c = \infty$，$-\infty + c = -\infty$。）

> [!tip] 草稿思维（Scratchwork：剪切-粘贴论证 Cut-and-Paste）
> * 为什么“从北京经郑州到广州的最短路”里，北京到郑州那段也一定是最短的？如果存在一条更短的“北京 $\to$ 郑州”捷径 $Q$，直接把原路里的前半段剪掉、贴上 $Q$，整条“北京 $\to$ 广州”的路就会严格变短，矛盾！
> * **为什么 [[do-ch01-s01-history-euler-edmonds-karp|第 1.1 节]] 提到的“最长简单路”却没有最优子结构？** 因为在“最长简单路”里，要求顶点不能重复——当你把“北京 $\to$ 郑州”换成另一条更长的简单路径 $Q$ 时，$Q$ 可能会不小心踩到后半段“郑州 $\to$ 广州”里已经用过的城市，导致拼起来**不再是合法简单路径**！剪贴法一失效，动态规划瞬间崩盘，问题直接坠入 NP-难悬崖！

> [!example]- 正式证明（点击展开自测）
> 1. **最优子结构**：将 $P$ 按节点 $v_i, v_j$ 拆成三段串联 $P = P_{0i} \circ P_{ij} \circ P_{jk}$，故 $w(P) = w(P_{0i}) + w(P_{ij}) + w(P_{jk})$。反证：若存在从 $v_i$ 到 $v_j$ 的有向游走 $Q$ 满足 $w(Q) < w(P_{ij})$，则串联游走 $P' := P_{0i} \circ Q \circ P_{jk}$ 也是从 $v_0$ 到 $v_k$ 的合法有向游走，且
>
> $$
> w(P') = w(P_{0i}) + w(Q) + w(P_{jk}) < w(P_{0i}) + w(P_{ij}) + w(P_{jk}) = w(P),
> $$
>
>    与 $P$ 是从 $v_0$ 到 $v_k$ 的最短路矛盾！故 $w(P_{ij}) = \delta(v_i, v_j)$。
> 2. **三角不等式**：若 $\delta(s, u) = +\infty$，不等式平凡成立。若 $\delta(s, u) < +\infty$，则对任意从 $s$ 到 $u$ 的有向游走 $P_{su}$，在其末尾接上有向边 $(u, v)$ 即得一条从 $s$ 到 $v$ 的游走，其权重为 $w(P_{su}) + w(u, v) \ge \delta(s, v)$。对所有 $P_{su}$ 取下确界即得 $\delta(s, v) \le \delta(s, u) + w(u, v)$。 $\blacksquare$

---

### 4.2 Dijkstra 算法的正确性严格证明（以及它在哪一行依赖非负权！）

> [!abstract] 定理 1.3.2（Dijkstra 算法正确性定理）
> 设 $G = (V, A, w)$ 满足**所有边权非负**：$\forall (u, v) \in A,\; w(u, v) \ge 0$。运行 Dijkstra 算法（每一步从尚未确定的顶点集 $V \setminus S$ 中取出当前 $d[u]$ 最小者加入已确定集合 $S$，并松弛 $u$ 的全部出边），则：
> **（循环不变式）** 每当一个顶点 $u$ 被加入 $S$ 的那一刻，必有 $d[u] = \delta(s, u)$；算法终止时，对一切 $v \in V$ 均有 $d[v] = \delta(s, v)$。

> [!tip] 草稿思维（Scratchwork：抓出“第一个出错的倒霉蛋”！）
> 怎么证明每弹出一个顶点 $u$ 时，它的距离就已经彻底精确？用**极小反例（First Violation）反证法**！
> 1. 假设算法会出错，盯住**历史上第一个**在加入 $S$ 时还没算准的顶点 $u$——即 $u$ 刚被弹出时 $d[u] > \delta(s, u)$（因为上界不变式总保证 $d[u] \ge \delta(s, u)$），而在 $u$ **之前**加入 $S$ 的所有顶点 $x$ 全都精准满足 $d[x] = \delta(s, x)$！
> 2. 既然 $d[u] > \delta(s, u)$，首先 $u \neq s$（因为 $d[s] = 0 = \delta(s, s)$），其次 $\delta(s, u) < +\infty$，所以一定存在一条从 $s$ 到 $u$ 的真实最短路径 $P$。
> 3. 沿着 $P$ 从 $s \in S$ 走向 $u \notin S$，一定存在**第一条跨出已确定区域 $S$ 的边界边 $(x, y)$**（其中 $x \in S$，$y \in V \setminus S$；注意 $y$ 可以恰好就是 $u$ 本身！）。
> 4. 顺着这条边连推三步，奇迹就会发生：
>    * 第一步：因为 $x$ 在 $u$ 之前进入 $S$，由“$u$ 是第一个出错者”，$x$ 当时算得百分百准确：$d[x] = \delta(s, x)$；
>    * 第二步：$x$ 进 $S$ 时立刻松弛了出边 $(x, y)$，再结合定理 1.3.1（$P$ 上前缀到 $y$ 也是最短路！），得
>
> $$
> d[y] \le d[x] + w(x, y) = \delta(s, x) + w(x, y) = \delta(s, y);
> $$
>
>    * 第三步（**心脏骤停的一步！**）：在路径 $P$ 上，$y$ 走在 $u$ 前面，后面从 $y$ 到 $u$ 剩下的每条边权都 **$\ge 0$**，所以越往后走总长绝不会变小：
>
> $$
> \delta(s, y) \le \delta(s, u)!
> $$
>
> 5. 把这串不等式串成一条锁链：
>
> $$
> d[y] \le \delta(s, y) \le \delta(s, u) < d[u]!
> $$
>
>    **爆了！** $y$ 和 $u$ 此刻都在未确定集合 $V \setminus S$ 里，可 $d[y]$ 竟然严格小于 $d[u]$——Dijkstra 的优先队列明明挑的是 $V \setminus S$ 里 $d$ 值**最小**的顶点，它凭什么不先弹出 $y$ 而去弹出 $u$？！矛盾！

> [!warning] 拿显微镜看清：只要出现一条负权边，证明就在哪一行当场崩塌？
> 死死盯住上面第 4 步里的第三行不等式：**$\delta(s, y) \le \delta(s, u)$**！
> 如果从 $y$ 到 $u$ 的余下路径里藏着哪怕**一条负权边**（就像刚才 $B \to A$ 权 $-2$），就完全可能出现 $\delta(s, y) > \delta(s, u)$（$3 > 1$），于是 $d[y] > d[u]$ 变得合情合理，优先队列确实会先弹出 $u$，整个反证锁链瞬间断裂！

> [!example]- 正式证明（点击展开自测）
> 首先注意两条基础不变式（对每一步松弛做简单归纳立得）：
> * **（上界性）** 任意时刻对所有 $v \in V$ 均有 $d[v] \ge \delta(s, v)$；
> * **（单调性）** 任意时刻 $d[v]$ 只减不增，一旦 $d[v] = \delta(s, v)$ 成立便永远保持不变。
>
> 现在用反证法证明：每当顶点 $u$ 被选入 $S$ 时，均有 $d[u] = \delta(s, u)$。
> 假设不然，令 $u$ 是算法运行过程中**第一个**在加入 $S$ 时满足 $d[u] \neq \delta(s, u)$ 的顶点（由上界性，必有 $d[u] > \delta(s, u)$）。记 $S_{\text{prev}}$ 为 $u$ 加入 $S$ **之前**的已确定顶点集。
> 1. **排除平凡情形**：算法第一步选取 $s$，此时 $d[s] = 0 = \delta(s, s)$（因全图边权非负，无任何负权游走），故 $u \neq s$，且 $s \in S_{\text{prev}}$。又因 $d[u] > \delta(s, u)$，必有 $\delta(s, u) < +\infty$，即存在从 $s$ 到 $u$ 的最短简单路径 $P = (s = v_0, v_1, \dots, v_k = u)$，其权和 $w(P) = \delta(s, u)$。
> 2. **定位边界跨越边**：由于 $v_0 = s \in S_{\text{prev}}$ 且 $v_k = u \notin S_{\text{prev}}$，必存在最小下标 $r \in \{1, \dots, k\}$ 使 $v_r \notin S_{\text{prev}}$。记 $x := v_{r-1} \in S_{\text{prev}}$，$y := v_r \in V \setminus S_{\text{prev}}$（可能 $y = u$）。
> 3. **推导 $d[y] = \delta(s, y)$**：因为 $x$ 早于 $u$ 加入 $S$，由 $u$ 的“首个违例”选取知 $x$ 加入 $S$ 时已有 $d[x] = \delta(s, x)$。当时算法松弛了出边 $(x, y)$，且此后 $d[y]$ 不增，结合定理 1.3.1（$P$ 的前缀从 $s$ 到 $y$ 仍是最短路），有
>
> $$
> \delta(s, y) \le d[y] \le d[x] + w(x, y) = \delta(s, x) + w(x, y) = \delta(s, y),
> $$
>
>    从而 $d[y] = \delta(s, y)$。
> 4. **利用非负权导出矛盾**：沿路径 $P$ 从 $y = v_r$ 到 $u = v_k$ 的所有边均满足 $w(v_j, v_{j+1}) \ge 0$，因此
>
> $$
> d[y] = \delta(s, y) \le \delta(s, y) + \sum_{j=r}^{k-1} w(v_j, v_{j+1}) = w(P) = \delta(s, u) < d[u].
> $$
>
>    然而在选定 $u$ 的那一刻，$y$ 与 $u$ 同处于未确定集合 $V \setminus S_{\text{prev}}$ 中，算法按定义选择 $d$ 值最小者，必有 $d[u] \le d[y]$，与 $d[y] < d[u]$ 矛盾！
>
> 由此证明每加入一个顶点 $u \in S$ 均有 $d[u] = \delta(s, u)$；终止时 $S = V$，故对一切 $v \in V$ 均有 $d[v] = \delta(s, v)$。 $\blacksquare$

---

### 4.3 Bellman-Ford 算法正确性与负权圈检测充要定理

一旦允许负权边，贪心波前失效，我们就请出 Richard Bellman 的**动态规划**思想：不再急着永久锁定任何顶点，而是脚踏实地地问——**“如果最多只允许走 $k$ 条边，从 $s$ 到每个顶点 $v$ 最短能走多远？”**

> [!abstract] 定理 1.3.3（Bellman-Ford 算法正确性与负权圈检测充要定理）
> 设 $G = (V, A, w)$ 是顶点数为 $n = |V|$ 的有向带权图（允许任意实数边权），给定源点 $s \in V$。初始化 $d[s] = 0$，其余 $d[v] = +\infty$，随后连续执行 $n - 1$ 轮“对 $A$ 中所有有向边逐一松弛”的操作。则：
> 1. **（无可达负环时的精确最优性）** 对任意 $k \in \{0, 1, \dots, n - 1\}$，经过 $k$ 轮全边松弛后，对一切 $v \in V$ 均有 $d[v] \le \delta_k(s, v)$（其中 $\delta_k(s, v)$ 表示从 $s$ 到 $v$ **至多经过 $k$ 条边**的最短游走权和）。特别地，若从 $s$ 出发**不可达任何负权圈**，则第 $n - 1$ 轮结束后对一切 $v \in V$ 均有
>
> $$
> d[v] = \delta(s, v).
> $$
>
> 2. **（负权圈检测充要定理）** 图 $G$ 中存在从 $s$ 可达的**严格负权有向圈**（总权 $< 0$），**当且仅当**在额外执行第 $n$ 轮扫描时，仍然存在至少一条边 $(u, v) \in A$ 可以被严格松弛（即 $d[u] < +\infty$ 且 $d[u] + w(u, v) < d[v]$）。

> [!tip] 草稿思维（Scratchwork：归纳传棒 + 沿圈求和伸缩消元！）
> * **第一部分为什么只需 $n - 1$ 轮？**
>   * 每一轮我们把全图所有边都松弛一遍。如果一条最短简单路径有 $k$ 条边 $(s = v_0 \to v_1 \to \dots \to v_k)$，第 $1$ 轮必松弛了 $(v_0, v_1)$ 使 $d[v_1] \le w(v_0, v_1)$，第 $2$ 轮必松弛了 $(v_1, v_2)$ 使 $d[v_2] \le w(v_0, v_1) + w(v_1, v_2)$……归纳 $k$ 轮后，$d[v_k]$ 必已降到这条路径的权和以下！
>   * 在无负环时，任何最短游走砍掉零权或正权圈后都不会变长，必可化为**无重复顶点的简单路径**——$n$ 个顶点构成的简单路径**最多只能有 $n - 1$ 条边**！所以 $n - 1$ 轮之后尘埃落定！
> * **第二部分（充要性）简直是代数艺术品**：
>   * **（$\Leftarrow$）** 如果第 $n$ 轮居然还有边能松弛，说明第 $n - 1$ 轮结束时还没全满足三角不等式 $d[v] \le d[u] + w(u, v)$，直接逆否第一部分——肯定存在从 $s$ 可达的负权圈！
>   * **（$\Rightarrow$）** 反过来，如果存在一条从 $s$ 可达的负权圈 $C = (v_0 \to v_1 \to \dots \to v_r = v_0)$（总权 $\sum w < 0$），**假设第 $n$ 轮竟然没有任何边能松弛！**
>     先留个心眼：因为 $C$ 上每个顶点都能从 $s$ 沿一条边数 $\le n - 1$ 的简单路径到达，所以由第一部分的归纳结论，第 $n - 1$ 轮后每个 $d[v_i]$ 都已经是**有限实数**（绝不是 $+\infty$）！
>     既然第 $n$ 轮圈上每一条边都不能松弛，就有 $r$ 个有限实数不等式：
>
> $$
> d[v_1] \le d[v_0] + w(v_0, v_1), \quad d[v_2] \le d[v_1] + w(v_1, v_2), \quad \dots, \quad d[v_0] \le d[v_{r-1}] + w(v_{r-1}, v_0).
> $$
>
>     **把这 $r$ 个不等式左右两边统统加起来！** 左边的 $d[v_1] + d[v_2] + \dots + d[v_0]$ 和右边的 $d[v_0] + d[v_1] + \dots + d[v_{r-1}]$ 是完全一样的有限实数和，**一刀消得干干净净**，瞬间剩下：
>
> $$
> 0 \le \sum_{i=0}^{r-1} w(v_i, v_{i+1}) < 0,
> $$
>
>     **直接炸出 $0 < 0$ 的世纪矛盾！**

> [!example]- 正式证明（点击展开自测）
> **第一部分的证明（路径松弛归纳法）**：
> 对轮数 $k = 0, 1, \dots, n - 1$ 施归纳法，证明第 $k$ 轮结束后对一切 $v \in V$ 均有 $d^{(k)}[v] \le \delta_k(s, v)$（无论是否存在负环该不等式均成立！）。
> * **基础步（$k = 0$）**：至多 $0$ 条边的游走仅能从 $s$ 停在 $s$，故 $\delta_0(s, s) = 0 = d^{(0)}[s]$，对 $v \neq s$ 有 $\delta_0(s, v) = +\infty = d^{(0)}[v]$，成立。
> * **归纳步**：假设第 $k - 1$ 轮后对一切 $u \in V$ 均有 $d^{(k-1)}[u] \le \delta_{k-1}(s, u)$。考察任意顶点 $v \in V$：若 $\delta_k(s, v) = +\infty$，不等式平凡成立；否则取一条从 $s$ 到 $v$、至多含 $k$ 条边的最短游走 $P$，权和为 $\delta_k(s, v)$。
>   * 若 $P$ 边数 $\le k - 1$，则因松弛只减不增，有 $d^{(k)}[v] \le d^{(k-1)}[v] \le \delta_{k-1}(s, v) = \delta_k(s, v)$；
>   * 若 $P$ 恰有 $k$ 条边，设最后一条边为 $(u, v)$，前 $k - 1$ 条边组成从 $s$ 到 $u$ 的游走 $P'$，故 $\delta_k(s, v) = w(P') + w(u, v) \ge \delta_{k-1}(s, u) + w(u, v)$。在第 $k$ 轮中边 $(u, v)$ 必被松弛一次，松弛瞬间 $d[u] \le d^{(k-1)}[u] \le \delta_{k-1}(s, u)$，故松弛后（及第 $k$ 轮结束时）必满足
>
> $$
> d^{(k)}[v] \le d^{(k-1)}[u] + w(u, v) \le \delta_{k-1}(s, u) + w(u, v) \le \delta_k(s, v).
> $$
>
> 归纳证毕。现在设从 $s$ 出发不可达任何负权圈：
> * 对不可达顶点 $v$，始终 $d[v] = +\infty = \delta(s, v)$；
> * 对可达顶点 $v$，任取从 $s$ 到 $v$ 的游走，反复删去其中任何简单圈（因圈从 $s$ 可达，其权和必 $\ge 0$，删去不增权），必得一条边数至多为 $n - 1$ 的简单路径，故 $\delta(s, v) = \delta_{n-1}(s, v)$。结合上界不变式 $d[v] \ge \delta(s, v)$，立得
>
> $$
> \delta(s, v) \le d^{(n-1)}[v] \le \delta_{n-1}(s, v) = \delta(s, v) \implies d^{(n-1)}[v] = \delta(s, v).
> $$
>
> **第二部分（负权圈检测充要性）的证明**：
> * **（$\Leftarrow$）** 若不存在从 $s$ 可达的负权圈，则由第一部分，第 $n - 1$ 轮后对一切顶点均有 $d[v] = \delta(s, v)$。由定理 1.3.1（三角不等式），对一切 $(u, v) \in A$ 均有 $d[v] = \delta(s, v) \le \delta(s, u) + w(u, v) = d[u] + w(u, v)$，因此第 $n$ 轮不可能有任何边满足 $d[u] + w(u, v) < d[v]$。取逆否即得充分性。
> * **（$\Rightarrow$）** 设存在从 $s$ 可达的严格负权圈 $C = (v_0, v_1, \dots, v_r)$（其中 $v_r = v_0$ 且 $\sum_{i=0}^{r-1} w(v_i, v_{i+1}) < 0$）。
>   首先，圈上每个顶点 $v_i$ 均可从 $s$ 沿一条简单路径（边数 $\le n - 1$）到达，故 $\delta_{n-1}(s, v_i) < +\infty$。由第一部分的通用归纳不等式，$d^{(n-1)}[v_i] \le \delta_{n-1}(s, v_i) < +\infty$，同时因为仅进行了有限次松弛，每个 $d^{(n-1)}[v_i]$ 均为**有限实数**。
>   反证：假设在第 $n$ 轮扫描中没有任何边可被严格松弛，则对圈 $C$ 上的每一条边 $(v_i, v_{i+1})$（$i = 0, \dots, r-1$）均有
>
> $$
> d^{(n-1)}[v_{i+1}] \le d^{(n-1)}[v_i] + w(v_i, v_{i+1}).
> $$
>
>   将上述 $r$ 个有限实数不等式左右两边分别累加，注意 $v_r = v_0$ 导致左右两端的距离之和 $\sum_{i=0}^{r-1} d^{(n-1)}[v_i]$ 完全相等并相互抵消，得
>
> $$
> 0 \le \sum_{i=0}^{r-1} w(v_i, v_{i+1}) < 0,
> $$
>
>   矛盾！故第 $n$ 轮必存在至少一条边被严格松弛。 $\blacksquare$

> [!tip] 工程锦囊：检测到负环后，如何把这条负环的完整路径精确捞出来？
> 记第 $n$ 轮被严格松弛的边为 $(u, v)$，把它的前驱记为 $\pi[v] \leftarrow u$。注意 $v$ 本身未必就在负环上——它可能位于从负环延伸出去的一条“尾巴”上！怎么保证准确跳进负环内部？**从 $v$ 出发沿前驱指针 $\pi$ 连续倒退 $n$ 步**（因为整张图总共只有 $n$ 个顶点，由抽屉原理，倒退 $n$ 步后必已彻底走出任何无环尾巴、稳稳落入一条前驱环内——而且可以证明这条前驱环的边权和必然严格 $< 0$！），然后再从当前点绕着 $\pi$ 走一圈直到再次回到自己，逆序输出即得一条如假包换的**有向负权圈**！

---

### 4.4 附赠命题：为什么 A\* 装上启发函数依然 100% 精确最优？

> [!abstract] 命题 1.3.4（A\* 与一致启发函数的等价重赋权定理）
> 设非负权有向图 $G = (V, A, w)$ 配备目标点 $t$ 及**一致启发函数（Consistent Heuristic）** $h: V \to \mathbb{R}_{\ge 0}$（满足 $h(t) = 0$ 且对一切 $(u, v) \in A$ 有 $h(u) \le w(u, v) + h(v)$）。定义势能重赋权边权
>
> $$
> w_h(u, v) := w(u, v) + h(v) - h(u).
> $$
>
> 则：（1）对一切弧均有 $w_h(u, v) \ge 0$；（2）对任意从 $s$ 到 $v$ 的路径 $P$，均有 $w_h(P) = w(P) + h(v) - h(s)$（常数偏移 $h(s)$ 不改变任意两点间最短路径集合）；（3）优先按 $f(v) = d[v] + h(v)$ 出队的 A\* 算法在数学上与在非负权图 $(V, A, w_h)$ 上运行 Dijkstra **完全同构**，故当 $t$ 首次出队时必精确得到 $\delta(s, t)$！

> [!example]- 三行证明（点击展开）
> （1）直接移项 $h(u) \le w(u, v) + h(v)$ 即得 $w_h(u, v) \ge 0$。
> （2）沿路径 $P = (s = v_0, v_1, \dots, v_k = v)$ 对 $w_h(v_i, v_{i+1})$ 累加，中间项 $h(v_1), \dots, h(v_{k-1})$ 全部伸缩抵消，只剩头尾：
>
> $$
> w_h(P) = \sum_{i=0}^{k-1} \bigl(w(v_i, v_{i+1}) + h(v_{i+1}) - h(v_i)\bigr) = w(P) + h(v) - h(s).
> $$
>
> （3）在重赋权图上跑 Dijkstra 维护的距离估计恰好是 $d_h[v] = d[v] + h(v) - h(s) = f(v) - h(s)$，减掉常数 $h(s)$ 后优先队列排序次序与 A\* 丝毫不差！由定理 1.3.2，当 $t$ 首次出队时必有 $d_h[t] = \delta_h(s, t) = \delta(s, t) + h(t) - h(s)$，即 $d[t] = \delta(s, t)$！ $\blacksquare$

*(注：若 $h$ 仅满足较弱的**可采纳性** $h(v) \le \delta(v, t)$ 而不一致，只要允许已访问节点在发现更短 $d[v]$ 时重新入队，A\* 依然保证 $t$ 首次出队时精确最优！)*

---

## 5. 现实应用与计算建模：外汇市场无风险套利检测（Python 实战）

让我们亲手把本节的核心算法变成代码，并在一个令人屏息的真实风格场景中验收它们的威力：
1. **实验 A（负权边陷阱 + 路由三方核验）**：亲眼见证手写标准 Dijkstra 在 4 节点负权图上错把 `S -> T` 算成 `7.0` 而 Bellman-Ford 精确算出 `6.0`，同时在 6 节点非负权路由图上与 `networkx` 三方完全吻合；
2. **实验 B（外汇市场 6 币种隐蔽套利捕获）**：
   * 构造 `USD, EUR, GBP, JPY, CHF, CNY` 六大主要货币的完整即期报价有向图（每条报价含单边 $0.35\%$ 买卖点差）；
   * 我们故意设置一处极隐蔽的跨币种失衡：**任意 2 币种直接来回兑换全部亏损（乘积 $< 1$），甚至任意 3 币种经典“三角套利”循环也全部亏损（乘积 $< 1$）！** 常规的双边与三角套利扫描器会彻底瞎眼！
   * 加入一个权重为 $0$ 连向各币种的**超级源点 `SRC`**（确保全市场任何角落的负权圈都从 `SRC` 可达！），令边权 $w(u, v) = -\ln R(u, v)$，跑一遍手写 `bellman_ford`——看它瞬间精准抓出隐藏的 **4 币种无风险套利闭环** 并算出精确收益！

```python
import heapq
import math
import networkx as nx
import matplotlib.pyplot as plt

# =========================================================
# 1. 手写标准 Dijkstra（弹出即永久锁定）与 Bellman-Ford（带负环追踪）
# =========================================================
def dijkstra(nodes, directed_edges, source):
    """非负权有向图单源最短路：严格执行‘出队即永久锁定 S’不变式。"""
    adj = {v: [] for v in nodes}
    for u, v, w in directed_edges:
        adj[u].append((v, w))

    dist = {v: math.inf for v in nodes}
    parent = {v: None for v in nodes}
    dist[source] = 0.0
    settled = set()
    pq = [(0.0, source)]

    while pq:
        d, u = heapq.heappop(pq)
        if u in settled:
            continue
        settled.add(u)  # 永久锁定：非负权假设保证此后不再改写 dist[u]
        for v, w in adj[u]:
            if v in settled:
                continue
            if d + w < dist[v]:
                dist[v] = d + w
                parent[v] = u
                heapq.heappush(pq, (dist[v], v))
    return dist, parent

def bellman_ford(nodes, directed_edges, source, eps=1e-12):
    """支持负权边的单源最短路 + 负权圈检测与精确回溯。"""
    dist = {v: math.inf for v in nodes}
    parent = {v: None for v in nodes}
    dist[source] = 0.0
    n = len(nodes)

    # 进行 n - 1 轮全边松弛
    for _ in range(n - 1):
        updated = False
        for u, v, w in directed_edges:
            if dist[u] < math.inf and dist[u] + w < dist[v] - eps:
                dist[v] = dist[u] + w
                parent[v] = u
                updated = True
        if not updated:
            break

    # 第 n 轮检测负权圈
    neg_vertex = None
    for u, v, w in directed_edges:
        if dist[u] < math.inf and dist[u] + w < dist[v] - eps:
            parent[v] = u
            neg_vertex = v
            break

    if neg_vertex is None:
        return dist, parent, None

    # 沿前驱指针回退 n 步，保证落入负权圈内部
    curr = neg_vertex
    for _ in range(n):
        curr = parent[curr]
    # 绕前驱链一周还原完整有向负环
    cycle = [curr]
    nxt = parent[curr]
    while nxt != curr:
        cycle.append(nxt)
        nxt = parent[nxt]
    cycle.append(curr)
    cycle.reverse()
    return dist, parent, cycle

# =========================================================
# 2. 实验 A：负权边翻车现场 & 6 节点非负路由图三方验证
# =========================================================
trap_nodes = ["S", "A", "B", "T"]
trap_edges = [("S", "A", 2.0), ("S", "B", 3.0), ("B", "A", -2.0), ("A", "T", 5.0)]
d_trap, _ = dijkstra(trap_nodes, trap_edges, "S")
bf_trap, _, cyc_trap = bellman_ford(trap_nodes, trap_edges, "S")

print("=== 1. 负权边陷阱：Dijkstra 翻车 vs Bellman-Ford 精确求解 ===")
print(f"  Dijkstra     : dist(S->A) = {d_trap['A']:.1f}, dist(S->T) = {d_trap['T']:.1f}  (错误! 过早锁定 A)")
print(f"  Bellman-Ford : dist(S->A) = {bf_trap['A']:.1f}, dist(S->T) = {bf_trap['T']:.1f}  (正确! S->B->A->T = 3-2+5 = 6)")

route_nodes = ["S", "A", "B", "C", "D", "T"]
route_edges = [
    ("S", "A", 4), ("S", "B", 2), ("B", "A", 1), ("A", "C", 5),
    ("B", "C", 8), ("B", "D", 10), ("C", "D", 2), ("C", "T", 6), ("D", "T", 3),
]
d_r, _ = dijkstra(route_nodes, route_edges, "S")
bf_r, _, _ = bellman_ford(route_nodes, route_edges, "S")
G_r = nx.DiGraph()
G_r.add_weighted_edges_from(route_edges)
nx_r = nx.single_source_dijkstra_path_length(G_r, "S")
print("\n=== 2. 6 节点非负路由图三方交叉验证 ===")
print("  手写 Dijkstra    :", {k: int(v) for k, v in d_r.items()})
print("  手写 Bellman-Ford:", {k: int(v) for k, v in bf_r.items()})
print("  NetworkX         :", {k: int(v) for k, v in nx_r.items()})
assert all(abs(d_r[k] - nx_r[k]) < 1e-9 and abs(bf_r[k] - nx_r[k]) < 1e-9 for k in route_nodes)

# =========================================================
# 3. 实验 B：外汇市场 6 币种多边无风险套利检测（-ln 负权圈模型）
# =========================================================
currencies = ["USD", "EUR", "GBP", "JPY", "CHF", "CNY"]
# 真实风格基准汇率：1 USD ≈ 0.92 EUR ≈ 0.79 GBP ≈ 150 JPY ≈ 0.88 CHF ≈ 7.20 CNY
base_per_usd = {
    "USD": 1.0000,
    "EUR": 0.9200,
    "GBP": 0.7900,
    "JPY": 150.00,
    "CHF": 0.8800,
    "CNY": 7.2000,
}
spread = 0.0035  # 单边 0.35% 买卖点差
rates = {}
for u in currencies:
    for v in currencies:
        if u != v:
            rates[(u, v)] = (base_per_usd[v] / base_per_usd[u]) * (1.0 - spread)

# 注入极隐蔽的 4 币种交叉盘定价失衡：
# 每条单边仅偏高 0.52%，导致任何 2 币种往返与 3 币种三角循环全都亏损(<1)，
# 唯有串联起 4 币种闭环 USD -> EUR -> GBP -> JPY -> USD 才出现无风险正收益！
for u, v in [("USD", "EUR"), ("EUR", "GBP"), ("GBP", "JPY"), ("JPY", "USD")]:
    rates[(u, v)] *= 1.0052

max_2cycle = max(rates[(u, v)] * rates[(v, u)] for u in currencies for v in currencies if u < v)
max_3cycle = max(
    rates[(a, b)] * rates[(b, c)] * rates[(c, a)]
    for a in currencies for b in currencies for c in currencies
    if len({a, b, c}) == 3
)
print("\n=== 3. 外汇市场 6 币种无风险套利检测（Bellman-Ford 负环模型） ===")
print(f"  全部 2 币种直接往返的最大乘积 = {max_2cycle:.6f} < 1.0  (双边兑换全亏)")
print(f"  全部 3 币种三角循环的最大乘积 = {max_3cycle:.6f} < 1.0  (传统三角扫描也全漏检!)")

# 加入超级源点 SRC（权重 0 连向所有币种），边权 w(u, v) = -ln(R(u, v))
fx_nodes = ["SRC"] + currencies
fx_edges = [("SRC", c, 0.0) for c in currencies] + [
    (u, v, -math.log(rate)) for (u, v), rate in rates.items()
]

_, _, arb_cycle = bellman_ford(fx_nodes, fx_edges, "SRC")
assert arb_cycle is not None

neg_log_sum = 0.0
product = 1.0
print("  >>> Bellman-Ford 精准捕获 4 币种套利闭环:", " -> ".join(arb_cycle))
for i in range(len(arb_cycle) - 1):
    u, v = arb_cycle[i], arb_cycle[i + 1]
    r = rates[(u, v)]
    w = -math.log(r)
    product *= r
    neg_log_sum += w
    print(f"      {u} -> {v}: 汇率 R = {r:10.6f},  对数边权 -ln(R) = {w:+.6f}")

init_capital = 1_000_000.0
final_capital = init_capital * product
unit = arb_cycle[0]
print(f"  闭环对数边权总和 = {neg_log_sum:+.6f} < 0  (严格负权圈!)")
print(f"  汇率连乘积       = {product:.6f}  (单轮无风险收益率 = {(product - 1)*100:+.3f}%)")
print(f"  实盘模拟: 投入 {init_capital:,.0f} {unit} -> 绕环一圈收回 {final_capital:,.2f} {unit} "
      f"(净赚 {final_capital - init_capital:,.2f} {unit})")

# =========================================================
# 4. 可视化外汇图与捕获的 4 币种套利负权圈
# =========================================================
G_fx = nx.DiGraph()
for (u, v), r in rates.items():
    G_fx.add_edge(u, v, weight=-math.log(r), rate=r)

pos_fx = nx.circular_layout(G_fx)
fig, ax = plt.subplots(figsize=(6.8, 5.6))
nx.draw_networkx_edges(G_fx, pos_fx, ax=ax, edge_color="lightgray", alpha=0.45,
                       arrows=True, arrowsize=10, connectionstyle="arc3,rad=0.08")
arb_edges = [(arb_cycle[i], arb_cycle[i + 1]) for i in range(len(arb_cycle) - 1)]
nx.draw_networkx_edges(G_fx, pos_fx, edgelist=arb_edges, ax=ax, edge_color="crimson",
                       width=2.8, arrows=True, arrowsize=18, connectionstyle="arc3,rad=0.12")
node_colors = ["crimson" if c in arb_cycle else "steelblue" for c in G_fx.nodes()]
nx.draw_networkx_nodes(G_fx, pos_fx, ax=ax, node_color=node_colors, node_size=1100)
nx.draw_networkx_labels(G_fx, pos_fx, ax=ax, font_color="white", font_size=10, font_weight="bold")
arb_labels = {(u, v): f"x{rates[(u, v)]:.4g}" for u, v in arb_edges}
nx.draw_networkx_edge_labels(G_fx, pos_fx, edge_labels=arb_labels, ax=ax,
                             font_color="crimson", font_size=9, label_pos=0.35)
ax.set_title(f"FX 4-Currency Arbitrage Cycle (+{(product - 1)*100:.2f}% Yield)")
ax.axis("off")
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 1. 负权边陷阱：Dijkstra 翻车 vs Bellman-Ford 精确求解 ===
  Dijkstra     : dist(S->A) = 2.0, dist(S->T) = 7.0  (错误! 过早锁定 A)
  Bellman-Ford : dist(S->A) = 1.0, dist(S->T) = 6.0  (正确! S->B->A->T = 3-2+5 = 6)

=== 2. 6 节点非负路由图三方交叉验证 ===
  手写 Dijkstra    : {'S': 0, 'A': 3, 'B': 2, 'C': 8, 'D': 10, 'T': 13}
  手写 Bellman-Ford: {'S': 0, 'A': 3, 'B': 2, 'C': 8, 'D': 10, 'T': 13}
  NetworkX         : {'S': 0, 'B': 2, 'A': 3, 'C': 8, 'D': 10, 'T': 13}

=== 3. 外汇市场 6 币种无风险套利检测（Bellman-Ford 负环模型） ===
  全部 2 币种直接往返的最大乘积 = 0.998176 < 1.0  (双边兑换全亏)
  全部 3 币种三角循环的最大乘积 = 0.999855 < 1.0  (传统三角扫描也全漏检!)
  >>> Bellman-Ford 精准捕获 4 币种套利闭环: GBP -> JPY -> USD -> EUR -> GBP
      GBP -> JPY: 汇率 R = 190.192747,  对数边权 -ln(R) = -5.248038
      JPY -> USD: 汇率 R =   0.006678,  对数边权 -ln(R) = +5.008955
      USD -> EUR: 汇率 R =   0.921547,  对数边权 -ln(R) = +0.081701
      EUR -> GBP: 汇率 R =   0.860140,  对数边权 -ln(R) = +0.150660
  闭环对数边权总和 = -0.006722 < 0  (严格负权圈!)
  汇率连乘积       = 1.006744  (单轮无风险收益率 = +0.674%)
  实盘模拟: 投入 1,000,000 GBP -> 绕环一圈收回 1,006,744.19 GBP (净赚 6,744.19 GBP)
```

> [!important] 为什么要在外汇图里加一个虚拟“超级源点 `SRC`”？
> 如果只从某单一币种（比如 `USD`）出发跑 Bellman-Ford，万一市场分裂成互不连通的货币圈（或某些受管制币种只能进不能出），那么位于不可达分量里的负权圈就会被漏掉！加上一个以权值 $0$ 连向**全部币种**的超级源点 `SRC` 后，图中任意一个负权圈都必从 `SRC` 可达，同时由于 `SRC` 没有入边，绝不会人为制造任何虚假负环——这是图论建模里百试百灵的经典技巧！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（平移边权的诱人陷阱）** 一位工程师发现图里有负权边（最小边权是 $-5$），于是灵机一动：“我给每条边的权重都统一加上 $+5$，让全图边权非负，然后再跑快的 Dijkstra，算完把加上的常数扣回来不就行了？”
   * 请举一个只有 $3$ 个顶点的反例，彻底推翻这个方案！
   * 对比 [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees|第 1.2 节]]：为什么“所有边权统一 $+5$”对**最小生成树**完全有效，却对**最短路**惨遭翻车？
   > [!tip]- 思路提示
   > 所有生成树都恰好有 $n - 1$ 条边，每条边 $+5$ 会让每棵生成树总权同步 $+5(n-1)$，相对大小纹丝不动！但不同路径包含的**边数不同**：直达边 $S \to T$（$1$ 条边）只加了 $5$，而两步路径 $S \to A \to T$（$2$ 条边）被加了 $10$，直接把短路径罚成了长路径！
2. **（A\* 启发函数实战辨析）** 在一个无障碍物、允许上下左右四向移动（每步代价 $1$）的二维整数网格上，比较下列三个到达目标 $(x_t, y_t)$ 的启发函数：（a）曼哈顿距离 $h_1 = |x - x_t| + |y - y_t|$；（b）欧氏距离 $h_2 = \sqrt{(x - x_t)^2 + (y - y_t)^2}$；（c）两倍曼哈顿距离 $h_3 = 2 h_1$。哪些是可采纳的？哪些是一致的？在 $h_1$ 与 $h_2$ 之间，哪一个能帮 A\* 剪掉更多无用搜索节点？

### B. 严格证明

3. **（跨书巅峰剧透：最短路 = 线性规划强对偶！）** 设无负环有向图 $G = (V, A, w)$ 中 $t$ 从 $s$ 可达。考虑如下以“顶点势能” $d(v)$ 为决策变量的线性规划：

$$
\max \; d(t) - d(s) \qquad \text{s.t.} \qquad d(v) - d(u) \le w(u, v), \quad \forall (u, v) \in A.
$$

   证明该线性规划的最优值**精确等于**最短路距离 $\delta(s, t)$！（这是 [[co-ch04-s02-strong-duality-theorem|《连续优化》第 4.2 节：强对偶定理]] 在图论上的第一次惊艳亮相，物理上可想象成“把每条边当成长度为 $w(u, v)$ 的绳子，用力把 $s$ 和 $t$ 拉到最远，绷直的那条链就是最短路”！）
   > [!tip]- 思路提示
   > （1）**上界（弱对偶）**：对任意 $s \to t$ 路径 $P = (v_0, \dots, v_k)$，把沿途不等式 $d(v_{i+1}) - d(v_i) \le w(v_i, v_{i+1})$ 累加，左侧伸缩相消即得 $d(t) - d(s) \le w(P)$，从而 $d(t) - d(s) \le \delta(s, t)$；（2）**可达性（强对偶）**：令 $d^*(v) = \delta(s, v)$，由定理 1.3.1 的三角不等式它满足全部约束，且目标值 $d^*(t) - d^*(s) = \delta(s, t) - 0 = \delta(s, t)$！
4. **（差分约束系统 / System of Difference Constraints）** 芯片电路时序设计与工程排班中，常需解一组形如 $x_j - x_i \le b_{ij}$ 的实数不等式组。构造对应的约束有向图（每条不等式 $x_j - x_i \le b_{ij}$ 画一条从 $i$ 到 $j$、权重为 $b_{ij}$ 的有向弧）。利用定理 1.3.3 严格证明：该不等式组存在实数解，**当且仅当**约束图中不含负权圈！
5. **（Johnson 稀疏图全源最短路重赋权引理）** 若图有负权边但无负环，直接跑 Floyd-Warshall 要 $O(n^3)$；稀疏图上更快的是 Johnson 算法：先加虚拟源点 `SRC`（$0$ 权连向各点）跑**一次** Bellman-Ford 算出势能 $h(v) = \delta(\text{SRC}, v)$，再定义重赋权边权 $\hat{w}(u, v) = w(u, v) + h(u) - h(v)$。证明：
   * (a) 对一切有向弧均有 $\hat{w}(u, v) \ge 0$；
   * (b) 对任意两点 $u, v$，在 $\hat{w}$ 下的最短路与原权 $w$ 下的最短路完全相同，从而可以安全运行 $n$ 次 Dijkstra 以 $O\bigl(n(m+n)\log n\bigr)$ 拿下全源最短路！

### C. Python 建模实验

6. **外汇套利的交易手续费临界阈值分析**：
   在上面第 5 节的外汇套利代码中，为每一笔货币兑换引入比例手续费 $f \in [0, 0.005]$（即有效汇率变为 $(1 - f)\, R(u, v)$，对应边权 $-\ln R(u, v) - \ln(1 - f)$）。写一段扫描脚本，调用手写 `bellman_ford` 寻找套利机会彻底消失的临界手续费率 $f^*$，并从理论上验证 $f^*$ 是否精确等于 $1 - (\text{四币种连乘积})^{-1/4}$！（剧透：约在万分之 $16.8$ 左右！）

---

## 下节预告

第 1 章带我们走完了图论优化的三座奠基丰碑：欧拉回路、最小生成树与最短路径。但请注意，最短路径只考虑把**一个数据包**沿单条最优路径送到终点——如果现在有**成千上万吨物资**或**每秒数 TB 的视频流量**要同时穿过整个带容量限制的管网，彼此还会争抢狭窄桥梁的带宽，该怎么调配出全局极限运力？

下一章 [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson|第 2.1 节：网络流与最大流-最小割定理]] 将正式开启离散优化的皇冠篇章——看残量网络里的“反悔退流”机制如何创造出与 [[co-ch04-s02-strong-duality-theorem|线性规划强对偶]] 遥相呼应的组合神迹！
