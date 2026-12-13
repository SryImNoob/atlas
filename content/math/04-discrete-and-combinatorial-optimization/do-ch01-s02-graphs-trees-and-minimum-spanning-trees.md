---
title: "1.2 图、树与最小生成树"
book: discrete-optimization
part: "Part I"
chapter: "01"
section: "02"
type: section
mastery: todo
aliases:
  - "Minimum Spanning Tree"
  - "MST"
  - "Cut Property"
  - "Cycle Property"
  - "Kruskal Algorithm"
  - "Prim Algorithm"
  - "Borůvka Algorithm"
  - "最小生成树"
  - "割性质"
  - "圈性质"
prerequisites:
  - "[[do-ch01-s01-history-euler-edmonds-karp]]"
bridges:
  - "[[do-ch09-s01-matroid-axioms-and-examples]]"
  - "[[do-ch09-s02-rado-edmonds-greedy-theorem]]"
  - "[[do-ch12-s01-greedy-and-metric-tsp-christofides]]"
  - "[[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff]]"
tags:
  - math/discrete-optimization
  - math/graph-theory
  - math/mst
  - math/greedy
updated: 2026-12-11
---

# 第 1 章 第 2 节：图、树与最小生成树——贪心算法为何竟然精确最优？（Graphs, Trees, and Minimum Spanning Trees）

> [!quote] Joseph B. Kruskal（1956，《美国数学会会刊》论文开篇）
> “几年前，当我试图破解旅行商问题时，顺手提出了一个看似极其类似却简单得多的问题：在一个每条边都有长度的连通图里，如何挑出总长度最短的连通骨架（最短生成子树）？令人惊讶的是，在旅行商问题里频频惨败的‘每次只选眼前最短边’策略，在这里竟然总能精确命中全局最优。”

---

## 1. 历史与现实引子：从摩拉维亚电网到“贪心奇迹”

1926 年，捷克斯洛伐克布尔诺市（Brno）的年轻数学家 **Otakar Borůvka** 在一场朋友聚会上，遇到了一位焦头烂额的电力工程师 Jindřich Saxel。当时西摩拉维亚电力公司正准备给南摩拉维亚地区数十座乡村铺设高压输电网：任意两个村镇之间架设输电线都有已知造价，公司想问——**怎样用最省钱的电线总造价，把所有村镇连成一个连通的电网？**

这便是**最小生成树问题（Minimum Spanning Tree, MST）**在人类历史上的第一次正式登场！

### 三十年间三次独立诞生的三大经典算法

1. **1926 · Otakar Borůvka（并行合并算法）**：
   Borůvka 给出的解法极具天才直觉：每一轮让**每个现有的连通块同时各自选出通向外界最便宜的一条边**，把相连的块合并成更大的块！每一轮连通块数量至少砍半，最多 $\lceil \log_2 n \rceil$ 轮就能收工。这个近百年前的算法天然高度并行，今天依然是分布式大图计算引擎和近线性时间 MST 算法的基石！
2. **1930 · Vojtěch Jarník 与 1957 · Robert Prim（单树扩张算法）**：
   1930 年另一位捷克数学家 **Vojtěch Jarník** 用捷克语发表了一个极其简洁的方案：随便选一座起点城市当“大本营”，之后每一步都选**从大本营伸向外部未连通城市的最便宜那条边**，像滚雪球一样把电网一点点长大。可惜当时这篇捷克语论文鲜为人知，直到 1957 年美国贝尔实验室的 **Robert Prim** 为了给电话通信网省铜线独立重新发现它（1959 年 Dijkstra 也再次独立发现），后世常称之为 **Prim 算法**（或 Jarník-Prim 算法）。
3. **1956 · Joseph Kruskal（全局排序连边算法）**：
   普林斯顿与贝尔实验室的数学家 **Joseph Kruskal** 在研究旅行商问题时灵光乍现：把所有候选线路按造价**从便宜到昂贵排好队**，从头到尾一条条审查——只要当前线路连接的两个城市尚未连通（加进去不会形成多余的圈），就立刻买下它；否则直接扔掉！

### 一个发人深省的谜题：为什么贪心在这里竟然不会翻车？

做算法的人都知道一句血泪教训：**“贪心一时爽，全局火葬场。”**
来看一个只有 $4$ 座城市的**旅行商问题（TSP）**反例：设城市 $\{A, B, C, D\}$ 间的单程路费如下：

$$
w(A,B)=1,\quad w(B,C)=1,\quad w(C,D)=1,\quad w(D,A)=100,\quad w(A,C)=4,\quad w(B,D)=4.
$$

如果贪心旅行商从 $A$ 出发，每次只挑眼前最近的未访城市：
* $A \to B$（费 $1$）$\to C$（费 $1$）$\to D$（费 $1$），结果被迫走上天价返程边 $D \to A$（费 $100$），总路费高达 **$103$**！
* 而全局最优回路 $A \to B \to D \to C \to A$ 的总路费只有 $1 + 4 + 1 + 4 = \mathbf{10}$！贪心惨败了超过 $10$ 倍！

**那么问题来了**：同样是“只看眼前最便宜、选定绝不反悔”的短视贪心策略，为什么在 TSP 里会掉进万丈深渊，在 **Kruskal、Prim 和 Borůvka 的最小生成树里却 100% 保证永远精确最优**——甚至连边权为负数时都照样百发百中？

本节将通过**割性质（Cut Property）**、**圈性质（Cycle Property）**与**交换论证（Exchange Argument）**给出滴水不漏的解答，并提前为你推开 [[do-ch09-s02-rado-edmonds-greedy-theorem|第 9.2 节：拟阵 Rado-Edmonds 定理]] 的大门！

---

## 2. 背景补给站：连通分量、割与并查集直觉

> [!info]- 背景补给（图骨架与数据结构速查）：本节用到的 4 个核心概念
> 1. **连通分量（Connected Components）与加边效应**：
>    设 $H = (V, F)$ 是无向图，$c(H)$ 表示其连通分量个数。向 $H$ 添加一条新边 $e = \{u, v\}$ 时只有两种可能：
>    * 若 $u, v$ 原本在**不同**连通分量中，加边把这两个分量合并为一，连通分量数恰好减 $1$（且绝不产生新圈）；
>    * 若 $u, v$ 原本就在**同一**连通分量中，它们之间已有路径相连，加上 $e$ 必定闭合出一个简单圈，连通分量数不变。
> 2. **割（Cut）与割边集 $\delta(S)$**：
>    对顶点集 $V$ 的任意非空真子集 $S$（即 $\emptyset \neq S \subsetneq V$），二部划分 $(S, V \setminus S)$ 称为图 $G$ 的一个**割（Cut）**。跨越该割的所有边组成的集合记作
>
> $$
> \delta(S) := \bigl\{\, e = \{u, v\} \in E : u \in S,\; v \in V \setminus S \,\bigr\}.
> $$
>
>    直觉上，$\delta(S)$ 就是“把地图沿边界 $S$ 一剪刀剪开时，被剪断的全部边”。如果 $G$ 连通，则对任何非平凡割 $(S, V\setminus S)$ 必有 $\delta(S) \neq \emptyset$。
> 3. **生成树（Spanning Tree）与最小生成树（MST）**：
>    给定连通无向带权图 $G = (V, E, w)$（权重函数 $w: E \to \mathbb{R}$ 可取任意实数）。若子图 $T = (V, F)$ 包含 $G$ 的**全部顶点**且本身是一棵**树**（连通且无圈），称 $T$ 为 $G$ 的一棵**生成树**，其总权为 $w(T) = \sum_{e \in F} w(e)$。总权最小的生成树称为**最小生成树（MST）**。
> 4. **并查集（Disjoint Set Union / Union-Find）直觉**：
>    Kruskal 算法每审查一条边 $\{u, v\}$，都需要飞速回答：“$u$ 和 $v$ 现在是不是已经在同一个连通块里了？”**并查集**把每个连通块存成一棵指向“帮主（根节点）”的有根树：
>    * `find(x)` 查找 $x$ 所属帮主，同时顺手把沿途节点全部直接挂到帮主底下（**路径压缩 Path Compression**）；
>    * `union(x, y)` 把矮树挂到高树底下（**按秩合并 Union by Rank**）。
>    Tarjan（1975）证明：两种优化联手后，执行 $m$ 次操作的均摊时间复杂度为 $O(m\,\alpha(n))$，其中反阿克曼函数 $\alpha(n)$ 对宇宙中所有小于 $2^{65536}$ 的规模都不超过 $4$——工程上几乎就是**常数时间 $O(1)$**！

---

## 3. 直觉与核心定义：树为何是“最省料的连通骨架”？

> [!note] 定义 1.2.1（森林与树 / Forest & Tree）
> 设 $G = (V, E)$ 是有限无向简单图。
> * 若 $G$ 不含任何简单圈，称 $G$ 为**森林（Forest）**；
> * 若 $G$ **连通且无圈**，称 $G$ 为**树（Tree）**。

站在优化的视角看，树处于一种令人屏息的**临界平衡态**：
* **多一条边就冗余**：向树里随便加一条边 $e$，必然闭合出**唯一**一个圈（这圈里多出一条无用的备份线路）；
* **少一条边就断网**：从树里随便删一条边 $e$，整张图立刻断成两截（恰好定义了一个割 $(S, V \setminus S)$！）。

因此，如果所有边权都严格为正，任何最优的“连通所有城市的最低造价子图”都绝不可能包含圈（删掉圈上任意一条边既保持连通又省了钱），从而**必然是一棵生成树**！

> [!tip] 跨书深层桥梁：生成树 = 图关联矩阵列空间的“线性基（Basis）”！
> 在 [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff|《线性代数》第 3.4 节：图论关联矩阵与基尔霍夫定律]] 中，我们把图 $G$ 的每条边写成 $n$ 维关联列向量（一端 $+1$、一端 $-1$）。惊人的代数奇迹发生了：
> * **一组边无圈 $\iff$ 对应的关联列向量线性无关！**（因为一个圈上各列加减一圈刚好抵消为零向量！）
> * **一棵生成树 $\iff$ 关联矩阵列空间的一组基（Basis）！**
>
> 就像 $\mathbb{R}^{n-1}$ 里无论怎么挑基向量，**每组基的元素个数永远恰好等于维数 $n-1$** 一样，任何连通图的每一棵生成树也永远恰好有 **$n - 1$ 条边**！正是这一深刻的类比，启发 Hassler Whitney 在 1935 年把“线性无关”和“图无圈”抽象成了统一理论——**拟阵（Matroid）**（[[do-ch09-s01-matroid-axioms-and-examples|第 9.1 节]]）！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 树的等价刻画定理

在证明最小生成树算法之前，必须先把“树”的四副等价面孔彻底焊牢——后面的交换论证几乎每一步都在暗中调用它们。

> [!abstract] 定理 1.2.1（树的等价刻画定理 / Equivalent Characterizations of Trees）
> 设 $G = (V, E)$ 是有 $n = |V| \ge 1$ 个顶点的有限无向简单图，以下四个条件两两等价：
> 1. $G$ 是一棵树（**连通且无圈**）；
> 2. $G$ **连通**且 $|E| = n - 1$；
> 3. $G$ **无圈**且 $|E| = n - 1$；
> 4. $G$ 中任意两个顶点之间存在**唯一**的简单路径。

> [!tip] 草稿思维（Scratchwork：抓住“叶子”与“拆圈”两把手术刀）
> * **怎么证树一定有 $n - 1$ 条边（$1 \Rightarrow 2$）？** 用归纳法剥洋葱！只要证明任意 $n \ge 2$ 的树一定至少有 $1$ 片**叶子（度数为 $1$ 的顶点）**——找一条**最长简单路径** $v_0 - v_1 - \dots - v_k$，端点 $v_0$ 的邻居全都在这条路上吗？如果它连到路外的新点，路径就能拉得更长（矛盾）；如果它连到路上的非相邻点 $v_j$（$j \ge 2$），立刻围出一个圈（与无圈矛盾）！所以 $v_0$ 唯一邻居只能是 $v_1$，即 $\deg(v_0) = 1$（同理 $v_k$ 也是叶子，至少两片叶子！）。摘掉一片叶子和它的唯一连边，顶点数和边数同时减 $1$，归纳立得 $|E| = n - 1$！
> * **顺手白捡森林公式**：若无圈图有 $k$ 个连通分量（每块都是一棵树），把每块的 $|E_i| = |V_i| - 1$ 加起来，立得 $|E| = n - k$！
> * **于是 $(3) \Rightarrow (1)$ 瞬间秒杀**：无圈图满足 $|E| = n - k$，再给 $|E| = n - 1$，立刻逼出 $k = 1$（连通）！
> * **$(2) \Rightarrow (1)$ 怎么证？** 已知 $G$ 连通且 $|E| = n - 1$。如果它有圈，就反复从圈上剪掉一条边（剪断圈上一条边绝不破坏连通性！），直到无圈变成一棵生成树 $T$。由 $(1) \Rightarrow (2)$，剩下的树必须有 $n - 1$ 条边——说明你其实**一条边也没剪掉**，原图本来就无圈！
> * **$(1) \Leftrightarrow (4)$**：两点间若存在两条不同的简单路径，从它们第一次分叉到下一次重新汇合之间必然围出一个简单圈！

> [!example]- 正式证明（点击展开自测）
> **引理（叶子引理）**：任何顶点数 $n \ge 2$ 的有限树 $T$ 至少包含两个度数为 $1$ 的顶点（叶子）。
> *引理证明*：因为 $T$ 连通且 $n \ge 2$，至少存在一条边。由于 $T$ 有限，必存在一条边数最多的简单路径 $P = (v_0, v_1, \dots, v_k)$（$k \ge 1$）。考察端点 $v_0$ 的任意邻居 $u$：
> * 若 $u \notin V(P)$，则将 $u$ 拼在 $v_0$ 前得到更长简单路径 $(u, v_0, \dots, v_k)$，与 $P$ 的最长性矛盾；
> * 若 $u = v_j$ 且 $j \ge 2$，则 $(v_0, v_1, \dots, v_j, v_0)$ 构成一个简单圈，与 $T$ 无圈矛盾。
>
> 故 $v_0$ 的唯一邻居是 $v_1$，即 $\deg(v_0) = 1$。完全对称地，$\deg(v_k) = 1$，且 $v_0 \neq v_k$。引理证毕。
>
> **主定理证明**：
> * **$(1) \Rightarrow (2)$**：对顶点数 $n \ge 1$ 施归纳法。$n = 1$ 时简单图无边，$|E| = 0 = 1 - 1$ 成立。设对 $n - 1$ 成立；对 $n \ge 2$ 的树 $G$，由叶子引理存在叶子 $v$（$\deg(v) = 1$）。删去 $v$ 及其唯一关联边 $e$ 得到图 $G' = G - v$：由于 $v$ 不可能位于任何其他两点间的简单路径内部，故 $G'$ 仍连通且无圈，即 $G'$ 是 $n - 1$ 顶点的树。由归纳假设 $|E(G')| = (n - 1) - 1 = n - 2$，故 $|E(G)| = |E(G')| + 1 = n - 1$。
> * **$(1) \Rightarrow (3)$**：由 $(1) \Rightarrow (2)$ 直接得 $|E| = n - 1$，且 $G$ 本身无圈。
> * **$(3) \Rightarrow (1)$**：设 $G$ 无圈且 $|E| = n - 1$，记其连通分量数为 $k$，各分量 $G_1, \dots, G_k$ 均为连通无圈的树。对每个分量应用 $(1) \Rightarrow (2)$ 得 $|E(G_i)| = |V(G_i)| - 1$，求和得
>
> $$
> n - 1 = |E| = \sum_{i=1}^k (|V(G_i)| - 1) = n - k \implies k = 1.
> $$
>
>   故 $G$ 连通，从而是一棵树。
> * **$(2) \Rightarrow (1)$**：设 $G$ 连通且 $|E| = n - 1$。只要当前图中还存在简单圈，就从该圈中删去一条边（删去圈上的一条边不会破坏连通性，因为原边两端点仍可沿圈的其余部分连通）。有限步后得到一个连通无圈的生成子图 $T = (V, E')$。由 $(1) \Rightarrow (2)$ 必有 $|E'| = n - 1 = |E|$，可见一步也未删边，即 $G = T$ 本身无圈，是树。
> * **$(1) \Rightarrow (4)$**：$G$ 连通保证任意两点 $u, v$ 间至少有一条简单路径。反证唯一性：假设存在两条不同的 $u$-$v$ 简单路径 $P_1 \neq P_2$。沿 $P_1$ 从 $u$ 向 $v$ 走，记最后一个与 $P_2$ 分道扬镳前的公共点之后的首次分叉点为 $a$（$P_1$ 离开 $a$ 的边不同于 $P_2$），从 $a$ 沿 $P_1$ 继续走首次再次碰上 $P_2$ 的点记为 $b$（必存在，因终点 $v$ 公共）。则 $P_1$ 的 $a \to b$ 段与 $P_2$ 的 $b \to a$ 段除两端点外无公共点且边集不同，合并即构成简单圈，与无圈矛盾。
> * **$(4) \Rightarrow (1)$**：任意两点间有路径推出连通。若 $G$ 含简单圈 $C$，任取圈上一条边 $e = \{u, v\}$，则单边路径 $(u, v)$ 与沿 $C \setminus \{e\}$ 从 $u$ 到 $v$ 的路径是两条不同的简单路径，与唯一性矛盾。故 $G$ 无圈，是树。 $\blacksquare$

---

### 4.2 最小生成树的心脏：割性质（Cut Property）与圈性质（Cycle Property）

现在揭晓贪心算法精确最优的终极武器——**割性质**与**圈性质**。特别注意：很多教材为了省事会强行假设“所有边权互不相同”；下面我们给出对**任意实数边权（允许重复边权、允许负权！）都严密无懈可击**的完整版本！

> [!abstract] 定理 1.2.2（安全边割性质与圈性质 / Cut Property & Cycle Property）
> 设 $G = (V, E, w)$ 是连通带权无向图（$w: E \to \mathbb{R}$）。
> 1. **（割性质 / 蓝规则，Safe-Edge Form）** 设边子集 $F \subseteq E$ 已被包含在某棵最小生成树 $T^*$ 中（即 $F \subseteq T^*$）。设 $(S, V \setminus S)$ 是 $G$ 的任意非平凡割，满足**$F$ 不跨越该割**（即 $F \cap \delta(S) = \emptyset$）。若边 $e^* \in \delta(S)$ 是跨越该割的**最轻边**（$w(e^*) = \min_{e \in \delta(S)} w(e)$），则**存在**一棵最小生成树 $T^{**}$ 满足
>
> $$
> F \cup \{e^*\} \subseteq T^{**}.
> $$
>
>    *（特别地，当 $F = \emptyset$ 时，跨越任何割的最轻边必属于某棵 MST；若 $e^*$ 是严格唯一最轻边，则**每一棵** MST 都必含 $e^*$。）*
> 2. **（圈性质 / 红规则）** 设 $C$ 是 $G$ 中的任意简单圈。若边 $e_{\max} \in C$ 是 $C$ 上的**严格最重边**（即对 $C$ 上一切其他边 $e \neq e_{\max}$ 都有 $w(e_{\max}) > w(e)$），则**任何最小生成树都绝不包含 $e_{\max}$**。（若只是非严格最重，则至少存在一棵 MST 不含 $e_{\max}$。）

> [!tip] 草稿思维（Scratchwork：组合优化第一大法宝——交换论证 Exchange Argument！）
> 怎么证明“挑进最轻割边 $e^*$ 永远不会后悔”？用离散优化里最优雅的招式——**偷梁换柱（Exchange Argument）**！
> * 已知存在一棵包含 $F$ 的最小生成树 $T^*$。如果 $T^*$ 已经包含 $e^*$，那直接令 $T^{**} = T^*$，完事大吉！
> * 如果 $T^*$ 不含 $e^* = \{u, v\}$（其中 $u \in S, v \notin S$），就把 $e^*$ 强行插进 $T^*$ 里！
>   1. 由定理 1.2.1（树的唯一路径性），$T^*$ 中原本就有一条连接 $u$ 和 $v$ 的唯一路径 $P_{uv}$，插进 $e^*$ 立刻闭合出一个唯一基本圈 $C = P_{uv} \cup \{e^*\}$。
>   2. 盯着路径 $P_{uv}$：起点 $u$ 在河这岸（$S$），终点 $v$ 在河那岸（$V \setminus S$），所以 $P_{uv}$ 路上**至少得过一次河**——必然存在某条树边 $f \in P_{uv} \cap \delta(S)$！
>   3. 关键核查：因为已知 $F$ 不跨河（$F \cap \delta(S) = \emptyset$），所以这条 $f$ 绝不可能在 $F$ 里！把 $f$ 踢出去、把 $e^*$ 换进来，构成新图 $T^{**} := (T^* \setminus \{f\}) \cup \{e^*\}$：
>      * **还是不是生成树？** 删掉圈 $C$ 上的边 $f$，原本由 $f$ 连着的两岸照样可以绕道 $C$ 的另一侧（经 $e^*$）互通，所以 $T^{**}$ 仍连通！且边数一加一减还是 $n - 1$！由定理 1.2.1 的 $(2) \Rightarrow (1)$，$T^{**}$ **必是合法生成树**！
>      * **总造价变贵了吗？** $w(T^{**}) = w(T^*) - w(f) + w(e^*)$。因为 $f$ 也跨河（$f \in \delta(S)$）而 $e^*$ 是全河最便宜的桥，必有 $w(e^*) \le w(f)$，所以 $w(T^{**}) \le w(T^*)$！
>      * 因为 $T^*$ 已经是最小生成树，新树不能更小，只能相等：$w(T^{**}) = w(T^*)$！于是 $T^{**}$ 也是最小生成树，并且它把 $F \cup \{e^*\}$ 全装进去了！
> * **圈性质的证明恰好是完全镜像的**：假设某棵 MST 竟然含圈 $C$ 上严格最重的边 $e_{\max}$，把它一刀剪断，$T^*$ 裂成两个连通块 $(S, V \setminus S)$；圈 $C$ 剩下的路径还得跨过这个割，必然存在另一条更轻的圈边 $e' \in \delta(S)$；把 $e_{\max}$ 换成 $e'$，得到严格更轻的生成树，立刻矛盾！

> [!example]- 正式证明（点击展开自测）
> **第一部分（割性质）的证明**：
> 已知存在最小生成树 $T^*$ 满足 $F \subseteq T^*$。若 $e^* \in T^*$，取 $T^{**} = T^*$ 即证。
>
> 现假设 $e^* = \{u, v\} \notin T^*$，不妨设 $u \in S$、$v \in V \setminus S$。考虑图 $T^* \cup \{e^*\}$：
> 1. 由定理 1.2.1，树 $T^*$ 中存在连接 $u$ 与 $v$ 的唯一简单路径 $P$，于是 $C := P \cup \{e^*\}$ 构成一个简单圈。
> 2. 沿路径 $P$ 从 $u \in S$ 走向 $v \in V \setminus S$，顶点必从 $S$ 首次跃入 $V \setminus S$，故必存在某条边 $f \in E(P) \subseteq T^*$ 满足一端在 $S$、另一端在 $V \setminus S$，即 $f \in T^* \cap \delta(S)$。
> 3. 因条件假设 $F \cap \delta(S) = \emptyset$，必有 $f \notin F$，故 $F \subseteq T^* \setminus \{f\}$。
> 4. 定义新子图 $T^{**} := (T^* \setminus \{f\}) \cup \{e^*\}$。
>    * **连通性**：对任意两点 $x, y \in V$，若其在 $T^*$ 中的路径不经过 $f$，则该路径在 $T^{**}$ 中原样保留；若经过 $f$，则可将 $f$ 替换为圈 $C$ 的其余部分 $C \setminus \{f\} \subseteq T^{**}$，故 $x, y$ 在 $T^{**}$ 中仍连通。
>    * **边数**：$|E(T^{**})| = |E(T^*)| - 1 + 1 = n - 1$。由定理 1.2.1 的 $(2) \Rightarrow (1)$，$T^{**}$ 是一棵生成树，且满足 $F \cup \{e^*\} \subseteq T^{**}$。
>    * **最优性**：因 $f \in \delta(S)$ 且 $e^*$ 是 $\delta(S)$ 中权值最小边，有 $w(e^*) \le w(f)$，从而
>
> $$
> w(T^{**}) = w(T^*) - w(f) + w(e^*) \le w(T^*).
> $$
>
>      又因 $T^*$ 是最小生成树，必有 $w(T^{**}) \ge w(T^*)$，故 $w(T^{**}) = w(T^*)$，即 $T^{**}$ 也是最小生成树。
>    * 若 $e^*$ 是 $\delta(S)$ 中**严格唯一**最小边，则 $w(e^*) < w(f)$ 会导出 $w(T^{**}) < w(T^*)$ 的矛盾，说明假设 $e^* \notin T^*$ 根本不能成立——因此**每一棵**最小生成树都必含 $e^*$！
>
> **第二部分（圈性质）的证明**：
> 反证：假设存在一棵最小生成树 $T^*$ 包含圈 $C$ 的严格最重边 $e_{\max} = \{u, v\}$。
> 从树 $T^*$ 中删去边 $e_{\max}$，由定理 1.2.1（树中任意两点路径唯一），$T^* \setminus \{e_{\max}\}$ 恰好分裂为两个连通分量，记其顶点集分别为 $S$（含 $u$）与 $V \setminus S$（含 $v$）。
> 注意 $P' := C \setminus \{e_{\max}\}$ 是图 $G$ 中一条连接 $u \in S$ 与 $v \in V \setminus S$ 的简单路径，故 $P'$ 上必存在至少一条边 $e' \in \delta(S)$（且 $e' \neq e_{\max}$）。
> 令 $T' := (T^* \setminus \{e_{\max}\}) \cup \{e'\}$：由于 $e'$ 重新连接了两个连通分量 $S$ 与 $V \setminus S$，$T'$ 连通且边数为 $n - 1$，由定理 1.2.1 是合法生成树。但因 $e_{\max}$ 是圈 $C$ 的严格最重边，有 $w(e') < w(e_{\max})$，于是
>
> $$
> w(T') = w(T^*) - w(e_{\max}) + w(e') < w(T^*),
> $$
>
> 与 $T^*$ 是最小生成树矛盾！故任何最小生成树绝不含 $e_{\max}$。（当 $e_{\max}$ 仅非严格最重时，$w(e') \le w(e_{\max})$ 同样表明可将任一含 $e_{\max}$ 的 MST 替换为不含 $e_{\max}$ 的另一棵 MST。） $\blacksquare$

---

### 4.3 一步推出：Kruskal 与 Prim 算法的精确最优性

有了定理 1.2.2 这把利剑，**Kruskal、Prim 乃至 Borůvka 算法的精确最优性全部沦为三行推论！**

> [!abstract] 定理 1.2.3（Kruskal 与 Prim 算法精确最优性）
> 对任意连通带权无向图 $G = (V, E, w)$（允许负权与相等边权）：
> 1. **Prim 算法**：从任意初始顶点 $s \in V$ 出发，维护已连通点集 $S$（初值 $\{s\}$）与边集 $F$（初值 $\emptyset$）；每一步在跨越割 $(S, V \setminus S)$ 的边中选一条最轻边 $e^* = \{u, v\}$（$u \in S, v \notin S$），将 $e^*$ 加入 $F$ 并将 $v$ 加入 $S$，重复 $n - 1$ 步。最终 $(V, F)$ 必是一棵**最小生成树**（二叉堆实现复杂度 $O(|E| \log |V|)$）。
> 2. **Kruskal 算法**：将所有边按权重非降序排列 $w(e_1) \le w(e_2) \le \dots \le w(e_m)$，初值 $F = \emptyset$；依次考察每条边 $e_i$，若 $F \cup \{e_i\}$ 无圈则将 $e_i$ 加入 $F$，直到 $|F| = n - 1$。最终 $(V, F)$ 必是一棵**最小生成树**（排序 + 并查集实现复杂度 $O(|E| \log |E|)$）。

> [!example]- 正式证明（统一循环不变式！点击展开自测）
> 对两种算法均证明同一个**循环不变式**：**在每一步迭代前后，已选边集 $F$ 都是某棵最小生成树 $T^*$ 的子集（$F \subseteq T^*$）**。
> * **初始化**：开始时 $F = \emptyset$，平凡地包含于任意一棵最小生成树中（连通有限图至少存在一棵生成树，有限集中必达最小值）。
> * **保持（Prim 算法）**：设第 $k$ 步前 $F \subseteq T^*$。此时 $(S, V \setminus S)$ 是非平凡割（$|S| = k < n$），且 $F$ 的所有边两端点都在 $S$ 内，故 $F \cap \delta(S) = \emptyset$。Prim 选出的 $e^*$ 正是 $\delta(S)$ 中的最轻边！直接套用定理 1.2.2（割性质），即存在某棵 MST $T^{**}$ 满足 $F \cup \{e^*\} \subseteq T^{**}$！
> * **保持（Kruskal 算法）**：设 Kruskal 决定把当前考察的边 $e = \{u, v\}$ 加入 $F$，这意味着在当前森林 $(V, F)$ 中 $u$ 与 $v$ 属于**不同的连通分量**。取 $S$ 为当前森林 $(V, F)$ 中包含 $u$ 的那个连通分量的顶点集！
>   1. 显然 $u \in S$ 而 $v \notin S$，故 $(S, V \setminus S)$ 是非平凡割，且 $e \in \delta(S)$；
>   2. 因为 $S$ 是 $(V, F)$ 的完整连通分量，$F$ 中没有任何边跨越 $(S, V \setminus S)$，即 $F \cap \delta(S) = \emptyset$；
>   3. **最妙一步**：为什么 $e$ 一定是 $\delta(S)$ 中的最轻边？假设存在另一条跨越割的边 $e' \in \delta(S)$ 严格比 $e$ 更轻（$w(e') < w(e)$）。因为 Kruskal 按边权从小到大扫描，$e'$ 必定**早在 $e$ 之前**就被审查过了！而且 $e'$ 此刻仍连接 $S$ 与 $V \setminus S$（不同的连通分量），在更早的时刻它的两端点当然也处于不同的连通分量——因此当时加 $e'$ 绝不成圈，Kruskal 早就该把 $e'$ 收进 $F$ 了，这与 $F \cap \delta(S) = \emptyset$ 矛盾！
>   4. 于是 $e$ 确是 $\delta(S)$ 的最轻边！再套一次定理 1.2.2（割性质），立得存在某棵 MST $T^{**}$ 使 $F \cup \{e\} \subseteq T^{**}$！
> * **终止**：循环结束时，$|F| = n - 1$ 且 $F$ 无圈（由定理 1.2.1 是一棵生成树），又满足 $F \subseteq T^*$，而两棵树边数同为 $n - 1$，必有 $F = T^*$，即输出精确为最小生成树！ $\blacksquare$

> [!important] 预告终极谜底：为何 MST 贪心必最优，而 TSP 贪心会惨败？
> 注意割性质证明里最神奇的一点：**Kruskal 与 Prim 甚至从来没对边权做过加法比较，它们只用到边权的相对大小顺序（全序）！**
> 由此立刻蹦出两个美妙副产品：
> 1. **任意严格单调递增变换不变性**：把所有边权同时平方（若为正）、取对数、甚至统一加上常数 $+1000$，MST 完全纹丝不动！（但下一节的最短路会彻底变样！）
> 2. **边权取负 = 最大生成树（MaxST）**：把每条边权改成 $-w(e)$ 再跑 Kruskal/Prim，无需改一行代码就能精确求出**总权最大的生成树**（常用于求解“最大可靠性/最大带宽通信骨干网”！）。
>
> 更本质地问：**究竟哪些离散优化问题天生允许贪心算法精确制胜？** 在 [[do-ch09-s02-rado-edmonds-greedy-theorem|第 9.2 节：拟阵 Rado-Edmonds 定理]] 中我们将证明一个震撼人心的“当且仅当”大一统定理：**对任意正权重函数，贪心算法总能找到最优解 $\iff$ 可行解族构成一个拟阵（Matroid）！** 图中的无圈边集构成**图拟阵**（满足独立集交换公理），而 TSP 的哈密顿回路集合不满足交换公理——这就是贪心天堂与贪心地狱的精确数学边界！

---

## 5. 现实应用与计算建模：10 城市光纤/微电网骨干拓扑与 Python 实战

最小生成树在工业界的应用无处不在：
* **电信光纤网与区域微电网铺设**：在满足全城连通的前提下最小化土建与线缆投资；
* **单链层次聚类（Single-Linkage Clustering）**：把数据点当顶点、欧氏距离当边权，跑 Kruskal 并在最后剪掉最重的 $k - 1$ 条边，恰好得到使类间最小间距最大化的 $k$ 簇聚类！
* **度规 TSP 的 $2$-近似与 $3/2$-近似基石**：虽然 TSP 本身 NP-难，但最小生成树权值天然是 TSP 最优回路的下界，用 MST + 欧拉回路翻倍即可立刻给出度规 TSP 的 $2$-近似，结合最小权匹配更能推进到著名的 Christofides $3/2$-近似（[[do-ch12-s01-greedy-and-metric-tsp-christofides|第 12.1 节]]）！

### Python 实战：手写路径压缩并查集 Kruskal × NetworkX 交叉验证 × 边权取负与单链瓶颈对比

下面我们构建一个 **10 城市、20 条候选走廊的光纤/微电网加权拓扑图**，完成四项实证：
1. 从零手写带**路径压缩 + 按秩合并**的 `DisjointSetUnion` 与 `kruskal_mst`；
2. 与 `networkx.minimum_spanning_tree`（Kruskal 与 Prim 两种内核）交叉验证总造价；
3. 验证**边权取负**即得**最大生成树（MaxST）**；
4. 实测 **MST 路径 vs 原图最短路径的“单链瓶颈（Bottleneck）”惊人对比**——你会亲眼见证：虽然 MST 上从 `C0` 到 `C9` 的总造价和更长，但它的**最大单段瓶颈边权（$24$）**竟然自动达到全图所有可能路径的理论最低极限，远优于最短路的瓶颈（$38$）！

```python
import networkx as nx
import matplotlib.pyplot as plt

# =========================================================
# 1. 手写带“路径压缩 + 按秩合并”的并查集与 Kruskal 算法
# =========================================================
class DisjointSetUnion:
    def __init__(self, nodes):
        self.parent = {v: v for v in nodes}
        self.rank = {v: 0 for v in nodes}

    def find(self, x):
        # 路径压缩（Path Compression）
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False  # 已在同一连通分量，加边会成圈！
        # 按秩合并（Union by Rank）
        if self.rank[rx] < self.rank[ry]:
            rx, ry = ry, rx
        self.parent[ry] = rx
        if self.rank[rx] == self.rank[ry]:
            self.rank[rx] += 1
        return True

def kruskal_mst(nodes, weighted_edges):
    """手写 Kruskal 最小生成树算法：返回 (MST 边列表, 总权重)。"""
    dsu = DisjointSetUnion(nodes)
    mst_edges = []
    total_weight = 0.0
    for u, v, w in sorted(weighted_edges, key=lambda e: e[2]):
        if dsu.union(u, v):
            mst_edges.append((u, v, w))
            total_weight += w
            if len(mst_edges) == len(nodes) - 1:
                break
    return mst_edges, total_weight

# =========================================================
# 2. 构建 10 城市光纤/微电网加权拓扑图（边权单位：百万元）
# =========================================================
cities = {
    "C0": (0.0, 2.0), "C1": (1.5, 3.6), "C2": (1.8, 0.8),
    "C3": (3.4, 2.8), "C4": (3.7, 0.5), "C5": (5.2, 3.8),
    "C6": (5.4, 1.9), "C7": (6.8, 0.4), "C8": (7.3, 3.2),
    "C9": (8.8, 1.8),
}
# 20 条候选光缆/输电走廊 (u, v, 造价)
candidate_edges = [
    ("C0", "C1", 24), ("C0", "C2", 21), ("C0", "C3", 38),
    ("C1", "C2", 30), ("C1", "C3", 22), ("C1", "C5", 41),
    ("C2", "C3", 26), ("C2", "C4", 19), ("C3", "C4", 27),
    ("C3", "C5", 23), ("C3", "C6", 20), ("C4", "C6", 25),
    ("C4", "C7", 33), ("C5", "C6", 21), ("C5", "C8", 24),
    ("C6", "C7", 22), ("C6", "C8", 26), ("C6", "C9", 36),
    ("C7", "C9", 28), ("C8", "C9", 18),
]

G = nx.Graph()
for u, v, w in candidate_edges:
    G.add_edge(u, v, weight=w)

# 运行手写 Kruskal 并与 NetworkX（Kruskal & Prim）交叉验证
my_mst, my_cost = kruskal_mst(list(cities.keys()), candidate_edges)
nx_mst_k = nx.minimum_spanning_tree(G, algorithm="kruskal")
nx_mst_p = nx.minimum_spanning_tree(G, algorithm="prim")
nx_cost_k = sum(d["weight"] for _, _, d in nx_mst_k.edges(data=True))
nx_cost_p = sum(d["weight"] for _, _, d in nx_mst_p.edges(data=True))

print("=== 1. 10 城市骨干网最小生成树（MST）交叉验证 ===")
print(f"  手写并查集 Kruskal: 边数 = {len(my_mst)}, 总造价 = {my_cost:.1f} 百万元")
print(f"  NetworkX Kruskal : 边数 = {nx_mst_k.number_of_edges()}, 总造价 = {nx_cost_k:.1f} 百万元")
print(f"  NetworkX Prim    : 边数 = {nx_mst_p.number_of_edges()}, 总造价 = {nx_cost_p:.1f} 百万元")
print("  入选光缆走廊:", [(u, v, w) for u, v, w in my_mst])
assert my_cost == nx_cost_k == nx_cost_p

# =========================================================
# 3. 对比实验 A：边权取负 -> 最大生成树（MaxST）
# =========================================================
neg_edges = [(u, v, -w) for u, v, w in candidate_edges]
max_st_neg, neg_cost = kruskal_mst(list(cities.keys()), neg_edges)
max_st_cost = -neg_cost
nx_max_st = nx.maximum_spanning_tree(G, algorithm="kruskal")
nx_max_cost = sum(d["weight"] for _, _, d in nx_max_st.edges(data=True))
print("\n=== 2. 边权取负对比（最大生成树 MaxST） ===")
print(f"  手写 Kruskal(-w) 还原总权 = {max_st_cost:.1f},  NetworkX MaxST = {nx_max_cost:.1f}")
print(f"  相比 MST 多花成本 = {max_st_cost - my_cost:.1f} 百万元 (+{(max_st_cost/my_cost - 1)*100:.1f}%)")
assert max_st_cost == nx_max_cost

# =========================================================
# 4. 对比实验 B：单链瓶颈对比（MST 路径 vs 原图最短路）
# =========================================================
mst_graph = nx.Graph()
for u, v, w in my_mst:
    mst_graph.add_edge(u, v, weight=w)

src, dst = "C0", "C9"
mst_path = nx.shortest_path(mst_graph, src, dst)
mst_path_edges = [mst_graph[mst_path[i]][mst_path[i + 1]]["weight"] for i in range(len(mst_path) - 1)]
sp_path = nx.shortest_path(G, src, dst, weight="weight")
sp_path_edges = [G[sp_path[i]][sp_path[i + 1]]["weight"] for i in range(len(sp_path) - 1)]

all_bottlenecks = [
    max(G[p[i]][p[i + 1]]["weight"] for i in range(len(p) - 1))
    for p in nx.all_simple_paths(G, src, dst)
]
print(f"\n=== 3. {src} -> {dst} 路径总长 vs 单链瓶颈对比 ===")
print(f"  MST 唯一路径: {' -> '.join(mst_path)} | 总权 = {sum(mst_path_edges)}, 最大单链瓶颈 = {max(mst_path_edges)}")
print(f"  原图最短路径: {' -> '.join(sp_path)} | 总权 = {sum(sp_path_edges)}, 最大单链瓶颈 = {max(sp_path_edges)}")
print(f"  全图所有简单路径的最小可能瓶颈 = {min(all_bottlenecks)}  (MST 自动达到理论最优瓶颈!)")
assert max(mst_path_edges) == min(all_bottlenecks)

# =========================================================
# 5. 双屏可视化：最小生成树（左） vs 最大生成树（右）
# =========================================================
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
for ax, tree_edges, title, color in [
    (axes[0], my_mst, f"Minimum Spanning Tree (Cost = {my_cost:.0f})", "crimson"),
    (axes[1], [(u, v, -w) for u, v, w in max_st_neg],
     f"Maximum Spanning Tree via -w (Cost = {max_st_cost:.0f})", "royalblue"),
]:
    nx.draw_networkx_edges(G, cities, ax=ax, edge_color="lightgray", style="--", width=1.2)
    tree_edge_list = [(u, v) for u, v, _ in tree_edges]
    nx.draw_networkx_edges(G, cities, edgelist=tree_edge_list, ax=ax, edge_color=color, width=3.0)
    nx.draw_networkx_nodes(G, cities, ax=ax, node_color="darkslategray", node_size=520)
    nx.draw_networkx_labels(G, cities, ax=ax, font_color="white", font_size=8.5, font_weight="bold")
    edge_labels = {(u, v): str(int(w)) for u, v, w in candidate_edges}
    nx.draw_networkx_edge_labels(G, cities, edge_labels=edge_labels, ax=ax, font_size=7.5)
    ax.set_title(title)
    ax.axis("off")

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 1. 10 城市骨干网最小生成树（MST）交叉验证 ===
  手写并查集 Kruskal: 边数 = 9, 总造价 = 191.0 百万元
  NetworkX Kruskal : 边数 = 9, 总造价 = 191.0 百万元
  NetworkX Prim    : 边数 = 9, 总造价 = 191.0 百万元
  入选光缆走廊: [('C8', 'C9', 18), ('C2', 'C4', 19), ('C3', 'C6', 20), ('C0', 'C2', 21), ('C5', 'C6', 21), ('C1', 'C3', 22), ('C6', 'C7', 22), ('C0', 'C1', 24), ('C5', 'C8', 24)]

=== 2. 边权取负对比（最大生成树 MaxST） ===
  手写 Kruskal(-w) 还原总权 = 285.0,  NetworkX MaxST = 285.0
  相比 MST 多花成本 = 94.0 百万元 (+49.2%)

=== 3. C0 -> C9 路径总长 vs 单链瓶颈对比 ===
  MST 唯一路径: C0 -> C1 -> C3 -> C6 -> C5 -> C8 -> C9 | 总权 = 129, 最大单链瓶颈 = 24
  原图最短路径: C0 -> C3 -> C6 -> C9 | 总权 = 94, 最大单链瓶颈 = 38
  全图所有简单路径的最小可能瓶颈 = 24  (MST 自动达到理论最优瓶颈!)
```

> [!warning] 千万别把“最小生成树（MST）”和“最短路树（SPT）”混为一谈！
> 看上面的第 3 组实测数据，一目了然：
> * **MST 追求全网总造价最小**（省的是建设总投资 $191$ 百万元），顺带附赠“任意两点间最大单段瓶颈最小（$24$）”的极小极大性质；
> * **最短路追求两点间通行总耗最小**（`C0 -> C3 -> C6 -> C9` 只需 $94$，比 MST 路径 $129$ 省了 $35$，但需要跨过造价高达 $38$ 的超重走廊！）。
>
> 两者目标完全不同——这也是为什么下一节我们需要专门学习**最短路算法家族**！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（重复边权与多解现象）** 构造一个 $4$ 顶点、$5$ 条边的加权连通图，使它恰好有 **$3$ 棵互不相同但总权相等的最小生成树**；然后只需改动其中一条边的权重（减 $1$），使 MST 变为唯一。
2. **（MST vs 最短路树 SPT 的单调平移检验）** 构造一个只有 $3$ 个顶点 $\{s, a, b\}$ 的三角形加权图，使从 $s$ 出发的**最短路树**（边权和最小的路径树）与**最小生成树**不同；接着给图中每条边的权重统一加上 $+10$，观察 MST 和最短路树谁变了、谁纹丝不动？
   > [!tip]- 思路提示
   > 取 $w(s,a)=2, w(s,b)=2, w(a,b)=1$！MST 选 $(a,b)$ 与 $(s,a)$（总权 $3$），但从 $s$ 到 $b$ 的最短路直接走 $(s,b)$（长 $2 < 2+1=3$），故 SPT 是 $\{(s,a), (s,b)\}$！如果所有边都加 $+10$，变成 $12, 12, 11$，MST 仍是原样，而若取更不对称的 $4$ 点图（一条直达边权 $5$ vs 两条串行边各权 $3$），统一加 $+10$ 会让串行边从 $6$ 暴涨到 $26$，逼使最短路倒向直达边（$15$）！

### B. 严格证明

3. **（最小瓶颈生成树定理 / Minimum Bottleneck Spanning Tree）** 称一棵生成树 $T$ 的**瓶颈（Bottleneck）**为它所有边中的最大权 $\max_{e \in T} w(e)$。
   * (a) 利用**圈性质**或**割性质**严格证明：任意一棵最小生成树 $T^*$ 必定同时使瓶颈达到所有生成树中的最小值（并且对任意两点 $u, v$，$T^*$ 上唯一的 $u$-$v$ 路径使沿途最大单边权重达到全图最小！）；
   * (b) 举一个 $4$ 顶点的反例说明逆命题不成立：最小瓶颈生成树未必是最小生成树！
4. **（边权互异则 MST 唯一）** 严格证明：若连通带权图 $G = (V, E, w)$ 的所有边权两两互不相等，则 $G$ 的最小生成树唯一。
   > [!tip]- 思路提示
   > 直接对任意两棵不同的生成树 $T_1 \neq T_2$ 挑出对称差 $T_1 \triangle T_2$ 中权重**最小**的那条边 $e^*$（不妨设 $e^* \in T_1 \setminus T_2$），把 $e^*$ 加入 $T_2$ 形成唯一圈 $C$，说明 $C$ 上必存在另一条在 $T_2 \setminus T_1$ 中的边 $f$，由 $e^*$ 的最小性必有 $w(e^*) < w(f)$，交换即得比 $T_2$ 更轻的树！
5. **（Kruskal 1956 反向删边算法 / Reverse-Delete Algorithm）** 与 Kruskal 从小到大加边相反，考虑“**反向删边法**”：把所有边按权重**从大到小**排序，依次检查每条边 $e$——只要删掉 $e$ 后图依然连通，就永久删除 $e$。请直接利用定理 1.2.2 的**圈性质**，证明算法结束时剩下的必是一棵最小生成树！

### C. Python 建模实验

6. **手写二叉堆版 Prim 算法与稀疏/稠密图性能基准测试**：
   利用 Python 标准库 `heapq` 手写 Prim 算法 `prim_mst(nodes, weighted_edges)`，在随机连通图（固定 $n = 300$，分别测试稀疏图 $m \approx 900$ 与稠密图 $m \approx 20{,}000$）上与本节的并查集 `kruskal_mst` 交叉验证总权重完全一致，并用 `time.perf_counter()` 对比两者的耗时差异，结合时间复杂度 $O(|E|\log|V|)$ 与 $O(|E|\log|E|)$ 解释实验现象！

---

## 下节预告

最小生成树把整张网以最低总造价连成一体，但它并不关心“从北京到上海怎么走最快”。下一节 [[do-ch01-s03-shortest-paths-and-dynamic-programming|第 1.3 节：最短路全景与动态规划——从导航路由到外汇无风险套利]] 将把目光转向**有向带权图与最短路径**：你将看到 Edsger Dijkstra 如何在阿姆斯特丹咖啡馆花 20 分钟想出举世闻名的最短路算法、为什么仅仅**一条负权边**就能让 Dijkstra 彻底翻车，以及 Bellman-Ford 的动态规划思想如何用 $-\ln$ 魔法，在毫秒内揪出隐藏在全球外汇市场里的**跨币种无风险套利闭环**！
