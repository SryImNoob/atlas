---
title: "2.3 最小费用流与网络单纯形"
book: discrete-optimization
part: "Part I"
chapter: "02"
section: "03"
type: section
mastery: todo
aliases:
  - "Minimum-Cost Flow"
  - "Min-Cost Flow"
  - "Network Simplex"
  - "Successive Shortest Path"
  - "Johnson Potential Reweighting"
  - "Reduced Cost"
  - "最小费用流"
  - "连续最短路"
  - "节点势能"
  - "约化费用"
  - "网络单纯形法"
prerequisites:
  - "[[do-ch01-s02-graphs-trees-and-minimum-spanning-trees]]"
  - "[[do-ch01-s03-shortest-paths-and-dynamic-programming]]"
  - "[[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson]]"
  - "[[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff]]"
  - "[[co-ch04-s02-strong-duality-theorem]]"
bridges:
  - "[[do-ch03-s02-weighted-matching-and-hungarian-algorithm]]"
  - "[[do-ch05-s02-total-unimodularity-and-hoffman-kruskal]]"
  - "[[co-ch02-s02-extreme-points-vertices-and-bfs]]"
  - "[[co-ch03-s01-simplex-geometry-and-reduced-costs]]"
tags:
  - math/discrete-optimization
  - math/network-flows
  - math/min-cost-flow
  - math/network-simplex
  - math/duality
updated: 2026-12-12
---

# 第 2 章 第 3 节：最小费用流与网络单纯形——网络优化的大一统模型与树基几何（Minimum-Cost Flow and Network Simplex）

> [!quote] Ravindra K. Ahuja, Thomas L. Magnanti & James B. Orlin（1993，《Network Flows: Theory, Algorithms, and Applications》）
> “在所有网络流模型之中，最小费用流占据着无可争议的中心王座——最短路是它的特例，最大流是它的特例，运输与指派问题也是它的特例。更迷人的是，它架起了纯图论算法与线性规划单纯形对偶之间最严丝合缝的桥梁。”

---

## 1. 历史与现实引子：从诺贝尔奖运输规划到“零除法”生成树单纯形

在前两节里，最大流回答了“最多能运多少货”，却对运费一概不管；而第 1.3 节的最短路只管“单件货物怎么走最便宜”，却不管道路拥堵容量上限。现实工业系统的痛点，永远是两者的结合体：**既要满足所有工厂的产出与客户的订单，又不能撑爆任何一段管道的运力，还要把全网总运费压到最低！**

### 四座塑造现代运筹学的里程碑

1. **1939–1941 · Kantorovich 与 Hitchcock 的运输问题雏形**：
   苏联数学家 **Leonid Kantorovich**（1939 年为胶合板与铁路货运建立最优调拨模型，借此荣膺 1975 年诺贝尔经济学奖）与 MIT 数学家 **Frank Lauren Hitchcock**（1941 年提出经典运输问题 Transportation Problem）率先写下了最小费用流的数学骨架。
2. **1951 · George Dantzig 的网络单纯形惊艳顿悟**：
   发明一般线性规划单纯形法（[[co-ch03-s01-simplex-geometry-and-reduced-costs|《连续优化》第 3.1 节]]）的 **George Dantzig** 把单纯形法应用到运输与网络流问题时，突然发现了线性代数史上最美妙的几何巧合之一：**关联矩阵的每一个可逆线性基，在图上竟然都是一棵生成树！** 换基无需任何矩阵求逆或浮点除法，沿着“生成树 + 进基弧”构成的唯一基本圈做一遍加减法即可——**网络单纯形法（Network Simplex）**由此比通用 LP 单纯形法快出一两个数量级，至今仍是工业求解器（如 LEMON、HiGHS、Gurobi 网络模块）的王牌引擎！
3. **1961–1967 · Busacker-Gowen 连续最短路与 Klein 负圈消去定理**：
   **Busacker & Gowen**（1961）提出逐次沿着残量网络最便宜的路径增广（连续最短路算法）；**Morton Klein**（1967）则给出了极其优雅的充要刻画：**一个可行流总费用最低，当且仅当它的残量网络里彻底找不到任何“总费用为负的圈”！**
4. **1972–1977 · Edmonds-Karp 与 Donald Johnson 的势能重赋权神技**：
   残量网络里的反向退流弧带有**负费用 $-c_{uv}$**，导致直接用 Dijkstra 会像 [[do-ch01-s03-shortest-paths-and-dynamic-programming|第 1.3 节]] 那样当场翻车。**Edmonds & Karp**（1972）与 **Donald Johnson**（1977）引入了与 LP 对偶变量完全等价的**节点势能（Node Potentials） $\pi_v$**——给每条弧加上势能差 $\pi_u - \pi_v$ 后，所有残量弧的约化费用瞬间神奇地**全部非负**，从此全程欢快地跑极速 Dijkstra！

---

## 2. 背景补给站：供需向量、图关联矩阵与残量负费用约定

> [!info]- 背景补给（最小费用流核心记号与跨书前置）：本节用到的 4 个关键地基
> 1. **供需平衡向量 $b \in \mathbb{R}^V$**：
>    给定有向图 $G = (V, A)$，每条弧 $e = (u, v) \in A$ 有容量上限 $u_{uv} \in \mathbb{R}_{\ge 0} \cup \{+\infty\}$ 与单位运费 $c_{uv} \in \mathbb{R}$。每个顶点 $v \in V$ 赋一个净供应量 $b_v \in \mathbb{R}$：
>    * $b_v > 0$：**供应源（Supply Node，如工厂）**，净流出必须等于 $b_v$；
>    * $b_v < 0$：**需求汇（Demand Node，如客户）**，净流入必须等于 $d_v := -b_v > 0$；
>    * $b_v = 0$：**中转站（Transshipment Node，如枢纽仓）**，进出平衡。
>    * *可行必要条件*：全网总供应必须等于总需求，即 $\sum_{v \in V} b_v = 0$。
> 2. **节点-弧关联矩阵（Node-Arc Incidence Matrix）$B$**：
>    在 [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff|《线性代数》第 3.4 节]] 中我们定义了有向图的 $|V| \times |A|$ 关联矩阵 $B$：对每条弧 $e = (u, v)$，其对应列在行 $u$ 取 $+1$、在行 $v$ 取 $-1$、其余全为 $0$。于是全部顶点的供需守恒方程合并为极其紧凑的矩阵方程 $B f = b$（或等价写成“净流入 = 需求”：$-B f = d$，其中 $d = -b$）。
> 3. **带费用的残量网络 $G_f$**：
>    对可行流 $f$ 与每条原弧 $e = (u, v) \in A$：
>    * 若 $f_{uv} < u_{uv}$，正向残量弧 $(u, v) \in A_f$，残量容量 $u_f(u, v) = u_{uv} - f_{uv}$，**单位费用 $+c_{uv}$**；
>    * 若 $f_{uv} > 0$，反向退流弧 $(v, u) \in A_f$，残量容量 $u_f(v, u) = f_{uv}$，**单位费用 $-c_{uv}$**！
>    * *直觉秒懂*：把已经发在 $(u, v)$ 上的 $1$ 吨货物“退货取消”，物流公司当然会把刚才收的 $c_{uv}$ 元运费原数退还给你——所以退流弧的费用必然是 **$-c_{uv}$**！
> 4. **跨书接口**：
>    本节将直接对接 [[co-ch04-s02-strong-duality-theorem|LP 强对偶与互补松弛]]、[[co-ch02-s02-extreme-points-vertices-and-bfs|基本可行解 BFS]] 以及 [[do-ch05-s02-total-unimodularity-and-hoffman-kruskal|全幺模性]]——网络单纯形法正是把抽象线性代数翻译成纯图论动作的巅峰范例！

---

## 3. 直觉与核心定义：大一统归约表、节点势能与影子价格

### 3.1 最小费用流（MCF）标准模型与大一统归约表

> [!abstract] 定义 2.3.1（最小费用流问题 / Minimum-Cost Flow Problem, MCF）
> 给定网络 $N = (V, A, u, c, b)$（满足 $\sum_{v \in V} b_v = 0$），求解如下线性规划：
>
> $$
> \begin{aligned}
> \min_{f \in \mathbb{R}^A} \quad & \sum_{(u, v) \in A} c_{uv} f_{uv} \\
> \text{s.t.} \quad & \sum_{v : (u, v) \in A} f_{uv} - \sum_{v : (v, u) \in A} f_{vu} = b_u, & \forall u \in V, \\
> & 0 \le f_{uv} \le u_{uv}, & \forall (u, v) \in A.
> \end{aligned}
> $$

之所以称最小费用流为网络优化的“万王之王”，只需看下面这张**大一统归约表**——第 1–3 章的五大核心问题全都只需微调参数 $(b, u, c)$ 即可秒变 MCF 的特例：

| 经典网络问题 | 供需向量 $b_v$ 设置 | 容量上限 $u_{uv}$ | 单位费用 $c_{uv}$ | 备注与跨节链接 |
| :--- | :--- | :--- | :--- | :--- |
| **单源最短路** | $b_s = +1,\; b_t = -1$，其余 $0$ | $+\infty$（无上限） | 边权 $w_{uv}$ | [[do-ch01-s03-shortest-paths-and-dynamic-programming\|第 1.3 节]] |
| **最大流** | 全部 $b_v = 0$（纯循环流） | 原边容量 $c_e$；加回弧 $u_{ts} = +\infty$ | 原边 $0$；回弧 $c_{ts} = -1$ | [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson\|第 2.1 节]] |
| **运输问题** | 工厂 $b_i = +s_i$，客户 $b_j = -d_j$ | 航线运力 $u_{ij}$ 或 $+\infty$ | 单价运费 $c_{ij}$ | 二分图结构，Hitchcock (1941) |
| **带权指派问题** | 左侧 $b_i = +1$，右侧 $b_j = -1$ | 全部 $u_{ij} = 1$ | 匹配代价 $c_{ij}$ | [[do-ch03-s02-weighted-matching-and-hungarian-algorithm\|第 3.2 节匈牙利算法]] |
| **带下界循环流** | 消除下界 $l_e$ 后转为净供需 $\Delta_l(v)$ | 剩余容量 $u_e - l_e$ | 原费用 $c_e$ | [[do-ch02-s04-flow-modeling-magic\|第 2.4 节航空排班]] |

### 3.2 节点势能 $\pi_v$ 与约化费用 $c^\pi_{uv}$：直通 LP 对偶影子价格！

为了看懂“最小费用流的对偶到底是什么”，我们把流量守恒改写成等价的**需求视角**（令 $d_u := -b_u$，于是 $\text{流入}_u - \text{流出}_u = d_u$），给每个顶点 $u$ 的需求守恒方程配上一个拉格朗日对偶乘子 $\pi_u \in \mathbb{R}$，给每条弧的上界 $f_{uv} \le u_{uv}$ 配上非负拥堵费乘子 $\alpha_{uv} \ge 0$。写出拉格朗日函数：

$$
\mathcal{L}(f, \pi, \alpha) = \sum_{(u, v) \in A} c_{uv} f_{uv} + \sum_{u \in V} \pi_u \Bigl(d_u - \sum_{v:(v,u)\in A} f_{vu} + \sum_{v:(u,v)\in A} f_{uv}\Bigr) + \sum_{(u, v) \in A} \alpha_{uv} (f_{uv} - u_{uv}).
$$

整理出每个弧变量 $f_{uv}$ 的合并系数，一个闪耀着经济学与物理双重光芒的核心量跃然纸上！

> [!abstract] 定义 2.3.2（节点势能与约化费用 / Node Potentials & Reduced Costs）
> 给定任意实值函数 $\pi: V \to \mathbb{R}$（称为**节点势能 Node Potential**），对网络（及其残量网络）中的任意有向弧 $(u, v)$，定义其**约化费用（Reduced Cost）**为
>
> $$
> c^\pi_{uv} := c_{uv} + \pi_u - \pi_v.
> $$

代入上面的拉格朗日函数，立刻得到 MCF 的完整 **LP 对偶问题**：

$$
\max_{\pi \in \mathbb{R}^V,\; \alpha \ge 0} \; \sum_{u \in V} d_u \pi_u - \sum_{(u, v) \in A} u_{uv} \alpha_{uv} \qquad \text{s.t.} \qquad c^\pi_{uv} + \alpha_{uv} \ge 0 \quad \forall (u, v) \in A.
$$

> [!tip] 秒懂经济学直觉：为什么 $\pi_v$ 就是“城市 $v$ 的本地现货影子价格”？
> 把 $\pi_v$ 想象成**在节点 $v$ 交付 $1$ 吨货物时的边际现货市场价**（因为 $\frac{\partial \text{OPT}}{\partial d_v} = \pi_v$！）：
> * 你从城市 $u$ 按当地市价 $\pi_u$ 买进 $1$ 吨货，花运费 $c_{uv}$ 运到城市 $v$，按当地市价 $\pi_v$ 卖出——你的**净成本（亏损额）**恰好就是 $c^\pi_{uv} = c_{uv} + \pi_u - \pi_v$！
> * 在全局最优市场均衡下，每条航线必然精准服从**无套利互补松弛三态律**：
>   1. **亏损航线（$c^\pi_{uv} > 0 \iff \pi_v < \pi_u + c_{uv}$）**：运过去还赔钱，最优调度必完全弃用（**$f_{uv} = 0$**）；
>   2. **暴利瓶颈航线（$c^\pi_{uv} < 0 \iff \pi_v > \pi_u + c_{uv}$）**：运一吨净赚 $-c^\pi_{uv} = \alpha_{uv} > 0$ 的拥堵租金，最优调度必把它**塞满到运力上限（$f_{uv} = u_{uv}$）**！
>   3. **边际平衡航线（$0 < f_{uv} < u_{uv}$）**：既没空着也没塞满，说明市场完全出清零超额利润，必有 **$c^\pi_{uv} = 0 \iff \pi_v = \pi_u + c_{uv}$**！
> * **奇迹般的残量统一形式**：对反向退流弧 $(v, u)$（原费用 $-c_{uv}$），它的约化费用恰好是 $c^\pi_{vu} = -c_{uv} + \pi_v - \pi_u = -c^\pi_{uv}$！
>   * 若 $f_{uv} < u_{uv}$，正向弧 $(u, v) \in A_f$，三态律要求 $c^\pi_{uv} \ge 0$；
>   * 若 $f_{uv} > 0$，反向弧 $(v, u) \in A_f$，三态律要求 $c^\pi_{uv} \le 0 \iff c^\pi_{vu} \ge 0$！
>   **三种状态竟然瞬间塌缩成一句惊天动地的话：残量网络 $G_f$ 里每一条弧的约化费用全部非负（$\forall (x, y) \in A_f,\; c^\pi_{xy} \ge 0$）！**

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 最小费用流最优性大一统充要定理（负圈 $\iff$ 势能互补松弛）

> [!abstract] 定理 2.3.1（最小费用流最优性充要定理 / Negative-Cycle & Potential Optimality Theorem）
> 设 $f$ 是最小费用流网络 $N = (V, A, u, c, b)$ 中的一个可行流，则以下三个命题等价：
> 1. **（全局最优）** $f$ 是最小费用流；
> 2. **（负费用圈条件，Klein 1967）** 残量网络 $G_f$ 中**不存在任何总费用严格小于 $0$ 的有向圈**；
> 3. **（势能互补松弛条件）** 存在节点势能 $\pi: V \to \mathbb{R}$，使得残量网络 $G_f$ 中的**所有弧**均满足非负约化费用：
>
> $$
> c^\pi_{xy} = c_{xy} + \pi_x - \pi_y \ge 0, \qquad \forall (x, y) \in A_f.
> $$
>
> （等价于原图全部弧满足互补松弛三态律：$c^\pi_{uv} > 0 \Rightarrow f_{uv} = 0$，$c^\pi_{uv} < 0 \Rightarrow f_{uv} = u_{uv}$，$0 < f_{uv} < u_{uv} \Rightarrow c^\pi_{uv} = 0$。）

> [!tip] 草稿思维（Scratchwork：三环闭环的绝妙武器——Bellman-Ford 与流分解引理！）
> * **$(1) \Rightarrow (2)$**：如果残量网络里有负费用圈 $W$，顺着这个圈绕一圈推一点流 $\Delta > 0$，每个点的进出总量**分毫不差依然守恒**，但总运费白白砍掉 $\Delta \cdot |c(W)|$！这不就把 $f$ 打脸了吗？
> * **$(2) \Rightarrow (3)$**：残量图 $G_f$ 里没有负权圈？别忘了 [[do-ch01-s03-shortest-paths-and-dynamic-programming|第 1.3 节]] 的 **Bellman-Ford 算法（定理 1.3.3）**！只要加一个超级源点 `SRC` 以 $0$ 权连向所有顶点，跑一遍最短路，直接令 $\pi_v := \delta_{G_f}(\text{SRC}, v)$！由最短路三角不等式 $\pi_y \le \pi_x + c_{xy}$，移项一秒变出 $c_{xy} + \pi_x - \pi_y \ge 0$！
> * **$(3) \Rightarrow (1)$**：为什么任何其他可行流 $f'$ 的费用都绝不可能低于 $f$？盯住两者的差值 $g := f' - f$！因为 $f'$ 和 $f$ 满足完全相同的供需 $B f' = B f = b$，所以差值满足 $B g = 0$——**$g$ 是一个每个点都进出平衡的纯循环流**，而且它的每一股流都合法地走在 $G_f$ 的残量弧上！任何纯循环流都可以像拆毛线团一样，分解成有限个带正权重的**有向简单圈之和**！而在任意一个圈 $C$ 上，绕圈一累加约化费用，每个点的势能 $\pi_v$ 一进一出**全消光了**，所以圈的原始总费用精确等于约化总费用 $c(C) = c^\pi(C) \ge 0$！所有圈费用都 $\ge 0$，加起来自然 $c^\top f' - c^\top f \ge 0$！

> [!example]- 正式证明（点击展开自测）
> 我们先证一个极有用的基础引理，再完成三环等价证明。
>
> **辅助引理（循环流分解引理 / Circulation Decomposition Lemma）**：设 $g: A_f \to \mathbb{R}_{\ge 0}$ 是有向图 $G_f = (V, A_f)$ 上的非负纯循环流（即对一切 $v \in V$ 满足净流出等于净流入），则存在有限条有向简单圈 $C_1, \dots, C_k$ 及正实数 $\alpha_1, \dots, \alpha_k > 0$，使得 $g = \sum_{i=1}^k \alpha_i \mathbf{1}_{C_i}$（其中 $\mathbf{1}_{C_i}$ 为圈 $C_i$ 的弧示性向量）。
> *引理证明*：对 $g$ 的支撑弧数 $m(g) := |\{a \in A_f : g(a) > 0\}|$ 施数学归纳法。若 $m(g) = 0$ 则取空和。若 $m(g) > 0$，任取一条正流弧 $(v_0, v_1)$；由于每个顶点出流和等于入流和，凡有正入流者必有正出流，故可无限沿正流弧前进 $(v_0, v_1, v_2, \dots)$。由抽屉原理（顶点有限）必首次重复访问某顶点，截取首尾之间的闭环得一条正流有向简单圈 $C$。令 $\alpha := \min_{a \in C} g(a) > 0$，令 $g' := g - \alpha \mathbf{1}_C$。则 $g'$ 仍为非负纯循环流，且至少消除了 $C$ 上那条瓶颈弧，故 $m(g') \le m(g) - 1$，归纳即得分解！
>
> 现在证明定理 2.3.1 的三环等价：
> * **$(1) \Rightarrow (2)$**：反证。若 $G_f$ 含总费用 $c(W) = \sum_{a \in W} c_a < 0$ 的有向简单圈 $W$，令 $\Delta := \min_{a \in W} u_f(a) > 0$。沿 $W$ 推送 $\Delta$ 单位流（正向弧加 $\Delta$，反向弧减 $\Delta$）得新流 $f'$。圈上每个顶点一进一出净流量变化为 $0$，且容量限制均被满足，故 $f'$ 可行，而总费用
>
> $$
> c^\top f' = c^\top f + \Delta \cdot c(W) < c^\top f,
> $$
>
>   与 $f$ 的最优性矛盾！
> * **$(2) \Rightarrow (3)$**：在无负权圈的残量网络 $G_f$ 中增设虚拟超级源点 `SRC`，向每个 $v \in V$ 连一条费用为 $0$ 的有向弧。因 `SRC` 无入弧，新图仍无负权圈且每个顶点均从 `SRC` 可达。令 $\pi_v := \delta_{G_f}(\text{SRC}, v) \in \mathbb{R}$ 为从 `SRC` 到 $v$ 的最短路距离（可由 [[do-ch01-s03-shortest-paths-and-dynamic-programming|定理 1.3.3]] 计算）。对任意残量弧 $(x, y) \in A_f$，由最短路三角不等式（定理 1.3.1）有 $\pi_y \le \pi_x + c_{xy}$，移项立得
>
> $$
> c^\pi_{xy} = c_{xy} + \pi_x - \pi_y \ge 0.
> $$
>
> * **$(3) \Rightarrow (1)$**：任取另一可行流 $f'$。在残量网络 $G_f$ 上构造差值循环流 $g: A_f \to \mathbb{R}_{\ge 0}$：对每条原弧 $e = (u, v) \in A$，若 $f'_{uv} > f_{uv}$，令正向残量弧 $(u, v)$ 上流量为 $g(u, v) := f'_{uv} - f_{uv} \le u_{uv} - f_{uv} = u_f(u, v)$；若 $f'_{uv} < f_{uv}$，令反向退流弧 $(v, u)$ 上流量为 $g(v, u) := f_{uv} - f'_{uv} \le f_{uv} = u_f(v, u)$。易验对每个顶点 $v \in V$，$g$ 的净流出等于 $(f' - f)$ 的净流出 $= b_v - b_v = 0$，故 $g$ 是 $G_f$ 上的非负纯循环流，且
>
> $$
> c^\top f' - c^\top f = \sum_{a \in A_f} c_a \, g(a).
> $$
>
>   由循环流分解引理，$g = \sum_{i=1}^k \alpha_i \mathbf{1}_{C_i}$（$\alpha_i > 0$）。对任意有向圈 $C = (v_0, v_1, \dots, v_r = v_0)$，沿圈累加势能差发生伸缩抵消：
>
> $$
> c(C) = \sum_{j=0}^{r-1} c_{v_j v_{j+1}} = \sum_{j=0}^{r-1} \bigl(c_{v_j v_{j+1}} + \pi_{v_j} - \pi_{v_{j+1}}\bigr) = \sum_{j=0}^{r-1} c^\pi_{v_j v_{j+1}} \ge 0.
> $$
>
>   因此 $c^\top f' - c^\top f = \sum_{i=1}^k \alpha_i c(C_i) \ge 0$，即 $c^\top f \le c^\top f'$，故 $f$ 必为全局最小费用流！ $\blacksquare$

---

### 4.2 连续最短路算法（SSP）与 Johnson 势能重赋权定理

有了定理 2.3.1，求最小费用流立刻浮现出两条大道：
1. **原始法（消负圈法）**：先跑最大流找到任意一个可行流，再反复用 Bellman-Ford 找残量图里的负费用圈并沿圈推流消掉（每次压低总费用）；
2. **对偶法（连续最短路算法 / Successive Shortest Path, SSP）**：一开始从零流出发（满足无负圈，但不满足供需平衡），增设超级源点 `SS` 连向所有供应点（容量 $b_u$、费用 $0$）、所有需求点连向超级汇点 `TT`（容量 $-b_u$、费用 $0$），**每次沿着当前残量网络中从 `SS` 到 `TT` 的最便宜路径增广**，直到全部供应送达需求！

为了避免每一步增广都慢吞吞地跑 $O(|V||E|)$ 的 Bellman-Ford，我们祭出 **Johnson 势能重赋权**，让每一步增广都运行飞快的 **$O(|E|\log|V|)$ Dijkstra 算法**！

> [!abstract] 定理 2.3.2（SSP + Johnson 势能重赋权正确性定理）
> 设当前流 $f$ 与势能 $\pi$ 满足非负约化费用不变式：$\forall (x, y) \in A_f,\; c^\pi_{xy} \ge 0$。在非负权图 $(V, A_f, c^\pi)$ 上用 **Dijkstra 算法** 计算从源点 $s$ 到各顶点的最短路距离 $d[v]$（设 $t$ 从 $s$ 可达），取一条从 $s$ 到 $t$ 的最短增广路 $P$，执行两步更新：
> 1. **势能更新**：对所有从 $s$ 可达的顶点 $v$，令 $\pi'_v := \pi_v + d[v]$（不可达点保持不变或取充分大值）；
> 2. **流量增广**：沿路径 $P$ 推送瓶颈流量 $\Delta \in (0, \min_{a \in P} u_f(a)]$ 得新流 $f'$。
>
> 则在新残量网络 $G_{f'}$ 中（至少在 $s$ 的可达分量上），**所有残量弧（包括原有留存弧与本次新产生的反向退流弧！）依然 100% 满足非负约化费用不变式**：
>
> $$
> c^{\pi'}_{xy} = c_{xy} + \pi'_x - \pi'_y \ge 0, \qquad \forall (x, y) \in A_{f'}.
> $$
>
> 由此归纳：只要初始无负圈（非负费用网络直接取 $\pi \equiv 0$；含负费用边时仅在开头跑一次 Bellman-Ford 赋初值 $\pi$），SSP 全程均可用 Dijkstra 安全推进，且当总流量达到总供应时，所停在的流 $f^*$ 与势能 $\pi^*$ 必满足定理 2.3.1（3），从而是**全局精确最小费用流**（且若容量与供需均为整数，必产出**整数最小费用流**！）！

> [!tip] 草稿思维（Scratchwork：两行代数看透为什么新反向弧的约化费用恰好归零！）
> 为什么要更新成 $\pi'_v = \pi_v + d[v]$？
> * 对 $G_f$ 里本来就有的任意弧 $(x, y)$：由 Dijkstra 算出的最短路满足三角不等式 $d[y] \le d[x] + c^\pi_{xy}$！把 $c^\pi_{xy} = c_{xy} + \pi_x - \pi_y$ 展开移项，**立刻得到 $c_{xy} + (\pi_x + d[x]) - (\pi_y + d[y]) \ge 0$**，也就是 $c^{\pi'}_{xy} \ge 0$！
> * 那增广之后冒出来的**新反向退流弧 $(y, x)$** 怎么办？它能冒出来，是因为正向弧 $(x, y)$ 刚刚躺在了**最短路径 $P$** 上！在最短路径上，三角不等式是**紧绷取等号**的：$d[y] = d[x] + c^\pi_{xy}$！所以正向弧的新约化费用 $c^{\pi'}_{xy} = \mathbf{0}$！
> * 既然正向弧新约化费用恰好是 $0$，它的反向退流弧新约化费用就是 **$-0 = 0 \ge 0$**！正反两面同时非负，滴水不漏！

> [!example]- 正式证明（点击展开自测）
> 在当前步中，因对一切 $(x, y) \in A_f$ 有 $c^\pi_{xy} \ge 0$，由 [[do-ch01-s03-shortest-paths-and-dynamic-programming|定理 1.3.2]]，Dijkstra 精确计算出每个从 $s$ 可达顶点 $v$ 的约化最短距离 $d[v] = \delta_{c^\pi}(s, v) < +\infty$。将可达集记作 $R := \{v : d[v] < +\infty\}$。
>
> 考察增广后新残量网络 $G_{f'}$ 中任意一条弧 $(x, y) \in A_{f'}$（其中 $x, y \in R$；注：若 $x \in R, y \notin R$ 则 $(x, y)$ 不可能在 $A_f$ 中也不可能是 $P$ 的反向弧，因为 $P \subseteq R$；若 $x \notin R, y \in R$，令不可达点 $\pi'_x$ 保持或延拓，实际所有 $s \to t$ 后续路径都不会由 $R$ 走到 $V \setminus R$ 再返回，严格起见只需令 $d[v]$ 对不可达点取 $\max_{w \in R} d[w]$ 之外——事实上更简洁的工业处理是让初始网络中所有点均从超级源点 `SS` 以有限或大代价可达，或直接注意到若 $x \notin R, y \in R$，则 $d[x] = +\infty$ 意味着若把不可达点势能统一设为 $\pi_x + M$（$M$ 充分大），$c^{\pi'}_{xy} = c^\pi_{xy} + M - d[y] \ge 0$ 自动成立！下面只需检验两端均在 $R$ 中的弧）：
>
> 1. **情形一：$(x, y)$ 原本就在 $A_f$ 中**。由最短路三角不等式 $d[y] \le d[x] + c^\pi_{xy}$，直接代入 $\pi' = \pi + d$：
>
> $$
> c^{\pi'}_{xy} = c_{xy} + (\pi_x + d[x]) - (\pi_y + d[y]) = \bigl(c_{xy} + \pi_x - \pi_y\bigr) + d[x] - d[y] = c^\pi_{xy} + d[x] - d[y] \ge 0.
> $$
>
> 2. **情形二：$(x, y) \notin A_f$，它是沿路径 $P$ 增广新产生的反向退流弧**。这意味着 $(y, x)$ 必在最短路 $P$ 上！由最短路最优子结构，沿 $P$ 的每条弧均紧满足 $d[x] = d[y] + c^\pi_{yx}$。因此先算正向弧 $(y, x)$ 的新约化费用：
>
> $$
> c^{\pi'}_{yx} = c^\pi_{yx} + d[y] - d[x] = 0.
> $$
>
>    因为反向退流弧费用满足 $c_{xy} = -c_{yx}$，所以新反向弧的约化费用为
>
> $$
> c^{\pi'}_{xy} = -c_{yx} + \pi'_x - \pi'_y = -c^{\pi'}_{yx} = 0 \ge 0.
> $$
>
> 此外，任何路径 $P$ 的约化总长与真实总长仅相差首尾常数 $c^\pi(P) = c(P) + \pi_s - \pi_t$，故在 $c^\pi$ 下最短的 $s \to t$ 路径恰好也是原费用 $c$ 下最便宜的增广路！当全部总供应 $F = \sum_{b_u > 0} b_u$ 输送完毕时，$f^*$ 满足所有供需平衡且 $G_{f^*}$ 保持全弧 $c^{\pi^*}_{xy} \ge 0$，由定理 2.3.1 即证 $f^*$ 为全局最小费用流。若每次推进正整数瓶颈（整数容量与供需），至多运行 $F$ 次 Dijkstra，时间复杂度 $O(F \cdot |E|\log|V|)$！ $\blacksquare$

*(注：若 $F$ 巨大，只需结合容量缩放 Capacity Scaling 或成本缩放 Cost Scaling，即可把复杂度从伪多项式 $O(F |E| \log |V|)$ 升级为弱多项式 $O(|E|\log U \cdot (|E| + |V|\log |V|))$，乃至 Orlin 强多项式 $O(|E|\log|V|(|E|+|V|\log|V|))$！)*

---

### 4.3 网络单纯形法（Network Simplex）：生成树 $\leftrightarrow$ 基本可行解的几何奇迹

尽管 SSP 在中小流量网络上无比简洁，工业界求解百万条弧的大规模最小费用流（如全球航运、跨洲电网）时，真正称霸速度榜的王者往往是 **网络单纯形法（Network Simplex Method）**！它的数学基石，把 [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff|线代第 3.4 节]] 的图关联矩阵、[[co-ch02-s02-extreme-points-vertices-and-bfs|连续优化第 2.2 节]] 的基本可行解（BFS）以及 [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees|第 1.2 节]] 的生成树融为一体！

> [!abstract] 定理 2.3.3（关联矩阵树基定理 / Spanning Tree Basis Theorem）
> 设弱连通有向图 $G = (V, A)$（$|V| = n$）的节点-弧关联矩阵为 $B \in \{-1, 0, +1\}^{n \times |A|}$。则：
> 1. $\operatorname{rank}(B) = n - 1$（任意删去一行——例如固定某根节点 $r$ 的势能 $\pi_r = 0$——所得的 $(n-1) \times |A|$ 矩阵 $\tilde{B}$ 行满秩）；
> 2. 任选 $n - 1$ 条弧的子集 $T \subseteq A$，其对应的 $(n-1) \times (n-1)$ 子矩阵 $\tilde{B}_T$ **可逆（构成线性规划的基矩阵 Basis）**，**当且仅当** $T$ 的无向底层边集构成 $G$ 的一棵**生成树（Spanning Tree）**！
> 3. 更惊人的是：**$\tilde{B}_T$ 经适当行列置换后是一个对角元全为 $\pm 1$ 的三角矩阵**（因此 $\det(\tilde{B}_T) = \pm 1$！），解线性方程组 $\tilde{B}_T f_T = \tilde{b}$ 与对偶方程 $\pi_T^\top \tilde{B}_T = c_T^\top$ **完全不需要任何除法，只需沿着树叶到树根的一遍加减法**！

> [!tip] 草稿思维（Scratchwork：为什么“线性无关”在图上恰好等于“没有圈”？）
> 回想 [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff|线代 3.4 节]] 的基尔霍夫定律！
> * 什么时候几条弧的列向量线性相关（存在非零向量 $x$ 使 $B x = 0$）？$B x = 0$ 的物理含义就是**一股处处守恒的非零循环流**！而一股水流如果不从外面进、也不往外面出，怎么可能永动流转？**当且仅当这几条边围成了一个闭合的圈（Cycle）！**
> * 所以：“$n - 1$ 条弧的列向量线性无关” $\iff$ “这 $n - 1$ 条弧不含任何无向圈” $\iff$ “在 $n$ 个顶点的图上，$n - 1$ 条无圈边必为一棵**生成树**”！
> * 为什么解 $\tilde{B}_T f_T = \tilde{b}$ 连除法都不用？找生成树 $T$ 的一个**叶子节点 $v$**（只连着唯一一条树边 $e$）！叶子节点没有别的树边分担它的供需 $b_v$，所以这条树边的流量瞬间被一锤定音：$f_e = \pm b_v$！然后把叶子摘掉，把它的流量汇总到父节点上，一路摘到树根——**从头到尾全是纯加减法，行列式严格等于 $\pm 1$！**（这也是 [[do-ch05-s02-total-unimodularity-and-hoffman-kruskal|第 5.2 节全幺模性]] 最直白的几何源头！）

> [!example]- 正式证明（点击展开自测）
> **（1）$\operatorname{rank}(B) = n - 1$**：
> $B$ 的每一列恰有一个 $+1$ 和一个 $-1$，故所有行之和 $\mathbf{1}^\top B = \mathbf{0}^\top$，从而 $\operatorname{rank}(B) \le n - 1$。反之，若行向量满足 $y^\top B = \mathbf{0}^\top$，则对每条弧 $e = (u, v) \in A$ 均有 $y_u - y_v = 0 \implies y_u = y_v$；因图 $G$ 弱连通，所有顶点的 $y_v$ 必全相等（$y = \lambda \mathbf{1}$），故左零空间维数为 $1$，由秩-零度定理 $\operatorname{rank}(B) = n - 1$！删去任意一行（对应根节点 $r$）即得行满秩的 $(n-1) \times |A|$ 矩阵 $\tilde{B}$。
>
> **（2）$\tilde{B}_T$ 可逆 $\iff$ $T$ 是生成树（且可三角化，行列式 $\pm 1$）**：
> * **（$\Rightarrow$ 必要性）**：若 $T$ 不是生成树，因为 $|T| = n - 1$，由 [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees|树的基本等价刻画]]，$T$ 必含至少一个无向简单圈 $C$。给圈 $C$ 任定一个环绕方向：凡弧向与环向一致者赋 $x_e = +1$，相反者赋 $x_e = -1$，圈外赋 $0$。则对每个顶点，进入和离开的系数精确抵消，故 $B_T x = \mathbf{0}$（从而 $\tilde{B}_T x = \mathbf{0}$）且 $x \neq \mathbf{0}$，说明 $\tilde{B}_T$ 奇异不可逆！
> * **（$\Leftarrow$ 充分性与三角化）**：设 $T$ 是以 $r$ 为根的生成树。我们按**从树叶向树根逐层剥离**的顺序重排顶点与树边：任一非空树（$n \ge 2$）至少有两个叶子，必存在非根叶子 $v_1$ 及其唯一关联树边 $e_1$。把 $v_1$ 排在 $\tilde{B}_T$ 第 $1$ 行、$e_1$ 排在第 $1$ 列，则第 $1$ 行除了 $(1, 1)$ 位置为 $\pm 1$ 外，其余元素全为 $0$！删去 $v_1$ 与 $e_1$ 后余下仍是以 $r$ 为根的生成树，递归重复 $n - 1$ 步，就把 $\tilde{B}_T$ 置换成一个**下三角矩阵**，主对角元全为 $\pm 1$！
>   因此 $\det(\tilde{B}_T) = \pm 1 \neq 0$，必可逆！且回代求解 $\tilde{B}_T f_T = \tilde{b}$ 与 $\pi_T^\top \tilde{B}_T = c_T^\top$ 均仅涉及乘以 $\pm 1$ 与加减运算，当 $b, u \in \mathbb{Z}$ 时必自动得到整数解！ $\blacksquare$

### 网络单纯形法的“生成树四步华尔兹”

由定理 2.3.3，有界变量单纯形法的每一个基本可行解，在图上精确对应一个**生成树结构（Spanning Tree Structure）$(T, L, U)$**：将全部弧划分为树弧基 $T$（$|T| = n - 1$）、钉死在下界 $0$ 的非基弧 $L$（$f_e = 0$）以及钉死在容量上界 $u_e$ 的非基弧 $U$（$f_e = u_e$）。每一轮换基迭代只需四步纯图论操作：
1. **沿树求势能**：固定根节点 $\pi_r = 0$，顺着生成树 $T$ 从根往叶推算唯一势能，使每条树弧精准满足 $c^\pi_{uv} = c_{uv} + \pi_u - \pi_v = 0$（即 $\pi_v = \pi_u + c_{uv}$）；
2. **检验最优性 & 挑选进基弧**：检查所有非基弧的约化费用——如果 $L$ 中全满足 $c^\pi_e \ge 0$ 且 $U$ 中全满足 $c^\pi_e \le 0$，由定理 2.3.1（3）**已达全局最优，直接停机！** 否则挑一条违例非基弧 $e_{\text{in}}$（$e_{\text{in}} \in L$ 且 $c^\pi < 0$，或 $e_{\text{in}} \in U$ 且 $c^\pi > 0$）；
3. **成圈增广（比值检验）**：把 $e_{\text{in}}$ 加入生成树 $T$，恰好形成唯一的**基本圈（Fundamental Cycle）$W$**！沿 $W$ 朝着能让费用严格下降的方向（$e_{\text{in}} \in L$ 则顺着 $e_{\text{in}}$ 加流；$e_{\text{in}} \in U$ 则逆着 $e_{\text{in}}$ 减流）推送最大可能流量 $\Delta$，直到圈上某条弧 $e_{\text{out}}$ 率先撞到下界 $0$ 或上界 $u_e$；
4. **树基更新**：将 $e_{\text{out}}$ 踢出 $T$（放入 $L$ 或 $U$），换入 $e_{\text{in}}$——新集合 $T' = (T \cup \{e_{\text{in}}\}) \setminus \{e_{\text{out}}\}$ 依然是完美的生成树，进入下一轮！（为防退化死循环，工业实现采用 Cunningham 的**强可行生成树 Strongly Feasible Tree**规则，彻底杜绝 cycling！）

---

## 5. 现实应用与计算建模：多工厂-中转仓-多客户物流网（Python 实战）

下面我们构造一座贴近现实电商与制造业调度的**三级物流网络**：
* **2 座工厂（供应源）**：`F1`（产能 $50$）、`F2`（产能 $40$），总供应 $90$；
* **3 座区域中转仓（转运枢纽）**：`H1, H2, H3`（净供需为 $0$，仓间还可横向调拨）；
* **3 座消费城市（需求汇）**：`C1`（需求 $30$）、`C2`（需求 $35$）、`C3`（需求 $25$），总需求 $90$；
* **15 条带运力上限与单吨运费的干线/直达路线**。

我们亲手实现带 **Johnson 势能重赋权 + Dijkstra** 的连续最短路求解器 `min_cost_flow_ssp`，并与 `networkx.min_cost_flow` 及 `scipy.optimize.linprog`（HiGHS 求解器）进行**三重极限核对**——不仅核对最小总费用完全一致，还要把**手算节点势能 $\pi_v$ 与 LP 对偶影子价格 `eqlin.marginals` 逐点比对**，并当场检验全部严格基弧是否如定理 2.3.3 所预言的那样，恰好组成了一棵 $n - 1 = 7$ 条边的**全图生成树**！

```python
import heapq
import math
import numpy as np
import networkx as nx
from scipy.optimize import linprog

# =========================================================
# 1. 手写连续最短路算法（SSP + Johnson 势能重赋权 + Dijkstra）
# =========================================================
def min_cost_flow_ssp(nodes, arcs, supply):
    """
    求解标准最小费用流:
      min sum c_e f_e
      s.t. outflow(u) - inflow(u) = supply[u],  0 <= f_e <= cap_e
    采用超级源汇 + Johnson 势能重赋权（每步纯 Dijkstra），返回总费用、流量与最优节点势能 pi。
    """
    SS, TT = "__SS__", "__TT__"
    ext_nodes = list(nodes) + [SS, TT]
    adj = {u: [] for u in ext_nodes}

    def add_arc(u, v, cap, cost, orig_id=None):
        fwd = len(adj[u])
        rev = len(adj[v])
        adj[u].append([v, cap, cost, rev, orig_id])
        adj[v].append([u, 0, -cost, fwd, None])

    for idx, (u, v, cap, cost) in enumerate(arcs):
        add_arc(u, v, cap, cost, orig_id=idx)

    total_supply = 0
    for u, b in supply.items():
        if b > 0:
            add_arc(SS, u, b, 0)
            total_supply += b
        elif b < 0:
            add_arc(u, TT, -b, 0)

    # 初始势能：若原弧全非负则 pi = 0 直接满足 c^pi >= 0；否则用一次 Bellman-Ford 初始化
    pi = {u: 0.0 for u in ext_nodes}
    if any(cost < 0 for _, _, _, cost in arcs):
        for _ in range(len(ext_nodes) - 1):
            for u in ext_nodes:
                for v, cap, cost, _, _ in adj[u]:
                    if cap > 0 and pi[u] + cost < pi[v]:
                        pi[v] = pi[u] + cost

    flow_sent = 0
    total_cost = 0.0
    iterations = 0

    while flow_sent < total_supply:
        # 在约化费用 c^pi(u, v) = cost + pi[u] - pi[v] >= 0 上运行 Dijkstra
        dist = {u: math.inf for u in ext_nodes}
        parent = {u: None for u in ext_nodes}
        dist[SS] = 0.0
        pq = [(0.0, SS)]
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u] + 1e-12:
                continue
            for idx, (v, cap, cost, _, _) in enumerate(adj[u]):
                if cap > 0:
                    rc = cost + pi[u] - pi[v]
                    assert rc >= -1e-9, f"约化费用变负: ({u}->{v}) rc={rc}"
                    nd = d + max(0.0, rc)
                    if nd < dist[v] - 1e-12:
                        dist[v] = nd
                        parent[v] = (u, idx)
                        heapq.heappush(pq, (nd, v))

        if dist[TT] == math.inf:
            raise ValueError("网络不可行：无法满足全部供需平衡！")

        # Johnson 势能更新：pi'[v] = pi[v] + dist[v]，保证所有新旧残量弧保持 c^{pi'} >= 0
        for u in ext_nodes:
            if dist[u] < math.inf:
                pi[u] += dist[u]

        # 沿最短路求瓶颈并增广
        push = total_supply - flow_sent
        curr = TT
        while curr != SS:
            u, idx = parent[curr]
            push = min(push, adj[u][idx][1])
            curr = u

        curr = TT
        while curr != SS:
            u, idx = parent[curr]
            v, _, cost, rev_idx, _ = adj[u][idx]
            adj[u][idx][1] -= push
            adj[v][rev_idx][1] += push
            total_cost += push * cost
            curr = u

        flow_sent += push
        iterations += 1

    flows = {}
    for u in nodes:
        for v, rem_cap, cost, _, orig_id in adj[u]:
            if orig_id is not None:
                orig_cap = arcs[orig_id][2]
                flows[(u, v)] = orig_cap - rem_cap

    # 平移常数使首节点 F1 的势能固定为 0，便于与 LP 对偶影子价格逐点核对
    pi_orig = {u: pi[u] - pi[nodes[0]] for u in nodes}
    return total_cost, flows, pi_orig, iterations

# =========================================================
# 2. 多工厂-中转仓-多客户物流网实例（非退化生成树基，唯一对偶势能！）
# =========================================================
nodes_log = ["F1", "F2", "H1", "H2", "H3", "C1", "C2", "C3"]
supply_log = {
    "F1": 50, "F2": 40,
    "H1": 0,  "H2": 0,  "H3": 0,
    "C1": -30, "C2": -35, "C3": -25,
}
assert sum(supply_log.values()) == 0

# (起点, 终点, 运力上限, 单位运费)
arcs_log = [
    ("F1", "H1", 38, 4), ("F1", "H2", 30, 6), ("F1", "C1", 10, 9),
    ("F2", "H2", 25, 3), ("F2", "H3", 30, 5), ("F2", "C3", 10, 11),
    ("H1", "H2", 15, 2), ("H2", "H3", 20, 2),
    ("H1", "C1", 25, 4), ("H1", "C2", 20, 7),
    ("H2", "C1", 15, 6), ("H2", "C2", 25, 3), ("H2", "C3", 15, 6),
    ("H3", "C2", 15, 5), ("H3", "C3", 25, 4),
]

ssp_cost, ssp_flows, ssp_pi, ssp_iters = min_cost_flow_ssp(nodes_log, arcs_log, supply_log)

# =========================================================
# 3. 与 NetworkX min_cost_flow 及 SciPy LP（含对偶影子价格）三方核对
# =========================================================
G_mcf = nx.DiGraph()
for u, b in supply_log.items():
    G_mcf.add_node(u, demand=-b)
for u, v, cap, cost in arcs_log:
    G_mcf.add_edge(u, v, capacity=cap, weight=cost)
nx_flow_dict = nx.min_cost_flow(G_mcf)
nx_cost = nx.cost_of_flow(G_mcf, nx_flow_dict)

# SciPy LP: inflow(u) - outflow(u) = demand(u) = -supply[u]，去掉冗余首行固定 pi[F1] = 0
m_a = len(arcs_log)
n_u = len(nodes_log)
node_to_i = {u: i for i, u in enumerate(nodes_log)}
c_vec = np.array([cost for _, _, _, cost in arcs_log], dtype=float)
A_eq = np.zeros((n_u, m_a))
for col, (u, v, _, _) in enumerate(arcs_log):
    A_eq[node_to_i[v], col] = 1.0
    A_eq[node_to_i[u], col] = -1.0
b_eq = np.array([-supply_log[u] for u in nodes_log], dtype=float)
bounds = [(0.0, float(cap)) for _, _, cap, _ in arcs_log]

res_lp = linprog(c_vec, A_eq=A_eq[1:], b_eq=b_eq[1:], bounds=bounds, method="highs")
lp_cost = res_lp.fun
lp_pi = {nodes_log[0]: 0.0}
for i in range(1, n_u):
    lp_pi[nodes_log[i]] = float(res_lp.eqlin.marginals[i - 1])

print("=== 1. 多工厂-中转仓-多客户最小费用流三方核对 ===")
print(f"  手写 SSP（Johnson + Dijkstra）最小总费用 : {ssp_cost:.1f}  (共 {ssp_iters} 次最短路增广)")
print(f"  NetworkX min_cost_flow        最小总费用 : {nx_cost:.1f}")
print(f"  SciPy LP (HiGHS)              最小总费用 : {lp_cost:.1f}")
assert abs(ssp_cost - nx_cost) < 1e-9 and abs(ssp_cost - lp_cost) < 1e-9

print("\n=== 2. 节点最优势能 pi_v（局部边际交付影子价格）精确逐点核对 ===")
for u in nodes_log:
    print(f"  节点 {u}: 手写 SSP pi = {ssp_pi[u]:5.1f}  |  SciPy LP 对偶价格 = {lp_pi[u]:5.1f}")
    assert abs(ssp_pi[u] - lp_pi[u]) < 1e-7

basic_arcs = []
print("\n=== 3. 弧流量、约化费用 c^pi = c + pi_u - pi_v 与互补松弛三态律检验 ===")
for u, v, cap, cost in arcs_log:
    f = ssp_flows[(u, v)]
    rc = cost + ssp_pi[u] - ssp_pi[v]
    if 0 < f < cap:
        state = "树基弧(0<f<u)"
        basic_arcs.append((u, v))
        assert abs(rc) < 1e-9
    elif f == 0:
        state = "下界非基(f=0)"
        assert rc >= -1e-9
    else:
        state = "上界非基(f=u)"
        assert rc <= 1e-9
    print(f"  {u}->{v}: f={f:2.0f}/{cap:2d}, c={cost:2d}, c^pi={rc:+5.1f}  [{state}]")

# 验证严格基弧恰好构成 8 节点网络的生成树（|T| = |V| - 1 = 7 且无环连通！）
G_tree = nx.Graph(basic_arcs)
print(f"\n  >>> 严格基弧共 {len(basic_arcs)} 条（= |V|-1 = {n_u-1}），是否构成全图生成树？{nx.is_tree(G_tree) and len(G_tree) == n_u}！")
print(f"  >>> 最优生成树基 T = {basic_arcs}")
assert nx.is_tree(G_tree) and len(G_tree) == n_u
```

**实测输出解读**：
```text
=== 1. 多工厂-中转仓-多客户最小费用流三方核对 ===
  手写 SSP（Johnson + Dijkstra）最小总费用 : 760.0  (共 6 次最短路增广)
  NetworkX min_cost_flow        最小总费用 : 760.0
  SciPy LP (HiGHS)              最小总费用 : 760.0

=== 2. 节点最优势能 pi_v（局部边际交付影子价格）精确逐点核对 ===
  节点 F1: 手写 SSP pi =   0.0  |  SciPy LP 对偶价格 =   0.0
  节点 F2: 手写 SSP pi =   3.0  |  SciPy LP 对偶价格 =   3.0
  节点 H1: 手写 SSP pi =   4.0  |  SciPy LP 对偶价格 =   4.0
  节点 H2: 手写 SSP pi =   6.0  |  SciPy LP 对偶价格 =   6.0
  节点 H3: 手写 SSP pi =   8.0  |  SciPy LP 对偶价格 =   8.0
  节点 C1: 手写 SSP pi =   9.0  |  SciPy LP 对偶价格 =   9.0
  节点 C2: 手写 SSP pi =  11.0  |  SciPy LP 对偶价格 =  11.0
  节点 C3: 手写 SSP pi =  12.0  |  SciPy LP 对偶价格 =  12.0

=== 3. 弧流量、约化费用 c^pi = c + pi_u - pi_v 与互补松弛三态律检验 ===
  F1->H1: f=35/38, c= 4, c^pi= +0.0  [树基弧(0<f<u)]
  F1->H2: f=10/30, c= 6, c^pi= +0.0  [树基弧(0<f<u)]
  F1->C1: f= 5/10, c= 9, c^pi= +0.0  [树基弧(0<f<u)]
  F2->H2: f=25/25, c= 3, c^pi= +0.0  [上界非基(f=u)]
  F2->H3: f=15/30, c= 5, c^pi= +0.0  [树基弧(0<f<u)]
  F2->C3: f= 0/10, c=11, c^pi= +2.0  [下界非基(f=0)]
  H1->H2: f= 0/15, c= 2, c^pi= +0.0  [下界非基(f=0)]
  H2->H3: f= 0/20, c= 2, c^pi= +0.0  [下界非基(f=0)]
  H1->C1: f=25/25, c= 4, c^pi= -1.0  [上界非基(f=u)]
  H1->C2: f=10/20, c= 7, c^pi= +0.0  [树基弧(0<f<u)]
  H2->C1: f= 0/15, c= 6, c^pi= +3.0  [下界非基(f=0)]
  H2->C2: f=25/25, c= 3, c^pi= -2.0  [上界非基(f=u)]
  H2->C3: f=10/15, c= 6, c^pi= +0.0  [树基弧(0<f<u)]
  H3->C2: f= 0/15, c= 5, c^pi= +2.0  [下界非基(f=0)]
  H3->C3: f=15/25, c= 4, c^pi= +0.0  [树基弧(0<f<u)]

  >>> 严格基弧共 7 条（= |V|-1 = 7），是否构成全图生成树？True！
  >>> 最优生成树基 T = [('F1', 'H1'), ('F1', 'H2'), ('F1', 'C1'), ('F2', 'H3'), ('H1', 'C2'), ('H2', 'C3'), ('H3', 'C3')]
```

> [!important] 这组输出简直是运筹学教材的活标本！
> 1. **势能即影子价格**：手写 SSP 仅仅通过 $6$ 轮纯图论 `pi[u] += dist[u]` 迭代算出来的节点势能 `[0, 3, 4, 6, 8, 9, 11, 12]`，与工业内点/单纯形求解器 `SciPy HiGHS` 解线性规划吐出来的对偶边际价格**每一个节点都小数点后零误差完全吻合**！
> 2. **拥堵租金一目了然**：看饱和瓶颈弧 `H2->C2`（$f = 25/25$，运费 $c = 3$）：它的约化费用 $c^\pi = 3 + 6 - 11 = \mathbf{-2.0}$！这意味着只要物流经理花钱把 `H2->C2` 这段干线的卡车运力扩容 $+1$ 吨，全网总运费就会立刻净省 **$2.0$ 元**（因为那 $1$ 吨货不再被迫绕走 `H1->C2` 昂贵线路！）！
> 3. **生成树基的实景现身**：所有处于开区间 $0 < f < u$ 的 $7$ 条弧不偏不倚正好构成 $8$ 个节点的**一棵连通无环生成树 $T$**，且树上每条弧的约化费用全部精确等于 $0.0$！定理 2.3.3 的几何预言在这里化为了触手可及的现实！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（影子价格的瞬时决策问答）**
   直接读第 5 节的输出表，**不重新运行任何代码**，心算回答以下两个商业问题：
   * (a) 客户 `C1` 想额外追加 $1$ 吨订单（由工厂 `F1` 同步增产 $1$ 吨），全网最低总运费会增加多少元？如果是从工厂 `F2` 增产 $1$ 吨供往 `C1`，总运费又会增加多少元？（提示：直接用 $\pi_{\text{C1}} - \pi_{\text{F1}}$ 和 $\pi_{\text{C1}} - \pi_{\text{F2}}$！）
   * (b) 运营商提议把路线 `H1->C1` 的运力从 $25$ 扩建到 $26$，收费 $1.5$ 元；同时另一家提议把 `H2->C2` 的运力从 $25$ 扩建到 $26$，收费 $1.5$ 元。哪一项扩建划算、哪一项血亏？
   > [!tip]- 思路提示
   > (a) $\pi_{\text{C1}} - \pi_{\text{F1}} = 9 - 0 = 9$ 元；$\pi_{\text{C1}} - \pi_{\text{F2}} = 9 - 3 = 6$ 元（工厂 `F2` 离东边更近、边际机会成本更高了 $3$ 元，所以从 `F2` 增供更省钱！）。(b) 弧的边际扩容价值等于 $-c^\pi$：`H1->C1` 的边际价值是 $1.0 < 1.5$（血亏！）；`H2->C2` 的边际价值是 $2.0 > 1.5$（每吨净赚 $0.5$ 元，立刻拍板！）。
2. **（带分段线性凸运费的最小费用流建模）**
   某条公路运送前 $10$ 吨货每吨收费 $5$ 元；超过 $10$ 吨后因需雇佣加班车队，第 $11$ 至 $25$ 吨每吨涨价为 $8$ 元；第 $26$ 至 $35$ 吨每吨涨价为 $14$ 元。如何在不引入任何整数变量的前提下，把这条非线性分段凸费用道路精准转化为标准最小费用流网络？如果单价反过来是**越运越便宜的凹折扣**（前 $10$ 吨 $14$ 元，之后 $5$ 元），刚才的拆边大法为什么会彻底失效？

### B. 严格证明

3. **（最小费用流中的“边际费用递增”凸性定理）**
   设单源单汇网络 $N = (V, A, u, c)$ 初始不含负费用圈，记 $C(k)$ 为从 $s$ 向 $t$ 输送总量 $k$ 单位流时的最小总费用。利用连续最短路算法（定理 2.3.2）严格证明：**沿着 SSP 逐次找到的增广路费用是单调不减的**，从而最优费用函数 $k \mapsto C(k)$ 必为一个**分片线性凸函数（Piecewise Linear Convex Function）**！
   > [!tip]- 思路提示
   > 设第 $r$ 轮增广前势能为 $\pi^{(r)}$，最短增广路 $P_r$ 的真实费用等于 $c(P_r) = \pi^{(r+1)}_t - \pi^{(r+1)}_s$（因为势能更新后沿 $P_r$ 所有弧约化费用归 $0$！）。进入第 $r+1$ 轮时，全残量图满足 $c^{\pi^{(r+1)}} \ge 0$，故下一条最短增广路 $P_{r+1}$ 的约化长度 $d^{(r+1)}[t] \ge 0$，于是 $c(P_{r+1}) = c(P_r) + d^{(r+1)}[t] \ge c(P_r)$！斜率单调不减即函数凸！
4. **（最小平均权圈消去法 / Goldberg–Tarjan 1989 强多项式启蒙）**
   为什么盲目随便挑负费用圈消去（Klein 算法）在最坏情况下可能陷入伪多项式甚至无理数不终止，而 Goldberg 与 Tarjan（1989）证明只要每次挑选**平均边费用 $\frac{c(W)}{|W|}$ 最小**的负圈（Minimum Mean-Weight Cycle）进行消去，就瞬间达成**强多项式时间**？请先写出一个简单性质：定义 $\mu(f) := \min_{W \text{ 是 } G_f \text{ 中的圈}} \frac{c(W)}{|W|}$，证明 $\epsilon := -\mu(f)$ 恰好是使得存在势能 $\pi$ 满足 $\forall a \in A_f,\; c^\pi_a \ge -\epsilon$ 的最小非负数！
5. **（为什么在有向图上“删去关联矩阵任意一行”后余下子矩阵仍与生成树一一对应？）**
   如果把有向图换成**非连通图**（有 $k \ge 2$ 个弱连通分量），关联矩阵 $B$ 的秩是多少？此时线性基对应的图论结构还是单棵生成树吗？请用与定理 2.3.3 相同的方法给出严格答案！

### C. Python 建模实验

6. **手写负圈消去法（Cycle Canceling）与带负费用补贴弧的物流验证**：
   在第 5 节的物流网络中，把 `F1->H2` 的运费改成政府绿色补贴 **$-2$ 元/吨**（使初始网络含负权边，验证第 5 节代码中 Bellman-Ford 初始化势能分支是否生效！），再自己编写一个基于 `bellman_ford`（可复用 [[do-ch01-s03-shortest-paths-and-dynamic-programming|第 1.3 节]] 的负环回溯代码！）的 **Cycle Canceling 求解器**，对比 SSP、Cycle Canceling 与 `nx.min_cost_flow` 三者的最终总费用是否严丝合缝！

---

## 下节预告

到目前为止，你已经掌握了最大流、最小割、强多项式算法以及大一统最小费用流的全部核心武器。但网络流真正让全世界的算法大师拍案叫绝的，绝不只是用来“算物流、算水管”！

当你面对**“跨国科技公司该怎么挑有复杂前置依赖的研发项目？”**、**“赛季还剩 27 场，底特律老虎队还有没有数学可能夺冠？”**、**“怎么在满屏雪花噪声的照片里一刀精准抠出清晰物体？”**、**“航空公司最少要买几架客机才能飞完一天 800 个航班？”** 这些看似毫无瓜葛的跨界难题时——下一节 [[do-ch02-s04-flow-modeling-magic|第 2.4 节：网络流神级建模艺术]] 将带你见证化腐朽为神奇的四大传世归约魔法！
