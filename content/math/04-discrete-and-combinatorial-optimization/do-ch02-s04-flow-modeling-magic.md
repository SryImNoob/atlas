---
title: "2.4 网络流神级建模艺术"
book: discrete-optimization
part: "Part I"
chapter: "02"
section: "04"
type: section
mastery: todo
aliases:
  - "Flow Modeling"
  - "Project Selection Problem"
  - "Maximum Weight Closure"
  - "Baseball Elimination"
  - "Image Segmentation Graph Cut"
  - "Circulation with Lower Bounds"
  - "Airline Scheduling"
  - "最大权闭合子图"
  - "棒球淘汰问题"
  - "图像分割图割"
  - "带下界可行流"
  - "航空机队排班"
prerequisites:
  - "[[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson]]"
  - "[[do-ch02-s02-edmonds-karp-dinic-and-push-relabel]]"
  - "[[do-ch02-s03-min-cost-flow-and-network-simplex]]"
bridges:
  - "[[do-ch03-s01-bipartite-matching-hall-and-konig]]"
  - "[[do-ch04-s01-binary-logic-and-big-m-tricks]]"
  - "[[do-ch10-s01-submodularity-and-diminishing-returns]]"
tags:
  - math/discrete-optimization
  - math/network-flows
  - math/modeling
  - math/graph-cut
updated: 2026-12-12
---

# 第 2 章 第 4 节：网络流神级建模艺术——从项目选型、棒球淘汰到计算机视觉图割（The Art of Flow Modeling）

> [!quote] Jon Kleinberg & Éva Tardos（2005，《Algorithm Design》第 7 章）
> “网络流之所以被公认为算法设计中最神奇的工具，并不在于它能算水管有多粗，而在于它能把大量表面上与‘流动’风马牛不相及的组合抉择——项目立项、棒球出局、图像抠图与航班排班——在瞬息之间翻译成一张最小割网络，用多项式时间精准斩杀原本看似 $2^n$ 指数爆炸的难题。”

---

## 1. 历史与现实引子：当“最小割”跨界统治矿山、球场、相机与蓝天

读完前三节，你可能会觉得网络流不过是一套用来调度“物流卡车、电网电流和互联网数据包”的管道工具。如果真是这样，你就严重低估了最大流-最小割定理的宇宙级射程！

下面这四段传奇故事，彻底改变了运筹学、体育数据分析、计算机视觉与航空工程的历史进程：

1. **1970–1976 · 露天矿开采与最大权闭合子图（Rhys & Picard）**：
   想象一座巨大的三维露天铜矿：地下深处埋着品位极高、价值连城的富矿块（收益 $+p_i > 0$），但想挖出这块宝藏，你**必须先把压在它头顶的几百块贫瘠岩石全部爆破运走**（成本 $p_j < 0$）！怎样挑出收益最大的挖掘方案？1970 年 **J. M. W. Rhys** 与 1976 年 **Jean-Claude Picard** 证明：所有“带硬性前置依赖的项目选择问题”都精确等价于一张只加几条 $+\infty$ 边的**最小割**！
2. **1966–2001 · 棒球淘汰问题（Schwartz & Wayne）**：
   美国职棒大联盟（MLB）每年八九月，体育记者都会宣布某支落后球队“数学上已经彻底无缘季后赛”。这绝不是简单的“哪怕后面全赢也追不上第一名”！**Benjamin Schwartz**（1966）与普林斯顿教授 **Kevin Wayne**（1999/2001）展示了如何用最大流一秒判定复杂赛程下的隐蔽淘汰——更绝的是，最小割还能自动吐出一份连小学生都能验算的**抽屉原理淘汰铁证**！
3. **1989–2001 · 计算机视觉的 Graph Cut 革命（Greig–Porteous–Seheult & Boykov–Jolly）**：
   怎么让电脑从一张布满噪声的照片里精准抠出前景物体（比如 Photoshop 的智能抠图 GrabCut）？如果图像有 $1000 \times 1000$ 像素，每个像素选“前景”或“背景”共有 $2^{10^6}$ 种组合！1989 年统计学家 **Greig, Porteous & Seheult** 惊艳发现：经典的 Ising/Gibbs 图像分割能量最小化问题，竟然**精确等于二维像素网格上的最小 $s$-$t$ 割**！2001 年 **Boykov & Jolly** 将其发扬光大，掀起席卷计算机视觉十余年的 Graph Cut 浪潮！
4. **1954 · Dantzig & Fulkerson 的油轮与航空机队排班**：
   早在最大流-最小割定理正式发表的前两年，**Dantzig & Fulkerson**（1954）就在兰德公司为美国海军设计了**油轮最低船队规模调度模型**——今天全球每一家大型航空公司每天优化数千架客机串飞排班，底层的数学心脏正是**带流量下界的可行循环流（Circulation with Lower Bounds）**！

---

## 2. 背景补给站：最小割的“二元逻辑编码词典”

> [!info]- 背景补给（把组合决策翻译成最小割的 3 条万能咒语）：读懂本节四大建模的钥匙
> 在最小割问题里，求解器的唯一动作就是把所有顶点分成两大阵营：**归属源点阵营 $S$**（记决策变量 $x_i = 1$）与**归属汇点阵营 $T$**（记决策变量 $x_i = 0$）。如何用弧容量编写惩罚与硬逻辑？
> 1. **一元偏好代价（Unary Terms — 连向 $s$ 或 $t$）**：
>    * 加弧 $s \to i$ 容量 $\alpha_i \ge 0$：如果 $i$ 选了 $T$（$x_i = 0$），这条弧被割断，**付出代价 $\alpha_i$**（选 $S$ 则免费！）；
>    * 加弧 $i \to t$ 容量 $\beta_i \ge 0$：如果 $i$ 选了 $S$（$x_i = 1$），这条弧被割断，**付出代价 $\beta_i$**（选 $T$ 则免费！）。
> 2. **二元不一致惩罚（Pairwise Smoothing Terms — 顶点间互连）**：
>    * 加有向弧 $i \to j$ 容量 $p_{ij} \ge 0$：当且仅当 $i \in S$ 且 $j \in T$（$x_i = 1, x_j = 0$）时被割断，**付出惩罚 $p_{ij}$**！
>    * 同时加双向弧 $(i, j)$ 与 $(j, i)$ 各赋容量 $p_{ij}$：只要 $i$ 和 $j$ **被拆散分属不同阵营**，无论谁在 $S$ 谁在 $T$，都恰好割断一条弧，**付出对称惩罚 $p_{ij}$**！
> 3. **硬性逻辑蕴含（Hard Implication — 无穷大铁链！）**：
>    * 想强制规则 **“只要选了 $i$，就必须同时选 $j$”（$x_i = 1 \Rightarrow x_j = 1$）**？只需在 $i \to j$ 之间连一条容量为 **$+\infty$**（工程上取大于所有有限边容量之和的常数）的有向弧！因为任何有限最小割绝不敢切断 $+\infty$ 边，所以 $i \in S, j \in T$ 的违约状态被彻底封杀！

---

## 3. 直觉与模型总览：四大跨界难题如何一秒变身网络流

| 现实难题 | 决策含义（$S$ 侧 vs $T$ 侧，或流量） | 源汇连边设计 | 内部边设计 | 数学等价奇迹 |
| :--- | :--- | :--- | :--- | :--- |
| **带依赖项目选择** | $S \setminus \{s\}$ = 立项集合 $A$ | 盈利 $p_i > 0$ 连 $s \to i$；成本 $p_i < 0$ 连 $i \to t$ | 依赖 $i \to j$ 连容量 $+\infty$ | 最大净收益 $= \sum_{p_i>0} p_i - \text{最小割}$ |
| **棒球淘汰诊断** | 比赛节点的流量 = 胜场分配给参赛两队 | $s \to$ 比赛（剩余场次 $g_{ij}$）；球队 $i \to t$（胜场额度 $w_x+r_x-w_i$） | 比赛 $\{i,j\} \to i, j$ 容量 $+\infty$ | 未淘汰 $\iff$ 最大流满载；否则最小割 $S$ 侧吐出**抽屉铁证** |
| **图像前景分割** | $S \setminus \{s\}$ = 前景像素 $A$，$T \setminus \{t\}$ = 背景 $B$ | $s \to i$（归背景数据代价）；$i \to t$（归前景数据代价） | 相邻像素双向弧容量 $p_{ij}$ | 最小割容量 **精确等于** Gibbs/Ising 分割能量 |
| **航空机队排班** | 每条航班弧流量 $= 1$（由 $1$ 架飞机执飞） | 消除下界 $l(e)=1$ 后由虚拟源汇 $s^*, t^*$ 补平供需差 | 航班弧 $l=1, u=1$；可衔接转场弧 $l=0, u=1$ | $M$ 架飞机可行 $\iff$ 辅助最大流满载 |

---

## 4. 四大神级建模：构图法则 + 严格等价性证明

### 4.1 带依赖项目选择 / 最大权闭合子图（Project Selection）

**问题设定**：一家科技公司面临项目集合 $P$，每个项目 $i \in P$ 有预估净收益 $p_i \in \mathbb{R}$（$p_i > 0$ 为创收产品，$p_i < 0$ 为必须先砸钱建的基础设施或底层研发）。前置依赖构成有向图 $(P, E)$：每条依赖弧 $(i, j) \in E$ 表示 **“如果立项 $i$，就必须同时立项 $j$”**（称满足全部依赖的子集 $A \subseteq P$ 为**闭合子图 Closed Subset**）。求总净收益 $\sum_{i \in A} p_i$ 最大的闭合子图 $A^*$。

**构造流网络 $N$**：
* 顶点集 $V = P \cup \{s, t\}$；令 $C := \sum_{i \in P,\; p_i > 0} p_i$ 为全部正收益项目之和；
* 对每个盈利项目（$p_i > 0$），加弧 $(s, i)$，容量 $c(s, i) = p_i$；
* 对每个成本项目（$p_i < 0$），加弧 $(i, t)$，容量 $c(i, t) = -p_i > 0$；
* 对每条依赖关系 $(i, j) \in E$，加弧 $(i, j)$，容量 $c(i, j) = +\infty$（代码实现中取 $C + 1$ 即可）。

> [!abstract] 定理 2.4.1（最大权闭合子图与最小割等价定理, Rhys 1970 / Picard 1976）
> 在上述网络 $N$ 中，顶点子集 $A \subseteq P$ 是满足全部前置依赖的**闭合子图**，当且仅当 $(S, T) := (A \cup \{s\},\; (P \setminus A) \cup \{t\})$ 是一个**有限容量 $s$-$t$ 割**；并且此时该割的容量精确满足
>
> $$
> c(S, T) = C - \sum_{i \in A} p_i.
> $$
>
> 因而全局最优项目组合 $A^*$ 精确对应于网络 $N$ 的最小 $s$-$t$ 割 $(S^*, T^*)$（即 $A^* = S^* \setminus \{s\}$），最大净收益为 $C - c(S^*, T^*)$！

> [!tip] 草稿思维（Scratchwork：最小割最小化的究竟是什么？“放弃的利润 + 花掉的成本”！）
> 假如所有赚钱项目全归你，你本来能拿走理想总利润 $C = \sum_{p_i > 0} p_i$。但现实中你每做一个决定，都会产生两种“遗憾损失”：
> 1. 某个赚钱项目 $i$ 你**没选**（$i \in T$）：你白白放弃了利润 $p_i$——恰好切断了弧 $s \to i$（容量 $p_i$）！
> 2. 某个花钱基建 $j$ 你**选了**（$j \in S$）：你真金白银掏出了成本 $-p_j$——恰好切断了弧 $j \to t$（容量 $-p_j$）！
>
> 你的真实净收益 $= (\text{理想总利润 } C) - (\text{放弃的利润} + \text{掏出的成本}) = C - c(S, T)$！所以**最大化净收益，精确等价于最小化总遗憾 $c(S, T)$**——而且 $+\infty$ 依赖边保证绝不会出现“选了上层赚钱产品却偷懒不买底层基建”的赖账行为！

> [!example]- 正式证明（点击展开自测）
> 设 $A \subseteq P$，令 $S := A \cup \{s\}$，$T := (P \setminus A) \cup \{t\}$。显然 $A \mapsto (S, T)$ 是 $P$ 的所有子集与网络 $N$ 所有 $s$-$t$ 割之间的一一双射。
> 1. **可行性等价**：割 $(S, T)$ 的容量有限（$c(S, T) < +\infty$），当且仅当没有容量为 $+\infty$ 的依赖弧从 $S$ 跨向 $T$，即不存在 $(i, j) \in E$ 满足 $i \in A$ 且 $j \notin A$——这正是 $A$ 为闭合子图的定义！
> 2. **目标值恒等式**：对于任意闭合子图 $A$，跨过割 $(S, T)$ 的正向弧 $\delta^+(S)$ 只包含两类有限弧：
>    * 从 $s \in S$ 指向 $T$ 中盈利项目的弧：$\{(s, i) : i \in P \setminus A,\; p_i > 0\}$；
>    * 从 $S$ 中成本项目指向 $t \in T$ 的弧：$\{(j, t) : j \in A,\; p_j < 0\}$。
>
>    将两类弧容量相加并凑出常数 $C = \sum_{i \in P, p_i > 0} p_i$：
>
> $$
> c(S, T) = \sum_{\substack{i \notin A \\ p_i > 0}} p_i + \sum_{\substack{j \in A \\ p_j < 0}} (-p_j) = \Bigl(C - \sum_{\substack{i \in A \\ p_i > 0}} p_i\Bigr) - \sum_{\substack{j \in A \\ p_j < 0}} p_j = C - \sum_{i \in A} p_i.
> $$
>
>    注意空集 $A = \emptyset$ 是合法闭合子图且对应有限割容量 $C < +\infty$，故最小割必有有限容量。因 $C$ 为常数，最小化 $c(S, T)$ 精确等价于最大化 $\sum_{i \in A} p_i$！ $\blacksquare$

---

### 4.2 棒球淘汰问题（Baseball Elimination）：用最小割自动吐出数学铁证！

**经典真实场景（1996 年 8 月 30 日 MLB 美联东区 AL East 真实积分榜）**：
整个 MLB 常规赛每队共打 $162$ 场。截至 1996 年 8 月 30 日，美联东区五支劲旅的战绩与区内部剩余直接交锋场次如下表所示（注：总剩余场次 $r_i$ 包含与区外球队的比赛，每队 $w_i + l_i + r_i = 162$）：

| 球队（Team） | 已胜 $w_i$ | 已负 $l_i$ | 剩余总场 $r_i$ | 理论最高胜场 $w_i + r_i$ | vs NY | vs Bal | vs Bos | vs Tor | vs Det |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **New York** | $75$ | $59$ | $28$ | $103$ | — | $3$ | $8$ | $7$ | $3$ |
| **Baltimore** | $71$ | $63$ | $28$ | $99$ | $3$ | — | $2$ | $7$ | $4$ |
| **Boston** | $69$ | $66$ | $27$ | $96$ | $8$ | $2$ | — | $0$ | $0$ |
| **Toronto** | $63$ | $72$ | $27$ | $90$ | $7$ | $7$ | $0$ | — | $0$ |
| **Detroit** | $49$ | $86$ | $27$ | **$76$** | $3$ | $4$ | $0$ | $0$ | — |

**灵魂拷问：底特律（Detroit）还有哪怕一线夺得赛区第一（或并列第一）的希望吗？**
* 粗略一看：Detroit 哪怕剩下 $27$ 场全赢，最高能拿到 $49 + 27 = \mathbf{76}$ 胜；而眼下榜首 New York 才赢了 $75$ 场，似乎谁都没超过 $76$ 场——Detroit 好像还有救？
* **错！Detroit 已经在数学上 100% 死了！** 盯住另外四支球队组成的集合 $R = \{\text{NY}, \text{Bal}, \text{Bos}, \text{Tor}\}$：
  * 他们现在已经合力赢了 $75 + 71 + 69 + 63 = \mathbf{278}$ 场；
  * 接下来他们**彼此之间**还要内部厮杀 $3 + 8 + 7 + 2 + 7 + 0 = \mathbf{27}$ 场——每场球赛必有一方赢球（棒球无平局！），所以这 $27$ 场胜绩必然全部落入 $R$ 的口袋；
  * 赛季结束时，这 $4$ 支队至少共赢 $278 + 27 = \mathbf{305}$ 场，平均每队至少赢 $\frac{305}{4} = \mathbf{76.25}$ 场！
  * 由抽屉原理，**这 $4$ 支队里至少有一支必然赢到 $\lceil 76.25 \rceil = 77$ 场以上**——无论 Detroit 接下来怎样开挂 $27$ 连胜，都绝无可能追上第一名！
* 更震撼的是：你检查 $R$ 的**任何 $2$ 队或 $3$ 队真子集**，平均胜场全都不超过 $76$（比如 $\{\text{NY}, \text{Bal}, \text{Bos}\}$ 恰好均摊 $(215+13)/3 = 76.0$，刚好平局没淘汰！），唯独把四队全绑在一起才暴露出 $76.25 > 76$ 的致命死局！

面对 $30$ 支球队的联盟，总不能暴力枚举 $2^{29}$ 个子集吧？**最大流-最小割一键搞定！**

**构造棒球淘汰流网络 $N_x$**（检验目标球队 $x$ 能否以至少并列第一完赛）：
* 最乐观情况：假设 $x$ 赢下余下全部 $r_x$ 场，达到极限胜场 $W_x := w_x + r_x$。若已存在某队 $i$ 满足 $w_i > W_x$，则 $x$ 已被平凡淘汰；否则对所有其他球队 $V' = T \setminus \{x\}$ 建网络：
* **第 1 层（比赛节点）**：对每对余下有直接交锋（$g_{ij} > 0$）的球队 $\{i, j\} \subseteq V'$，建比赛节点 $a_{ij}$，连弧 $s \to a_{ij}$，容量 $g_{ij}$；记总内部剩余场次 $G^* := \sum_{\{i,j\}\subseteq V'} g_{ij}$；
* **第 2 层（胜场分流铁链）**：从每个比赛节点 $a_{ij}$ 分别向 $i$ 和 $j$ 连弧，容量为 **$+\infty$**（代表这 $g_{ij}$ 场球的胜绩只能分配给 $i$ 或 $j$）；
* **第 3 层（胜场封顶瓶颈）**：对每支其他球队 $i \in V'$，连弧 $i \to t$，容量为 **$W_x - w_i \ge 0$**（要求 $i$ 最多只能再赢 $W_x - w_i$ 场，才不会超过 $x$！）。

> [!abstract] 定理 2.4.2（棒球淘汰最大流-最小割充要定理, Schwartz 1966 / Wayne 2001）
> 目标球队 $x$ 仍有夺冠（含并列第一）可能，**当且仅当**网络 $N_x$ 的最大流值精确等于 $G^*$（即从 $s$ 发出的所有比赛弧全部满流）。
>
> 更进一步，若最大流值严格小于 $G^*$，设 $(S, T)$ 为 $N_x$ 的任意最小 $s$-$t$ 割，令 $R := S \cap V'$ 为落入 $S$ 侧的球队集合，则 $R \neq \emptyset$ 且**自动构成一份可人工秒验的数学淘汰铁证**：
>
> $$
> \frac{\sum_{i \in R} w_i + \sum_{\{i, j\} \subseteq R} g_{ij}}{|R|} > w_x + r_x.
> $$

> [!example]- 正式证明（点击展开自测）
> **（第一部分：存活 $\iff$ 最大流 $= G^*$）**
> * **（$\Rightarrow$）**：若存在某种合法赛程结局使 $x$ 拿到至少并列第一，不妨设 $x$ 赢下自己所有剩余比赛得 $W_x$ 胜，其余每支队 $i \in V'$ 在与 $V'$ 内对手的对决中获胜场次分别记作 $f(a_{ij}, i)$（满足 $f(a_{ij}, i) + f(a_{ij}, j) = g_{ij}$）。因所有队最终胜场均 $\le W_x$，故每支队 $i$ 从内部对决获得的胜场总和 $\le W_x - w_i$。将 $f(s, a_{ij}) = g_{ij}$、$f(i, t) = \sum_j f(a_{ij}, i)$ 代入即得网络 $N_x$ 上流值为 $G^*$ 的可行流！因 $c(\{s\}, V \setminus \{s\}) = G^*$，这必是最大流！
> * **（$\Leftarrow$）**：反之，若 $N_x$ 的最大流值为 $G^*$，由于所有弧容量皆为整数，由**整数流定理（[[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson|推论 2.1.3]]）**存在整数最大流 $f^*$！因为 $|f^*| = G^*$，从 $s$ 出发的每条弧必须满流，故对每对 $\{i, j\}$ 有整数分配 $f^*(a_{ij}, i) + f^*(a_{ij}, j) = g_{ij}$——直接据此安排 $i$ 赢 $f^*(a_{ij}, i)$ 场、$j$ 赢 $f^*(a_{ij}, j)$ 场（并令 $x$ 赢下所有剩余比赛，其他队在区外比赛全输），则每支队 $i \in V'$ 的总胜场为 $w_i + f^*(i, t) \le w_i + (W_x - w_i) = W_x$，于是 $x$ 成功登顶！
>
> **（第二部分：最小割自动导出淘汰铁证 $R$）**
> 若最大流 $< G^*$，由最大流-最小割定理（定理 2.1.2），最小割 $(S, T)$ 的容量满足 $c(S, T) < G^*$（特别地，割容量有限！）。令 $R := S \cap V'$。
> 1. 考察任意比赛节点 $a_{ij}$：
>    * 若 $a_{ij} \in S$，因弧 $(a_{ij}, i)$ 与 $(a_{ij}, j)$ 容量皆为 $+\infty$，为避免割容量无穷大，**必须同时有 $i \in S$ 且 $j \in S$**，即 $\{i, j\} \subseteq R$！
>    * 反过来，若 $\{i, j\} \subseteq R$（即 $i, j \in S$），而 $a_{ij}$ 却落入 $T$，则把 $a_{ij}$ 移入 $S$ 只会减少被割断的边 $(s, a_{ij})$ 而绝不新增任何割边，故最优最小割中必有 $a_{ij} \in S \iff \{i, j\} \subseteq R$！
> 2. 据此精确写出最小割容量 $c(S, T)$（仅包含 $s$ 连向 $T$ 中比赛节点的边，以及 $R$ 中球队连向 $t$ 的边）：
>
> $$
> c(S, T) = \sum_{\{i, j\} \not\subseteq R} g_{ij} + \sum_{i \in R} (W_x - w_i) = \Bigl(G^* - \sum_{\{i, j\} \subseteq R} g_{ij}\Bigr) + |R| W_x - \sum_{i \in R} w_i.
> $$
>
> 3. 代入条件 $c(S, T) < G^*$，两端的 $G^*$ 瞬间抵消：
>
> $$
> |R| W_x - \sum_{i \in R} w_i - \sum_{\{i, j\} \subseteq R} g_{ij} < 0 \iff \sum_{i \in R} w_i + \sum_{\{i, j\} \subseteq R} g_{ij} > |R| W_x.
> $$
>
>    由此立即推出 $R \neq \emptyset$（否则左边为 $0$ 不可能 $> 0$），两端同除以 $|R|$ 即得
>
> $$
> \frac{\sum_{i \in R} w_i + \sum_{\{i, j\} \subseteq R} g_{ij}}{|R|} > W_x = w_x + r_x. \quad \blacksquare
> $$

---

### 4.3 计算机视觉图像分割：Graph Cut 精确最小化 Gibbs 能量

**问题设定**：给定一张由像素集合 $V$ 和四邻域相邻关系 $E$ 组成的二维图像，我们要把每个像素 $i \in V$ 精准划分到**前景集合 $A$** 或**背景集合 $B = V \setminus A$**：
* **数据项（Data Term）**：根据像素灰度或颜色直方图，把像素 $i$ 判为前景的失配代价为 $D_i(\text{FG}) \ge 0$，判为背景的失配代价为 $D_i(\text{BG}) \ge 0$（例如已知前景标准灰度 $1$、背景 $0$ 时，取 $D_i(\text{FG}) = (I_i - 1)^2,\; D_i(\text{BG}) = (I_i - 0)^2$）；
* **空间平滑项（Smoothness / Boundary Term）**：真实物体的像素是成片相连的，相邻两像素 $\{i, j\} \in E$ 若被切成“一前景一背景”，须付出边界惩罚 $p_{ij} \ge 0$（若仅逐点按阈值判前景/背景，高斯噪声会把图像炸成满屏椒盐麻点！）。

目标是在所有 $2^{|V|}$ 种分割方案中，求全局最小化 **Gibbs / Ising 能量函数** 的最优分割 $(A^*, B^*)$：

$$
E(A, B) := \sum_{i \in A} D_i(\text{FG}) + \sum_{i \in B} D_i(\text{BG}) + \sum_{\substack{\{i, j\} \in E \\ |\{i, j\} \cap A| = 1}} p_{ij}.
$$

**构造 Graph Cut 网络 $N_{\text{img}}$**：
* 源点 $s$ 代表**前景（FG）**，汇点 $t$ 代表**背景（BG）**；
* 对每个像素 $i \in V$：加弧 $s \to i$ 容量为 **$D_i(\text{BG})$**（千万注意别写反！若 $i$ 落入背景侧 $T$，则切断 $s \to i$ 恰好付出 $D_i(\text{BG})$！）；加弧 $i \to t$ 容量为 **$D_i(\text{FG})$**（若 $i$ 落入前景侧 $S$，则切断 $i \to t$ 恰好付出 $D_i(\text{FG})$！）；
* 对每对相邻像素 $\{i, j\} \in E$：加两条对称有向弧 $(i, j)$ 与 $(j, i)$，容量均为 **$p_{ij}$**。

> [!abstract] 定理 2.4.3（Graph Cut 图像分割精确全局最优定理, Greig–Porteous–Seheult 1989）
> 对任意前景/背景分割 $(A, B)$，令 $S := A \cup \{s\},\; T := B \cup \{t\}$，则网络 $N_{\text{img}}$ 中该 $s$-$t$ 割的容量**恒等于**图像分割能量：
>
> $$
> c(S, T) = E(A, B).
> $$
>
> 因而求网络 $N_{\text{img}}$ 的最小 $s$-$t$ 割，即可在**多项式时间**内从 $2^{|V|}$ 种离散分割中精确找到**全局最小能量分割 $(A^*, B^*)$**！

> [!example]- 正式证明（点击展开自测）
> 按三类弧直接统计跨过 $(S, T)$ 的正向割集 $\delta^+(S)$：
> 1. **源点出弧 $(s, i)$**：跨越 $(S, T)$ 当且仅当 $i \in T \setminus \{t\} = B$，总容量贡献 $\sum_{i \in B} D_i(\text{BG})$；
> 2. **汇点入弧 $(i, t)$**：跨越 $(S, T)$ 当且仅当 $i \in S \setminus \{s\} = A$，总容量贡献 $\sum_{i \in A} D_i(\text{FG})$；
> 3. **像素间对称弧 $(i, j)$ 与 $(j, i)$**：对每对无序相邻像素 $\{i, j\} \in E$：
>    * 若 $i, j$ 同在 $A$ 或同在 $B$，两条弧均不跨越 $(S, T)$，贡献 $0$；
>    * 若 $i \in A, j \in B$，恰有 $(i, j) \in \delta^+(S)$，贡献 $p_{ij}$；
>    * 若 $j \in A, i \in B$，恰有 $(j, i) \in \delta^+(S)$，贡献 $p_{ij}$。
>
> 三者求和精确得到 $c(S, T) = \sum_{i \in A} D_i(\text{FG}) + \sum_{i \in B} D_i(\text{BG}) + \sum_{\{i, j\} \in E,\; |\{i, j\} \cap A| = 1} p_{ij} = E(A, B)$！因 $(A, B) \mapsto (S, T)$ 为双射，最小割精确对应全局最优分割。 $\blacksquare$

*(跨章深度剧透：为什么二维二分类能量能用最小割精确秒杀，而当惩罚项 $p_{ij} < 0$ 鼓励“相邻像素尽量异类”时却瞬间变成 NP-难的 Max-Cut 问题？答案在于 $p_{ij} \ge 0$ 使能量函数满足**次模性 Submodularity**！第 10 章 [[do-ch10-s01-submodularity-and-diminishing-returns|次模优化]] 将揭示这背后的大一统数学定律！)*

---

### 4.4 带下界可行循环流与航空机队排班

前面所有网络流都要求 $0 \le f(e) \le u(e)$。但在航空排班、医院护士排班与天然气管道稳压中，常常存在**硬性流量下界（Lower Bounds）** $l(e) \le f(e) \le u(e)$——例如 **“每个已售票的航班必须恰好派 $1$ 架飞机执飞（$l = u = 1$）”**！

如何把“带下界可行循环流（每点净流量为 $0$，每弧满足 $l(e) \le f(e) \le u(e)$）”归约回普通最大流？

**变量替换魔法**：令每条弧先强行预灌下界流 $l(e)$，记剩余自由流 $\tilde{f}(e) := f(e) - l(e) \in [0,\; u(e) - l(e)]$！
代入每个顶点 $v$ 的原始流量守恒 $\sum_{e \in \delta^+(v)} f(e) - \sum_{e \in \delta^-(v)} f(e) = 0$，得自由流 $\tilde{f}$ 必须满足的净流出需求：

$$
\sum_{e \in \delta^+(v)} \tilde{f}(e) - \sum_{e \in \delta^-(v)} \tilde{f}(e) = \sum_{e \in \delta^-(v)} l(e) - \sum_{e \in \delta^+(v)} l(e) =: \Delta_l(v).
$$

* 若 $\Delta_l(v) > 0$（下界流强行灌入 $v$ 的比抽走的多），则自由流 $\tilde{f}$ 必须从 $v$ **净流出** $\Delta_l(v)$——我们新建超级源点 $s^*$，加弧 $s^* \to v$，容量 $\Delta_l(v)$！
* 若 $\Delta_l(v) < 0$（下界流强行抽走的比灌入的多），则自由流 $\tilde{f}$ 必须向 $v$ **净流入** $-\Delta_l(v)$——我们新建超级汇点 $t^*$，加弧 $v \to t^*$，容量 $-\Delta_l(v)$！
* 注意 $\sum_{v \in V} \Delta_l(v) = 0$，故超级源点总出容量与超级汇点总入容量精确相等，记为 $L^* := \sum_{\Delta_l(v) > 0} \Delta_l(v)$。

> [!abstract] 定理 2.4.4（带下界可行循环流与航空最低机队规模定理）
> 1. **（带下界可行流判定）** 原网络存在满足 $l(e) \le f(e) \le u(e)$ 的可行循环流 $f$，**当且仅当**上述辅助网络（原弧容量改为 $u(e) - l(e)$）中从 $s^*$ 到 $t^*$ 的最大流值精确等于 $L^*$！
> 2. **（航空机队排班归约，Dantzig–Fulkerson 1954）** 给定 $k$ 个必须执飞的定时航班 $i = (o_i, d_i, t^{\text{dep}}_i, t^{\text{arr}}_i)$ 及机队上限 $M$：
>    * 将每个航班 $i$ 拆为有向弧 $(u_i \to v_i)$，置下界 **$l = 1$**、上界 **$u = 1$**（强制恰有 $1$ 架飞机执飞）；
>    * 若同一架飞机飞完航班 $i$ 后有足够过站（或调机转场）时间接飞航班 $j$，连衔接弧 $(v_i \to u_j)$（$l = 0, u = 1$）；
>    * 设机库总源 $s$ 连向所有 $u_i$（$l=0, u=1$）、所有 $v_i$ 连向总汇 $t$（$l=0, u=1$），并加一条机队规模回流弧 $t \to s$（$l = 0, u = M$）。
>
>    则 **$M$ 架飞机足以执飞全部 $k$ 个航班，当且仅当该网络存在带下界的可行循环流！**（进而对 $M \in [1, k]$ 二分搜索——或一次最小费用流把回流弧费用设为 $+1$——即可精确求出**最少需要购买的飞机总数 $M^*$**！）

> [!example]- 正式证明（点击展开自测）
> **（1）带下界可行流等价性**：
> 若原图存在可行循环流 $f$，令 $\tilde{f}(e) = f(e) - l(e) \in [0, u(e) - l(e)]$，并令所有附加弧 $(s^*, v)$ 与 $(v, t^*)$ 全满流，直接核验每个原图顶点 $v$：
> * 当 $\Delta_l(v) > 0$ 时，$\tilde{f}$ 在原图上的净流出恰好等于从 $s^*$ 流入的 $\Delta_l(v)$，守恒成立；
> * 当 $\Delta_l(v) < 0$ 时，$\tilde{f}$ 在原图上的净流入恰好等于流向 $t^*$ 的 $-\Delta_l(v)$，守恒成立。
>
> 故 $\tilde{f}$ 构成辅助网络上流值为 $L^*$ 的最大流！反之，若辅助网络最大流值为 $L^*$，则所有连向 $s^*$ 与 $t^*$ 的附加弧必定全部满流，删去 $s^*, t^*$ 后对每条原弧还原 $f(e) := \tilde{f}(e) + l(e)$，立刻逐点满足容量区间 $[l(e), u(e)]$ 与全部原图守恒方程！
>
> **（2）航空排班等价性**：
> 若有 $M$ 架飞机的合法串飞方案，令每架飞机的航线轨迹 $s \to u_{i_1} \to v_{i_1} \to u_{i_2} \to \dots \to v_{i_r} \to t$ 承载 $1$ 单位流，并沿回流弧 $t \to s$ 汇总（总流 $\le M$）。每个航班被恰执飞一次故 $(u_i, v_i)$ 流量恒为 $1$，构成合法带下界循环流！反之，由整数流定理（推论 2.1.3），若存在带下界可行循环流则必存在 $0$-$1$ 整数解（回流弧 $t \to s$ 流量 $m \le M$ 为整数）；由于每个 $u_i$ 入度流和为 $1$、每个 $v_i$ 出度流和为 $1$，且航班按时间严格递增构成有向无环图，顺着每条从 $s$ 出发的单位流量弧追踪至 $t$，恰好自动分解出 $m \le M$ 条互不相交的完整单机串飞排班表，覆盖全部 $k$ 个航班！ $\blacksquare$

---

## 5. 现实应用与计算建模：三大神级模型实战验收（Python 实战）

让我们一口气把前三大震撼模型全部代码化，并给出**零妥协的数学验收**：
1. **实验 1（带依赖项目选择求解器）**：9 个研发项目与共享基础设施的复杂依赖网络——其中 `AI芯片`、`低功耗MCU` 单看全亏，但共享 `EDA工具` 配合 `自动驾驶` 却净赚 `+40`；而 `元宇宙渲染`、`边缘视觉` 看似正收益，连上 `自建超算` 却整体净亏 `-5`！看最小割如何一刀斩断亏损包袱，并与 **暴力穷举全部 $2^9 = 512$ 种组合** 核对 100% 一致！
2. **实验 2（1996 MLB AL East 棒球淘汰自动诊断器）**：导入真实 1996 年 8 月 30 日五强积分榜，自动扫描全部 5 支球队，精准抓出 **Detroit 的非平凡淘汰**，并自动从最小割提取 $4$ 队淘汰铁证子集 `R`、打印人类可读的抽屉原理证明！
3. **实验 3（二维含噪图像 Graph Cut 前景/背景分割）**：对一张遭受重度高斯噪声（$\sigma = 0.48$）摧残的 $24 \times 24$ 圆形目标图，对比“逐点阈值法”与“Graph Cut 全局最小割”，亲眼见证像素准确率从 **`87.15%`** 一举跃升至 **`97.92%`**、误分类像素从 `74` 个暴跌至仅 `12` 个！

```python
import itertools
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt

# =========================================================
# 实验 1：带依赖项目选择（最大权闭合子图）——最小割求解 vs 暴力枚举验证
# =========================================================
def solve_project_selection(profits, dependencies):
    """
    profits: dict {项目名: 净收益 (正=盈利, 负=成本)}
    dependencies: list[(u, v)] 表示选 u 必须同时选 v
    """
    G = nx.DiGraph()
    INF = sum(abs(p) for p in profits.values()) + 1.0
    C_pos = 0.0
    for proj, p in profits.items():
        if p > 0:
            G.add_edge("S", proj, capacity=float(p))
            C_pos += p
        elif p < 0:
            G.add_edge(proj, "T", capacity=float(-p))
    for u, v in dependencies:
        G.add_edge(u, v, capacity=INF)

    cut_val, (S_set, _) = nx.minimum_cut(G, "S", "T")
    chosen = sorted(S_set - {"S"})
    net_profit = C_pos - cut_val
    return chosen, net_profit, C_pos, cut_val

profits_demo = {
    "AI芯片": 65,       # 单独做亏 -30，但和自动驾驶+MCU 共享 EDA 后合算！
    "自动驾驶": 75,     # 依赖 AI芯片 与 路测车队
    "低功耗MCU": 30,    # 单独做亏 -15，但搭便车共享 EDA 后纯赚 +30！
    "元宇宙渲染": 40,   # 正收益但依赖昂贵自建超算（整体亏损）
    "边缘视觉": 20,     # 同样依赖自建超算，两者合起来仍亏 -5
    "EDA工具": -45,     # 共享基础设施
    "晶圆厂线": -50,    # 基础设施
    "路测车队": -35,    # 基础设施
    "自建超算": -65,    # 昂贵基础设施
}
deps_demo = [
    ("AI芯片", "EDA工具"),
    ("AI芯片", "晶圆厂线"),
    ("自动驾驶", "AI芯片"),
    ("自动驾驶", "路测车队"),
    ("低功耗MCU", "EDA工具"),
    ("元宇宙渲染", "自建超算"),
    ("边缘视觉", "自建超算"),
]

chosen_cut, profit_cut, C_pos, min_cut_val = solve_project_selection(profits_demo, deps_demo)

# 暴力枚举全部 2^9 = 512 个子集核对全局最优性
all_projs = list(profits_demo.keys())
best_brute_profit = -1e18
best_brute_set = []
for bits in itertools.product([0, 1], repeat=len(all_projs)):
    sel = {p for p, b in zip(all_projs, bits) if b == 1}
    if all((u not in sel) or (v in sel) for u, v in deps_demo):
        val = sum(profits_demo[p] for p in sel)
        if val > best_brute_profit:
            best_brute_profit = val
            best_brute_set = sorted(sel)

print("=== 1. 带依赖项目选择（最大权闭合子图 = 最小割）===")
print(f"  正收益项目总和 C = {C_pos:.0f}, 最小割容量 = {min_cut_val:.0f}")
print(f"  最小割最优组合   : {chosen_cut}, 最大净收益 = {profit_cut:.0f}")
print(f"  暴力枚举 512 组合: {best_brute_set}, 最大净收益 = {best_brute_profit:.0f}")
assert abs(profit_cut - best_brute_profit) < 1e-9 and chosen_cut == best_brute_set

# =========================================================
# 实验 2：棒球淘汰自动诊断器（1996 年 8 月 30 日 MLB AL East 真实积分榜）
# =========================================================
teams = ["New York", "Baltimore", "Boston", "Toronto", "Detroit"]
wins = {"New York": 75, "Baltimore": 71, "Boston": 69, "Toronto": 63, "Detroit": 49}
left = {"New York": 28, "Baltimore": 28, "Boston": 27, "Toronto": 27, "Detroit": 27}
against = {
    ("New York", "Baltimore"): 3, ("New York", "Boston"): 8,
    ("New York", "Toronto"): 7,   ("New York", "Detroit"): 3,
    ("Baltimore", "Boston"): 2,   ("Baltimore", "Toronto"): 7,
    ("Baltimore", "Detroit"): 4,
    ("Boston", "Toronto"): 0,     ("Boston", "Detroit"): 0,
    ("Toronto", "Detroit"): 0,
}

def get_games(t1, t2):
    if t1 == t2:
        return 0
    return against.get((t1, t2), against.get((t2, t1), 0))

def check_baseball_elimination(target):
    max_possible = wins[target] + left[target]
    others = [tm for tm in teams if tm != target]
    for tm in others:
        if wins[tm] > max_possible:
            return True, [tm], f"平凡淘汰：{tm} 已胜 {wins[tm]} 场 > {target} 极限 {max_possible} 场"

    G = nx.DiGraph()
    INF = 10**9
    total_games = 0
    for i in range(len(others)):
        for j in range(i + 1, len(others)):
            t1, t2 = others[i], others[j]
            g = get_games(t1, t2)
            if g > 0:
                game_node = f"{t1}_vs_{t2}"
                G.add_edge("S", game_node, capacity=g)
                G.add_edge(game_node, t1, capacity=INF)
                G.add_edge(game_node, t2, capacity=INF)
                total_games += g
    for tm in others:
        G.add_edge(tm, "T", capacity=max_possible - wins[tm])

    cut_val, (S_set, _) = nx.minimum_cut(G, "S", "T")
    if cut_val == total_games:
        return False, [], f"仍存夺冠可能（最大流 {cut_val} == 剩余场次 {total_games}）"

    # 从最小割 S 侧提取抽屉原理淘汰铁证子集 R
    cert_R = [tm for tm in others if tm in S_set]
    sum_w = sum(wins[tm] for tm in cert_R)
    sum_g = sum(get_games(cert_R[i], cert_R[j]) for i in range(len(cert_R)) for j in range(i + 1, len(cert_R)))
    avg_w = (sum_w + sum_g) / len(cert_R)
    proof_str = (
        f"非平凡数学淘汰！（最大流 {cut_val} < {total_games}）\n"
        f"    证明子集 R = {cert_R}\n"
        f"    R 内部已胜 {sum_w} 场 + 彼此剩余对决 {sum_g} 场 = 至少共赢 {sum_w + sum_g} 场\n"
        f"    均摊每队至少赢 ({sum_w}+{sum_g})/{len(cert_R)} = {avg_w:.2f} 场 > {target} 极限 {max_possible} 场！"
    )
    return True, cert_R, proof_str

print("\n=== 2. 1996 MLB AL East 棒球淘汰最大流自动诊断 ===")
for tm in teams:
    elim, cert, msg = check_baseball_elimination(tm)
    status = "已淘汰" if elim else "存活  "
    print(f"  [{status}] {tm:10s} (已胜 {wins[tm]:2d}, 剩余 {left[tm]:2d}, 极限 {wins[tm]+left[tm]:3d}): {msg}")

elim_det, cert_det, _ = check_baseball_elimination("Detroit")
assert elim_det and set(cert_det) == {"New York", "Baltimore", "Boston", "Toronto"}

# =========================================================
# 实验 3：二维含噪图像 Graph Cut 前景/背景分割
# =========================================================
rng = np.random.default_rng(42)
H, W = 24, 24
yy, xx = np.mgrid[0:H, 0:W]
true_mask = ((xx - 11.5) ** 2 + (yy - 11.5) ** 2) <= 7.2 ** 2
clean_img = true_mask.astype(float)
noisy_img = clean_img + rng.normal(0.0, 0.48, size=(H, W))

thresh_mask = noisy_img >= 0.5
acc_thresh = np.mean(thresh_mask == true_mask) * 100.0

lam = 0.55
G_img = nx.DiGraph()
for r in range(H):
    for c in range(W):
        pix = (r, c)
        d_fg = (noisy_img[r, c] - 1.0) ** 2  # 归前景 A 的数据代价 -> 连向 T
        d_bg = (noisy_img[r, c] - 0.0) ** 2  # 归背景 B 的数据代价 -> 来自 S
        G_img.add_edge("S", pix, capacity=float(d_bg))
        G_img.add_edge(pix, "T", capacity=float(d_fg))
        for dr, dc in [(0, 1), (1, 0)]:
            nr, nc = r + dr, c + dc
            if nr < H and nc < W:
                G_img.add_edge(pix, (nr, nc), capacity=lam)
                G_img.add_edge((nr, nc), pix, capacity=lam)

energy_opt, (S_fg, _) = nx.minimum_cut(G_img, "S", "T")
gc_mask = np.zeros((H, W), dtype=bool)
for node in S_fg:
    if node != "S":
        gc_mask[node] = True
acc_gc = np.mean(gc_mask == true_mask) * 100.0

def compute_energy(mask):
    data_term = np.sum(np.where(mask, (noisy_img - 1.0) ** 2, noisy_img ** 2))
    smooth_h = np.sum(mask[:, :-1] != mask[:, 1:])
    smooth_v = np.sum(mask[:-1, :] != mask[1:, :])
    return float(data_term + lam * (smooth_h + smooth_v))

energy_thresh = compute_energy(thresh_mask)
energy_gc_check = compute_energy(gc_mask)
assert abs(energy_opt - energy_gc_check) < 1e-9

print("\n=== 3. 二维含噪图像 Graph Cut 前景/背景分割（24x24, 高斯噪声 sigma=0.48）===")
print(f"  纯逐点阈值分割 : 像素准确率 = {acc_thresh:5.2f}%,  Gibbs 能量 = {energy_thresh:.2f}")
print(f"  Graph Cut 最小割: 像素准确率 = {acc_gc:5.2f}%,  Gibbs 能量 = {energy_opt:.2f}  (全局精确最优!)")
print(f"  误分类像素数   : 从 {int(np.sum(thresh_mask != true_mask))} 个锐减至 {int(np.sum(gc_mask != true_mask))} 个！")
assert acc_gc > acc_thresh + 10.0

fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.2))
axes[0].imshow(noisy_img, cmap="gray", vmin=-0.5, vmax=1.5)
axes[0].set_title("Noisy Input (sigma=0.48)")
axes[1].imshow(thresh_mask, cmap="gray")
axes[1].set_title(f"Pixel Threshold ({acc_thresh:.1f}%)")
axes[2].imshow(gc_mask, cmap="gray")
axes[2].set_title(f"Graph Cut Min-Cut ({acc_gc:.1f}%)")
for ax in axes:
    ax.axis("off")
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 1. 带依赖项目选择（最大权闭合子图 = 最小割）===
  正收益项目总和 C = 230, 最小割容量 = 190
  最小割最优组合   : ['AI芯片', 'EDA工具', '低功耗MCU', '晶圆厂线', '自动驾驶', '路测车队'], 最大净收益 = 40
  暴力枚举 512 组合: ['AI芯片', 'EDA工具', '低功耗MCU', '晶圆厂线', '自动驾驶', '路测车队'], 最大净收益 = 40

=== 2. 1996 MLB AL East 棒球淘汰最大流自动诊断 ===
  [存活  ] New York   (已胜 75, 剩余 28, 极限 103): 仍存夺冠可能（最大流 13 == 剩余场次 13）
  [存活  ] Baltimore  (已胜 71, 剩余 28, 极限  99): 仍存夺冠可能（最大流 18 == 剩余场次 18）
  [存活  ] Boston     (已胜 69, 剩余 27, 极限  96): 仍存夺冠可能（最大流 24 == 剩余场次 24）
  [存活  ] Toronto    (已胜 63, 剩余 27, 极限  90): 仍存夺冠可能（最大流 20 == 剩余场次 20）
  [已淘汰] Detroit    (已胜 49, 剩余 27, 极限  76): 非平凡数学淘汰！（最大流 26 < 27）
    证明子集 R = ['New York', 'Baltimore', 'Boston', 'Toronto']
    R 内部已胜 278 场 + 彼此剩余对决 27 场 = 至少共赢 305 场
    均摊每队至少赢 (278+27)/4 = 76.25 场 > Detroit 极限 76 场！

=== 3. 二维含噪图像 Graph Cut 前景/背景分割（24x24, 高斯噪声 sigma=0.48）===
  纯逐点阈值分割 : 像素准确率 = 87.15%,  Gibbs 能量 = 238.65
  Graph Cut 最小割: 像素准确率 = 97.92%,  Gibbs 能量 = 149.65  (全局精确最优!)
  误分类像素数   : 从 74 个锐减至 12 个！
```

> [!important] 为什么这三大实验值得你拍案叫绝？
> 1. **共享基建的非线性协同**：在项目选择里，`AI芯片`（单算亏 $-30$）和 `低功耗MCU`（单算亏 $-15$）单独评估统统会被短视的财务部门枪毙；可最小割一眼看穿了它们与 `自动驾驶` 共享 `EDA工具` 后的全局协同价值（$+40$），同时毫不手软地砍掉了表面盈利 $+60$、实则被 `自建超算`（$-65$）拖垮的元宇宙/边缘视觉包袱！
> 2. **把 NP 式直觉秒杀成小学生算术**：1996 年 AL East 积分榜里，最小割只花了不到一毫秒就完成了“证明 Detroit 彻底无望”的严密数学证明，而且自动吐出了人类一眼就能验算的四队铁证 $305 / 4 = 76.25 > 76$！
> 3. **指数空间里的精确全局解**：$24 \times 24 = 576$ 个像素共有 $2^{576} \approx 2.4 \times 10^{173}$ 种分割组合（远超可观测宇宙的原子总数！），可 Graph Cut 靠一次最小割在几毫秒内直接拿到能量 `149.65` 的**全球精确最优解**，把错误像素硬生生砍掉了 **$84\%$**！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（矩阵舍入问题 / Matrix Rounding —— 统计局人口普查的保密神技！）**
   假设统计局有一张 $m \times n$ 的小数报表矩阵 $A = (a_{ij})$（例如某省各市各行业 GDP），每行之和与每列之和也都是实数。现在必须把矩阵里每个小数 $a_{ij}$、每行和 $R_i$、每列和 $C_j$ 各自**向上取整 $\lceil \cdot \rceil$ 或向下取整 $\lfloor \cdot \rfloor$**，同时要求舍入后的整数矩阵依然严格满足“每一行新数字之和等于舍入后的行和、每一列新数字之和等于舍入后的列和”！
   * 请用**带下界可行流（定理 2.4.4）**证明：无论原始小数矩阵长什么样，这种完美的“双向一致性整数舍入”**永远存在**，而且可以在多项式时间内构造出来！
   > [!tip]- 思路提示
   > 建二分图：源点 $s \to$ 行节点 $i$ 设流量区间 $[\lfloor R_i \rfloor, \lceil R_i \rceil]$；列节点 $j \to$ 汇点 $t$ 设区间 $[\lfloor C_j \rfloor, \lceil C_j \rceil]$；行 $i \to$ 列 $j$ 设区间 $[\lfloor a_{ij} \rfloor, \lceil a_{ij} \rceil]$，再加一条无限制回流弧 $t \to s$！原来的实数矩阵 $a_{ij}$ 本身就给出了一个**合法的实数带下界循环流**！既然存在实数可行流，辅助网络的最大流必满载 $L^*$——因为所有上下界 $\lfloor \cdot \rfloor, \lceil \cdot \rceil$ 全是整数，直接援引**整数流定理（推论 2.1.3）**，必存在一个整数带下界可行流！它就是你要的完美舍入矩阵！
2. **（如果棒球联赛引入“加时惜败得 $1$ 分、常规胜得 $3$ 分”的足球/冰球积分制，淘汰模型还成立吗？）**
   请思考：为什么定理 2.4.2 依赖“每场必有一胜一负（无平局）”？在足球联赛（胜 $3$ 分、平 $1$ 分、负 $0$ 分）里，一场平局总计产出 $2$ 分而胜负场产出 $3$ 分——试判断足球淘汰问题能否继续用最大流多项式求解，还是已经暗中坠入 NP-完全的深渊？（剧透：Kern & Paulusma 在 2001 年证明，三分制足球淘汰问题竟然是 **NP-完全的**！）

### B. 严格证明

3. **（偏序集最小链覆盖 = Dilworth 定理的纯网络流证明！）**
   在航空机队排班（定理 2.4.4）中，所有航班按“能否由同一架飞机先后执飞”构成一个有向无环偏序集 $(V, \prec)$。用最大流-最小割定理证明组合数学巨著 **Dilworth 定理（1950）**：任意有限偏序集中，覆盖所有元素所需的**最少链数（即最少飞机数 $M^*$）**，精确等于偏序集中**最大反链（两两不可由同一架飞机串飞的并发航班最大集合）**的大小！
   > [!tip]- 思路提示
   > 建标准二分图（左侧 $v_{\text{out}}$，右侧 $v_{\text{in}}$，若 $i \prec j$ 则连 $i_{\text{out}} \to j_{\text{in}}$）：每合并两条路径为同一架飞机串飞，相当于在二分图里多选一条匹配边，故 $M^* = |V| - (\text{最大匹配数})$！再由下一节将证的 König 定理（亦即该二分图的最小割！），最小点覆盖数 $=$ 最大匹配数，取点覆盖的补集——落在补集里的元素两两之间没有任何偏序弧相连，恰好构成一条大小等于 $|V| - (\text{最大匹配数}) = M^*$ 的**反链**！
4. **（推广最大权闭合子图：带二元协同奖励的选址模型）**
   假如在第 4.1 节的项目选择中，除了单向硬依赖之外，还有“协同加分”：如果项目 $i$ 和项目 $j$ **同时被选中**，额外产生协同奖金 $w_{ij} > 0$（注意：不是互斥，而是强强联手！）。请设计一个等效最小割网络（提示：把“同时选中 $(i, j)$”看成一个收益为 $+w_{ij}$ 的虚拟新项目 $p_{ij}$，它同时依赖 $i$ 和 $j$！），并严格证明其割容量与总收益的精确对应关系！
5. **（Graph Cut 图像分割中的空间平滑参数 $\lambda$ 相变分析）**
   在定理 2.4.3 中，令所有相邻像素的边界惩罚统一为 $\lambda \ge 0$。严格证明：
   * (a) 当 $\lambda = 0$ 时，最小割精确退化为逐点阈值分割；
   * (b) 当 $\lambda > \max\bigl(\sum_i D_i(\text{FG}),\; \sum_i D_i(\text{BG})\bigr)$ 时，最优分割必然把整张图像彻底塌缩成“全前景”或“全背景”（零边界！）；
   * (c) 随着 $\lambda$ 单调增大，最优前景像素集合 $A^*(\lambda)$ 的总边界长度 $|\partial A^*(\lambda)|$ 必然**单调不增**！

### C. Python 建模实验

6. **航空机队最低飞机数排班器实战**：
   自拟一份包含 $10$ 个国内航班的时刻表（含起飞城市、降落城市、起飞/落地分钟数，假设同城过站需 $45$ 分钟、异地空飞调机需额外飞行时间），按定理 2.4.4 编写函数 `solve_min_fleet(flights)`（利用带下界可行流判定 + 二分查找最小机队数 $M^*$），不仅输出最少需要几架飞机，还沿着整数最大流路径追踪输出**每一架飞机的完整日间串飞航班链**！

---

## 下节预告

至此，第 2 章《网络流与最大流-最小割》圆满收官！你已经见证了如何用“残量退流、分层阻塞流、势能重赋权、生成树换基与最小割建模”横扫千军。

在第 2.4 节习题 3 的提示里，我们不小心揭开了一个惊人伏笔：**二分图最大匹配，本身就是单位容量网络流最华丽的化身！** 当我们从一般网络聚焦到“人与岗位、医生与医院、广告主与搜索词”的两部匹配世界时，Hall 婚配定理、König 最小点覆盖、Kuhn-Munkres 匈牙利算法、Jack Edmonds 的奇圈缩花神作以及诺贝尔经济学奖的 Gale-Shapley 稳定匹配将接踵而至！

下一章 [[do-ch03-s01-bipartite-matching-hall-and-konig|第 3.1 节：二分图匹配、Hall 定理与 König 定理]]，带你推开匹配与市场机制设计的大门！
