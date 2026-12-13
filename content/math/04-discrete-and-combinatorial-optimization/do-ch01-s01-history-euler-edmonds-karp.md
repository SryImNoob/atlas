---
title: "1.1 离散优化与 P vs NP"
book: discrete-optimization
part: "Part I"
chapter: "01"
section: "01"
type: section
mastery: todo
aliases:
  - "History of Combinatorial Optimization"
  - "Königsberg Seven Bridges"
  - "Handshaking Lemma"
  - "Eulerian Circuit"
  - "Hierholzer Algorithm"
  - "哥尼斯堡七桥问题"
  - "握手引理"
  - "欧拉回路"
  - "Edmonds 好算法"
prerequisites: []
bridges:
  - "[[co-ch01-s01-history-fermat-kantorovich-dantzig]]"
  - "[[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson]]"
  - "[[do-ch03-s03-general-matching-and-edmonds-blossom]]"
  - "[[do-ch11-s01-p-np-and-classic-reductions]]"
  - "[[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff]]"
tags:
  - math/discrete-optimization
  - math/graph-theory
  - math/history
  - math/complexity
updated: 2026-12-11
---

# 第 1 章 第 1 节：离散优化的世界——从哥尼斯堡七桥到 P vs NP（The Discrete World: From Königsberg to P vs NP）

> [!quote] Leonhard Euler（1736，致意大利数学家 Giovanni Marinoni 的信）
> “这个问题看似平淡无奇，却令我深感兴味：因为无论几何学、代数学还是计数技巧，都不足以解决它……它属于莱布尼茨曾经预言过的‘位置几何（*geometria situs*）’——一门只关心位置关系、完全不涉及大小与度量的全新数学分支。”

---

## 1. 历史与现实引子：从七座桥到“容易与困难”的悬崖

在姊妹教材 [[co-ch01-s01-history-fermat-kantorovich-dantzig|《连续优化》第 1.1 节]] 里，决策变量像水流一样可以连续平滑地微调——你可以生产 $20.37$ 吨钢材，或者给模型参数加上一个微小步长 $-\eta \nabla f(x)$，让微积分的导数牵着你一路滑向谷底。

但在真实世界的大量决策里，**“连续平滑”彻底消失了**：
* 一座风力发电场要么**建（$1$）**，要么**不建（$0$）**——你不能建 $0.43$ 座风机；
* 快递无人机访问 $60$ 个社区的先后顺序是离散排列，总方案数高达 $59! \approx 1.39 \times 10^{80}$，比可观测宇宙中的原子总数还要多；
* 芯片布局、航班机组排班、肾脏交叉配对、基因测序拼接……全都属于**离散与组合优化（Discrete and Combinatorial Optimization）**的领地。

在这里，解的集合往往只是**有限集**！既然有限，为什么不把所有方案挨个算一遍呢？因为“有限”与“算得完”之间隔着一道宇宙尺度的深渊。离散优化的现代史，正是一部人类不断辨认**“哪些组合结构藏着精巧捷径，哪些问题背后横亘着指数悬崖”**的史诗。

### 塑造离散优化版图的四座里程碑

1. **1736 · 欧拉（Leonhard Euler）与哥尼斯堡七桥问题——图论的诞生**：
   18 世纪普鲁士名城哥尼斯堡（今加里宁格勒）被普列戈利亚河切割成两岸与两座河心岛，之间架有 7 座桥。市民们流传着一个周末谜题：能否从某处出发，**每座桥恰好走过一次**，最后还能回到起点（甚至不要求回起点）？
   29 岁的欧拉在 1736 年发表经典论文《位置几何学中一个问题的解》，做出了数学史上最具示范性的**抽象动作**：河有多宽、岛有多大、桥有多长全都不重要——把四块陆地缩成 **4 个顶点**，把七座桥画成 **7 条边**！欧拉几乎兵不血刃地证明了七桥路线绝无可能，顺手创立了**图论（Graph Theory）**与**拓扑学**的源头。

2. **1956 · Ford & Fulkerson 与冷战铁路网——网络流的曙光**：
   1950 年代，美国兰德公司（RAND）的工程师 Harris 与 Ross 在一份解密前的机密报告中，试图评估苏联东欧铁路网的最大运力以及“最少炸毁哪几段铁轨就能彻底瘫痪这条干线”。同年，数学家 **Lester Ford Jr.** 与 **Delbert Fulkerson** 建立了**最大流-最小割定理（Max-Flow Min-Cut Theorem）**（[[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson|第 2.1 节]]），证明了“最大能运多少货”与“最薄弱的瓶颈割有多窄”精确相等！更惊人的是，他们把离散图论和丹齐格刚发明的线性规划对偶理论（[[co-ch04-s02-strong-duality-theorem|《连续优化》第 4.2 节]]）焊接在了一起。

3. **1965 · Jack Edmonds 的“好算法（Good Algorithm）”宣言**：
   在组合优化界享有“教父”声誉的加拿大数学家 **Jack Edmonds**，在 1965 年发表了颠覆整个计算机科学与运筹学的神作《路径、树与花》（*Paths, Trees, and Flowers*，见 [[do-ch03-s03-general-matching-and-edmonds-blossom|第 3.3 节：奇圈缩花算法]]）。在此之前，人们往往满足于“算法只要能在有限步内停机就算解决了问题”。Edmonds 在论文中振聋发聩地划出了一条历史分界线：
   > 仅仅“有限步可解”远远不够！一个真正称得上**“好算法（Good Algorithm）”**的解法，其计算步数必须被输入规模的某个**多项式函数（Polynomial Time）**上界控制！

   他不仅首次将**多项式时间类 $\mathbf{P}$**确立为“可高效求解”的黄金标准，还提出了**“好刻画（Good Characterization）”**思想——后来演变为复杂度理论中的 $\mathbf{NP} \cap \mathbf{co\text{-}NP}$！

4. **1971–1972 · Cook-Levin 定理与 Richard Karp 的 21 个 NP-完全问题**：
   既然最大流、最小生成树、一般图最大匹配都有 Edmonds 意义下的“好算法”，那旅行商问题（TSP）、0-1 背包、图着色、一般整数规划为什么几十年来一直找不到多项式算法？
   1971 年 **Stephen Cook**（以及苏联的 **Leonid Levin**）证明了布尔可满足性问题（SAT）是 $\mathbf{NP}$ 中“最难的问题”；紧接着在 1972 年，**Richard Karp** 在划时代论文《组合问题之间的可归约性》中，一口气把 **21 个运筹与图论核心问题**（团、顶点覆盖、哈密顿回路、集合覆盖、0-1 整数规划、最大割、子集和等）全部证明为 **NP-完全（NP-Complete）**（详见 [[do-ch11-s01-p-np-and-classic-reductions|第 11.1 节]]）。这宣告了一个震撼科学界的事实：这 21 个难题命运绑在同一根绳上——**要么全都能在多项式时间内攻克（$\mathbf{P} = \mathbf{NP}$），要么全都不存在多项式精确算法（$\mathbf{P} \neq \mathbf{NP}$）！**

| 年代 | 关键人物 | 历史突破 | 本书对应章节 |
| :--- | :--- | :--- | :--- |
| 1736 / 1873 | 欧拉 / Hierholzer | 哥尼斯堡七桥、图论诞生与欧拉回路充要定理 | 本节（1.1 节） |
| 1956 | Ford & Fulkerson | 铁路网运力瓶颈、残量增广与最大流-最小割定理 | [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson\|2.1 最大流-最小割]] |
| 1965 | Jack Edmonds | “好算法 = 多项式时间”宣言、奇圈缩花算法与匹配多面体 | [[do-ch03-s03-general-matching-and-edmonds-blossom\|3.3 缩花算法]] / [[do-ch05-s03-total-dual-integrality-and-edmonds-giles\|5.3 匹配多面体]] |
| 1971–1972 | Cook / Levin / Karp | NP-完全性理论与 21 个经典组合难题大一统归约 | [[do-ch11-s01-p-np-and-classic-reductions\|11.1 P、NP 与经典归约]] |

### 组合优化中最诡异的风景：“一字之差”的复杂度悬崖

离散优化最迷人也最危险的地方，在于**问题陈述仅仅改动一个字，计算难度就可能从“毫秒级瞬解”跌入“算到宇宙毁灭”的深渊**：

| 容易的组合问题（多项式可解 $\in \mathbf{P}$） | 仅差一字的“双胞胎”难题（NP-难 / NP-完全） | 悬崖背后的直觉线索 |
| :--- | :--- | :--- |
| **欧拉回路**：每条**边**恰好经过一次 | **哈密顿回路**：每个**顶点**恰好经过一次 | 边可局部配对拼接，顶点访问却耦合全局顺序 |
| **最短简单路**（无负环）：找总权最小的简单路径 | **最长简单路**：找总权最大的简单路径 | 最短路满足最优子结构，最长简单路因禁重访而破坏之 |
| **最小生成树（MST）**：连通所有点的最轻骨架 | **旅行商问题（TSP） / 斯坦纳树** | MST 无圈边集是拟阵（[[do-ch09-s02-rado-edmonds-greedy-theorem\|9.2 节]]），TSP/Steiner 不是 |
| **最小割（Min-Cut）**：切断图的最轻边集 | **最大割（Max-Cut）**：跨越两阵营的最重边集 | 最小割对应次模函数最小化 / LP 强对偶，最大割非凸 |
| **二分图最大匹配 / 2-SAT** | **三维匹配（3DM） / 3-SAT** | 约束矩阵从全幺模（[[do-ch05-s02-total-unimodularity-and-hoffman-kruskal\|5.2 节]]）失守 |

这正是全书 14 章的主线地图：**Part I–II** 教你辨认并精确拿下悬崖左侧的多项式宝藏与理想多面体；**Part III–V** 教你用分支割平面、拟阵次模结构与近似/随机算法驯服悬崖右侧的 NP-难猛兽！

---

## 2. 背景补给站：图论语言、路径与渐近复杂度速查

> [!info]- 背景补给（图论与复杂度记号速查）：读懂本章所需的 5 个基础约定
> 1. **简单图与多重图（Simple Graph vs Multigraph）**：
>    * 一个无向图记作 $G = (V, E)$，其中 $V$ 是有限**顶点集（Vertex Set）**，通常记 $n = |V|$；$E$ 是有限**边集（Edge Set）**，通常记 $m = |E|$。
>    * 在**简单图**里，每条边对应一对互异顶点的无序二元组 $\{u, v\}$（无自环、无重边）。
>    * 但在哥尼斯堡七桥和城市道路网里，两块陆地之间完全可以有**多座平行的桥**！允许两点间存在多条平行边（甚至连接同一顶点的**自环 Self-loop**）的图称为**多重图（Multigraph）**。此时每条边 $e \in E$ 有其关联的两个端点（形式上可视为带端点映射 $\psi(e)$ 的边集合）。
> 2. **度数（Degree）**：
>    顶点 $v \in V$ 的**度数** $\deg(v)$ 是与 $v$ 关联的边端点数——每条连接 $v$ 与其他顶点的边贡献 $1$，每条在 $v$ 处的自环贡献 $2$。称 $\deg(v)$ 为偶数的顶点为**偶度顶点**，为奇数的为**奇度顶点**；$\deg(v) = 0$ 称为**孤立点（Isolated Vertex）**。
> 3. **游走、迹、路径与回路（Walk, Trail, Path, Circuit, Cycle）**——请务必分清这组极易混淆的英文术语：
>    * **游走（Walk）**：交替序列 $v_0, e_1, v_1, e_2, \dots, e_k, v_k$，其中 $e_i$ 连接 $v_{i-1}$ 与 $v_i$（点、边均可重复）；
>    * **迹（Trail）**：**边互不重复**的游走（顶点可重复）；
>    * **简单路（Path）**：**顶点互不重复**的游走（从而边也自然不重复）；
>    * **闭迹 / 回路（Closed Trail / Circuit）**：起点与终点重合（$v_0 = v_k$）的迹；
>    * **简单圈（Cycle）**：除起点等于终点外，其余顶点互不重复的闭迹（$k \ge 1$）。
> 4. **连通性（Connectivity）**：
>    若 $G$ 中任意两个顶点之间都存在路径相连，称 $G$ 是**连通图（Connected Graph）**。一般图可唯一分解为若干极大连通子图，称为**连通分量（Connected Components）**。
> 5. **大 $O$ 渐近记号与多项式时间**：
>    写 $T(n) = O(g(n))$ 表示存在常数 $C > 0$ 与 $n_0$，使对一切 $n \ge n_0$ 都有 $T(n) \le C\,g(n)$。当输入规模为 $N$ 时，若算法时间满足 $O(N^k)$（某固定常数 $k$）称为**多项式时间**；若需要 $\Omega(2^n)$ 或 $\Omega(n!)$ 则为**指数时间**。直观感受两者的鸿沟（设每秒执行 $10^9$ 次运算）：
>
>    | 规模 $n$ | $n^2$（多项式） | $n^3$（多项式） | $2^n$（指数） | $n!$（阶乘） |
>    | :---: | :--- | :--- | :--- | :--- |
>    | $10$ | $0.0001$ 毫秒 | $0.001$ 毫秒 | $0.001$ 毫秒 | $3.6$ 毫秒 |
>    | $20$ | $0.0004$ 毫秒 | $0.008$ 毫秒 | $1$ 毫秒 | $77$ 年 |
>    | $60$ | $0.0036$ 毫秒 | $0.216$ 毫秒 | **$36.6$ 年** | 远超宇宙年龄 |

---

## 3. 直觉与核心定义：抽象的魔力与“一进一出”配对

回到 1736 年的哥尼斯堡。设四块陆地分别为北岸 $A$、南岸 $B$、克奈普霍夫中岛 $C$、洛姆泽东岛 $D$。连接它们的 7 座桥构成多重图 $K$：
* $A$ 与 $C$ 间有 $2$ 座桥，$B$ 与 $C$ 间有 $2$ 座桥；
* $C$ 与 $D$ 间有 $1$ 座桥，$A$ 与 $D$ 间有 $1$ 座桥，$B$ 与 $D$ 间有 $1$ 座桥。

清点四个顶点的度数：

$$
\deg(A) = 3, \qquad \deg(B) = 3, \qquad \deg(C) = 5, \qquad \deg(D) = 3.
$$

**四个顶点竟然全是奇度顶点！**

现在想象你真的在哥尼斯堡城里散步，目标是走完一条**欧拉回路**：

> [!note] 定义 1.1.1（欧拉回路与欧拉通路 / Eulerian Circuit & Trail）
> 设 $G = (V, E)$ 是有限无向（多重）图。
> * 若一条**闭迹（Closed Trail）**恰好经过 $G$ 中的**每一条边各一次**，称它为**欧拉回路（Eulerian Circuit）**；存在欧拉回路的图称为**欧拉图（Eulerian Graph）**。
> * 若一条**迹（Trail）**恰好经过 $G$ 中的**每一条边各一次**（允许起点 $\neq$ 终点），称它为**欧拉通路（Eulerian Trail）**。

**核心直觉——“进门必出门”的奇偶守恒**：
假设你成功走完了一条欧拉回路。随便盯住旅途中某座陆地 $v$：
* 如果 $v$ 是途经点，你**每一次**从某座桥踏上 $v$，就**必须**立刻从另一座尚未走过的桥离开 $v$！每路过一次，消耗掉 $v$ 处恰好 **$2$ 座桥**；
* 就算 $v$ 是起点（同时也是终点），你在旅途最开始从 $v$ **出发**的那座桥，恰好与旅途最末尾**回到** $v$ 的那座桥配成一对；中间每次路过 $v$ 又成对消耗 $2$ 座桥！

既然每条边只能走一次且全都要走完，**任何顶点上的桥必须能两两配对，度数必定是偶数！** 哥尼斯堡里足足有 4 块陆地的桥数是奇数，哪怕你是绝世天才，也永远绕不出欧拉回路（甚至连不要求回起点的欧拉通路也绝无可能——因为起点和终点最多只允许消化 **2 个** 奇度顶点！）。

> [!tip] 跨章节前瞻：欧拉定理是历史上第一个“好刻画（Good Characterization）”
> 注意欧拉定理的对称结构：
> * 如果有人声称图 $G$ 有欧拉回路，他只需把那条边序列拍在桌上，你花 $O(|E|)$ 时间一验便知真假（**存在性短凭证 / NP 视角**）；
> * 如果有人声称图 $G$ **没有**欧拉回路，他无需让你穷举所有排列——只需用手指着某一个奇度顶点（或两个不连通的非空边分量）说“看这里”，你花 $O(|V|+|E|)$ 时间同样一验便知（**不存在性短凭证 / co-NP 视角**）！
>
> Edmonds 深刻洞察到：离散优化中那些拥有多项式精确算法的瑰宝（欧拉图、最小生成树、最大流-最小割、二分匹配 Hall 定理、一般图匹配 Tutte 定理），几乎全都伴随着这样一座“非此即彼、双向可快速验证”的对偶桥！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 握手引理（Handshaking Lemma）：组合数学的“双击记账法”

在证明欧拉回路充要定理之前，先证明图论里的第一块基石——**握手引理**。它在整个离散优化里反复出现（比如用来证任意图中奇度顶点数必为偶数，从而让“中国邮递员”总能把奇度路口两两配对！）。

> [!abstract] 定理 1.1.1（握手引理 / Handshaking Lemma）
> 对任意有限无向（多重）图 $G = (V, E)$，所有顶点的度数之和等于边数的两倍：
>
> $$
> \sum_{v \in V} \deg(v) = 2|E|.
> $$
>
> **推论**：任意有限无向（多重）图中，度数为奇数的顶点个数必为**偶数**。

> [!tip] 草稿思维（Scratchwork：算两次 / Double Counting）
> 想象一场酒会上，大家互相握手：
> * 按**人头**统计每个人握了几次手再加总，得到左边 $\sum_{v \in V} \deg(v)$；
> * 按**握手事件**统计——每发生一次握手（每条边 $e \in E$），恰好涉及两只手（两个端点；即使是自环也占同一顶点的 $2$ 个端点份额），于是总次数必然等于 $2|E|$！
> * 既然总和 $2|E|$ 是偶数，把顶点拆成偶度组 $V_{\text{even}}$ 和奇度组 $V_{\text{odd}}$：偶度组之和必为偶数，因此奇度组之和也必须是偶数——一群奇数加起来得偶数，它们的**个数**只能是偶数！

> [!example]- 正式证明（点击展开自测）
> 定义“顶点-边端关联对”集合 $I = \{(v, e, \text{end})\}$（对每条普通边 $e = \{u, w\}$ 计入 $(u, e)$ 与 $(w, e)$ 各一次；对每条在 $v$ 处的自环 $e$ 计入两个关联端份额）。我们用两种方式计数 $|I|$：
> 1. **按顶点分组计数**：根据度数定义，每个顶点 $v \in V$ 恰好贡献 $\deg(v)$ 个关联端，因此 $|I| = \sum_{v \in V} \deg(v)$。
> 2. **按边分组计数**：每条边 $e \in E$（无论是普通边还是自环）恰好贡献 $2$ 个关联端，因此 $|I| = 2|E|$。
>
> 由此即得 $\sum_{v \in V} \deg(v) = 2|E|$。
>
> **推论的证明**：将顶点集划分为偶度顶点集 $V_{\text{even}}$ 与奇度顶点集 $V_{\text{odd}}$：
>
> $$
> \sum_{v \in V_{\text{odd}}} \deg(v) = 2|E| - \sum_{v \in V_{\text{even}}} \deg(v).
> $$
>
> 右侧两项均为偶数，故左侧 $\sum_{v \in V_{\text{odd}}} \deg(v)$ 为偶数。对每个 $v \in V_{\text{odd}}$ 均有 $\deg(v) \equiv 1 \pmod 2$，于是
>
> $$
> |V_{\text{odd}}| \equiv \sum_{v \in V_{\text{odd}}} \deg(v) \equiv 0 \pmod 2,
> $$
>
> 即奇度顶点个数必为偶数。 $\blacksquare$

---

### 4.2 欧拉回路充要定理（Euler-Hierholzer 定理）

历史小插曲：欧拉在 1736 年严密证明了“必要条件（所有顶点偶度）”，并直觉性地断言它是充分的，但直到 **137 年后的 1873 年**，才由德国年轻数学家 **Carl Hierholzer** 的遗作给出了世界上第一个完整、构造性的充分性证明——这个证明本身就是现代最高效的线性时间 $O(|V| + |E|)$ **Hierholzer 算法**！

> [!abstract] 定理 1.1.2（欧拉回路充要定理 / Euler-Hierholzer Theorem）
> 设 $G = (V, E)$ 是一个非空有限无向（多重）图，且 $G$ 连通（或更一般地，忽略孤立点后所有含边顶点构成单一连通分量）。则 $G$ 存在**欧拉回路**，**当且仅当** $G$ 中每个顶点的度数都是偶数。

> [!tip] 草稿思维（Scratchwork：为何“蒙头瞎走不回头”不会把自己走死？）
> * **必要性（$\Rightarrow$）** 刚才直觉已经水到渠成：沿着欧拉回路走一圈，每经过一个顶点就“进 $1$ 条边 + 出 $1$ 条边”成对消耗 $2$ 度，故所有顶点必为偶度。
> * **充分性（$\Leftarrow$，Hierholzer 闭环拼接大法）**：假如所有顶点都是偶度，怎么把整张图拼成一条欧拉回路？
>   1. **第一步（绝不卡死在半路）**：任选一个有边的起点 $v_0$，只要当前脚下还有没走过的边，就**随便挑一条走下去**（走过即划掉），直到无路可走为止。停下的瞬间，你在哪里？**你不可能卡死在任何其他顶点 $u \neq v_0$！** 为什么？因为每当你走进 $u$ 的那一瞬间，你之前经过 $u$ 都是成对消耗偶数条边，再加上刚刚进门这一条，总共消耗了**奇数条边**；但 $u$ 原来的总度数是**偶数**，所以 $u$ 处一定还剩至少 $1$ 条未走过的边让你离开！唯一可能“弹尽粮绝”停下来的地方，只有起点 $v_0$ 本身（因为出发时先白白消耗了 $1$ 条出边）！这样你就白捡了一条闭迹 $C_1$！
>   2. **第二步（如果还没走完，从伤口处接一条新环！）**：若 $C_1$ 已经包揽全图所有边，收工！否则，把 $C_1$ 的边从图里全擦掉，剩下余图 $G' = (V, E \setminus E(C_1))$。
>      * 由于原图 $G$ 连通，余图里剩下的未走之边一定不能完全飘在天外——必然存在某个顶点 $w \in C_1$ 在余图 $G'$ 里还有未走的边（否则 $C_1$ 的顶点集与外部彻底断联，违背连通性！）。
>      * 关键奇迹：擦掉一条闭迹 $C_1$ 后，**每个顶点在 $C_1$ 中消耗的边数全是偶数**，所以余图 $G'$ 中**每一个顶点的度数依然全是偶数！**
>      * 于是从 $w$ 出发，在余图 $G'$ 里重复第一步“蒙头瞎走”，必能再捡回一条在 $w$ 闭合且与 $C_1$ 边不相交的新闭迹 $C_2$！
>   3. **第三步（环环相嵌 / Splicing）**：走到 $C_1$ 上的 $w$ 点时，先拐进去把整个 $C_2$ 绕完回到 $w$，再接着走完 $C_1$ 剩下的路！这样得到一条严格更长的闭迹 $C_{\text{new}} = C_1 \oplus_w C_2$。因为边总数 $|E|$ 有限，每拼一次边数至少严格 $+1$，有限步内必吞并全图所有边，化为欧拉回路！

> [!example]- 正式证明（点击展开自测）
> **（$\Rightarrow$ 必要性）**
> 设 $T = (v_0, e_1, v_1, \dots, e_m, v_m)$ 是 $G$ 的一条欧拉回路（其中 $v_m = v_0$，$m = |E|$，$e_1, \dots, e_m$ 恰好是 $E$ 的全体边且互不重复）。考察任意顶点 $v \in V$：
> * 每次 $v$ 作为中间顶点 $v_i$（$1 \le i \le m-1$）出现时，边 $e_i$ 与 $e_{i+1}$ 分别贡献 $1$ 个与 $v$ 关联的端份额（若其中某条是自环，则该自环的两端分属离开与进入，同样精准计入 $2$ 个端份额），共贡献 $2$；
> * 若 $v = v_0 = v_m$，起始边 $e_1$ 的始端与终结边 $e_m$ 的末端合在一起再贡献 $2$。
>
> 由于每条边恰好出现在 $T$ 中一次，设 $v$ 作为中间顶点出现 $k_v$ 次，则当 $v \neq v_0$ 时 $\deg(v) = 2k_v$，当 $v = v_0$ 时 $\deg(v_0) = 2k_{v_0} + 2$。无论哪种情况，$\deg(v)$ 均为偶数。
>
> **（$\Leftarrow$ 充分性，构造性极大闭迹 / Hierholzer 证明）**
> 若 $E = \emptyset$，单点空闭迹平凡成立。现设 $|E| \ge 1$ 且所有非孤立顶点位于同一连通分量，且 $\forall v \in V$，$\deg(v)$ 为偶数。
>
> **引理（任意全偶度非空子图必含非空闭迹）**：设 $H = (V, E_H)$ 是任意有限无向多重图，满足 $|E_H| \ge 1$ 且 $\forall v \in V$，$\deg_H(v)$ 为偶数。从任意满足 $\deg_H(v_0) \ge 2$ 的顶点 $v_0$ 出发，取一条**边数极大**的迹 $P = (v_0, e_1, v_1, \dots, e_r, v_r)$（因其不能再延长，$v_r$ 在 $H \setminus E(P)$ 中无关联边）。我们断言必有 $v_r = v_0$：
> * 反证：若 $v_r \neq v_0$，则迹 $P$ 经过 $v_r$ 时，此前每次“进出”消耗偶数条边，最后一步抵达 $v_r$ 再消耗 $1$ 条边，故 $P$ 中与 $v_r$ 关联的端份额为奇数。由于 $\deg_H(v_r)$ 为偶数，在 $H \setminus E(P)$ 中至少还存在一条与 $v_r$ 关联的未用边 $e_{r+1}$，可将 $P$ 继续延长，与 $P$ 的极大性矛盾！
> * 故 $v_r = v_0$，即 $P$ 是一条含至少 $1$ 条边的闭迹。
>
> **主证明**：在 $G$ 的所有闭迹中，因为 $|E|$ 有限，必存在一条**包含边数最多**的闭迹 $C^*$（由上述引理，$|E(C^*)| \ge 1$）。我们断言 $E(C^*) = E$，即 $C^*$ 就是欧拉回路。
>
> 反证：假设余边集 $E' = E \setminus E(C^*) \neq \emptyset$，记余图 $H = (V, E')$。
> 1. **存在公共衔接点**：记 $V(C^*)$ 为 $C^*$ 经过的顶点集。因为 $G$ 忽略孤立点后连通，$E(C^*)$ 与 $E'$ 均为非空边集，它们不可能落在互不接触的顶点集合上——必存在至少一条余边 $e' \in E'$ 至少有一个端点 $w \in V(C^*)$（否则 $V(C^*)$ 与 $V \setminus V(C^*)$ 之间无边相连，违背非孤立顶点连通性）。故 $\deg_H(w) \ge 1$。
> 2. **余图保持全偶度**：对任意顶点 $v \in V$，由必要性证明可知闭迹 $C^*$ 消耗 $v$ 的度数 $\deg_{C^*}(v)$ 必为偶数，因此 $\deg_H(v) = \deg_G(v) - \deg_{C^*}(v)$ 仍为偶数。特别地，$\deg_H(w) \ge 2$。
> 3. **拼接产生更长闭迹**：对余图 $H$ 与起点 $w$ 应用上述引理，得到一条位于 $H$ 中、起止于 $w$ 且至少含 $1$ 条边的闭迹 $C'$（满足 $E(C') \cap E(C^*) = \emptyset$）。将 $C^*$ 在顶点 $w$ 处切开为 $C^* = P_1 \circ P_2$（其中 $P_1$ 从 $v_0$ 到 $w$，$P_2$ 从 $w$ 回到 $v_0$），构造新闭迹
>
> $$
> C_{\text{new}} = P_1 \circ C' \circ P_2.
> $$
>
>    由于 $E(C')$ 与 $E(C^*)$ 不相交，$C_{\text{new}}$ 仍是合法闭迹，且边数 $|E(C_{\text{new}})| = |E(C^*)| + |E(C')| > |E(C^*)|$，这与 $C^*$ 的极大性矛盾！
>
> 因此 $E(C^*) = E$，$C^*$ 即为所求欧拉回路。 $\blacksquare$

立即可得著名的**半欧拉图推论**，彻底盖棺定论哥尼斯堡七桥问题：

> [!abstract] 推论 1.1.3（欧拉通路充要判据 / Half-Eulerian Criterion）
> 设 $G = (V, E)$ 忽略孤立点后连通。则 $G$ 存在起点与终点不同的**开欧拉通路**，**当且仅当** $G$ 恰好有 **$2$ 个奇度顶点**（且任意开欧拉通路必以这两个奇度顶点为起点与终点）。

> [!example]- 推论证明（加一条虚拟边秒杀！点击展开）
> * （$\Rightarrow$）若存在从 $s$ 到 $t$（$s \neq t$）的欧拉通路，在 $s$ 与 $t$ 之间临时加一条虚拟边 $e_{\text{vir}}$，得到的新图 $G + e_{\text{vir}}$ 立刻拥有一条欧拉回路；由定理 1.1.2，$G + e_{\text{vir}}$ 所有顶点偶度，拿掉 $e_{\text{vir}}$ 后，原图 $G$ 中恰有 $s, t$ 为奇度顶点，其余全为偶度。
> * （$\Leftarrow$）若 $G$ 恰有 $2$ 个奇度顶点 $s, t$，连上虚拟边 $e_{\text{vir}} = \{s, t\}$ 后所有顶点变为偶度且仍连通；由定理 1.1.2，$G + e_{\text{vir}}$ 有欧拉回路，从中删去 $e_{\text{vir}}$ 即得原图 $G$ 上以 $s, t$ 为端点的开欧拉通路！ $\blacksquare$

---

## 5. 现实应用与计算建模：哥尼斯堡七桥与城市扫雪车 Hierholzer 实战

欧拉回路绝非博物馆里的智力玩具，它在现代工业与生命科学里至少撑起了两大明星应用：

1. **城市扫雪车、环卫清扫与“中国邮递员问题（Chinese Postman Problem）”**：
   1962 年，中国数学家**管梅谷**在研究邮递员投递路线时提出：如果城市街道图存在奇度路口（比如丁字路口），无法不走回头路地走遍所有街道，那么**最少要重复走（空驶/复行）多少总里程**，才能覆盖所有街道并回到邮局？
   答案美得惊人：**把所有奇度路口（由握手引理，必有偶数个！）拿出来，利用最短路距离求一个最小权完美匹配（[[do-ch03-s03-general-matching-and-edmonds-blossom|第 3.3 节]]），把匹配对应的路径复行一次（变成平行边）**——所有路口度数立刻全变偶数，接着跑一遍线性时间的 **Hierholzer 算法**，直接吐出全局最优扫雪/邮递路线！
2. **DNA 基因组测序拼接（化 NP-难为线性时间的神来之笔）**：
   测序仪把一条长达数亿碱基的 DNA 剪成无数短片段（reads）。如果把每个片段当**顶点**、把重叠当边，重构基因组就要找**哈密顿通路（NP-完全，算不动！）**；1995 年生物信息学家 **Pavel Pevzner** 天才地翻转视角：构造 **de Bruijn 图**，把每个长度 $k$ 的片段当成**有向边**（连接其 $k-1$ 前缀与 $k-1$ 后缀顶点）——基因拼接瞬间变成了**有向图上的欧拉通路**，线性时间秒解！（这就是现代测序拼接器的核心数学引擎！）

### Python 实战：哥尼斯堡七桥检验 + 城市扫雪车路网欧拉化与手写 Hierholzer 算法

下面我们用 `networkx.MultiGraph` 精确复原 1736 年哥尼斯堡七桥图、验证握手引理与加桥修复方案；接着在一个 8 路口城市街区路网上完成奇度路口欧拉化，亲手实现栈版 $O(|V|+|E|)$ **Hierholzer 算法**并与 `nx.eulerian_circuit` 交叉验证：

```python
import networkx as nx
import matplotlib.pyplot as plt

# =========================================================
# 实验 1：哥尼斯堡七桥多重图建模与欧拉判据检验
# =========================================================
K = nx.MultiGraph()
# 四个陆地区域：A=北岸, B=南岸, C=克奈普霍夫岛(中岛), D=洛姆泽岛(东岛)
bridges = [
    ("A", "C", "桥1(克雷默桥)"),
    ("A", "C", "桥2(铁匠桥)"),
    ("B", "C", "桥3(绿桥)"),
    ("B", "C", "桥4(科特尔桥)"),
    ("C", "D", "桥5(蜂蜜桥)"),
    ("A", "D", "桥6(木桥)"),
    ("B", "D", "桥7(高桥)"),
]
for u, v, name in bridges:
    K.add_edge(u, v, name=name)

deg_dict = dict(K.degree())
odd_nodes = [v for v, d in deg_dict.items() if d % 2 == 1]

print("=== 1. 哥尼斯堡七桥图（1736）检验 ===")
print("  各区域度数:", deg_dict)
print(f"  度数总和 = {sum(deg_dict.values())},  2*|E| = {2 * K.number_of_edges()}  (握手引理验证通过)")
print(f"  奇度顶点数 = {len(odd_nodes)} -> {odd_nodes}")
print(f"  存在欧拉回路? {nx.is_eulerian(K)}")
print(f"  存在欧拉通路? {nx.has_eulerian_path(K)}")

# 加桥修复：增建 1 座桥 (A-B) 得半欧拉图，再增建 1 座桥 (C-D) 得欧拉图
K_one = K.copy()
K_one.add_edge("A", "B", name="新桥8(南北跨江桥)")
K_two = K_one.copy()
K_two.add_edge("C", "D", name="新桥9(双岛复线桥)")
print(f"  [+1桥 A-B] 奇度顶点 = {[v for v, d in K_one.degree() if d % 2 == 1]}, "
      f"欧拉通路={nx.has_eulerian_path(K_one)}, 欧拉回路={nx.is_eulerian(K_one)}")
print(f"  [+2桥 C-D] 奇度顶点 = {[v for v, d in K_two.degree() if d % 2 == 1]}, "
      f"欧拉通路={nx.has_eulerian_path(K_two)}, 欧拉回路={nx.is_eulerian(K_two)}")

# =========================================================
# 实验 2：手写 Hierholzer 线性时间欧拉回路算法（支持多重边）
# =========================================================
def hierholzer_eulerian_circuit(graph, start=None):
    """在欧拉多重图上以 O(|V| + |E|) 时间构造欧拉回路（返回边序列）。"""
    adj = {v: [] for v in graph.nodes()}
    used = {}
    for eid, (u, v, key) in enumerate(graph.edges(keys=True)):
        adj[u].append((v, eid))
        adj[v].append((u, eid))
        used[eid] = False

    if start is None:
        start = next(v for v in graph.nodes() if len(adj[v]) > 0)

    stack = [(start, None)]  # (当前顶点, 进入该顶点的边 ID)
    circuit_edges = []

    while stack:
        u, _ = stack[-1]
        while adj[u] and used[adj[u][-1][1]]:
            adj[u].pop()
        if adj[u]:
            v, eid = adj[u].pop()
            used[eid] = True
            stack.append((v, eid))
        else:
            node, in_eid = stack.pop()
            if in_eid is not None:
                prev_node = stack[-1][0]
                circuit_edges.append((prev_node, node, in_eid))

    circuit_edges.reverse()
    return circuit_edges

# 构造 8 路口 2x4 城市街区路网（10 条街道，存在 4 个奇度路口 N1, N2, N5, N6）
Snow = nx.MultiGraph()
streets = [
    ("N0", "N1"), ("N1", "N2"), ("N2", "N3"),
    ("N0", "N4"), ("N1", "N5"), ("N2", "N6"), ("N3", "N7"),
    ("N4", "N5"), ("N5", "N6"), ("N6", "N7"),
]
for u, v in streets:
    Snow.add_edge(u, v)

raw_odd = sorted(v for v, d in Snow.degree() if d % 2 == 1)
print("\n=== 2. 城市扫雪车路网欧拉化与 Hierholzer 算法验证 ===")
print(f"  原始街区街道数 = {Snow.number_of_edges()}, 奇度路口 = {raw_odd} (无法一笔画回库)")

# 欧拉化（中国邮递员思想）：将奇度路口就近配对 (N1-N2) 与 (N5-N6) 复行一次
Snow_euler = Snow.copy()
Snow_euler.add_edge("N1", "N2")
Snow_euler.add_edge("N5", "N6")
print(f"  欧拉化复行 2 条联络街后总边数 = {Snow_euler.number_of_edges()}")
print("  欧拉化后各路口度数:", dict(Snow_euler.degree()))

my_circuit = hierholzer_eulerian_circuit(Snow_euler, start="N0")
nx_circuit = list(nx.eulerian_circuit(Snow_euler, source="N0"))

# 严格校验：覆盖全部 12 条边（含复行平行边）、无重复边、首尾闭合于车库 N0
assert len(my_circuit) == Snow_euler.number_of_edges()
assert len({eid for _, _, eid in my_circuit}) == Snow_euler.number_of_edges()
assert my_circuit[0][0] == my_circuit[-1][1] == "N0"
for i in range(len(my_circuit) - 1):
    assert my_circuit[i][1] == my_circuit[i + 1][0]

route_nodes = [my_circuit[0][0]] + [v for _, v, _ in my_circuit]
print(f"  手写 Hierholzer 回路边数 = {len(my_circuit)}, NetworkX 回路边数 = {len(nx_circuit)}")
print("  完整扫雪车巡检闭环:", " -> ".join(route_nodes))

# =========================================================
# 实验 3：可视化哥尼斯堡七桥图与城市扫雪车欧拉化巡检图
# =========================================================
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

# 左图：哥尼斯堡七桥图（标红奇度节点）
pos_k = {"A": (0.0, 1.0), "B": (0.0, -1.0), "C": (-0.4, 0.0), "D": (1.0, 0.0)}
ax = axes[0]
nx.draw_networkx_nodes(K, pos_k, ax=ax, node_color="crimson", node_size=900)
nx.draw_networkx_labels(
    K, pos_k, ax=ax,
    labels={v: f"{v}\ndeg={K.degree(v)}" for v in K.nodes()},
    font_color="white", font_size=9, font_weight="bold",
)
rads = {}
for u, v, key in K.edges(keys=True):
    pair = tuple(sorted((u, v)))
    idx = rads.get(pair, 0)
    rads[pair] = idx + 1
    rad = 0.0 if idx == 0 else (0.28 if idx % 2 == 1 else -0.28)
    ax.annotate(
        "", xy=pos_k[v], xytext=pos_k[u],
        arrowprops=dict(arrowstyle="-", color="steelblue", lw=2.0,
                        connectionstyle=f"arc3,rad={rad}"),
    )
ax.set_title("Konigsberg 7 Bridges (4 Odd Vertices -> Impossible)")
ax.axis("off")

# 右图：欧拉化后的扫雪车路网（橙色虚弧标出复行的 2 条平行边）
pos_s = {
    "N0": (0, 1), "N1": (1, 1), "N2": (2, 1), "N3": (3, 1),
    "N4": (0, 0), "N5": (1, 0), "N6": (2, 0), "N7": (3, 0),
}
ax2 = axes[1]
nx.draw_networkx_nodes(Snow_euler, pos_s, ax=ax2, node_color="seagreen", node_size=750)
nx.draw_networkx_labels(
    Snow_euler, pos_s, ax=ax2,
    labels={v: f"{v}\nd={Snow_euler.degree(v)}" for v in Snow_euler.nodes()},
    font_color="white", font_size=8.5, font_weight="bold",
)
seen = {}
for u, v, key in Snow_euler.edges(keys=True):
    pair = tuple(sorted((u, v)))
    idx = seen.get(pair, 0)
    seen[pair] = idx + 1
    rad = 0.0 if idx == 0 else 0.30
    color = "darkorange" if idx > 0 else "dimgray"
    style = "--" if idx > 0 else "-"
    ax2.annotate(
        "", xy=pos_s[v], xytext=pos_s[u],
        arrowprops=dict(arrowstyle="-", color=color, lw=2.2, ls=style,
                        connectionstyle=f"arc3,rad={rad}"),
    )
ax2.set_title("Eulerized Snowplow Grid (10 Streets + 2 Deadheads)")
ax2.axis("off")

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 1. 哥尼斯堡七桥图（1736）检验 ===
  各区域度数: {'A': 3, 'C': 5, 'B': 3, 'D': 3}
  度数总和 = 14,  2*|E| = 14  (握手引理验证通过)
  奇度顶点数 = 4 -> ['A', 'C', 'B', 'D']
  存在欧拉回路? False
  存在欧拉通路? False
  [+1桥 A-B] 奇度顶点 = ['C', 'D'], 欧拉通路=True, 欧拉回路=False
  [+2桥 C-D] 奇度顶点 = [], 欧拉通路=True, 欧拉回路=True

=== 2. 城市扫雪车路网欧拉化与 Hierholzer 算法验证 ===
  原始街区街道数 = 10, 奇度路口 = ['N1', 'N2', 'N5', 'N6'] (无法一笔画回库)
  欧拉化复行 2 条联络街后总边数 = 12
  欧拉化后各路口度数: {'N0': 2, 'N1': 4, 'N2': 4, 'N3': 2, 'N4': 2, 'N5': 4, 'N6': 4, 'N7': 2}
  手写 Hierholzer 回路边数 = 12, NetworkX 回路边数 = 12
  完整扫雪车巡检闭环: N0 -> N4 -> N5 -> N6 -> N7 -> N3 -> N2 -> N6 -> N5 -> N1 -> N2 -> N1 -> N0
```

> [!important] 为什么栈版 Hierholzer 算法能做到严格 $O(|V| + |E|)$ 线性时间？
> 仔细看 `hierholzer_eulerian_circuit` 的核心循环：每条边只会被弹出一次并标记 `used[eid] = True`，回溯退栈时自然实现了“遇到死胡同（走完一条局部子环）就把该边记入结果，然后退回有剩余出边的衔接点 $w$ 把新子环自动嵌进原环里”！无需任何昂贵的链表剪切或重复扫描，这就是数学构造性证明直接化身为工业级算法的极致美感。

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（哥尼斯堡市政改造）** 回到 1736 年的哥尼斯堡七桥图（度数 $3, 3, 5, 3$）：
   * (a) 如果市政府经费紧张，**只能拆除（或新建）$1$ 座桥**，能让市民走出“不要求回起点”的欧拉通路吗？如果能，起点和终点分别在哪里？
   * (b) 二战轰炸摧毁了哥尼斯堡七桥中的两座桥（具体地，连接 $A\text{-}C$ 的其中一座桥和连接 $B\text{-}C$ 的其中一座桥被毁）。算一算战后剩下的“五桥图”各区域度数，验证此时市民竟然可以走出一条欧拉通路！
2. **（有向图的欧拉回路判据）** 设 $D = (V, A)$ 是无孤立点的有向（多重）图，记 $\deg^+(v)$ 为出度、$\deg^-(v)$ 为入度。猜想并简述 $D$ 存在有向欧拉回路的充要条件（注意：单靠每个顶点 $\deg^+(v) = \deg^-(v)$ 够吗？还需要什么连通性条件？）。
   > [!tip]- 思路提示
   > 充要条件是：（1）每个顶点满足入度等于出度 $\deg^+(v) = \deg^-(v)$；（2）底图弱连通（事实上在条件 1 成立时，弱连通自动等价于强连通！）。这也正是 DNA 测序 de Bruijn 图的理论地基。

### B. 严格证明

3. **（握手引理的两大经典推论）**
   * (a) 证明：在任意一场有 $n \ge 2$ 人参加的聚会中（握手关系对称、无人与自己握手、两人至多握一次手），必有至少两个人握手的次数完全相同。
   * (b) 证明：若有限简单图 $G$ 中每个顶点的度数都满足 $\deg(v) \ge 2$，则 $G$ 中必定包含至少一个简单圈（提示：取一条极大简单路径，考察其端点的所有邻居！）。
4. **（欧拉回路 $\neq$ 哈密顿回路的构造反例）** 欧拉回路要求每条**边**恰好一次（多项式可解），哈密顿回路要求每个**顶点**恰好一次（NP-完全）。请分别构造一个尽量小的连通简单图：
   * (a) 存在欧拉回路，但**不存在**哈密顿回路；
   * (b) 存在哈密顿回路，但**不存在**欧拉回路。
   > [!tip]- 思路提示
   > (a) 两个三角形共享一个公共顶点组成的“蝴蝶结”图（$5$ 个顶点，度数 $2,2,4,2,2$）：全偶度故有欧拉回路，但任何闭合路线想跨过中心割点两次，绝无哈密顿回路！(b) 四个顶点的完全图 $K_4$（每个顶点度数为 $3$）：随便绕一圈都是哈密顿回路，却全是奇度顶点，没有欧拉回路！

### C. Python 建模实验

5. **迷你 DNA 基因测序拼接（de Bruijn 图有向欧拉通路）**：
   取一段目标 DNA 序列（例如 `S = "ATGGCGTGCAATGG"`），将其切分为所有长度为 $k = 4$ 的子串（$4$-mers：`ATGG`, `TGGC`, ...）并随机打乱顺序。编写 Python 脚本：
   * 把每个 $4$-mer 建成一条有向边 `kmer[:-1] -> kmer[1:]`，构造 `nx.MultiDiGraph`；
   * 检验起止顶点满足 $\deg^+(s) - \deg^-(s) = 1$、$\deg^-(t) - \deg^+(t) = 1$，其余点入度等于出度；
   * 用有向版 Hierholzer 算法（或 `nx.eulerian_path`）把打乱的碎片无损拼接回原始 DNA 序列！

---

## 下节预告

刚才我们领略了“边可以局部配对”带来的线性时间奇迹。但更多时候，我们不只想把图走一遍，而是要给每条边贴上**造价（权重）**，用**最少的钱**把所有城市连通起来——这就是**最小生成树（Minimum Spanning Tree）**。令人费解的是：绝大多数优化问题里“只看眼前最便宜”的**贪心算法**都会撞得头破血流，为什么在最小生成树里贪心竟然能 **100% 精确命中全局最优**？下一节 [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees|第 1.2 节：图、树与最小生成树]] 将用**割性质与交换论证**彻底揭开这个秘密！
