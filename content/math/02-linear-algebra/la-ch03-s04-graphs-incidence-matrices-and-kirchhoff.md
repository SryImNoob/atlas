---
title: "3.4 图关联矩阵与基尔霍夫定律"
book: linear-algebra
part: "Part I"
chapter: "03"
section: "04"
type: section
mastery: todo
aliases:
  - "Incidence Matrix"
  - "Kirchhoff's Laws"
  - "KCL"
  - "KVL"
  - "Euler's Formula"
  - "Graph Laplacian"
  - "Weighted Graph Laplacian"
  - "图关联矩阵"
  - "基尔霍夫定律"
  - "欧拉公式"
  - "图拉普拉斯矩阵"
  - "网络守恒方程"
prerequisites:
  - "[[la-ch03-s02-independence-span-and-basis]]"
  - "[[la-ch03-s03-rank-nullity-and-four-subspaces]]"
bridges:
  - "[[la-ch14-s01-spectral-graph-theory-and-laplacian]]"
  - "[[do-ch01-s02-graphs-trees-and-minimum-spanning-trees]]"
  - "[[do-ch02-s03-min-cost-flow-and-network-simplex]]"
  - "[[do-ch05-s02-total-unimodularity-and-hoffman-kruskal]]"
tags:
  - math/linear-algebra
  - math/graphs
  - math/incidence-matrix
  - math/kirchhoff
  - math/laplacian
updated: 2026-12-12
---

# 第 3 章 第 4 节：图关联矩阵与基尔霍夫定律——四个基本子空间的物理化身（Graphs, Incidence Matrices & Kirchhoff's Laws）

> [!quote] Gilbert Strang（*Introduction to Linear Algebra*，Graphs and Networks）
> “在应用数学的浩瀚矩阵海洋里，**有向图的关联矩阵 $A$** 无疑是最重要的一类矩阵：它全篇只由 $+1, -1, 0$ 三个数字拼成，却把图论拓扑、欧拉公式、电路基尔霍夫定律、乃至弹性结构力学和流体网络守恒，严丝合缝地塞进了四个基本子空间里。”

---

## 1. 历史与现实引子：21 岁大学生在哥尼斯堡点燃的跨界革命

1845 年，普鲁士哥尼斯堡大学（正是欧拉百年之前解开七桥问题的那座古城！）的一间物理研讨室里，年仅 21 岁的大学生 **古斯塔夫·基尔霍夫（Gustav Robert Kirchhoff, 1824–1887）** 正在研究复杂铜线网络中的电流分布。他在一篇学生论文的附录里，用极其洗练的语言写下了统治今天每一块集成电路、每一座国家电网的两条基本自然法则：
* **基尔霍夫电流定律（KCL）**：流入任一节点的电流总和必须等于流出该节点的电流总和（电荷既不凭空产生，也不凭空消失）；
* **基尔霍夫电压定律（KVL）**：沿着电路中任意一条闭合回路走一圈，各支路电压降的代数和恒等于零（电势是单值势函数，绕一圈回到原点电势差必归零）。

两年后（1847 年），基尔霍夫更进一步发表了传世名作《关于决定电流在线性导体系统中分布的方程组之解》（*Über die Auflösung der Gleichungen...*）——为了搞清楚电路里到底有多少条“真正独立的回路方程”，他顺手发明了图论中两大核心概念：**生成树（Spanning Tree）**与**基本圈（Fundamental Cycles）**！可以说，现代代数图论（Algebraic Graph Theory）正是诞生在一张电路草图之上！

整整一个半世纪之后，Gilbert Strang 把基尔霍夫 1847 年的发现与 [[la-ch03-s03-rank-nullity-and-four-subspaces|第 3.3 节]] 的四个基本子空间完美对接：只要把一张有 $n$ 个节点、$m$ 条支路的网络写成 $m \times n$ 的**节点-边关联矩阵 $A$**：
1. 四个基本子空间不再是冰冷的抽象集合，而是**电势自由度、生成树、独立回路电流与全球电流守恒律**！
2. 零空间维数公式 $\dim \mathcal{N}(A^T) = m - n + c$ 对平面图一改写，竟能**三行秒杀欧拉多面体公式 $V - E + F = 2$**！
3. 把 KVL、欧姆定律与 KCL 串成一条链，立刻喷涌出贯穿图神经网络、谱聚类（[[la-ch14-s01-spectral-graph-theory-and-laplacian|第 14.1 节]]）与网络流优化（[[do-ch02-s03-min-cost-flow-and-network-simplex|《离散优化》第 2.3 节]]）的超级主方程——**加权图拉普拉斯方程 $A^T C A x = f$**！

---

## 2. 背景补给站：有向图、生成树、平面图与直流电路基础

> [!info]- 背景补给（图论与直流电路速查）：阅读本节前确认这 4 项约定
> 1. **有向图与连通分量（衔接 [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees|《离散优化》第 1.2 节]]）**：设 $G = (V, E)$ 是有 $n = |V|$ 个顶点（节点）和 $m = |E|$ 条有向边（支路）的有限图（不含自环）。忽略箭头方向后得到底层无向图：若把所有顶点按“能否沿无向路径互相抵达”划分成互不连通的极大连通子图，其块数记为**连通分量数 $c$**（连通图即 $c = 1$）。
> 2. **树、森林与生成树**：不含任何圈（Cycle）的无向图称为**森林（Forest）**；连通且无圈的图称为**树（Tree）**。一棵有 $n$ 个顶点的树恰好有 $n - 1$ 条边；包含图 $G$ 全部顶点的极大无圈边子集称为**生成森林（Spanning Forest）**（连通图时即**生成树 / Spanning Tree**），边数恒为 $n - c$。
> 3. **平面图与面数 $F$**：能画在平面上且任意两条边除公共端点外互不相交的连通图称为**平面图（Planar Graph）**。这些边把整个平面切割成若干互不相交的连通区域，称为**面（Faces）**——总数 $F$ 既包括所有有界内部网格，也包括包围全图的 **1 个无界外部面**！
> 4. **直流电阻电路物理量**：
>    * 节点电势向量 $x = (x_1, \dots, x_n)^T \in \mathbb{R}^n$（单位：伏特 $\text{V}$）；
>    * 支路电压降向量 $e = (e_1, \dots, e_m)^T \in \mathbb{R}^m$（沿支路 $u \to v$ 的电势跌落 $e_k = x_u - x_v$）；
>    * 支路电流向量 $y = (y_1, \dots, y_m)^T \in \mathbb{R}^m$（单位：安培 $\text{A}$；若 $y_k > 0$ 表示电流沿规定方向 $u \to v$ 流动，$y_k < 0$ 表示实际反向流动）；
>    * 电阻与电导：第 $k$ 条支路电阻 $R_k > 0$（欧姆 $\Omega$），电导 $c_k = 1/R_k > 0$（西门子 $\text{S}$），拼成正对角矩阵 $C = \operatorname{diag}(c_1, \dots, c_m)$。

---

## 3. 直觉与核心定义：关联矩阵 $A$ 与物理定律的矩阵译码

### 3.1 有向图的节点-边关联矩阵（Incidence Matrix）

怎么把一张画在纸上的拓扑网络变成矩阵？只需给每条边任意指定一个正方向（箭头从起点 $u$ 指向终点 $v$），然后**每一条边写成矩阵的一行，每一个节点对应矩阵的一列**！

> [!note] 定义 3.4.1（边-节点关联矩阵 / Edge-Node Incidence Matrix）
> 设 $G = (V, E)$ 是含 $n$ 个节点（编号 $1, \dots, n$）与 $m$ 条有向边（编号 $e_1, \dots, e_m$，无自环）的有向图。定义其**关联矩阵** $A \in \mathbb{R}^{m \times n}$ 的第 $k$ 行（对应有向边 $e_k = (u \to v)$）为：
>
> $$
> A_{kj} := \begin{cases} +1, & j = u \;\; (\text{边 } e_k \text{ 的起点 / 尾节点}), \\ -1, & j = v \;\; (\text{边 } e_k \text{ 的终点 / 头节点}), \\ 0, & \text{其他节点 } j \notin \{u, v\}. \end{cases}
> $$

> [!tip] 符号约定说明（无缝衔接 Strang 教材与《离散优化》网络流！）
> Gilbert Strang 的教材常用“离散梯度”符号 $A_{\text{Strang}} = -A$（起点 $-1$、终点 $+1$），于是欧姆定律带负号 $y = -C A_{\text{Strang}} x$。本节采用与物理电压降和 [[do-ch02-s03-min-cost-flow-and-network-simplex|《离散优化》最小费用流]] 完全一致的“**起点 $+1$、终点 $-1$**”约定：$A = -A_{\text{Strang}}$！
> * **优势一（零负号清爽公式！）**：电压降 $e = Ax$、欧姆定律 $y = Ce = CAx$、KCL $A^T y = f$（$f_i > 0$ 表示外部向节点 $i$ 注入电流）以及图拉普拉斯方程 $A^T C A x = f$ **全程没有任何多余负号**！
> * **优势二（结构 100% 等价！）**：因为 $A$ 与 $-A$ 具有**完全一模一样**的四个基本子空间与同一个加权拉普拉斯矩阵 $A^T C A = (-A)^T C (-A)$！

---

### 3.2 物理译码：把 $Ax$、$y = Ce$、$A^T y$ 瞬间翻译成电路三大定律

拿定义 3.4.1 的关联矩阵 $A$ 去做两次最普通的矩阵乘法，物理奇迹立刻浮现：

1. **乘以节点电势 $x$ $\implies$ 离散梯度与 KVL**：第 $k$ 条支路 $e_k = (u \to v)$ 上，

$$
(Ax)_k = (+1) x_u + (-1) x_v = x_u - x_v = e_k!
$$

   这正是沿支路 $u \to v$ 的**电压降（Potential Drop）**！反过来问：随便给一组各支路的电压降向量 $e \in \mathbb{R}^m$，它什么时候才来自某个真实存在的单值节点电势 $x$（即满足 **KVL**）？**当且仅当 $e = Ax$ 有解，也就是 $e \in \mathcal{C}(A)$！**

2. **乘以对角电导矩阵 $C$ $\implies$ 欧姆定律（本构关系 / Constitutive Law）**：电流从高电势流向低电势，大小等于电压降除以电阻（乘以电导）：

$$
y_k = \frac{x_u - x_v}{R_k} = c_k e_k \quad \Longleftrightarrow \quad y = C e = C A x.
$$

3. **转置 $A^T$ 乘以支路电流 $y$ $\implies$ 离散散度与 KCL**：由于 $A^T$ 的第 $i$ 行（即 $A$ 的第 $i$ 列）在所有**离开**节点 $i$ 的支路上是 $+1$、所有**进入**节点 $i$ 的支路上是 $-1$，故：

$$
(A^T y)_i = \sum_{e_k \text{ 离开 } i} y_k - \sum_{e_k \text{ 进入 } i} y_k = (\text{节点 } i \text{ 内部净流出电流})!
$$

   由**基尔霍夫电流定律（KCL）**，节点 $i$ 内部净流出电流必须精确等于外部电流源**注入**节点 $i$ 的电流 $f_i$：

$$
A^T y = f!
$$

   特别地，当没有任何外部电流源（$f = \mathbf{0}$）时，方程 $A^T y = \mathbf{0}$ 刻画的正是满足“每个节点流入 = 流出”的**纯内部环流（Loop Currents）**——它精准等于 $A$ 的**左零空间 $\mathcal{N}(A^T)$**！

4. **三律合体 $\implies$ 加权图拉普拉斯主方程（Master Equation）**：把 $e = Ax$、$y = Ce$ 代入 $A^T y = f$，一条称霸应用数学、物理与计算机科学的黄金方程呼之欲出：

$$
A^T C A x = f!
$$

下面这张对照总表，彻底打通了线性代数、图论拓扑与电路物理的三重宇宙：

| 基本子空间 | 维数 | 图论拓扑化身 | 电路物理化身 |
| :--- | :---: | :--- | :--- |
| **零空间 $\mathcal{N}(A) \subseteq \mathbb{R}^n$** | $c$（连通分量数） | 各连通分量上分别取常数的节点函数 | **参考零电势自由度**（整体抬升电压不改变电流！） |
| **列空间 $\mathcal{C}(A) \subseteq \mathbb{R}^m$** | $n - c$ | 边权可写成势差 $x_u - x_v$ 的无旋场 | **满足 KVL 的合法电压降空间**（绕任意闭环和为 $0$） |
| **行空间 $\mathcal{C}(A^T) \subseteq \mathbb{R}^n$** | $n - c$ | 各连通分量上点权总和为 $0$ 的节点集；极大无关行 = **生成森林** | **全局守恒的外部可注入电流空间**（$\sum_{i \in V_j} f_i = 0$） |
| **左零空间 $\mathcal{N}(A^T) \subseteq \mathbb{R}^m$** | $m - n + c$ | **圈空间（Cycle Space）**；基 = 独立**基本圈** | **满足无源 KCL 的纯环流空间**（$A^T y = \mathbf{0}$） |

下面以第 5 节即将用 Python 实测求解的 **6 节点 9 支路平面电阻网络** 为例，先直观浏览它的拓扑结构（图中 4 个三角形内网格对应 4 个独立基本圈！）：

```mermaid
flowchart LR
    N0(("N0 (+10A)")) -->|"e0: 1.0 Ohm"| N1(("N1 (+2A)"))
    N1 -->|"e1: 2.0 Ohm"| N2(("N2 (-4A)"))
    N3(("N3 (0A)")) -->|"e2: 1.5 Ohm"| N4(("N4 (0A)"))
    N4 -->|"e3: 2.5 Ohm"| N5(("N5 Ground -8A"))
    N0 -->|"e4: 3.0 Ohm"| N3
    N1 -->|"e5: 1.0 Ohm"| N4
    N2 -->|"e6: 2.0 Ohm"| N5
    N0 -->|"e7: 4.0 Ohm"| N4
    N1 -->|"e8: 3.0 Ohm"| N5
```

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 图关联矩阵的四大基本子空间定理

> [!abstract] 定理 3.4.2（图关联矩阵的拓扑-代数对应定理）
> 设 $G = (V, E)$ 是含 $n$ 个节点、$m$ 条有向边、$c$ 个连通分量（记顶点划分为 $V = V_1 \sqcup \dots \sqcup V_c$）的有向图，$A \in \mathbb{R}^{m \times n}$ 为其关联矩阵。则：
> 1. **（零空间与连通分量）** $\mathcal{N}(A) = \operatorname{span}\{\mathbf{1}_{V_1}, \dots, \mathbf{1}_{V_c}\}$（其中 $\mathbf{1}_{V_j}$ 在连通分量 $V_j$ 上取 $1$、其余取 $0$），故
>
> $$
> \dim \mathcal{N}(A) = c, \qquad \operatorname{rank}(A) = n - c.
> $$
>
> 2. **（行线性无关 $\iff$ 无圈森林）** $A$ 的若干行组成的子集线性无关，**当且仅当**它们对应的边在底层无向图中**不含任何圈**（即构成森林）！特别地，行空间的一组极小行基恰好对应 $G$ 的一棵**生成森林**（共 $n - c$ 条边）。
> 3. **（左零空间 = 基本圈空间）** $\dim \mathcal{N}(A^T) = m - n + c$。任取 $G$ 的一棵生成森林 $T$（含 $n - c$ 条树边）；每往 $T$ 中加入一条剩余的**弦边（Chord）** $e_j \notin T$，唯一形成一个无向圈 $C_j$，沿该圈赋予 $+1/-1$ 方向流向量 $z^{(j)} \in \mathbb{R}^m$，则这 $m - n + c$ 个**基本圈向量**构成 $\mathcal{N}(A^T)$ 的一组基！
> 4. **（KCL 相容性与全局守恒）** $A^T y = f$ 有解 **当且仅当** 在每个连通分量上净注入电流之和为零：$\sum_{i \in V_j} f_i = 0$（$j = 1, \dots, c$）；同理，$e \in \mathcal{C}(A)$（KVL 成立）**当且仅当** $e$ 与每个基本圈向量正交（$(z^{(j)})^T e = 0$，即绕每个基本圈的电压降代数和为零！）。

> [!tip] 草稿思维（Scratchwork：顺藤摸瓜 + 剥树叶 + 加弦造圈！）
> * **为什么 $\mathcal{N}(A)$ 是“每个连通块里电势恒定”？**
>   $Ax = \mathbf{0}$ 意味着对每一条边 $(u \to v)$ 都有 $x_u - x_v = 0 \implies x_u = x_v$！只要两个节点之间有一条路径连着，顺着路径一步步传递等号，它们电势必须全相等！而两个互不连通的孤岛之间没有任何边约束，可以各自独立挑一个常数电势——所以自由度恰好等于连通块数 $c$！
> * **为什么“有圈 $\iff$ 行线性相关”？**
>   * 若边集含一个圈：绕着这个圈走一圈，每遇到与行走方向一致的边把该行乘 $+1$，相反的边乘 $-1$，全加起来——圈上每个顶点都**恰好进一次、出一次**，$(+1) + (-1) = 0$，所有列全部抵消成零行！立得非平凡线性相关！
>   * 若边集**不含圈（森林）**：怎么证明它的行一定线性无关？用**剥树叶法（Leaf Peeling）**！任何非空有限森林必有一片度为 $1$ 的**叶子节点**（不信就一直往前走，因为无圈不能走回头路且节点有限，必定撞上死胡同叶子！）。叶子只连着唯一一条边 $e^*$，所以在行线性组合 $\sum c_k r_k^T = \mathbf{0}^T$ 里，盯着叶子那一列看，只有 $c_{e^*} \cdot (\pm 1) = 0 \implies c_{e^*} = 0$！撕掉这片叶子和边 $e^*$，剩下的还是小一号的森林，归纳全部归零！
> * **为什么 $m - n + c$ 条弦边恰好送出 $\mathcal{N}(A^T)$ 的一组基？**
>   每条弦边 $e_j$ 形成的圈向量 $z^{(j)}$ 里，**只有第 $j$ 个圈经过弦边 $e_j$**（其他弦边在 $z^{(j)}$ 里全是 $0$！）——所以这 $m - n + c$ 个圈向量天然在弦边位置形成单位矩阵，绝对线性无关！又恰好撞上维数上限 $\dim \mathcal{N}(A^T) = m - r = m - (n - c)$，由 [[la-ch03-s02-independence-span-and-basis|推论 3.2.6(3)]] 半边够用判别法，直接锁定是一组基！

> [!example]- 正式证明（点击展开自测）
> **1. 证明 $\mathcal{N}(A) = \operatorname{span}\{\mathbf{1}_{V_1}, \dots, \mathbf{1}_{V_c}\}$ 与 $\operatorname{rank}(A) = n - c$**：
> 设 $x \in \mathcal{N}(A)$，则对每一条边 $e_k = (u \to v) \in E$ 有 $(Ax)_k = x_u - x_v = 0$，即 $x_u = x_v$。因此若节点 $p, q$ 属于同一连通分量 $V_j$，沿连接 $p, q$ 的无向路径逐边递推即得 $x_p = x_q$，故 $x$ 在每个 $V_j$ 上取常数值 $\alpha_j$，即 $x = \sum_{j=1}^c \alpha_j \mathbf{1}_{V_j}$。反之，对任意 $\alpha_j$，上述向量在每条边两端取值相同，必满足 $Ax = \mathbf{0}$。由于 $V_1, \dots, V_c$ 两两不相交且非空，指示向量 $\mathbf{1}_{V_1}, \dots, \mathbf{1}_{V_c}$ 显然线性无关，故 $\dim \mathcal{N}(A) = c$。由秩-零化度定理（定理 3.3.2），$\operatorname{rank}(A) = n - \dim \mathcal{N}(A) = n - c$。
>
> **2. 证明边集对应的行线性无关 $\iff$ 底层无向图无圈**：
> * **$(\Rightarrow)$（逆否命题：有圈 $\implies$ 行线性相关）**：设边子集 $F \subseteq E$ 包含一个无向简单圈 $C$，依次经过顶点 $v_0, v_1, \dots, v_{s-1}, v_s = v_0$，对应边为 $e_{k_1}, \dots, e_{k_s}$。对每条边 $e_{k_t}$，若其在原图中的方向与行走方向 $v_{t-1} \to v_t$ 一致则令 $\sigma_t = +1$，相反则令 $\sigma_t = -1$。记 $A$ 的第 $k$ 行为 $a_k^T$，则每条定向边贡献向量 $\sigma_t a_{k_t}^T = e_{v_{t-1}}^T - e_{v_t}^T$（其中 $e_v$ 为第 $v$ 标准基向量）。求和产生完美裂项相消：
>
> $$
> \sum_{t=1}^s \sigma_t a_{k_t}^T = \sum_{t=1}^s \bigl(e_{v_{t-1}}^T - e_{v_t}^T\bigr) = e_{v_0}^T - e_{v_s}^T = \mathbf{0}^T,
> $$
>
>   且所有系数 $\sigma_t \in \{+1, -1\}$ 均非零，故这些行线性相关！（同时，这也证明了圈流向量 $z \in \mathbb{R}^m$ 满足 $z^T A = \mathbf{0}^T \iff z \in \mathcal{N}(A^T)$！）
> * **$(\Leftarrow)$（无圈 $\implies$ 行线性无关）**：对边集大小 $|F|$ 用数学归纳法。$|F| = 0$ 显然成立。设 $|F| \ge 1$ 且 $F$ 无圈（森林），则 $F$ 导出的非孤立子图必至少包含一个度为 $1$ 的叶子节点 $v^*$（否则从任一点出发沿未走过的边不断前进，节点有限必重复访问某点从而形成圈，矛盾！）。设 $e_{k^*} \in F$ 是唯一关联于 $v^*$ 的边。若存在系数使得 $\sum_{e_k \in F} c_k a_k^T = \mathbf{0}^T$，考察该等式在节点 $v^*$ 所在列的分量：因仅 $a_{k^*}^T$ 在 $v^*$ 列非零（等于 $\pm 1$），立刻得出 $\pm c_{k^*} = 0 \implies c_{k^*} = 0$。删去边 $e_{k^*}$ 后剩余边集 $F \setminus \{e_{k^*}\}$ 仍无圈，由归纳假设其余系数全为 $0$！故行线性无关。
>
> **3. 证明基本圈构成 $\mathcal{N}(A^T)$ 的基**：
> 由定理 3.3.2，$\dim \mathcal{N}(A^T) = m - \operatorname{rank}(A) = m - n + c$。取 $G$ 的一棵生成森林 $T$，其边数为 $n - c$（因为极大无圈边集对应极大线性无关行组，个数必等于行秩 $n - c$！），故共有 $m - (n - c) = m - n + c$ 条非树弦边 $e_{j_1}, \dots, e_{j_{m-n+c}} \notin T$。
> 对每条弦边 $e_{j_t} = (u \to v)$，因 $T$ 在同一连通分量内连通且无圈，$u, v$ 在 $T$ 中由唯一路径相连，加上弦边 $e_{j_t}$ 构成唯一基本圈 $C_t$。按第 2 步构造圈流向量 $z^{(t)} \in \mathcal{N}(A^T)$（令弦边 $e_{j_t}$ 上的分量为 $+1$）。由于 $z^{(t)}$ 在弦边 $e_{j_s}$（$s \ne t$）上的分量全为 $0$、而在自身弦边 $e_{j_t}$ 上为 $+1$，故 $\{z^{(1)}, \dots, z^{(m-n+c)}\}$ 显然线性无关！又其个数恰好等于 $\dim \mathcal{N}(A^T)$，故必为 $\mathcal{N}(A^T)$ 的一组基！
>
> **4. 证明 KCL 与 KVL 的正交充要条件**：
> 直接套用定理 3.3.3（正交补定理）：
> * $A^T y = f$ 有解 $\iff f \in \mathcal{C}(A^T) = \mathcal{N}(A)^\perp \iff \mathbf{1}_{V_j}^T f = \sum_{i \in V_j} f_i = 0$（对一切 $j = 1, \dots, c$）！
> * $e \in \mathcal{C}(A) = \mathcal{N}(A^T)^\perp \iff (z^{(t)})^T e = 0$（对所有基本圈 $t = 1, \dots, m - n + c$），即绕每个基本圈的电压降代数和严格为零！ $\blacksquare$

---

### 4.2 顺手秒杀千古名定理：平面图欧拉公式 $V - E + F = 2$

手握刚证完的 $\dim \mathcal{N}(A^T) = m - n + c$，让我们收获整个线性代数最令人拍案叫绝的跨界彩蛋之一——

> [!abstract] 推论 3.4.3（平面图欧拉公式 / Euler's Formula）
> 对任意含有 $V$ 个顶点、$E$ 条边、$F$ 个面（含 1 个外部无界面）的**连通平面图**，恒有：
>
> $$
> V - E + F = 2.
> $$

> [!tip] 草稿思维（Scratchwork：每个有界小格子 = 1 个独立网孔环流！）
> 拿一张连通平面图（如前面 6 节点 9 支路那张由 4 个小三角形拼成的电路图），此时连通分量 $c = 1$，$n = V$，$m = E$。
> 定理 3.4.2 已经告诉我们，左零空间（圈空间）的维数是 **$\dim \mathcal{N}(A^T) = E - V + 1$**。
>
> 现在换一种方法数圈空间的维数！这张平面图内部一共有 **$F - 1$ 个有界小网孔（Bounded Faces）**。沿着每个有界小网孔的边界画一圈顺时针环流向量 $w^{(1)}, \dots, w^{(F-1)} \in \mathcal{N}(A^T)$：
> 1. **它们线性无关吗？** 挑出最外圈暴露在外部无界面旁边的那条边界边——它**只属于唯一一个**有界小网孔！所以那个网孔的系数被迫为 $0$，剥掉这个网孔后再挑新暴露的外边界边，一层层剥光，全系数必为 $0$！
> 2. **它们张成整个圈空间吗？** 任何圈（哪怕绕过好几个格子）都圈住了一片有界小网孔的并集——把里面所有小网孔的顺时针环流加起来，**相邻两格子共享的内墙边上，一上一下电流正好抵消归零**，唯独最外圈轮廓留了下来！
>
> 既然这 $F - 1$ 个有界网孔环流构成 $\mathcal{N}(A^T)$ 的另一组基，由 [[la-ch03-s02-independence-span-and-basis|维数唯一性定理]]，两组基的元素个数必须**严格相等**：
>
> $$
> F - 1 = \dim \mathcal{N}(A^T) = E - V + 1 \quad \Longleftrightarrow \quad V - E + F = 2!!
> $$
>
> *(对于正多面体——四面体、立方体、八面体、十二面体、二十面体——把其中一个面扒开压平到平面上即得连通平面图，这就是 1750 年欧拉写给哥德巴赫的著名多面体公式！)*

---

### 4.3 加权图拉普拉斯方程 $A^T C A x = f$ 的解与接地唯一性

回到真实电路（或任意加权扩散/势能网络）：为什么直接去解 $n \times n$ 方程 $A^T C A x = f$ 时，计算机会报错“矩阵奇异（Singular）”？而只要把任意一个节点**接地（Grounded，$x_n = 0$）**，整个系统立刻变得严格可逆、解唯一存在？

> [!abstract] 定理 3.4.4（加权图拉普拉斯矩阵性质与接地唯一可解定理）
> 设 $G$ 是连通有向图（$c = 1$），各支路电导 $c_k > 0$，$C = \operatorname{diag}(c_1, \dots, c_m)$，定义**加权图拉普拉斯矩阵（Weighted Graph Laplacian）**：
>
> $$
> L_C := A^T C A \in \mathbb{R}^{n \times n}.
> $$
>
> 则：
> 1. **（对称半正定与总耗散功率）** $L_C$ 是实对称矩阵，且对任意电势向量 $x \in \mathbb{R}^n$ 均有二次型能量恒等式：
>
> $$
> x^T L_C x = x^T A^T C A x = \sum_{e_k = (u \to v) \in E} c_k (x_u - x_v)^2 = \sum_{k=1}^m R_k y_k^2 \ge 0.
> $$
>
>    且 $\mathcal{N}(L_C) = \mathcal{N}(A) = \operatorname{span}\{\mathbf{1}_n\}$，故 $\operatorname{rank}(L_C) = n - 1$（奇异！）。
> 2. **（接地消除与严格正定唯一解）** 固定任意一个节点（不妨设节点 $n$）接地令 $x_n = 0$，删去 $A$ 的第 $n$ 列得约化关联矩阵 $\tilde{A} \in \mathbb{R}^{m \times (n-1)}$。则约化拉普拉斯矩阵 $\tilde{L}_C := \tilde{A}^T C \tilde{A} \in \mathbb{R}^{(n-1)\times(n-1)}$ **对称严格正定且可逆**！
> 3. **（自动满足接地节点 KCL！）** 对任意满足全局电荷守恒 $\sum_{i=1}^n f_i = 0$ 的外部注入电流 $f = (\tilde{f}^T, f_n)^T$，方程 $\tilde{L}_C \tilde{x} = \tilde{f}$ 存在唯一解 $\tilde{x}$；补回 $x_n = 0$ 得到全电势 $x = (\tilde{x}^T, 0)^T$ 与电流 $y = C A x$，则不仅前 $n - 1$ 个节点满足 KCL，**被删掉的接地节点 $n$ 也自动精确满足 $(A^T y)_n = f_n$**！

> [!example]- 正式证明（点击展开自测）
> **1. 证明 $L_C$ 对称半正定与 $\mathcal{N}(L_C) = \mathcal{N}(A)$**：
> 显然 $L_C^T = (A^T C A)^T = A^T C^T A = A^T C A = L_C$。由于 $C$ 的对角元 $c_k > 0$，令正对角方根矩阵 $C^{1/2} = \operatorname{diag}(\sqrt{c_1}, \dots, \sqrt{c_m})$，则
>
> $$
> x^T L_C x = (C^{1/2} A x)^T (C^{1/2} A x) = \|C^{1/2} A x\|_2^2 = \sum_{e_k=(u \to v)} c_k (x_u - x_v)^2 \ge 0.
> $$
>
> 由此立得 $L_C x = \mathbf{0} \implies x^T L_C x = 0 \implies C^{1/2} A x = \mathbf{0} \implies Ax = \mathbf{0}$；反向 $Ax = \mathbf{0} \implies L_C x = \mathbf{0}$ 显然。故 $\mathcal{N}(L_C) = \mathcal{N}(A) = \operatorname{span}\{\mathbf{1}_n\}$，由秩-零化度定理得 $\operatorname{rank}(L_C) = n - 1$。
>
> **2. 证明接地约化阵 $\tilde{L}_C = \tilde{A}^T C \tilde{A}$ 对称严格正定可逆**：
> 任取非零向量 $\tilde{x} \in \mathbb{R}^{n-1}$，将其末尾补 $0$ 扩充为 $x = (\tilde{x}^T, 0)^T \in \mathbb{R}^n$。因 $A x = \tilde{A}\tilde{x}$，故
>
> $$
> \tilde{x}^T \tilde{L}_C \tilde{x} = \|C^{1/2} \tilde{A} \tilde{x}\|_2^2 = \|C^{1/2} A x\|_2^2 \ge 0.
> $$
>
> 若等号取 $0$，则 $x \in \mathcal{N}(A) = \operatorname{span}\{\mathbf{1}_n\}$，故 $x$ 所有分量相等；但 $x_n = 0$，迫使 $x = \mathbf{0} \implies \tilde{x} = \mathbf{0}$！因此对一切 $\tilde{x} \ne \mathbf{0}$ 有 $\tilde{x}^T \tilde{L}_C \tilde{x} > 0$（严格正定！），且 $\mathcal{N}(\tilde{L}_C) = \{\mathbf{0}\}$，故 $\tilde{L}_C$ 必可逆，方程 $\tilde{L}_C \tilde{x} = \tilde{f}$ 存在唯一解！
>
> **3. 证明接地节点 $n$ 自动满足 KCL**：
> 令 $x = (\tilde{x}^T, 0)^T$ 与 $y = C A x = C \tilde{A} \tilde{x}$。由 $\tilde{A}^T y = \tilde{L}_C \tilde{x} = \tilde{f}$，前 $n - 1$ 个节点已精确满足 $(A^T y)_i = f_i$（$i = 1, \dots, n - 1$）。又因 $\mathbf{1}_n \in \mathcal{N}(A)$，故 $\mathbf{1}_n^T (A^T y) = (A \mathbf{1}_n)^T y = 0$，即 $\sum_{i=1}^n (A^T y)_i = 0$！结合全局守恒假设 $\sum_{i=1}^n f_i = 0$，立得：
>
> $$
> (A^T y)_n = -\sum_{i=1}^{n-1} (A^T y)_i = -\sum_{i=1}^{n-1} f_i = f_n! \qquad \blacksquare
> $$

> [!important] 跨书大动脉：图拉普拉斯矩阵与全幺模网络流！
> 记住这个由四子空间生出的矩阵 $L_C = A^T C A$，它将在我们五支柱知识库里反复大显神威：
> 1. **直通 [[la-ch14-s01-spectral-graph-theory-and-laplacian|第 14.1 节：谱图论与图拉普拉斯矩阵]]**：$L_C$ 最小特征值 $\lambda_1 = 0$ 的重数就是连通分量数 $c$，而**第二小特征值 $\lambda_2$（代数连通度）与对应的 Fiedler 特征向量**，正是把大型社交网络或图像自动切成高内聚社区的**谱聚类（Spectral Clustering）**核心引擎！
> 2. **直通 [[do-ch02-s03-min-cost-flow-and-network-simplex|《离散优化》第 2.3 节：最小费用流与网络单纯形法]] & [[do-ch05-s02-total-unimodularity-and-hoffman-kruskal|第 5.2 节：全幺模性]]**：把直流电路里的二次焦耳热最小化 $\min \frac{1}{2} \sum R_k y_k^2$ 换成线性运输费用 $\min \sum c_k y_k$，约束依然是同一个 KCL 方程 $A^T y = f$！神奇的是，因为关联矩阵 $A$ 的每一个子方阵行列式只取 $\{0, +1, -1\}$（**全幺模矩阵 Totally Unimodular**！），网络流线性规划的基矩阵恰好就是**生成树**，自动产出 100% 精确整数解！

---

## 5. 现实应用与计算建模：`networkx` + `numpy` 求解 6 节点 9 支路真实电阻电路

下面我们用 `networkx` 和 `numpy` 动手构建第 3.2 节画出的 **6 节点 9 支路平面电阻网络**（2×3 网格外加两条不交叉对角线）：
* 节点 `5` 接地（$x_5 = 0\text{ V}$）；
* 外部电流源在节点 `0` 注入 $+10\text{ A}$、节点 `1` 注入 $+2\text{ A}$，并在节点 `2` 抽出 $-4\text{ A}$、在接地节点 `5` 抽出 $-8\text{ A}$（总和 $10 + 2 - 4 - 8 = 0$，满足全局电荷守恒！）；
* 程序一步步完成：拓扑四子空间维数与欧拉公式验算 $\to$ 约化加权图拉普拉斯方程 $\tilde{A}^T C \tilde{A} \tilde{x} = \tilde{f}$ 精确求解 $\to$ 检验全部 6 个节点 **KCL** 残差、全部 4 个基本圈 **KVL** 残差以及**特勒根功率守恒**（外部注入总功率 $x^T f$ = 9 颗电阻焦耳热耗散总和 $\sum R_k y_k^2$！） $\to$ 自动绘制带电势色阶与真实电流流向宽度的平面电路图！

```python
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt

# =========================================================
# 构造 6 节点、9 支路平面电阻网络（2x3 网格 + 两条不交叉对角线）
# 节点 5 接地（参考零电势 x_5 = 0 V）
# =========================================================
nodes = [0, 1, 2, 3, 4, 5]
# 每条支路: (起点 u, 终点 v, 电阻 R_k [Ohm])
branches = [
    (0, 1, 1.0),
    (1, 2, 2.0),
    (3, 4, 1.5),
    (4, 5, 2.5),
    (0, 3, 3.0),
    (1, 4, 1.0),
    (2, 5, 2.0),
    (0, 4, 4.0),
    (1, 5, 3.0),
]

n = len(nodes)
m = len(branches)

G = nx.DiGraph()
G.add_nodes_from(nodes)
for idx, (u, v, R) in enumerate(branches):
    G.add_edge(u, v, index=idx, R=R, C=1.0 / R)

# 1. 构造 m x n 关联矩阵 A（起点 +1，终点 -1，使电压降 e = A x，KCL 为 A^T y = f）
A = np.zeros((m, n), dtype=np.float64)
R_vec = np.zeros(m, dtype=np.float64)
for k, (u, v, R) in enumerate(branches):
    A[k, u] = +1.0
    A[k, v] = -1.0
    R_vec[k] = R
C_mat = np.diag(1.0 / R_vec)

# 验证图拓扑与四大子空间维数
rank_A = int(np.linalg.matrix_rank(A))
G_undir = G.to_undirected()
c_comp = nx.number_connected_components(G_undir)
cycles = nx.cycle_basis(G_undir)
F_faces = len(cycles) + 1  # 平面图：独立有界网格数 + 1 个外无界面

print("=== 1. 6 节点 9 支路平面电路拓扑与关联矩阵四子空间 ===")
print(f"节点 V = {n}, 支路 E = {m}, 连通分量 c = {c_comp}, 平面区域 F = {F_faces}")
print(f"欧拉公式验证: V - E + F = {n} - {m} + {F_faces} = {n - m + F_faces}")
print(f"rank(A) = {rank_A} (理论 n-c = {n-c_comp}) | dim N(A) = {n-rank_A} | dim N(A^T) = {m-rank_A} (独立基本圈 = {len(cycles)})")

# 2. 施加外部注入电流 f（正=注入，负=抽出，总和必须为 0 满足相容性!）
f = np.array([10.0, 2.0, -4.0, 0.0, 0.0, -8.0])
assert abs(np.sum(f)) < 1e-14, "外部电流不守恒!"

# 节点 5 接地 (x_5 = 0)：删去第 5 列求解约化加权拉普拉斯方程 A_red^T C A_red x_red = f_red
ground = 5
free_idx = [i for i in range(n) if i != ground]
A_red = A[:, free_idx]
L_red = A_red.T @ C_mat @ A_red
x_red = np.linalg.solve(L_red, f[free_idx])

x = np.zeros(n)
x[free_idx] = x_red
e = A @ x        # 支路电压降 (V): e_k = x_u - x_v
y = C_mat @ e    # 欧姆定律支路电流 (A): y_k = e_k / R_k

# 3. 验证 KCL (A^T y = f)、KVL (所有基本圈电压降代数和 = 0) 与特勒根功率守恒
kcl_res = np.linalg.norm(A.T @ y - f, np.inf)

# 构造基本圈矩阵 Z (4 x 9)：沿每个无向基本圈走向，与支路同向记 +1、反向记 -1
edge_to_idx = {(u, v): k for k, (u, v, _) in enumerate(branches)}
Z = np.zeros((len(cycles), m))
for row_i, cyc in enumerate(cycles):
    for j in range(len(cyc)):
        a, b = cyc[j], cyc[(j + 1) % len(cyc)]
        if (a, b) in edge_to_idx:
            Z[row_i, edge_to_idx[(a, b)]] = +1.0
        else:
            Z[row_i, edge_to_idx[(b, a)]] = -1.0

kvl_res = np.linalg.norm(Z @ e, np.inf)
orth_ZA = np.linalg.norm(Z @ A, np.inf)
power_in = float(x @ f)
power_diss = float(np.sum(R_vec * (y ** 2)))

print("\n=== 2. 电路节点电势与支路电流求解结果 ===")
for i in range(n):
    tag = " (接地参考)" if i == ground else ""
    print(f"  节点 {i}: 电势 x_{i} = {x[i]:7.4f} V | 外部注入电流 f_{i} = {f[i]:+5.1f} A{tag}")
print("\n各支路电流与电压降:")
for k, (u, v, R) in enumerate(branches):
    print(f"  支路 e{k} ({u}->{v}, R={R:3.1f} Ohm): 电压降 e = {e[k]:+7.4f} V | 电流 y = {y[k]:+7.4f} A")

print("\n=== 3. 物理守恒律与正交性残差检验 ===")
print(f"KCL 全部 6 节点残差 ||A^T y - f||_inf   = {kcl_res:.2e}")
print(f"圈空间正交性检验   ||Z A||_inf          = {orth_ZA:.2e}")
print(f"KVL 全部 4 基本圈残差 ||Z e||_inf       = {kvl_res:.2e}")
print(f"功率守恒: 注入功率 x^T f = {power_in:.6f} W | 焦耳热 sum(R y^2) = {power_diss:.6f} W | 差值 = {abs(power_in - power_diss):.2e}")

# 4. 可视化平面电路的电势分布与电流流向
pos = {0: (0.0, 1.0), 1: (1.0, 1.0), 2: (2.0, 1.0),
       3: (0.0, 0.0), 4: (1.0, 0.0), 5: (2.0, 0.0)}

G_flow = nx.DiGraph()
G_flow.add_nodes_from(nodes)
edge_labels = {}
widths = []
for k, (u, v, R) in enumerate(branches):
    if y[k] >= 0:
        G_flow.add_edge(u, v)
        edge_labels[(u, v)] = f"{y[k]:.2f}A\n({R:.1f}Ω)"
    else:
        G_flow.add_edge(v, u)
        edge_labels[(v, u)] = f"{-y[k]:.2f}A\n({R:.1f}Ω)"
    widths.append(1.0 + 0.65 * abs(y[k]))

fig, ax = plt.subplots(figsize=(8.6, 4.6))
nodes_draw = nx.draw_networkx_nodes(
    G_flow, pos, ax=ax, node_size=900, node_color=x, cmap=plt.cm.coolwarm, edgecolors="black"
)
nx.draw_networkx_labels(
    G_flow, pos, ax=ax,
    labels={i: f"N{i}\n{x[i]:.2f}V" for i in nodes},
    font_size=8.5, font_weight="bold"
)
nx.draw_networkx_edges(
    G_flow, pos, ax=ax, width=widths, edge_color="dimgray",
    arrows=True, arrowsize=18, connectionstyle="arc3,rad=0.04", min_target_margin=18
)
nx.draw_networkx_edge_labels(G_flow, pos, ax=ax, edge_labels=edge_labels, font_size=7.8, label_pos=0.52)
plt.colorbar(nodes_draw, ax=ax, label="Node Potential x (V)")
ax.set_title("6-Node, 9-Branch Planar Resistor Network: Potentials & Current Flow")
ax.axis("off")
plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 1. 6 节点 9 支路平面电路拓扑与关联矩阵四子空间 ===
节点 V = 6, 支路 E = 9, 连通分量 c = 1, 平面区域 F = 5
欧拉公式验证: V - E + F = 6 - 9 + 5 = 2
rank(A) = 5 (理论 n-c = 5) | dim N(A) = 1 | dim N(A^T) = 4 (独立基本圈 = 4)

=== 2. 电路节点电势与支路电流求解结果 ===
  节点 0: 电势 x_0 = 17.0094 V | 外部注入电流 f_0 = +10.0 A
  节点 1: 电势 x_1 = 10.3941 V | 外部注入电流 f_1 =  +2.0 A
  节点 2: 电势 x_2 =  1.1970 V | 外部注入电流 f_2 =  -4.0 A
  节点 3: 电势 x_3 = 12.2311 V | 外部注入电流 f_3 =  +0.0 A
  节点 4: 电势 x_4 =  9.8420 V | 外部注入电流 f_4 =  +0.0 A
  节点 5: 电势 x_5 =  0.0000 V | 外部注入电流 f_5 =  -8.0 A (接地参考)

各支路电流与电压降:
  支路 e0 (0->1, R=1.0 Ohm): 电压降 e = +6.6154 V | 电流 y = +6.6154 A
  支路 e1 (1->2, R=2.0 Ohm): 电压降 e = +9.1970 V | 电流 y = +4.5985 A
  支路 e2 (3->4, R=1.5 Ohm): 电压降 e = +2.3892 V | 电流 y = +1.5928 A
  支路 e3 (4->5, R=2.5 Ohm): 电压降 e = +9.8420 V | 电流 y = +3.9368 A
  支路 e4 (0->3, R=3.0 Ohm): 电压降 e = +4.7783 V | 电流 y = +1.5928 A
  支路 e5 (1->4, R=1.0 Ohm): 电压降 e = +0.5521 V | 电流 y = +0.5521 A
  支路 e6 (2->5, R=2.0 Ohm): 电压降 e = +1.1970 V | 电流 y = +0.5985 A
  支路 e7 (0->4, R=4.0 Ohm): 电压降 e = +7.1675 V | 电流 y = +1.7919 A
  支路 e8 (1->5, R=3.0 Ohm): 电压降 e = +10.3941 V | 电流 y = +3.4647 A

=== 3. 物理守恒律与正交性残差检验 ===
KCL 全部 6 节点残差 ||A^T y - f||_inf   = 7.11e-15
圈空间正交性检验   ||Z A||_inf          = 0.00e+00
KVL 全部 4 基本圈残差 ||Z e||_inf       = 0.00e+00
功率守恒: 注入功率 x^T f = 186.094417 W | 焦耳热 sum(R y^2) = 186.094417 W | 差值 = 8.53e-14
```

> [!important] 实测结果背后的物理与代数三重奏
> 1. **直观物理验证**：看看纯中转节点 `3`（$f_3 = 0$）：从 `0->3` 流入 `1.5928 A`，恰好一毫安不差地全部经由 `3->4` 流出 `1.5928 A`！再看看主注入节点 `0`（$f_0 = +10\text{ A}$）：三条出线电流之和 `6.6154 + 1.5928 + 1.7919 = 10.0001`（四舍五入显示，真实浮点全节点最大 KCL 误差仅 **`7.11e-15`**！）——连被删去未参与方程求解的接地节点 `5` 也自动涌出精准的 `3.9368 + 0.5985 + 3.4647 = 8.0000 A`！
> 2. **零误差正交与 KVL**：基本圈矩阵 $Z \in \mathbb{R}^{4 \times 9}$ 的每一行都严格落在左零空间 $\mathcal{N}(A^T)$ 中（`||Z A||_inf = 0.00e+00`），从而任意电势差 $e = Ax$ 在全部 4 个独立回路上的电压降代数和**精准为零**（`||Z e||_inf = 0.00e+00`）！
> 3. **能量守恒自动浮现**：所有外部电流源每秒注入的总电功率 $x^T f = 186.094417\text{ W}$，与 9 颗电阻上的总焦耳发热功率 $\sum R_k y_k^2 = 186.094417\text{ W}$ 吻合至 `8.53e-14`——其实这根本不是巧合，而是下面思考题第 4 题要证明的**特勒根定理（Tellegen's Theorem）**！

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（完全图 $K_4$ 的四子空间与欧拉公式）** 考虑 4 个节点、6 条边的完全图 $K_4$（任意给 6 条边定向）：
   * (a) 写出它的 $6 \times 4$ 关联矩阵 $A$；
   * (b) 挑出一棵生成树（3 条边），分别写出其余 3 条弦边对应的 3 个**基本圈向量**，显式检验它们满足 $A^T z = \mathbf{0}$ 且线性无关；
   * (c) 将 $K_4$ 画成无交叉的平面图（正四面体投影），数出面数 $F$ 并检验 $V - E + F = 2$。
   > [!tip]- 思路提示
   > (b) 例如取星形生成树 $(1\to 2), (1\to 3), (1\to 4)$，则三条弦边 $(2\to 3), (3\to 4), (2\to 4)$ 分别形成 3 个三角形基本圈；(c) $V = 4, \; E = 6, \; F = 4$（3 个内部三角形 + 1 个外围大面），$4 - 6 + 4 = 2$！

2. **（圈图 $C_4$ 的图拉普拉斯矩阵）** 设 $C_4$ 为 4 节点首尾相连的有向圈 $1 \to 2 \to 3 \to 4 \to 1$。写出其 $4 \times 4$ 关联矩阵 $A$，手算 $L = A^T A$，观察其对角线与非对角线元素，并手算验证 $\mathbf{1}_4 = (1, 1, 1, 1)^T \in \mathcal{N}(L)$。
   > [!tip]- 思路提示
   > $L = \begin{pmatrix} 2 & -1 & 0 & -1 \\ -1 & 2 & -1 & 0 \\ 0 & -1 & 2 & -1 \\ -1 & 0 & -1 & 2 \end{pmatrix}$——主对角线恰好是每个节点的度数（均为 $2$），相邻节点对应 $-1$，每行之和全为 $0$！

### B. 严格证明

3. **（无权图拉普拉斯公式 $L = D - W$ 与定向无关性！）** 设简单无向图 $G$（无自环、无重边）任取一组边定向构成关联矩阵 $A \in \mathbb{R}^{m \times n}$。证明乘积 $L := A^T A \in \mathbb{R}^{n \times n}$ **完全不依赖边箭头的方向选择**，并且其元素严格等于：

$$
L_{ij} = \begin{cases} \deg(i), & i = j, \\ -1, & i \ne j \text{ 且 } \{i, j\} \in E, \\ 0, & \text{其他}. \end{cases}
$$

   > [!tip]- 思路提示
   > 用 [[la-ch01-s03-matrix-multiplication-four-views|第 1.3 节]] 的外积展开或逐元素公式 $(A^T A)_{ij} = \sum_{k=1}^m A_{ki} A_{kj}$！当 $i = j$ 时，每条关联边贡献 $(\pm 1)^2 = 1$；当 $i \ne j$ 时，只有连接 $i, j$ 的那条边一端 $+1$ 一端 $-1$，乘积恒为 $-1$（无论箭头朝哪边！）！

4. **（特勒根功率守恒定理 / Tellegen's Theorem——纯拓扑的惊世定理！）** 设 $A \in \mathbb{R}^{m \times n}$ 是任意有向图的关联矩阵。假如支路电压向量 $e \in \mathbb{R}^m$ 满足 KVL（即存在节点电势 $x$ 使 $e = Ax$），而支路电流向量 $y \in \mathbb{R}^m$ 满足 KCL（即 $A^T y = f$）。**根本不需要假设欧姆定律（即使网络里装满非线性二极管、电容、电感！）**，用一行矩阵转置证明：
   * (a) 内部支路总功率恒等于外部端口注入总功率：$e^T y = x^T f$；
   * (b) 特别地，当网络无外部电源（$f = \mathbf{0}$，即 $y \in \mathcal{N}(A^T)$）时，瞬间有 $e^T y = 0$——这就是 $\mathcal{C}(A) \perp \mathcal{N}(A^T)$ 的终极物理化身！
   > [!tip]- 思路提示
   > $e^T y = (Ax)^T y = x^T (A^T y) = x^T f$！全宇宙最优雅的一行能量守恒证明！

5. **（多连通分量图的接地策略）** 设图 $G$ 有 $c \ge 2$ 个连通分量，电导 $c_k > 0$。证明：
   * (a) 加权图拉普拉斯矩阵 $L_C = A^T C A$ 满足 $\dim \mathcal{N}(L_C) = c$；
   * (b) 如果我们在**每个连通分量中各选一个节点接地**（共删去 $c$ 列），所得 $(n - c) \times (n - c)$ 约化拉普拉斯矩阵 $\tilde{L}_C$ 必然对称严格正定且可逆；而如果把全部 $c$ 个接地点都选在**同一个**连通分量里，约化矩阵依然奇异！
   > [!tip]- 思路提示
   > 仿照定理 3.4.4(2)：若 $x \in \mathcal{N}(A)$，则 $x$ 在每个连通分量 $V_j$ 上为常数 $\alpha_j$。若每个分量至少有一个接地节点，迫使全部 $\alpha_j = 0$；若某个分量完全没接地，则该分量的指示向量 $\mathbf{1}_{V_j}$ 依然留在约化零空间里！

### C. Python 建模实验

6. **电阻网格的等效电阻与瑞利单调性定律（Rayleigh's Monotonicity Law）**：
   * 使用 `networkx.grid_2d_graph(4, 4)` 构造一个 $4 \times 4$ 单位电阻网格（16 个节点、24 条 $1\,\Omega$ 支路），在左上角 `(0, 0)` 注入 $+1\text{ A}$ 电流、在右下角 `(3, 3)` 抽出 $-1\text{ A}$ 并接地。
   * 求解约化图拉普拉斯方程，读取左上角电势 $x_{(0,0)}$（因注入电流为 $1\text{ A}$，它精确等于两对角端点间的**等效电阻 $R_{\text{eff}}$**！）。
   * 试着剪断网格中央的一条支路（等价于把该支路电阻升至 $\infty$），重新计算 $R_{\text{eff}}$，验证**剪断或增大任意电阻绝不会让整个网络的等效电阻变小**（这就是著名的 Rayleigh 单调性定律，与最小能量原理直接相连！）。

---

## 下节预告

至此，**Part I（方程组、矩阵与四个基本子空间）** 全部 3 章 11 节已圆满收官！你已经从汉代算筹消元一路登顶到皮亚诺抽象向量空间、Steinitz 替换引理、Strang 四个基本子空间与基尔霍夫电路图拉普拉斯方程！

从下一卷 **Part II（线性映射、行列式与对偶空间）** 的首篇 [[la-ch04-s01-linear-maps-kernel-and-image|第 4.1 节：线性映射、核与像及同构]] 开始，我们将借鉴 **Sheldon Axler** 的抽象高阶视角，彻底解开“矩阵到底从哪里来？”的秘密——原来矩阵只是抽象线性变换 $T: V \to W$ 穿上坐标系外衣后的**数字投影**，而换一套基，同一个变换就会化身为 [[la-ch04-s02-change-of-basis-and-similarity|相似矩阵 $B = P^{-1}AP$]]！
