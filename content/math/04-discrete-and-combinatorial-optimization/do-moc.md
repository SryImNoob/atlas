---
title: "《离散与组合优化：网络、多面体、整数规划与算法》全书总目录"
type: moc
aliases:
  - "Discrete Optimization MOC"
  - "Combinatorial Optimization MOC"
  - "离散与组合优化总目录"
  - "离散与组合优化：网络、多面体、整数规划与算法"
tags:
  - math/discrete-optimization
  - math/moc
updated: 2026-12-11
---

# 🧩 《离散与组合优化：网络、多面体、整数规划与算法》全书总目录

> [[math-home|← 返回 HanVault 数学总入口]] ｜ [[co-moc|📈 姊妹篇：《连续优化》总目录]] ｜ [[la-moc|🧊 《线性代数》总目录]] ｜ [[ma-moc|📘 《数学分析》总目录]] ｜ [[math-tracker.base|📊 进度追踪数据库]]

> [!abstract] 教材定位与阅读指南
> 本书是 HanVault 五支柱数学体系中的第四支柱，融合 **Alexander Schrijver / Korte & Vygen**（图流、匹配、拟阵与组合结构）、**Laurence Wolsey / Conforti-Cornuéjols-Zambelli**（整数规划与多面体组合学）以及 **Williamson & Shmoys**（近似算法与随机舍入）三大经典流派，围绕 **「离散结构、多面体凸包与驯服 NP-难」** 展开。
>
> * **与《连续优化》的零冗余分工**：线性规划几何、单纯形法、LP 强对偶、灵敏度与连续凸/锥优化归 [[co-moc|《连续优化》]]；网络流、匹配、全幺模性、整数规划建模、分支定界、割平面、分支定价、拟阵、次模与近似算法归本书，两者通过双向链接无缝衔接。
> * **统一 6 模块美式体例**：历史与现实引子 → 折叠背景补给站 → 直觉与核心定义 → 核心定理（草稿思维 + 折叠正式证明）→ 现实应用与 Python 计算实战（`networkx` / `scipy.optimize.milp` / `cvxpy`）→ 分层思考题。
> * **编纂进度图例**：`✅` 已完稿（第 1 章全章共 **3** 节已完成）｜ `⬜` 规划待撰（全书共 5 篇 / 14 章 / 42 节蓝图条目）。

---

## 全书知识演进地图

```mermaid
flowchart LR
    P1["Part I：图论、网络流与匹配（Ch01–03 多项式精确算法殿堂）"]
    P2["Part II：整数规划与多面体（Ch04–05 0-1建模、凸包与全幺模性）"]
    P3["Part III：精确求解引擎（Ch06–08 分支定界、割平面与列生成）"]
    P4["Part IV：组合结构瑰宝（Ch09–10 拟阵理论与次模优化）"]
    P5["Part V：驯服 NP-难（Ch11–14 复杂度、近似、随机舍入与工业求解）"]

    P1 --> P2 --> P3
    P1 --> P4 --> P5
    P2 --> P5
    P3 --> P5
```

---

## Part I：图论、网络流与匹配——多项式精确算法的殿堂（Graphs, Flows & Matchings）

### Chapter 01：离散优化的世界（The Discrete World — From Königsberg to P vs NP）

* ✅ [[do-ch01-s01-history-euler-edmonds-karp|1.1 历史长河：1736 欧拉哥尼斯堡七桥、1956 Ford-Fulkerson 铁路网、1965 Edmonds“好算法”宣言与 1972 Karp 21 个 NP-完全问题]]
* ✅ [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees|1.2 图论基础、割性质与圈性质、最小生成树（Kruskal / Prim 严格证明）与通信/电网铺设建模]]
* ✅ [[do-ch01-s03-shortest-paths-and-dynamic-programming|1.3 最短路全景（Dijkstra、Bellman-Ford、Floyd-Warshall、A*）与负环外汇套利检测实战]]

### Chapter 02：网络流与最大流-最小割（Network Flows and Max-Flow Min-Cut）

* ⬜ [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson|2.1 残量网络、增广路与最大流-最小割定理（图论组合证明 × LP 强对偶双重视角）]]
* ⬜ [[do-ch02-s02-edmonds-karp-dinic-and-push-relabel|2.2 多项式最大流算法演进：Edmonds-Karp、Dinic 分层图阻塞流与预流推进（Push-Relabel）]]
* ⬜ [[do-ch02-s03-min-cost-flow-and-network-simplex|2.3 最小费用流统一模型、负圈消去法、原始-对偶与网络单纯形法]]
* ⬜ [[do-ch02-s04-flow-modeling-magic|2.4 网络流神级建模术：项目选择（最小割）、棒球淘汰问题、图像分割（Graph Cut）与航空机队排班]]

### Chapter 03：匹配、指派与市场机制（Matchings, Assignment, and Market Design）

* ⬜ [[do-ch03-s01-bipartite-matching-hall-and-konig|3.1 二分图匹配：Berge 增广路定理、Hall 婚配定理与 König-Egerváry 最大匹配-最小点覆盖定理]]
* ⬜ [[do-ch03-s02-weighted-matching-and-hungarian-algorithm|3.2 带权指派问题与 Kuhn-Munkres 匈牙利算法（原始-对偶思想的经典演绎）]]
* ⬜ [[do-ch03-s03-general-matching-and-edmonds-blossom|3.3 跨越二分图：Tutte 定理与 Jack Edmonds 奇圈缩花算法（Blossom Algorithm）]]
* ⬜ [[do-ch03-s04-stable-matching-and-auctions|3.4 经济学与诺奖应用：Gale-Shapley 稳定匹配（择校/肾脏交换）与 VCG 组合拍卖机制]]

---

## Part II：整数规划建模与多面体组合学（ILP Modeling & Polyhedral Combinatorics）

### Chapter 04：整数规划建模艺术（The Art of Integer Linear Programming Modeling）

* ⬜ [[do-ch04-s01-binary-logic-and-big-m-tricks|4.1 0-1 变量逻辑编码百科（固定启动成本、Either-Or 析取约束、非凸分段线性、基数约束与大 M 紧化）]]
* ⬜ [[do-ch04-s02-classic-industrial-mip-models|4.2 工业界五大基石模型：设施选址（UFL/CFL）、背包与装箱、车辆路径（VRP）、车间调度（JSP）与电力机组组合（Unit Commitment）]]
* ⬜ [[do-ch04-s03-tsp-formulations-and-subtour-elimination|4.3 旅行商问题（TSP）双公式对决：MTZ 弱松弛 vs Dantzig-Fulkerson-Johnson 子回路消除强松弛]]

### Chapter 05：理想公式与全幺模性（Ideal Formulations and Total Unimodularity）

* ⬜ [[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap|5.1 LP 松弛、整数点凸包（Ideal Formulation）、好模型 vs 坏模型的天壤之别与整数性间隙]]
* ⬜ [[do-ch05-s02-total-unimodularity-and-hoffman-kruskal|5.2 全幺模矩阵（TU）、Hoffman-Kruskal 定理与 Ghouila-Houri 判别法（为何网络流/二分图 LP 天然得整数解！）]]
* ⬜ [[do-ch05-s03-total-dual-integrality-and-edmonds-giles|5.3 完全对偶整数性（TDI）与 Edmonds 匹配多面体（奇集不等式精确刻画一般图匹配凸包！）]]

---

## Part III：精确求解引擎——分支、割平面与列生成（Branch, Cut & Price）

### Chapter 06：分支定界与搜索架构（Branch-and-Bound and Search Architecture）

* ⬜ [[do-ch06-s01-branch-and-bound-fundamentals|6.1 分支定界法：上下界剪枝、用对偶单纯形热启动与完整搜索树演练]]
* ⬜ [[do-ch06-s02-branching-rules-and-node-selection|6.2 工业求解器内核：强分支（Strong Branching）、伪成本分支（Pseudocost）、节点选择与原始启发式（Feasibility Pump）]]
* ⬜ [[do-ch06-s03-symmetry-breaking-and-presolve|6.3 组合对称性灾难（同类机台互换导致树爆炸）与轨道分支/预处理紧化]]

### Chapter 07：割平面理论与分支割平面（Cutting-Plane Theory and Branch-and-Cut）

* ⬜ [[do-ch07-s01-chvatal-gomory-cuts-and-rank|7.1 Chvátal-Gomory（CG）取整割、Gomory 混合整数割（GMI）推导与 CG 闭包有限性定理]]
* ⬜ [[do-ch07-s02-valid-inequalities-facets-and-cover-cuts|7.2 有效不等式、刻面（Facets：最紧的割！）、背包覆盖割（Knapsack Cover Cuts）与提升（Lifting）]]
* ⬜ [[do-ch07-s03-disjunctive-cuts-and-branch-and-cut|7.3 Balas 析取割（Lift-and-Project）、分离问题与现代 Branch-and-Cut 框架（Python 实战精确求解 TSP）]]

### Chapter 08：分支定价与拉格朗日松弛（Branch-and-Price and Lagrangian Relaxation）

* ⬜ [[do-ch08-s01-cutting-stock-and-column-generation-ip|8.1 下料问题（Gilmore-Gomory）、Dantzig-Wolfe 整数重构与 Branch-and-Price（Ryan-Foster 分支规则）]]
* ⬜ [[do-ch08-s02-lagrangian-relaxation-for-discrete-opt|8.2 离散拉格朗日松弛（Geoffrion 凸包定理：为何它比普通 LP 松弛更紧？+ 次梯度法求解）]]
* ⬜ [[do-ch08-s03-benders-and-logic-based-benders|8.3 混合整数 Benders 与逻辑 Benders 分解（大规模设施选址、网络设计与两阶段调度）]]

---

## Part IV：组合结构瑰宝——拟阵与次模优化（Matroids & Submodularity）

### Chapter 09：拟阵理论与贪心最优性（Matroids and Greedy Optimality）

* ⬜ [[do-ch09-s01-matroid-axioms-and-examples|9.1 Hassler Whitney 1935 的抽象神作：把“线性无关”和“图无圈”融为一体的拟阵（图拟阵、线性拟阵、横截拟阵）]]
* ⬜ [[do-ch09-s02-rado-edmonds-greedy-theorem|9.2 Rado-Edmonds 定理严密证明：贪心算法对一切权值都精确最优当且仅当独立系统是拟阵！]]
* ⬜ [[do-ch09-s03-matroid-polytope-and-intersection|9.3 Edmonds 拟阵多面体、拟阵交（Matroid Intersection）多项式算法与三大统一应用（二分匹配、有向最小树形图、彩虹生成树）]]

### Chapter 10：次模优化——离散世界的“凸性”（Submodular Optimization）

* ⬜ [[do-ch10-s01-submodularity-and-diminishing-returns|10.1 边际递减效应（Diminishing Returns）：图割函数、覆盖函数、信息熵与行列式点过程（DPP）]]
* ⬜ [[do-ch10-s02-lovasz-extension-and-submodular-minimization|10.2 Lovász 延拓（次模 ↔ 凸的奇迹对应）与次模函数多项式时间最小化]]
* ⬜ [[do-ch10-s03-nemhauser-wolsey-greedy-and-applications|10.3 Nemhauser-Wolsey-Fisher (1 - 1/e) 贪心近似定理证明与实战：传感器布设、社交网络影响力最大化与 AI 训练数据子集选择（Coresets）]]

---

## Part V：驯服 NP-难——近似算法、随机舍入与工业工程（Approximation, Randomization & Engineering）

### Chapter 11：计算复杂性与不可近似性（Computational Complexity and Hardness of Approximation）

* ⬜ [[do-ch11-s01-p-np-and-classic-reductions|11.1 Cook-Levin、3-SAT 到 Clique / Vertex Cover / Set Cover / Partition / TSP 的经典归约网络]]
* ⬜ [[do-ch11-s02-ptas-fptas-and-pcp-glimpse|11.2 伪多项式算法与背包 FPTAS、强 NP-完全与 PCP 定理视角下的近似下界]]

### Chapter 12：确定性近似与原始-对偶（Deterministic Approximation and Primal-Dual Algorithms）

* ⬜ [[do-ch12-s01-greedy-and-metric-tsp-christofides|12.1 集合覆盖 Hₙ 调和近似、Steiner 树与度规 TSP 的 Christofides 3/2-近似算法]]
* ⬜ [[do-ch12-s02-lp-rounding-and-primal-dual-schema|12.2 确定性 LP 舍入（顶点覆盖 2-近似）与原始-对偶近似框架（设施选址与广义 Steiner 网络）]]

### Chapter 13：随机舍入与 SDP 松弛（Randomized Rounding and Semidefinite Relaxations）

* ⬜ [[do-ch13-s01-randomized-rounding-and-chernoff-bounds|13.1 Raghavan-Thompson 随机舍入与 Chernoff 界证明（集合覆盖、MAX-SAT、拥堵最小化路由）]]
* ⬜ [[do-ch13-s02-goemans-williamson-max-cut-sdp|13.2 20 世纪最惊艳的近似证明：半定规划（SDP）+ 随机超平面切割把 Max-Cut 近似比拉升至 0.87856！]]
* ⬜ [[do-ch13-s03-derandomization-conditional-expectations|13.3 条件期望法去随机化（将随机舍入转化为确定性多项式算法）]]

### Chapter 14：元启发式、约束规划与求解器工程（Metaheuristics, Constraint Programming, and Industrial Engineering）

* ⬜ [[do-ch14-s01-local-search-simulated-annealing-and-tabu|14.1 局部搜索（2-opt / Lin-Kernighan）、模拟退火与禁忌搜索]]
* ⬜ [[do-ch14-s02-large-neighborhood-search-and-cp|14.2 自适应大邻域搜索（ALNS）、约束规划（Constraint Programming / CP-SAT）与混合 MIP+CP 调度]]
* ⬜ [[do-ch14-s03-solver-engineering-ortools-highs-scip|14.3 现代开源/商业 MIP 求解器工程对比（HiGHS / SCIP / OR-Tools CP-SAT / Gurobi）与建模提速避坑清单]]

---

## 五支柱跨书核心桥梁矩阵

| 底层思想 | 🧩 离散优化 (`do-`) | 📈 连续优化 (`co-`) | 🧊 线性代数 (`la-`) | 📘 数学分析 (`ma-`) | 🎲 概率随机 (`pr-` 预留) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **图、树与线性基** | [[do-ch01-s02-graphs-trees-and-minimum-spanning-trees\|1.2 最小生成树]] / [[do-ch09-s01-matroid-axioms-and-examples\|9.1 拟阵公理]] | [[co-ch02-s02-extreme-points-vertices-and-bfs\|2.2 基可行解 BFS]] | [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff\|3.4 图关联矩阵与基尔霍夫]] | [[ma-ch01-s02-sets-functions-and-cardinality\|1.2 集合与映射]] | [[pr-ch01-s02-probability-spaces-and-measure\|1.2 概率空间与测度]] |
| **凸性与多面体分离** | [[do-ch05-s01-lp-relaxation-convex-hull-and-integrality-gap\|5.1 整数凸包]] / [[do-ch07-s02-valid-inequalities-facets-and-cover-cuts\|7.2 刻面与割平面]] | [[co-ch04-s03-farkas-lemma-and-zero-sum-games\|4.3 Farkas 引理]] / [[co-ch08-s02-slater-condition-and-strong-duality\|8.2 Slater 强对偶]] | [[la-ch03-s03-rank-nullity-and-four-subspaces\|3.3 四大基本子空间]] | [[ma-ch14-s01-convex-sets-and-separating-hyperplane\|14.1 超平面分离定理]] | [[pr-ch02-s03-expectation-and-jensen-inequality\|2.3 期望与 Jensen 不等式]] |
| **对偶、流与定价** | [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson\|2.1 最大流最小割]] / [[do-ch12-s02-lp-rounding-and-primal-dual-schema\|12.2 原始-对偶近似]] | [[co-ch04-s02-strong-duality-theorem\|4.2 强对偶与影子价格]] / [[co-ch04-s04-dual-simplex-and-sensitivity-analysis\|4.4 对偶单纯形]] | [[la-ch04-s03-dual-spaces-and-transpose\|4.3 对偶空间与转置]] | [[ma-ch10-s05-extrema-and-lagrange-multipliers\|10.5 Lagrange 乘子]] | [[pr-ch07-s01-risk-measures-var-and-cvar\|7.1 风险度量 VaR/CVaR]] |
| **半正定与随机切割** | [[do-ch13-s02-goemans-williamson-max-cut-sdp\|13.2 Goemans-Williamson Max-Cut]] | [[co-ch07-s03-semidefinite-programming-and-lmi\|7.3 半定规划 SDP]] | [[la-ch08-s05-spectral-theorem-and-quadratic-forms\|8.5 谱定理与正定阵]] / [[la-ch14-s01-spectral-graph-theory-and-laplacian\|14.1 谱图论]] | [[ma-ch10-s03-chain-rule-hessian-and-taylor\|10.3 Hessian 极值]] | [[pr-ch04-s02-multivariate-gaussian-and-ellipsoids\|4.2 多元高斯与随机超平面]] |
| **稀疏、子集与集中界** | [[do-ch10-s03-nemhauser-wolsey-greedy-and-applications\|10.3 次模子集选择]] / [[do-ch13-s01-randomized-rounding-and-chernoff-bounds\|13.1 随机舍入]] | [[co-ch10-s01-proximal-operator-and-ista-fista\|10.1 LASSO / FISTA]] | [[la-ch09-s01-svd-and-eckart-young\|9.1 SVD 低秩]] / [[la-ch14-s02-compressed-sensing-and-sparse-recovery\|14.2 压缩感知]] | [[ma-ch03-s01-metric-spaces-and-norms\|3.1 范数空间]] | [[pr-ch03-s04-concentration-inequalities-hoeffding-chernoff\|3.4 Hoeffding/Chernoff 界]] |
| **大规模分解与随机搜索** | [[do-ch08-s01-cutting-stock-and-column-generation-ip\|8.1 分支定价]] / [[do-ch14-s01-local-search-simulated-annealing-and-tabu\|14.1 模拟退火]] | [[co-ch13-s01-dantzig-wolfe-and-column-generation\|13.1 列生成]] / [[co-ch13-s02-benders-decomposition\|13.2 Benders 分解]] | [[la-ch08-s03-perron-frobenius-and-pagerank\|8.3 Markov 稳态]] | [[ma-ch03-s05-complete-metric-spaces-and-baire\|3.5 压缩映射]] | [[pr-ch05-s03-markov-chains-and-mixing-times\|5.3 马尔可夫链混合时间]] / [[pr-ch06-s02-martingales-and-azuma-hoeffding\|6.2 鞅论]] |

---

## 本书学习进度数据库

![[math-tracker.base]]
