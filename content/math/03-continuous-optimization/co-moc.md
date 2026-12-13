---
title: "00 总目录（连续优化）"
type: moc
aliases:
  - "Continuous Optimization MOC"
  - "连续优化总目录"
  - "连续优化：从线性规划、凸分析到现代算法"
tags:
  - math/continuous-optimization
  - math/optimization
  - math/moc
updated: 2026-12-12
---

# 📈 《连续优化：从线性规划、凸分析到现代算法》全书总目录

> [[math-home|← 返回 HanVault 数学总入口]] ｜ [[ma-moc|📘 《数学分析》]] ｜ [[la-moc|🧊 《线性代数》]] ｜ [[do-moc|🧩 姊妹篇：《离散与组合优化》]] ｜ [[math-tracker.base|📊 进度追踪数据库]]

> [!abstract] 教材定位与阅读指南
> 本书是 HanVault 五支柱数学与运筹知识库的第三支柱，融合 **Bertsimas & Tsitsiklis**（线性规划几何与对偶）、**Boyd & Vandenberghe**（凸分析与锥规划大一统）、**Yurii Nesterov**（复杂度下界与加速一阶法）以及 **Nocedal & Wright**（数值优化与内点法）四大流派，围绕 **「凸性、对偶性与连续迭代收敛」** 三条主脉，全覆盖**运筹工业系统**、**数据科学与 AI**、**博弈与经济学**三大应用域。
>
> 每节采用统一的 **6 模块美式教材结构**：历史与现实引子 → 折叠背景补给站 → 直觉与核心定义 → 核心定理（草稿思维 + 折叠正式证明）→ 现实应用与 Python 实战（`scipy.optimize` / `cvxpy` / `numpy` / `matplotlib`）→ 分层思考题。
>
> **编写进度图例**：`✅` 已完稿（共 **9** 节：第 1 章全章 `1.1`–`1.4`、第 2 章全章 `2.1`–`2.4` 与强对偶样章 `4.2`）｜ `⬜` 规划待撰（全书共 5 篇 / 15 章 / 52 节）。

---

## 全书知识演进地图

```mermaid
flowchart LR
    P1["Part I：线性规划地基<br/>(Ch01-04 建模、多面体、单纯形与对偶)"]
    P2["Part II：凸分析与锥大一统<br/>(Ch05-08 凸集/凸函数、LP/QP/SOCP/SDP 与 KKT)"]
    P3["Part III：一阶与分裂算法<br/>(Ch09-10 梯度下降、Nesterov 加速、近端与 ADMM)"]
    P4["Part IV：二阶、内点与分解<br/>(Ch11-13 牛顿/BFGS、椭球/内点法与 D-W/Benders)"]
    P5["Part V：不确定性与 AI 前沿<br/>(Ch14-15 随机/鲁棒优化、CVaR、SGD/OCO 与非凸)"]

    P1 --> P2
    P2 --> P3
    P2 --> P4
    P1 --> P4
    P3 --> P5
    P4 --> P5
```

---

## Part I：线性规划——建模、几何、单纯形与对偶（Linear Programming Foundations）

### Chapter 01：优化的诞生与线性建模艺术（The Birth of Optimization and Linear Modeling）
- ✅ [[co-ch01-s01-history-fermat-kantorovich-dantzig|1.1 优化的诞生：从费马极值、康托罗维奇胶合板厂到丹齐格的空军排程]]
- ✅ [[co-ch01-s02-standard-form-and-modeling-grammar|1.2 线性规划的标准型与建模语法（松弛/剩余/自由变量拆分与等价性证明）]]
- ✅ [[co-ch01-s03-nonlinear-to-linear-tricks|1.3 化非线为线性的建模艺术（绝对值、极小极大、分段线性凸函数、Charnes-Cooper 分式规划与 L1/L∞ 回归）]]
- ✅ [[co-ch01-s04-industrial-and-ml-lp-models|1.4 全域经典建模实战：炼油混配、多期排产、金融现金流匹配、电力 DC-OPF 与广告预算分配]]

### Chapter 02：多面体几何与线性规划基本定理（Polyhedral Geometry and Fundamental Theorem of LP）
- ✅ [[co-ch02-s01-polyhedra-halfspaces-and-convex-hulls|2.1 超平面、半空间、多面体（Polyhedra）、多胞体（Polytopes）与凸组合]]
- ✅ [[co-ch02-s02-extreme-points-vertices-and-bfs|2.2 几何与代数的奇迹：极点（Extreme Point）↔ 顶点（Vertex）↔ 基本可行解（BFS）等价性证明]]
- ✅ [[co-ch02-s03-degeneracy-and-polyhedral-dimension|2.3 退化（Degeneracy）的几何与代数本质、冗余约束与多面体有效维数]]
- ✅ [[co-ch02-s04-fundamental-theorem-and-minkowski-weyl|2.4 线性规划基本定理（最优解必在极点取到）与 Minkowski-Weyl 表示定理]]

### Chapter 03：单纯形法与计算线性代数引擎（The Simplex Method and Computational Linear Algebra）
- ⬜ [[co-ch03-s01-simplex-geometry-and-reduced-costs|3.1 沿多面体棱爬坡：基方向、比值检验与检验数（Reduced Costs）推导]]
- ⬜ [[co-ch03-s02-simplex-tableau-and-pivoting|3.2 完整单纯形表、高斯消元换基、无界性与多重最优解判别]]
- ⬜ [[co-ch03-s03-cycling-and-anti-cycling-rules|3.3 退化死循环（Beale 反例）、词典序法则与 Bland 规则有限终止严格证明]]
- ⬜ [[co-ch03-s04-initial-bfs-two-phase-and-big-m|3.4 初始基可行解构造：两阶段法（Two-Phase）与大 M 法（Big-M）对比与数值陷阱]]
- ⬜ [[co-ch03-s05-revised-simplex-and-klee-minty|3.5 工业修正单纯形法（稀疏 LU 更新）、Klee-Minty 指数反例与 Spielman-Teng 平滑分析]]

### Chapter 04：线性对偶、博弈论与灵敏度分析（Linear Duality, Game Theory, and Sensitivity）
- ⬜ [[co-ch04-s01-deriving-the-dual-and-economics|4.1 外部资源收购博弈、拉格朗日松弛与一般形式对偶转换速查表]]
- ✅ [[co-ch04-s02-strong-duality-theorem|4.2 弱对偶、强对偶与互补松弛：从冯·诺依曼的顿悟到影子价格]]
- ⬜ [[co-ch04-s03-farkas-lemma-and-zero-sum-games|4.3 Farkas 引理、择一定理家族与冯·诺依曼二人零和博弈极小极大定理]]
- ⬜ [[co-ch04-s04-dual-simplex-and-sensitivity-analysis|4.4 对偶单纯形法（分支定界热启动引擎）、影子价格有效区间与最优值函数灵敏度]]

---

## Part II：凸分析、锥规划大一统与 KKT 对偶（Convex Analysis, Cones & KKT）

### Chapter 05：凸集与超平面分离（Convex Sets and Separating Hyperplanes）
- ⬜ [[co-ch05-s01-affine-convex-sets-and-cones|5.1 仿射集、凸集、凸锥（非负象限、二阶锥、半正定锥）与保凸运算]]
- ⬜ [[co-ch05-s02-projection-and-separating-hyperplanes|5.2 闭凸集投影定理、支撑超平面与超平面分离定理（强对偶的纯几何心脏）]]
- ⬜ [[co-ch05-s03-dual-cones-and-generalized-inequalities|5.3 对偶锥、自对偶锥与多目标优化中的 Pareto 最优前沿]]

### Chapter 06：凸函数与次微分学（Convex Functions and Subdifferential Calculus）
- ⬜ [[co-ch06-s01-convex-functions-epigraphs-and-jensen|6.1 凸函数、上方图（Epigraph）、一阶/二阶凸性判别与 Jensen 不等式]]
- ⬜ [[co-ch06-s02-strong-convexity-and-smoothness|6.2 强凸性与光滑性（Lipschitz 连续梯度）、条件数及其共轭对偶关系]]
- ⬜ [[co-ch06-s03-conjugates-and-subgradients|6.3 Fenchel 共轭函数、非光滑凸函数的次梯度（Subgradient）与次微分运算法则]]

### Chapter 07：锥优化大一统——LP、QP、SOCP 与 SDP（The Conic Optimization Hierarchy）
- ⬜ [[co-ch07-s01-quadratic-programming-and-markowitz|7.1 二次规划（QP）：Markowitz 均值-方差投资组合、支持向量机（SVM）与模型预测控制（MPC）]]
- ⬜ [[co-ch07-s02-second-order-cone-programming|7.2 二阶锥规划（SOCP）：几何鲁棒设计、天线波束成形与高斯机会约束转化]]
- ⬜ [[co-ch07-s03-semidefinite-programming-and-lmi|7.3 半定规划（SDP）与线性矩阵不等式（LMI）：特征值优化、核范数低秩补全与组合松弛桥梁]]
- ⬜ [[co-ch07-s04-disciplined-convex-programming-cvxpy|7.4 规范凸规划（DCP）语法体系与 CVXPY 工业建模工程实践]]

### Chapter 08：拉格朗日对偶与 KKT 最优性条件（Lagrangian Duality and KKT Optimality Conditions）
- ⬜ [[co-ch08-s01-lagrangian-dual-function-and-weak-duality|8.1 拉格朗日函数、对偶函数（恒凹！）与对一般非凸问题依然成立的弱对偶下界]]
- ⬜ [[co-ch08-s02-slater-condition-and-strong-duality|8.2 Slater 约束规范、强对偶分离超平面证明与极小极大鞍点（Saddle-Point）解释]]
- ⬜ [[co-ch08-s03-kkt-conditions-and-fenchel-duality|8.3 KKT 充要条件（微积分乘子 + LP 强对偶 + 凸优化三路合流）与 Fenchel-Rockafellar 对偶]]
- ⬜ [[co-ch08-s04-kkt-applications-svm-waterfilling-ot|8.4 KKT 解析之美：无线通信注水算法、SVM 对偶核技巧与熵正则最优传输（Sinkhorn 算法）]]

---

## Part III：一阶加速、近端算子与分布式分裂算法（First-Order & Splitting Methods）

### Chapter 09：梯度下降与 Nesterov 加速（Gradient Descent and Nesterov Acceleration）
- ⬜ [[co-ch09-s01-gradient-descent-and-line-search|9.1 梯度下降、回溯线搜索（Armijo-Wolfe）与收敛率严格证明（光滑凸与强凸）]]
- ⬜ [[co-ch09-s02-subgradient-and-mirror-descent|9.2 非光滑次梯度法、镜像下降（Mirror Descent）与 Bregman 散度几何]]
- ⬜ [[co-ch09-s03-nesterov-acceleration-and-lower-bounds|9.3 一阶黑盒复杂度下界（Nemirovski-Yudin）与 Nesterov 加速梯度动量奇迹]]
- ⬜ [[co-ch09-s04-frank-wolfe-and-projected-gradient|9.4 约束一阶法：投影梯度（PGD）与无投影条件梯度法（Frank-Wolfe 算法）]]

### Chapter 10：近端算法、ADMM 与坐标下降（Proximal Algorithms, ADMM, and Coordinate Descent）
- ⬜ [[co-ch10-s01-proximal-operator-and-ista-fista|10.1 近端算子（Proximal Operator）、软阈值算子与 ISTA/FISTA 求解 LASSO 与压缩感知]]
- ⬜ [[co-ch10-s02-augmented-lagrangian-and-admm|10.2 增广拉格朗日（ALM）与交替方向乘子法（ADMM）：大规模分布式机器学习与图像去噪]]
- ⬜ [[co-ch10-s03-coordinate-descent-and-douglas-rachford|10.3 坐标下降法（Coordinate Descent）与单调算子分裂（Douglas-Rachford）大一统视角]]

---

## Part IV：二阶法、内点法与大规模连续分解（Second-Order, Interior-Point & Decomposition）

### Chapter 11：牛顿、拟牛顿与信赖域方法（Newton, Quasi-Newton, and Trust-Region Methods）
- ⬜ [[co-ch11-s01-newton-method-and-quadratic-convergence|11.1 阻尼牛顿法、局部二次收敛严格证明与自和谐函数仿射不变性]]
- ⬜ [[co-ch11-s02-bfgs-lbfgs-and-conjugate-gradient|11.2 拟牛顿法（BFGS / L-BFGS）与非线性共轭梯度法]]
- ⬜ [[co-ch11-s03-trust-region-and-gauss-newton|11.3 信赖域方法（Trust-Region）与非线性最小二乘（Gauss-Newton / Levenberg-Marquardt）]]

### Chapter 12：椭球法与内点法革命（Ellipsoid and Interior-Point Methods）
- ⬜ [[co-ch12-s01-ellipsoid-method-and-khachiyan|12.1 1979 Khachiyan 历史突破：椭球法体积指数衰减证明与“分离等价于优化”]]
- ⬜ [[co-ch12-s02-log-barrier-and-central-path|12.2 1984 Karmarkar 革命：对数障碍函数（Log-Barrier）与中心路径（Central Path）]]
- ⬜ [[co-ch12-s03-primal-dual-interior-point-methods|12.3 原始-对偶路径跟踪法、多项式复杂度证明、Mehrotra 预测-校正与现代锥内点求解器]]

### Chapter 13：大规模连续分解方法（Large-Scale Decomposition in Continuous Optimization）
- ⬜ [[co-ch13-s01-dantzig-wolfe-and-column-generation|13.1 Dantzig-Wolfe 分解与列生成（用内部市场价格协调超大规模多部门系统）]]
- ⬜ [[co-ch13-s02-benders-decomposition|13.2 Benders 分解：投影主变量并迭代切入可行割与最优割]]

---

## Part V：不确定性、在线学习与 AI 非凸优化（Uncertainty, Online & Non-Convex AI）

### Chapter 14：随机规划与鲁棒优化（Stochastic and Robust Optimization）
- ⬜ [[co-ch14-s01-two-stage-stochastic-programming|14.1 两阶段随机规划（Recourse Model）、随机解价值（VSS）与样本均值逼近（SAA）]]
- ⬜ [[co-ch14-s02-cvar-and-chance-constrained-optimization|14.2 风险厌恶优化：条件风险价值 CVaR（Rockafellar-Uryasev LP 转化）与机会约束]]
- ⬜ [[co-ch14-s03-robust-and-distributionally-robust-optimization|14.3 鲁棒优化（盒式/多面体/椭球不确定集对偶重铸）与 Wasserstein 分布鲁棒优化（DRO）]]

### Chapter 15：面向 AI 的随机、在线与非凸优化（Stochastic, Online, and Non-Convex Optimization for AI）
- ⬜ [[co-ch15-s01-sgd-variance-reduction-and-adam|15.1 随机梯度下降（SGD）、SVRG 方差缩减与自适应方法（AdaGrad / RMSProp / Adam）]]
- ⬜ [[co-ch15-s02-online-convex-optimization-and-regret|15.2 在线凸优化（OCO）、遗憾界（Regret Bounds）与乘法权重更新（MWU）]]
- ⬜ [[co-ch15-s03-nonconvex-landscapes-saddles-and-dl|15.3 非凸优化地形：逃离严格鞍点、Polyak-Łojasiewicz 条件与深度神经网络的隐式正则化]]

---

## 五支柱跨书核心桥梁矩阵

| 底层思想 | 📘 数分 (`ma-`) | 🧊 线代 (`la-`) | 📈 连续优化 (`co-`) | 🧩 离散优化 (`do-`) | 🎲 概率 (`pr-` 预留) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **凸性与分离** | [[ma-ch14-s01-convex-sets-and-separating-hyperplane\|14.1 超平面分离]] | [[la-ch03-s03-rank-nullity-and-four-subspaces\|3.3 四基本子空间]] | [[co-ch04-s03-farkas-lemma-and-zero-sum-games\|4.3 Farkas 引理]] / [[co-ch05-s02-projection-and-separating-hyperplanes\|5.2 分离定理]] | [[do-ch07-s02-valid-inequalities-facets-and-cover-cuts\|7.2 多面体刻面与割平面]] | [[pr-ch02-s03-expectation-and-jensen-inequality\|2.3 期望与 Jensen 不等式]] |
| **对偶与定价** | [[ma-ch10-s05-extrema-and-lagrange-multipliers\|10.5 Lagrange 乘子]] | [[la-ch04-s03-dual-spaces-and-transpose\|4.3 对偶空间与转置]] | [[co-ch04-s02-strong-duality-theorem\|4.2 强对偶与影子价格]] / [[co-ch08-s03-kkt-conditions-and-fenchel-duality\|8.3 KKT 对偶]] | [[do-ch02-s01-max-flow-min-cut-and-ford-fulkerson\|2.1 最大流最小割]] / [[do-ch12-s02-lp-rounding-and-primal-dual-schema\|12.2 原始-对偶近似]] | [[pr-ch07-s01-risk-measures-var-and-cvar\|7.1 VaR 与 CVaR 风险度量]] |
| **二阶与正定** | [[ma-ch10-s03-chain-rule-hessian-and-taylor\|10.3 Hessian 极值]] | [[la-ch08-s05-spectral-theorem-and-quadratic-forms\|8.5 谱定理与正定阵]] | [[co-ch07-s03-semidefinite-programming-and-lmi\|7.3 SDP 半定规划]] / [[co-ch11-s01-newton-method-and-quadratic-convergence\|11.1 牛顿法]] | [[do-ch13-s02-goemans-williamson-max-cut-sdp\|13.2 Max-Cut SDP 近似]] | [[pr-ch04-s02-multivariate-gaussian-and-ellipsoids\|4.2 多元高斯与置信椭球]] |
| **低秩与稀疏** | [[ma-ch03-s01-metric-spaces-and-norms\|3.1 范数球与等价性]] | [[la-ch09-s01-svd-and-eckart-young\|9.1 SVD 低秩逼近]] / [[la-ch14-s02-compressed-sensing-and-sparse-recovery\|14.2 压缩感知]] | [[co-ch01-s03-nonlinear-to-linear-tricks\|1.3 L1 鲁棒回归]] / [[co-ch10-s01-proximal-operator-and-ista-fista\|10.1 LASSO 与 FISTA]] | [[do-ch10-s03-nemhauser-wolsey-greedy-and-applications\|10.3 次模子集选择]] | [[pr-ch03-s04-concentration-inequalities-hoeffding-chernoff\|3.4 Hoeffding / Chernoff 集中界]] |
| **迭代与收敛** | [[ma-ch02-s07-modeling-convergence-rates\|2.7 收敛阶]] / [[ma-ch03-s05-complete-metric-spaces-and-baire\|3.5 压缩映射]] | [[la-ch12-s02-condition-number-and-backward-stability\|12.2 条件数]] / [[la-ch13-s02-krylov-subspaces-and-conjugate-gradient\|13.2 共轭梯度]] | [[co-ch09-s03-nesterov-acceleration-and-lower-bounds\|9.3 Nesterov 加速]] / [[co-ch15-s01-sgd-variance-reduction-and-adam\|15.1 SGD 与 Adam]] | [[do-ch14-s01-local-search-simulated-annealing-and-tabu\|14.1 局部搜索与模拟退火]] | [[pr-ch05-s03-markov-chains-and-mixing-times\|5.3 马尔可夫链]] / [[pr-ch06-s02-martingales-and-azuma-hoeffding\|6.2 鞅与 Azuma 界]] |

> [!tip]- 预留第五支柱：`05-probability-and-stochastic-processes/` 核心双链锚点速查
> 本书涉及不确定性、风险度量与随机算法时统一指向以下标准预留锚点，待《概率论与随机过程》开撰后将自动无缝合流：
> * [[pr-ch01-s02-probability-spaces-and-measure|概率空间、Kolmogorov 公理与测度桥梁]]
> * [[pr-ch02-s03-expectation-and-jensen-inequality|期望、条件期望与 Jensen 不等式]]
> * [[pr-ch03-s04-concentration-inequalities-hoeffding-chernoff|集中不等式（Markov / Hoeffding / Chernoff 界）]]
> * [[pr-ch04-s02-multivariate-gaussian-and-ellipsoids|多元高斯分布、协方差与置信椭球]]
> * [[pr-ch05-s03-markov-chains-and-mixing-times|马尔可夫链、稳态分布与混合时间]]
> * [[pr-ch06-s02-martingales-and-azuma-hoeffding|鞅论与 Azuma-Hoeffding 不等式]]
> * [[pr-ch07-s01-risk-measures-var-and-cvar|风险度量：VaR 与条件风险价值 CVaR]]

---

## 本书学习进度数据库

![[math-tracker.base]]
