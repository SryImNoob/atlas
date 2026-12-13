---
title: "《线性代数：几何、结构、证明与计算》全书总目录"
type: moc
aliases:
  - "Linear Algebra MOC"
  - "线性代数总目录"
  - "线性代数：几何、结构、证明与计算"
tags:
  - math/linear-algebra
  - math/moc
updated: 2026-12-11
---

# 🧊 《线性代数：几何、结构、证明与计算》全书总目录

> [!abstract] 教材定位与导航
> 本书融合 **Gilbert Strang**（四子空间与几何直觉）、**Sheldon Axler**（抽象线性映射与概念优雅）、**Hoffman & Kunze**（标准形与代数深度）以及 **Trefethen & Bau**（数值稳定性与大规模计算）四大经典流派，坚持 **几何直觉 × 严密证明 × 现实计算** 三位一体。
>
> * 🏠 返回总入口：[[math-home|HanVault 数学知识库总入口]]
> * 📘 姊妹教材：[[ma-moc|《数学分析：严谨、历史与计算》全书总目录]]
> * 📊 编纂进度：共 5 卷 / 14 章 / 50 节（`✅` 已成稿 **8** 节；`⬜` 规划待撰）

---

## Part I：方程组、矩阵与四个基本子空间（Systems, Matrices & Four Subspaces）

### Chapter 01：向量、线性组合与几何直觉（Vectors, Linear Combinations, and Geometry）

* ✅ [[la-ch01-s01-history-nine-chapters-to-grassmann|1.1 历史长河：从《九章算术》“方程术”、高斯消元，到 Grassmann《扩张论》与向量空间诞生]]
* ✅ [[la-ch01-s02-vectors-dot-products-and-geometry|1.2 向量、线性组合、点积、Cauchy-Schwarz 不等式与高维几何直觉]]
* ✅ [[la-ch01-s03-matrix-multiplication-four-views|1.3 矩阵乘法的四种视角（逐元素内积、列视角、行视角、列行秩一外积与分块）]]

### Chapter 02：线性方程组、消元与 LU 分解（Solving Linear Systems and LU Factorization）

* ✅ [[la-ch02-s01-gaussian-elimination-and-rref|2.1 高斯消元、行最简阶梯形（RREF）与主元/自由变量通解结构]]
* ✅ [[la-ch02-s02-elementary-matrices-and-lu|2.2 初等矩阵与 LU 分解]] — $A = LU$ 与 $PA = LU$ 分解（计算复杂度与复算优势）
* ✅ [[la-ch02-s03-inverses-and-block-matrices|2.3 逆矩阵、Gauss-Jordan 算法、分块矩阵与 Schur 补（Schur Complement）]]
* ✅ [[la-ch02-s04-numerical-pivoting-and-stability|2.4 数值线代初探：无主元消元的浮点崩溃与部分选主元（Partial Pivoting）]]

### Chapter 03：向量空间、基与四个基本子空间（Vector Spaces, Basis, and the Four Fundamental Subspaces）

* ⬜ [[la-ch03-s01-abstract-vector-spaces-and-subspaces|3.1 抽象向量空间公理与子空间]] — 多项式空间、连续函数空间 $C([a,b])$ 与微分方程解空间
* ⬜ [[la-ch03-s02-independence-span-and-basis|3.2 线性无关、张成、基与维数（Steinitz 替换定理与基扩充定理）]]
* ⬜ [[la-ch03-s03-rank-nullity-and-four-subspaces|3.3 Strang 线性代数基本定理：四个基本子空间的维数、秩-零化度定理与正交关系]]
* ⬜ [[la-ch03-s04-graphs-incidence-matrices-and-kirchhoff|3.4 现实建模：图论关联矩阵、电路基尔霍夫定律与网络守恒方程]]

---

## Part II：线性映射、行列式与对偶空间（Linear Maps, Determinants & Duals）

### Chapter 04：线性变换与矩阵表示（Linear Transformations and Matrix Representations）

* ⬜ [[la-ch04-s01-linear-maps-kernel-and-image|4.1 线性映射、核（Kernel）与像（Image）及同构]] — $\mathcal{L}(V, W)$ 空间结构
* ⬜ [[la-ch04-s02-change-of-basis-and-similarity|4.2 基变换、坐标矩阵与相似变换]] — $B = P^{-1}AP$：同一算子在不同坐标系下的面孔
* ⬜ [[la-ch04-s03-dual-spaces-and-transpose|4.3 对偶空间、线性泛函、对偶基与转置映射]] — $V^*$ 与转置映射 $T'$ 的几何本质
* ⬜ [[la-ch04-s04-quotient-spaces-and-isomorphism-theorems|4.4 商空间与线性代数第一同构定理]] — 商空间 $V/U$ 构造

### Chapter 05：行列式与体积几何（Determinants and Multilinear Geometry）

* ⬜ [[la-ch05-s01-determinant-as-signed-volume|5.1 历史与几何：行列式为何是有向体积缩放因子？（多重线性 + 交替性公理化导出）]]
* ⬜ [[la-ch05-s02-leibniz-cofactor-and-cramer|5.2 置换与 Leibniz 公式、余子式展开、伴随矩阵与 Cramer 法则]]
* ⬜ [[la-ch05-s03-determinants-in-calculus-and-geometry|5.3 跨书桥梁：Jacobian 行列式（衔接《数学分析》重积分变量替换）与超平行多面体体积]]

---

## Part III：正交性、最小二乘与内积空间（Orthogonality & Inner Product Spaces）

### Chapter 06：正交投影与最小二乘法（Orthogonality, Projections, and Least Squares）

* ⬜ [[la-ch06-s01-orthogonal-complements-and-projections|6.1 正交补空间、正交投影矩阵与正交分解定理]] — 满足 $P^2 = P = P^T$ 的几何投影
* ⬜ [[la-ch06-s02-least-squares-and-normal-equations|6.2 历史经典：高斯 1801 年预测谷神星轨道与最小二乘法]] — 正规方程 $A^T A \hat{x} = A^T b$ 与线性回归实战
* ⬜ [[la-ch06-s03-gram-schmidt-and-qr-factorization|6.3 Gram-Schmidt 正交化与 QR 分解]] — $A = QR$（CGS vs MGS 与 Householder 反射数值稳定性）
* ⬜ [[la-ch06-s04-regularization-and-ridge-regression|6.4 病态回归与 Tikhonov / 岭回归（Ridge Regression）的代数与几何机制]]

### Chapter 07：抽象内积空间与傅里叶桥梁（Abstract Inner Product Spaces and Fourier Bridge）

* ⬜ [[la-ch07-s01-inner-products-norms-and-riesz|7.1 实/复内积空间公理、平行四边形法则、极化恒等式与有限维 Riesz 表示定理]]
* ⬜ [[la-ch07-s02-orthogonal-polynomials-and-fourier|7.2 跨书桥梁：Legendre / Chebyshev 正交多项式与傅里叶级数]] — $L^2$ 空间中的正交投影
* ⬜ [[la-ch07-s03-adjoint-unitary-and-normal-operators|7.3 伴随算子、自伴（Hermitian）、酉/正交算子与正规算子]] — $T^*$ 的代数与几何角色

---

## Part IV：谱理论、奇异值分解与标准形（Spectral Theory, SVD & Canonical Forms）

### Chapter 08：特征值、特征向量与对角化（Eigenvalues, Eigenvectors, and Diagonalization）

* ⬜ [[la-ch08-s01-eigenvalues-characteristic-and-invariant-subspaces|8.1 从 Euler 刚体转动到特征多项式、不变子空间与代数/几何重数]]
* ⬜ [[la-ch08-s02-diagonalization-and-powers-of-matrices|8.2 可对角化充要条件、矩阵幂与 Markov 链稳态分布]] — $A^k$ 与 Fibonacci 闭式解
* ⬜ [[la-ch08-s03-perron-frobenius-and-pagerank|8.3 现实建模：Perron-Frobenius 定理与 Google PageRank 算法推导及 Python 实现]]
* ⬜ [[la-ch08-s04-matrix-exponential-and-linear-odes|8.4 跨书桥梁：矩阵指数与常系数线性微分方程组]] — $e^{At}$ 与 $\dot{x} = Ax$ 的相平面稳定性分析
* ⬜ [[la-ch08-s05-spectral-theorem-and-quadratic-forms|8.5 谱定理（实对称与复正规矩阵）、二次型、Sylvester 惯性定理与正定矩阵判据]]
* ⬜ [[la-ch08-s06-rayleigh-quotient-and-courant-fischer|8.6 Rayleigh 商、Courant-Fischer 极小极大定理、Weyl 特征值扰动界与 Cauchy 交错定理]]

### Chapter 09：奇异值分解与低秩世界（Singular Value Decomposition and the Low-Rank World）

* ✅ [[la-ch09-s01-svd-and-eckart-young|9.1 奇异值分解（SVD）存在性、四子空间全景、Eckart-Young 最佳低秩逼近定理与实战]]
* ⬜ [[la-ch09-s02-pseudoinverse-and-polar-decomposition|9.2 Moore-Penrose 广义逆与极分解]] — $A^+$ 最小范数最小二乘解与 $A = QS$
* ⬜ [[la-ch09-s03-pca-and-matrix-completion|9.3 数据科学基石：主成分分析（PCA）严格推导、特征脸与低秩矩阵补全直觉]]

### Chapter 10：不可对角化世界：Schur、Jordan 与有理标准形（Canonical Forms Beyond Diagonalization）

* ⬜ [[la-ch10-s01-schur-triangulation-and-cayley-hamilton|10.1 复 Schur 三角化定理（Axler 无行列式思路）与 Cayley-Hamilton 定理多视角证明]]
* ⬜ [[la-ch10-s02-minimal-polynomial-and-generalized-eigenspaces|10.2 极小多项式（Minimal Polynomial）、幂零算子与广义特征空间分解]]
* ⬜ [[la-ch10-s03-jordan-canonical-form|10.3 Jordan 标准形完整存在唯一性证明（及为何数值计算偏好 Schur 分解）]]
* ⬜ [[la-ch10-s04-rational-canonical-form-and-invariant-factors|10.4 任意域上的终极分类：循环子空间、不变因子与有理标准形（Frobenius Canonical Form）]]

---

## Part V：多重线性代数、数值线代与现代前沿（Multilinear, Numerical & AI Frontiers）

### Chapter 11：双线性型、张量与外代数（Bilinear Forms, Tensors, and Exterior Algebra）

* ⬜ [[la-ch11-s01-bilinear-sesquilinear-and-symplectic-forms|11.1 双线性型、半双线性型、Minkowski 时空度规与经典力学辛形式（Symplectic Forms）]]
* ⬜ [[la-ch11-s02-tensor-products-and-multilinear-maps|11.2 张量积的泛性质构造：摆脱“高维数组”误解]] — $V \otimes W$、Kronecker 积与量子纠缠
* ⬜ [[la-ch11-s03-exterior-algebra-and-wedge-product|11.3 外代数与楔积：行列式的终极本质]] — $\Lambda^k V$ 直通《数学分析》第 12 章微分形式

### Chapter 12：矩阵范数、条件数与扰动理论（Matrix Norms, Conditioning, and Perturbation Theory）

* ⬜ [[la-ch12-s01-operator-norms-and-schatten-norms|12.1 诱导算子范数、Frobenius 范数、核范数（Nuclear Norm）与谱半径]] — $1, 2, \infty$ 算子范数全景
* ⬜ [[la-ch12-s02-condition-number-and-backward-stability|12.2 条件数、Wilkinson 向后误差分析与 Hilbert 病态矩阵实验]] — $\kappa(A) = \sigma_{\max}/\sigma_{\min}$
* ⬜ [[la-ch12-s03-gershgorin-circles-and-pseudospectra|12.3 Gershgorin 圆盘定理（免特征多项式圈定特征值）与非正规矩阵的伪谱（Pseudospectra）]]

### Chapter 13：大规模迭代与数值算法（Large-Scale Iterative Algorithms）

* ⬜ [[la-ch13-s01-power-iteration-and-qr-algorithm|13.1 幂法、反幂法与 20 世纪十大算法之一：带位移的 QR 特征值算法]]
* ⬜ [[la-ch13-s02-krylov-subspaces-and-conjugate-gradient|13.2 Krylov 子空间、共轭梯度法（Conjugate Gradient）与 GMRES / Lanczos 思想]]
* ⬜ [[la-ch13-s03-randomized-numerical-linear-algebra|13.3 21 世纪前沿：随机 SVD（Halko-Martinsson-Tropp）秒级压缩超大规模矩阵]]

### Chapter 14：现代科学与 AI 中的线性代数（Linear Algebra in Modern Science, Engineering, and AI）

* ⬜ [[la-ch14-s01-spectral-graph-theory-and-laplacian|14.1 谱图论：图拉普拉斯矩阵（Graph Laplacian）、Fiedler 向量与谱聚类（Spectral Clustering）]]
* ⬜ [[la-ch14-s02-compressed-sensing-and-sparse-recovery|14.2 欠定方程组怎么解？稀疏恢复与压缩感知几何直觉]] — 从 $Ax = b$ 到 $\ell_1$ 稀疏求解
* ⬜ [[la-ch14-s03-deep-learning-attention-and-lora|14.3 大模型里的线性代数：反向传播的雅可比/VJP、Self-Attention 矩阵结构与 LoRA 微调]]

---

## 跨书双链桥梁（线性代数 × 数学分析）

| 核心主题 | 🧊 线性代数侧 | 📘 数学分析侧 | 融合意义 |
| :--- | :--- | :--- | :--- |
| **局部线性化与微分** | [[la-ch01-s01-history-nine-chapters-to-grassmann\|1.1 线性性与叠加原理]] / [[la-ch04-s01-linear-maps-kernel-and-image\|4.1 线性映射]] | [[ma-ch05-s01-derivative-and-linear-approximation\|5.1 导数与线性逼近]] / [[ma-ch10-s02-total-derivative-and-jacobian\|10.2 全微分与 Jacobian]] | 多元导数即局部最佳线性逼近，链式法则即矩阵乘法 |
| **内积与正交逼近** | [[la-ch01-s02-vectors-dot-products-and-geometry\|1.2 点积与 Cauchy-Schwarz]] / [[la-ch07-s02-orthogonal-polynomials-and-fourier\|7.2 抽象内积与正交多项式]] | [[ma-ch09-s03-l2-convergence-and-parseval\|9.3 傅里叶级数与 Parseval]] / [[ma-ch13-s04-lp-spaces-and-hilbert-bridge\|13.4 Lp 与 Hilbert 空间]] | 傅里叶展开本质是无限维内积空间中的正交投影 |
| **体积与变量替换** | [[la-ch05-s01-determinant-as-signed-volume\|5.1 行列式作为有向体积]] / [[la-ch05-s03-determinants-in-calculus-and-geometry\|5.3 Jacobian 行列式]] | [[ma-ch11-s03-change-of-variables-jacobian\|11.3 重积分变量替换]] | 极/球坐标雅可比伸缩因子背后的几何本质 |
| **二阶极值与正定性** | [[la-ch08-s05-spectral-theorem-and-quadratic-forms\|8.5 谱定理与正定二次型]] | [[ma-ch10-s03-chain-rule-hessian-and-taylor\|10.3 Hessian 与多元 Taylor]] | 局部极小值二阶判据与牛顿优化法的正定性要求 |
| **紧致性与奇异值** | [[la-ch09-s01-svd-and-eckart-young\|9.1 SVD 与 Eckart-Young]] | [[ma-ch04-s03-continuous-functions-on-compact-sets\|4.3 Weierstrass 极值定理]] | 单位球面紧致保证了最大奇异值（算子 2-范数）必达极值 |
| **级数与线性动力系统** | [[la-ch08-s04-matrix-exponential-and-linear-odes\|8.4 矩阵指数与线性 ODE]] | [[ma-ch08-s03-rigorous-transcendental-functions\|8.3 幂级数定义指数函数]] | 用特征值与 Jordan 块分析连续动力系统与稳定性 |
| **外代数与广义 Stokes** | [[la-ch11-s03-exterior-algebra-and-wedge-product\|11.3 外代数与楔积]] | [[ma-ch12-s04-differential-forms-and-generalized-stokes\|12.4 微分形式与广义 Stokes]] | 统一 Green / Gauss / Stokes 三大积分定理的代数地基 |

---

## 本书学习进度数据库

![[math-tracker.base]]
