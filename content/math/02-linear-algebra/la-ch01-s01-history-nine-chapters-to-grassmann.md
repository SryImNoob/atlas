---
title: "1.1 从《九章算术》到向量空间"
book: linear-algebra
part: "Part I"
chapter: "01"
section: "01"
type: section
mastery: todo
aliases:
  - "History of Linear Algebra"
  - "Linearity"
  - "Superposition Principle"
  - "九章算术方程术"
  - "线性性"
  - "叠加原理"
prerequisites: []
bridges:
  - "[[ma-ch05-s01-derivative-and-linear-approximation]]"
  - "[[ma-ch05-s03-lhopital-and-taylor-expansions]]"
  - "[[ma-ch10-s02-total-derivative-and-jacobian]]"
  - "[[la-ch03-s01-abstract-vector-spaces-and-subspaces]]"
  - "[[la-ch06-s02-least-squares-and-normal-equations]]"
tags:
  - math/linear-algebra
  - math/history
  - math/linearity
updated: 2026-12-10
---

# 第 1 章 第 1 节：从《九章算术》到现代向量空间——线性代数是怎么诞生的（From the *Nine Chapters* to Modern Vector Spaces）

> [!quote] Hermann Grassmann（1862，《扩张论》第二版序言）
> “我深知——即便这话听上去有些狂妄——纵然这部著作在接下来的十七年、甚至更长时间里依然无人问津……终有一天，它会被人们从遗忘的尘埃中重新掘出，因为真理是永恒的，它终将等到能够读懂它的时代。”

---

## 1. 历史与现实引子：一场跨越两千年的思想接力

如果你翻开一本传统教材，线性代数往往在第一页就直接甩出一堆矩阵乘法和行列式公式，仿佛它们是从石头缝里蹦出来的机械算术。但事实上，**线性代数（Linear Algebra）**的诞生史，是人类把“解方程的手艺”一步步升华为“洞察高维空间结构的望远镜”的壮丽史诗——而且它的起点，远比“矩阵”这个词早了将近两千年。

### 跨越两千年的六座里程碑

1. **公元 1 世纪 · 汉代《九章算术》“方程术”**：
   早在西汉至东汉成书的《九章算术》第八章《方程》里，中国古代数学家就面对着如何根据不同品质谷物的产量推算每束谷物实重的问题（著名的“上中下禾”题）。他们没有把方程写成冗长的文字，而是直接拿竹制**算筹（Counting Rods）**在算盘板上摆成一个矩形数阵——**每一竖列对应一个方程**，然后用**“直除法”**（列与列之间乘系数相减消元）把数阵化为三角形，从底向上回代求解！更令人惊叹的是，为了在消元相减时处理“不够减”的情况，《九章算术》顺手发明了人类历史上最早系统化的**“正负术”**（红筹为正、黑筹为负的负数加减法则）。这套方法本质上就是现代的**高斯消元法**，比欧洲早了近 1800 年。

2. **1683–1693 · 关孝和与莱布尼茨的行列式萌芽**：
   有趣的是，在历史上，**行列式（Determinant）比矩阵早诞生了整整 160 年**！1683 年，日本和算宗师**关孝和（Seki Takakazu）**在《解伏题之法》中研究高次方程组消元时给出了一般行列式的展开规则；十年后的 1693 年，德国数学家**莱布尼茨（Gottfried Wilhelm Leibniz）**在写给洛必达（L'Hôpital）的信中，用双下标 $10, 11, 12$ 标记系数，独立发现了线性方程组有解的判别式——现代双下标矩阵记号 $a_{ij}$ 的精神源头正始于此。

3. **1801–1809 · 高斯追踪失踪的谷神星（Ceres）**：
   1801 年元旦，意大利天文学家皮亚齐（Giuseppe Piazzi）发现了小行星**谷神星**，但仅仅追踪了 41 天、观测到不到 $3^\circ$ 的微弱弧段后，它就隐没在太阳的强光后面彻底失踪了。全欧洲的天文学家都束手无策，直到年仅 24 岁的**高斯（Carl Friedrich Gauss）**出手。高斯建立了一套超定线性方程组，结合他独创的**最小二乘法（Least Squares）**（详见 [[la-ch06-s02-least-squares-and-normal-equations|第 6.2 节]]）与系统化的行消元流程，精准预言了谷神星年底重现天空的坐标——天文学家把望远镜指过去，谷神星就在那儿！1809 年高斯在《天体运动论》中把这套消元法公之于众，后世称其为**高斯消元法（Gaussian Elimination）**。

4. **1844 · 格拉斯曼（Hermann Grassmann）的《线性扩张论》——超前时代五十年的孤勇者**：
   就在所有人还把目光锁在二维平面、三维空间和具体方程组上时，德国什切青的一位中学数学教师**赫尔曼·格拉斯曼**在 1844 年出版了划时代的奇书《线性扩张论》（*Die lineale Ausdehnungslehre*）。他凭一己之力提出了抽象的 **$n$ 维空间**、**线性无关**、**基与维数**、**内积**乃至**外积（Wedge Product）**（[[la-ch11-s03-exterior-algebra-and-wedge-product|第 11.3 节]]）的完整蓝图！可惜他的行文过于哲学化、思想又太超前，全欧洲几乎无人读懂——1844 年初版滞销惨烈，出版社最后竟然把绝大多数库存当成废纸卖给了造纸厂。心灰意冷的格拉斯曼晚年转去研究梵文，还编出了一部备受赞誉的《梨俱吠陀词典》。直到半个世纪后，数学界才猛然惊觉：这位中学老师早就写完了现代线性代数的骨架。

5. **1850–1858 · 西尔维斯特与凯莱发明“矩阵”与矩阵代数**：
   1850 年，英国数学家**西尔维斯特（James Joseph Sylvester）**为了称呼那些用来生成行列式的矩形数表，借用了拉丁语 *matrix*（原意为“子宫/母体”，因为行列式像胎儿一样从中孕育而出）。八年后，他的挚友**凯莱（Arthur Cayley）**在 1858 年发表《矩阵理论回忆录》（*A Memoir on the Theory of Matrices*），完成了决定性的观念飞跃：矩阵不再只是方程系数的“记账本”，而是一个可以像数字一样做加法、乘法、求逆、甚至满足自身多项式方程的**独立代数对象**——而矩阵乘法，正是为了刻画**线性变换的复合**（参见 [[la-ch01-s03-matrix-multiplication-four-views|第 1.3 节]]）。

6. **1888 · 皮亚诺（Giuseppe Peano）给出公理化向量空间定义**：
   在格拉斯曼逝世十一年后，意大利数学家**皮亚诺**在《几何演算》（*Calcolo Geometrico*）中，用晶莹剔透的现代公理语言重述了格拉斯曼的思想，首次写下了今天全世界通行无阻的**抽象向量空间（Vector Space）**定义（[[la-ch03-s01-abstract-vector-spaces-and-subspaces|第 3.1 节]]）。从此，“向量”不再局限于带箭头的几何线段——多项式、连续函数、声波信号、量子态、大语言模型的词嵌入，只要满足同一套线性公理，全都归入同一座宏伟殿堂！

| 年代 | 关键人物 / 典籍 | 核心突破 | 本书对应章节 |
| :--- | :--- | :--- | :--- |
| 公元 1 世纪 | 《九章算术·方程》 | 筹算矩阵、直除列消元、正负术 | [[la-ch02-s01-gaussian-elimination-and-rref\|2.1 高斯消元与 RREF]] |
| 1683 / 1693 | 关孝和 / 莱布尼茨 | 行列式雏形与双下标记号 | [[la-ch05-s01-determinant-as-signed-volume\|5.1 行列式与体积几何]] |
| 1801–1809 | 高斯（C. F. Gauss） | 谷神星定轨、高斯消元与最小二乘 | [[la-ch06-s02-least-squares-and-normal-equations\|6.2 最小二乘法]] |
| 1844 | 格拉斯曼（H. Grassmann） | 《扩张论》：抽象 $n$ 维空间、维数与外代数 | [[la-ch11-s03-exterior-algebra-and-wedge-product\|11.3 外代数与楔积]] |
| 1850–1858 | 西尔维斯特 / 凯莱 | 命名“矩阵”并建立矩阵代数 | [[la-ch01-s03-matrix-multiplication-four-views\|1.3 矩阵乘法四种视角]] |
| 1888 | 皮亚诺（G. Peano） | 抽象向量空间公理体系 | [[la-ch03-s01-abstract-vector-spaces-and-subspaces\|3.1 抽象向量空间]] |

---

## 2. 背景补给站：集合、映射与 $\mathbb{R}^n$ 记号速查

> [!info]- 背景补给（前置集合与记号速查）：读懂本节公式所需的 4 个基础约定
> 1. **实数集 $\mathbb{R}$ 与 $n$ 维欧氏空间 $\mathbb{R}^n$**：$\mathbb{R}^n$ 是所有 $n$ 元有序实数组的集合。在线性代数里，我们默认把 $x \in \mathbb{R}^n$ 写成**列向量（Column Vector）**：
>
> $$
> x = \begin{pmatrix} x_1 \\ x_2 \\ \vdots \\ x_n \end{pmatrix},
> $$
>
>    为了节省排版空间，行内有时写作其转置形式 $x = (x_1, x_2, \dots, x_n)^T$。
> 2. **映射 / 函数记号（Map / Function）**：写 $T : \mathbb{R}^n \to \mathbb{R}^m$ 表示 $T$ 是一台规则确定的“机器”，吃进一个 $n$ 维输入向量 $x \in \mathbb{R}^n$（**定义域 Domain**），吐出一个唯一确定的 $m$ 维输出向量 $T(x) \in \mathbb{R}^m$（**到达域 Codomain**）。
> 3. **标准基向量（Standard Basis Vectors）**：在 $\mathbb{R}^n$ 中，记 $e_j$ 为“第 $j$ 个分量为 $1$、其余分量全为 $0$”的列向量。例如在 $\mathbb{R}^3$ 中：
>
> $$
> e_1 = \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix}, \qquad e_2 = \begin{pmatrix} 0 \\ 1 \\ 0 \end{pmatrix}, \qquad e_3 = \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix}.
> $$
>
>    任何向量 $x = (x_1, \dots, x_n)^T$ 都可以唯一拆成 $x = x_1 e_1 + x_2 e_2 + \dots + x_n e_n$。
> 4. **齐次 vs 非齐次方程组（Homogeneous vs Inhomogeneous）**：对于线性方程组 $Ax = b$，当右侧 $b = 0$（即 $Ax = 0$）时称为**齐次线性方程组**（它永远至少有平凡解 $x = 0$）；当 $b \ne 0$ 时称为**非齐次线性方程组**。

---

## 3. 直觉与核心定义：什么是“线性性”？为什么科学界对它如此痴迷？

整本《线性代数》的书名里，最关键的两个字就是**“线性（Linear）”**。到底什么叫“线性”？

### 3.1 线性映射与叠加原理

> [!note] 定义 1.1.1（线性映射 / Linear Map）
> 称一个映射 $T : \mathbb{R}^n \to \mathbb{R}^m$ 是**线性的（Linear）**，如果它同时满足以下两条性质：
> 1. **可加性（Additivity）**：对任意 $x, y \in \mathbb{R}^n$，都有
>
> $$
> T(x + y) = T(x) + T(y);
> $$
>
> 2. **齐次性 / 比例性（Homogeneity）**：对任意标量 $c \in \mathbb{R}$ 与任意 $x \in \mathbb{R}^n$，都有
>
> $$
> T(cx) = c\,T(x).
> $$

把这两条合并成一句话，就是物理学与工程学中赫赫有名的**叠加原理（Superposition Principle）**：对任意标量 $a, b \in \mathbb{R}$ 和任意向量 $x, y \in \mathbb{R}^n$，

$$
T(ax + by) = a\,T(x) + b\,T(y).
$$

用大白话说：**“先混合输入再过机器”**，和**“分别过机器再按同样比例混合输出”**，结果分毫不差！
* **几何直觉**：线性映射把直线映成直线（或缩成一个点），把平行四边形映成平行四边形，并且**必须死死钉住原点不动**：$T(0) = 0$。

> [!warning] 破除中学最大误解：$f(x) = 2x + 3$ 不是线性映射！
> 中学课本常把 $f(x) = 2x + 3$ 叫做“线性函数（一次函数）”，因为它的图像是一条直线。但在高等线性代数里，**$f(x) = 2x + 3$ 并不是线性映射！**
> 验算一眼就穿帮：
> * $f(0) = 3 \ne 0$（它把原点移走了）；
> * $f(1 + 1) = f(2) = 7$，而 $f(1) + f(1) = 5 + 5 = 10 \ne 7$（破坏了可加性）！
>
> 真正严格的术语称 $f(x) = Ax + b$（$b \ne 0$）为**仿射映射（Affine Map）**——它等于“一个真正的线性映射 $Ax$”再加上“一次平移 $+b$”。只有当截距 $b = 0$、直线/平面穿过原点时，映射才是真正的线性的！

### 3.2 为什么整个科学与工程都痴迷于“线性化”？

你可能会问：现实世界明明充满了非线性——空气湍流（Navier-Stokes 方程）、天体万有引力、人类大脑与深度神经网络，几乎没几样是纯粹线性的。那为什么数学系、物理系、计算机系和所有工科专业都要花整整一学期甚至数年苦学线性代数？

答案藏在自然界两条最深刻的规律里：

1. **大量基础物理定律本身就严格满足叠加原理**：
   * 电磁学的 **Maxwell 方程组**是线性的（所以你手机的 Wi-Fi、5G 信号和电台广播可以在同一间屋子里互相穿过而不撞碎）；
   * 量子力学的 **Schrödinger 方程**是线性的（量子态叠加本身就是线性组合！）；
   * 线性电路的**基尔霍夫定律**、建筑结构的弹性小形变、声波的传播与共振，全都是线性系统。
2. **即便世界是弯曲非线性的，只要它足够光滑，在显微镜下局部看起来全都是线性的！**

> [!tip] 跨书深层桥梁：微积分的终极秘密 = 局部线性化（Linearization）
> 把《数学分析》和《线性代数》放在一起看，你会瞬间打通任督二脉：
> * 在一元微积分中（[[ma-ch05-s01-derivative-and-linear-approximation|《数学分析》第 5.1 节：导数与局部线性逼近]] 与 [[ma-ch05-s03-lhopital-and-taylor-expansions|第 5.3 节：Taylor 展开]]），在 $x_0$ 附近把光滑非线性函数展开：
>
> $$
> f(x_0 + h) = f(x_0) + \underbrace{f'(x_0)\,h}_{\text{线性映射}} + o(h).
> $$
>
> * 在多元微积分中（[[ma-ch10-s02-total-derivative-and-jacobian|《数学分析》第 10.2 节：Fréchet 全微分与 Jacobian 矩阵]]），对于任意光滑非线性映射 $F : \mathbb{R}^n \to \mathbb{R}^m$，它在 $x_0$ 处的最佳局部逼近恰好就是一个矩阵乘向量：
>
> $$
> F(x_0 + h) = F(x_0) + \underbrace{J_F(x_0)\,h}_{\text{Jacobian 矩阵线性映射}} + o(\|h\|).
> $$
>
> **人类几乎解不出一般的非线性方程，但我们彻底驯服了线性方程！** 所以整个现代科学与工程的通用战术就是：**用微积分把非线性问题在局部“拍平”成线性代数问题，用线性代数解决它，再一步步迭代逼近真实解**（牛顿法、梯度下降、有限元仿真、卡尔曼滤波、神经网络反向传播，莫不如此！）。

### 3.3 看懂线性方程组 $Ax = b$ 的两把钥匙：行视图与列视图

面对一个 $m$ 个方程、$n$ 个未知数的线性方程组 $Ax = b$，Gilbert Strang 反复强调读者从第一天起就要学会同时用**两副眼镜**看它：

* **行视图（Row Picture）——几何交点视角**：
  把每一行看作一个约束条件。在 $\mathbb{R}^2$ 里，每行是一条直线，解是两直线的交点；在 $\mathbb{R}^3$ 里，每行是一个平面，解是三个平面的交点。
* **列视图（Column Picture）——向量合成视角**：
  把方程组按列打包。例如 $3 \times 3$ 方程组等价于

$$
x_1 \underbrace{\begin{pmatrix} a_{11} \\ a_{21} \\ a_{31} \end{pmatrix}}_{a_1} + x_2 \underbrace{\begin{pmatrix} a_{12} \\ a_{22} \\ a_{32} \end{pmatrix}}_{a_2} + x_3 \underbrace{\begin{pmatrix} a_{13} \\ a_{23} \\ a_{33} \end{pmatrix}}_{a_3} = \underbrace{\begin{pmatrix} b_1 \\ b_2 \\ b_3 \end{pmatrix}}_{b}.
$$

  此时解方程组不再是“找三个平面的交点”，而是回答一个极其清晰的问题：**“我该分别取多少倍的列向量 $a_1, a_2, a_3$，才能把它们首尾相加，恰好拼出目标向量 $b$？”**

到了 1000 维空间，没人画得出 1000 个超平面的交点（行视图彻底失灵），但列视图——**“用一组基本原材料（列向量）按配比 $x_j$ 调配出目标产物 $b$”**——无论维度多高都依然清澈见底！

---

## 4. 核心定理：草稿思维 + 严密证明

### 4.1 叠加原理的威力：线性映射为何等价于矩阵？

你有没有想过一个神奇的事实：$\mathbb{R}^n \to \mathbb{R}^m$ 上的普通函数有无穷无尽种复杂形态，必须告诉你每一个点 $x$ 的输出值才能确定这个函数；但对于**线性映射** $T : \mathbb{R}^n \to \mathbb{R}^m$，你只需要测出它在**仅仅 $n$ 个标准基向量** $e_1, e_2, \dots, e_n$ 上的输出，整个无穷空间 $\mathbb{R}^n$ 上每一个点的输出就都被彻底锁死了！

> [!abstract] 定理 1.1.2（叠加原理等价刻画与标准矩阵表示 / Superposition & Matrix Representation on $\mathbb{R}^n$）
> 1. 映射 $T : \mathbb{R}^n \to \mathbb{R}^m$ 是线性的（满足可加性与齐次性），**当且仅当**对一切 $a, b \in \mathbb{R}$ 及 $x, y \in \mathbb{R}^n$，满足叠加原理
>
> $$
> T(ax + by) = a\,T(x) + b\,T(y).
> $$
>
>    特别地，任何线性映射必满足 $T(0) = 0$。
> 2. 若 $T : \mathbb{R}^n \to \mathbb{R}^m$ 是线性映射，则存在**唯一**的 $m \times n$ 矩阵 $A = [T(e_1),\, T(e_2),\, \dots,\, T(e_n)]$（其第 $j$ 列恰好是 $T(e_j)$），使得对一切 $x = (x_1, \dots, x_n)^T \in \mathbb{R}^n$ 均有：
>
> $$
> T(x) = x_1 T(e_1) + x_2 T(e_2) + \dots + x_n T(e_n) = Ax.
> $$

> [!tip] 草稿思维（Scratchwork：怎么证明有限个点锁死整个空间？）
> * 第一部分几乎是双向翻译：若已知可加和齐次，直接分两步拆 $T(ax + by) = T(ax) + T(by) = aT(x) + bT(y)$；反过来若已知叠加原理，令 $a = b = 1$ 就拿回可加性，令 $b = 0$ 就拿回齐次性！而 $T(0) = 0$ 只要在齐次性里取标量 $c = 0$ 即可。
> * 第二部分的核心武器是**分解 + 数学归纳法**：任何向量 $x \in \mathbb{R}^n$ 都不过是 $n$ 个标准基向量的线性组合 $x = \sum_{j=1}^n x_j e_j$。先用归纳法把“两项叠加”推广到“任意 $n$ 项叠加” $T\left(\sum_{j=1}^n x_j e_j\right) = \sum_{j=1}^n x_j T(e_j)$，右边按列视图定义正是矩阵乘向量 $Ax$！
> * 唯一性怎么证？假装还有另一个矩阵 $B$ 也满足 $Bx = T(x)$ 对一切 $x$ 成立——把测试向量 $x = e_j$ 塞进去，$B e_j$ 恰好抽出了 $B$ 的第 $j$ 列，它必须等于 $T(e_j)$，即 $A$ 的第 $j$ 列！逐列相等，故 $B = A$！

> [!example]- 正式证明（点击展开自测）
> **第一部分的证明**：
> * （$\Rightarrow$）若 $T$ 满足可加性与齐次性，则对任意 $a, b \in \mathbb{R}$ 与 $x, y \in \mathbb{R}^n$：
>
> $$
> T(ax + by) = T(ax) + T(by) = a\,T(x) + b\,T(y).
> $$
>
> * （$\Leftarrow$）若 $T(ax + by) = aT(x) + bT(y)$ 恒成立，取 $a = b = 1$ 得 $T(x + y) = T(x) + T(y)$（可加性）；取 $a = c, b = 0$ 得 $T(cx) = c\,T(x)$（齐次性）。
> * 令齐次性中的 $c = 0$，立即得 $T(0) = T(0 \cdot x) = 0 \cdot T(x) = 0$。
>
> **第二部分的证明**：
> 先对项数 $k \ge 1$ 用数学归纳法证明有限叠加公式：
>
> $$
> T\!\left(\sum_{j=1}^k c_j v_j\right) = \sum_{j=1}^k c_j T(v_j).
> $$
>
> * 当 $k = 1$ 时，$T(c_1 v_1) = c_1 T(v_1)$ 由齐次性成立。
> * 设对 $k - 1$ 成立。记 $w = \sum_{j=1}^{k-1} c_j v_j$，则由叠加原理与归纳假设：
>
> $$
> T\!\left(\sum_{j=1}^k c_j v_j\right) = T(w + c_k v_k) = T(w) + c_k T(v_k) = \sum_{j=1}^{k-1} c_j T(v_j) + c_k T(v_k) = \sum_{j=1}^k c_j T(v_j).
> $$
>
> 现在对任意 $x = (x_1, \dots, x_n)^T \in \mathbb{R}^n$，写成 $x = \sum_{j=1}^n x_j e_j$，代入上述有限叠加公式：
>
> $$
> T(x) = T\!\left(\sum_{j=1}^n x_j e_j\right) = \sum_{j=1}^n x_j T(e_j) = Ax,
> $$
>
> 其中 $A \in \mathbb{R}^{m \times n}$ 的第 $j$ 列定义为 $a_j = T(e_j)$。
>
> **唯一性**：若存在另一矩阵 $B = [b_1, \dots, b_n] \in \mathbb{R}^{m \times n}$ 使对所有 $x \in \mathbb{R}^n$ 均有 $Bx = T(x)$，则对每个 $j \in \{1, \dots, n\}$ 代入 $x = e_j$，得
>
> $$
> b_j = B e_j = T(e_j) = a_j.
> $$
>
> 于是 $B$ 与 $A$ 的每一列完全相同，故 $B = A$。 $\blacksquare$

---

### 4.2 线性方程组解的叠加结构

叠加原理还直接决定了一切线性方程组（乃至未来的常微分方程、偏微分方程！）解集的几何长相。

> [!abstract] 定理 1.1.3（线性方程组通解结构定理 / Structure of Solutions to $Ax = b$）
> 设 $A \in \mathbb{R}^{m \times n}$，$b \in \mathbb{R}^m$。
> 1. **（齐次解的封闭性）** 若 $u, v$ 是齐次方程 $Ax = 0$ 的解，则对任意 $c_1, c_2 \in \mathbb{R}$，$c_1 u + c_2 v$ 仍是 $Ax = 0$ 的解。
> 2. **（非齐次通解 = 特解 + 齐次通解）** 假设 $x_p$ 是非齐次方程 $Ax = b$ 的一个**特解（Particular Solution）**（即 $Ax_p = b$）。则 $x \in \mathbb{R}^n$ 是 $Ax = b$ 的解，**当且仅当**存在齐次方程 $Ax_h = 0$ 的解 $x_h$，使得
>
> $$
> x = x_p + x_h.
> $$

> [!tip] 草稿思维（Scratchwork）
> 这一条定理几乎就是“作差消掉 $b$”的瞬间顿悟！
> * 如果 $x$ 和 $x_p$ 都满足 $Ax = b$ 和 $Ax_p = b$，两式一减，利用线性性得 $A(x - x_p) = Ax - Ax_p = b - b = 0$！于是差值 $x_h := x - x_p$ 自动成为齐次解，移项就有 $x = x_p + x_h$！
> * 反过来，把任意齐次解 $x_h$ 加到 $x_p$ 上，线性性保证 $A(x_p + x_h) = Ax_p + Ax_h = b + 0 = b$。
> * **几何画面**：齐次解集（未来的**零空间** $\mathcal{N}(A)$）是穿过原点的直线或平面；而非齐次解集，就是把这张穿过原点的平面**整体平移一个向量 $x_p$**！

> [!example]- 正式证明（点击展开自测）
> 1. 设 $Au = 0$ 且 $Av = 0$。由映射 $x \mapsto Ax$ 的线性性，对任意 $c_1, c_2 \in \mathbb{R}$ 有
>
> $$
> A(c_1 u + c_2 v) = c_1(Au) + c_2(Av) = c_1 \cdot 0 + c_2 \cdot 0 = 0.
> $$
>
>    故 $c_1 u + c_2 v$ 仍是 $Ax = 0$ 的解。
> 2. *（$\Rightarrow$）* 设 $x$ 满足 $Ax = b$。令 $x_h = x - x_p$，则
>
> $$
> A x_h = A(x - x_p) = Ax - Ax_p = b - b = 0,
> $$
>
>    故 $x_h$ 是齐次方程 $Ax = 0$ 的解，且 $x = x_p + x_h$。
>    *（$\Leftarrow$）* 若 $x = x_p + x_h$ 且 $A x_h = 0$，则
>
> $$
> Ax = A(x_p + x_h) = Ax_p + Ax_h = b + 0 = b,
> $$
>
>    故 $x$ 是 $Ax = b$ 的解。 $\blacksquare$

---

## 5. 现实应用与计算建模：重演《九章算术》“上中下禾”与 Python 可视化

让我们穿越回两千年前的汉代，亲手用现代矩阵与 Python 解一遍人类历史上最早的线性方程组名题——**《九章算术》第八章《方程》第一题**：

> “今有上禾三秉，中禾二秉，下禾一秉，实三十九斗；上禾二秉，中禾三秉，下禾一秉，实三十四斗；上禾一秉，中禾二秉，下禾三秉，实二十六斗。问上、中、下禾实一秉各几何？”

设上禾、中禾、下禾每秉出谷分别为 $x, y, z$ 斗，写成现代方程组就是：

$$
\begin{cases} 3x + 2y + z = 39, \\ 2x + 3y + z = 34, \\ x + 2y + 3z = 26. \end{cases}
$$

### 5.1 汉代筹算矩阵 vs 现代增广矩阵手算

古人在地上摆算筹时，按**从右向左竖排**（左列为第三方程，中列为第二方程，右列为第一方程，最底行为“实”即常数项）：

$$
\text{汉代筹算阵（右起为方程 1）}:\ \begin{array}{|c|c|c|} \hline 1 & 2 & 3 \\ 2 & 3 & 2 \\ 3 & 1 & 1 \\ \hline 26 & 34 & 39 \\ \hline \end{array} \qquad \Longleftrightarrow \qquad \text{现代增广矩阵 } [A \mid b] = \left[\begin{array}{ccc|c} 3 & 2 & 1 & 39 \\ 2 & 3 & 1 & 34 \\ 1 & 2 & 3 & 26 \end{array}\right].
$$

看两者仅仅是转置镜像关系！下面用现代增广矩阵一步步模拟汉代“遍乘直除”消元（全程保持整数，最后一步才作除法，避免中间出现分数）：

1. **用第 1 行消去第 2、3 行的 $x$**：
   * $3R_2 - 2R_1 \to R_2$：$[0,\; 5,\; 1 \mid 24]$；
   * $3R_3 - R_1 \to R_3$：$[0,\; 4,\; 8 \mid 39]$。
2. **用新的第 2 行消去第 3 行的 $y$**：
   * $5R_3 - 4R_2 \to R_3$：$[0,\; 0,\; 36 \mid 99]$，约去公因子 $9$ 得 $[0,\; 0,\; 4 \mid 11]$！
   此时增广矩阵已经化为上三角：

$$
\left[\begin{array}{ccc|c} 3 & 2 & 1 & 39 \\ 0 & 5 & 1 & 24 \\ 0 & 0 & 4 & 11 \end{array}\right].
$$

3. **从下往上回代**：
   * $4z = 11 \implies z = \dfrac{11}{4} = 2.75$ 斗（二斗四分斗之三）；
   * $5y = 24 - \dfrac{11}{4} = \dfrac{85}{4} \implies y = \dfrac{17}{4} = 4.25$ 斗（四斗四分斗之一）；
   * $3x = 39 - 2\cdot\dfrac{17}{4} - \dfrac{11}{4} = \dfrac{111}{4} \implies x = \dfrac{37}{4} = 9.25$ 斗（九斗四分斗之一）！

与《九章算术》原书所载“上禾一秉九斗四分斗之一，中禾一秉四斗四分斗之一，下禾一秉二斗四分斗之三”分毫不差！

* **在行视图中**：$(9.25, 4.25, 2.75)$ 是 $\mathbb{R}^3$ 中三张不平行的平面相交出的**唯一交点**；
* **在列视图中**：它表示把三根列向量按 $(9.25, 4.25, 2.75)$ 的权重拉伸后首尾相接，精确抵达目标向量 $b$：

$$
9.25\begin{pmatrix} 3 \\ 2 \\ 1 \end{pmatrix} + 4.25\begin{pmatrix} 2 \\ 3 \\ 2 \end{pmatrix} + 2.75\begin{pmatrix} 1 \\ 1 \\ 3 \end{pmatrix} = \begin{pmatrix} 27.75 \\ 18.50 \\ 9.25 \end{pmatrix} + \begin{pmatrix} 8.50 \\ 12.75 \\ 8.50 \end{pmatrix} + \begin{pmatrix} 2.75 \\ 2.75 \\ 8.25 \end{pmatrix} = \begin{pmatrix} 39 \\ 34 \\ 26 \end{pmatrix}.
$$

### 5.2 Python 实战：数值求解 + 三维行视图与列视图同屏对比

下面代码使用 `numpy.linalg.solve` 求解《九章算术》三元系统，并用 `matplotlib` 在左右两张三维图里直观对照**行视图（三平面交点）**与**列视图（列向量首尾合成）**：

```python
from fractions import Fraction
import numpy as np
import matplotlib.pyplot as plt

# =========================================================
# 实验 1：《九章算术·方程》第一题 —— 矩阵求解与精确分数验证
# =========================================================
A = np.array([
    [3.0, 2.0, 1.0],
    [2.0, 3.0, 1.0],
    [1.0, 2.0, 3.0],
])
b = np.array([39.0, 34.0, 26.0])

x = np.linalg.solve(A, b)
residual = np.linalg.norm(A @ x - b)

print("=== 《九章算术·方程》第一题 求解结果 ===")
for name, val in zip(["上禾 x", "中禾 y", "下禾 z"], x):
    frac = Fraction(val).limit_denominator(100)
    print(f"  {name} = {val:5.2f} 斗  (精确分数: {frac} 斗)")
print(f"残差范数 ||Ax - b||_2 = {residual:.2e}")

# 列视图显式验证：x*a1 + y*a2 + z*a3 == b
col_sum = x[0] * A[:, 0] + x[1] * A[:, 1] + x[2] * A[:, 2]
print("\n=== 列视图重构验证 ===")
print("  x*a1 + y*a2 + z*a3 =", col_sum)
print("  目标向量 b         =", b)

# =========================================================
# 实验 2：三维行视图（三平面交点） vs 三维列视图（向量首尾叠加）
# =========================================================
fig = plt.figure(figsize=(11, 4.6))

# 左图：行视图 —— 三个平面相交于唯一解点 (9.25, 4.25, 2.75)
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
gx = np.linspace(5, 13, 20)
gy = np.linspace(0, 8, 20)
X, Y = np.meshgrid(gx, gy)
Z1 = 39.0 - 3.0 * X - 2.0 * Y
Z2 = 34.0 - 2.0 * X - 3.0 * Y
Z3 = (26.0 - X - 2.0 * Y) / 3.0

ax1.plot_surface(X, Y, Z1, alpha=0.35, color="royalblue")
ax1.plot_surface(X, Y, Z2, alpha=0.35, color="seagreen")
ax1.plot_surface(X, Y, Z3, alpha=0.35, color="darkorange")
ax1.scatter([x[0]], [x[1]], [x[2]], color="crimson", s=70, depthshade=False,
            label=f"Solution ({x[0]:.2f}, {x[1]:.2f}, {x[2]:.2f})")
ax1.set_xlabel("x"); ax1.set_ylabel("y"); ax1.set_zlabel("z")
ax1.set_zlim(-10, 15)
ax1.set_title("Row Picture: 3 Planes Intersect at 1 Point")
ax1.legend(loc="upper right")

# 右图：列视图 —— 伸缩后的列向量首尾相加直达 b = (39, 34, 26)
ax2 = fig.add_subplot(1, 2, 2, projection="3d")
v1, v2, v3 = x[0] * A[:, 0], x[1] * A[:, 1], x[2] * A[:, 2]
p0, p1, p2 = np.zeros(3), v1, v1 + v2

ax2.quiver(*p0, *v1, color="royalblue", lw=2.2, arrow_length_ratio=0.08, label=r"$x\,a_1$")
ax2.quiver(*p1, *v2, color="seagreen", lw=2.2, arrow_length_ratio=0.08, label=r"$y\,a_2$")
ax2.quiver(*p2, *v3, color="darkorange", lw=2.2, arrow_length_ratio=0.08, label=r"$z\,a_3$")
ax2.quiver(*p0, *b, color="crimson", lw=2.5, linestyle="--", arrow_length_ratio=0.06,
           label=r"$b = (39, 34, 26)^T$")
ax2.set_xlim(0, 42); ax2.set_ylim(0, 38); ax2.set_zlim(0, 30)
ax2.set_xlabel("Eq 1"); ax2.set_ylabel("Eq 2"); ax2.set_zlabel("Eq 3")
ax2.set_title(r"Column Picture: $x a_1 + y a_2 + z a_3 = b$")
ax2.legend(loc="upper left")

plt.tight_layout()
plt.show()
```

**实测输出解读**：
```text
=== 《九章算术·方程》第一题 求解结果 ===
  上禾 x =  9.25 斗  (精确分数: 37/4 斗)
  中禾 y =  4.25 斗  (精确分数: 17/4 斗)
  下禾 z =  2.75 斗  (精确分数: 11/4 斗)
残差范数 ||Ax - b||_2 = 0.00e+00

=== 列视图重构验证 ===
  x*a1 + y*a2 + z*a3 = [39. 34. 26.]
  目标向量 b         = [39. 34. 26.]
```

> [!important] 一个藏在浮点残差里的小彩蛋
> 注意到残差 `||Ax - b||_2` 竟然是**精确的 `0.00e+00`**，连 $10^{-16}$ 的舍入误差都没有！原因很有趣：这三个解的分母都是 $4 = 2^2$（即**二进有理数** $37/4, 17/4, 11/4$），在计算机 IEEE-754 二进制浮点数（参见 [[ma-ch01-s03-completeness-and-supremum|《数学分析》第 1.3 节]]）中恰好能被无损精确存储！而如果把右侧向量改成 $b = (39, 34, 27)^T$（解里出现分母 $3$），你就会立刻看到约 $10^{-15}$ 量级的浮点微小残差。

---

## 6. 分层思考题（Exercises）

### A. 概念与手算训练

1. **（线性映射鉴宝）** 判断下列哪些映射是线性的，哪些不是（若不是，指出违背了可加性还是齐次性；若是，对 $\mathbb{R}^2 \to \mathbb{R}^2$ 写出其对应矩阵 $A$）：
   * (a) $T_1(x_1, x_2) = (2x_1 - x_2,\; x_1 + 3x_2)$；
   * (b) $T_2(x_1, x_2) = (x_1 + 1,\; x_2)$；
   * (c) $T_3(x_1, x_2) = (x_1 x_2,\; x_1 + x_2)$；
   * (d) 作用在光滑函数上的求导算子 $D(f) = f'$ 与定积分算子 $I(f) = \int_0^1 f(t)\,dt$（提前感受：微积分里的两大核心运算居然都是线性的！）。
2. **（2D 行视图 vs 列视图的“奇异崩溃”）** 考虑方程组

$$
\begin{cases} 2x - y = 0, \\ -x + 2y = 3. \end{cases}
$$

   先手绘它的**行视图**（两条直线交点）和**列视图**（向量合成）。然后把第二个方程改成 $-4x + 2y = 3$，分别在行视图和列视图里描述此时发生了什么几何异常？如果右侧改成 $0$（即 $-4x + 2y = 0$），又会发生什么？
   > [!tip]- 思路提示
   > 修改后两根列向量 $(2, -4)^T$ 和 $(-1, 2)^T$ 落在同一条过原点的直线上（共线）！在列视图里，无论怎么线性组合都逃不出这条直线：如果 $b$ 不在这条直线上就**无解**（对应行视图两直线平行）；如果 $b$ 刚好在这条直线上就有**无穷多解**（对应行视图两直线重合）。

### B. 严格证明

3. **（线性映射的复合仍是线性的）** 设 $T : \mathbb{R}^n \to \mathbb{R}^p$ 与 $S : \mathbb{R}^p \to \mathbb{R}^m$ 都是线性映射。定义它们的复合映射 $(S \circ T)(x) = S(T(x))$。证明 $S \circ T : \mathbb{R}^n \to \mathbb{R}^m$ 也是线性映射。（这正是 [[la-ch01-s03-matrix-multiplication-four-views|第 1.3 节]] 矩阵乘法的真正起源！）
4. **（仅凭可加性够吗？——跨书衔接 Cauchy 函数方程）** 假设函数 $f : \mathbb{R} \to \mathbb{R}$ **只**满足可加性 $f(x + y) = f(x) + f(y)$，不预先假设齐次性。
   * (a) 证明对一切整数 $k \in \mathbb{Z}$ 均有 $f(kx) = k f(x)$；
   * (b) 进而证明对一切**有理数** $q \in \mathbb{Q}$ 均有 $f(qx) = q f(x)$；
   * (c) 如果额外假设 $f$ 连续，请结合《数学分析》[[ma-ch01-s03-completeness-and-supremum|有理数稠密性]]，说明为何必有 $f(x) = c x$（其中 $c = f(1)$）！
   > [!tip]- 思路提示
   > (a) 先用 $f(0) = f(0+0) = 2f(0)$ 证 $f(0)=0$，再用 $f(x)+f(-x)=f(0)=0$ 得 $f(-x)=-f(x)$，正整数用归纳法。(b) 对 $q = m/n$（$n \in \mathbb{N}^+$），注意 $n \cdot f\!\left(\frac{m}{n}x\right) = f(mx) = m f(x)$，两边除以 $n$ 即可！*(彩蛋：若不加连续性假设，利用选择公理其实可以造出极其怪异、图像稠密布满整个平面的“病态可加但不齐次”函数！)*

### C. Python 建模实验

5. **实现零舍入误差的汉代“有理数筹算消元器”**：使用 Python 标准库 `fractions.Fraction`，手写一个针对任意 $n \times n$ 有理数矩阵的简易消元回代函数，检验它在《九章算术》原题与随机 $5 \times 5$ 整数方程组上的精确分数输出，并与 `np.linalg.solve` 对比最大绝对误差。再故意把矩阵第 3 行改成第 1 行与第 2 行之和，观察 `np.linalg.solve` 会抛出什么异常（`LinAlgError`）！

---

## 下节预告

我们刚刚在列视图中看到了“把列向量按权重拉伸并叠加”的魔力。下一节 [[la-ch01-s02-vectors-dot-products-and-geometry|第 1.2 节：向量、线性组合、点积与高维几何直觉]] 将正式为 $\mathbb{R}^n$ 装上“尺子”与“量角器”——引入点积、严密证明统领全数学的 **Cauchy-Schwarz 不等式**，并亲眼见证一个颠覆三维直觉的奇迹：**在 1000 维空间里，随便抓出两个随机向量，它们几乎必然互相垂直！**
