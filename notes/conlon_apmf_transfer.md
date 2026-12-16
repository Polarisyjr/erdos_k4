# 从 Directed All-Pairs Max Flow 借来的三个证明动作

2026-12-16 · 目标仍为 $M_4(q)=o(q^4)$。本轮得到[跨片选线的实秩下界](../proofs/conlon_shared_labels.md)，适用于一般方向和重方向。它给出一种不需要低次曲面的跨片排除条件。离一般证明还有缺口。

## 1. 在最大流稿里看到了什么

相邻项目[简稿导言](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/01-intro.tex)提出全点对有向最大流值及割的 $O(n^{3.9955})$ 算法。其[审计说明](../../Directed-All-Pairs-Max-Flow/lean/README.md)限定了 Lean 覆盖的范围，完整运行时间定理仍待验证。本次只读与证明方法相关的部分，不依赖总定理成立。

| 最大流项目的做法 | 对 Conlon 的迁移 |
|---|---|
| [§1、§6](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/06-implicit-flows.tex)把流量写成容量和两端势差的函数，展开后由同一容量矩阵服务不同请求。[§4](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/04-expanders-rectangles.tex)按请求处理例外。 | 一个请求对应一个三维切片。把各片的选线放进同一张实矩阵，每片仍可独立选参数。允许总共 $o(q^6)$ 个关联标签出错。 |
| [§3 Dense expander weight collapse](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/03-hybrid-ipm.tex)挑出权重最大的一条边，先控制最坏对象。 | 选取全部切片负谱贡献之和的最大特征向量。这样一个原本可能为负的交叉项成为非负，[证明 §4](../proofs/conlon_shared_labels.md)只需一次平方展开。 |
| [§3、§7](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/07-weights-explicit.tex)用杠杆分数之和等于维数来限制重要行，并通过权重控制整体变化。 | 给列向量做静态降权，在保留大部分原线的同时，确保随机切片能一次性检验整个低维空间。这使一般方向的实秩下界允许片外位置任填。 |

[§8 的确定性证书](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/08-assembly-certification.tex)也提供了一个组织原则。先确定什么证据足以验证结论，再单独研究怎样找到它。这里能否排除某种可压缩的选线，以及一般极端线族是否一定提供这种选线，需要分别证明。

## 2. 借鉴后得到的具体命题

任取四维无直线四边形族。假如有固定正比例的三维片，每片都选出 $\ge c q^2$ 条线，内部只有 $o(q^3)$ 个有限相交对。令 $Z_{HL}$ 在 $L\subset H$ 时记录该线是否被选，取值 $0,1$。在 $L\not\subset H$ 时可以自由填写实数。则候选证明给出

* 一般方向，每个补全的实秩至少 $\Omega(\sqrt q)$。这一项用 v10 的定性平面集中结论。
* 每个所用方向有至少 $\eta q^2$ 条线时，若整张矩阵的平方和为 $O(q^8)$，则实秩至少 $\Omega_\eta(q)$。例如片外只填 $0,1$ 就满足。此项无需 v10。

特别地，若有一个全局分类，每片按自己的规则任选若干整类，取落在片内的成员，则类别数至少分别为 $\Omega(\sqrt q)$ 和 $\Omega_\eta(q)$。分类可以完全任意。此前以固定代数次数为条件的分析没有直接覆盖这种情形。更一般的核范数、带符号和近似版本见[证明稿](../proofs/conlon_shared_labels.md)。

## 3. 对下一步的判断

[双铺展反例](../proofs/conlon_sparse_progress.md)在单片内有两大类各自无交的线。若许多片都像这样，且能用少量共享类别恢复其中一侧，本轮结论可将其排除。若各片的分类彼此无关，则只有单片内的结构，仍需解释分类如何随片改变。低次的有限域方程也不自动给出低实秩矩阵。

还有一个更早的障碍。一般好片未必有正密度的稀交子族。若相交图类似一个度数约 $q$、非平凡特征值绝对值 $o(q)$ 的正则图，均值为零的有界标签就无法提供量级 $q^2$ 的负谱贡献。需要单独研究这类片。目前可以优先尝试把某条线上不同片给出的分类进行比较，或从四维的点线关联强迫片内出现负谱。单纯提高 Plücker 次数阈值不会给出这两项。

最大流稿的矩阵乘法加速控制计算时间，同样的矩阵乘得快并不限制它的秩，也不直接限制禁形数量。它的内点法还具有来自最优性条件的势差公式，在 Conlon 中尚未找到相应的一般表示。两个问题中的四次方来源不同。

## 4. 核查

[脚本](../experiments/verify_shared_labels.py)和[输出](checks/2026-12-16-shared-labels.txt)覆盖 $q=2,3,5,7$。逐片枚举关联，核对两次方差、负谱交叉项、证书算子范数和片外补全不影响配对。对人工放大的三列还检验了正则化杠杆分数和矩阵方差。故意用 $1/q$ 代替 $(q+1)/(q^2+q+1)$ 后，精确方差测试均能识别。测试没有验证 v10 和渐近截断，也没有证明一般极端族必有这样的标签。
