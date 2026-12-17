# Conlon 猜想研究索引与审查记录

2026-12-16 · 本轮先处理一般四维问题与 Astra 的 B3 建议。保留原稿及其中的实验主张。下表是本轮的判断，未经逐行复核的定理均按草稿使用。

## 原图的单片负二次型与横截线勘误

[原图上的单片负二次型](../proofs/conlon_single_slice_spectrum.md)。对一般反例，正比例三维片各自有一个零均值向量，在完整简单图上的 Rayleigh 商至多 $-c_\delta q^2$。允许对片内点度偏差作相对二范数 $O(q^{-1/100})$ 的调整。

[核验记录](checks/2026-12-16-single-slice-spectrum.txt)含两平行线加共点横截线的样本。[径向投影稿 §2.1](../proofs/conlon_radial_closure.md)原先断言两条平行线至多有一条公共横截线，这在共点时不成立。已按平面引理将共点情形改用相交线对计费，三线总数界仍是 $O(q^6)$。

## 平行切片与平均密度

[平行切片上的负二次型](../proofs/conlon_parallel_slice_spectrum.md)。一般反例要求正比例的平行片对都有同一组末线产生的零均值负二次型。本稿 §7 的单片版本另有条件，见上方的加强稿。

[核验记录](checks/2026-12-16-parallel-slice-spectrum.txt)含无四边形样本与人为加入四边形的对照，核对矩阵恒等式和核范数上界。双片结论的图允许中点为高点，与前稿的定义不同。

## 一般反例的简单图限制

[固定简单图上的切片负相关](../proofs/conlon_simple_slice_graph.md)。可固定三组方向互斥的线和一张稠密简单图。正比例三维片的诱导子图都须在另两组的点度偏差之间产生 $\Omega_\delta(q^5)$ 的负相关。固定图版本见 §8，仍未排除这种相关。

[小域核验](checks/2026-12-16-simple-slice-graph.txt)覆盖三角形删项和诱导子图的全片恒等式。§1 和 §8 对中点要求不同，§1 的唯一性按原族判定，§8 只要求存在性。

## 一般反例的切片判别式

[三维切片检测终点重合](../proofs/conlon_slice_covariance.md)。若有正密度反例，去掉过大的平行类后，至少常数比例的三维片各有 $\Omega_\delta(q^5)$ 的平方和亏损。尚未排除这种亏损。

[小域核验](checks/2026-12-16-slice-covariance.txt)覆盖不同末方向的内积符号与退化项。非闭合的秩三记录中，有些内积为负但没有非零倍率匹配。

## 一般反例的径向投影

[一般反例的径向投影](../proofs/conlon_radial_closure.md)。对正比例起点，任取足够多个非零倍率，其中两个不同倍率之比会给出大量红蓝路径匹配。四条边的方向已限制在三维。仍缺倍率恰为 $1$ 的匹配。

[小域核验](checks/2026-12-16-radial-closure.txt)使用整数检查全部非平凡乘性特征标的等式，含人工加入非共面四边形的阳性对照。未核验渐近界。

## 一般反例的终点投影

[一般反例的终点投影](../proofs/conlon_endpoint_projection.md)。每个起点可以独立选终点的三维线性投影。存在一个染色使所有这些方案都产生 $\Omega_\delta(q^9)$ 个正反向投影匹配。尚缺原空间的精确闭合。

[小域核验](checks/2026-12-16-endpoint-projection.txt)只核对计数与 Fourier 等式。逐起点选方向的版本用局部平面界，所有起点共用方向的版本不需要该界。

## 折点超平面及半线性归约

[素域上排除任意横截折点超平面](../proofs/conlon_semilinear_centers.md) · [扩域中的切片](../proofs/conlon_semilinear_slices.md)。新候选证明把一般域上的横截超平面集中归约到非平凡域自同构。素域上尚需处理其他类型的集中和折点分散。

[一元匹配](../proofs/conlon_affine_agreement.md) → [射影关联](../proofs/conlon_projective_agreement.md) → [半线性归约](../proofs/conlon_semilinear_centers.md)。复查时应特别留意小乘积集的记录单射、射影坐标的两侧选基、二维商中方向重数的恢复。最初的仿射回代系数有误，已改用 $r_2=\sigma(m)/\sigma(m_0)$ 并重跑测试。[核验记录](checks/2026-12-16-semilinear.txt)覆盖交换子、坐标网格、商映射、若干小域内的局部交点及 $2^{17}$ 阶域上的四种差分。测试使用已知半线性例子，未验证逆定理中的渐近提取。原始猜想仍未解决。

[任意折点超平面的必要条件](../proofs/conlon_arbitrary_center_hyperplanes.md)。若每个端点差方向任取一个超平面就能覆盖正比例好点记录，则其中经过同一射影点的一批仍能覆盖正比例。公共点可能在无穷远处。

[折点超平面与任意偏移](../proofs/conlon_transverse_centers.md) · [秩二的相交图](../proofs/conlon_bilinear_rank_two.md)。若每个端点差方向 $v$ 用 $B(v,P)=b(v)$ 选折点，$B$ 固定且非交替，$B(v,\cdot)\ne0$，则无论如何选偏移，至多覆盖 $O_C(q^{7-1/128})$ 条好点记录。这里的方向是路径端点差，原线方向的任意偏移问题仍未解决。

[小域核验](checks/2026-12-16-rank-two-offset.txt)覆盖秩二局部公式、例外切片数和方向割线计数。任意偏移的渐近论证仍需独立复核。

## 四维 Fourier 三次和与反向检验

[谱方法的反向检验](../proofs/conlon_spectral_obstruction.md) · [四维 Fourier 绝对三次和](../proofs/conlon_full_fourier_tail.md)。全族平行线对数为 $O(q^6)$，完整 Fourier 基下至少需要 $\Omega(q^6)$ 个负相关矩阵元，含重复项。一个有 $\asymp q^8$ 个四边形的显式例子也能通过三次和检验。在保留真实大谱而替换三步路径矩阵时，逐线负相关同样可以成立。后续需利用真实路径的生成条件。

## 一般线族的方向分布与逐线限制

[方向分块](../proofs/conlon_direction_blocks.md)证明投影方向能量的平方和上界。[逐线稿](../proofs/conlon_linewise_residual.md)改用四个点都限制度数的路径，并保留谱项的对角元。先证明逐条线的谱下界，再扣除对角损失，因而同一个余项可用于后选的任意正比例子族。原稿限制四时刻互异的路径与此处路径不同，不能直接替换两稿的分布。[方向核验](checks/2026-12-16-direction-blocks.txt) · [逐线核验](checks/2026-12-16-linewise-residual.txt)。

## 一般四维闭合分布的两项限制

[秩一负贡献界](../proofs/conlon_rank_one_closing.md)在删去 $o(q^4)$ 条线后对任意第一坐标成立。另在[谱分解稿](../proofs/conlon_closing_residual.md)中为达到平方和 $O_\delta(q^{-2})$，允许删去一小部分固定比例的线并选择低能量坐标。负频率计数只适用于扣除大特征值项后的相关和。[四组样本检查](checks/2026-12-16-rank-one-closing.txt)。

## new 目录与对合方法

[新稿的判断](conlon_new_routes.md)。[新增证明](../proofs/conlon_c2_v1_pairs.md)给出 C2 v1 的任意删线幂次界，并说明 v2 的倒数换元为何破坏该方法。[对合小域检查](checks/2026-12-16-c2-v1-pairs.txt) · [两时刻条件和四时刻配置](checks/2026-12-16-c2-charts.txt)。

## 一般四维方向的加法计数

[闭合线的 Fourier 估计](../proofs/conlon_closing_spectrum.md)把两类计数用于四时刻循环。小域测试发现四个时刻互异仍允许闭合线与端线重合，§2 已扣除这些三角形。[修正后输出](checks/2026-12-16-closing-spectrum.txt)。

[相交差方差](../proofs/conlon_chart_variance.md)和[完整加性能量](../proofs/conlon_chart_energy.md)分别控制相交差及全部参数差。后者只引用前者 §2 中固定方向的直接折线界，无需高点尾界、平面集中或逐方向宿主。[$q=2,3,4,5$ 记录检查](checks/2026-12-16-chart-energy.txt)。平均能量界没有保证不同交点处的四步路径闭合。

## 逐方向超平面的两项逆结论

[共同点逆定理](../proofs/conlon_a1_common_point.md)允许任意法向量，要求每方向缺线少，或缺线较多的标签直线较少。[检查输出](checks/2026-12-16-a1-common-point.txt)只涉及代数步骤。此前的[Fourier 分散性](../proofs/conlon_tangent_sparse_fourier.md)允许固定小正保留率，但要求光滑切向模型。两者之间缺少一般归约。

## 第五轮 · 任意偏移与光滑二次面

[本轮结果、适用范围和测试](conlon_round5.md)。[四次迹稿 §7](../proofs/conlon_tangent_fourth_trace.md)将光滑切向模型的保留率门槛降至 $40.1\%$。一般正保留率下得到方向对均匀性，仍缺四方向联合估计。

## 跨项目方法 · 跨片选线的实秩

[最大流项目的方法迁移](conlon_apmf_transfer.md)给出一般方向 $\Omega(\sqrt q)$ 的实秩下界，在重方向和平方和控制下提高到 $\Omega(q)$。前提是正比例切片有足够大的相交缺口。尚未证明一般反例会给出这种可压缩的选择。

## 第四轮 · 任意删线与跨片覆盖

[第四轮总览、纠错和复核重点](conlon_round4.md)汇总特征二锥加权四次式、秩 4 交替型高保留率、增长次数分量判别和离散切片覆盖率。一般小 $o$ 仍未证明。

## 第三轮 · 四条路线

[第三轮结果与证明依赖](conlon_round3.md)包含全特征四行计数、两行障碍、三方向比例、重方向三阶矩及有界次数曲面跨片归约。一般小 $o$ 仍未证明。

## 第二轮 · 五项进展

[第二轮证明依赖与剩余问题](conlon_round2.md)。已复核 v10。原切片稿 §6 所提小 $o$ 不成立。新的双铺展反例满足极强的单片分散条件，另有候选证明排除这类模型在正比例切片中的出现。下文保留第一轮判断以便追溯。

## 第一轮 · 由局部反例转向跨片限制

两项均为待独立审查的证明稿。**一般小 o 目标仍未达到。**

1. [许多切片不能同时含有稠密的扭三次曲线模型](../proofs/conlon_b3_many_slices.md)。用 $r_{\rm proj}(H)$ 表示片内原线与任意射影模型的最大重合线数。稿件给出 $\sum_H r_{\rm proj}(H)\ll q^{6-\epsilon}$，没有给出显式 $\epsilon$。由 Markov，剔除 $O(q^{4-\epsilon/2})$ 个切片后，每片最多重合 $q^{2-\epsilon/2}$ 条。该结论不依赖 v10 或三维 $O(q^2)$ 的新界。
2. [任意偏移的二次曲面模型](../proofs/conlon_tangent_dense.md)。若每方向的线在指定切超平面内保留比例 $\ge1/\sqrt2+\eta$，则光滑二次曲面及奇特征锥上的这种方向至多 $O_\eta(q^{3/2})$，特征二锥可得 $O_\eta(q^{2-\epsilon})$。这里没有对偏移函数加次数条件。

**优先复核处。** 第一份 §3–4 的插值、有限域到一般截面的次数控制，§6 的纯不可分重根排除，§7 的 Frobenius 下降，以及 §9 中特征二的例外切片计数。第二份 §6–7 的共平面碰撞必须单独处理。脚本只检查有限代数和计数。

**仍缺的衔接。** B2 从一般候选得到的是方向线覆盖率和唯一横截线数，并未推出三维片接近扭三次曲线模型。下一道局部问题可以用剔除上述模型后的条件重述。设 $M_H\asymp q^2$，每方向线覆盖 $o(q^2)$ 条，存在切片归约表中给出的选边图。若每个射影模型至多覆盖 $o(q^2)$ 条，能否仍有 $\gg q^4$ 对唯一可达异面端线？回答时须保留大平行类和少平行对两个分支，不能默认存在两个小核。

## 基础阅读顺序

1. [两个端点计数](../proofs/conlon_path_bounds.md)给出 $M_4(q)\le q^4+3q^3+O(q^2)$，并用修正后的横截线碰撞计数推出 $2q^2+q\le M_3(q)\le(2.47117+o(1))q^2$。不依赖 v10。
2. [B3 局部反例与跨片限制](../proofs/conlon_b3_local.md)说明 B2 的两条局部性质可以共存。§1–2 是直接计算，§3–5 对大量切片含同类仿射模型的情形给出一个待复核的四维归约。
3. [四维切片归约](../proofs/conlon_slice_reduction.md)把任意正密度反例分为局部平面集中和方向分散。后一种可在正比例切片中同时控制全片点度、选边交点度和唯一横截线数。要完全排除第一种，仍需 v10 或替代论证。

[Conlon 原文第 3 页](https://arxiv.org/pdf/2011.11064#page=3)要求对所有素数幂 $q\to\infty$ 证明 $M_4(q)=o(q^4)$，允许三角形。上面的大 O 仍允许 $M_4(q)\ge\delta q^4$。即使小 o 成立，也只限制这类点线关联构造，不能据此决定一般图的 Erdős 围长问题。

## 后续复核 · Gemini Route 2

[二次斜率与双任意截距函数](../proofs/conlon_quadratic_two_offsets.md)复用定理 2.2 的同组配对。把两个截距一起当作向量，得到对 $(m^2+g_1(b),g_2(b))$ 的统一 $O(q^{31/8})$ 界。奇特征下比原稿允许更多函数。特征二下原 2.4 有更强的候选指数。此项适用于 A7 双核分支，不能替代 B2 的一般论证。

## 原稿来源和可用范围

按本次提供的来源信息，Astra 主线为 Route A v1–v10 和 Route B v1、v2。两个 v6 以文件名区分，第二份在旧索引中标为 New，暂单列。v7 的 Plücker 版本为 Gemini 汇总。B2 audit 不属于 Astra B2。其他补充材料按主题编排，作者归属不影响数学判断。

| Astra 主线 | 本轮判断及使用边界 |
|---|---|
| [A1](../proofs/routeA_v1_standard_host.md)、[A2](../proofs/routeA_v2_mb_host.md) | 特定方向与截距关系下的谱方法。可以研究样板宿主，尚无一般线族向这些宿主的归约。未逐项复核特征和估计。 |
| [A3](../proofs/routeA_v3_latin_reduction.md) | 平面、折线计数、方向截断可直接使用。三投影同步单射把一般问题化为阶 $q^2$ 的部分拉丁方，仍要保留有限域标记与同步时间。 |
| [A4](../proofs/routeA_v4_diffset_barriers.md)、[A5](../proofs/routeA_v5_multicoord_obstruction.md) | 能量传递与单坐标反例。仅用差集规模、固定坐标重复时刻，不能推出小 o。 |
| [A6 跨坐标](../proofs/routeA_v6_cross_coord_second_moment.md) | 若事先有足够多四边形，研究多少坐标能看见它们。四边形总数的正下界仍待证明。 |
| [A7 投影核](../proofs/routeA_v7_projection_kernel_bounds.md) | 三个独立核的像数均为 $O(q^3)$ 时直接代入得 $O(q^{15/4})$。两个小核给任意函数宿主。一般族未必存在两个小核。 |
| [A8](../proofs/routeA_v8_plane_concentration_low_degree.md)、[A9](../proofs/routeA_v9_prime_field_arbitrary_plane.md)、[A10](../proofs/routeA_v10_general_plane_concentration.md) | 依次处理低次平面场、素域、素数幂。A10 的目标是 $\sum_X\max_{\Pi\ni X}d_\Pi(X)\ll q^{5-1/1600}$。2026-12-16 经[一次独立逐行复核](v10_audit.md)，未发现实质缺口，几处过简的步骤可补写且不改指数。[局部核对脚本](../experiments/verify_conlon_v10.py)只检验局部步骤，[输出](checks/2026-12-16-v10.txt)。[加强稿](../proofs/conlon_plane_review.md)的 $q^{49/10}$ 以 $M_3=O(q^2)$ 为条件。 |
| [B1](../proofs/routeB_v1_dispersed_projection_loss.md)、[B2](../proofs/routeB_v2_cross_projection_and_3d_slices.md) | B1 讨论点端点，B2 讨论线端点。B2 结论一不依赖 v10，结论二依赖 (B)。B2 §5 正确区分共用交点和唯一横截线。仅把两条结论放到一个三维片中不能推出矛盾。 |

| 补充材料 | 本轮判断及使用边界 |
|---|---|
| [三维小目标](../proofs/small_target_f3_bound.md) | 原严格删边论证避免了重复横截线。新分层论证改进指数。四维 Sidon 构造要另证所用域中斜率集大小，不能从 $q=3,5$ 推出所有奇素数幂上的首项常数。 |
| [A6 迹与斜角点](../proofs/routeA_v6_twin_barriers_and_skew_corners.md) | 可用作 Fourier 表达式和样例库，未得到一般族所需的相消界。 |
| [A7 Plücker，Gemini 汇总](../proofs/routeA_v7_plucker_and_projective_hosts.md) | 定理 1.2 须明确两超平面独立。换图后的方程含常数项，应使用非空仿射解集的平移空间来定义 $H\cap R_t$。公共迷向子空间引理中，无公根基若 Pfaffian 系数张成二维，写 $p=fv+gw$，若两个独立二次式互素，则由束方程 $fA(\lambda,\mu)v=-gA(\lambda,\mu)w$ 得两边一次向量都为零，矛盾。这补上一次公因式的理由。其余射影及代数结论另审。 |
| [B2 audit 与扭三次曲线](../proofs/routeB_v2_audit_and_twisted_cubic_barrier.md) | 单片反例成立且推广到特征二，逐线公式见新稿。§4 的 $1/3$ 分支需修正量词，见切片归约 §2。摘要的四维反射说法未给出对应完整证明。 |
| [Region II/IV 汇总](../proofs/routeAB_region2_and_region4_synthesis.md) | IV.3(1) 的分解可用，IV.3(2) 的异面路径上界及其合并不等式有反例，见下。 |
| [非线性宿主](../proofs/routeA_region2_nonlinear_b2_and_cubic_hosts.md)、[任意函数宿主](../proofs/route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md) | 受限子族。定理 2.4 的 $O((p^{d/2}+1)q^{15/4})$ 单独只在 $p^d=o(q^{1/2})$ 时给小 o，不能据此关闭任意增长次数。 |
| [Klein 二次曲面与任意函数](../proofs/route1_and_route2_degree_free_and_klein_advances.md) | B.1 可分性证明有缺口。代数闭包上的多解也没有直接给出原域上的四边形。 |
| [半星反例及三维切片补救](../proofs/route1_3d_counterexample_4d_rescue_and_separable_bounds.md) | 半星加半铺展确能破坏无点度限制的命题。定理 1.2 的度数限制只覆盖所选边的交点。定理 1.3 的线数指数可用新不等式修复，原路径数指数不作为已证。 |

## 三处需要特别防止误用的推理

**横截线重数。** 令 $N(L)$ 为与 $L$ 相交的其他线数。在 $\mathbb F_{11}^3$，将非零 $(a,c)$ 按字典序分半，前 60 对取 $(x,ax,cx)$，后 60 对取 $(x,ax+c,cx+2a)$。这是半星加半铺展模型，2 是非平方元。直接按有限点枚举，无直线四边形，$M=120,I=2073$，但

$$
\sum_L N(L)^2-\sum_X d_X(d_X-1)^2=38510>24645=M(M-1)+5I.
$$

因此旧 IV.3(2) 的合并式也失败。应按三角形顶点逐个补回碰撞。该错误不影响 Astra B2 §5 的单独扣除方法。

**正特征切向量。** Klein 稿 B.1(2) Subcase B 使用了给定方向场的过点积分曲线唯一性。特征 $p$ 下，过任意 $(a_0,c_0)$ 的光滑曲线 $c=c_0+\lambda(a-a_0)^p$ 随 $\lambda$ 不同，却都处处切于 $\ker dc$。因此该步骤不能使用。即使证明了几何泛纤维有多个点，还需证明有足够原域有理点，且对应的线都在所选子集内。

**两项局部性质的量词。** 单片上“每条方向线只覆盖少量族线”和“大量起始线能唯一到达大量异面线”同时成立已有显式例子。要保留四维的限制，需要让许多片共用同一套直线、方向、平行类和偏移。旧笔记中的四个 Region 有重叠，不能把某个宿主的解决当成所有相邻情形的解决。

## 实验与复现

在项目根目录运行以下命令，使用 Python 3.8.10 和 NumPy 1.17.4，保持断言开启。原有 13 个脚本和新增 5 个脚本均正常退出。[运行输出](checks/2026-12-16.txt) 原样保留了脚本自行打印的结论，诸如 ZERO GAPS 的字样没有证明效力。

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in experiments/verify_*.py
do
    python3 -B "$script" || exit 1
done
~~~

- [verify_b3_many_slices.py](../experiments/verify_b3_many_slices.py) 验证六个域上降次切片、标签匹配、坐标变换和非仿射射影像计数所用的矩阵恒等式。
- [verify_tangent_dense.py](../experiments/verify_tangent_dense.py) 验证双射、折线端点、特征二例外与重复标签等式。样本包含两次共用整个交平面的退化。
- [verify_path_bounds.py](../experiments/verify_path_bounds.py) 独立按有限交点判圈，对二阶、三阶仿射平面全枚举，在所有无禁形族的支撑点子集上检查碰撞恒等式和局部界。另测三维、四维贪心样本及上述反例。
- [verify_b3_local.py](../experiments/verify_b3_local.py) 直接按有限点建立相交图，逐线核对 $q=3,4,5,7,8,9,11,13,16$ 的精确公式。
- [verify_quadratic_two_offsets.py](../experiments/verify_quadratic_two_offsets.py) 核对两个任意截距函数的向量配对和四环提升。
- 原稿提到的 verify_conlon_v3.py、v4、v5、v8、v9、v10 未在目录中找到。现有 verify_conlon_v6.py 测的是迹与斜角点，verify_conlon_v7.py 测的是 Plücker 版本，均不对应同编号的跨坐标、投影核原稿。原有实验不能据此视作对这些文稿的复核。2026-12-16 另写的 verify_conlon_v10.py 不是原脚本，只核对 v8–v10 与加强稿的局部步骤。
