# 路线 N：反射增长机制能否移植（和乐分类 + 交叉点碰撞图的谱）

2026-12-17。前提：按用户指示，暂把 [素域切超平面稿](../../proofs/conlon_prime_tangent.md) 当作正确（独立审稿另行进行，未完成）。本文只回答“这个机制能搬到哪里”。

## 1. 机制的抽象形式【我的重述，未逐条核对原稿 §3–6】

切超平面宿主有三层结构：

1. **类与完美匹配。** 线按方向分成 $q^2$ 个类 $\Lambda_a\cong K^2$。非正交的两类之间，相交关系是仿射双射 $T_{ac}:\Lambda_a\to\Lambda_c$。
2. **大团。** 交叉型 $e=\{a,b\}$ 的交叉点集 $E_e\subset P_e\cong K^2$ 密度 $\theta\approx\delta^2$。同一条“记录”里有约 $q$ 个型，两两之间有整张平面的四边形族，于是 $E_e\cap T^{-1}E_f=\varnothing$。若各 $T$ 相容，$q$ 个密度 $\theta$ 的集合两两不交，直接矛盾，余量是 $q$ 的幂。
3. **和乐与扩张。** $T$ 不相容：三角形和乐是平面反射。负相关迫使 $F_e=1_{E_e}-d_e$ 对一批反射近似不变，而轴不集中的反射平均在均值零空间上有幂次衰减（反射引理，我已逐行核对）。

所以它是“大二部团 + Cauchy–Schwarz”机制的扭曲版，扭曲由非交换的线性和乐消化。

## 2. 和乐分类

考虑一般的“超平面场宿主”：方向集 $D$（$|D|=q^2$），每个方向 $v$ 指定一张平行于 $v$ 的超平面 $H_v=\{n_v(X)=k_v\}$，取 $H_v$ 内全部 $v$ 向线。只要 $n_{v'}(v)\ne0\ne n_v(v')$，两类之间仍是完美匹配【已证，一行】。

| 宿主 | $n_v$ | 匹配的线性部分 | 三角形和乐 | 结论 |
|---|---|---|---|---|
| 切超平面（光滑二次面） | $B(v,\cdot)$ | 经 $\langle v,v'\rangle^\perp$ 的等距 | 反射 | 非交换、刚性，反射增长可用 |
| 接触超平面 $\mathcal K_q$（B 型） | $y-ax$，与 $c,b$ 无关 | 恒等（所有 $\ker n_v$ 共含 $(z,w)$ 平面） | **纯平移** | 无刚性混合，反射增长不能照搬 |
| A 型线丛 | $\omega(v,\cdot)$，$k=0$ | 辛同构 | 线性 transvection【推导，数值核对进行中】 | 有非交换线性和乐，但四边形族只有一维（关于原点的位似） |

**$\mathcal K_q$ 的计算【已证，并经暴力核对】。** 方向 $v=(1,a,c,b)$ 的线为 $(x,ax+b,cx+d,bx+e)$，类坐标 $\zeta=(d,e)$。$a\ne a'$ 时两类的线全部在同一时刻 $x_0=(b'-b)/(a-a')$ 相交，匹配为
$$\zeta'=\zeta+x_0\,(c-c',\ b-b').$$
这解释了为什么半集、Bohr 阶梯这类障碍全部出现在 $\mathcal K_q$ 里：平移的平均没有谱隙，特征标是公共本征函数。

## 3. $\mathcal K_q$ 里方向曲面宿主的平面模型

取 $\alpha=\alpha(a,b)$（即 $\mathcal F_\alpha$ 中 $\alpha$ 不依赖 $e$ 的情形）。记 $L$ 为 $(x,y)$ 平面的非竖直线 $y=ax+b$，$\beta(L)=(\alpha(L),b_L)$。

- 宿主四边形 $\Longleftrightarrow$ 平面四边形 $p_1p_2p_3p_4$ 满足
  1. 有向面积为零，即两条对角线平行：$p_1p_3\parallel p_2p_4$；
  2. $\alpha$-通量为零：$\sum_i\alpha(L_i)\,\Delta x_i=0$。
  每个这样的平面四边形提升为 $q^2$ 个四维四边形（$(z,w)$ 平移）。【已证；$q=5$ 暴力计数与公式逐一相等：随机 $\alpha$ 12575，$a^2$ 12500】
- 对顶交叉点的位移 $\tau=\int_\gamma(\alpha\,dx,\ b\,dx)$，沿折线 $p_1\to p_2\to p_3$。$w$ 分量是 $\int(y\,dx-x\,dy)$，其余圈缺陷是面积（Heisenberg 上循环）。
- 零面积关系的团：对每个剪切 $\sigma$（轴 $\Lambda$），型 $\{(p;L,\sigma L):p\in\Lambda\}$ 两两零面积。通量条件 $F_{ij}=0$ 一般**不是**等价关系，所以这里没有切超平面宿主那种大小 $q$ 的型级团。【已证；这是与切超平面的第二个结构差别】

## 4. 交叉点碰撞图与 Hoffman 界

**定义。** $\mathscr C(\mathcal H)$：顶点为宿主的交叉点（相交线对），每个宿主四边形的两对对顶交叉点各连一条边。无四边形子族的交叉点集是独立集。它就是第十一轮的耦合对图 $\mathcal G_\alpha$。

**新内容。**

1. 对 $\alpha(a,b)$，$\mathscr C$ 关于 $(z,w)$ 平移不变，按特征标 $\xi\in K^2$ 分块，每块是型上的 Hermite 矩阵 $M_\xi$，元素为 $e(\xi\cdot\tau)$。【已证】
2. 线图的 Fourier 块为 $A_\xi=W_\xi W_\xi^*-qI$，其中 $W_\xi$ 是平面点线关联矩阵，每条线 $L$ 上扭一个频率 $\theta_L=\xi_1\alpha(L)+\xi_2b_L$ 的特征标。$\theta_L$ 关于 $a$ 仿射时是规范变换，对应宿主退化成平行三维片。【已证】
3. $\mathscr C$ 是 $\mathcal A\otimes\mathcal A$ 在“支撑于边”的函数上的压缩；等价地 $\mathscr C=N^TN-(q-1)^2I$，$N$ 为点对与连接它们的两步路径的关联。【已证】
4. **数值**（脚本 `scripts/kdir_collision_spectrum.py`，Hoffman 比 $=-\lambda_{\min}/(\lambda_{\max}-\lambda_{\min})$）：

| $q$ | 随机 $\alpha(a,b)$：$\lambda_{\min}$ / 型度数 $d$ / $2\sqrt d$ / Hoffman | $\alpha=a^2$：$\lambda_{\min}$ / Hoffman | $\alpha=f(a)$，$f$ 随机：$\lambda_{\min}/\lambda_{\max}$ |
|---|---|---|---|
| 5 | −5.6 / 8.0 / 5.7 / 0.18 | −6.5 / 0.21 | −6.9 / 9.7 |
| 7 | −9.9 / 22.7 / 9.5 / 0.17 | −13.5 / 0.22 | −16.2 / 23.4 |
| 11 | −17.7 / 74.6 / 17.3 / 0.13 | −26.8 / 0.18 | −48.3 / 82.3 |
| 13 | −21.8 / 112.8 / 21.2 / 0.11 | −33.3 / 0.16 | −62.3 / 122.7 |

   - 随机 $\alpha$：六个抽样频率上 $|\lambda_{\min}|\approx2\sqrt d\approx1.6q$，即 Ramanujan 型。若此渐近成立，Hoffman 给 $\delta^2\lesssim2.5/q$，$M(\mathcal F_\alpha)\lesssim1.6\,q^{7/2}$，与猜测的真值同阶。
   - $\alpha=a^2$（v5）：$|\lambda_{\min}|$ 增长指数约 1.3–1.5，与已知的 $q^{11/2}$（即 $\theta\lesssim q^{-1/2}$）相符。
   - $\alpha=f(a)$（$\mathcal W_f$）：$\lambda_{\min}/\lambda_{\max}$ 从 0.72 降到 0.51，下降很慢。这是 Hoffman 界最弱的地方，与第十一轮“$\mathcal W_f$ 是硬核”一致。
   - 其他结构化 $\alpha$（$b^2,b^3,ab^2,b/a$，阶梯，半平面等）见 `checks/kdir_structured_q7_11.txt`，Hoffman 比在 0.16–0.29（$q=11$）。

以上只到 $q=13$，每个 $\alpha$ 只抽六个频率，不能当作渐近证据。

## 5. 结论

1. 反射增长机制**不能直接搬到 $\mathcal K_q$**：那里的和乐是平移。
2. $\mathcal K_q$ 上的正确替代目标是谱命题：对任意 $\alpha$，$\lambda_{\min}(M_\xi)\ge-q^{2-c}$，除非 $\theta_L$ 在大量线上接近规范（仿射）。后一种情形应归到三维片和平面集中。这是“线表对点表”的低次检验型逆定理，不是群增长。【猜测】
3. 随机二元 $\alpha$ 数值上已经是最优扩张；困难集中在 $\alpha$ 只依赖少数变量的柱面情形 $\mathcal W_f$。
4. A 型线丛有非交换线性和乐，是反射增长机制更可能直接适用的地方。【猜测，待数值】

## 6. 进行中

- 独立审稿：素域切超平面稿 §3–6。
- 数值代理：通用宿主的 $\mathscr C$ 谱工具；切超平面宿主与 A 型宿主的校准；三类宿主的三角形和乐核对。
- `checks/kdir_spectrum_q17.txt`：$q=17$ 的随机 $\alpha$ 与 $a^2$。

## 文件

`scripts/kdir_collision_spectrum.py`（主程序）、`kdir_structured.py`、`kdir_wf.py`、`kdir_bruteforce_check.py`；输出在 `checks/`。解释器用 `/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python`（系统 Python 没有 scipy）。
