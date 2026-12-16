# 非平凡域自同构下的切片 · 差分计数与四边形

2026-12-16 · 候选证明，接续[半线性归约](conlon_semilinear_centers.md)的式 (3)。只用有限域初等代数、加法特征标正交性及[三维上界](conlon_path_bounds.md)。

设 $K=\mathbb F_q$，$\sigma$ 为非恒等域自同构，$\tau=\sigma^{-1}$，$K_0=\operatorname{Fix}(\sigma)$，$r=|K_0|\le\sqrt q$。记 $\sigma^j$ 为迭代。所有要求无四边形的子族可任意删线。

## 1. 局部定理

在三维空间中，取 $c,\mu\in K^\times$ 和 $h,\lambda\in K$。在以下线族中任取无四边形子族，至多有 $O(q^{63/32})$ 条线。
$$
 L_{u,p}=\{(t,ut+p,(ct+h)\sigma(u)+\lambda+\mu\sigma^2(u)):t\in K\},
 \qquad (u,p)\in K^2. \tag{1}
$$
不同参数给出不同线。若方向差为 $d\ne0$，相交的必要充分条件是
$$
 t=t_d=-\frac hc-\frac{\mu}{c}\frac{\sigma^2(d)}{\sigma(d)},\qquad
 p'-p=-d t_d,\qquad u'=u+d .
$$
于是相交图为加法群 $K^2$ 上的 Cayley 图，步为 $s_d=(d,-d t_d)$。$t_d=t_e$ 当且仅当 $d/e\in K_0^\times$。对 $t_d\ne t_e$，四个参数
$$
 X,\quad X+s_d,\quad X+s_d+s_e,\quad X+s_e
$$
的方向全异，且交点横坐标交替为 $t_d,t_e$。相邻交点不同，相对交点若重合会使同一条线与其邻线共享两个点。故这是真四边形。

## 2. 步集的负特征值

对步作可逆加法坐标变换 $(d,z)\mapsto(\sigma(d),(cz-hd)/\mu)$，得到
$$
 \mathcal D=\{(x,F(x)):x\in K^\times\},\qquad F(x)=\sigma(x)\tau(x)/x .
$$
补记 $F(0)=0$。我们证明图的所有特征值都至少为 $-O(q^{15/16})$。当 $r\ge q^{1/16}$，由 $F(ax)=aF(x)$（$a\in K_0$），步集为 $(q-1)/(r-1)$ 条 $K_0$ 直线去零点的不交并。每条上加法特征标和至少为 $-1$，结论成立。

以下 $r<q^{1/16}$。对 $x\ne0,-1$ 有
$$
 F(x+1)-F(x)=1-
 \frac{(\sigma(x)-x)(\tau(x)-x)}{x(x+1)}. \tag{2}
$$
每个差分值的原像大小为 $O(\sqrt q\,r)$。为此考虑
$$
 (\sigma(x)-x)(\tau(x)-x)=a x(x+1).
$$
$a=0$ 时解在 $K_0$ 中。$a\ne0$ 时记解数 $N$。固定 $h\notin K_0$，若 $x,x+h$ 均为解，相减得
$$
 (\tau(h)-h)(\sigma(x)-x)+(\sigma(h)-h)(\tau(x)-x)-2ahx
 =ah(h+1)-(\sigma(h)-h)(\tau(h)-h).
$$
施以 $\sigma$ 得到关于 $x,\sigma(x),\sigma^2(x)$ 的仿射线性关系，最高项系数非零。每个这样的方程至多有 $r^2$ 个解。事实上，齐次算子 $\sum_{i=0}^j a_i\sigma^i$ 的核维数在 $K_0$ 上至多 $j$（$a_j\ne0$）。若有非零解 $u$，代入 $x=uy$，系数和为零，故算子可写成次数 $j-1$ 的算子作用于 $\sigma(y)-y$，后者核维数为一，归纳即可。于是
$$
 N^2\le rN+qr^2 .
$$
加回两个例外点得差分界。由 $F$ 在非零域上乘性，任意非零增量的差分有同样的最大重数。

取固定非平凡加法特征标 $\psi$，设
$$
 S(A,B)=\sum_{x\in K}\psi(Ax+BF(x)).
$$
图的特征值为 $S(A,B)-1$。由正交性，
$$
 \sum_{A,B}|S(A,B)|^4
 =q^2\sum_{h,b}\#\{x:F(x+h)-F(x)=b\}^2
 \ll q^{9/2} r .
$$
这里 $h=0$ 的内层平方和为 $q^2$，其余逐个 $h$ 用最大重数乘 $q$。对 $(A,B)\ne(0,0)$，参数 $(At,BF(t))$（$t\ne0$）的和完全相同。若 $A\ne0$ 得 $q-1$ 个不同参数。否则有至少 $(q-1)/(r^3+1)$ 个。确实，若 $F(t)=1$ 则 $t\sigma^2(t)=\sigma(t)$，故 $\sigma^3(t)=1/t$，$t$ 落在 $\sigma^6$ 的不动域中。若该域上 $\sigma^3$ 恒等，至多两个解。否则它是二次扩域上的共轭，其不动域为 $\operatorname{Fix}(\sigma^3)$，大小 $r^{\gcd(3,[K:K_0])}\le r^3$，用共轭幂次即得界。于是
$$
 |S(A,B)|^4\ll q^{7/2}r^4\le q^{15/4}.
$$
这就证明了负特征值下界，包含特征二。

## 3. 两次计边

记 $e(A)$ 为相交图在 $A$ 上的有向边数。由 §2 对常数的正交补估计，
$$
 e(A)\ge (q-1)|A|^2/q^2-O(q^{15/16})|A|.
$$
对无四边形选择 $E$ 令 $E_d=\{X\in E:X+s_d\in E\}$。由 §1，在 $E_d$ 中只能用到 $t_e=t_d$ 的步，故 $e(E_d)\le(r-1)|E_d|$，即 $|E_d|\ll q^{31/16}$。再由 $e(E)=\sum_{d\ne0}|E_d|\ll q^{47/16}$ 得 $|E|\ll q^{63/32}$。

## 4. 四维秩二的应用

考虑全线满足
$$
 [\sigma(Ua),T P]=\sigma(k(a)), \qquad [x,y]=x_1y_2-x_2y_1, \tag{3}
$$
其中 $U,T:V\to K^2$ 满射，$k\in V^*$，$a$ 为原线方向，$P$ 为线上任一点。这覆盖[半线性归约](conlon_semilinear_centers.md)中 $M$ 在 $V\oplus0$ 上限制秩二的情况，由秩分解取 $U,T$ 并将第一变量系数施以 $\tau$ 即可。记 $L=\ker U,R=\ker T$。全线条件还给出 $[\sigma(Ua),Ta]=0$。

**联合秩四。** 若 $(U,T)$ 同构，则线数 $O(q^{127/32})$。先舍去 $Ua=0$ 或 $Ta=0$ 的方向，按三维界共 $O(q^3)$ 条。移动原点可消去 $k$ 关于 $U$ 的部分。若余项为零，每条余线都遇到 $R$，由[中心界](conlon_centers.md)得 $O(q^{7/2})$。否则写 $k$ 为 $T$ 的非零线性式。可同时作 $T\mapsto D T,\ U\mapsto\tau(D)U$，左侧乘 $\det D$，右侧同步调整。选 $D$ 的第一行与原 $k$ 在 $T$ 上的系数不成比例，得新坐标
$$
 U=(x,y),\qquad T=(z,w),\qquad k=\alpha z+\beta w,\quad\beta\ne0 .
$$
去掉 $x(a)z(a)=0$ 的方向，代价 $O(q^3)$。每个余方向唯一归一为
$$
 a=(1,u,c,c\sigma(u)),\qquad c\ne0.
$$
按 $c$ 和线上常量 $h=z(P)-cx(P)$ 分组。每组在仿射三维片 $z=cx+h$ 内，由 (3) 在坐标 $(x,y,w)$ 中恰为 (1) 的子族，其中 $\lambda=\sigma(\alpha c),\ \mu=\sigma(\beta c)\ne0$。合计至多 $q(q-1)O(q^{63/32})$ 条，得证。

**联合秩二。** 此时 $T=D U$，$D$ 可逆。令 $s=Ua$。非零 $s$ 满足 $[\,\sigma(s),Ds\,]=0$，射影解至多 $\sqrt q+1$。确实这是一条射影直线上半线性变换的不动点条件，若已有三点，换坐标使之为 $0,1,\infty$，则变换成为纯 $\sigma$，不动点恰 $r+1$ 个。每个 $s$ 的射影方向在 $V$ 中的逆像为三维子空间，用三维界共 $O(q^{7/2})$ 条。

**联合秩三，关系式对齐的情形。** 写唯一关系为 $\ell(T)=m(U)$，两行非零。若 $m$ 与 $\tau(\ell)$ 成比例，可由同样的同时换基得到 $U=(x,y),T=(\gamma x,z)$，$\gamma\ne0$，取第四坐标 $w$。舍去 $x(a)=0$ 后方向为 $(1,u,\gamma\sigma(u),d)$。每条线在 $x=0$ 上有唯一截距 $P=(0,Y,Z,W)$。由式 (3) 必须满足
$$
 Z=\sigma(\alpha+\beta u+\gamma'\sigma(u)+\lambda d)
$$
（系数来自 $k$）。若 $\lambda=0$ 且右侧关于 $u$ 恒定，则所有线遇到由 $x=0,Z=\mathrm{const}$ 给出的 $q^2$ 点集，用中心界即可。若 $\lambda=0$ 而右侧非常数，则有解时每个 $Z$ 的候选 $u$ 数为对应加法映射的核大小，至多 $r$。这是因为两个非零核元素的比属于 $K_0$。

对于同一截距的两条候选线，方向差为 $(0,e,\gamma\sigma(e),f)$，满足
$$
 \beta e+\gamma'\sigma(e)+\lambda f=0 .
$$
若 $\lambda\ne0$ 则只有 $q$ 种差。若 $\lambda=0$ 且右侧非常数，至多 $rq$ 种差。每种非零差至多由 $q^3$ 对有序选线实现。确实，将每对中的第一条线限制到 $x=1$，不同对的交点不能相同，除非两对在 $x=0$ 也共用截距（此时两对相同）。否则第二条线在 $x=1$ 的点也相同，四边形由 $x=0,1$ 的四个点给出。于是对 $m$ 条余线按 $q^3$ 个截距用 Cauchy 得
$$
 m^2/q^3-m\le rq^4,\qquad m\ll q^{15/4}.
$$

**联合秩三，关系式不对齐。** 联合秩三且两行不对齐时，尚未由局部定理排除。此时可取 $U=(x,y),T=(y,z)$，方向在 $x=1$ 的图中为 $(1,u,u\sigma(u),d)$。若 $\sigma$ 阶二，$u\sigma(u)$ 只取 $r$ 个值，按三维界共 $O(q^{7/2})$ 条。一般地，在此分支有
$$
 |\mathcal L|\ll q^3+q^4 r^{-1/8}. \tag{4}
$$
所以要继续研究的仅有 $r$ 有界且自同构阶至少三的情况。

具体地，若 $k$ 在 $L$ 上为零，可如联合秩四时用中心界。否则 $L=\{x=y=0\}$，若 $k$ 不含第四坐标 $w$ 而仅含 $x,y,z$，则 $z$ 系数非零。若 $k$ 含 $w$，改取 $w=k-z$ 为第四坐标。两种情形均可按 $w=\ell(x,y,z)+b$ 切片，$\ell$ 暂为线性式，$b\in K$。为覆盖不同的第四坐标斜率，对所有 $\ell$ 求和。

限制到片内，$k$ 是作用在方向上的线性式，$z$ 系数除 $O(q^2)$ 个坏 $\ell$ 外均非零。以片中适当一点为原点可消去前两项，因为 $[\sigma(Ua),TP_0]=\sigma(x(a))z(P_0)-\sigma(y(a))y(P_0)$，且 $(y(P_0),z(P_0))$ 可自由取。舍去方向 $x(a)y(a)=0$ 的 $O(q^3)$ 条原线后，在好片内余线写成
$$
 (t,Y,Z),\qquad Y=u(t+p),\qquad Z=\sigma(u)Y+\lambda\sigma(u\sigma(u)),\qquad u\ne0,\quad\lambda\ne0 .
$$
按 $u$ 所在的 $K_0^\times$ 乘法陪集分开，每组取代表 $g$。写 $u=g v$，$v\in K_0^\times$，再令 $Y'=Y/g$，$Z'=Z/(g\sigma(g))$，得
$$
 Y'=v(t+p),\qquad Z'=vY'+\lambda' v^2,\qquad \lambda'=\lambda\sigma^2(g)/g .
$$
按 $p$ 模 $\lambda'K_0$ 的陪集分开，写 $p=p_0+\lambda' s$。用 $t'=(t+p_0)/\lambda'$ 并把 $Y',Z'$ 同除以 $\lambda'$，则限制 $t'\in K_0$ 后恰为[秩二局部图](conlon_bilinear_rank_two.md)的参数 $(v,s)$、偏移系数 $1$。在子域中得到的真四边形在原域中仍为真四边形，故每组至多 $O(r^{15/8})$ 条。好片总数 $O(q^4)$，每片 $O((q/r)^2r^{15/8})$ 条，坏片 $O(q^3)$ 个，每片 $O(q^2)$ 条。每条余线出现在 $q^2$ 个片内，得到 (4)。

## 5. 两个额外可排除的模型

在一般的全线方程中写 $M(P,1)=AP+b$，方向条件为 $\sigma(a)^t A a=0$，$A$ 非零。

**厄米型。** 若 $\sigma$ 阶二且 $A$ 可乘非零标量变成厄米矩阵，将 $b$ 同乘该标量，设 $A=\sigma(A)^t$。则
$$
 G(P)=\sigma(P)^t A P+\sigma(P)^t b+\sigma(b)^tP
$$
在 $K_0$ 中。沿线 $P+ta$ 展开，$\sigma(t)$ 的系数为 $\sigma(a)^t(AP+b)=0$，$t$ 的系数是其共轭，$t\sigma(t)$ 项也为零。因此每条选线都在一个等值集内。由于 $\sigma(x)=x^{\sqrt q}$，不同单项式 $P_i^{\sqrt q}P_j$ 的系数不会相消，每个等值集至多 $(\sqrt q+1)q^3$ 个点。

若 $m$ 条线承载在 $h$ 个点上，[局部折线界 §§3–4](conlon_path_bounds.md)给出
$$
 m\ll h/q+h^2/q^4.
$$
确实 $m>0$ 时取 $D=\max(2,\sqrt{m/q})$。倍增分层得高度点关联数 $O(m^{3/2}/D+m\log q)=o(qm)$，故低度点 Cauchy 给出 $q^2 m^2/h\ll qm+m^{3/2}+Dm$，即得所述界。各等值集点数和为 $q^4$，套用最大点数界可得总线数 $O(q^{7/2})$。

**线性部分秩三且两根基一致。** 假设
$$
 L=\{a:\sigma(a)^t A=0\}=\ker A=R,\qquad \operatorname{rank} A=3.
$$
先设 $M$ 也秩三，故 $b$ 在 $A$ 的像中，平移后可取 $b=0$。在 $V/L$ 上得到非退化的三维半双线性型。其射影零方向只有 $O(q^{3/2})$ 个。确实 $q=p^e$，$\sigma$ 和 $\tau$ 中至少一个是 $x\mapsto x^{p^j}$，$p^j\le\sqrt q$，必要时将方程施以 $\tau$ 并转置。此时得到次数至多 $\sqrt q+1$ 的非零三元齐次式，用仿射图中的零点界即可。每个商方向的全部提升共用同一个真仿射超平面 $\sigma(a)^t A P=0$，按三维界至多 $O(q^2)$ 条线。核方向另有 $O(q^3)$ 条。合计 $O(q^{7/2})$。若 $M$ 秩四，常数项未必能平移消去，最后的共用超平面结论不随之成立。

[代数及相交检查](../experiments/verify_semilinear_slices.py) · [厄米等值集检查](../experiments/verify_semilinear_centers.py) · [输出](../notes/checks/2026-12-16-semilinear.txt)。
