# Conlon 四边形猜想与 Erdős 围长问题 k=4

研究存档 v1 · 2026-12-15 · 根据本次对话重整，非逐字记录。正文保存最新证明，附录保留早期推导与复现实验。所有原创性与证明正确性均待独立核查。

## 1　结论边界

Conlon 的 Conjecture 1 要求证明，在 $\mathbb F_q^4$ 中任取直线，若不存在四条不同直线首尾相交且四个交点互异，则直线数是 $o(q^4)$。下文只处理特定宿主的任意子集。一般 Conlon 猜想和 Erdős 围长猜想的 $k=4$ 情形均未解决。即便解决 Conlon 的上界也不能自动排除其他非几何图。

对一般围长至少 9 的图，四步非回退路径由有序端点唯一确定。正则度为 $d$ 时，路径到端点的指示矩阵 $B$ 满足 $B^TB=I$，给出 $nd(d-1)^3\le n^2$。这是 Moore 界的量级。中间索引彼此依赖，直接应用共享索引的张量下界尚无额外收益。

## 2　标准宿主上的候选定理

记 $L(m,b,z_0,w_0)$ 为点 $(x,b+mx,z_0+m^2x,w_0+bx)$ 组成的直线。参数各遍历全域得宿主 $\mathcal W_q$。取任意无四边形子集 $E\subseteq\mathcal W_q$，记 $\delta=|E|/q^4$。目标为奇特征 $|E|=O(q^{15/4})$，特征二 $|E|=O(q^{7/2})$。若保留全部 $q^4$ 个点，每条线贡献 $q$ 条关联边。这里的点数约定对把指数换算为图规模很重要。

### 2.1　奇特征的相交对

全篇平均均按有限集合均匀归一化。令 $f_u(m,y,z,w)$ 表示通过 $(u,y,z,w)$、第一斜率为 $m$ 的宿主直线是否属于 $E$。其余参数分别为 $y-um,z-um^2,w-u(y-um)$。故 $\mathbb E f_u=\delta$。定义
$$F_{u,d}(m,y,z,w)=f_u(m-d,y,z,w)f_u(m+d,y,z,w),\quad
\rho_{u,d}=\mathbb EF_{u,d},\quad \rho=\mathbb E_{u,d\ne0}\rho_{u,d}.$$
这里 $u$ 遍历全域，仅 $d$ 要求非零。两个不同斜率与 $(m,d)$ 一一对应。在每点对斜率计数并用 Jensen，
$$\rho\ge(q\delta^2-\delta)/(q-1).$$

### 2.2　传递恒等式

固定 $v=u+t$，$t\ne0$，令 $n=m+k$，排除 $k=0,\pm2d$。从起点对每个 $e=\pm d$ 沿斜率 $a=m+e$ 走第一坐标增量 $l=t(1/2+e/k)$，转向 $a+k$ 后走 $t-l$。起始截距为 $B=y-ua$，转向后为 $B-k(u+l)$。相应增量为
$$\Delta y=ta+k(t-l),\quad \Delta z=ta^2+(2ak+k^2)(t-l),\quad
\Delta w=tB-k(u+l)(t-l).$$
代入后两个符号的终点相同，且
$$y'=y+t(m+n)/2,\qquad z'=z+t((m^2+n^2)/2-d^2),$$
$$w'=w+ty-ut(m+n)/2-t^2k/4+t^2d^2/k.$$
初次试算中 $z'$ 曾漏掉 $tk^2/2$，以上为修正版。两个转向点的第一坐标不同，均异于 $u,v$，四条边斜率互异。因此若两端的相交对均被选中，必有四边形。

写 $Y=y+tm/2=y'-tn/2$，$Z=z+t(m^2-d^2)/2=z'-t(n^2-d^2)/2$，$C=t(u+v)/4$。取 $W=w+tY-Cm$，$W'=w'+Cn$。余下条件恰为
$$(n-m)(W'-W)=t^2d^2.$$

### 2.3　第一层混合

固定 $u,v,d,Y,Z$。左右各有 $q^2$ 个参数 $(m,W),(n,W')$，选中相交对所占密度分别为 $A,B$。两侧坐标替换均为双射。连边差向量为 $(k,t^2d^2/k)$，排除上述三个 $k$。这给出度 $q-3$ 的二部 Cayley 图。非平凡奇异值由加性特征和
$$\left|\sum_{k\ne0,\pm2d}\psi(\xi k+\eta t^2d^2/k)\right|\le 2\sqrt q+2$$
控制。两频率都非零时用 Weil 界，恰有一个非零时用正交性，再扣掉两个禁值。选中集合之间无边，故分离常数项并用 Cauchy–Schwarz 得
$$(q-3)AB\le(2\sqrt q+2)\sqrt{AB}.$$
以下取 $q\ge5$，小域并入常数。用 $2\sqrt{AB}\le A+B$ 得 $\mathbb E AB=O(\rho/\sqrt q)$，平均范围为 $u\ne v,d\ne0,Y,Z$。

### 2.4　第二层混合

置 $g_m(y,z)=\mathbb E_w F_{u,d}(m,y,z,w)$，则
$$A(Y,Z)=\mathbb E_m g_m(Y-tm/2,Z-t(m^2-d^2)/2).$$
右侧 $B$ 对应 $v,-t$。固定 $u,d$，对非零频率 $(\xi,\eta)$，归一化 Fourier 系数是 $\widehat g_m$ 乘相位后对 $m$ 平均。对全域 $t$ 平均平方模，仅保留 $\xi m+\eta m^2=\xi m'+\eta m'^2$。每个值原像至多两个，故
$$\mathbb E_t|\widehat A(\xi,\eta)|^2\le(2/q)\mathbb E_m|\widehat g_m(\xi,\eta)|^2.$$
求和、Parseval 和 $0\le g_m\le1$ 给出 $\mathbb E_t\|A-\rho_{u,d}\|_2^2\le2\rho_{u,d}/q$。排除 $t=0$ 只需乘 $q/(q-1)$。右侧同理，固定 $v$ 再平均 $u$ 即可，不需要独立性。故
$$\mathbb E AB\ge\mathbb E_{u\ne v,d\ne0}\rho_{u,d}\rho_{v,d}-O(\rho/q)\ge\rho^2-O(\rho/q).$$
末步先允许 $u=v$，对 $d$ 用 Jensen，再用 $\rho_{u,d}^2\le\rho_{u,d}$ 扣除对角项。合并得 $\rho=O(q^{-1/2})$，故 $\delta=O(q^{-1/4})$。

### 2.5　特征二

在 $x=0$ 切片上取 $F_d(P)=1_E(P)1_E(P+(d,0,0,0))$，$P=(m,b,z,w)$，$d\ne0$。若 $P$ 和 $P+(k,h,kh,h^2/k)$ 均在其支集中，$k\ne0,d$ 且 $h\ne0$，两对线在 $x=0$ 各自相交，在 $x=h/k$ 对应斜率相差 $k$ 的线相交。后两交点的第二坐标相差 $dh/k\ne0$，故构成四边形。

支集于是为度 $(q-2)(q-1)$ 的 Cayley 图独立集。取标准迹特征，频率 $\xi$ 的特征值为
$$\sum_{k\ne0,d}\sum_{h\ne0}\psi(\xi_1 k+\xi_2h+\xi_3kh+\xi_4 h^2/k).$$
迹恒等式 $\mathrm{Tr}(ah^2)=\mathrm{Tr}(a^{q/2}h)$ 使内和除至多三个 $k$ 外仅贡献模 1 的项。例外满足 $\xi_3^2k^3+\xi_2^2k+\xi_4=0$。若该式恒零而频率非平凡，直接对 $k$ 求和得 $O(q)$。故非平凡谱半径为 $O(q)$，每个支集密度为 $O(1/q)$。平均 $d$ 并作与 2.1 相同的有序对计数，得 $\delta=O(q^{-1/2})$。

## 3　早期路线与证明要点

以下为历史推导摘要，未逐项重新审计。各分支假设不同，不构成穷尽分类。

### 3.1　任意直线集合的方向计数

设 $M$ 条线用 $D$ 个方向，方向 $a$ 有 $M_a$ 条。相交对数 $I\ge(M^2/q^2-qM)/2$。固定 $a$，由它和其他已用方向张成的仿射平面至多 $Dq^2$ 个。若平面内有 $t\ge3$ 条方向 $a$ 的线，至多一条其他方向的横截线，否则选两条避开横截线交点的平行线即得四边形。两条平行线唯一确定平面，故这些平面的 $\sum t^2\le 3\binom{M_a}2$。由 Cauchy–Schwarz 对 $a$ 求和，贡献 $O(q\sqrt D M)$。剩余相交对在其平面内两方向各至多两条，贡献 $O(D^2q^2)$。合并得 $M=O(q^3\sqrt D+Dq^2)$，足以排除 $D=o(q^2)$。两条平行线的退化情形已放入剩余项。

### 3.2　辛几何完整纤维

每个选中方向 $a$ 在 $\omega(a,x)=h(a)$ 中取全部 $q^2$ 条平行线，$\omega$ 非退化交替，$h$ 齐次延拓。正交方向对会产生网格，所以任一射影平面至多有 $q+1$ 个选中方向（按根点发出的直线分组）。

固定非零代表 $s$，用 $s=a+b$ 编码为 $F=h(a)+h(b),G=\omega(b,a)$。两条不同割线上的分解对应四边形 $x,x+ta,x+ts,x+tc$，线性方程唯一相容条件为 $\Delta F=t\Delta G$。禁止非零解迫使两个坐标恰有一个相同。不同割线各取一个编码只能同一行或列，至多 $q$ 个。若两条割线共享某个 $G$，其余割线只能用此值，否则必须同时匹配两个不同的 $F$。故每个 $s$ 上各割线的不同 $G$ 数之和至多 $3q$。

一条割线上有 $t$ 个方向，$N=\binom t2$。每个方向对固定顺序，对应 $G(s)$ 为非零齐次二次式，零点恰为这两个方向。不同对至多在两个射影点重合。排除端点后，重数一阶和为 $(q-1)N$，二阶和至多 $(q-1)N+2N(N-1)$。故全局 $\sum_\ell\min(N_\ell,q)=O(q^3)$。

取次数至多 $d=O(D^{1/3})$ 的最小次数非零齐次消失多项式。至少一个选中点光滑，否则偏导全为零多项式，取特征次根与最小性矛盾。经光滑点且含超过 $d$ 点的线位于切平面。反复删光滑点并重选多项式，每步计至多 $q$ 个富线对。初始超过 $2d$ 点的线在剩余点降到 $d$ 前已计常数比例的对。合并得 $D^2=O(Dq+q^3+D^{2/3}q^2)$，即 $D=O(q^{3/2})$。

### 3.3　任意超平面完整纤维

改用 $f_a(x)=h_a$，$f_a(a)=0$。令 $K$ 为对偶射影直线上法向量标签最大数，含重数。对同一个 $s$ 的方向对，非比例法向量张成的对偶直线两两相交，否则四个独立方程总有解。于是共点或共面。共点时用 $g=\alpha f_a+\beta f_b$ 得编码 $(\alpha h_a+\beta h_b,\beta f_b(a))$。删去涉及公共法向量的至多 $Kq$ 个分解后，每条对偶线取一代表可用上述两坐标约束，总分解数 $O(qK^2)$。共面时平面上有 $O(qK)$ 个标签，若原割线至多 $T$ 个方向，则至多 $O(qKT)$ 个分解。

原空间任一射影平面有 $B$ 个方向时，将其 $Bq^2$ 条线按 $q$ 个三维切片划分，某片有至少 $Bq$ 条。用偶环极值界于该片的 $q^3$ 个点与选出的 $Bq$ 条线得 $Bq^2=O(q^{15/4})$。切平面删除法取 $T=2d$，富线项改为 $O(Dq^{7/4})$。合并比例法向量对 $O(DK)$ 与其余项后，候选上界为 $D=O(q^{7/4}+q^{9/5}K^{3/5}+q^{3/2}K)$。这仍要求完整纤维。

### 3.4　截距函数与 Sidon 约束

对每个 $m\in A$ 和全部截距 $b$ 取方向 $(1,m,m^2,G_m(b))$ 的完整纤维。投影平行四边形迫使不同 $m$ 的函数图像割线斜率集满足 $D_a\cap(-D_b)=\varnothing$。素域上方向定理使至多一个函数非仿射。特征二时集合两两不交，非仿射函数至少确定 $\sqrt{q-1}$ 个斜率（取最大共线数 $r$，比较 $r$ 和 $(q-1)/(r-1)$），故非仿射例外共 $O(\sqrt q)$ 个。

若 $G_m(b)=h(m)+c(m)b$，平行四边形给出 $c(a)+c(b)\ne0$。四个不同斜率组成集合 $S$，取 $t_i=1/\prod_{j\ne i}(i-j)$，使前三维自动闭合。第四维除掉非零步长后为
$$\sum t_i h(i)+Y\sum t_ic(i)-X\sum i t_i c(i)+\lambda\sum_{j\prec i}t_it_jc(i)(j-i).$$
起点 $X,Y$ 任取，故两个系数必须为零。插值得 $c$ 至多一次。交换相邻斜率使最后的系数改变非零量，故首项也必须为零，$h$ 至多二次。按 $a,b,d,c$ 排列，闭合等价于 $c(b)(d-c)=c(d)(b-a)$。常系数禁止不同元素的等和，非恒定一次系数禁止 $c(a)c(d)=c(b)c(c)$。去掉可能的零值，无序对映射到和或积是单射，故 $|A|=O(\sqrt q)$。固定奇特征扩域上的任意函数分支仍未闭合，不能与第 2 节的固定宿主混淆。

### 3.5　定性回归路线

在第 2 节宿主中，从 $(m,b,z,w)$ 同时取参数增量
$$0,\ (r,r,2mr+r^2,r),\ (3r,-3r,-6mr-15r^2,9r),\ (2r,0,0,0).$$
特征大于 3 时按第一坐标步长 $-1,3,1,-3$ 闭合。坐标平移及剪切 $z\mapsto z+m$ 生成二步幂零群。特征趋于无穷时可对假想稠密反例取极限，用幂零多项式多重回归找到固定非零整数参数。固定特征时此整数可能在域内为零。特征二另可对增量 $(r,0,0,0),(0,r,r^2,r)$ 用密度 Hales–Jewett。第 2 节的谱方法取代了这条定性路线。

## 4　后续工作与引用

1. 优先独立审计第 2 节，检查相交对投影、禁值、归一化、低特征和宿主同构。未做完整查重。
2. 一般非竖直线写成 $(x,b+mx,z_0+ax,w_0+cx)$。目前使用了 $a=m^2,c=b$。需找到不依赖这两条恒等式的传递图，或证明足够密集的子族能归约至可处理宿主。当前没有此类归约。
3. 早期各分支不能拼接成一般证明。有限枚举只核验坐标恒等式，不能验证渐近定理。

- [Conlon, Extremal numbers of cycles revisited, Conjecture 1](https://www.its.caltech.edu/~dconlon/Cycles-revisited.pdf)
- [Weil bound for Kloosterman sums](https://www.csun.edu/~sungjin/WeilBound-CharacterTwistedSum.pdf)
- [Ball, The number of directions determined by a function over a finite field](https://web.mat.upc.edu/simeon.michael.ball/hassedirection.pdf)
- [Zorin-Kranich, A nilpotent IP polynomial multiple recurrence theorem](https://arxiv.org/abs/1206.0287)
- [Polymath, A new proof of the density Hales–Jewett theorem](https://annals.math.princeton.edu/2012/175-3/p06)

## 5　复现实验

下列脚本根据对话重建。使用 Python 3.8 或更高版本，开启断言。奇特征遍历列出素域的合法 $m,d,k,t$，每组固定随机种子抽取起点。特征二核对两个截面之间的交点恒等式。以下为本次实际运行输出。

```text
5 160 odd transfer OK
7 1008 odd transfer OK
11 8800 odd transfer OK
13 18720 odd transfer OK
17 60928 odd transfer OK
19 98496 odd transfer OK
4 36 even intersection OK
8 392 even intersection OK
16 3600 even intersection OK
```

```python
"""Check coordinate identities only. Run with Python 3.8+ without -O."""
from itertools import product
from random import Random
rng = Random(28)
if not __debug__: raise RuntimeError("Enable assertions")
for p in [5,7,11,13,17,19]:
    H = pow(2,-1,p)
    count = 0
    for m,d,k,t in product(range(p),range(1,p),range(1,p),range(1,p)):
        if (k*k-4*d*d)%p == 0: continue
        u,y,z,w = [rng.randrange(p) for _ in range(4)]
        v,n = u+t,m+k
        Y,Z = y+t*H*m,z+t*H*(m*m-d*d)
        W = w+t*Y-t*(u+v)*H*H*(m+n)+t*t*d*d*pow(k,-1,p)
        for e in (-d,d):
            a,b = m+e,n+e
            l = t*(H+e*pow(k,-1,p))
            B = y-u*a
            C = B-k*(u+l)
            assert all(j%p==0 for j in [
                y+l*a+(t-l)*b-Y-t*H*n,
                z+l*a*a+(t-l)*b*b-Z-t*H*(n*n-d*d),
                w+l*B+(t-l)*C-W])
            assert l%p and (t-l)%p
        count += 1
    print(p, count, 'odd transfer OK')
for q,P in [(4,7),(8,11),(16,19)]:
    def mul(x,y):
        r=0
        while y:
            if y&1: r^=x
            y>>=1
            x<<=1
            if x>=q: x^=P
        return r
    count=0
    for k,x in product(range(1,q),repeat=2):
        h=mul(k,x)
        for a in range(q):
            assert mul(a,x)==h^mul(a^k,x)
            assert mul(mul(a,a),x)==mul(k,h)^mul(mul(a^k,a^k),x)
            assert mul(h,x)==mul(k,mul(x,x))
            count+=1
    print(q, count, 'even intersection OK')
```
