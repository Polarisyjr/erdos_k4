# Conlon 四边形问题 · Route A v2
## 斜率为 mb 的宿主上的任意删线

2026-12-15 · 独立研究草稿，接续 v1。未做独立同行核查与完整查重。以下处理特定代数直线族，不解决 Conlon 的一般猜想。

### 1. 命题与适用范围

在任意有限域 $K=\mathbb F_q$ 定义
$$L_{m,b,z_0,w_0}(x)=(x,b+mx,z_0+m^2x,w_0+mbx).$$
四个参数各自遍历 $K$。若其任意子集 $E$ 不含四条不同直线首尾相交且四个交点互异的四边形，则候选结论为
$$|E|=O(q^{31/8}).$$
隐常数与特征无关。保留全部 $q^4$ 个点时，关联边数为 $O(q^{39/8})$。这是新宿主上的界，未改进 v1 的数值指数。

**几何区别。** 以齐次点 $(1,0,b,z_0,w_0)$ 与无穷远点 $(0,1,m,m^2,mb)$ 作外积，十个 Plücker 坐标为
$$1,m,m^2,mb,-b,-z_0,-w_0,bm^2-mz_0,b^2m-mw_0,z_0mb-w_0m^2.$$
当 $q>2$ 它们线性无关。逐项比较后面三个多项式的特有单项式，再看前七项即可，因每个变量次数都小于 $q$。v1 的第四个坐标为 $b$，与第五个相加为零。可逆射影变换在外积空间诱导可逆线性变换，故两个完整宿主不射影等价。此论证不排除抽象关联图同构。

### 2. 按比值配对

丢弃 $m=0$ 的至多 $q^3$ 条线，剩余密度记作 $\delta=|E'|/((q-1)q^3)$。在 $x=u$ 上用 $f_u(m,y,z,w)$ 标记通过 $(u,y,z,w)$ 的斜率 $m$ 直线，截距为 $b=y-um$。取 $r\in R=K^*\setminus\{1,-1\}$，
$$F_{u,r}=f_u(m,y,z,w)f_u(rm,y,z,w),\qquad \rho_{u,r}=\mathbb E_{m\ne0,y,z,w} F_{u,r}.$$
令 $\rho=\mathbb E_{u,r}\rho_{u,r}$。若先允许全部非零比值，则两个斜率独立均匀，Jensen 给出平均至少 $\delta^2$。扣除最多两个比值后 $\rho\ge\delta^2-O(\delta/q)$。下文只需 $q$ 足够大。

### 3. 四边形传递

固定 $u\ne v$，令 $t=v-u$。取 $m,n\ne0$，要求 $m,rm,n,rn$ 四者互异且 $n\ne-m$。每行每列排除至多四个值。置
$$L=\frac{(1+r)mn}{m+n},\qquad Z=rmn,\qquad K_0=\frac{n(L-m)(n-L)}{n-m}.$$
从 $(u,y,z,w)$ 走两条折线。分别取 $(a,b)=(m,n),(rm,rn)$，本节 $b$ 临时表示第二段斜率。第一段横向增量为 $l=t(b-L)/(b-a)$，第二段为 $t-l$。因此两段加权斜率为 $L$，二次斜率的加权值为 $(a+b)L-ab=Z$。第一段截距 $B=y-ua$，第二段截距 $B-(b-a)(u+l)$。第四坐标的增量为
$$laB+(t-l)b[B-(b-a)(u+l)]
=tLy-utZ-t^2\frac{b(L-a)(b-L)}{b-a}.$$
两组最后的分式相同，因为 $(L-m)(n-L)=(L-rm)(rn-L)$。终点因而为
$$(v,y+tL,z+tZ,w+tLy-utZ-t^2K_0).$$
由禁值可知 $L$ 不等于四个斜率中的任何一个。两次 $l$ 之差非零，因为 $L(1-1/r)\ne0$。四个交点的第一坐标两两不同，故只要两端的相交对均被选中就产生禁形。

### 4. 交换群与谱块

在 $K^3$ 定义交换群运算
$$(y,z,w)\oplus(h,j,c)=(y+h,z+j,w+c+yh).$$
结合律由双线性直接验证。上式传递恰为平移 $g_{mn}=(tL,tZ,-utZ-t^2K_0)$。以 $(m,P)$ 和 $(n,P\oplus g_{mn})$ 连边。两侧各有 $(q-1)q^3$ 个顶点，度为 $q-O(1)$。群上 Fourier 分解将邻接算子分成矩阵
$$M_\chi(m,n)=1_{\rm allowed}\chi(g_{mn}).$$
平凡块为全一矩阵减去每行每列至多四项，常数正交补上的范数至多 4。下面证明其他块范数为 $O(q^{3/4})$。使用 $M_\chi M_\chi^*$ 的行和界即可。对角和每行至多一个额外例外用 $O(q)$，其他元素需 $O(\sqrt q)$。求和中删去有界个点总计只改变 $O(1)$。

### 5. 奇特征

坐标 $w-y^2/2$ 消去群运算中的交叉项。用固定非平凡加性特征 $\psi$，相位为
$$A t L+(B t-Cut)Z-Ct^2(K_0+L^2/2).$$
考察两行 $m,m'$ 之差作为 $n$ 的有理函数。若 $C\ne0$ 且 $m'\ne\pm m$，在 $n=m$ 有简单极点，因为此处 $L=(1+r)m/2\ne m$，另一行正则。若 $C=0,A\ne0$，在 $n=-m$ 有简单极点。若仅 $B\ne0$，差为非零一次式。前两种由有理函数加性特征和 Weil 界得 $O(\sqrt q)$，简单极点排除 Artin–Schreier 退化，次数绝对有界。后一种用正交性。故谱块范数如上。

### 6. 特征二

令 $\psi(x)=(-1)^{\operatorname{Tr}(x)}$。任一群特征写为
$$\chi(y,z,w)=\beta(y)\psi(Bz+Cw),\qquad
\beta(x+y)=\beta(x)\beta(y)\psi(Cxy).$$
这是把特征分别限制到三个坐标后的乘法关系。若 $C=0$，$\beta$ 是普通加性特征，沿用上一节。否则取 $s^2=C$，令 $b_0(x)=\beta(x/s)$，则 $b_0(x)^2=\psi(x)$。函数 $b_0(x^2)/b_0(x)$ 为加性特征，因为 $\operatorname{Tr}((xy)^2)=\operatorname{Tr}(xy)$。所以存在 $a\in K$ 使
$$b_0(x^2+x)=\psi(x^3+ax).$$

对不同的 $m,m'$，两行内积忽略有界个禁值后形如
$$\sum_n b_0(f(n))\psi(H(n)),\qquad f=st(L_m+L_{m'}).$$
这里 $L_m=L(m,n)$，$H$ 是次数有界的有理函数。明确地写 $h_i=stL_i$，$J_i=BtZ_i+C(-utZ_i-t^2K_{0,i})$，则 $H=J_m+J_{m'}+h_mh_{m'}+h_{m'}$，由共轭和乘法公式得到。$f$ 在 $m,m'$ 各有一个简单极点。

选 $\theta$ 满足绝对迹为 1。对 $e=0,\theta$ 分别取曲线 $X_e:x^2+x=f(n)+e$。每个允许的 $n$ 在两条曲线上合计恰有两个有理提升。在 $X_e$ 上有
$$b_0(f(n))=b_0(e)\psi(x^3+ax+e(x^2+x)).$$
故原和等于两条曲线上相位 $J=H(n)+x^3+ax+e(x^2+x)$ 的特征和各乘 $b_0(e)/2$ 后相加。

**非退化性。** $X_e$ 几何不可约，由简单极点保证。设在代数闭包上的函数域中有 $J=g^2+g$，常数也可吸收。用对合 $\tau:x\mapsto x+1$，得到
$$(\tau g+g)^2+(\tau g+g)=x^2+x+1+a.$$
所以 $\tau g+g=x+c$，其中 $c^2+c=1+a$。左侧被对合固定而右侧不被固定，矛盾。故二次覆盖 $Y_e:h^2+h=J$ 也几何不可约。

取光滑射影模型。两个曲线的亏格均绝对有界。例如第一层由两个简单极点得亏格 1。第二层的极点除子次数有界，局部消去偶极阶项只降低极阶，由 Artin–Schreier 亏格公式得一致界。去掉极点和禁值仅损失有界个点。每个有效基点上第二层有 $1+\psi(J)$ 个有理提升。对两层用 Hasse–Weil 点数界并相减，得曲线上特征和为 $O(\sqrt q)$。特征二的谱估计亦成立。

### 7. 合并

固定 $u\ne v,r$，两侧选中集之间无边。常数成分与正交补分离给出
$$(q-O(1))\rho_{u,r}\rho_{v,r}\le O(q^{3/4})\sqrt{\rho_{u,r}\rho_{v,r}}.$$
用算术几何平均再平均得 $\mathbb E_{u\ne v,r}\rho_{u,r}\rho_{v,r}\le O(q^{-1/4})\rho$。允许 $u=v$ 后用 Jensen，再扣除至多 $O(\rho/q)$，左侧至少 $\rho^2-O(\rho/q)$。故 $\rho=O(q^{-1/4})$，$\delta=O(q^{-1/8})$。补回 $m=0$ 即得主张。

### 8. 合并 v1 与 v2 的推论

考虑方向 $(1,m,m^2,(\alpha m+\beta)b+h(m))$，其中 $\deg h\le2$，固定参数，允许任意删线。用 $w\mapsto w-h_0x-h_1y-h_2z$ 去掉 $h$。若 $\alpha\ne0$，置 $c=\beta/\alpha$，同时做 $y'=y+cx,z'=z+2cy+c^2x,w'=w/\alpha$，得到 v2，斜率 $m'=m+c$，截距未变。若 $\alpha=0,\beta\ne0$，缩放第四坐标后用 v1。若两者都为零，固定 $w$ 后，在每个切片只有 $q^3$ 条宿主线及 $q^3$ 个点，偶环极值界给出线数 $O(q^{11/4})$，合计 $O(q^{15/4})$。因此全族统一上界为 $O(q^{31/8})$。

### 9. 核查范围与下一步

附带 Python 代码检查传递公式和特征二的二次相位恒等式。枚举合法斜率三元组，每组随机固定一个起点与非零切片差，种子固定。未验证一般谱界、未做形式化证明。小域 q=4,5 无合法斜率三元组。请优先独立核查第 6 节的覆盖论证及第 3 节禁值。

一般四维线还允许独立的第三、第四坐标斜率。未证明任意稠密候选都集中在上述族中。若能用 $o(q^{1/8})$ 个这样的宿主或射影像覆盖除 $o(q^4)$ 条外的候选线，则求和足够，但现无此覆盖定理。

参考资料

- [Conlon, Extremal numbers of cycles revisited, Conjecture 1](https://www.its.caltech.edu/~dconlon/Cycles-revisited.pdf)
- [Cochrane & Pinner, Using Stepanov’s method for exponential sums involving rational functions](https://www.sciencedirect.com/science/article/pii/S0022314X05000983)
- [Artin–Schreier 亏格公式与 Hasse–Weil 界，第 5 章](https://www.diva-portal.org/smash/get/diva2:321905/FULLTEXT01.pdf)
- [Bondy–Simonovits 偶环极值定理讲义](https://www.math.uni-hamburg.de/home/schacht/lnotes/handouts/Bondy-Simonovits.pdf)

运行记录

```text
q 5 transfer triples 0
q 7 transfer triples 48
q 11 transfer triples 480
q 17 transfer triples 2688
q 4 transfer triples 0
  quadratic phase identity OK, a = 0
q 8 transfer triples 168
  quadratic phase identity OK, a = 3
q 16 transfer triples 2520
  quadratic phase identity OK, a = 1
q 32 transfer triples 26040
  quadratic phase identity OK, a = 10
q 64 transfer triples 234360
  quadratic phase identity OK, a = 3
```
