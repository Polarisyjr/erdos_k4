# 特征二二次锥上两行间的立方曲线计数

2026-12-16 · 独立候选证明。处理[任意偏移稿 §6–7](conlon_tangent_dense.md)插值后出现的函数族，并允许系数逐行任意变化。这里无需每方向保留率下界。

## 1. 命题

设 $K=\mathbb F_q$，$q$ 为 2 的幂，写四维坐标为 $(X,Y,Z,T)$。对 $a\in K$ 定义
$$
v_a=(1,a,a^2),\qquad f_a(X,Y,Z)=Z+a^2X .
$$
取两个任意函数 $U,V:K\to K$ 和一个常数 $C\in K$。考虑满足如下条件的直线
$$
\operatorname{dir}L=[1:a:a^2:b],\qquad
f_a|_L=k,\qquad b=U(a)+V(a)\sqrt{k}+Ck. \tag{1}
$$
平方根是 $K$ 中唯一的平方根。同一个方向可对应不同 $k$。则任意无四边形子族的线数
$$
\boxed{M\ll q^{15/4}.}
$$
若 $V\equiv0$，下文还给出 $M\ll q^{7/2}$。换元 $k=t^2$ 后，这包含所有总次数不超过 2 的 $b=P(a,t)$，亦允许 $U,V$ 无次数限制。

## 2. 两行分解

相同行 $a$ 的线两两不交，因为交点确定 $k$，继而确定 $b$ 和整条线。分别处理 $V=0$ 的行和 $V\ne0$ 的行，对各自的子族重新应用点度下界。固定其中不同行 $a,c$。前三坐标分成 $q$ 个平面
$$
P+u v_a+r v_c.
$$
投影相交的两线必在同一平面中。记 $h=a+c\ne0$，则
$$
f_a=f_a(P)+h^2r,\qquad f_c=f_c(P)+h^2u.
$$
故两行的末坐标斜率分别为
$$
A+\lambda\sqrt r+Ch^2r,\qquad A'+\mu\sqrt u+Ch^2u,
\qquad \lambda=hV(a),\quad\mu=hV(c).
$$
在该平面上方作点双射 $T'=T+Au+A'r+Ch^2ur$，保持相交关系。两行变为
$$
T'=d+\lambda\sqrt r\,u\quad(r,d\text{ 固定}),\qquad
T'=e+\mu\sqrt u\,r\quad(u,e\text{ 固定}).
$$
若 $\lambda=\mu=0$，每个高度两侧为完全二部图，四环一定产生四个不同的格点。因此每个高度至多 $q$ 个相交对，每平面至多 $q^2$ 个。以下设二者都非零。

令 $R=\sqrt r,\ S=\sqrt u$，则相交等价于
$$
d+e=\lambda RS^2+\mu SR^2.
$$
给两侧分别重新标记为 $K^2$ 的元素
$$
x=(\mu R,\lambda\mu d+(\mu R)^3),\quad
y=(\lambda S,\lambda\mu e+(\lambda S)^3).
$$
各自都是双射。展开立方可知邻接等价于
$$
x+y\in\Gamma=\{(z,z^3):z\in K\}.
$$
这张二部图中任意普通四环都给出原禁形。事实上同侧有相同第一坐标的不同顶点不能有公共邻居，故四个交点在 $(u,r)$ 中组成非退化矩形。

## 3. 无四环诱导子图至多有 $O(q^{5/2})$ 条边

设实际保留的两侧标签集为 $A,B\subset K^2$。对每个 $s\in\Gamma$，置 $D_s=A\cap(B+s)$。若 $x,x+s+t\in D_s$，其中 $t\in\Gamma$ 且 $t\ne s$，则两侧
$$
\{x,x+s+t\},\qquad\{x+s,x+t\}
$$
组成四环。因此 $D_s$ 在差集 $s+\Gamma$ 的加法图中只含自环。这里用到了特征二。

该图在常数函数上的特征值为 $q$，其余特征值绝对值至多 $2\sqrt q$。直接证明如下。加法特征标 $\psi(x)=(-1)^{\operatorname{Tr}_{K/\mathbb F_2}x}$，平移 $s$ 只改变符号。需要估计
$$
S(\alpha,\beta)=\sum_z\psi(\alpha z+\beta z^3).
$$
当 $\beta=0,\alpha\ne0$ 时和为零。若 $\beta\ne0$，平方后以两变量之和 $w$ 分组，内和为
$$
\sum_z\psi(\beta w z^2+\beta w^2 z).
$$
由 $\operatorname{Tr}(a z^2)=\operatorname{Tr}(\sqrt a\,z)$，仅 $\sqrt{\beta w}=\beta w^2$ 时非零，即 $w=0$ 或 $w^3=1/\beta$，至多四种。故 $|S|^2\le 4q$。

将 $1_{D_s}$ 分为常数与均值零部分，记 $n_s=|D_s|$，得
$$
n_s=\sum_{x\in D_s,t\in\Gamma}1_{D_s}(x+s+t)
\ge n_s^2/q-2\sqrt q\,n_s .
$$
于是 $n_s\le q+2q^{3/2}$，相交对总数恰为 $\sum_s n_s\le q^2+2q^{5/2}$。

## 4. 回到四维

每个子族有不到 $q^2$ 对行，每对行有 $q$ 个投影平面。故非零行子族 $I=O(q^{11/2})$，零行子族 $I=O(q^5)$。各自代入
$$
M^2/q^2-qM\le 2I
$$
即得 §1。整个论证未假定不同偏移对应不同斜率，也未使用 v10。若有 $q^{o(1)}$ 个这样的宿主，其并中仍至多取 $q^{15/4+o(1)}$ 条线。

**边界。** 非二次的任意部分函数 $b=b(a,t)$ 未被覆盖。同一行的 $t^2$ 系数若随行变化，§2 的点双射通常无法同时消去两项。一般小保留率下也未证明该偏移必须落在 (1) 上。

[小域核查](../experiments/verify_cone_rows.py)验证直接坐标、立方标签、四环和谱估计。
