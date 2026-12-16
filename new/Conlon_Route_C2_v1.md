# C2 v1　从二次扩域升到三次扩域的两个障碍

2026-12-15。研究草稿，未经独立审稿或新颖性核查。目标是在 $K^4$ 中构造 $\Omega(q^4)$ 条无四边形直线，$K=\mathbb F_q$。本文排除两种具体方案，没有解决一般 [Conlon 猜想](https://www.its.caltech.edu/~dconlon/Cycles-revisited.pdf)。

## 1　统一模型及闭合判据

令 $E=\mathbb F_{q^3}$，把 $K\times E$ 当作四维 $K$ 空间。取不同的 $\alpha_a\in E\setminus K$，$a\in K$，候选线为
$$L_{a,m}=\{(t,m(t+\alpha_a)):t\in K\},\quad m\in E^\times.$$
每层内部两两不交。共有 $q(q^3-1)$ 条不同直线，因为斜率和截距确定 $(m,\alpha_a)$。允许任意删线。选取循环下标 $i=1,\ldots,4$ 的标号 $a_i$ 和交点时刻 $t_i$，则
$$m_{i+1}=m_i\frac{t_i+\alpha_{a_i}}{t_i+\alpha_{a_{i+1}}},\qquad
\prod_i(t_i+\alpha_{a_i})=\prod_i(t_i+\alpha_{a_{i+1}}).$$
等式保证沿循环回到原斜率。还需检查四线均被保留、互异，且相邻时刻不同，此时四个交点自动不同（若对顶点重合，两条不同直线会共享两个点）。

## 2　直接平移方案至多留下 $3(q^3-1)$ 条线

取 $\alpha_a=\theta+a$，其中 $\theta\in E\setminus K$。对每个 $c\in E^\times$，考察
$$\mathcal G_c=\{L_{a,c(\theta-a)}:a\in K\}.$$
这些组正好划分全族。组内 $a,b$ 两线在 $t=-a-b$ 相交，因为
$$(\theta-a)(t+\theta+a)=\theta(t+\theta)-at-a^2.$$
任选四个不同标号，按任意循环次序连接，相邻时刻必不同。没有三线共点，故每组至多保留三条。这与任何筛选策略无关。

更一般地，对任何 $h\in K$，$m=c(\theta+h-a)$ 同样给出划分，交点时刻为 $h-a-b$。所有这些组都落在仿射平面内。把参数 $a$ 换为任意置换也没有帮助。

## 3　改变平移方向

取 $q=4^r$，$r\ge1$。选 $K^\times$ 中非立方元 $C$，令 $\gamma^3=C$。因 $3\mid q-1$，非立方元存在，且三次多项式无根即不可约。取
$$\alpha_a=\gamma^2+a\gamma.$$
改用 $t=0$ 的值 $x=m\alpha_a$ 参数化，记选中集 $S\subset K\times E^\times$。在时刻 $u\in K^\times$，点值为 $x z_a$，其中 $z_a=1+u/\alpha_a$，随 $a$ 单射。

**本方案没有第 2 节的四条共面线。** 在非竖直仿射平面中直线可写为 $y=(v+r)t+w+s$，这里已将第二坐标除以该平面中竖直方向的一个非零生成元，$r,s\in K$，$v,w\in E$ 固定。因截距等于斜率乘 $\alpha_a$，有 $(v+r)(\gamma^2+a\gamma)=w+s$。写 $v=v_0+v_1\gamma+v_2\gamma^2$，$w$ 同理。比较 $\gamma^2,\gamma$ 系数得
$$v_0+r+a v_1=w_2,\qquad C v_2+a(v_0+r)=w_1.$$
所以若有三条线，必有三个不同标号，进而 $v_1=w_2=0$，$w_1=Cv_2$，所有斜率均为 $v_2\gamma^2$。即三条以上共面线必平行，不能产生平面四边形。第一坐标恒定的平面不含候选线。

## 4　两时刻的四边形

固定 $u\ne0$，定义
$$\sigma_u(a)=\frac{Ca+u^2}{ua+C}.$$
略去极点 $a=C/u$。矩阵行列式 $C^2+u^3\ne0$，因为 $C^2$ 非立方。该分式变换是对合。设 $b=\sigma_u(a)$，恰有
$$u^2+abu+C(a+b)=0.$$
对所有这样的配对，$z_a z_b$ 为同一非零值。验证时令 $s=a+b$，则
$$z_a z_b=1+\frac{us\gamma+u^2}{C\gamma+Cs+ab\gamma^2}.$$
将 $ab=u+Cs/u$ 代入，上式分数恒为 $u^2/(C\gamma+u\gamma^2)$，用 $\gamma^3=C$ 交叉相乘即得。

对任意 $A\subset K$ 及 $X\subset E^\times$，假设 $A\times X\subset S$。令 $B_u=\{a\in A:\sigma_u(a)\in A\}$，排除极点。若 $|B_u||X|>q^3-1$，映射 $(a,x)\mapsto xz_a$ 有碰撞 $xz_a=x'z_b$，其中 $a\ne b$，$x\ne x'$。由乘积恒等式，
$$xz_{\sigma_u(b)}=x'z_{\sigma_u(a)}.$$
唯一需排除的是 $b=\sigma_u(a)$，此时两次碰撞相同。因此必须修正简单的抽屉阈值。每个像若有三个不同原像，固定其中一个后可选另一个避开该例外。于是无四边形必有
$$|B_u||X|\le 2(q^3-1). \tag{1}$$
否则在时刻 0 有不同点 $x,x'$，在时刻 $u$ 有两个不同公共邻点，构成四边形。四条线对应 $(a,x),(\sigma_u(b),x),(b,x'),(\sigma_u(a),x')$。

## 5　多少标号可以同时避开对合

令 $h=|A|$，$A'=A\setminus\{0\}$，$s=|A'|$。对 $a\ne b$ 均在 $A'$，方程 $u^2+abu+C(a+b)=0$ 有非零根数
$$1+(-1)^{\operatorname{Tr}(C(a+b)/(ab)^2)}.$$
这里 $\operatorname{Tr}:K\to\mathbb F_2$ 是绝对迹。除以 $(ab)^2$ 后用 $v^2+v$ 的像等于迹零子空间，因该映射核有两个元素且迹映射为非零线性泛函。根不可能落在极点，因为分式矩阵可逆。

置 $r=1/a,t=1/b$。指数为
$$\operatorname{Tr}(C(rt^2+r^2t))=\operatorname{Tr}((Cr^2+(Cr)^{q/2})t).$$
映射 $r\mapsto Cr^2+(Cr)^{q/2}$ 为加性双射。若有非零核元，平方得 $C^2r^4=Cr$，即 $r^3=1/C$，矛盾。故相应 $q\times q$ 符号矩阵的行两两正交，算子范数为 $\sqrt q$。在逆元集合上的子矩阵元素和绝对值至多 $\sqrt q\,s$。扣除对角项得
$$\sum_{u\ne0}|B_u|\ge s^2-(\sqrt q+2)s.$$
若 $h\ge 8\sqrt q$，则某 $u$ 满足 $|B_u|\gg h^2/q$，代回 (1)。较小的 $h$ 用 $|X|\le q^3$ 即可。综上，
$$\boxed{|A|^2|X|\ll q^4.}$$
特别地，若 $S=A\times X$，则 $|S|\ll q^{7/2}$。一般 $S$ 只得到内部矩形的限制，不能据此直接控制总大小。

## 6　排除按层变化的范数区间

以生成元 $g$ 定义 $j(x)=\log_g\mathrm N_{E/K}(x)\in\mathbb Z/(q-1)$。每个值恰有 $q^2+q+1$ 个原像。假设每层保留的全部参数由一个循环区间给出，即
$$S=\{(a,x):j(x)\in I_a\}.$$
这也包括对原斜率 $m$ 的同类筛选，因为 $j(x)=j(m)+j(\alpha_a)$。

令 $\delta=|S|/[q(q^3-1)]$。记 $Q=q-1$。若 $\delta Q<8$，则 $|S|=O(q^3)$。否则称长度至少 $\delta Q/2$ 的区间为长区间。所有长区间的长度之和至少为 $\delta qQ/2$，因为短区间总长至多 $\delta qQ/2$。取长度 $l=\lfloor\delta Q/4\rfloor$ 的均匀随机循环区间 $J$，每个长区间 $I_a$ 以至少 $|I_a|/(2Q)$ 的概率包含它。故某个 $J$ 被至少 $\delta q/4$ 个区间包含。以这些层为 $A$，以 $J$ 的完整范数原像为 $X$，有 $|X|\gg\delta q^3$。代入第 5 节得到 $\delta^3 q^5\ll q^4$，即
$$\boxed{|S|\ll q^{11/3}.}$$
每层为至多 $k$ 个区间的并时，分成 $k$ 个子族，得 $O(k q^{11/3})$。该证明需要保留区间的完整原像，不能把进一步任意删线后的无四边形性质传回较大的区间族。

## 7　适用范围

第 2 节对所有素数幂有效。第 3 至 6 节只针对 $q=4^r$ 和指定横向平移。新模型的两时刻限制没有排除斜率与层标号任意耦合的稠密子集，也未构造出这种子集。验证脚本只用于小域代数核验，渐近上界由正文推导。
