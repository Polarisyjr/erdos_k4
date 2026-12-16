# Route A v4 · 差集、部分拉丁方与矩形障碍

2026-12-15。接续 v3 的研究草稿。未独立审稿或查重。一般 Conlon 猜想仍未解决。以下反例针对弱化的计数条件，不是 Conlon 猜想的反例。

## 1　无需宿主假设的差集界

设 $K=\mathbb F_q$，$P=(a,b,c,d,f,e)$ 表示直线
$$(x,ax+b,cx+d,fx+e).$$
写 $E_tP=(at+b,ct+d,ft+e)$，$R_t=\ker E_t$。取 $S\subseteq K^6$，$M=|S|$，不预设拉丁方条件。假设无四边形。记
$$B_h=\{P\in S:P+h\in S\},\quad r(h)=|B_h|,\qquad \mathcal E(S)=\sum_h r(h)^2.$$

**引理 1（投影单射）。** 若 $0\ne h\in R_t$，则对每个 $u\ne t$，$E_u$ 在 $B_h$ 上单射。否则取 $P\ne Q$ 同像，则 $P,P+h,Q+h,Q$ 在时间 $t,u,t,u$ 相交。因 $R_t\cap R_u=0$，四条线不同。两个时刻各自的两个交点也不同，否则相关的线在两个时刻重合。故 $r(h)\le q^3$。更精确地，$B_h$ 的任意两个不同元素之差均不属于 $\bigcup_{u\ne t}R_u$。

**引理 2（能量传递）。** 对任意 $S$，固定 $t$，对每个 $B_h$ 投影到 $K^3$ 后用 Cauchy–Schwarz，
$$\mathcal E(S)\le q^3\sum_h\sum_y |B_h\cap E_t^{-1}(y)|^2
=q^3\sum_{k\in R_t}r(k)^2.$$
等号来自交换平行四边形的两条边。固定 $k=Q-P$，独立选 $P,P+h\in B_k$，唯一确定 $h$。保留 $k=0$ 项。

写 $I$ 为相交线对数。因非零差只属于至多一个 $R_t$，$\sum_t\sum_{k\in R_t\setminus\{0\}}r(k)=2I$。平均引理 2 并用引理 1 得
$$\mathcal E(S)\le q^3 M^2+2q^5 I.$$
v3 第 2 节的折线计数给出 $[2(q-1)^2-6(q-2)]I\le q^4(q^4-1)$。回顾其证明，非退化两段折线总数为 $2(q-1)^2 I$，重复有序端点产生的无序碰撞数为 $6(q-2)T$，其中仿射三角形数 $T\le I$。一对重复路径若没有共用首线或末线就产生四边形，共用线时对应三角形。平面中无四边形的线除至多一条外射影共点，故逐平面计得 $T\le I$。这里对所有线均非竖直的情形直接适用。

因此 $q\ge16$ 时 $I\le q^6$ 且 $M\le2q^4$。由差值重数 Cauchy–Schwarz，
$$\boxed{\mathcal E(S)\le6q^{11},\qquad |S-S|\ge M^4/(6q^{11}).}$$
特别地，$M\ge\delta q^4$ 迫使差集至少有 $\delta^4 q^5/6$ 个元素。若 $|S-S|\le q^{5-\eta}$，则 $M\le6^{1/4}q^{4-\eta/4}$。若 $|S-S|\le L M$，则 $M\le(6L)^{1/3}q^{11/3}$。一般无四边形族可以取随机第一坐标，丢弃至多 $1/q$ 比例的竖直线后应用，差集始终指所选坐标下的参数差集。

**加法陪集的直接加强。** 若 $S\subset x+H$，$H$ 为加法子群，$k=|H\cap R_t|$。投影至多有 $|H|/k$ 个像，故 $M^2 k/|H|\le M+(k-1)q^3$，从而 $M\le\sqrt{|H|q^3}$（$M\le q^3$ 时亦由 $M\le|H|$ 得到）。大小 $q^4$ 的加法陪集内至多有 $q^{7/2}$ 条。

## 2　为何只靠重数上界不够

以下构造对任意 $q\ge5$ 成立。取
$$P(a,b,d,e)=(a,b,ab+de,d,b,e).$$
限制 $b\ne0,d\ne0,a+b+d-e+1\ne0$。所得集合 $S_0$ 有 $q(q-1)^3$ 个条目。将后三个空间坐标换到基
$$(1,0,0),\ (0,0,1),\ (1,-1,1).$$
即将旧坐标 $(y,z,w)$ 送到 $(y+z,w+z,-z)$，同时作用于斜率与截距。保持所有相交关系及加法重数。

**部分拉丁性。** 删除新第一坐标若两像相同，旧坐标只有 $y$ 可能变，且 $w$ 的斜率固定了 $b$，由 $b\ne0$ 知 $a$ 唯一。删除第二坐标同理由 $d\ne0$ 得 $e$ 唯一。删除第三坐标时斜率和截距之差分别沿第三个基向量。因 $w$ 的斜率等于 $y$ 的截距，两倍数必须相同，记为 $s$。则 $(a,b,d,e)$ 的差为 $(s,s,-s,s)$。计算 $ab+de$ 的增量为 $s(a+b+d-e)$，同时应等于 $-s$。由第三个限制，$s=0$。最初试算遗漏这里的 $+1$，小域发现冲突后已修正。

**重数与能量。** 对任一非零参数差，若四个自由变量的差均为零就没有解；否则 $ab+de$ 的差为非恒定仿射函数，故任意非零差重数至多 $q^3$，比仅要求各 $R_t$ 上的数值界更强。所有差都满足 $f=b$，故 $|S_0-S_0|\le q^5$。由 Cauchy–Schwarz 和重数界，
$$|S_0-S_0|=(1+o(1))q^5,\quad \mathcal E(S_0)=(1+o(1))q^{11}.$$
因而部分拉丁性、能量量级和非零差重数上界三者合起来仍不能排除密度趋于 1 的集合。

**明确的四边形。** 令 $b=1,e=-1$，在 $(a,d)$ 平面依次取 $(a,2),(a+1,2),(a+1,1),(a,1)$。选 $a$ 避开第三个限制所排除的至多三个值。奇特征时这四条线在 $0,1,0,1$ 相交。特征二时 $2=0$，所以须改用 $d=D,D-1$，其中 $D\notin\{0,1\}$，其余论证相同。由此引理 1 的完整单射性确实失败。

## 3　对上述反例及非多项式推广的排除

更一般地，在每组固定 $b,e$ 中考虑全部
$$(x,ax+b, [H_{b,e}(a)+G_{b,e}(d)]x+d, J(b,e)x+e),$$
允许任意函数和任意删线。设 $r_{b,e}$ 为 $G_{b,e}$ 最大原像大小。给定 $b,e$，用 $a$ 作行、$d$ 作列。若两行共享 $d,D$ 两列且 $G(d)\ne G(D)$，则四条线依次在
$$0,\quad u=(D-d)/(G(d)-G(D)),\quad 0,\quad u$$
相交，且 $u\ne0$。故每对不同 $G$ 值的列在至多一行同时出现。行长 $s_a$ 时，该行不同值的有序列对至少有 $s_a(s_a-r_{b,e})$ 个。写 $m_{b,e}=\sum_a s_a$，得
$$m_{b,e}^2/q-r_{b,e}m_{b,e}\le q(q-1).$$
于是
$$|S|\le q^{7/2}+q\sum_{b,e}r_{b,e}.$$
特别地，$H_{b,e}(a)=ab,G_{b,e}(d)=de,J(b,e)=b$ 时，只有 $e=0$ 可取 $r_{b,e}=q$，其余均为 1。即使不作第 2 节的三项删减，任意无四边形子集都只有 $O(q^{7/2})$ 条。这个结果对任意特征成立。

## 4　尚未闭合的关键步骤

数值界 $|B_h|\le q^3$ 丢失了同时对所有其他时刻单射的要求。后续可研究多个 $B_h$ 共用同一条线时的相容性。即便排除所有上述交替时间矩形，也还要处理四个时间不同的配置。第 3 节的分离形式不是对任意部分拉丁方的结构定理。一般 $S$ 的差集可以接近 $q^6$，目前没有导出一般的 $o(q^4)$。

## 5　核验记录

脚本 verify_conlon_v4.py 检查素域的显式反例、两个小域的完整差值表、贪心无四边形样本上的逐时刻单射性和可分离函数的矩形恒等式。未计算扩域实验。输出如下。

```text
q 5 Latin size 320 explicit C4 a 2
  differences 3109 energy 3652800 max nonzero mult 80
q 7 Latin size 1512 explicit C4 a 0
  differences 16783 energy 318282048 max nonzero mult 252
q 11 Latin size 11000 explicit C4 a 0
q 13 Latin size 22464 explicit C4 a 0
q 17 Latin size 69632 explicit C4 a 0
q 3 C4-free sample 45 slice injectivity OK
q 5 C4-free sample 45 slice injectivity OK
q 7 C4-free sample 45 slice injectivity OK
q 3 separable rectangles 73
q 5 separable rectangles 79
q 7 separable rectangles 89
q 11 separable rectangles 89
q 13 separable rectangles 95
```
