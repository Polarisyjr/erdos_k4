# 第四轮 · 特征二锥上加权次数至多四的任意删线

2026-12-16，候选证明。延续[四行计数](conlon_cone_quadratic.md)和[加性行稿 §7](conlon_a2_round3.md)。关键在 §4–6，将逐组删点后留下的方程用于一族特殊的重复变量解，再跨组计数。

## 1. 命题

设 $K=\mathbb F_q$，$q=2^n$。考虑四维直线
$$
(x,ax+u,a^2x+k,F(a,k)x+e),\qquad a,k,u,e\in K,
$$
其中
$$
F(a,k)=V k^2+(C_0+C_1a+Da^2)k+\sum_{i=0}^4 U_i a^i. \tag{1}
$$
系数允许随 $q$ 变化。则任何无直线四边形的子族满足
$$
\boxed{M=o(q^4).}
$$
除 $D\ne0,\ C_1=U_3=0$ 的情形外，下面给出 $O(q^{15/4})$。例外情形使用群移除引理，目前只取定性小 $o$。$k\mapsto F(a,k)$ 无需单射。称 (1) 为加权次数至多四，指 $a,k$ 的权重分别为 1 和 2。

## 2. 变换原点后的四行分组

把 $x$ 换为 $x+\lambda$，并平移首坐标。新截距是
$$
u'=u+\lambda a,\quad k'=k+\lambda a^2,\quad e'=e+\lambda F(a,k).
$$
两条不同行 $a,c$ 的线相交，必有 $t=u'_a+u'_c$ 且 $k'_a+ k'_c=t(a+c)$。故它们同属一组
$$
k=G(a)=\lambda a^2+ta+K_0.
$$
固定 $\lambda,t,K_0$，令 $f(a)=F(a,G(a))$。固定两侧 $u'=v,v+t$。当 $t\ne0$ 时两侧各以 $(a,e')$ 标记，两线相交恰好当 $a\ne c$ 且
$$
e'_a+e'_c=t\frac{f(a)+f(c)}{a+c}. \tag{2}
$$
同侧不同线不交，因为不同行在第二坐标相等时新首坐标必为零，第三坐标 $ta+K_0$ 不同。同行线若相交则三截距相同，故为同一条线。因此组内二部图的普通四环必为真正四边形。

若 $f(a)=L a^4+P a^2+Ba+Q$，则 (2) 的商为 $L(a+c)^3+P(a+c)+B$。当 $L\ne0$，把两侧高度除以 $tL$ 再各加 $Pa/L$，一侧另加 $B/L$，得到两标签和属于 $\{(z,z^3):z\ne0\}$ 的图。每对侧至多 $O(q^{5/2})$ 条边。具体地，固定一个非零曲线标签 $s$，令 $E_s$ 为能与右侧相加得 $s$ 的左侧点。$E_s$ 内不能有差 $s+s'$，其中 $s'\ne s$ 也是非零曲线标签，否则有四环。由[立方特征和证明 §3](conlon_cone_rows.md)，删去零后非平凡特征和至多 $2\sqrt q+1$，故
$$
|E_s|\ge (q-1)|E_s|^2/q^2-(2\sqrt q+1)|E_s|.
$$
对 $s$ 求和即得。当 $L=0$，把高度除以 $t$ 再消去线性项和常数项，按标签高度分为 $q$ 张完全二部图删同指标匹配，依[四行稿 §3](conlon_cone_quadratic.md)只有 $O(q^2)$ 条边。

## 3. 覆盖全部相交对或仅漏掉 $O(q^5)$ 对

$f$ 的四次、三次系数分别为
$$
L=V\lambda^2+D\lambda+U_4,\qquad J=Dt+C_1\lambda+U_3 .
$$

* 若 $D=0,C_1\ne0$，固定 $\lambda=U_3/C_1$，遍历 $t,K_0$。每个相交对都被覆盖。$t=0$ 时，每条线在每个其他行至多一个邻居，故损失至多 $q^5$。$D=C_1=0$ 时，直接用[加性行稿 §7.2](conlon_a2_round3.md)中固定 $C_a$ 的界，$V=0$ 时用[两行稿 §2](conlon_cone_rows.md)的零系数情形，均允许任意 $U(a)$。
* 若 $D\ne0$ 且 $(C_1,U_3)\ne(0,0)$，遍历 $\lambda,K_0$，取 $t=(C_1\lambda+U_3)/D$。给定相交对，求解
$$
(k_a+k_c)/(a+c)=\lambda(a+c)+t
$$
即唯一决定 $\lambda$，除非 $a+c=C_1/D$。每线在该例外行至多有 $q$ 个邻居，因为过每点在每行至多一线。还有至多一个 $\lambda$ 使 $t=0$，也只损失 $O(q^5)$ 对。

总共 $O(q^2)$ 组，每组至多 $q$ 对侧。无序相交对 $I=O(q^{11/2})$。由点度的 Cauchy 下界 $M^2/q^2-qM\le2I$ 即得 $M=O(q^{15/4})$。

## 4. 剩余情形的归一化与逐组移除

现设 $D\ne0,C_1=U_3=0$。取 $\lambda$ 使 $L\ne0$，充分大 $q$ 时总可做到。改原点后斜率为
$$
L a^4 +D a^2 k'+ V(k')^2+C_0k'+(U_2+C_0\lambda)a^2+U_1a+U_0 .
$$
先用末坐标减去前三坐标的线性组合消去最后三项。置 $r=L/D$，将前三个空间截距 $u',k',e'$ 分别按 $r,r,rL$ 作除法，最后一个截距使用消项后的值。记所得变量为 $v,k_*,w$。这是线标签的双射。下文的 $t$ 也除以 $r$，每组写成
$$
k_*=K_*+ta,\qquad v\ \text{和}\ v+t,\qquad t\ne0.
$$
斜率除以 $L$ 后在本组为
$$
a^4+t a^3+P a^2+B a+Q,\quad P=K_*+Wt^2,\quad B=C_0rt/L,\quad W=Vr^2/L.
$$
在 (2) 中以 $w$ 代 $e'$，以归一化的 $t$ 和斜率代原值，等式不变。

在 $K^2$ 上取群运算
$$
(a,d)+(c,d')=(a+c,d+d'+tac).
$$
令 $\gamma(z)=(z,z^3)$，$g=\gamma(t)$。对两侧标签取
$$
(a,d)=\left(a,w/t+ta^2+Pa\right),
$$
在 $v+t$ 侧另加 $(0,B)$。展开得两侧相交恰当标签和属于 $\gamma(K^\times)$。以 $A$ 指 $v+t$ 侧，$B_0$ 指 $v$ 侧。

**移除结论。** 每组每侧删去 $o(q^2)$ 个标签，可以保证
$$
X_1+X_2+Y_1+Y_2\ne g,\qquad X_i\in A',\ Y_i\in B_0'. \tag{3}
$$
允许重复变量。这里误差对组参数一致，组间删点无需一致。为核对去掉同指标匹配的影响，详述如下。

由[加性行稿 §7.1](conlon_a2_round3.md)的平方展开，$\gamma(K)$ 上任一非平凡群特征和至多 $2\sqrt q$。具体地，若在垂直子群上的频率 $\beta\ne0$，只有 $\sqrt{\beta h}=\beta(h^2+th)$ 的至多四个步长对平方有贡献。若垂直频率为零则由第一坐标求和为零。对 $z\ne0,t$ 置 $E_z=A\cap(\gamma(z)-B_0)$。若 $X\in E_z,X'\in E_{z+t}$，且 $X-X'+\gamma(z+t)=\gamma(b)$，则另一个交叉和为 $\gamma(b+t)$，因为 $g-\gamma(b)=\gamma(b+t)$。除 $b=0,t,z,z+t$ 外必成四环。每种例外至多贡献 $\min(|E_z|,|E_{z+t}|)$ 对。特征和下界给出
$$
|E_z||E_{z+t}|/q-2\sqrt{q|E_z||E_{z+t}|}\le4\min(|E_z|,|E_{z+t}|).
$$
故 $|E_z||E_{z+t}|\ll q^3$。取归一化卷积 $f=1_A*1_{B_0}$，有 $f(\gamma(z))=|E_z|/q^2$。Parseval 和 Cauchy 给出 $f$ 的 Fourier 系数绝对值和至多 1，$f(Z)f(g-Z)$ 亦然。由特征和界，
$$
\mathbb E_Z f(Z)f(g-Z)\le O(q^{-1/2})+\mathbb E_z f(\gamma(z))f(\gamma(z+t))=O(q^{-1/2}).
$$
这里 $z=0,t$ 的贡献至多 $2/q$。故方程解数为 $o((q^2)^3)$。应用 [Král’、Serra、Vena 群移除引理](https://arxiv.org/abs/0804.4847)，平移一份变量处理右端，再对两个副本取交即得 (3)。

**标签核对。** 这里 $d$ 中没有 $a^3$ 项。因为 $(a^4+c^4)/(a+c)=(a+c)^3$ 已经给出整个曲线项。三次项在商中给出 $t(a^2+ac+c^2)$，对应两侧的 $ta^2,tc^2$ 和群运算的 $tac$。

## 5. 重复变量给出的三条线

对全体线统一换元
$$
\kappa=k_*+a^2,\qquad z=\sqrt{w+Wa^4+\kappa a^2}.
$$
记所选线的指示为 $E_\kappa(v,a,z)$，$h_\kappa(v,a)=\mathbb E_z E_\kappa(v,a,z)$。另记
$$
h(v,k_*,a)=h_{k_*+a^2}(v,a),\qquad m(v)=\mathbb E_{k_*,a}h(v,k_*,a).
$$
所有平均均为均匀概率平均。取 $t\ne0$，考虑三条线，按 $(\kappa,v,a,z)$ 标记为
$$
(\kappa,v,s,z),\quad
(\kappa,v,s+t,z+it),\quad
(\kappa+s^2+ts+i^2+ti,v+t,i,z'). \tag{4}
$$
它们同属一组 $K_*=\kappa+s^2+ts$。取前两条为 $Y_1,Y_2$，末条为 $X_1=X_2$。在群中 $2X_1=(0,ti^2)$，与 $z'$ 无关。$Y_1+Y_2$ 的第二坐标为
$$
(w_1+w_2)/t+t^3+Pt+ts(s+t).
$$
四标签和等于 $g$ 的充要条件是
$$
w_1+w_2=t^2(P+s^2+ts+i^2)=Wt^4+\kappa t^2+i^2t^2,
$$
这正是 (4) 的高度条件。

由 (3)，每个被选中的三元组至少有一个标签在本组被删。固定 $K_*,t,v$ 和其中任一位置的线，至多有 $q^2$ 种补全。若固定前两位置之一，只剩 $i,z'$ 自由，若固定末条，只剩 $s,z$ 自由。共有至多 $q^3$ 组，故这样的三元组只有 $o(q^7)$。添回 $t=0$ 的至多 $q^6$ 项并平均末条高度，得
$$
\mathbb E_{\kappa,v,s,t,z,i}
E_\kappa(v,s,z)E_\kappa(v,s+t,z+it)
h(v+t,\kappa+s^2+t(s+i),i)=o(1). \tag{5}
$$
上述误差对每个可用的 $\lambda$ 一致。

## 6. 选择原点并消去非零高度频率

记 $\psi(x)=(-1)^{\operatorname{Tr}_{K/\mathbb F_2}x}$。所有 Fourier 系数均按概率测度归一。对每个 $p$，设
$$
b_p(\alpha,C)=\mathbb E_{k_*,i} h(p,k_*,i)\psi(\alpha k_*+Ci).
$$
因此 $\sum_{\alpha,C}|b_p(\alpha,C)|^2\le1$。

**选择 $\lambda$。** 可以使 $L\ne0$ 且同时有
$$
\mathbb E_p|m(p)-M/q^4|^2+\mathbb E_p\sum_{\alpha\ne0}|b_p(\alpha,0)|^2=O(1/q). \tag{6}
$$
事实上令 $h^0(u,k,a)$ 为原坐标下对 $e$ 平均的指示。无论高度如何变换，
$h(p,k_*,a)=h^0(rp+\lambda a,rk_*+\lambda a^2,a)$。先对 $p$ 用 Parseval，再将另两频率按 $r$ 缩放，左侧第二项恰为
$$
\sum_{A,B:\,B\ne0}|\widehat{h^0}(A,B,\lambda A+\sqrt{\lambda B})|^2.
$$
给定 $A,B,C$ 且 $B\ne0$，$\lambda A+\sqrt{\lambda B}=C$ 平方后至多两根。左侧第一项恰为 $\sum_{A\ne0}|\widehat{h^0}(A,0,\lambda A)|^2$，每个原频率至多出现一次。因此左侧在全部至少 $q-2$ 个可用原点上求和至多 2。下文固定满足 (6) 的原点。

**高度展开。** 置 $k_0=\kappa+s^2$，定义
$$
H_\beta(v,s,k_0,t)=
\mathbb E_i h(v+t,k_0+t(s+i),i)\psi(\beta t i)
=\sum_\alpha b_{v+t}(\alpha,(\alpha+\beta)t)\psi(\alpha(k_0+ts)).
$$
记 $F_\beta(\kappa,v,s)=\mathbb E_z E_\kappa(v,s,z)\psi(\beta z)$。则 (5) 左侧等于
$$
\mathbb E_{\kappa,v,s,t}\sum_\beta F_\beta(\kappa,v,s)F_\beta(\kappa,v,s+t) H_\beta(v,s,k_0,t).
$$
$t=0$ 的总影响至多 $1/q$，下文以 $t\ne0$ 上的均匀平均代之。由 Cauchy 和 $\sum_\beta|F_\beta|^2\le1$，非零频项总和的绝对值平方至多
$$
\mathbb E_{v,s,k_0}\max_{\beta\ne0}\mathbb E_{t\ne0}|H_\beta(v,s,k_0,t)|^2. \tag{7}
$$
这里先对全体变量和 $\beta$ 用 Cauchy，把 $H_\beta$ 与第一个 $F_\beta$ 放在一起，因它不随 $t$ 改变才可取上述最大值。

**逐 $t$ 的两两独立。** 对固定 $v$ 和均匀独立的 $s,k_0$，不同 $t$ 下的 $k_0+ts$ 两两独立。故对固定 $\beta$，$|H_\beta|^2$ 关于 $t$ 的平均值与其期望
$$
J_{v,\beta}=\mathbb E_{t\ne0}\sum_\alpha |b_{v+t}(\alpha,(\alpha+\beta)t)|^2
$$
的均方差至多 $(q-1)^{-1}\mathbb E_{s,k_0,t\ne0}|H_\beta|^4$。对 $\beta$ 求和，因 $t\ne0$ 时 $\sum_\beta |H_\beta|^2\le1$，总均方差至多 $1/(q-1)$。所以 (7) 至多
$$
O(q^{-1/2})+\mathbb E_v\max_{\beta\ne0}J_{v,\beta}.
$$

**控制最大值。** $\alpha=\beta\ne0$ 的项用 (6) 求和，贡献 $O(1/q)$。对余项任取每个 $v$ 一个非零 $\beta_v$，考虑参数为 $(p,\alpha,C)$、$C\ne0$ 的图像
$$
\beta=\alpha+C/(v+p),\qquad v\ne p,
$$
权重 $w_{p,\alpha,C}=|b_p(\alpha,C)|^2$，总重至多 $q$，单重至多 1。每条图像在每个 $v$ 至多一点，不同图像至多交两点，因为极点与常数项和分子唯一确定有理函数。令 $n(v,\beta)$ 为这些图像在点上的总权重。则
$$
\sum_{v,\beta}n(v,\beta)^2\le q\sum w^2+2(\sum w)^2\le3q^2.
$$
当 $p=v+t$ 时 $C=(\alpha+\beta_v)t$，故余项对 $v$ 的平均恰为
$$
\frac1{q(q-1)}\sum_v n(v,\beta_v)=O(q^{-1/2})
$$
由 Cauchy 得到。可逐 $v$ 取最大值，因此 (7) 为 $O(q^{-1/2})$，非零高度频率总贡献 $O(q^{-1/4})$。

**零频。** 对 $H_0$ 保留 $\alpha=0$ 即为 $m(v+t)$。其余部分的均方为
$$
\mathbb E_{v,t\ne0}\sum_{\alpha\ne0}|b_{v+t}(\alpha,\alpha t)|^2\le 1/(q-1)
$$
因为 $(v+t,t)$ 独立，且固定 $\alpha\ne0$ 后 $\alpha t$ 互异。故 (5) 蕴含
$$
\mathbb E_{\kappa,v,s,t} h_\kappa(v,s) h_\kappa(v,s+t)m(v+t)=o(1). \tag{8}
$$

## 7. 完成与边界

由 (6)，在 (8) 中以 $\mu=M/q^4$ 代替 $m(v+t)$ 只花费 $O(q^{-1/2})$ 的误差。此时给定 $\kappa,v$，$s,s+t$ 独立均匀，故
$$
o(1)=\mu\,\mathbb E_{\kappa,v}\big(\mathbb E_s h_\kappa(v,s)\big)^2
\ge\mu^3.
$$
这证明了命题。最后一步只用 Cauchy，定性损失来自 §4 的群移除。

本稿要求 (1) 的逐行系数具有特定的共同形式。任意 $U_a,V_a,C_a$ 的 $U_a+V_a k^2+C_a k$ 没有由此解决，奇特征也不能沿用 $2X=(0,ti^2)$。这两点限制了结论向一般 A2 的推广。

[核查脚本](../experiments/verify_cone_quartic.py)检验原坐标、相交判据、重复变量、原点变化和 Fourier 展开。数值测试没有证明移除引理的渐近推论。
