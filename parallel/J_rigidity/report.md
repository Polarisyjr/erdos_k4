# 路线 J：刚性工具，最小实例（素域问题 Q′ 的 LS2）——主会话代存（子代理写入被拦截），内容为子代理最终报告的压缩版

## 结论
问题 Q′ 一般 LS2 未证。"共享折点表"子情形（O(1) 表形、乘积定义域）造出刚性工具，精确归结为与标号无关的**例外集扩张猜想 E′**。

1. I 的中间目标（Y 稠密 ⟹ $M_2(Y)$ 含平方类）**为假**：$G_v=\{m(y,y')=v\}$ 最大度 ≤3，可让 $M(Y)$ 同时漏一平方一非平方，|Y|≈0.54p（贪心，p≤1601）。且不需要：J0 说明共享满表时 $M_2$ 可换成 $M$。
2. **J1/J2（已证，无条件）**：$W=Y\times D$ 共享表 φ 独立，$M(Y)=\{(y+y')(y'-y)^2\}$，$K(Y)=|\mathbb F_p^\times\setminus M(Y)|$。
   - J1：φ 最大纤维 ≤|D|/2 且 K≤|D|/4 ⟹ $A(\varphi)\ge|D|/(16K)$。
   - J2：φ 非常数 ⟹ $K(Y)\ge\sqrt{|D|/48}$；φ 常数 ⟹ $Y\cap-Y=\varnothing$（Codex 例）。
   - 关键：两图点共享的双曲线 $C_{R^*,\tau}=\{(Y'-\varphi(R^*))(X-R^*)=\tau\}$ 条数 = φ 的图在一条"反射直线"上的点数 ⟹ 集中度 A(φ) 就是关联重数；Kővári–Sós–Turán 型 CS：$I\le n+|D|\sqrt{nA}$，$n=|D||T|$。（主会话已手验 J-inc 与 J1 推导。）
3. **归约（已证）**：E′（$|Y|\ge\eta p\Rightarrow K(Y)=o(\sqrt p)$）⟹ 共享表与 O(1) 表形（乘积定义域）的 LS2，且大类上表必为常数（J3）。更强的 E：$K(Y)\le C(\eta)$（C 必须依赖 η）。数值：给定 K 的最大密度与 p 无关（K=2:0.60, 8:0.34, 32:0.14；p=211–1601），结构化取值集不比随机好。现有工具不够：Tao 2015 只到 $|M(Y)|\gg p$ 量级（缺失值指数远大于 1/2）；Fourier/谱只给平凡的 O(p/η²)。
4. 蓝图评估：共享表实例不需要 (A) 结构步；(B) 的正确形式是列集合一侧的几乎强扩张（例外集小），不是 Rédei 稳定性。一般 t：每对列只禁一个值，补集计数无小补集可用；Vinh 双边计数临界。
5. 伸缩不变拟设 $t=x^2\psi(R/x)$ ⟹ 一维问题"$Y/Y$ 避开 $B(\psi)$"（与 I 判据 180/180 一致）。$\psi=\kappa/z$：$\omega\in B\iff\chi(\omega)\chi(f(\omega+1/\omega))=1$，$|B|=p/2+O(\sqrt p)$，Y 只能 ~√p；C 的闭式在小 p 成立是 Weil 误差假象（Weil 步为候选）。

## 1. regulus 提升（已证，1200 次核对）
$z=(x,x^2,R,t)$，$K_h=\{(a,-hd,ha,d)\}$ 为二次型 $ab+cd$ 同一 regulus 的平面。独立 ⟺ 提升集差不落在任何 $K_h$（$R=hx$ 豁免）⟺ ∀h≠0，$(x,R)\mapsto(R-hx,x^2+ht)$ 在 W 上单射。$|W|\approx p^2$ 恰是 $\mathbb F_p^3$ 中 Iosevich–Rudnev 临界尺度；无约束时 spread 分量平移 2-平面可满密度，只有"图 + 抛物柱面"约束排除它们。

## 2. 共享表
J0（已证，穷举核对 q=7,11,13）：$v\ne0$，$v=m(y,y')$，$-v=V(R,R')$ ⟹ 两种配对至少一对是冲突（两对都豁免推出 $R'=-R,y'=-y$，$m=0$）。⟹ 独立 ⟺ $(M(Y)\setminus0)\cap(-V_\varphi\setminus0)=\varnothing$ 且（$Y\cap-Y=\varnothing$ 或 φ 只有对径碰撞）。
J1 证明：$V\ne0$ 的有序对 ≥ $|D|(|D|-f)$，其值落在 K 元集 $-(\mathbb F_p^\times\setminus M(Y))$，J-inc 给 $|D|-f-K\le\sqrt{A|D|K}$。
J2 证明：f>|D|/2 时 K≥f；否则 J1 + φ 在 A 元集上仿射 ⟹ K≥(A−1)/2 ⟹ $32K^2+16K\ge|D|$。
J3（条件于 E′）：$t=\varphi_{c(x)}(R)$，$c:Y\to[k]$，每类是共享表构型；E′ ⟹ 密度 ≥η/2k 的类表为常数 ⟹ $A_P=|D|$ 折点覆盖 U 一半。非乘积定义域未处理。

## 3–4. 见结论；一般 t 障碍：每对列只禁一个值。

## 5. 状态
regulus 提升 已证 | J0 已证 | J-inc/J1/J2 已证 | J3 条件于 E′ | I 中间目标 已证为假 | E/E′ 猜测（数值支持） | 非乘积定义域 未处理 | 一般 t 开放 | κ/z 族渐近失败（Weil 步候选）

## 6. 建议
1. 把 E′ 作为独立加性组合问题攻：Tao 代数正则性在 $m(y_1,y_2)=m(y_3,y_4)$ 上的高阶矩版本；Bourgain–Glibichuk 型和积多项式扩张。
2. 一般 t 的结构步以 J1 为目标形状：列分簇，每簇 V 集近似共享（比相干性弱，只要求值集近似共享）。

脚本/输出：scripts/{check_shared,shared_misc,kY_search,kY_inspect,kY_large,kY_greedy,scaling_ansatz,kappa_over_z}.py → checks/*.txt。参考：Tao, Expanding polynomials over finite fields…, arXiv 1211.2894。
