# 并行四路（2026-12-17 起）

本目录存放四条并行路线的工作，与仓库其余稿件隔离。各路只在自己的子目录内新增文件，不改动仓库已有文件，不 git commit。

| 子目录 | 路线 | 任务 |
|---|---|---|
| `A_review/` | A · 独立审稿 | 对 `proofs/conlon_quadratic_slice_test.md` 中 $M(\mathcal F_{a^2+e})\ll q^{4-1/24}$ 的证明做对抗性审查 |
| `B_algebraic/` | B · 代数几何 | 推广三步路径代数簇方法：一般二次及有界次数多项式 $\alpha$ |
| `C_combinatorial/` | C · 组合 | 不依赖多项式假设，攻任意 $\alpha$ 的全局耦合 |
| `D_counterexample/` | D · 反例 | 尝试证伪 Conlon 猜想，兼顾 Erdős 围长 $k=4$ |

另有在 `proofs/` 下运行的第十二轮（常数改进 $(1-c)q^4$，近似广义五边形），稿件为 `proofs/conlon_round12_constant_improvement.md`。

**共同约定**
- 每路的主稿为子目录内的 `report.md`，用中文书写，每条结论标注【已证 / 候选证明 / 数值 / 猜测】之一。
- 脚本放在 `scripts/`，输出放在 `checks/`。
- 当前状态与已推翻的说法见 [状态笔记](../notes/conlon_status_2026-12-17.md)。引用前请先读。
- 依赖尚未证明的引理时，须明确写出依赖关系，不得当作已证使用。
