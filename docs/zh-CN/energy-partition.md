# 精确紧束缚 IQA 能量分解

EleD 基于扩展版 `libxtb` 的能量分解 ABI v1（`keepEnergyPartition=True`），提供严格守恒的单点原子级、键级与片段级能量分解接口：

- `CalcAtomicEnergyPartition(result, *, mol=None)`
- `CalcFragmentEnergyPartition(result, fragments, *, mol=None)`

与需要切分复合物并做三次单点的超分子差分 EDA（`CalcFragmentInteraction`）不同，本模块在**单次单点计算**内完成精确能量分解，**无需切断共价键**，也不会产生悬空键自由基或封端伪影，既适用于分子内共价相连的官能团，也适用于分子间复合物。

## 数学定义与严格守恒关系

对含 $N$ 个原子的非周期分子，每个一体/二体哈密顿项 $X$ 导出为对称 $N \times N$ 矩阵 $M^{(X)}_{AB}$（单位：Hartree），满足 $\sum_{A,B} M^{(X)}_{AB} = E_X$：

| 能量项 | 字段 | 适用方法 | 物理定义 |
|---|---|---|---|
| 零阶电子能 | `e_h0` | GFN0/1/2 | $\sum_{\mu \in A, \nu \in B} P_{\mu\nu} H^{(0)}_{\mu\nu}$（无 SCC 静电双计数） |
| 短程排斥能 | `e_rep` | GFN0/1/2 | 核间短程排斥对势 $\frac{1}{2} dE_{\text{rep}}(A,B)$ |
| 各向同性静电 | `e_es` | GFN0/1/2 | GFN1/2：二阶壳层库仑 $\frac{1}{2}\sum_{\alpha\in A,\beta\in B} q_\alpha J_{\alpha\beta} q_\beta$ + 对角三阶 Hubbard；GFN0：纯库仑 EEQ（已与溶剂化分离） |
| 各向异性多极静电 | `e_aes` | 仅 GFN2 | 电荷-偶极、电荷-四极、偶极-偶极对相互作用 |
| 二体色散能 | `e_disp_2b` | GFN0/1/2 | GFN2 scD4（$\frac{1}{2}\zeta_A^T W_{AB}\zeta_B$）、GFN1 D3、GFN0 D4 |
| 卤键 / 短程键修正 | `e_xb` | 仅 GFN0/1 | GFN1 有向卤键 B–X···A 归属至 `(X, A)` 对；GFN0 SRB 键对 |
| Born 静电溶剂化 | `g_born` | 溶剂化 | $\frac{1}{2} q^{\text{solv}}_A B_{AB} q^{\text{solv}}_B - \delta_{AB} G_{\text{hb}}(A)$ |

纯一体或环境依赖的有效原子项以长度 $N$ 向量 $v^{(X)}_A$ 导出（$\sum_A v^{(X)}_A = E_X$）：

- `e_axc`（仅 GFN2）：原子在位各向异性交换关联能（`epol`，严格一体）。
- `e_disp_3b`（仅 GFN2）：三体 Axilrod–Teller–Muto（ATM）色散能的置换对称原子分解（每组三体均分 $\frac{1}{3}$ 给三个原子）。
- `g_sasa`（溶剂化）：ALPB/GBSA 非极性表面空穴项 $\gamma_A \cdot \text{SASA}_A$。
- `g_hb`（溶剂化）：ALPB/GBSA 氢键溶剂化项 $w^{\text{hb}}_A (q^{\text{solv}}_A)^2$。

不可合理拆分到原子的全局分子标量单独保留，绝不强行均摊：

- `e_fermi_entropy_ha`：Fermi–Dirac 电子展宽熵能 $-T_{\text{el}} S_{\text{el}} = g_a + g_b$。
- `g_shift_ha`（溶剂化）：溶剂化标准态参考能移。

对任意互不相交的完整片段划分 $\{F_1, \dots, F_K\}$：

$$E_{\text{intra}}(I) = \sum_{A,B \in F_I} M_{AB} + \sum_{A \in F_I} v_A, \qquad E_{\text{inter}}(I, J) = 2 \sum_{A \in F_I, B \in F_J} M_{AB}$$

严格满足总能量守恒：

$$\sum_{I=1}^K E_{\text{intra}}(I) + \sum_{1 \le I < J \le K} E_{\text{inter}}(I, J) + E_{\text{global}} \equiv E_{\text{total}}$$

## 物理边界说明

- **无静电双计数**：`e_h0` 使用裸零阶扩展 Hückel 哈密顿量 $H^{(0)}$，而非含 SCC 势能的特征值之和 $\sum_i f_i \varepsilon_i$，因此各项求和可精确还原 `totalEnergyHartree`（误差 $\sim 10^{-14}$ Ha）。
- **基组划分属性与不变性**：`e_h0` 属于 AO 块迹（Mulliken 型 Hilbert 空间分块），严格满足三维刚体平移/旋转不变性、MO 相位与简并子空间旋转不变性，以及原子编号置换等变性。
- **多体环境依赖性**：GFN2 三体 ATM 色散（`e_disp_3b`）与 ALPB/GBSA Born 半径依赖于全分子几何，按片段聚合时表示当前分子环境下的有效原子贡献。
- **与 `CalcFragmentInteraction` 和 `CalcALMOEDA` 的区别**：`CalcFragmentInteraction` 面向非共价复合物做三次单点的超分子差分 $X(AB)-X(A)-X(B)$；[`CalcALMOEDA`](almo-eda.md) 在此基础上提供面向非共价复合物的严格变分块局域冻结/极化/电荷转移分解；`CalcFragmentEnergyPartition` 面向单次单点内的精确原子/片段内能与片段间共享交互分解，可直接用于分子内共价官能团。

## 使用示例

```python
import eled

calc = eled.XTBCalculator(method="GFN2-xTB", solvent="water", keepEnergyPartition=True)
res = calc.Calculate(mol)

atom_ep = eled.CalcAtomicEnergyPartition(res, mol=mol)
frag_ep = eled.CalcFragmentEnergyPartition(
    res,
    {"methyl": [0, 3, 4, 5], "methylene": [1, 6, 7], "hydroxyl": [2, 8]},
    mol=mol,
)
assert frag_ep["conservation"]["conservation_error_ha"] < 1e-10
```
