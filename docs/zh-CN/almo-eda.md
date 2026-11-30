# 变分 ALMO-xTB 能量分解分析

EleD 基于扩展版 `libxtb` 的密度/Fock 精确求值 ABI v1（`xtb_rdkit_evalDensityFock`），为非共价分子复合物（$K \ge 2$ 个片段）提供严格块局域分子轨道能量分解（**ALMO-EDA2**），支持 **GFN1-xTB** 与 **GFN2-xTB**（气相与 ALPB/GBSA 连续介质溶剂化）：

- `CalcALMOEDA(mol, fragments, *, fragmentCharges=None, fragmentUnpaired=None, allowCovalentCut=False, options=None, maxAlmoIterations=100, energyToleranceHa=1e-9, gradientTolerance=1e-6)`

## 数学原理与严格能量守恒

对固定几何下划分为 $K \ge 2$ 个互不相交片段 $\{F_1, \dots, F_K\}$ 的复合物，结合同构型孤立单体能量 $E_I^{(0)}$，总相互作用能 $\Delta E_{\text{INT}} = E_{\text{SCF}} - \sum_{I=1}^K E_I^{(0)}$ 严格满足：

$$\Delta E_{\text{INT}} \equiv \Delta E_{\text{FRZ}} + \Delta E_{\text{POL}} + \Delta E_{\text{CT}}$$

### 1. 冻结相互作用（$\Delta E_{\text{FRZ}}$）

由未弛豫孤立单体占据轨道拼接出块对角占据轨道矩阵 $\mathbf{T}_{\text{FRZ}} = \bigoplus_{I=1}^K \mathbf{C}_{\text{occ},I}^{(0)}$：

- **前分子（Promolecule）密度** $\mathbf{P}_0 = \bigoplus_I \mathbf{P}_I^{(0)}$（在 AO 基下严格块对角）：每个原子的 Mulliken 电荷及 CAMM 偶极/四极矩与孤立单体精确一致（机器精度），因此可直接给出无 Pauli 正交污染的经典冻结项：
  - `delta_e_es_frz_ha`：$(E_{\text{es}} + E_{\text{aes}} + E_{\text{axc}})[\mathbf{P}_0] - \sum_I (E_{\text{es}} + E_{\text{aes}} + E_{\text{axc}})_I$
  - `delta_e_disp_frz_ha`：冻结色散相互作用（GFN2 含电荷依赖 scD4 二体与三体 ATM；GFN1 为 D3）
  - `delta_e_xb_ha`：GFN1 卤键相互作用（GFN2 下为 `None`）
  - `delta_g_solv_frz_ha`：冻结连续介质溶剂化能变（气相下为 `None`）
- **精确反对称化（Löwdin 正交化）冻结密度** $\mathbf{P}_{\text{FRZ}} = \sum_{\sigma} \mathbf{T}_{\sigma,\text{FRZ}} (\mathbf{T}_{\sigma,\text{FRZ}}^T \mathbf{S} \mathbf{T}_{\sigma,\text{FRZ}})^{-1} \mathbf{T}_{\sigma,\text{FRZ}}^T$：
  - `delta_e_frz_ha` $= E[\mathbf{P}_{\text{FRZ}}] - \sum_I E_I^{(0)}$
  - `delta_e_pauli_ha` $= \Delta E_{\text{FRZ}} - \Delta E_{\text{ES,frz}} - \Delta E_{\text{DISP,frz}} - \Delta E_{\text{XB}} - \Delta G_{\text{SOLV,frz}}$，并进一步细分为核排斥（`delta_e_rep_ha`）、价轨道正交化 Pauli 排斥（`delta_e_pauli_ortho_ha` $= E_{\text{el}}[\mathbf{P}_{\text{FRZ}}] - E_{\text{el}}[\mathbf{P}_0]$）以及配位数相关的前分子在位 $H_0$ 偏移（`delta_e_h0_promol_ha`）。

### 2. 变分极化能（$\Delta E_{\text{POL}} \le 0$）

在严格禁止片段间轨道离域的约束下（$\mathbf{T} = \bigoplus_{I=1}^K \mathbf{T}_I$，每个片段的占据轨道仅由本片段 AO 展开），通过 Stoll 局域投影 SCF 方程配合 Pulay DIIS 加速与精确投影梯度回溯保护求解变分极小值：

$$\Delta E_{\text{POL}} = E[\mathbf{P}_{\text{ALMO}}] - E[\mathbf{P}_{\text{FRZ}}] \le 0$$

只有能量变化和投影梯度同时满足阈值时，`convergence.almo_converged` 才为 `True`。否则返回能量最低的
ALMO 状态，并给出 `almo_stop_reason`（`max_iterations` 或 `line_search_no_descent`）和警告；
若没有完成任何迭代，`almo_final_delta_e_ha` 为 `None`。

### 3. 变分电荷转移能（$\Delta E_{\text{CT}} \le 0$）与有向供体-受体分解

解除块局域约束、完全弛豫至常规全空间 SCF 波函数，得到严格变分的电荷转移稳定化能：

$$\Delta E_{\text{CT}} = E_{\text{SCF}} - E[\mathbf{P}_{\text{ALMO}}] \le 0$$

同时基于收敛的 ALMO Fock 矩阵 $\mathbf{F}_{\text{ALMO}}$，在片段 $I$ 的占据 ALMO 与严格正交于全部占据空间的片段 $J$ 投影虚轨道间计算二阶微扰有向电荷转移矩阵（`directional_ct`）：

$$\Delta E_{\text{CT}}^{(2)}(I \to J) = -\sum_{\sigma} \sum_{i \in \text{occ}(I)} \sum_{a \in \text{vir}(J)} \frac{|F_{ia}^{(I \to J)}|^2}{\varepsilon_a - \varepsilon_i} \le 0, \qquad \Delta q_{\text{CT}}^{(2)}(I \to J) = \sum_{\sigma} \sum_{i,a} \left(\frac{F_{ia}^{(I \to J)}}{\varepsilon_a - \varepsilon_i}\right)^2 \ge 0$$

并进一步通过对二阶跃迁振幅矩阵 $X_{ia}^{(I \to J)} = -F_{ia}^{(I \to J)} / (\varepsilon_a - \varepsilon_i) = \sum_k \sigma_k u_{ik} v_{ak}$ 做奇异值分解，提取精确守恒的**互补占据-虚轨道对（COVP）**：

$$\Delta q_k^{\text{COVP}} = w_\sigma \sigma_k^2 \ge 0, \qquad \Delta E_k^{\text{COVP}} = w_\sigma \sigma_k (\mathbf{u}_k^T \mathbf{F}_{IJ} \mathbf{v}_k) = -w_\sigma \sigma_k^2 (\varepsilon_k^{\text{acc}} - \varepsilon_k^{\text{don}}) \le 0$$

每对片段的 `covp_channels` 精确加和还原 $\Delta E_{\text{CT}}^{(2)}(I \to J)$ 与 $\Delta q_{\text{CT}}^{(2)}(I \to J)$（守恒误差在 `directional_ct["covp_summary"]` 中审计），并给出每个主导电子流通道的供体/受体轨道能量及严格非负的 Löwdin 原子权重（`donor_atom_weights`、`acceptor_atom_weights`、`dominant_donor_atom`、`dominant_acceptor_atom`）。

同时报告 `promolecule` $\to$ `frozen` $\to$ `almo` $\to$ `scf` 四个阶段的 Mulliken 与 Löwdin 片段电荷变化。

## 物理边界与使用建议

- **适用方法**：仅支持含自洽 Fock 泛函的 `GFN1-xTB` 与 `GFN2-xTB`（气相与 ALPB/GBSA）；`GFN0-xTB` 使用非自洽 EEQ 电荷，调用 `CalcALMOEDA` 会明确拒绝并抛出 `ValueError`。
- **电子温度**：默认（`options=None`）采用 `electronicTemperature=0.0` K，确保电子 Fermi 展宽熵严格为零，从而严格保证 $\Delta E_{\text{POL}} \le 0$ 且 $\Delta E_{\text{CT}} \le 0$。若用户在 `options` 中设置了非零电子温度并触发显著展宽，接口会显式记录 `fermi_entropy_ha` 并给出警告。
- **非共价复合物与共价片段的区别**：`CalcALMOEDA` 默认（`allowCovalentCut=False`）禁止跨越共价键划分片段；若需对分子内共价相连的官能团做无断键能量分解，请使用 [`CalcFragmentEnergyPartition`](energy-partition.md)。

## 使用示例

```python
import eled

res = eled.CalcALMOEDA(
    dimer_mol,
    [[0, 1, 2], [3, 4, 5]],
    options=eled.XTBOptions(method="GFN2-xTB", electronicTemperature=0.0),
)
e = res["energies_kcalmol"]
print(
    f"INT={e['delta_e_int_kcalmol']:.2f} "
    f"(FRZ={e['delta_e_frz_kcalmol']:.2f}, "
    f"POL={e['delta_e_pol_kcalmol']:.2f}, "
    f"CT={e['delta_e_ct_kcalmol']:.2f}) kcal/mol"
)
assert res["audit"]["conservation_error_ha"] < 1e-10
assert res["energies_ha"]["delta_e_pol_ha"] <= 1e-10
assert res["energies_ha"]["delta_e_ct_ha"] <= 1e-10
```
