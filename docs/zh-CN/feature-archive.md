# 统一特征预设与冻结特征归档

[English](../feature-archive.md) · [文档首页](../README.md) · [描述符目录](descriptor-catalog.md)

EleD 提供统一、固定 schema 的特征提取与冻结归档层（`eled.feature_archive`），面向下游表格模型、二维/三维图神经网络、等变网络和外部基准研究，同时严格遵守项目边界：EleD 仓库内部不包含任何数据集、数据划分或模型训练代码。

## 内置特征预设

通过 `ListFeaturePresets()` 与 `GetFeaturePreset(name)` 查看和解析内置预设：

| 预设名称 | 引擎计算量 | 包含的特征层 |
| --- | --- | --- |
| `fast_singlepoint` | 1 次单点 SCF（`keepOverlap=True`） | 标量不变的分子/原子/键描述符：基础 xTB/CM5/WBO、壳层布居、轨道加权 Fukui、原子轨道能量/PDOS、线性响应 $\chi_{AB}$ 汇总、Pipek–Mezey 局域轨道（LMO）、CAMM 原子与分子多极矩、精确原子核静电势（EPN）、D4 极化率/C6、$\pi$ 描述符、COOP/ECOHP、前线键重叠，以及可选的 E(3) 等变偶极/四极张量通道。 |
| `electronic_full` | 1 次单点 SCF（`keepOverlap=True`、`keepEnergyPartition=True`） | 包含 `fast_singlepoint` 的全部内容，外加单点精确紧束缚 IQA 原子能量份额（`e_total_share_ha`、`e_intra_total_ha`、`e_h0_intra_ha`、`e_es_intra_ha`、`e_axc_ha` 等）与键间相互作用份额（`e_inter_total_ha`、`e_h0_inter_ha`、`e_rep_inter_ha` 等）。 |
| `reactivity_full` | `electronic_full` + ΔSCF + FOD | 包含 `electronic_full` 的全部内容，外加固定几何 ΔSCF 概念 DFT 反应性（`ip_v_ev`、`ea_v_ev`、`mu_ev`、`eta_ev`、`omega_ev`、局域 Fukui 与 Gázquez 指数）以及 Grimme FOD 静态关联（`n_fod_e`、`fod_pop_e`、壳层 FOD）。 |
| `noncovalent_complex` | `electronic_full` + ALMO-EDA2 + NCI | 需显式传入 `fragments`。包含 `electronic_full` 的全部内容，外加变分 ALMO-xTB 能量分解（`almo_delta_e_int_ha`、`almo_delta_e_frz_ha`、`almo_delta_e_pol_ha`、`almo_delta_e_ct_ha`、COVP 主导通道）、主惯性轴对齐的 NCI/RDG 区域积分以及 IQA 片段能量份额。 |

也可以通过 `dataclasses.replace(GetFeaturePreset("electronic_full"), ...)` 微调参数，并将自定义 `FeaturePreset` 实例直接传入 API。

## 单分子特征记录提取

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from eled import ExtractFeatureRecord

mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
AllChem.EmbedMolecule(mol, randomSeed=42)
AllChem.MMFFOptimizeMolecule(mol)

rec = ExtractFeatureRecord(mol, preset="electronic_full", recordId="ethanol")
print(rec["status"], rec["num_atoms"], rec["num_bonds"])
print(rec["molecular"]["xtb_energy_ha"])
print(rec["atoms"]["e_total_share_ha"])
print(rec["audit"]["energy_partition_conservation_error_ha"])
```

`ExtractFeatureRecord` 的核心约束：

- **保持 RDKit 原始编号顺序**：`atomic_numbers`、`coordinates_angstrom` 以及 `atoms` 中的每一列严格对应 RDKit 原子序号 `0..N-1`；`bond_pairs` 与 `bonds` 中的每一列严格对应 RDKit 键序号 `0..B-1`。
- **描述符与审计字段解耦**：收敛与守恒审计字段（`quality_status`、`charge_sum_error_e`、`electron_sum_error_e`、`energy_partition_conservation_error_ha`）单独保存在 `rec["audit"]` 中，不混入 `rec["molecular"]`。
- **等变张量通道分离**：三维笛卡尔偶极向量（长度 3）与无迹四极张量（6 个 Voigt 分量）存放在 `rec["equivariant"]` 中（可通过 `includeEquivariant=False` 关闭），确保 `rec["molecular"]`、`rec["atoms"]` 和 `rec["bonds"]` 中仅含刚体旋转/平移不变标量。
- **绝不将缺失值编码为零**：未定义或不可用字段在 JSON 中记录为 `null`，并在 `molecular_missing`、`atoms_missing`、`bonds_missing` 中附带可读原因。

## 构建与加载冻结特征归档

```python
from eled import BuildFeatureArchive, LoadFeatureArchive

manifest = BuildFeatureArchive(
    molecules=[water, ethanol],
    outputDir="archives/run_001",
    preset="electronic_full",
    recordIds=["water", "ethanol"],
    metadata={"source": "example", "conformer_protocol": "ETKDGv3+MMFF"},
)

archive = LoadFeatureArchive("archives/run_001", verifyChecksums=True)
arr = archive["arrays"]
# mol_X[i, j] 仅在 mol_valid_mask[i, j] 为 True 时有限，否则严格为 np.nan。
```

### 归档目录结构

每个归档目录包含 4 个确定性、带 SHA256 校验的文件：

| 文件 | 内容 | 缺失值编码 |
| --- | --- | --- |
| `manifest.json` | `archive_schema_version`、`protocol_id`（`eled-feature-archive-v1`）、`protocol_sha256`、`eled_version`、`preset`、实际生效的 `options`、`columns`、`num_molecules`、`num_succeeded`、`num_failed`、`coverage_fraction`、`failures`、`engine`、`files_sha256` 与 `user_metadata`。 | 显式 `failures` 列表 |
| `records.jsonl` | 每个输入分子一行完整 JSON 记录（失败分子同样保留，标记 `status="error"` 及异常类型和消息；失败记录按 RDKit 顺序保留 `num_atoms`、`num_bonds`、`atomic_numbers` 和 `bond_pairs`，缺少所需构象或坐标非有限时 `coordinates_angstrom` 为 `null`）。归档 schema 版本为 2。 | `null` + `*_missing` 原因 |
| `molecular_features.csv` | 扁平表格分子特征矩阵（`record_id`、`status`、`num_atoms`、`num_bonds` + 排序后的 `mol_feature_names`）。 | 空字符串 `""`（绝不为 `0`） |
| `features.npz` | 压缩 NumPy 数组：`record_ids`、`ok_mask`、`mol_feature_names`、`mol_X`、`mol_valid_mask`、`atom_feature_names`、`atom_slices`、`atom_Z`、`atom_coords_a`、`atom_X`、`atom_valid_mask`、`bond_feature_names`、`bond_slices`、`bond_index`、`bond_X`、`bond_valid_mask`；当 `includeEquivariant=True` 时同时包含 `mol_dipole_ebohr`、`mol_quadrupole_ebohr2`、`atom_dipoles_ebohr`、`atom_quadrupoles_ebohr2`。 | `np.nan` 配对 `*_valid_mask == False` |

### 安全与可追溯性保证

- **默认禁止覆盖已有归档**：若 `outputDir` 已存在，`BuildFeatureArchive` 默认抛出 `FileExistsError`，必须显式传入 `overwrite=True` 才允许覆盖。
- **复用批处理执行与原子落盘**：主单点计算直接复用 `RunXTBBatch`（支持 `cache`、`maxWorkers`、`timeout` 与 `isolate=True` 进程隔离），所有归档文件通过临时文件 + `os.replace` 原子写入。
- **自动 SHA256 完整性校验**：`LoadFeatureArchive(..., verifyChecksums=True)` 会重新计算 `records.jsonl`、`molecular_features.csv` 和 `features.npz` 的 SHA256 并与 `manifest.json["files_sha256"]` 比对，发现任何篡改或损坏立即抛出 `ValueError`。
- **确定性协议哈希**：`manifest["protocol_sha256"]` 对协议 ID、schema 版本、预设、实际生效的 `XTBOptions`、等变开关和排序后的列名做哈希，便于下游独立研究仓库精确记录与校验特征协议版本。
