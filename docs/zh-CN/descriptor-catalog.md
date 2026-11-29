# 描述符目录

项目的机器可读目录由 `eled.DescriptorCatalog()` 提供，成熟度由
`eled.DescriptorStatus()` 提供，按用途/表示形态过滤由 `eled.FilterDescriptors()` 提供。公开描述符函数与类方法采用 RDKit 风格的
`PascalCase`（`Calc...`、`Run...`、`Calculate`、`Get*`），Python 参数与结果属性采用
`camelCase`（`confId`、`keepOverlap`、`totalEnergyHartree`）；导出的报告/CSV 特征列名统一采用带单位后缀的小写 `snake_case`。

## 角色（`role`）与表示形态（`representation`）

`DescriptorCatalog()` 的每一项都带有清晰的机读标签，便于下游建模流水线自动筛选：

- **`role`**：
  - `descriptor`：真正的物理/化学描述符；
  - `audit`：非描述符的过程审计/计数/轨道索引/收敛诊断量（`xtb_n_*`、`xtb_*_idx`、`tr_ps_e`/`n_e`/`n_err_e`/`shell_err_e`、`orbital_fod_e`、`localization_functional`/`initial_functional` 及逐轨道 LMO 明细）。
- **`representation`**：
  - `scalar_invariant`：严格三维旋转不变的标量描述符，可直接用于表格 ML / QSPR；
  - `equivariant_tensor`：随三维坐标系等变旋转的矢量/张量特征（`xtb_dip_*_ebohr`、`dip_ebohr`、`quad_ebohr2`、`mol_quadrupole_ebohr2`、`e_vec_au`），适用于 E(3)-等变 GNN；
  - `pairwise_matrix`：原子对或 AO 矩阵（`density_matrix`、`chi_e_per_ev`、`chi_e_per_ha`）；
  - `variable_orbital`：长度随分子轨道/振动模式数变化的列表。

例如：`FilterDescriptors(role="descriptor", representation="scalar_invariant")` 可一键拿到不含审计字段、不含坐标系依赖张量的纯净标量描述符池。

## 成熟度分级（`DescriptorStatus()`）

- **`recommended`（正式推荐描述符）**：覆盖全部 14 个目录区段（`molecular`、`atom`、`fragment`、`bond`、`density`、`reactivity`、`fod`、`realspace`、`local_geometry`、`esp_surface`、`localized_orbitals`、`properties`、`solvation`、`thermochemistry`）中经过物理定义、不变性与边界验证的全部正式描述符，包括：
  - 基础电子与密度/壳层布居、$\Delta\text{SCF}$ 概念 DFT 与轨道加权 Fukui、凝聚态 ALIE/PDOS、线性响应矩阵 $\chi_{AB}$、$\pi$ 投影与多中心芳香性 MCI；
  - 键级 WBO/COOP/ECOHP/键极性/前线键重叠/键中点电场/价电子键拓扑与局域键力常数；
  - 精确单点紧束缚 IQA 能量分解、变分 ALMO-EDA2 与 COVP 电子流通道、固定几何片段 EDA 与 DIPRO 电子耦合；
  - 原子级 Pipek–Mezey LMO 汇总描述符（孤对/定域键/离域计数、孤对与定域键能量、平均中心数与局域电子数）、CAMM 多极矩、EPN、D4 极化率/$C_6/C_8$、Grimme FOD 与费米化学势；
  - 主轴对齐刚体不变三维 NCI/RDG、Politzer–Murray 表面 ESP 与 `0.001 a.u.` 等值面定向极值、ALPB/GBSA 溶剂化（含直接溶剂能与溶质极化重组能）、RRHO/qRRHO 热化学与局部几何位阻。
- **`diagnostic`（过程审计字段）**：仅保留 `role == "audit"` 的非描述符过程审计/索引/计数项，不默认作为建模输入。
- **`exploratory`（探索性保留槽位）**：保留用于未来新提出的未验证假设（当前为空）。

构象系综统计由 `RunConformerAnalysis` 提供，单点守恒与 SCC 质量检查由 `AssessDescriptorQuality` 提供，二者作为独立分析/质控工具，不再列为描述符大类。

## 单位和缺失值

- 能量：Hartree 或 eV；
- 电荷和布居：`e`；
- 偶极：`e*Bohr` 或 Debye；
- 键级、比例和 Fukui 指数：无量纲；
- 原子和键索引：RDKit 原始编号。

`None` 表示不可用或定义域不满足，不能当成零。报告的 `missing` 区段保存
原因，例如 `basis_not_retained`、`local_plane_nonplanar` 或
`spin_density_unavailable_for_open_shell`。

密度描述符在同时变换 AO 映射、p 分量方向、`C` 和 `S` 时对 AO 排列和轨道相位不变；
标量能量和布居在刚体平移/旋转下不变。完整英文目录见
[descriptor-catalog.md](../descriptor-catalog.md)。
