# EleD

<p align="center">
  <strong>面向 RDKit 分子的电子结构描述符扩展</strong><br>
  <em>从 RDKit 分子图和一个三维构象，得到可复用的 xTB 描述符、报告和可视化。</em>
</p>

<p align="center">
  <a href="README.md">English</a> ·
  <a href="docs/README.md">文档</a> ·
  <a href="https://github.com/iawnix/EleD/issues">问题反馈</a>
</p>

<p align="center">
  <img alt="Python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white">
  <img alt="RDKit" src="https://img.shields.io/badge/RDKit-2024.03%2B-2E8B57">
  <img alt="xTB" src="https://img.shields.io/badge/xTB-GFN0%20%7C%20GFN1%20%7C%20GFN2-6B4FBB">
  <img alt="BSD-3-Clause 许可证" src="https://img.shields.io/badge/license-BSD--3--Clause-64748B">
</p>

EleD 是 RDKit 的电子结构描述符扩展。RDKit 分子对象始终是中心：原子和键编号、构象、片段以及注释会贯穿 EleD 的项目扩展版 `libxtb` 计算，并连接到分子级、原子级、键级、密度和反应性分析。

<p align="center">
  <img alt="EleD 总览：从 RDKit 分子经扩展版 libxtb 生成电子分布图、轨道密度、反应性与结构化报告" src="docs/assets/eled-overview.svg" width="880">
</p>

## EleD 解决什么问题？

RDKit 擅长表示分子结构，xTB 擅长快速给出近似电子结构。EleD 将这两层连接起来，使一次计算能够在多个层级上复用，同时保留原始 RDKit 原子编号和键编号。

## 五分钟示例

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from eled import XTBCalculator, CalcXTBDescriptors

mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
if AllChem.EmbedMolecule(mol, randomSeed=1) != 0:
    raise RuntimeError("could not generate a conformer")
AllChem.MMFFOptimizeMolecule(mol)

result = XTBCalculator(method="GFN2-xTB").Calculate(mol)
values = CalcXTBDescriptors(result)

print(values["xtb_energy_ha"])
print(values["xtb_homo_ev"], values["xtb_lumo_ev"], values["xtb_gap_ev"])
```

`XTBResults` 可以重复使用。同一个结果可以继续生成描述符表、片段汇总、密度分析和报告，所有视图共享同一次已记录的引擎计算。如果只需要一步提取分子标量字典或注册到 RDKit 属性表，可使用 `CalcMolXTBDescriptors(mol)` 或 `RegisterRDKitProperties()`。

## 可以得到什么？

| 层级 | 示例 | 主要入口 |
| --- | --- | --- |
| 分子级 | 能量、HOMO/LUMO、能隙、偶极矩、电荷统计、`rdMolDescriptors.Properties` | `CalcXTBDescriptors`、`CalcMolXTBDescriptors`、`RegisterRDKitProperties` |
| 扩展性质 | 能量分解、费米能级、D4 极化率/C6/C8、CAMM 原子与分子多极矩、精确原子核静电势（EPN） | `CalcEnergyDecomposition`、`CalcPolarizabilityDescriptors`、`CalcMultipoleDescriptors`、`CalcNuclearESP` |
| 原子级 | xTB/CM5 电荷、Wiberg 总和、ΔSCF 与轨道加权 Fukui、Gázquez $\omega^\pm$/$S^2\Delta f$、凝聚态 ALIE/PDOS、FOD 静态关联与线性响应矩阵 $\chi_{AB}$ | `CalcXTBAtomDescriptors`、`RunReactivity`、`CalcOrbitalWeightedFukui`、`CalcAtomicOrbitalEnergies`、`RunFOD`、`CalcLinearResponseMatrix` |
| [静电势、实空间表面与电荷](docs/zh-CN/esp-api.md) | 静电势采样、Politzer–Murray 范德华壳层与精确 `0.001 a.u.` 等值面（体积/面积/球度/ESP/ALIE/LEA）、定向 σ/π-hole 与氢键供受体极值、价电子 ELF/LOL 与 NCI/RDG、ESP/单阶段 RESP 电荷 | `GenerateESPGrid`、`GenerateESPSurfaceGrid`、`CalcESP`、`CalcESPSurfaceDescriptors`、`CalcRealSpaceProperties`、`CalcRealSpaceSurfaceDescriptors`、`CalcDensityIsosurface`、`CalcDirectedSurfaceDescriptors`、`CalcRealSpaceTopology`、`CalcNCIDescriptors`、`FitESPCharges`、`FitRESPCharges` |
| 键级 | Wiberg 键级、前线键重叠、COOP/ECOHP、键极性、键中点局域电场、价电子键拓扑/椭圆度与 Cremer–Kraka 局域键力常数 | `CalcXTBBondDescriptors`、`CalcFrontierBondDescriptors`、`CalcBondOverlapDescriptors`、`CalcBondElectricField`、`CalcBondDensityTopology`、`CalcLocalBondForceConstants` |
| 能量分解、ALMO-xTB 与 DIPRO | 片段电荷与 WBO、固定几何片段 EDA、单点精确紧束缚 IQA 原子/片段能量分解、变分块局域 ALMO-EDA2 与 COVP 电子流通道、以及 DIPRO 电子耦合/转移积分（$J_{\text{hole}}$、$J_{\text{electron}}$、跨通道 CT） | `CalcXTBFragmentDescriptors`、`CalcFragmentInteraction`、`CalcAtomicEnergyPartition`、`CalcFragmentEnergyPartition`、`CalcALMOEDA`、`CalcElectronicCoupling`、`CalcElectronicCouplingFromResults` |
| 局部位阻与几何 | Sterimol L/B1/B5、总埋藏体积与四象限 `%Vbur`、Haddon POAV1 锥体化、精确 Bilbrey–Allen/Tolman 锥角、HOMA 与 Cremer–Pople 环起伏 | `CalcSterimol`、`CalcBuriedVolume`、`CalcPyramidalization`、`CalcConeAngle`、`CalcHOMA`、`CalcRingPuckering`、`AnalyzeLocalGeometry` |
| 密度与局域轨道 | Mulliken/Löwdin shell 布居、密度矩阵、π 描述符、Pipek–Mezey 局域轨道（LMO） | `CalcDensityMatrix`、`CalcShellPopulations`、`CalcPiDescriptors`、`CalcLocalizedOrbitals` |
| 前线轨道 | 简并 HOMO/LUMO 组、参与度、质心和键分解 | `CalcFrontierDescriptors`、`CalcFrontierBondDescriptors` |
| 溶剂化与热化学 | ALPB/GBSA 隐式溶剂化位移、谐振频率、红外强度与 RRHO/qRRHO 热化学 | `CalcSolvationDescriptors`、`CalcVibrationalThermochemistry` |
| 构象 | 均值、标准差、范围以及可选的电子能加权 | `RunConformerAnalysis` |
| 报告 | 来源、单位、质量标记、缺失原因以及 JSONL/CSV 导出 | `CalcDescriptorReport`、`ExportDescriptorReports` |
| 特征预设与冻结归档 | 统一预设（`fast_singlepoint`、`electronic_full`、`reactivity_full`、`noncovalent_complex`）与带 SHA256 校验的冻结特征归档（`records.jsonl`、`molecular_features.csv`、`features.npz`、`manifest.json`） | `ListFeaturePresets`、`ExtractFeatureRecord`、`BuildFeatureArchive`、`LoadFeatureArchive` |

## 在 RDKit 分子上直接可视化描述符

同一次 GFN2-xTB 单点计算可以直接在 RDKit 二维分子图上渲染原子级和键级描述符，同时保留原始原子/键编号与元素符号：

<p align="center">
  <img alt="对硝基苯胺 GFN2-xTB 原子电荷与 Wiberg 键级可视化" src="docs/assets/eled-descriptors-map.svg" width="860">
</p>

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from eled import XTBCalculator, CalcDescriptorReport, DrawDescriptorMap

mol = Chem.AddHs(Chem.MolFromSmiles("Nc1ccc([N+](=O)[O-])cc1"))
AllChem.EmbedMolecule(mol, randomSeed=42)
AllChem.MMFFOptimizeMolecule(mol)

result = XTBCalculator(method="GFN2-xTB").Calculate(mol)
report = CalcDescriptorReport(mol, result, recordId="4-nitroaniline")

charge_svg = DrawDescriptorMap(mol, report, atomField="q_e")
bond_svg = DrawDescriptorMap(mol, report, bondField="wbo")
```

## 密度和轨道分析

需要密度相关特征时，在计算中保留重叠矩阵和基组映射：

```python
from eled import (
    XTBCalculator, CalcOrbitalPopulations, CalcDensityMatrix,
    CalcShellPopulations, CalcFrontierBondDescriptors, CalcPiDescriptors,
)

result = XTBCalculator(method="GFN2-xTB").Calculate(mol, keepOverlap=True)

mulliken = CalcOrbitalPopulations(result, scheme="mulliken")
lowdin = CalcOrbitalPopulations(result, scheme="lowdin")
density = CalcDensityMatrix(result)
shells = CalcShellPopulations(result)
frontier_bonds = CalcFrontierBondDescriptors(mol, result)
pi = CalcPiDescriptors(mol, result)
```

密度层直接消费已经保留的数据并沿用同一次 xTB 计算。单位、不变性约定和缺失值语义见[描述符目录](docs/zh-CN/descriptor-catalog.md)和[密度描述符说明](docs/zh-CN/density-descriptors.md)。

## 反应性和几何

`RunReactivity` 在输入几何上计算匹配的电荷态，返回 ΔSCF 电离/附着能、全局硬度和软度、Fukui 函数以及局部概念 DFT 指数。`PrepareConformers` 提供 RDKit 构象生成和力场细化；`OptimizeXTB` 可以用相同的原生后端继续优化几何。

```python
from eled import RunReactivity, XTBOptions

reactivity = RunReactivity(
    mol,
    options=XTBOptions(method="GFN2-xTB", electronicTemperature=300.0),
    populationScheme="lowdin",
)
print(reactivity["values"]["ip_v_ev"])
print(reactivity["atoms"][0]["f_plus"])
```

## 安装

支持的 Linux x86-64 配置会在同一个匹配的运行环境中安装 RDKit、EleD、项目构建的扩展版 `libxtb` 和可选的 `rdXTBTools` 扩展：

```bash
git clone https://github.com/iawnix/EleD.git
cd EleD
python tools/install_native.py --jobs 6
conda activate "$PWD/.eled/runtime"
python -m eled doctor --check compiled --method GFN2-xTB
```

`--jobs` 控制并行编译任务数，不改变数值计算。源码构建和运行时布局见[安装说明](docs/zh-CN/install.md)。

## 文档

- [文档目录](docs/README.md)
- [描述符定义和单位](docs/zh-CN/descriptors.md)
- [描述符目录](docs/zh-CN/descriptor-catalog.md)
- [静电势与拟合电荷](docs/zh-CN/esp-api.md)
- [精确紧束缚 IQA 能量分解](docs/zh-CN/energy-partition.md)
- [变分 ALMO-xTB 能量分解与 COVP](docs/zh-CN/almo-eda.md)
- [局部位阻与环几何](docs/zh-CN/local-geometry.md)
- [报告、质量检查和导出](docs/zh-CN/descriptor-reports.md)
- [统一特征预设与冻结归档](docs/zh-CN/feature-archive.md)
- [可视化](docs/zh-CN/visualization.md)
- [构象准备与 xTB 几何优化](docs/zh-CN/geometry-preparation.md)
- [C++ 接口](docs/zh-CN/rdxtb-tools.md)
- [原生后端构建](docs/zh-CN/xtb-patched-build.md)
- [更新日志](CHANGELOG.md)

应用模型训练、数据集和训练产物放在 EleD 仓库之外维护。公开包提供描述符报告
和特征归档，外部研究工程可以直接消费这些产物。

## 项目边界

EleD 提供围绕 RDKit 分子的基态电子描述符、固定几何 ΔSCF 与轨道加权反应性、可选的 ALPB/GBSA 隐式溶剂化以及谐振 RRHO/qRRHO 热化学分析。前线轨道描述符对应基态计算；激发态求解器和周期性体系不在项目范围内。

## 贡献和许可证

开发环境和测试命令见[开发指南](docs/zh-CN/development.md)。欢迎改进描述符定义、原生计算可复现性、RDKit 集成和文档。

EleD 采用 BSD 3-Clause 许可证；随项目提供的 xTB 源码和补丁遵循其上游许可证。
