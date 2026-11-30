# 安装 EleD

EleD 的安装器统一配置 RDKit、EleD、项目构建的 xTB 计算库（`libxtb`）和
`rdXTBTools` C++ 扩展，使用包含基组导出和 SCC 诊断扩展的 xTB 版本。

## 完整安装

当前安装流程支持 Linux x86-64，安装前请准备好 conda。安装器会配置 Python 3.11
和匹配的 RDKit/Boost：

```bash
git clone https://github.com/iawnix/EleD.git
cd EleD
python tools/install_native.py --jobs 6
conda activate "$PWD/.eled/runtime"
python -m eled doctor --check compiled --method GFN2-xTB --keep-overlap
```

安装器会创建两个相互匹配的目录：

- `.eled/runtime`：Python、RDKit、项目构建的 `libxtb`、参数文件和
  `rdXTBTools`；
- `.eled/toolchain`：编译器和原生构建依赖。

两个目录需要一起保留在原始路径。安装完成后，`doctor` 会检查 GFN0/1/2、
overlap/basis 导出、描述符和固定几何反应性流程。

## 最小计算

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from eled import XTBCalculator, CalcXTBDescriptors

mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
AllChem.MMFFOptimizeMolecule(mol)

result = XTBCalculator(method="GFN2-xTB").Calculate(mol)
print(CalcXTBDescriptors(result))
```

输入需要显式氢、有限的 3D 构象和 RDKit 原子顺序。`XTBCalculator` 不修改输入
分子。

## 隔离的研究环境

从标准运行时用 `--system-site-packages` 创建的 venv 会自动找到基础运行时中的原生 libxtb，
因此研究依赖可以独立安装，不修改锁定的运行时：

```bash
.eled/runtime/bin/python -m venv --system-site-packages research/.eas-env
research/.eas-env/bin/python -I -m eled doctor --check native --keep-overlap
```

库的查找顺序为：venv、其基础 Python 前缀、环境前缀、系统查找。显式的
`xtbLibrary`/`XTB_LIBRARY` 优先；显式选择无法加载时直接报错，不会静默回退。
基础运行时必须已安装。

## 几何优化回归

已安装环境可以把进程内梯度优化器与同一运行时中的 xTB 命令行优化器对比。两者从同一组
RDKit 生成的坐标出发，报告记录库哈希、命令行版本、能量、最终梯度和刚性对齐后的坐标 RMSD：

```bash
python tools/benchmark_xtb_optimization.py \
  --output build/xtb-optimization \
  --smiles O --smiles CCO --check
```

当 Python 优化器未收敛、最终能量差超过 `1e-5` Hartree 或对齐后几何差超过 `0.05` Å 时，
`--check` 失败。这些是实现层面的回归阈值，不代表任一优化器可以作为实验结构基准。

## 诊断与发布产物

`python -m eled doctor --check native` 或 `--check compiled` 会运行一次水分子计算。加
`--method GFN0-xTB --keep-overlap` 检查完整能力；对 GFN1/2 加 `--reactivity` 检查三个电荷态。
`--json` 记录实际使用的库、参数和描述符检查。能力缺失会显式失败；不带 `--check` 的清单不能证明
引擎可用。替换已加载的库后需重启 Python。

在标准环境中复现独立的产物目录：

```bash
python tools/build_release.py --compiled --xtb-prefix "$CONDA_PREFIX" \
  --output build/release
python tools/check_wheel.py build/release/compiled/*.whl \
  --kind compiled --check compiled --check native --keep-overlap \
  --output build/release/installed.json
```

请使用新的空输出目录。wheel 只包含适配器，不包含 libxtb、RDKit 或编译器库的副本。
`check_wheel.py` 会在检出目录之外的新 venv 中验证导入。

## 构建 C++ 接口

```bash
ELED_BUILD_RDXTB=1 \
RDXTB_XTB_PREFIX=/absolute/path/to/extended-xtb \
python -m pip install --no-deps --no-build-isolation .
```

该模块需要与当前 RDKit/Boost 环境匹配。完整安装、离线 runtime bundle 和
故障排查见 [runtime-bundle.md](runtime-bundle.md)；历史版本升级说明见英文 [install.md](../install.md)。

在已安装环境中修改 Python 代码，见[开发指南](development.md)。
