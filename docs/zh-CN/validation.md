# 验证与校验

EleD 通过 C++、纯 Python 和扩展版 `libxtb` 自动化测试，校验软件契约、数值一致性和物理不变性。
应用研究、基准数据集和模型训练在 EleD 仓库之外维护。

## 校验命令

在 Linux x86-64 检出目录中使用锁定的固定环境：

1. **纯 Python / schema / 报告测试**（`.runtime-env`）：

   ```bash
   conda run -p "$PWD/.runtime-env" python -m pytest -q \
     -m "not integration and not benchmark"
   ```

2. **完整扩展引擎测试**（`.eled/runtime`，native 与编译版 `rdXTBTools`）：

   ```bash
   ELED_REQUIRE_RDXTB=1 ELED_EXPECT_BASIS=1 ELED_EXPECT_NATIVE_GFN0=1 \
     .eled/runtime/bin/python -m pytest -q -m "not benchmark"
   ```

   这三个开关与编译版 CI 配置一致；不设置时，扩展缺失会让原生集成测试跳过而不是失败。
   加 `-rs` 可列出所有被跳过的测试。

3. **独立 C++ 核心测试**（`.eled/rdxtb-build`）：

   ```bash
   ctest --test-dir .eled/rdxtb-build --output-on-failure
   ```

4. **后端与 ABI 诊断**：

   ```bash
   .eled/runtime/bin/python -m eled doctor --check native --keep-overlap --reactivity
   .eled/runtime/bin/python -m eled doctor --check compiled --keep-overlap --reactivity
   ```

5. **可选的 xTB 命令行数值交叉检查**（开发者回归工具，不是运行时后端）：

   - `tools/compare_fukui_cli.py`：在 `tests/data/reactivity_cases.json` 上将 native/编译版垂直
     Fukui 指数与 `xtb --vfukui` 对比。
   - `tools/benchmark_xtb_optimization.py`：将 `OptimizeXTB` 的几何与能量与 `xtb` 命令行优化器对比。
   - `tools/validate_reactivity_dataset.py`：在冻结回归语料上检查断点恢复以及 `native`/`compiled` 一致性。

## 测试覆盖内容

- **引擎与 ABI 一致性**：`libxtb` 上游测试、D4 方法切换状态隔离（上游 PR #1490，见
  [upstream/xtb-gfn0-upstream-fix.md](../upstream/xtb-gfn0-upstream-fix.md)）、基组导出、SCC 诊断、
  ESP ABI、扩展性质 ABI v1、实空间 ABI v2，以及 `native` 与编译版 `rdXTBTools` 的一致性。
- **物理与数学不变性**：三维刚性平移/旋转不变性、MO 相位与简并子空间旋转不变性、AO 置换不变性、
  电荷/电子数/求和规则守恒、保持 RDKit 原始原子/键编号，以及显式 `None` + `missing` 处理
  （未定义量绝不编码为零）。
- **当前报告 schema**：`SCHEMA_VERSION = 2`、`DESCRIPTOR_VERSION = '1.7'`（aufbau 前线轨道；1.7 将环褶皱模式展开为
  `mode_{m}_q_a`/`mode_{m}_phi_deg`，长度单位统一写作 `Angstrom`），
  `REACTIVITY_PROTOCOL_VERSION = '2.2'`。

## 范围与历史记录

这些检查确立的是数值实现一致性和协议行为，不代表实验预测精度，也不保证可移植到未经验证的 xTB
版本或操作系统。

0.13 之前的历史验证日志、wheel 检查快照和早期排查归档（`docs/validation/`、
`tools/diagnostics/evidence/`、`tools/diagnostics/archive/tblite-0.3/`）已从工作树移除，
以便仓库聚焦当前 EleD 源码；它们仍可在 Git 历史中找到。
