# Omics Preflight：单细胞与空间组学评测的提交前可靠性检查

[English](README.md) · MIT 许可 · 不修改输入文件

现有 VEC 诊断项目的通用升级。文件可以被正常打开，但仍可能存在稀疏存储损坏、数据表示和声明不一致、坐标与行身份错配、产物哈希变化等问题。新工具只检查数据契约和文件完整性；不预测生物功能、不优化模型、不执行赛事提交。

## 安装与使用

```bash
pip install .
omics-preflight check sample.h5ad
python examples/run_contract_demo.py
```

需要对某个固定参考样本建立严格契约时：

```bash
omics-preflight freeze trusted.h5ad --domain counts --nonempty-rows --bind-observations --spatial-key spatial --dimensions 2 --unique-coordinates --bind-coordinates --output contract.json
omics-preflight check candidate.h5ad --contract contract.json
```

原始计数非负且为整数、坐标唯一、固定观测顺序和固定坐标等条件必须由使用者明确声明；生成式或不同样本的输出通常不能默认要求这些条件。默认模式不把经过变换的组学矩阵误判成非法计数。详细规则见 [契约文档](docs/CONTRACTS.md)。

```bash
omics-preflight manifest output predictions.h5ad receipt.json --output frozen-files.json
omics-preflight verify output frozen-files.json
```

以 SHA-256 检验冻结产物是否缺失或变化；这不等同于科研结论验证。旧的 `vec_trap_check.py` CLI 与回归测试仍保留，但旧的竞赛专用启发式不能解释为已验证的分数收益。

## 初步证据

合成输入与两套独立 CC BY 4.0 公开源数据（PBMC 单细胞和 Visium 小鼠脑）共构建168个人为故障、54个合法对照。完整工具检出168/168故障、0/54误报；含计数整数检查的结构代理检出90/168。只计算两个公开源的子集时，完整工具检出108/108，误报0/36；两套未注入错误的完整公开源矩阵也通过检查。

这表明工具对**预先声明的机械故障类别**具有增量价值。它不表示自然故障中的真实检出率，也不是与官方在线校验器的直接头对头实验。VCC CLI 已包含原始计数检查等规则；我们没有将这些规则包装成创新。见 [完整验证](docs/VALIDATION_REPORT.md)、[固定实验方案](benchmarks/PROTOCOL.md) 与 [可复算 JSON](benchmarks/results_v0.2.0.json)。

```bash
pip install ".[benchmark]"
python benchmarks/run_benchmark.py --public-data benchmark_cache/inputs --download --out benchmark_cache/results.json
python benchmarks/full_source_smoke.py --public-data benchmark_cache/inputs --out benchmark_cache/full_source.json
```

不随仓库分发实验数据或竞赛数据，公开源由用户自行下载并自动核验哈希。后续需要用不同来源的真实故障或外部用户复现评估价值，再决定软件论文。

另进行了真实 VCC CLI 0.3.0 离线 dry-run（完全虚构输入，不连接服务器）：3 个数值错误被双方发现；空行、坐标重复/错配、观察轴重排被通用工具额外发现。后四项只在显式契约下有意义，不代表 VCC 官方校验存在缺陷。见[报告](docs/VALIDATION_REPORT.md#actual-vcc-cli-dry-run-complementary-contracts)。
