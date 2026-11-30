# 三个完整使用场景

以下场景共用公开 JSON 接口，不依赖定制模型名称或内置权重。所有命令在仓库根目录运行；安装见 [README](../README.mbt.md)。区间中点只用于展示，判断以精确端点与状态字段为准。

## 1. 教学或研究：比较结构诱导的核与回归训练轨迹

**需求与输入**：研究者希望分析卷积、残差和因果注意力混合结构的初始化相关性，以及训练样本如何影响测试预测。使用 `examples/certified-mixed.json`，包含两个样本、一个训练标签、三个时刻和完整图结构。

```sh
mkdir -p results
./run.sh examples/certified-mixed.json > results/certified-mixed-result.json
```

**计算与输出**：由结构和初始化推导 NNGP、NTK 及八个参数组贡献，解平方损失核梯度流；查看 `output_kernels`、`dynamics.points` 中的预测均值、完整初始化协方差和期望损失。使用者可修改合法图结构或方差，再比较两次输出；这比较的是指定极限模型，不是有限宽网络训练速度。

**验收**：原始算例的 `requested_kernel_and_dynamics_precision_attained` 应为 `true`。`validation/final-check.py` 使用独立谱解和 RK4 检查结果。改变输入后须重新检查状态，不继承原算例的达标结论。

## 2. 分类方法研究：分析随机初始化对交叉熵训练的影响

**需求与输入**：分类研究者希望观察核空间中二元或多类概率损失随时间的变化，并保留随机初始化影响。分别使用 `certified-binary.json` 与 `certified-multiclass-small-readout.json`，输入标签、类别数、读出方差及时间序列。

```sh
./run.sh examples/certified-binary.json > results/certified-binary-result.json
./run.sh examples/certified-multiclass-small-readout.json > results/certified-multiclass-small-readout-result.json
```

**计算与输出**：区间 ODE 推进核空间预测，传播均值、方差与期望损失的界；结合 `dynamics` 和 `error_ledger` 比较时间、读出方差对误差区间的影响。

**验收**：这两个原始算例的动力学精度状态应通过。独立验证对各 16,384 次高斯初始化做核 RK4 对照。`certified-multiclass.json` 是较大读出方差的未达标对照，必须保留 `dynamics_precision_attained=false`，不得视为通过案例。

## 3. 初始化分析：定位稳定区域与临界覆盖

**需求与输入**：算法开发者希望在重复混合模块中比较普通投影与注意力方差倍率对信号传播的影响。使用 `certified-critical-slice.json`，显式输入固定点方差域、两参数范围、临界带及细分预算。

```sh
./run.sh examples/certified-critical-slice.json > results/certified-critical-slice-result.json
```

**计算与输出**：检查 `critical.single_parameter_cover` 和 `critical.two_parameter_surface_cover`。每个单元报告固定点存在性、谱半径包含界和状态；使用者可据此筛选需要进一步分析的初始化范围。

**验收**：原始局部切片有 6 个 `critical_fixed_point_cover` 单元；独立验证检查覆盖无缺口及内部不重叠。`budget_undetermined` 表示预算内无法判断，不代表临界；放大也不自动证明固定点存在。结论仅适用于声明的齐次固定点分支。

## 复用方式与完整验证

库用户通过 `compile_final_json(String) -> String` 集成自己的输入；命令行用户可把结果交给绘图、教学笔记或参数比较脚本。约束包括 2–16 个样本、1–8 个位置、1–64 个节点及固定单头维度，详见 README；不承诺任意输入都在预算内收敛。

```sh
./validate.sh
```

该命令重建示例结果，运行两后端检查、构建、测试，拒绝输入测试、谱解/RK4 对照和有限宽独立采样。运行环境、输入哈希和逐命令退出状态分别保存到 `results/validation-environment.json` 与 `results/validation-receipts.json`。
