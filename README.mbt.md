# moonlimit：神经网络无限宽极限编译器

接收计算图、逐层初始化分布、训练与测试样本，计算 NNGP、按参数组分解的 NTK、核空间训练动力学和初始化临界覆盖。主求解器不建立或训练有限宽网络。最终格式为 `moonlimit/final-1`；数学依据见 [MATH.md](MATH.md)，逐项验收见 [results/acceptance-2026-11-30.md](results/acceptance-2026-11-30.md)。

当前提交验收入口：[ACCEPTANCE.md](ACCEPTANCE.md)，包含全后端检查、环境要求和发布复核地址。

## 安装与快速开始

需要 MoonBit **0.10.20+65efd5b93** 编译器（对应 moon 0.1.20261104）与 Node.js（建议 22）；独立验证还需要 Python 3.12 与 NumPy。当前依赖 moon_floating 0.3.1 在最新 1.0.0-rc1 编译器下有 Debug 方法兼容错误，因此本项目与 CI 固定使用已验证工具链，不宣称兼容所有最新版本。官方安装脚本支持指定版本：

```sh
curl -fsSL https://cli.moonbitlang.com/install/unix.sh | bash -s -- '0.10.20+65efd5b93'
export PATH="$HOME/.moon/bin:$PATH"
moon version --all
```

已有其他 MoonBit 工程时可用安装脚本的 `MOON_HOME` 配置独立目录，并通过 `MOON_BIN` 指向该目录中的 moon，避免替换现用工具链。

```sh
git clone https://github.com/001-Elsa/moonlimit.git
cd moonlimit
moon update
moon check --deny-warn
moon build --target js
./run.sh examples/certified-mixed.json > result.json
```

也可从 [GitLink 的 Hzhhhh/moonlimit](https://www.gitlink.org.cn/Hzhhhh/moonlimit) 克隆。`run.sh` 支持从其他目录调用，输入路径相对于调用者当前目录；可通过 `MOON_BIN` 指定工具链。

现有 MoonBit 项目可执行 `moon add 001-Elsa/moonlimit`，在 `moon.pkg` 添加 `"001-Elsa/moonlimit" @moonlimit` 导入，然后调用 `@moonlimit.compile_final_json(input_json)`。输入输出都是 JSON 字符串，详见本页输入约定；这是分析接口，不会生成或训练有限宽模型。

独立验证环境：

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.2.6
PYTHON_BIN=python ./validate.sh
```

[三个完整使用场景](docs/USE_CASES.md) 分别覆盖回归轨迹、分类初始化与临界区域分析；[来源与许可证](THIRD_PARTY.md) 说明依赖、生成材料及复用范围。[持续集成](https://github.com/001-Elsa/moonlimit/actions) 在推送和 PR 时执行检查、JS/Wasm 构建与测试、独立数值验证，并保存运行证据。

## 一次运行四项输出

```sh
./run.sh examples/certified-mixed.json > results/certified-mixed-result.json
```

这个实例包含循环 Conv1D、ReLU、两层非零残差支路、因果 softmax 注意力、均值池化和线性读出。注意力 Q/K 方差均为 0.0001，单头维度 2，头数趋于无穷；小 Q/K 方差使保守的包含界在本次预算内达到精度。它不是固定头数 Transformer，也不是单 token 或零注意力的退化例子。

| 文件 | 用途 |
| --- | --- |
| `examples/certified-mixed.json` | 平方损失、混合网络、广域单参数/两参数覆盖 |
| `examples/certified-binary.json` | 相同混合结构的二元交叉熵 |
| `examples/certified-multiclass-small-readout.json` | 三类交叉熵，读出方差 0.02，达到当前精度预算 |
| `examples/certified-multiclass.json` | 读出方差 0.2；保留未达到预算的对照，不能作为精度通过例 |
| `examples/certified-critical-slice.json` | 同一混合结构的局部临界面切片，含已认证临界覆盖 |
| `results/budget-undetermined-result.json` | Q/K 方差为 1、严格预算不足的拒绝成功示例 |

## 输入约定

完整可编辑输入见上述 JSON，无隐含训练配置。`samples` 的前 `labels.length` 个是训练样本，其余为测试样本；形状为 `[样本][位置][输入通道]`。JSON 数字先作为 IEEE binary64 接受，再按确切位模式提升为高精度区间。结果认证针对这些已接受数值，不声称覆盖用户原本可能意指的任意精度十进制常数。

- `limit`：`channel_width="infinite"`、`attention_heads="infinite"`、`order="topological"`；固定单头维度 `head_dimension` 为 1–16。按图拓扑顺序取宽度极限，不能暗换成所有宽度任意比例的同时极限。
- `initialization`：显式 `independent=true`、`zero_mean=true`、`scaling="fan_in"`。标准参数的权重系数为 `sqrt(wvar/fan_in)`，偏置系数为 `sqrt(bvar)`。NTK 对标准参数求导。
- 每个投影可覆盖 `family`、`wvar`、`bvar`。支持 Gaussian、Rademacher、uniform；后两者仅用于已具有无限输入通道的投影。未被宽度平均的偏置保持 Gaussian。条件 CLT 的充分假设和图归纳记录在 `derivation`，不满足条件的输入报错。
- `graph` 为拓扑有序节点。支持 `conv1d`（循环边界、radius 0–8）、`linear`（逐点共享）、`relu`、`add`（多分支和任意有限系数）、`mean_pool`、`attention`。这是明确的算子集，不支持任意激活、LayerNorm、Dropout 或任意 ONNX 图。
- 普通节点指定 `id/kind/input`。`add` 指定 `inputs/coefficients`。共享节点可重复引用；平行线性/卷积分支可通过相同 `parameters` 共享权重，保留分支交叉项。禁止在权重自身后代复用该权重，也禁止把注意力参数族当普通线性族共享。
- `attention` 指定 `qvar/kvar/vvar/ovar` 和可选 `qbias/kbias/vbias/obias`；可选方形布尔 `mask` 每行至少允许一个键。Q/K 单头维度固定，值头取标量，独立输出投影聚合无限头。共享注意力应复用同一节点。
- `output` 显式指定池化后的高斯标量读出；多类输出使用独立读出副本，即标量核与类别恒等矩阵的张量积。
- `loss` 支持 `squared`、`binary_cross_entropy`、`multiclass_cross_entropy`，多类时指定 `classes`。`times` 给出非负时刻。损失为训练样本损失之和，学习率为 1；其他学习率通过时间缩放表达。
- `critical.output` 指定保持空间形状的重复块；`q_low/q_high` 指定齐次固定点方差域；`low/high/cells` 指定共同方差倍率扫描，`epsilon` 定义谱半径临界带 `1±epsilon`。`surface` 分开指定 feature 和 attention 倍率范围及初始网格数。feature 倍率乘所有普通投影权重方差；attention 倍率同时乘 V、O 方差；偏置和 Q/K 方差不随该扫描改变。
- `critical.refinement_depth` 为 0–8，自动细分未决单元。临界性研究的是齐次固定点 `q 11ᵀ` 上的**全部对称空间扰动**；不会声称排除了其他固定点分支。
- `error_budget.kernels/dynamics` 是区间全宽门槛；`attention_cells` 为 0–1024；`max_ode_steps` 为 16–4096。资源上限：2–16 个样本、1–8 个位置、1–64 个输入通道、1–64 个图节点、最多 8 类且样本数乘类别数不超过 48。上限不是所有输入都能在短时间达到精度的保证。

## 结果与精度

`output_kernels` 提供训练/测试联合 NNGP、NTK 和全部参数组贡献。`layer_trace` 提供每层核、对称性检查、谱包含区间和数值 PSD 状态；`cross_trace` 保留分支之间及位置之间的交叉矩。ReLU 中间量是非中心化二阶矩，最终中心化读出才是通常意义的 NNGP 协方差。

平方损失使用闭式矩阵指数核梯度流，输出预测均值、完整初始化协方差、训练均值误差、期望损失和经残差核验的训练核谱。独立验收用特征分解闭式解和 RK4 检查。二元/多类交叉熵使用带局部截断余项的区间核 ODE，并用初值雅可比、Hessian 和高斯四阶矩传播随机初始化的均值、方差及期望损失；不是把随机初始化替换成确定零值。

每个数值提供 `lower_exact/upper_exact`：`(-1)^sign × mantissa × 2^exponent2`。`estimate/width_estimate` 只作显示，精度通过状态由内部高精度端点比较决定。`error_ledger` 记录继承的核误差、积分策略和预算。注意力使用解析高斯矩界；必要时自适应高斯盒积分，并控制盒外尾概率。秩亏时保留矩界，不加抖动伪造正定性。

顶层 `requested_kernel_and_dynamics_precision_attained` 仅表示核和动力学达到本次门槛。临界覆盖逐格独立报告 `stable_unique_fixed_point`（在声明的齐次分支）、`critical_fixed_point_cover`、`amplifying_on_variance_domain` 或 `budget_undetermined`，并单独报告固定点存在性。放大不等于已经证明存在固定点；未决不等于临界。核的 Gram 构造给出数学 PSD，数值谱区间跨过零时明确显示数值检查未定，不裁剪特征值。

`certified_enclosures=true` 指实现中的数学包含界，以 `CAIMEOX/moon_floating@0.3.1` 外向舍入与初等函数 API 契约为基础。它不是定理证明器形式化认证，也不承诺任意强注意力、长时间或大初始方差都能在有限预算内收窄。

## 复算

MoonBit 负责全部主求解；NumPy 只用于独立验证。

```sh
moon info
moon fmt
moon check --deny-warn
moon test --target js
moon test --target wasm
./validate.sh
```

`validate.sh` 自动选择含 NumPy 的 Python（支持 PYTHON_BIN 覆盖及本机 Codex 配套运行时）；`run-all.py` 需要 Python NumPy 与 Node，重建所有最终格式结果、错误输入验收、旧格式回归及有限宽对照，并保存 `results/validation-receipts.json`。有限宽对照独立计算前向和各组梯度，不更新权重；它不参与求解。数学证明、数值包含界、有限宽采样趋势是三种不同证据，报告不会混写。

旧 `layers` 格式与 `examples/mixed.json`、`examples/final-mixed.json` 保留兼容，其误差是收敛诊断而非最终格式的区间包含保证。新用户使用 `certified-*.json`。

## 项目定位

主接口是 `compile_final_json`（或通过 `run_json` 的 schema 分派）。本项目提供架构诱导的无限宽公式及其任务级误差传播，复用已有高精度区间库。有限宽训练、普通 GP 拟合、SVM、黑盒寻优、通用图优化及通用数值库不作为新增卖点。Mooncakes 的实际接口/源码比较和可核查范围见 [POSITIONING.md](POSITIONING.md)。没有绝对不重复的保证。
