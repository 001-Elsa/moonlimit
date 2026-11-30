# 功能边界与 Mooncakes 近邻项目

本项目的核心输入是网络结构、初始化方差与样本；核心输出是该结构在指定无限宽/无限头极限下的 NNGP、NTK、核空间训练动力学及初始化临界分析。有限宽训练、普通高斯过程回归、黑盒寻优、通用计算图优化、通用区间算术和通用求根均不是独立卖点。

| Mooncakes 项目 | 已有功能 | 本项目已实现的功能差异 |
| --- | --- | --- |
| [riantr/snn_mbt](https://mooncakes.io/docs/riantr/snn_mbt) | 有限宽脉冲网络及 Conv2d、残差、MHA、Transformer、交叉熵、SGD/Adam 的前反向 | 从所声明的宽度极限直接算核及核空间动力学，不训练有限宽参数；三种结构本身不构成差异 |
| [chnlkw/moonxi-net](https://mooncakes.io/docs/chnlkw/moonxi-net) 与 [moonxi-net-gpu](https://mooncakes.io/docs/chnlkw/moonxi-net-gpu) | 自动微分、卷积/ResNet 和 CPU/GPU 训练循环 | 不执行参数训练；从结构和初始化推导无限宽核 |
| [walkzzz/owl_mbt](https://mooncakes.io/docs/walkzzz/owl_mbt) 的 neural | 有限宽线性层、激活、Add、前反向及 Glorot/He 初始化 | 将方差和算子映射为极限协方差、NTK 及临界增益 |
| [Juwan-Hwang/moon-certified](https://mooncakes.io/docs/Juwan-Hwang/moon-certified) 的 ml/mlp、ml/cnn、ml/transformer、ml/rnn_lstm | 网络前向、拟合、卷积和注意力 | 注意力的无限头高斯期望及其参数组 NTK，而非前向推理 |
| 同模块的 ml/gaussian_process、ml/svm，以及 [Yuxiao-Bot/kernel-svm](https://mooncakes.io/docs/Yuxiao-Bot/kernel-svm) | 给定核的 GP 回归、SVM 分类 | NNGP/NTK 由用户输入的网络结构生成，后续动力学由该 NTK 推出 |
| [IvanAXu/BlackBoxOptimization](https://mooncakes.io/docs/IvanAXu/BlackBoxOptimization) 与 [IvanAXu/BioSeqs](https://mooncakes.io/docs/IvanAXu/BioSeqs) | 黑盒优化的 GP 代理与基因空间变异的 GP | 不是通用 GP 应用；计算神经架构诱导的核 |
| [phjphj676/moon-online-models](https://mooncakes.io/docs/phjphj676/moon-online-models) | 流式回归与在线核模型 | 解固定无限宽 NTK 的核空间连续时间方程 |
| [starAndHonor/flashmoon](https://mooncakes.io/docs/starAndHonor/flashmoon) | MHA/GQA/MQA 等注意力推理算子 | 对无限头、固定单头维度的 softmax 注意力求协方差和 NTK 贡献 |
| [mizchi/webnn](https://mooncakes.io/docs/mizchi/webnn)、[QUHONGYE-gif/modelhub](https://mooncakes.io/docs/QUHONGYE-gif/modelhub)、[Ankaluoer/moon-tensor](https://mooncakes.io/docs/Ankaluoer/moon-tensor)、[soehi/moonlm](https://mooncakes.io/docs/soehi/moonlm) | 有限宽推理或端侧执行 | 不运行有限宽网络，只计算指定极限的数学量 |
| [matrixlt/nn_ir](https://mooncakes.io/docs/matrixlt/nn_ir) 与 [matrixlt/onnx](https://mooncakes.io/docs/matrixlt/onnx) | 计算图表示、图优化和 ONNX 推理编译 | “编译”的目标是极限方程与核，不是有限宽推理代码 |
| [logicore-code/moongrad](https://mooncakes.io/docs/logicore-code/moongrad)、[lyjttio/moongrad](https://mooncakes.io/docs/lyjttio/moongrad)、[Luna-Flow/autodiff](https://mooncakes.io/docs/Luna-Flow/autodiff) | 对有限程序求导 | 求宽度极限的 NTK 和核动力学 |
| [Luna-Flow/floating](https://mooncakes.io/docs/Luna-Flow/floating)、[CAIMEOX/moon_floating](https://mooncakes.io/docs/CAIMEOX/moon_floating)、[LMK-ai-nb/rootcover](https://mooncakes.io/docs/LMK-ai-nb/rootcover) | 通用高精度、区间、ODE、求根和可行区域 | 已复用 moon_floating 的外向舍入区间；本项目实现网络极限公式和任务级误差传播，不提供通用求根服务 |

## 2026-11-30 实际复核范围

只使用 mooncakes.io 及其公开资源域 assets.mooncakes.io。当前索引 4,150 个模块条目，排除 yanked 后 4,028 个活动条目；3,749 个取得公开包清单，其中 3,612 个同时取得 README，279 个未取得可解析的包/说明。所有记录保存在 `work/mooncakes-audit/`，汇总和失败清单在 `results/mooncakes-audit-summary.json`。文件名加入名称哈希，避免大小写不敏感文件系统覆盖不同模块。

该步骤是全索引的说明/接口清单扫描，**不是逐个项目全部源码的人工语义审查**。没有直接术语匹配不能证明没有类似功能。此前宽泛的 `critical.*initial` 正则误将 snn_mbt 的 KDE `critical_window` 与其他初始化说明拼接成候选，已经消除这个误报；该函数不是神经网络初始化临界面。

另外对用户列出的近邻进行了定向语义核对：35 个包接口全部取得，读取 79 页链接源码，原文、来源 URL 与 SHA-256 保存在 `work/targeted-audit/`；公开接口和来源清单见 `results/targeted-audit.json`。以下是可直接复核的实际行为，而不是只比较项目名称：

| 近邻实际代码 | 输入→计算→输出 | 本项目差异 |
| --- | --- | --- |
| snn_mbt/nn 的 `multi_head_attention_forward`、`conv2d_forward`，optim 的 Adam 等 | 显式有限 `d_model/num_heads` 与权重数组；计算前向/反向并更新参数 | 头数极限后的高斯期望、Q/K/V/O 核贡献；主求解器没有有限宽权重数组或优化器 |
| moonxi-net/train 的 `Experiment::train_step`，model 的 ResNet | zero_grad→forward→loss→backward→step | 从初始架构诱导 NTK 求连续时间方程，不执行这个参数训练循环 |
| owl_mbt/neural 的 `init_run`、`forward`、`backward` | 按 fan_in/fan_out 选择 He/Glorot 采样，再运行有限计算图 | 初始化分布是极限方程的输入，输出协方差映射和临界谱半径包含界 |
| moon-certified/ml/gaussian_process 的 `Kernel::RBF`、`fit`、`predict` | 以给定 RBF 核构造 Gram 矩阵、加观测噪声、Cholesky、求 GP 后验 | 核来自用户网络结构；随机初始化协方差沿核训练流传播，不是观测条件化的 GP 后验 |
| moon-certified 的 mlp/cnn/transformer/rnn_lstm | 权重数组前向、softmax(QKᵀ/√d)V、有限模型拟合 | 无限头极限与无限宽规则编译；上述有限算子本身不作为差异 |
| moon-certified/ml/svm、kernel-svm/kernel.mbt | 线性/RBF/多项式等核与 SVM 优化/预测 | 架构诱导 NTK；没有另做 SVM 分类库 |
| flashmoon/flash 和 modelhub/nn/attention | 有限 Q/K/V 张量上的注意力数值推理 | 对随机初始化注意力积分并传播 NTK，输入输出契约不同 |
| nn_ir/opt 的 `optimize_graph`；onnx 的 `compile_model_to_mbt` | 常量提升、恒等消除、Conv/BN 融合、权重处理与推理源码生成 | 生成极限公式和核；没有复制图优化 passes 或 ONNX 推理编译 |
| logicore-code/moongrad 的 `compile_gradient`；lyjttio/moongrad 的 backward | 镜像有限程序图、传播 adjoint、形成有限程序导数 | 分宽度极限下的切线核推导；内部解析协方差微分不是通用 AD 库 |
| BioSeqs/src/nnsvg、BlackBoxOptimization/lib 的 EGO | 基因空间变异的近邻 GP；平方指数 GP 代理和期望改进选点 | 没有这些 GP 应用流程；输入网络架构而非空间基因表或黑盒目标 |
| moon-online-models/kernel_models | 维护有限支持样本、核种类和在线更新状态 | 从网络得到固定 NTK 的核流，不维护在线分类器 |
| floating/interval、moon_floating/libmp/libmpi、rootcover | 通用数值区间、初等函数、约束收缩/区域求解 | 直接依赖 moon_floating；这里只实现网络映射固定点及完整空间雅可比的专用覆盖 |

可核查的近邻未出现“结构与初始化→无限宽 NNGP/分组 NTK→核动力学→初始化临界覆盖”同类核心接口。这个结论只覆盖上述已取得材料。没有排除无文档项目、不可读取模块、未导出的实现或之后发布的新版本；不能把“未发现”改写成“绝对没有”。

## 发布门槛

`results/release-gate.json` 记录实现验收与判重覆盖范围。严格的全站无同类证明仍未满足，因为部分活动条目缺少可解析材料，且全索引扫描不等于逐行审查每个项目。用户已明确要求发布；发布不以绝对新颖证明为条件。

新增功能全部绑定网络无限宽推导，不把“更难”“用了注意力”“能训练”“有核”“有区间算术”当独创证明。后续若发现相同核心功能，应重新评估项目定位。
