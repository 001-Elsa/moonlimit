- 参赛者姓名：韩桢
- 联系电话：17889572851
- 联系邮箱：766903826@qq.com
- GitHub 仓库链接：https://github.com/001-Elsa/moonlimit
- GitLink 仓库链接：https://www.gitlink.org.cn/Hzhhhh/moonlimit
- Mooncakes.io 链接：https://mooncakes.io/docs/001-Elsa/moonlimit

# moonlimit 申报参考稿

## 神经网络无限宽极限编译器

已发布版本：0.2.1　｜　开发语言：MoonBit　｜　开源协议：Apache-2.0

## 一、方向、需求与原创说明

申报方向：新生态项目建设；项目类别：科学计算与神经网络理论分析库。研究者需要从结构和初始化分析训练行为，而常见有限宽框架依赖具体权重训练，通用 GP 又通常使用预设核。moonlimit 以 MoonBit 原生实现架构诱导的无限宽核分析，复用 moon_floating 0.3.1（Apache-2.0）提供区间运算；不是现有神经网络库的逐文件移植。依赖来源：https://github.com/CAIMEOX/mbmath。

## 二、三个完整使用场景

① 回归与教学：输入卷积、残差、因果注意力图及训练／测试样本，推导 NNGP 与分组 NTK，再生成平方损失训练轨迹；使用 certified-mixed.json，验收核与动力学精度状态，并以独立谱解／RK4 对照。

② 分类研究：输入类别标签、初始化方差和时间点，以区间核 ODE 分析二元／多类交叉熵的预测均值、方差和期望损失；使用 certified-binary 与 certified-multiclass-small-readout 两例，对照高斯初始化采样，保留较大方差未达标反例。

③ 初始化分析：输入重复块、方差倍率范围及固定点方差域，生成稳定、临界、放大与未决区域；使用 certified-critical-slice.json，核查局部 6 个临界覆盖单元及覆盖完整性。三个场景均可替换合法结构和数据，详见 docs/USE_CASES.md。

## 三、核心交付与实现路径

已交付 JSON 编译接口与 CLI：支持循环 Conv1D、线性层、ReLU、残差、均值池化和掩码注意力，保留跨位置与共享分支交叉项；输出 NNGP、参数组 NTK、三类损失的核动力学、单／双参数临界覆盖及误差记录。主求解器使用 MoonBit；平方损失采用矩阵指数，交叉熵采用区间 ODE，临界分析使用解析协方差微分与谱包含界。NumPy 只作独立验证。

## 四、生态差异、验收与边界

核心增量是“结构与初始化 → 无限宽核 → 核动力学 → 临界覆盖”的连贯接口，不把已有基础算子作为创新。已核对近邻材料中未见同类完整链路，不能据此宣称全站唯一。现有包版本 0.2.1；最新本地 JS／Wasm 各 26／26 测试通过，22 类错误输入拒绝，附独立数值验证与 CI。限定拓扑无限宽／无限头、固定单头维度及齐次固定点分支；不做通用有限宽训练或任意 Transformer。预算不足明确未决，包含界不是形式化证明。后续优化积分收窄及可复用实例。

## 五、申报状态与填写要求

个人参赛；本人确认已报名并入群，本项目此前未参赛获得支持。本页为 AI 辅助整理的事实参考稿：章程要求“申报书务必人工撰写”，最终申报须由本人理解并自行撰写，按报名信息填写姓名与联系方式。本稿不作为人工撰写已完成的证明。

## 六、开源成果

- [GitLink · Hzhhhh](https://www.gitlink.org.cn/Hzhhhh/moonlimit)
- [GitHub](https://github.com/001-Elsa/moonlimit)
- [Mooncakes](https://mooncakes.io/docs/001-Elsa/moonlimit)

申报日期：2026年11月30日
