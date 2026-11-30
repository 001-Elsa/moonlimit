# 最终格式逐点验收 · 2026-11-30

项目：桌面 moonbit11月3；模块 hanzhen09/moonlimit 0.2.0。入口 `compile_final_json` / `schema=moonlimit/final-1`。

## 交付判定

五个实现阶段已形成可运行实现和回归证据；结论限于 README/MATH 声明的算子、拓扑极限及齐次固定点分支。不是任意 Transformer 或任意固定点分支求解器。主程序和验证程序均不训练有限宽权重。

| 计划逐点 | 实际实现 | 运行证据 |
| --- | --- | --- |
| 极限语义、分布、缩放、共享、失败假设 | limit_graph.mbt / limit_spec.mbt，拓扑极限与逐节点推导 | final-check.json：22 类无效输入拒绝；有界隐藏分布规则有专门前提 |
| 卷积跨位置相关、残差交叉项 | 节点对缓存；Add 双重求和；共享投影族；循环卷积 | limit_wbtest：a+a=4C、共享权重相减=0、独立 ReLU 非零交叉项、零残差退化 |
| softmax 无限头 NNGP 与分组 NTK | limit_attention / limit_quadrature，Q/K/V/O 与所有上游组 | 混合验收 8 个参数组；单 token/单键退化、正定积分与秩亏回退测试 |
| 一份混合输入生成四项输出 | certified-mixed.json → certified-mixed-result.json | 卷积+非零残差+因果注意力，NNGP、NTK、动力学、单/双参数覆盖齐全 |
| 平方损失、测试预测、初始化随机性与模态 | limit_dynamics：闭式指数、完整协方差、谱包含界 | 独立谱解/RK4最大差 1.25e-16；dynamics-curve.csv 有 21 个时刻 |
| 交叉熵核空间 ODE | limit_cross_entropy：二元与三类，区间截断误差和高斯矩余项 | binary 与 small-readout 达标；各用 16,384 次高斯初始化独立核 RK4 检查；原多类算例保留未决 |
| 固定点与完整空间线性化 | limit_critical：解析协方差微分、固定点括区、谱半径包含 | 已知 ReLU 阈值测试；不使用有限差分作为最终格式证明 |
| 临界区间/临界面覆盖 | 参数盒、未决自适应细分、覆盖保留 | 广域两参数：{'stable_unique_fixed_point': 57, 'budget_undetermined': 130, 'amplifying_on_variance_domain': 67}；局部切片 6 个已认证临界单元 |
| 误差预算、传播、谱与 PSD 检查 | 复用 moon_floating 96-bit 外向区间；精确二进制端点 | 每层对称区间检查、谱包含检查；从核到动力学/临界覆盖保留区间，严格预算输出未决 |
| 高宽度独立对照，无训练 | full-mixed-check.py：独立完整前向/反向 | 梯度有限差分最大误差 1.8e-12；宽度 12/40/128，各 192 次；最终 NNGP RMSE 0.000410046，NTK RMSE 0.00037807 |
| 近邻判重及通用能力复用 | POSITIONING.md / targeted-audit.json / moon.mod | 35 包接口、79 页源码；直接依赖 moon_floating，不复制通用高精度库 |

## 已运行的检查

`moon info`、`moon fmt`、`moon check --deny-warn`；JS 25/25、Wasm 25/25。五个旧格式验证脚本全部通过。最终格式端到端和完整有限宽对照通过。命令返回码与输出记录见 `validation-receipts.json`，完整结果见 `final-check.json` 和 `full-mixed-check.json`。

有限宽 RMSE 不是单调必降：NNGP 在中间宽度略有上升；最高宽度低于最小宽度，NTK 同样下降。采样标准误保留在原始结果，不把经验趋势当数学收敛证明。

## 必须保留的限制和失败结果

- 注意力主达标例使用非零但较小 Q/K 方差。强注意力、较大随机初始化或长时间的包含区间可能过宽；`budget-undetermined-result.json` 和原 `certified-multiclass-result.json` 显式展示失败，不能把这两个结果宣称达标。
- 临界点只在声明的齐次固定点分支研究，但检查该分支上的全部对称空间扰动。放大单元可能没有正固定点；存在性字段独立报告。未决单元没有被标成临界或删除。
- 数值包含保证依赖外部区间库的外向舍入 API 契约；没有完成定理证明器形式化验证。
- 严格判重的发布门槛仍关闭：4028 个活动条目中 279 个未取得可解析说明/接口；全索引扫描也不等于逐项目全部源码审查。不能声称“已保证全站无任何同类”。未执行发布。

所有源码、输入、结果、复算脚本、站内证据和报告都位于桌面 moonbit11月3。旧 `acceptance.md` 是历史 MVP 记录；本文件覆盖旧最终验收结论。
