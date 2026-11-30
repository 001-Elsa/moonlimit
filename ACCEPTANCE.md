# moonlimit 提交验收

本文件为当前发布候选 **0.2.3** 的复现与验收入口。主求解 API 与 0.2.1 相同；0.2.2 补齐安装说明、CI、工具链兼容说明、CLI 路径修复、公开 API 回归与提交材料。

## 环境

- MoonBit 编译器：`1.0.0-rc1+3c0520448`，moon `0.1.20261126`。
- 内置依赖：`CAIMEOX/moon_floating@0.3.1` 的兼容修正版；许可证和用途见 [THIRD_PARTY.md](THIRD_PARTY.md)。
- CLI / 独立验证：Node.js，Python + NumPy；CI 使用 Node 22、Python 3.12、NumPy 2.2.6。
- 0.2.3 修复依赖的 Debug 方法调用，适配 MoonBit 1.0.0-rc1 的在线文档构建；数值算法保持不变。

## 提交前检查

```sh
moon update
moon fmt --check
moon check --target all --deny-warn
moon test --target all --deny-warn
moon info
moon doc
moon package
./validate.sh
```

本机已执行：格式检查、全后端无警告检查、包生成成功；`wasm`、`wasm-gc`、`js`、`native` **各 297 项测试全部通过，共 1,188 项（含内置依赖原有测试；主项目仍为每后端 26 项）**。`all` 指该工具链上述四个默认测试后端，不额外宣称 LLVM 测试结果。

本机 macOS 默认 SDK 27.0 含当前 C 链接器不认识的架构，原生链接首次失败；使用已安装的兼容 SDK 后通过：

```sh
SDKROOT=/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk moon test --target all --deny-warn
```

该设置仅作用于这条命令，不修改系统默认 SDK。Linux CI 无需这一设置。

## 独立数值验收

`./validate.sh` 覆盖显式 JS/Wasm 构建、单元和黑盒测试、CLI 外部目录调用、五项旧格式回归、全部 certified 算例、谱解/RK4、22 类无效输入以及有限宽独立梯度采样。完整运行记录见 `results/validation-receipts.json`；环境和输入哈希由脚本生成，并由 CI 上传。

- 平方损失：独立谱解与 RK4 对照。
- 交叉熵：二元和小读出方差多类算例达标；保留较大方差与严格预算未决反例。
- 临界覆盖：检查参数域无缺口，局部切片含 6 个临界覆盖单元；未决不当作临界。
- 公共 API：对照标量闭式解，验证训练/测试均值和初始化方差。
- 函数适用边界、数学推导与数值包含保证见 [MATH.md](MATH.md)。

## 公开成果和复核入口

- [GitHub](https://github.com/001-Elsa/moonlimit)；约定默认分支 `master`，保留完整历史。
- [GitLink](https://www.gitlink.org.cn/Hzhhhh/moonlimit)；约定默认分支 `master`，代码树与 GitHub 一致，提交身份仅为 `Hzhhhh`。
- [GitHub Actions](https://github.com/001-Elsa/moonlimit/actions/workflows/ci.yml)：检查、全后端测试、打包、独立数值验收，具体执行状态以对应提交的绿色运行结果为准。
- [Mooncakes](https://mooncakes.io/docs/001-Elsa/moonlimit)：当前发布版本由注册表显示，发布成功才视为交付。
- [三场景复现](docs/USE_CASES.md)、[章程逐项核对](docs/HACKATHON_CHECKLIST.md)。

申报书 MD 已按本人提供的信息补齐前置正式字段，其余正文保持原样；历史 PDF 未同步变更，最终以此次指定的 MD 为准。章程人工撰写要求及非绝对新颖性限制仍适用。
