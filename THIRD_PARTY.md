# 来源、复用与许可证

本仓库以 Apache-2.0 发布（见 [LICENSE](LICENSE)）。项目定位为 MoonBit 原生的神经网络无限宽核分析实现，不是某个已有神经网络库的逐文件移植。不能把通用卷积、ReLU、注意力、核方法或区间运算本身宣称为原创算法；本项目的实现范围和公式见 [MATH.md](MATH.md)，生态差异见 [POSITIONING.md](POSITIONING.md)。

## 直接依赖和验证工具

| 名称 | 来源与许可证 | 使用范围 |
| --- | --- | --- |
| CAIMEOX/moon_floating 0.3.1 | [源码](https://github.com/CAIMEOX/mbmath) · Apache-2.0 | 在 internal/moon_floating 内置 libmp 依赖闭包，保留原许可证，仅修复 Debug 方法兼容性；复用高精度数值、外向舍入和初等函数。未把这部分作为本项目独立贡献。 |
| MoonBit core | [源码](https://github.com/moonbitlang/core) · Apache-2.0 | math、json、env 等标准库接口，由 MoonBit 工具链提供。 |
| NumPy | [源码及许可证](https://github.com/numpy/numpy/blob/main/LICENSE.txt) · BSD-3-Clause，二进制发行版另含其随附第三方声明 | 仅用于独立谱解、RK4 和有限宽采样验证；不参与 MoonBit 主求解、不随本仓库分发。CI 固定为 2.2.6。 |

内置依赖来自 Mooncakes 0.3.1 发布包，保留原发行物的许可证；本仓库没有重新许可第三方代码。分发包含依赖的构建产物时，须一并保留依赖许可证和其附带的 NOTICE。当前直接依赖的许可证可在本地 `internal/moon_floating/LICENSE` 核查。

## 数据、生成文件与 AI 辅助

- `examples/*.json` 是仓库内的合成数值算例，不包含用户训练数据；验证脚本中的随机对照使用固定种子。
- `pkg.generated.mbti` 由 `moon info` 生成；`results/` 中数值记录由运行脚本生成。旧验收记录反映当时版本，最新执行证据以 CI artifacts 为准。
- 开发过程中使用了 AI 辅助代码、测试和说明编写；数学结果以独立检查和适用边界为依据，不以 AI 回答作为正确性证明。
- `outputs/项目申报书/` 中此前由 AI 生成的文稿是参考材料。赛事章程要求申报书人工撰写，不能把这些文件作为“已满足人工撰写”的证据。
- 生态核对所读取的第三方源码属于各自作者；公开仓库仅记录核对结果和来源链接，不将抓取的全量源码作为本项目实现发布。

本说明记录当前可核查的依赖和使用范围，不代替作者对其提供的素材、参赛信息及既往成果来源的确认。
