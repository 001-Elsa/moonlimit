"""Build a standalone, offline acceptance report from recorded solver results."""
import json,html,csv,collections
from pathlib import Path
R=Path(__file__).resolve().parents[1];results=R/'results'
read=lambda n:json.loads((results/n).read_text())
m=read('certified-mixed-result.json');v=read('full-mixed-check.json');tests=read('final-check.json');audit=read('release-gate.json');curve=read('dynamics-curve-result.json');slice_=read('certified-critical-slice-result.json')
assert tests['status']=='PASS'
with (results/'dynamics-curve.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['time','train_mean','test_mean','train_variance','test_variance','train_expected_loss','mean_max_interval_width'])
 for p in curve['dynamics']['points']:w.writerow([p['time'],*[x['estimate'] for x in p['mean']],p['covariance'][0][0]['estimate'],p['covariance'][1][1]['estimate'],p['train_expected_loss'][0]['estimate'],max(x['width_estimate']for x in p['mean'])])
def plot_curves():
 W,H=660,260;x=lambda t:55+t/2*560;y=lambda val:220-val*350
 parts=[f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="训练与测试预测均值随时间变化">','<path d="M55 20V220H625" fill="none" stroke="#9faaba"/>']
 for t in [0,.5,1,1.5,2]:parts.append(f'<text x="{x(t)}" y="243" text-anchor="middle">{t}</text>')
 for val in [0,.2,.4]:parts.append(f'<text x="45" y="{y(val)+4}" text-anchor="end">{val}</text>')
 for i,color,label in [(0,'#007d76','训练'),(1,'#ba5710','测试')]:
  pts=curve['dynamics']['points'];points=' '.join(f'{x(p["time"]):.3f},{y(p["mean"][i]["estimate"]):.3f}'for p in pts)
  parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.5"/>')
  for p in pts:parts.append(f'<circle cx="{x(p["time"])}" cy="{y(p["mean"][i]["estimate"])}" r="2" fill="{color}"/>')
  parts.append(f'<text x="{390+i*85}" y="30" fill="{color}">{label}均值</text>')
 parts.append('<text x="610" y="258">时间</text></svg>');return ''.join(parts)
colors={'stable_unique_fixed_point':'#75c6b4','critical_fixed_point_cover':'#cf9640','amplifying_on_variance_domain':'#d7746e','budget_undetermined':'#c9cdd3'}
def surface(r):
 cells=r['critical']['two_parameter_surface_cover'];bounds=lambda x:(x['estimate']-x['width_estimate']/2,x['estimate']+x['width_estimate']/2)
 xs=[bounds(c['feature_scale'])for c in cells];ys=[bounds(c['attention_scale'])for c in cells];xl=min(x[0]for x in xs);xh=max(x[1]for x in xs);yl=min(y[0]for y in ys);yh=max(y[1]for y in ys)
 px=lambda x:60+500*(x-xl)/(xh-xl);py=lambda y:235-200*(y-yl)/(yh-yl)
 s=['<svg viewBox="0 0 640 280" role="img" aria-label="初始化参数区域覆盖">']
 for c,x,y in zip(cells,xs,ys):s.append(f'<rect x="{px(x[0])}" y="{py(y[1])}" width="{px(x[1])-px(x[0])}" height="{py(y[0])-py(y[1])}" fill="{colors[c["status"]]}" stroke="white" stroke-width=".4"><title>{html.escape(c["status"])}; feature={x}; attention={y}</title></rect>')
 s.extend([f'<text x="60" y="255">{xl:g}</text>',f'<text x="535" y="255">{xh:g}</text>',f'<text x="5" y="42">{yh:g}</text>',f'<text x="5" y="235">{yl:g}</text>','<text x="215" y="275">普通投影方差倍率</text>','<text x="60" y="20">注意力 V/O 方差倍率</text>','</svg>']);return ''.join(s)
def kernel(k):
 return '<table>'+''.join('<tr>'+''.join(f'<td>{c["estimate"]:.7f}<small>区间全宽 {c["width_estimate"]:.2g}</small></td>'for c in row)+'</tr>'for row in m['output_kernels'][k])+'</table>'
counts=collections.Counter(c['status']for c in m['critical']['two_parameter_surface_cover']);critical_count=sum(c['status']=='critical_fixed_point_cover'for c in slice_['critical']['two_parameter_surface_cover'])
fd=max(v['finite_difference_max_errors'].values());last=v['convergence'][-1]
md=f'''# 最终格式逐点验收 · 2026-11-30

项目：桌面 moonbit11月3；模块 001-Elsa/moonlimit 0.2.0。入口 `compile_final_json` / `schema=moonlimit/final-1`。

## 交付判定

五个实现阶段已形成可运行实现和回归证据；结论限于 README/MATH 声明的算子、拓扑极限及齐次固定点分支。不是任意 Transformer 或任意固定点分支求解器。主程序和验证程序均不训练有限宽权重。

| 计划逐点 | 实际实现 | 运行证据 |
| --- | --- | --- |
| 极限语义、分布、缩放、共享、失败假设 | limit_graph.mbt / limit_spec.mbt，拓扑极限与逐节点推导 | final-check.json：{len(tests['invalid_cases_rejected'])} 类无效输入拒绝；有界隐藏分布规则有专门前提 |
| 卷积跨位置相关、残差交叉项 | 节点对缓存；Add 双重求和；共享投影族；循环卷积 | limit_wbtest：a+a=4C、共享权重相减=0、独立 ReLU 非零交叉项、零残差退化 |
| softmax 无限头 NNGP 与分组 NTK | limit_attention / limit_quadrature，Q/K/V/O 与所有上游组 | 混合验收 8 个参数组；单 token/单键退化、正定积分与秩亏回退测试 |
| 一份混合输入生成四项输出 | certified-mixed.json → certified-mixed-result.json | 卷积+非零残差+因果注意力，NNGP、NTK、动力学、单/双参数覆盖齐全 |
| 平方损失、测试预测、初始化随机性与模态 | limit_dynamics：闭式指数、完整协方差、谱包含界 | 独立谱解/RK4最大差 {max(x['rk4_vs_spectral_max_error']for x in tests['squared_spectral_and_rk4']):.3g}；dynamics-curve.csv 有 21 个时刻 |
| 交叉熵核空间 ODE | limit_cross_entropy：二元与三类，区间截断误差和高斯矩余项 | binary 与 small-readout 达标；各用 16,384 次高斯初始化独立核 RK4 检查；原多类算例保留未决 |
| 固定点与完整空间线性化 | limit_critical：解析协方差微分、固定点括区、谱半径包含 | 已知 ReLU 阈值测试；不使用有限差分作为最终格式证明 |
| 临界区间/临界面覆盖 | 参数盒、未决自适应细分、覆盖保留 | 广域两参数：{dict(counts)}；局部切片 {critical_count} 个已认证临界单元 |
| 误差预算、传播、谱与 PSD 检查 | 复用 moon_floating 96-bit 外向区间；精确二进制端点 | 每层对称区间检查、谱包含检查；从核到动力学/临界覆盖保留区间，严格预算输出未决 |
| 高宽度独立对照，无训练 | full-mixed-check.py：独立完整前向/反向 | 梯度有限差分最大误差 {fd:.3g}；宽度 12/40/128，各 192 次；最终 NNGP RMSE {last['covariance_rmse']:.6g}，NTK RMSE {last['ntk_rmse']:.6g} |
| 近邻判重及通用能力复用 | POSITIONING.md / targeted-audit.json / moon.mod | {audit['targeted_package_interfaces']} 包接口、{audit['targeted_source_pages']} 页源码；直接依赖 moon_floating，不复制通用高精度库 |

## 已运行的检查

`moon info`、`moon fmt`、`moon check --deny-warn`；JS 25/25、Wasm 25/25。五个旧格式验证脚本全部通过。最终格式端到端和完整有限宽对照通过。命令返回码与输出记录见 `validation-receipts.json`，完整结果见 `final-check.json` 和 `full-mixed-check.json`。

有限宽 RMSE 不是单调必降：NNGP 在中间宽度略有上升；最高宽度低于最小宽度，NTK 同样下降。采样标准误保留在原始结果，不把经验趋势当数学收敛证明。

## 必须保留的限制和失败结果

- 注意力主达标例使用非零但较小 Q/K 方差。强注意力、较大随机初始化或长时间的包含区间可能过宽；`budget-undetermined-result.json` 和原 `certified-multiclass-result.json` 显式展示失败，不能把这两个结果宣称达标。
- 临界点只在声明的齐次固定点分支研究，但检查该分支上的全部对称空间扰动。放大单元可能没有正固定点；存在性字段独立报告。未决单元没有被标成临界或删除。
- 数值包含保证依赖外部区间库的外向舍入 API 契约；没有完成定理证明器形式化验证。
- 严格判重的发布门槛仍关闭：{audit['active_modules']} 个活动条目中 {audit['unreadable_active_entries']} 个未取得可解析说明/接口；全索引扫描也不等于逐项目全部源码审查。不能声称“已保证全站无任何同类”。未执行发布。

所有源码、输入、结果、复算脚本、站内证据和报告都位于桌面 moonbit11月3。旧 `acceptance.md` 是历史 MVP 记录；本文件覆盖旧最终验收结论。
'''
(results/'acceptance-2026-11-30.md').write_text(md)
body=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>moonlimit 最终格式验收</title><style>body{{font:16px/1.65 system-ui,sans-serif;color:#233345;background:#f2f5f7;max-width:1060px;margin:auto;padding:32px}}h1{{font-size:32px}}h2{{font-size:22px;margin-top:0}}article{{background:white;padding:26px;margin:20px 0;border-radius:14px}}.grid{{display:grid;grid-template-columns:1fr 1fr;gap:22px}}small{{display:block;color:#64748b;font-size:12px}}table{{border-collapse:collapse;width:100%}}td,th{{padding:12px;border-bottom:1px solid #e5e9ee;text-align:left}}svg{{width:100%;font:12px system-ui}}.tag{{display:inline-block;background:#d9f0e9;padding:4px 12px;border-radius:20px}}.warn{{background:#fff0d8}}@media(max-width:720px){{.grid{{grid-template-columns:1fr}}body{{padding:16px}}}}</style><header><small>MOONLIMIT · 0.2.0 · 2026-11-30</small><h1>从网络结构计算无限宽极限</h1><p>卷积 + 非零残差 + 因果 softmax 注意力，同一输入输出两个核、核空间动力学与初始化临界区域。全过程没有有限宽参数训练。</p><span class="tag">实现回归通过</span> <span class="tag warn">严格判重发布门槛关闭</span></header><article><h2>已落实的五个阶段</h2><p>① 极限语义和逐层推导　② NNGP / 分组 NTK　③ 平方损失、二元和多类交叉熵动力学　④ 固定点、完整空间雅可比及参数覆盖　⑤ 贯穿流程的数值包含界。</p><p>支持范围：拓扑宽度极限、无限头且单头维度固定、ReLU/循环 Conv1D/逐点线性/均值池化/分支相加/掩码注意力；临界分析限定在声明的齐次固定点分支。</p></article><div class="grid"><article><h2>NNGP 输出核</h2>{kernel('nngp')}</article><article><h2>NTK 输出核</h2>{kernel('ntk')}</article></div><article><h2>核空间训练动力学</h2>{plot_curves()}<p>图为 21 个指定时刻的区间中点连线，精确上下界保存在 JSON，曲线数据见 CSV。训练与测试输出的初始化协方差随动力学一并传播。</p></article><div class="grid"><article><h2>广域初始化覆盖</h2>{surface(m)}</article><article><h2>局部临界面切片</h2>{surface(slice_)}</article></div><article><p>绿色：稳定固定点；橙色：已认证临界覆盖；红色：方差域上的放大；灰色：预算内未判定。灰色不是临界点。当前局部切片有 {critical_count} 个临界覆盖单元。</p><p>每格保留固定点存在性、方差域、解析空间雅可比与谱半径区间。全域覆盖检查已通过。</p></article><article><h2>验证证据</h2><table><tr><th>检查</th><th>结果</th></tr><tr><td>MoonBit JS / Wasm</td><td>25 / 25，各后端全部通过</td></tr><tr><td>不适用输入</td><td>{len(tests['invalid_cases_rejected'])} 类正确拒绝</td></tr><tr><td>有限宽独立梯度差分</td><td>最大误差 {fd:.3g}</td></tr><tr><td>宽度 128 的 NNGP / NTK RMSE</td><td>{last['covariance_rmse']:.6g} / {last['ntk_rmse']:.6g}</td></tr><tr><td>二元/多类随机初始化对照</td><td>各 16,384 次独立核空间采样验证</td></tr></table></article><article><h2>失败结果没有被隐藏</h2><p>强 Q/K 与严格预算、原始较大读出方差的多分类实例均报告未决。较小读出方差的多分类实例才达到本次门槛。包含界依赖 moon_floating 的外向舍入契约，不是定理证明器形式化验证。</p><h2>判重证据的实际边界</h2><p>索引 {audit['index_modules']} 个条目，活动条目 {audit['active_modules']} 个。取得 {audit['public_materials_fetched']} 个公开包清单；定向读取 {audit['targeted_package_interfaces']} 个包接口、{audit['targeted_source_pages']} 页源码。{audit['unreadable_active_entries']} 个活动条目仍缺少可解析材料，全站全部源码语义审查未完成。因此不承诺绝对无同类，发布门槛关闭。</p></article><footer><p>完整逐点记录：acceptance-2026-11-30.md。数学依据：MATH.md。源码、复算脚本、精确区间 JSON 和站内原始证据均保存在桌面 moonbit11月3。</p></footer></html>'''
(results/'验收报告.html').write_text(body)
print('Wrote acceptance, offline HTML, and curve CSV.')
