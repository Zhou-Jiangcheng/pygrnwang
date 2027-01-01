# EDGRN 与 EDCMP 静态形变计算

**分层弹性半空间的静态计算推荐使用 EDGRN 与 EDCMP。**

[EDSTAT2027](edstat2027.md) 用一份输入文件完成建库和合成。需要保留各向同性矩或三分量单力时，请使用其中的 FULL 模式。本页五种位错基元仅张成无迹对称矩张量空间。

已知震源机制和地震矩时，先用 EDGRN 计算分层弹性半空间的静态格林函数表，再由 EDCMP 求出五组基元位错的响应。读取程序按指定机制组合这些响应，得到台站的位移、应变、应力或倾斜。静态结果没有时间轴，也无需设置采样间隔。

数学推导分为两章。[EDGRN](edgrn-derivation.md) 从静力平衡方程推导分层介质中的点位错格林函数，[EDCMP](edcmp-derivation.md) 说明如何由断层几何和滑动求位移、应变、应力与倾斜。

独立的两个可执行程序也支持六表模式。在 EDGRN 输入中将原有输出目录和三个文件名整行替换为 `FULL './'`。在 EDCMP 中使用 [POINTS 震源段](edstat2027.md)，随后分两行写模型选择 `1` 和表目录 `'./'`。使用单份配置或直接调用 Python 时，请选择 EDSTAT2027。

## 运行分层半空间示例

完成[安装](installation.md)后，在仓库根目录运行以下命令。

```console
python examples/edgrn_edcmp.py
```

示例采用 [AK135 教程模型](models.md)的前 24 个数值行。震源深度为 10 km，接收点在地表，方位角为 30°，走向、倾角、滑动角分别为 30°、45°、90°。脚本以 $10^{15}$ N m 的地震矩计算三个距离处的静态位移。

```{figure} ../_static/examples/edgrn_edcmp.png
:alt: 震中距为 30、60、90 km 时的东、北、上三分量静态位移。

横轴为震中距，纵轴为静态位移，单位为米。
```

默认输出目录为 `examples/output/edgrn_edcmp/`。`disp.npz` 中的 `values` 形状为 `(3, 3)`，每行对应一个震中距，每列依次为东、北、上。`distance_km`、`components` 和 `unit` 保存距离、分量名和单位。`disp.png` 是图件，`summary.json` 记录网格、计算环境和结果摘要，`library/` 保留输入与格林函数库。

## 两阶段建库

1. 调用 `pre_process_edgrn2` 写入各接收深度的 `grn.inp`、分组文件、`green_lib_info.json` 和四列 `noQ.nd`，再运行 `create_grnlib_edgrn2_sequential`。
2. 调用 `pre_process_edcmp2` 更新同一份库信息，再运行 `create_grnlib_edcmp2_sequential`。`layered=True` 时，EDCMP 从上一步的 `edgrn.ss`、`edgrn.ds` 和 `edgrn.cl` 取值。
3. 调用 `convert_pd2bin_edcmp2_all(library, remove=False)`，保留原始文本，同时生成每个任务的二进制文件和库根目录中的合并文件。串行和 MPI 计算后需要显式转换才能批量读取。本地并行计算默认执行转换，详见[并行与续算](parallel.md)。

两个预处理器应使用相同的库根目录 `path_green` 和相同的几何网格。深度与距离以 km 输入，程序写入求解器输入文件时换算为 m。

| 参数 | 示例值 | 用途 |
| --- | --- | --- |
| `grn_source_depth_range`、`grn_source_delta_depth` | `[10.0, 11.0]`、`1.0` | 两个震源深度。EDGRN 要求用户指定 2–401 个深度点 |
| `obs_depth_list` | `[0.0]` | 接收深度列表 |
| `grn_dist_range`、`grn_delta_dist` | `[0.0, 120.0]`、`30.0` | 0、30、60、90、120 km。EDGRN 支持 2–10,000 个距离点 |
| `processes_num` | `1` | 各阶段可以分别设置进程数 |
| `wavenumber_sampling_rate` | `12` | EDGRN 波数积分的无量纲过采样系数，支持正小数。正式计算前需检查收敛性 |
| `output_observables` | `(1, 0, 0, 0)` | EDCMP 按位移、应变、应力、倾斜的次序选择输出，1 表示启用 |

**最深震源下方要留出插值空间。** 分层模式下，基元位错是面积为 1 m²、滑动量为 1 m 的矩形。给定深度对应矩形上边缘，倾斜矩形的中心更深。EDGRN 自动向下延伸一个深度步长，示例中内部表格包含 12 km，EDCMP 仍只计算 10 和 11 km。两个预处理器都传入原始范围即可。距离方向也要留出余量，示例查询 30、60、90 km 三个内部节点，避免有限震源在边缘越界。

在均匀半空间模式下，设置 `layered=False`，并用 Pa 指定 `lam` 和 `mu`。此时 EDCMP 用 Okada 的 DC3D0 计算滑动量与面积乘积为 1 m³ 的点源。使用批量预处理接口时，仍需先调用 `pre_process_edgrn2` 初始化库信息，随后可以跳过计算 EDGRN 表的步骤。

## 从基元响应得到物理量

`seek_edcmp2` 和 `seek_edcmp2_bulk` 都会把震源机制归一化到单位标量矩。即使输入 `[M0, strike, dip, rake]`，读取结果也不会自动乘上 `M0`。缩放时从下面两种方法中选择一种。

- **已知地震矩。** 使用默认的 `times_mu=False`，不传面积和滑动量。读取程序将基元响应除以震源层剪切模量，返回单位地震矩的响应。再乘以用 N m 表示的 `M0`。示例显式指定 `model_name` 为库中的四列 `noQ.nd`，以便使用建库模型的剪切模量。默认值为内置的 `ak135fc`。程序不会从 `green_lib_info.json` 获取 `mu`，也不能直接读取六列传播模型。在均匀半空间下，所选模型的剪切模量应与传给 EDCMP 的 `mu` 一致。
- **已知面积和滑动量。** 设置 `times_mu=True` 并传入 `area_km_sq`，将返回结果乘以用 m 表示的滑动量。批量接口可直接传入 `area_km_sq_arr` 和 `slip_m_arr`，两者都接受列表或数组，每次查询各一个值。程序自动将 km² 换算成 m²。此时无需再乘地震矩。

`check_convert_pure_dp=True` 默认把机制投影为双力偶。改为 `False` 后仍会归一化，并用五个偏矩张量基元合成，无法表示独立的各向同性源。详见[震源与分量约定](conventions.md)。

## 文件与分量

EDGRN 表位于 `edgrn2/<接收深度>/`。EDCMP 任务位于 `edcmp2/<震源深度>/<接收深度>/<基元编号>/`，深度以 km 表示并保留两位小数，编号为 0–4。每次查询选择最近的库节点。

- 单点接口 `seek_edcmp2` 优先读取任务目录中的 `<output>.bin`，缺失时读取 `hs.<output>`。
- 批量接口 `seek_edcmp2_bulk` 读取库根目录的 `edcmp2_<output>.bin`。合并文件按震源深度、接收深度、基元编号、距离、分量排列，数值类型为 `float32`。返回数组每行对应一次查询。

读取时用 `output_type` 选择建库时已启用的物理量。下表列出完成物理缩放后的单位，U 表示向上，R 和 T 分别是径向与横向。

| `output_type` | `rotate=True` | `rotate=False` | 单位 |
| --- | --- | --- | --- |
| `disp` | E、N、U | R、T、U | m |
| `strain` | EE、EN、EU、NN、NU、UU | RR、RT、RU、TT、TU、UU | 无量纲 |
| `stress` | EE、EN、EU、NN、NU、UU | RR、RT、RU、TT、TU、UU | Pa |
| `tilt` | E、N | R、T | rad |

若要与动态波形的晚期响应比较，需统一震源归一化和介质假设，检查低频部分是否收敛，并保留足够长的时间窗。任意窗口的最后一个采样点未必代表静态形变。

## 薄层与震源轴线上的接收点

EDGRN 在 $|kh|\le 10^{-3}$ 时使用小参数 P–SV 传播矩阵。这里 $k$ 为水平波数，$h$ 为传播步长。即使地层很厚，震源或接收点靠近界面时也可能产生很短的传播步长。牵引力到位移的换算见[传播矩阵推导](edgrn-derivation.md)。

计算点源正上方或正下方的响应时，EDGRN 的距离网格应从零开始。EDCMP 利用倾滑表中的径向导数恢复[两个方向的倾斜](edcmp-derivation.md)。程序按各子断层中心计算水平距离。Python 分层模式使用边长 1 m 的基元矩形，相对于参考角点的距离为零时，接收点未必在子断层中心的轴线上。

若日志出现 `approximate axis values`，请核对起始半径和参与插值的震源深度。使用首个非零半径或经过替代的样本时，轴线结果仅为近似。点源与接收点完全重合时，解具有奇性。检验方法见[计算验证](validation.md)。

## 复用或重建旧库

更新源码后请重新编译两个程序。若旧 EDGRN 计算可能用过小参数分支，请在新目录中重建格林函数表、重新运行 EDCMP 并生成二进制文件。数值有限也可能存在误差。若已确认原表不受影响，仅需修正轴线倾斜，可保留原表，设置 `check_finished=False` 重跑 EDCMP 并重新转换。表格格式和读取方式保持不变。直接调用均匀半空间解析解的计算不经过这两个分支。

以下代码检查示例库中的分层表、输出和日志。`check_values=True` 还会读取二进制文件，检查是否含有非有限值。

```python
from pathlib import Path

from pygrnwang.create_edgrn_bulk import check_grnlib_edgrn2
from pygrnwang.create_edcmp_bulk import check_grnlib_edcmp2

library = str(Path("examples/output/edgrn_edcmp/library").resolve())
problems = check_grnlib_edgrn2(library)
problems.extend(check_grnlib_edcmp2(library, check_values=True))
for problem in problems:
    print(problem)
```

两个检查函数均返回问题列表。EDGRN 检查器在 `grn.inp` 存在时核对其中的深度点数与表头。EDCMP 检查器仅在合并文件存在时检查该文件，还会查找 `.finished` 和 `.failed` 日志中忽略震源或距离的警告。旧库即使输出行数正确，也可能漏算最深震源。若日志已丢失，仅凭文件长度无法排除此问题。

发现漏算、模型或网格变更时，选择新的 `--output-dir`，重新执行两阶段预处理和计算，再生成合并文件。若警告涉及距离，另行检查水平覆盖范围。自动增加的深度点只扩展垂向网格。路径含空格或使用完整的 401 个震源深度点时，需要更新后的 EDGRN 和 EDCMP 可执行文件。旧版可能在空格处截断路径，或无法容纳第 402 个深度点。

确认模型、几何、输出和计算参数都相同时，可用 `python examples/edgrn_edcmp.py --reuse` 重读结果。

## 完整脚本

```{literalinclude} ../../examples/edgrn_edcmp.py
:language: python
:linenos:
```
