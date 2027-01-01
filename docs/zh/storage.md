# 目录结构、文件格式与归档

每个后端、模型和数值配置使用独立的库根目录 `path_green`。[入门示例](first-library.md)中两个库的根目录分别为 `qseis-demo/` 和 `qssp-demo/`。根目录下的 `green_lib_info.json` 记录网格、时间窗、采样和模型信息，读取器依靠它定位并解释二进制记录。移动或归档时应保留整个库的相对目录结构。

## 2027 版推荐的建库方式

[2027 建库接口](api.md)默认直接写入本机字节序的 `float32` 波形流，不含记录标记、时间列或表头。请随库保存时间和几何参数。用 `numpy.fromfile` 读取时，按 C 顺序恢复数组形状。

| 后端 | 每个任务中的文件 | 数组形状 |
| --- | --- | --- |
| QSEIS2027 | `grn_<component>.bin` | `(距离数, 基源数, 采样点数)`。P–SV 基源依次为 `ex, ss, ds, cl`，SH 为 `ss, ds`。 |
| QSSP2027 | 每个保留的矩张量分量和物理分量组合对应一个 `.bin` | `(距离数, 采样点数)`。原生格林函数频谱保持双精度复数格式。 |

[QSEIS2027](qseis2027.md) 延续按深度和距离组划分的目录，FFT 工作数组按时间点数动态分配。[QSSP2027](qssp2027.md) 保留 `GreenSpec`、`GreenFunc` 与六个 RTP 目录。默认的 `basis_mode="spgrn"` 只存独立分量，`"full"` 保留全部分量。缺少该字段的旧库按完整库读取。请保留 JSON 文件，确保程序能区分对称性零道和缺失文件。

以位移为例，mrr、mtt、mpp、mrt 各存 N、Z 两道，mrp、mtp 各存 E 一道，共十道。每道仍按原 `time_reduction` 起点和 float32 顺序写入，读取时再变换为十条 SPGRN 基响应。切换模式重建会替换现有波形。

## 从近距离示例认识库目录

下文的文件大小和示例代码对应[入门示例](first-library.md)中的小型网格。命令行脚本使用另一组距离和采样间隔，文件大小随之改变。入门示例的 QSEIS2027 库包含以下文件。

```text
qseis-demo/
├── green_lib_info.json
├── group_list.pkl
├── noQ.nd
└── 10.00/
    └── 3.00/
        ├── tp_table.bin
        ├── ts_table.bin
        └── 0_0/
            ├── grn.inp
            ├── grn_tr.bin
            ├── grn_tz.bin
            ├── grn_tt.bin
            └── grn_szz.bin
```

`10.00` 和 `3.00` 分别是震源深度与接收深度，单位 km。目录名只保留两位小数，网格设计时应确保格式化后仍然互不相同。`0_0` 中第一个数字是从零开始的距离组编号，第二个数字为偏移编号。QSEIS2027 库的偏移编号为 0。

下表中 `<zs>`、`<zr>` 均表示保留两位小数的深度目录名。各路径都相对于相应库根目录。

| 后端 | 主要目录与用途 |
| --- | --- |
| QSEIS2027 | `<zs>/<zr>/<组号>_<偏移号>/` 内有 `grn.inp` 和各基震源的响应。 |
| QSSP2027 | `GreenSpec/<zs>/<zr>/` 保存频谱。每批首个接收深度的目录还保存 `qssp2027.inp` 和任务日志。`GreenFunc/<zs>/<zr>/<矩张量基>/` 保存波形。库根目录中的 `green_lib_info.json` 记录接收深度批次，`qssp2027_model.dat` 保存传播模型。 |
| EDGRN | `edgrn2/<zr>/` 内有 `edgrn.ss`、`edgrn.ds`、`edgrn.cl` 等静态格林函数。 |
| EDCMP | `edcmp2/<zs>/<zr>/<基编号>/` 保存五组基位错响应，合并后的批量文件位于库根目录。 |

规则距离网格的区间若不能被步长整除，最后一点可能超出请求上限。请按元数据中的实际网格读取。直接按请求上下限调用 `linspace` 可能将整组文件映射到错误的距离。

## 各后端如何保存基响应

### QSEIS2027

QSEIS2027 默认直接写入二进制文件。若选择文本输出，ASCII 文件以基震源命名，例如 `ex.tr`。第一列为时间，其余列依次对应组内各距离。转换后按分量生成 `grn_<分量>.bin`，数据类型为 `float32`，维度顺序为组内距离、基震源、时间。P–SV 分量依次使用 `ex`、`ss`、`ds`、`cl` 四个基震源，SH 分量使用 `ss`、`ds` 两个。最后一组的距离数可能少于 `N_each_group`。

例如入门示例含 3 个距离，每条记录 64 点。`grn_tr.bin` 应有 `3 * 4 * 64 * 4 = 3072` 字节，`grn_tt.bin` 应有 `3 * 2 * 64 * 4 = 1536` 字节。文件大小只能检查维度，不能确定波形是否正确。

```python
import json
from pathlib import Path

from pygrnwang.create_qseis2027_bulk import check_grnlib_qseis2027

root = Path("qseis-demo").resolve()
info = json.loads((root / "green_lib_info.json").read_text(encoding="utf-8"))
print(info["sampling_num"], info["time_window"], info["N_dist"])
print((root / "10.00" / "3.00" / "0_0" / "grn_tr.bin").stat().st_size)
problems = check_grnlib_qseis2027(str(root), check_values=True)
if problems:
    raise RuntimeError("\n".join(problems))
```

QSEIS 的 `sampling_num` 包含时间窗两端。实际间隔可按 `time_window / (sampling_num - 1)` 恢复。新版库把实际间隔写入 `sampling_interval`，请求值另存为 `requested_sampling_interval`。旧库的 `sampling_interval` 可能仍是请求值。

### QSSP2027

六个球坐标矩张量基目录依次为 `mrr`、`mtt`、`mpp`、`mrt`、`mrp`、`mtp`。完整模式保存已选物理量的全部分量，紧凑模式仅存独立分量。默认的二进制文件按接收点、样点的顺序保存 `float32` 数据。原始时间轴由 `time_reduction` 和 `sampling_interval` 确定。

样点数由 `qssp_sampling_num(time_window, sampling_interval)` 按求解器的规则计算。时间窗除以采样间隔后取最近整数，再加 1。恰好半个间隔时向上取整，因此用 Python 的 `round` 推算可能相差一点。

入门示例中，每个位移文件包含 3 个距离、每道 32 个样点，共 384 字节。下面检查 `mrr` 基源的北向位移。给定震源机制后，还需使用[读取器](reading.md)合成实际波形。

```python
from pathlib import Path
import numpy as np

folder = Path("qssp-demo/GreenFunc/10.00/3.00")
north = np.fromfile(folder / "mrr" / "_disp_n.bin", dtype=np.float32)
north = north.reshape(3, 32)
assert np.isfinite(north).all()
print(north.shape, north.nbytes)
```

### EDGRN 和 EDCMP

EDCMP 原始输出为静态表 `hs.disp`、`hs.strain`、`hs.stress`、`hs.tilt`，没有时间轴。转换时移除两列坐标，保存各基的 `float32` 分量数组。普通 `seek_edcmp2` 可读单独的基响应。批量读取 `seek_edcmp2_bulk` 要求根目录存在 `edcmp2_<物理量>.bin`，五维顺序为震源深度、接收深度、基编号、距离、分量，其中基编号维度大小为 5。

串行 EDCMP 建库完成后，如需批量读取，需显式调用 `convert_pd2bin_edcmp2_all(path_green, remove=False)`。转换会检查所需任务是否齐全。详见[静态形变示例](edgrn-edcmp.md)。

## 走时表

| 后端 | 所在目录与格式 |
| --- | --- |
| QSEIS2027 | `<zs>/<zr>/` 下的 `tp_table.bin`、`ts_table.bin`，分别为 P、S 初至。 |
| QSSP2027 | `GreenFunc/<zs>/<zr>/` 下的 `tp_table.bin`、`ts_table.bin`。 |
| SPGRN2020 | `GreenFunc/<zs>/<zr>/` 下的 `tptable.dat`、`tstable.dat`，带 Fortran 记录标记，每个距离含到时、出射角和慢度。慢度单位为 s/m。 |

Python 生成的 `tp_table.bin` 和 `ts_table.bin` 每个距离各存一个 `float32` 秒数。每个文件的字节数应等于实际距离数乘以 4。SPGRN2020 的原生表使用专用读取器，不能与前两种文件互换。

## 转换、复用与归档

- 两个 2027 后端默认使用 `convert_pd2bin=True, remove_pd=True` 直接写入二进制波形。保留转换并设 `remove_pd=False` 可同时保存文本和二进制文件。设 `convert_pd2bin=False` 则只生成文本。QSEIS 逐分量优先读取已有的二进制文件，仅在该文件缺失时回读对应的 ASCII 文件。损坏但仍存在的二进制文件应先检查并重新转换或计算。
- 清理前比较两种格式的代表性记录，核对形状、有限值、首末样点和分量顺序。二进制文件本身不记录所有维度和单位。Fortran 的记录标记和字节序还可能随编译选项变化。优先使用配套转换器与读取器。
- [命令行示例](cli.md)默认将库写入 `examples/output/qseis2027/library/` 或 `examples/output/qssp2027/library/`，也可用 `--output-dir` 更改输出目录。`--reuse` 用于读取已完成、参数匹配的库，并将本次报告另存为 `summary-reuse.json`，保留原 `summary.json`。`.npz` 和 `.png` 是已合成的结果，可能已经裁剪，无法用来替代原始基响应库。
- 归档时保留模型与 `noQ.nd`、输入文件、元数据、走时表、格林函数、软件版本和处理脚本。若路径发生变化，继续建库前需核对输入和元数据中保存的绝对路径。
- `.pkl` 文件保存 Python 序列化的任务分组。加载不可信的 pickle 可能执行代码，仅对自己创建或可信来源的库运行相关建库操作。共享结果时可另附通用数组、文本模型和 JSON 说明，便于独立检查。
