# 格林函数库的目录与文件格式

为不同后端、地球模型和数值配置分别建立独立的库根目录。[快速入门](quickstart.md)使用以下相对于工作目录的路径。

| 后端 | 库根目录 | 元数据 | Python 读取的数据 |
| --- | --- | --- | --- |
| {ref}`EDSTAT2027 FULL <quick-edstat>` | `edstat-example/` | `edstat2027.json` | 六张 `.npy` 表 |
| {ref}`QSEIS2027 <quick-qseis>` | `qseis-demo/` | `green_lib_info.json` | 每个距离组按物理分量存放波形 |
| {ref}`QSSP2027 <quick-qssp>` | `qssp-demo/` | `green_lib_info.json` | 按保留的矩张量基源与物理分量存放波形 |

## EDSTAT2027 · 静态响应表

对于早期 EDSTAT2027 静态库，请使用更新后的求解器重新建库。新 FULL 库的 `edstat2027.json` 应包含 `"quadrature_revision": 2`，仅修改表头无法修正旧表的远场误差。

每个 FULL 库固定一个接收深度。`run_edstat2027` 写入 `edstat2027.inp`，运行 Fortran，将六张 `edgrn.*` 文本表转换为小端字节序的 `float32` NumPy 数组。全部六张表通过转换检查后，程序才写入元数据。`seek_edstat2027` 读取 JSON 和数组。若还需独立运行 Fortran 做震源合成，请保留文本表。

网格的九个数值依次为距离节点数及上下限、震源深度节点数及上下限、接收深度、接收层的两个拉梅常数。长度单位为米，模量单位为 Pa。数组的三个维度依次是**震源深度、水平距离、物理量**。

| 数据表 | 震源类型 | 每个节点的字段数 |
| --- | --- | ---: |
| `mss.npy`、`mds.npy` | 水平与垂直剪切矩 | 10 |
| `mcl.npy`、`iso.npy` | 垂直补偿偶极子和各向同性矩 | 7 |
| `fz.npy` | 垂直单力 | 7 |
| `fx.npy` | 水平单力 | 10 |

```python
from pathlib import Path
import json
import numpy as np

root = Path("edstat-example")
meta = json.loads((root / "edstat2027.json").read_text(encoding="utf-8"))
assert meta["format"] == "EDSTAT2027-FULL-1"
nr, r0, r1, nz, z0, z1, zr, lam, mu = meta["grid"]
assert (nr, r0, r1, nz, z0, z1, zr) == (101, 0, 10000, 5, 5900, 6300, 0)
widths = {"mss": 10, "mds": 10, "mcl": 7, "iso": 7, "fz": 7, "fx": 10}
for name, width in widths.items():
    a = np.load(root / f"{name}.npy", mmap_mode="r", allow_pickle=False)
    assert a.shape == (nz, nr, width) and a.dtype == np.dtype("<f4")
    assert np.isfinite(a).all()
    print(name, a.shape, a.nbytes)
```

六张表的数组数据共占 `5 × 101 × 51 × 4 = 103020` 字节，另有 NumPy 文件头。`.npy` 文件头记录了形状和数据类型，可直接用 `np.load` 打开。大库逐项检查非有限值会增加磁盘读取量。各径向函数及其方位权重见[静态数学推导](edstat2027-derivation.md)。

SHEAR 为剪切位错建立三张文本表（`edgrn.ss`、`edgrn.ds`、`edgrn.cl`）。OKADA 直接计算解析解，无需建表。这两种模式使用 [`run_edstat2027`](edstat2027.md)。

## QSEIS2027 · 距离分组

两个动态后端的深度目录名均以 km 为单位，保留两位小数。设计网格时应保证格式化后的深度互不相同。读取时以实际采样间隔和网格为准。若请求的距离区间不能被步长整除，最后一个节点可能超出请求上限。

QSEIS2027 在根目录写入 `group_list.pkl`。每个 `<震源深度>/<接收深度>/` 目录下的 `0_0/` 是第一个距离组。每组包含 `grn.inp` 和 `grn_<分量>.bin`。最后一组的距离数可能少于 `N_each_group`。

默认的动态波形文件是本机字节序的 `float32` 数据流，不含文件头，按 C 顺序排列。QSEIS2027 的三个维度依次是**距离、基源、时间**。P–SV 基源依次为 `ex, ss, ds, cl`，SH 基源依次为 `ss, ds`。小网格示例有 3 个距离、每道 64 个样点，因此 `grn_tr.bin` 占 3072 字节，`grn_tt.bin` 占 1536 字节。

```python
import json
from pathlib import Path

from pygrnwz.create_qseis2027_bulk import check_grnlib_qseis2027

root = Path("qseis-demo").resolve()
info = json.loads((root / "green_lib_info.json").read_text(encoding="utf-8"))
print(info["sampling_num"], info["time_window"], info["N_dist"])
print((root / "10.00" / "3.00" / "0_0" / "grn_tr.bin").stat().st_size)
problems = check_grnlib_qseis2027(str(root), check_values=True)
if problems:
    raise RuntimeError("\n".join(problems))
```

采样点数包含时间窗两端，实际间隔为 `time_window / (sampling_num - 1)`。建库程序把实际间隔写入 `sampling_interval`，将请求值另存为 `requested_sampling_interval`。

## QSSP2027 · 频谱与波形

- `qssp2027_model.dat` 保存传播模型，`green_lib_info.json` 记录接收深度批次。
- `GreenSpec/<震源深度>/<接收深度>/` 保存双精度复数频谱。每批首个接收深度的目录还保存 `qssp2027.inp` 和任务日志。
- `GreenFunc/<震源深度>/<接收深度>/<矩张量基>/` 保存按**距离、时间**排列的波形。每个样点占 4 字节，原始记录起点为 `time_reduction`，单位为秒。

默认 `basis_mode="spgrn"` 省略对称性为零的分量。以位移为例，`mrr`、`mtt`、`mpp` 和 `mrt` 各存 N、Z 两道，`mrp` 和 `mtp` 各存 E 一道。[读取器](reading.md)将这十道记录变换为独立基。`"full"` 模式保留全部 18 道位移响应。缺少模式字段的库按完整库读取。切换模式重建会替换已有波形。

求解器对 `time_window / sampling_interval` 取最近整数再加 1，恰好半个间隔时向上取整。小网格示例中，每个位移文件含 3 个距离，每道 32 个样点，共 384 字节。下面在合成指定震源前检查 `mrr` 基源的北向位移。

```python
from pathlib import Path
import numpy as np

folder = Path("qssp-demo/GreenFunc/10.00/3.00")
north = np.fromfile(folder / "mrr" / "_disp_n.bin", dtype=np.float32)
north = north.reshape(3, 32)
assert np.isfinite(north).all()
print(north.shape, north.nbytes)
```

## 动态走时表与输出格式

两个动态库均保留 `noQ.nd` 用于[计算走时](taup.md)。`tp_table.bin` 和 `ts_table.bin` 为每个采样距离各保存一个 `float32` 到时，单位为秒。QSEIS2027 的走时表位于 `<震源深度>/<接收深度>/` 下，QSSP2027 则存放在 `GreenFunc/<震源深度>/<接收深度>/` 下。

| 动态建库选项 | 波形格式 |
| --- | --- |
| `convert_pd2bin=True, remove_pd=True`（默认） | Fortran 直接写二进制波形 |
| `convert_pd2bin=True, remove_pd=False` | 保留文本并转换为二进制 |
| `convert_pd2bin=False` | 仅输出文本 |

QSEIS2027 的文本文件（如 `ex.tr`）第一列为时间，后续各列对应接收点。读取器逐分量优先读取二进制文件，缺失时回读对应文本。清理中间文件前应核对文件大小、有限值和代表性波形。

## 归档与复用

请一并保存模型、求解器输入、元数据、表格、基响应、软件版本和处理脚本。移动库后请在[续算](parallel.md)前核对绝对路径。由于加载 pickle 可能执行 Python 代码，请仅从可信的库加载任务列表。

{ref}`区域算例 <quick-regional>`默认将库写入 `examples/output/qseis2027/library/` 和 `examples/output/qssp2027/library/`，其网格和采样与上面的小型示例不同。脚本在库的同级目录写入合成数组、图件和 `summary.json`。可用 `--output-dir` 更换输出目录，或用 `--reuse` 读取已完成的库并生成 `summary-reuse.json`。如需计算新震源，请保留原始格林函数库。
