# 读取静态场与动态波形

先按[快速入门](quickstart.md)建立所需的库。`path_green` 指向包含[库元数据](storage.md)的根目录。更换震源机制或在网格范围内增加接收点时，可直接重新读取。

| 格林函数库 | 点源读取函数 | 返回结果 |
| --- | --- | --- |
| {ref}`EDSTAT2027 FULL <quick-edstat>` | `seek_edstat2027` | 四个数组，行对应台站，列对应分量 |
| {ref}`QSEIS2027 <quick-qseis>` | `seek_qseis2027` | 一种物理量，行对应分量，列对应时间样点 |
| {ref}`QSSP2027 <quick-qssp>` | `seek_qssp2027` | 一种物理量，行对应分量，列对应时间样点 |

`read_syn` 可调用两个动态读取器。三种库都能用 [`synthesize_finite_fault`](finite-fault.md) 合成有限断层响应。该接口的位置单位是 km，结果采用东、北、上（ENU）坐标。下面的原生静态读取器使用米和北、东、下（NED）坐标。

## EDSTAT2027 · 多台站静态响应

`edstat-example` 是地表接收的静态库，覆盖 5900–6300 m 的震源深度和 0–10000 m 的水平距离。下例将矩张量源置于相邻两个深度节点的中点，另加一个向上的单力。每个台站返回两个震源的**叠加结果**。

```python
import numpy as np
from pygrnwz.edstat2027 import seek_edstat2027

sources = [
    {"position_m": (0, 0, 6050), "moment_tensor_nm": (0, 1e15, 0, 0, 0, 0)},
    {"position_m": (0, 0, 6100), "force_n": (0, 0, -1e11)},
]
stations = [(0, 0), (3000, 4000), (0, 10000)]
fields = seek_edstat2027("edstat-example", sources, stations)
for name, width in (("disp", 3), ("strain", 6), ("stress", 6), ("tilt", 2)):
    data = fields[name]
    assert data.shape == (len(stations), width)
    assert data.dtype == np.float32 and np.isfinite(data).all()
print(fields["stress"][1])
```

`position_m` 依次给出北向位置、东向位置和深度。每个台站用同一坐标系下的北、东坐标对表示。接收深度由库确定。一个点源可包含 `moment_tensor_nm`（NN、NE、ND、EE、ED、DD，单位 N·m）、`force_n`（N、E、D，单位 N），也可同时包含两者。

| 字段 | 每行的分量顺序 | 单位 |
| --- | --- | --- |
| `disp` | N、E、D | m |
| `strain` | NN、EE、DD、NE、ED、DN | 无量纲，剪切项为张量应变 |
| `stress` | NN、EE、DD、NE、ED、DN | Pa |
| `tilt` | N、E | rad |

`seek_edstat2027` 以内存映射方式打开六张 FULL 表，沿震源深度和水平距离插值，用双精度旋转和累加，返回 `float32`。若距离网格从零开始，二阶方位项的竖向位移在首个径向区间采用二次极限，其余各项采用双线性插值。详见 [EDSTAT2027 数学推导](edstat2027-derivation.md)。

**每个震源与每个台站**的组合都必须在库范围内。深度不同时允许零水平距离。若接收点与点源重合，或插值时该奇异节点有非零权重，读取器会报错。更换接收深度需单独建库。静态场没有时间轴，无需调整走时或滤波。

## QSEIS2027 · 位移与网格信息

在 `qseis-demo` 库中读取震中距 30 km、从正北顺时针量取方位角 37° 的记录。64 个样点覆盖发震后 0–31.5 s，三行依次为东、北、向上位移，单位为米。

```python
from pathlib import Path

import numpy as np
from pygrnwz.read_qseis2027 import seek_qseis2027

library = Path("qseis-demo").resolve()
query = dict(
    path_green=str(library),
    event_depth_km=10.0,
    receiver_depth_km=3.0,
    dist_km=30.0,
    az_deg=37.0,
    focal_mechanism=[1e15, 30.0, 45.0, 90.0],
    srate=2.0,
    output_type="disp",
    rotate=True,
)
wave, table, first_p, first_s, zs, zr, distance = seek_qseis2027(
    **query, only_seismograms=False
)
assert wave.shape == (3, 64) and np.isfinite(wave).all()
assert wave.dtype == np.float32
t = np.arange(wave.shape[-1]) / query["srate"]
print(zs, zr, distance, t[0], t[-1])
```

动态读取器默认 `only_seismograms=True`，只返回形状为 `(分量数, 样点数)` 的波形数组，标量也保留第一维。改为 `False` 后才会返回上述七项。

| 返回值 | 含义 |
| --- | --- |
| `wave` | 处理后的波形，采样率为请求的 `srate`，单位 Hz |
| `table` | 库中最近节点的走时信息，常用键为 `p_onset`、`s_onset`。QSEIS2027 和 QSSP2027 仅在时间处理需要时读取，默认可能为 `None`。 |
| `first_p`、`first_s` | 对请求位置重新计算的 P、S 初至，单位为相对发震时刻的秒。默认 `shift=False` 时两者均为 `None`。 |
| `zs`、`zr`、`distance` | 最近的震源深度、接收深度和震中距，单位 km。插值时也只报告最近节点。 |

[QSEIS2027](qseis2027.md) 的五类输出分别控制三分量运动、体积相对变化、应变、应力和旋转。读取器可由已启用的运动记录求位移、速度和加速度，由已启用的应变、应力和旋转记录求相应的速率。

## QSSP2027 · 单台站应力

[QSSP2027](qssp2027.md) 的 11 个开关单独控制各类输出。若同时需要应力和应力率，建库时应分别启用。`qssp-demo` 库中包含位移和应力。下例读取 300 km 处的六分量应力（Pa），32 个样点覆盖相对发震时刻 −8 至 116 s。

```python
from pathlib import Path

import numpy as np
from pygrnwz.read_qssp2027 import seek_qssp2027

stress = seek_qssp2027(
    path_green=str(Path("qssp-demo").resolve()),
    event_depth_km=10.0, receiver_depth_km=3.0, dist_km=300.0, az_deg=37.0,
    focal_mechanism=[1e15, 30.0, 45.0, 90.0],
    srate=0.25, output_type="stress", rotate=True,
)
assert stress.shape == (6, 32) and stress.dtype == np.float32
assert np.isfinite(stress).all()
time_s = -8.0 + np.arange(stress.shape[-1]) / 0.25
print(time_s[[0, -1]])
```

两个小网格的距离和频带不同。若要采用相同台站和匹配的震源时间函数，请参阅[区域算例对比](backend-comparison.md)。

## 动态波形的网格插值

两个动态单站读取器默认选择最近节点（`interpolate_type=0`）。设 `interpolate_type=1` 时，先沿震源深度、接收深度及震中距对基响应做三线性插值，再合成指定机制的波形。只有一个节点的维度直接使用该点。走时仍取最近节点的值。

沿用 QSEIS2027 示例中的 `query`，在 15 和 30 km 的中点插值。

```python
between = {**query, "dist_km": 22.5}
wave_mid = seek_qseis2027(**between, interpolate_type=1)
```

插值前确认深度列表升序，请求在实际计算范围内。各读取器对越界的处理有差异，不能依赖端点截取来外推。QSSP2027 点源库中，震中距为零且源台同深的节点具有物理奇异性。即使查询距离大于零，该节点仍可能在插值时获得正权重。程序会发出 `RuntimeWarning` 并保留原权重。应选用避开该节点的插值区间。

不同距离的震相存在走时差。较宽的网格间距可能使初动变缓或产生虚假波形，尤其是在跨越界面或震相分支变化处。可单独计算 22.5 km 处的记录，与上例直接对比，检验网格间距是否满足目标频带的需要。

## 震源机制与分量旋转

`focal_mechanism=[M0, strike, dip, rake]` 中地震矩单位为 N·m，角度单位为度。仅给三个角度时标量矩为 1 N·m。直接传入 NED 的六个矩张量分量时保留原始振幅。若在六分量前添加 `M0`，读取器先将非零张量归一化，再按 `M0` 缩放。详见[震源和张量约定](conventions.md)。

`rotate=True` 时，矢量按 E、N、Z 排列，Z 向上，等同于图中的 U。`rotate=False` 时，矢量按 R、T、Z 排列，R 从震源指向接收点，从上方看 T 位于 R 的逆时针 90° 方向。方位角为 0° 时，R 向北、T 向西。

旋转后的对称张量顺序为 EE、EN、EZ、NN、NZ、ZZ。未旋转时 QSEIS2027 和 QSSP2027 使用以正北为参考的基底。跨后端比较宜设 `rotate=True`，详见[分量与单位约定](conventions.md)。

低层函数 `rotate_rtz_to_enz` 的角度单位为度。`rotate_symmetric_tensor_series` 使用弧度，接受 `(样点数, 6)`，按 `R.T @ tensor @ R` 旋转。直接处理读取器的 `(6, 样点数)` 结果时需要转置，并确认角度符号。不能把六个张量分量分成两组三分量矢量来旋转。

## 动态记录起点与到时调整

未平移的第 i 个样点对应 `t_start + i / srate` 秒，i 从 0 开始。`np.arange(n) / srate` 本身只表示相对数组起点的时间。

| 后端 | 原始记录起点 `t_start`（相对于发震时刻） |
| --- | --- |
| QSEIS2027 | `time_reduction_velo` 为正时，取求解器距离除以该速度，否则为 0。地球展平时距离为 `grn_dist * (6371 - zr) / 6371`，`zr` 为所选接收深度，单位 km。 |
| QSSP2027 | `time_reduction`，单位为秒，负值表示发震以前开始。 |

- `before_p=20` 让库中 P 初至位于数组开始后约 20 s，受整数样点舍入影响。绘制相对库中 P 初至的时间轴可近似使用 `np.arange(n) / srate - 20`。
- `pad_zeros=True` 把记录移向发震时刻并在空缺处补零。QSEIS2027 按整数样点移动，QSSP2027 对不足一个样点的偏移做线性插值。它与 `before_p` 互斥。两种操作都保持记录点数，另一端的样点可能被截去。
- `shift=True` 按请求位置重新计算 P、S 到时。默认 `model_name=None` 时优先使用库中的 `noQ.nd`，缺失时用 `ak135`。也可显式指定模型。读取器保持时间窗起点不变，分别平移 P 以前、S 以后的记录，在两到时之间做插值。原始和新 P 到时都必须为有限值。若 S 缺失或 P、S 间隔无法分辨，整条记录仅按 P 的时差平移。

到时调整是一种近似。涉及震相精确测量时，应与目标位置的直接计算对照。`None` 表示没有请求重算，走时计算返回的 `NaN` 则表示未取得可用到时，详见[走时与模型](taup.md)。

## 滤波与重采样

| 参数 | 行为 |
| --- | --- |
| `freq_band=None` 或 `[None, None]` | 不滤波 |
| `[low, high]` | 带通，截止频率单位为 Hz |
| `[low, None]` | 高通 |
| `[None, high]` | 低通 |
| `butter_order=4` | 默认四阶巴特沃斯滤波器 |
| `zero_phase=False` / `True` | 单次因果滤波 / 前后向滤波 |

对上面的 QSEIS2027 查询保留 0.05–0.35 Hz 频带，并将采样率调整为 1 Hz。

```python
filtered = seek_qseis2027(
    **{**query, "srate": 1.0},
    freq_band=[0.05, 0.35],
    butter_order=4,
    zero_phase=True,
)
```

主读取器在原始采样率下滤波，再按需调整时间窗和到时，最后重采样。新旧采样率均为整数时使用多相重采样，其他情况调用信号处理函数。QSEIS2027 会在重采样后完成请求量所需的积分或微分。已经请求 `acce` 时无需再微分。

截止频率应为正，带通时满足 `low < high`。有效频带应低于原始和输出采样率各自的奈奎斯特频率。提高采样率无法恢复求解时缺失的高频。前后向滤波会改变总幅频响应，并要求记录足够长以便填充边界。短记录或突截波形宜留足前后余量，并检查原始波形与边缘振铃。低层 `resample`、`taper` 按单道处理，`filter_butter` 可沿数组最后一维处理多道。

## 导出结果

导出数组时同时记录单位、震源机制、地震矩、台站位置、分量顺序、模型和后端版本。波形还需包含采样率、时间参考、起点和处理参数。{ref}`区域算例 <quick-regional>`同时保存数组、图件和 `summary.json`。
