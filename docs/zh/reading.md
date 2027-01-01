# 读取、插值与处理格林函数

格林函数库保存的是若干基震源在深度和距离网格上的响应。读取器先选取或插值基响应，再按震源机制合成，最后按需旋转分量、处理时间轴、滤波和重采样。读库前确认模型、震源时间函数和所需物理量与建库时一致。

## 从一条三分量记录开始

按[入门示例](first-library.md)建立 QSEIS2027 库，在同一工作目录运行下面的代码。`read_syn(method="qseis2027", ...)` 和 `seek_qseis2027` 使用相同的波形约定。`path_green` 指向包含 `green_lib_info.json` 的库根目录。

```python
from pathlib import Path

import numpy as np
from pygrnwang.read_qseis2027 import seek_qseis2027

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

这里的震中距为 30 km，方位角从正北方向顺时针量取 37°。示例关闭时间折合，因此 64 个样点覆盖发震后 0–31.5 s。`wave[0]`、`wave[1]`、`wave[2]` 依次是东、北、向上位移，单位为米。

动态读取器默认 `only_seismograms=True`，只返回形状为 `(分量数, 样点数)` 的波形数组，标量也保留第一维。改为 `False` 后才会返回上述七项。

| 返回值 | 含义 |
| --- | --- |
| `wave` | 处理后的波形，采样率为请求的 `srate`，单位 Hz |
| `table` | 库中最近节点的走时信息，常用键为 `p_onset`、`s_onset`。QSEIS2027 和 QSSP2027 仅在时间处理需要时读取，默认可能为 `None`。 |
| `first_p`、`first_s` | 对请求位置重新计算的 P、S 初至，单位为相对发震时刻的秒。默认 `shift=False` 时两者均为 `None`。 |
| `zs`、`zr`、`distance` | 最近的震源深度、接收深度和震中距，单位 km。插值时也只报告最近节点。 |

## 选择震源机制和物理量

动态接口支持四种 `focal_mechanism` 写法。角度单位为度，地震矩单位为 N·m。

- `[strike, dip, rake]` 对应标量矩为 1 N·m 的双力偶。
- `[M0, strike, dip, rake]` 已按 `M0` 缩放。上例不需再乘 $10^{15}$。
- `[Mnn, Mne, Mnd, Mee, Med, Mdd]` 直接使用北、东、下坐标系中的六个矩张量分量，保留振幅。
- 在上述六分量前添加 `M0` 时，先把非零张量归一化，再按 `M0` 缩放。`M0` 不是矩震级。

| 后端 | `output_type` 和建库要求 |
| --- | --- |
| [QSEIS2027](qseis2027.md) | 五类输出分别控制三分量运动、体积相对变化、应变、应力和旋转。已启用的应变、应力和旋转还可读取相应的速率。 |
| [QSSP2027](qssp2027.md) | 11 个开关分别控制输出文件。要读取某个量，建库时就要启用该量。 |
| [EDGRN / EDCMP](edgrn-edcmp.md) | 返回静态分量，没有时间维。机制会被归一化，需另按地震矩或面积与滑移量缩放。 |

EDCMP 默认 `times_mu=False` 返回单位地震矩响应，乘以实际 `M0` 得到物理结果。使用 `times_mu=True, area_km_sq=A` 时，结果对应面积为 A 平方千米的单位滑移，乘以滑移量（m）即可。两种缩放方式不要叠加。

[入门示例](first-library.md)中的 QSSP2027 库同时启用了位移和应力。以下代码读取 300 km 处的六分量应力（Pa）。32 个样点覆盖相对发震时刻 −8 至 116 s。两个入门示例的距离和频带不同，同一台站的比较条件见[后端对比](backend-comparison.md)。

```python
from pathlib import Path

import numpy as np
from pygrnwang.read_qssp2027 import seek_qssp2027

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

## 查询网格与插值

单点读取默认选择最近点。QSEIS2027 和 QSSP2027 的主读取器可传 `interpolate_type=1`，沿震源深度、接收深度和震中距做三线性插值。只有一个节点的维度直接使用该点。

```python
between = {**query, "dist_km": 22.5}
wave_mid = seek_qseis2027(**between, interpolate_type=1)
```

上例在 15 和 30 km 的基响应之间插值。插值前应确认深度列表升序、请求在实际计算范围内。各读取器对越界的处理并不一致，不能依赖端点截取来外推。走时表仍取最近节点，不对各节点的走时做加权平均。

QSSP2027 点源库中，震中距为零且源台同深的节点具有物理奇异性。即使查询距离大于零，该节点仍可能在插值中获得正权重。此时程序会发出 `RuntimeWarning` 并保留原权重。计算时应选用不包含该节点的插值区间。

不同距离的震相存在走时差。较宽的网格间隔可能使初动变缓或产生虚假波形，尤其是在跨越界面或震相分支变化处。可以单独计算 22.5 km 处的记录，与上例直接对比，检验网格间距是否满足目标频带的需要。

批量静态查询使用 `seek_edcmp2_bulk`。先用 `convert_pd2bin_edcmp2_all` 生成合并网格，再按查询数 N 提供一维位置数组和形状为 `(N, 3)`、`(N, 4)`、`(N, 6)` 或 `(N, 7)` 的机制数组。结果为 `(N, 分量数)`，使用最近节点。

## 分量与旋转

`rotate=True` 时，矢量按 E、N、Z 排列，Z 向上，等同于图中的 U。`rotate=False` 时，矢量按 R、T、Z 排列，R 从震源指向接收点，从上方看 T 位于 R 的逆时针 90° 方向。方位角为 0° 时，R 向北、T 向西。

旋转后的对称张量顺序为 EE、EN、EZ、NN、NZ、ZZ。未旋转时 QSEIS2027 和 QSSP2027 使用以正北为参考的基底，EDCMP 使用 RR、RT、RZ、TT、TZ、ZZ。跨后端比较宜设 `rotate=True`，详见[分量与单位约定](conventions.md)。

低层函数 `rotate_rtz_to_enz` 的角度单位为度。`rotate_symmetric_tensor_series` 使用弧度，接受 `(样点数, 6)`，按 `R.T @ tensor @ R` 旋转。直接处理读取器的 `(6, 样点数)` 结果时需要转置，并确认角度符号。不能把六个张量分量分成两组三分量矢量来旋转。

## 确定时间轴与调整到时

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

## 保存可解释的结果

导出 NPZ、SAC、MiniSEED 或自定义张量表时，同时记录物理量、单位、地震矩、震源机制、接收点位置、分量顺序、采样率、时间起点及其参考时刻、模型、后端版本和处理参数。可参照示例中的 `summary.json` 和[库文件说明](storage.md)保留原始计算信息。
