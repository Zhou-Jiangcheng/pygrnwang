# QSEIS06 三分量波形（已弃用）

```{admonition} 不推荐 · 旧库兼容与迁移
:class: warning

QSEIS06 仍可用于复现已有计算和读取旧库。新项目请使用 [QSEIS2027](qseis2027.md)。迁移时需用新后端重新建库，并核对震源时间函数、空间平滑、边界条件、采样和输出分量。
```

## 近距离位移

在仓库根目录运行以下命令，依次准备水平分层半空间模型、创建输入、串行建库、合成波形并绘图。

```console
python examples/qseis06.py
```

震源深度为 10 km，接收点在地表，震中距为 30、60、90 km，方位角为 30°。走向、倾角、滑动角分别为 30°、45°、90°，标量地震矩为 $10^{15}$ N·m。示例使用模型前 24 行数值记录，关闭地球展平和时间折合。

原始采样间隔为 0.5 s，记录从发震时刻延续到 127.5 s，包含两端共 256 个样点。默认目录 `examples/output/qseis06/` 中包含 `library/`、`disp.npz`、`disp.png` 和 `summary.json`。位移数组按距离、分量、时间排列，形状为 `(3, 3, 256)`。可用 `python examples/qseis06.py --reuse` 重读同一库。

```{figure} ../_static/examples/qseis06.png
:alt: QSEIS06 三个震中距上的东、北、向上位移

近距离位移，单位为米。与 QSEIS2025 近距离示例比较时，后者只保存了前 100 s，需先取相同时间窗。
```

## 区域波形与有效震源时间函数

```console
python examples/qseis06.py --regional
```

震中距改为 300、600、900 km，开启 `flat_earth_transform=True`。震源、接收深度、方位角和模型行数保持不变。库内保留 4092 s 的原始时间窗，采样间隔为 4 s，共 1024 点。示例将发震后 0–1020 s 的 256 个样点保存到 `examples/output/qseis06-regional/`。这里的 `disp.npz` 形状同样为 `(3, 3, 256)`，但时间轴与近距离算例不同。

QSEIS 由采样间隔决定频率范围。此例奈奎斯特频率为 0.125 Hz，该频点置零，最高计算正频率为 `511/4096 = 0.124755859375` Hz。与区域 SPGRN、QSSP 示例比较时，还要核对震源时间函数和原始记录起点。

区域示例使用 `wavelet_type=0` 的自定义矩率函数。`wavelet_duration=16` 表示 16 个原始采样间隔，对应 64 s。描述 0–64 s 脉冲的自定义数组独立取 1024 个样值。目标脉冲为归一化的半正弦平方函数，积分为 1，质心为 32 s。示例写入前乘以 `exp(2*pi*fi*t)` 以补偿数值阻尼，其中 `fi<0`。写入值的积分约为 0.9647094，不能再次归一化。

此时库中保存速度格林函数。读取器收到 `output_type="disp"` 后在完整记录上用 `cumsum * dt` 积分一次，脚本最后裁剪时间窗。重读时使用 `--regional --reuse`。若旧区域库使用的是 `wavelet_type=2`，应在新目录重建。

```{figure} ../_static/examples/qseis06-regional.png
:alt: 300、600、900 km 处的区域位移

从发震时刻到 1020 s 的三分量位移，单位为米。
```

## 建库与读取参数

| 参数 | 含义与检查方法 |
| --- | --- |
| `wavelet_type`、`wavelet_duration` | `pre_process_qseis06` 默认值分别为 1、0，生成速度格林函数，持续时间取两个原始采样间隔。近距离示例用 2、4，即持续 2 s 的平滑阶跃，得到位移格林函数。 |
| `sampling_interval`、`time_window` | 预处理时传入请求间隔和时间窗，单位为秒。实际采样率为 `(sampling_num - 1) / time_window`。旧库也可用该公式恢复。例如 10 s 窗、请求间隔 0.3 s，实际为 34 点，读库用 `srate=3.3` Hz。 |
| `time_reduction_velo` | 默认 0，关闭时间折合。正值单位为 km/s。开启地球展平后，用接收点所在半径上的距离计算折合时间。 |
| `free_surface` | `True` 保留自由表面效应。QSEIS2025 的同一选择写作 `free_surface=0`。 |
| `N_each_group` | 每组距离数。示例取 3，随包求解器的上限为 101。 |
| `wavenumber_sampling_rate`、`slowness_int_algorithm`、`slowness_window`、`anti_alias` | 分别涉及波数采样、慢度积分算法、慢度窗和抗混叠控制。更改频带、距离和深度后需检查收敛性。 |

`seek_qseis06` 按最近的震源深度、接收深度和距离取数，不接受 `interpolate_type`。`output_type` 限于 `disp`、`velo`、`acce`，其他值会触发 `ValueError`。`rotate=True` 返回东、北、向上三个分量。设置 `only_seismograms=False` 可同时获取最近节点信息。默认 `shift=False`，重算到时 `first_p` 和 `first_s` 为 `None`。详见[读取、插值与处理](reading.md)。

## 空间平滑与后端对比

随包 QSEIS06 求解器把高斯平滑半径比固定为 0.05，Python 接口无法关闭。半径等于震源与接收点的空间距离和 `Vp_source/(f+df)` 两者较小值的 0.05 倍。`Vp_source` 为震源层 P 波速度，`f` 为频率，`df` 为频率间隔。计算采用后端模型坐标，波数 `k` 对应的谱乘子为 `exp(-(k*radius)**2/2)`。

[QSEIS2025](qseis2025.md) 的默认区域示例采用相同比值，并提供关闭平滑的点源对照。归档 64 s 脉冲算例中，即使关闭平滑，QSEIS2025 与 SPGRN2020 的三分量相对 L2 差异在三个距离仍分别为 11.493%、17.076%、19.718%。还应考虑模型范围、地球几何和积分方案。

[后端对比](backend-comparison.md) 另用 0.25 s 采样、2 Hz 奈奎斯特频率、1.25 s 有效震源脉冲和 1 km 接收深度。在那组参数下，常规 QSEIS06 与半径比为 0.05 的 QSEIS2025 保存的位移数组逐位相同。对比中的 QSEIS06 点源使用单独编译的 `rd2r=0` 版本，不能通过本页命令选择。

## 有限差分应变率与应力率

这两个高级接口需要独立建库。普通矢量库缺少空间差分所需的偏移样点。

1. 用 `pre_process_qseis06_strain_rate` 代替普通预处理，另选库目录。使用默认 `wavelet_type=1` 的速度格林函数。指定 `diff_accu_order` 为 2、4、6 或 8，默认 4。
2. 径向步长为所选网格距离乘以 `k_dr`，默认 `k_dr=0.001`。零震中距会使步长为零。埋置接收点还需深度方向的偏移样点，`dz` 默认为 0.1 km。检查差分点是否超出地表或跨越材料界面。地表接收点使用自由表面条件。
3. 运行 QSEIS06 建库函数，保留各距离组的中心与偏移任务。用 `seek_qseis06_strain_rate_diff` 或 `seek_qseis06_stress_rate_diff` 读取。应力率计算使用四列 `noQ.nd` 中接收深度附近的弹性参数。

读取器直接求空间导数。对速度求导得到应变率和应力率，对 `wavelet_type=2` 库的位移求导得到应变和应力。解释结果前应改变步长和阶数检验收敛，并用已知方向的独立计算核对旋转符号。差分接口使用 `-az_deg`，QSEIS2025 直接张量接口使用 `+az_deg`。

普通组目录以 `_0` 结尾，差分库还有其他偏移编号。串行和本地并行建库默认可转换为 `float32` 二进制文件。读取器按分量选择已有的二进制文件，缺失时回读相应 ASCII 文件。示例设置 `remove_pd=False` 保留两种格式。归档时同时保存[元数据、模型和走时表](storage.md)。

## 完整示例

```{literalinclude} ../../examples/qseis06.py
:language: python
:caption: QSEIS06 近距离与区域位移示例
```
