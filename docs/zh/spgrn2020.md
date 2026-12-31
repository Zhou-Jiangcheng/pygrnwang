# SPGRN2020 的 P 波参考时间窗

**不推荐**使用 SPGRN2020 开展新计算。新建球形地球库请使用 [QSSP2027](qssp2027.md)。本页保留旧版流程，供复现已有计算。

SPGRN2020 在径向分层球形地球中计算波形，适合建立位移、速度和加速度库。
各台站以直达 P 波到时为参考设置记录起点，原生走时表还提供 P、S 的出射角和慢度。
读取时要区分**建库时的提前量**、**每道实际起点**和**读取时指定的时间窗**。

## 运行示例

完成[安装](installation.md)后，在仓库根目录执行下列命令。首次运行会串行计算频谱和格林函数。

```console
python examples/spgrn2020.py
```

示例采用[共同模型和震源参数](backends.md)，震源深度 10 km，地表接收，距离为 300、600、900 km。
脚本读取建库完成后写入 `green_lib_info.json` 的实际距离和原始记录头中的时间，再绘制三分量位移。

```{figure} ../_static/examples/spgrn2020.png
:alt: SPGRN2020 在 300、600 和 900 km 处的东、北、上三分量位移。

位移单位为 m。横轴为相对发震时刻的秒数，各道曲线按原生记录起点绘制。
```

输出位于 `examples/output/spgrn2020/`。`disp.npz` 中的 `values` 形状为 `(3, 3, 256)`，
三个轴依次为距离、东/北/上分量和采样点。`time_s` 为每个距离单独保存时间坐标。
`disp.png` 是对应的图，`summary.json` 记录模型、参数、起点、输出检查和运行时间。
若已建好相同参数的库，可再次执行 `python examples/spgrn2020.py --reuse`。

## 设置模型、频谱和输出网格

`pre_process_spgrn2020` 写入模型、任务列表和输入文件。示例随后执行
`create_grnlib_spgrn2020_sequential`，多进程和 MPI 的用法见[并行与续算](parallel.md)。

| 参数 | 示例取值 | 含义 |
| --- | --- | --- |
| `path_nd`、`earth_model_layer_num` | 六列 ND 模型、`None` | 使用完整的径向分层模型 |
| `spec_time_window`、`time_window` | 4092 s、1020 s | 分别控制频谱计算和输出时长，频谱计算要覆盖输出窗 |
| `sampling_interval`、`max_frequency` | 4 s、0.125 Hz | 上限取该采样间隔的 Nyquist 频率，输出含首尾共 256 点 |
| `source_duration`、`source_radius` | 64 s、0 km | 平方正弦矩率脉冲和点源 |
| `cal_sph`、`cal_tor` | 均为 1 | 同时计算球型模态（P-SV）与扭转模态（SH） |
| `anti_alias` | 0.01 | 抑制时域混叠 |
| `gravity_fc`、`gravity_harmonic`、`physical_dispersion` | 均为 0 | 关闭相应自引力范围及物理频散修正 |
| `dist_range`、`delta_dist_range` | `[300, 900]`、`[300, 300]` km | 距离范围及近、远端间距，两端间距相同给出均匀网格 |
| `cal_gf` | 1 | 重新计算频谱。仅在原有频谱兼容时使用 0 |

`max_slowness=0` 选择全波场计算。程序根据模型估计慢度上限，并提高低频段的球谐阶数基准。
早期示例使用 `0.3 s/km` 的正截断值，在 300 km 处低频成分不足。
这一经验取决于频带、模型、深度与距离，详见[64 s 震源的数值对比](../guides/backend-comparison-64s.md)。
模型、频谱采样、频率和慢度截断或模态设置改变后，应重新计算频谱。

## 原始时间轴与读取选项

本例 `green_before_p=40`，封装程序向 Fortran 写入 −40 s 的起点偏移量。
求解器把 P 到时减去 40 s 后取到最近的整秒，将结果写入每道记录头。
因此用走时表中的小数 P 到时直接减去 40 s 可能会偏离实际起点。
本例原始采样点从 `i=0` 开始，第 `i` 点的物理时间为 `t_start + 4 * i` 秒。

| 距离 | 原始首点 | 原始末点 |
| ---: | ---: | ---: |
| 300 km | 3 s | 1023 s |
| 600 km | 40 s | 1060 s |
| 900 km | 78 s | 1098 s |

`seek_spgrn2020` 默认保留原始时间窗。常用选项如下。

- `interpolate_type=0` 选最近节点。设为 1 时先按记录头的起点将参与插值的道放到共同时间轴上，再沿震源深度、接收深度和距离三线性插值。默认使用最近节点的时间网格。
- `before_p` 指定首点距最近节点 P 到时的秒数。窗口平移量取到最近的原生采样点。
- `pad_zeros=True` 将首点放在发震时刻。偏移量含小数采样时采用线性插值，记录外补零，长度不变。该选项与 `before_p` 互斥。
- `shift=True` 在选定的时间窗内按请求位置重新计算到时并校正波形。它保留时间窗的起点。只想把波形画在发震时间轴上时，使用记录头的起点即可。

窗口截取和分量旋转的示例见[读取与后处理](reading.md)。

## 原生文件与重复读取

`library/GreenSpec/` 保存频谱。`library/GreenFunc/` 各深度组合目录保存
`grn_d*`、`GreenInfo*.dat`、`tptable.dat` 和 `tstable.dat`。
最终距离及样本数以 `green_lib_info.json` 的 `dist_list` 和 `samples_num` 为准。
原生走时表有 Fortran 记录标记，请使用配套读取函数。
`only_seismograms=False` 可同时返回最近节点的走时信息，出射角单位为度，慢度单位为 **s/m**。
换成 s/km 需乘 1000。TauP 射线参数的 s/rad 单位另有定义。

程序由十道基础速度响应合成三分量波形。`output_type="velo"` 返回速度（m/s）。
`"disp"` 对重采样后的速度累加并乘以输出时间步长，第一项包含首点速度。
`"acce"` 采用后向差分，假设窗前一采样点速度为零。默认 `rotate=True` 输出东、北、上。

同一模型需反复计算多个震源机制时，可从 `pygrnwang.read_spgrn2020` 导入
`GridGFCache` 与 `synthesize_from_cache`。构造缓存需传入库根目录与已加载的元数据字典。
`max_blocks` 限制缓存的波形块数量，走时表单独保存。按只读数据使用缓存数组，重建库后创建新的缓存。
批量结果按机制、分量、采样点排列，`n_keep` 限定输出采样点数。
核对优化效果时请与相同时间选项下 `interpolate_type=1` 的单次读取结果比较。

## 对比范围

本教程与 QSSP2020 的交叉检查限于上述三个距离及长周期频带。
[五后端对比](backend-comparison.md)另用 0.25 s 采样、2 Hz Nyquist 频率、1.25 s 有效震源和 1 km 接收深度，将 SPGRN2020 用作位移参考。
参考解仍有数值误差。不同后端先用各自保存的物理时间坐标取共同时间窗，再比较波形。

## 完整脚本

```{literalinclude} ../../examples/spgrn2020.py
:language: python
:linenos:
```
