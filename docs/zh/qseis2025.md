# QSEIS2025 位移、应变与应力

**不推荐**使用 QSEIS2025 开展新计算。新建分层半空间库请使用 [QSEIS2027](qseis2027.md)。本页保留旧版流程，供复现已有计算。

[多接收深度格林函数计算手册](qseis2025-multidepth.md) · {download}`中文 PDF <../_static/manuals/QSEIS2025-zh.pdf>` · {download}`English PDF <../_static/manuals/QSEIS2025-en.pdf>`

QSEIS2025 计算水平分层半空间中的动态格林函数。除三分量运动外，求解器还可以直接输出体积变化、应变、应力和旋转的格林函数。本例先计算近距离位移，检查波形、量纲和时间轴。

## 计算近距离位移

在仓库根目录执行以下命令。首次运行会准备模型和输入文件，串行建库，合成三个距离的记录，最后保存数组和图像。

```console
python examples/qseis2025.py
```

示例采用 10 km 深的震源和地表接收点，震中距为 30、60、90 km，方位角为 30°。震源的走向、倾角、滑动角分别为 30°、45°、90°，标量地震矩为 $10^{15}$ N·m。模型只取前 24 行数值记录，关闭地球展平变换。示例使用单位矩的三角度机制合成，再乘以标量地震矩。若已在机制参数中给定地震矩，请勿重复缩放。

原始采样间隔为 0.5 s，时间窗为 127.5 s，两端都计入，共 256 个样点。`time_reduction_velo=0`，因此横轴从发震时刻开始。示例只保存 0–100 s 的合成结果，库中的原始记录仍有 256 点。

```{figure} ../_static/examples/qseis2025.png
:alt: 三个震中距上的东、北、向上位移

近距离位移，单位为米。图中的 E、N、U 对应接口中 ENZ 的三个分量，Z 轴向上。
```

默认输出目录是 `examples/output/qseis2025/`。`library/` 保存格林函数库，`disp.npz` 保存波形、分量名、时间和单位，波形数组按距离、分量、时间排列，形状为 `(3, 3, 201)`。`disp.png` 是对应图像，`summary.json` 记录运行参数和检查结果。再次读取相同的库可执行 `python examples/qseis2025.py --reuse`。

## 同时计算应变和应力

为新配置指定独立目录。此处的 `--observables all` 仅启用示例演示的位移、应变、应力三类输出，对应 `output_observables=[1, 0, 1, 1, 0]`。

```console
python examples/qseis2025.py --observables all --output-dir examples/output/qseis2025_tensors
```

`output_observables` 在预处理时按下表顺序指定。读库时用 `output_type` 选择已启用的物理量。仅有位移文件的库无法直接读出应力。

| 索引 | 格林函数类别 | 可请求的 `output_type` 和单位 |
| --- | --- | --- |
| 0 | 三分量运动 | `disp`（m）、`velo`（m/s）、`acce`（m/s²） |
| 1 | 体积相对变化 | `volume`（无量纲） |
| 2 | 应变 | `strain`（无量纲）、`strain_rate`（1/s） |
| 3 | 应力 | `stress`（Pa）、`stress_rate`（Pa/s） |
| 4 | 旋转 | `rota`（rad）、`rota_rate`（rad/s） |

新增的 `strain.npz` 和 `stress.npz` 均包含形状为 `(3, 6, 201)` 的波形数组，并有同名 PNG 图像。`rotate=True` 时对称张量的顺序为 EE、EN、EU、NN、NU、UU。`rotate=False` 时返回以正北为参考的六分量排列，不能按矢量的 RTZ 顺序解释。详见[坐标和分量约定](conventions.md)。

```{figure} ../_static/examples/qseis2025-strain.png
:alt: 三个震中距上的六个独立应变分量

应变无量纲。剪切分量是应变张量的非对角元，换算为工程剪应变时需乘以 2。
```

```{figure} ../_static/examples/qseis2025-stress.png
:alt: 三个震中距上的六个独立应力分量

应力单位为 Pa。自由表面法向为 U，地表牵引力对应的 EU、NU、UU 分量可以为零。
```

## 采样、震源时间函数与积分参数

- **采样。** `sampling_interval` 在预处理接口中是请求值。原始采样率按 `(sampling_num - 1) / time_window` 计算。例如指定 10 s 和 0.3 s 得到 34 点，实际间隔为 `10 / 33` s。读库时使用 `srate=3.3` Hz 可保持原始网格。新版元数据分别保存请求值 `requested_sampling_interval` 和实际值 `sampling_interval`。旧库可由样点数和时间窗恢复实际采样率。
- **折合时间。** `time_reduction_velo` 单位为 km/s，默认 0，表示关闭时间折合。若设为正值，记录起点等于相应距离除以折合速度。启用 `flat_earth_transform=True` 时使用接收点所在半径上的距离，埋深非零时应计入半径修正。详见[读取与时间处理](reading.md)。
- **震源。** `pre_process_qseis2025` 默认 `wavelet_type=1`、`wavelet_duration=0`，使用两个原始采样间隔，保存速率类格林函数。近距离示例改用 `wavelet_type=2` 的平滑阶跃，直接得到位移、应变、应力，`wavelet_duration=4` 表示四个采样间隔，即 2 s。自定义矩率函数用 `wavelet_type=0`，还需提供函数样值，区域示例展示了写入过程。
- **边界和分组。** 默认 `free_surface=0` 保留自由表面效应，等价于 QSEIS06 的 `free_surface=True`。示例用 `N_each_group=3` 把三个距离放入同一任务，随包求解器每个任务最多支持 101 个距离。
- **波数积分。** `wavenumber_sampling_rate` 控制波数采样，`anti_alias` 控制数值阻尼，`slowness_int_algorithm` 和 `slowness_window` 控制慢度积分方式与范围。默认波数截断估计容差为 `eps_estimate_wavenumber=1e-6`。改变频带、深度和距离后应重新做收敛检验。

旧版输入文件可能把 `1e-8` 等小容差按六位小数写成零。检查 `grn.inp` 中 `WAVENUMBER INTEGRATION PARAMETERS` 标题下排除注释和空行后的第二行数据，依次为容差和 `source_radius_ratio`。若与目标值不同，需重新生成输入并计算格林函数。

## 计算 300、600、900 km 处的区域波形

下列命令分别生成位移库和包含张量的库。仅需位移时运行第一条即可。

```console
python examples/qseis2025.py --regional
python examples/qseis2025.py --regional --observables all --output-dir examples/output/qseis2025-regional-tensors
```

区域示例沿用上述震源、地表接收点和 24 行数值模型，开启地球展平。采样间隔为 4 s，原始时间窗为 4092 s，共 1024 点。位移示例默认保存到 `examples/output/qseis2025-regional/`。保存区间为发震后 0–1020 s，包含两端，位移数组形状为 `(3, 3, 256)`，应变、应力各为 `(3, 6, 256)`。

频率范围由采样间隔决定，无需单独传入 `max_frequency`。奈奎斯特频率为 0.125 Hz，该频点置零。1024 点 FFT 实际计算的最高正频率为 `511/4096 = 0.124755859375` Hz。

区域示例取 `wavelet_type=0`、`wavelet_duration=16`，物理矩率函数为归一化的半正弦平方脉冲。16 个 4 s 的采样间隔决定脉冲支撑区间为 0–64 s，描述脉冲形状的自定义数组另有 1024 个样值。为抵消求解器的数值阻尼，示例写入前将样值乘以 `exp(2*pi*fi*t)`，其中 `fi<0`。写入序列的积分约为 0.9647094，不再归一化。补偿后的有效脉冲积分为 1，质心为 32 s。

这类库保存速度、应变率和应力率。请求 `disp`、`strain`、`stress` 时，读取器在完整记录上用 `cumsum * dt` 积分一次，随后示例才裁剪时间窗。再次手工积分会改变量纲。

```{figure} ../_static/examples/qseis2025-regional.png
:alt: 区域距离的三分量位移

区域位移，单位为米。库中仍保留 4092 s 的完整时间窗。
```

```{figure} ../_static/examples/qseis2025-regional-strain.png
:alt: 区域距离的六分量应变

0–1020 s 的区域应变，分量顺序与近距离示例相同。
```

```{figure} ../_static/examples/qseis2025-regional-stress.png
:alt: 区域距离的六分量应力

相同震源和介质模型下的区域应力，单位为 Pa。
```

## 点源对照与空间平滑

```console
python examples/qseis2025.py --regional --point-source
```

`--point-source` 必须与 `--regional` 同用。它将默认的 `source_radius_ratio=0.05` 改为 0，关闭高斯空间平滑，结果保存在 `examples/output/qseis2025-regional-point-source/`。其他震源参数、有效矩率函数、采样和地球展平设置保持不变。

比值为正时，求解器使用随频率和距离变化的平滑半径，对波数谱施加下列因子。

```text
radius(f, r) = source_radius_ratio * min(sqrt(r**2 + (zs-zr)**2), Vp_source/(f+df))
multiplier(k) = exp(-(k*radius)**2/2)
```

`r` 为震中距，`zs-zr` 为震源与接收点的深度差，`Vp_source` 为震源层 P 波速度，`f`、`df`、`k` 分别为频率、频率间隔和波数。各长度单位要一致，启用地球展平时使用变换后的模型坐标。此半径不代表固定的物理震源尺寸。关闭平滑还会影响自动估计的波数截断值，计算耗时可能明显增加。

```{figure} ../_static/examples/qseis2025-point-source.png
:alt: 关闭高斯平滑后的三分量位移

点源对照的区域位移。时间窗、机制和有效 64 s 脉冲与常规区域示例相同。
```

归档的 64 s 脉冲算例以 SPGRN2020 点源位移为参考，从各距离的记录起点（3、40、78 s）至 500 s，按发震时刻对齐并线性插值到共同的 1 s 网格。下表给出 ENU 三分量差值合并后的 L2 范数除以参考记录的 L2 范数，未拟合振幅或时移。

| 震中距 | 半径比 0.05 | 点源 |
| --- | ---: | ---: |
| 300 km | 12.741% | 11.493% |
| 600 km | 19.574% | 17.076% |
| 900 km | 22.798% | 19.718% |

```{figure} ../_static/examples/source-radius-comparison.png
:alt: 常规 QSEIS2025 和点源结果与 SPGRN2020 的对比

关闭平滑后差异有所减小。半空间与球形模型的几何、模型范围和数值处理仍有区别。
```

另见[后端对比](backend-comparison.md)。该对比采用 1 km 接收深度、0.25 s 采样、2 Hz 奈奎斯特频率和 1.25 s 有效脉冲，与本页的地表接收点和 64 s 区域脉冲属于不同试验。

## 一次计算多个接收深度

新建库时，在原有的 `pre_process_qseis2025` 调用中传入多个接收深度即可。下例只列出相关关键字参数，长度单位为 km。

```python
receiver_depth_list=[0, 3, 7, 13, 20, 24],
receiver_depth_mode="multi",
receiver_depth_batch_size=None,
```

- `"multi"` 为默认模式。同一震源深度和距离组内的接收点共用最深的模型截断位置和最细的波数步长。各深度保留自己的积分上限、平滑半径、展平距离和时间归算。共用网格可能改变数值结果，尤其在各深度原有的积分网格差异较大时。
- `"grouped"` 保留逐深度计算的模型截断和波数步长，只对网格一致的深度共享传播计算。复核已有库时可用这个模式。
- `"single"` 逐深度调用程序，适用于各深度采用不同模型或自定义震源时间函数的情况。旧库缺少模式字段时继续使用此模式。

`receiver_depth_batch_size` 可设为 1 至 500，默认每次最多 500 个深度。缩小批次可以减少内存占用、增加可并行的任务数，也可能改变 `"multi"` 的公共网格。Fortran 还会根据频谱缓存大小在内部拆分。每个任务的 `.finished` 日志中可查看 `Depth batch` 的实际深度数。

串行、多进程和 MPI 沿用原建库函数。预处理仍为每个深度生成独立的 `grn.inp`，`group_list.pkl` 中的任务仍是单深度条目。计算时临时合并同一批输入，校验输出后按原名称存入各深度目录，例如 `10.00/3.00/0_0/grn_szz.bin`。走时表、二进制布局和 `seek_qseis2025` 调用不变。`check_finished=True` 会跳过完整批次，部分缺失时以原批次重算，只更新不完整的深度。更改模式、批次或模型后需要重新计算，避免混用旧结果。

### 独立运行 Fortran

在源码目录 `fortran_src_codes/qseis2025_src` 执行 `make`，然后从空输出目录运行 `qseis2025.bin`（Windows 下为 `qseis2025.exe`），按提示输入同目录下 `qseis_multi.inp` 示例的路径。原单深度输入仍可使用。多深度时把原接收深度行替换为以下两行。

```text
MULTI 6
0 3 7 13 20 24
```

使用 `GROUPED 6` 可保留各自网格。文件名按输入顺序编号，例如 `ss_z0002.szz` 对应 3 km。原距离格式适用于共用距离。若每个深度有不同的等距采样范围，距离开关填 `2 1`，下一行写距离数，随后按深度顺序各写一行起止距离（km）。仅一个距离时，起止值相同。独立程序直接写出 ASCII 文件，无需 Python。

## 复用与检查

`seek_qseis2025` 默认选择最近网格点，`interpolate_type=1` 开启震源深度、接收深度和距离的三线性插值，返回的网格信息仍指最近点。30 km 的示例间距只用于演示流程，实际项目还需检查插值误差、零距离和界面附近的结果。

每个距离组内有 `grn.inp` 及前缀为 `ex`、`ss`、`ds`、`cl` 的基响应。以 `e` 开头的张量分量对应应变，`s` 对应应力，少数旧模板注释把两者写反。读取器逐分量优先使用二进制文件，缺失时读取对应 ASCII 文件。示例通过 `remove_pd=False` 保留两种格式。迁移时保留[元数据和走时表](storage.md)。

复用时保留原命令的模式、输出目录和物理量选项，再加 `--reuse`。示例会检查输入文件中的波数容差、空间平滑比值及必需输出。使用旧版区域示例 `wavelet_type=2` 建立的库，需要按新版自定义矩率函数重新计算。

## 完整示例

```{literalinclude} ../../examples/qseis2025.py
:language: python
:caption: QSEIS2025 建库、合成、绘图与复用
```
