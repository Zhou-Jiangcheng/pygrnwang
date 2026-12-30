# SPGRN2012 的约化时间窗

```{warning}
pygrnwang 已弃用 SPGRN2012。本页供复现已有工作使用。新计算建议选用 [SPGRN2020](spgrn2020.md)。
迁移时需重新建库，核对采样、震源时间函数和起点。SPGRN2020 按直达 P 波到时设窗，SPGRN2012 按距离和约化速度设窗。
```

SPGRN2012 在径向分层球形地球中计算速度响应。本例先生成完整周期的脉冲格林函数，
再与目标矩率函数卷积，最后用读取函数积分为位移。该顺序使物理震源与其他 64 s 区域示例保持一致。

## 运行与查看结果

完成[安装](installation.md)后，在仓库根目录运行以下命令。
显式指定目录以便与旧版教程结果分开，省略该参数时默认写入 `examples/output/spgrn2012/`。

```console
python examples/spgrn2012.py --output-dir examples/output/spgrn2012-matched-band
```

本例使用[共同模型和震源参数](backends.md)，完整球形地球、10 km 深的点源、地表接收。
一个串行任务计算同一对震源和接收深度下的三个距离。实际网格以建库后的元数据为准。

```{figure} ../_static/examples/spgrn2012.png
:alt: SPGRN2012 在三个距离的三分量位移，每道按约化时间换算起点。

三分量位移，单位为 m。横轴为相对发震时刻的秒数。
```

在指定输出目录中查看下列文件。

| 文件或目录 | 内容与用途 |
| --- | --- |
| `library/` | 原生频谱与脉冲速度格林函数，保留完整计算周期 |
| `library-source-matched/` | 每道基础格林函数均已与物理震源卷积，保留对应元数据及走时表。脚本从这个库读取位移 |
| `source_time_function.npz`、`source_time_function.json` | 矩率脉冲、复频域解析变换、已核验的原生设置及匹配后格林函数和位移的校验值 |
| `disp.npz` | `values` 形状为 `(3, 3, 256)`，依次为距离、东/北/上、采样点。`time_s` 给出逐道时间坐标 |
| `disp.png`、`summary.json` | 波形图与运行摘要，摘要区分原生震源和实际施加的物理震源 |

## 频谱和记录长度

`spec_time_window` 与原生速度的 `time_window` 均为 4092 s，`sampling_interval=4` s。
首尾均取样时共有 1024 点，FFT 周期为 4096 s。脚本对每道的全部 1024 个速度采样点施加震源，
再对完整速度记录积分一次。导出前 256 点时，首末点相隔 1020 s。

| 参数 | 示例取值与含义 |
| --- | --- |
| `max_frequency` | 0.125 Hz，即 Nyquist 频率。频谱头应给出 `nfcut=512`，频率间隔为 1/4096 Hz |
| `max_slowness` | 0，请求全波场计算 |
| `cal_sph`、`cal_tor` | 均为 1，同时保留 P-SV 与 SH |
| `source_radius`、`source_duration` | 均为 0，计算点源的原生脉冲响应 |
| `gravity_fc`、`gravity_harmonic`、`physical_dispersion` | 均为 0，本例也关闭额外的原生 Butterworth 滤波 |
| `cal_gf` | 1，计算频谱。仅在已有兼容频谱时使用 0 |
| `dist_range`、`delta_dist_range` | `[300, 900]` km 与 `[300, 300]` km。近、远端距离步长相同，实际距离见 `green_lib_info.json` 中的 `dist_list` |

求解器将 Nyquist 频点置零，最高保留频率为 `511/4096 = 0.124755859375` Hz。
先截取位移再卷积会丢失完整周期的信息。直接积分未经震源滤波的脉冲速度也会引入明显漂移。
因此，复现实例时应在速度格林函数上完成震源卷积，再进行位移积分和截取。

## 如何得到等效的 64 s 震源

原生 `source_duration=0` 对应单位频谱。示例另行施加单位面积矩率脉冲，区间外为零，质心为 32 s。

```{math}
r(t)=\frac{2}{64}\sin^2\left(\frac{\pi t}{64}\right),
\qquad 0\le t\le64\ \mathrm{s}.
```

因此格林函数库的原生时长为 0，摘要分别记录 `native_source_duration_s=0` 和
`effective_source_duration_s=64`。这项处理由示例脚本完成，直接调用通用读取函数不会自动施加此震源。

本例 `anti_alias=0.01`，频率虚部为 $f_i=\log(0.01)/(2\pi\cdot4096)$。
辅助函数先对完整的脉冲响应重新施加数值阻尼，再变换到频域，乘以矩率在 $f+i f_i$ 上的解析变换，
逆变换后去除阻尼。这是正向卷积，过程中无需除以原震源频谱，也无需拟合振幅或时移。
物理脉冲的积分已经为 1，带阻尼的零频系数约为 0.9647432，不能再用它归一化。
脚本在 0–0.125 Hz 频带用独立数值积分检查解析变换。

```{literalinclude} ../../examples/spherical_source_time_function.py
:language: python
:pyobject: apply_spgrn2012_stf
:caption: 对完整周期的速度格林函数施加震源
```

## 约化时间与走时表

原生首点为 `t0 + distance / v0` 取到最近的整秒。`t0` 以秒计，震中距以 km 计，`v0` 以 km/s 计。
本例 `t0=-40`、`v0=10`，实际时间取自每道的 Fortran 记录头。

| 距离 | 原生起点 | 导出的 256 点覆盖范围 |
| ---: | ---: | ---: |
| 300 km | −10 s | −10 至 1010 s |
| 600 km | 20 s | 20 至 1040 s |
| 900 km | 50 s | 50 至 1070 s |

`seek_spgrn2012` 即使在 `shift=False` 时也会读取 `GreenFunc/` 对应深度目录中的
`tp_table.bin` 和 `ts_table.bin`。当前串行和本地并行建库函数都会在求解后记录实际距离，
并用 `noQ.nd` 对应的 TauP 模型为每个深度组合生成走时表。MPI 由 rank 0 完成这一步。
手工运行 Fortran 或补齐旧库时，可用 `create_tpts_table` 按实际 `dist_list` 生成两张表。
更换模型或网格后请重新生成，详见 [TauP 走时](taup.md)。

## 读取和复用

`seek_spgrn2012` 的 `output_type="velo"` 返回速度，`"disp"` 累加速度并乘输出时间步长，
`"acce"` 做后向差分。示例对匹配震源后的速度只积分一次，按 $10^{15}$ N·m 缩放单位矩响应，
得到东、北、上三分量位移。波形可取最近节点或在各道时间坐标对齐后作三线性插值，走时信息使用最近节点。
与 SPGRN2020 比较时，先在共同发震时间窗内检查无校正的网格点波形，再评估插值或走时校正。
详见[球形后端的时间轴](spherical-timing.md)。

成功运行后，在原命令末尾加 `--reuse`。脚本检查输入、频谱头、完整速度记录、物理脉冲和文件校验值，
并从原生库重新生成匹配震源的格林函数。早期采用原生 64 s 震源、0.0625 Hz 截断、
慢度限制或已截短速度窗的库不满足本例要求，请换用新目录重建。

早期与 SPGRN2020 相差约 4% 的结果采用了不同截止频率和 SPGRN2012 的原生实频震源，
去除数值阻尼后有效面积增大约 3.67%。当前示例采用上述复频域匹配方法，见[64 s 震源对比](../guides/backend-comparison-64s.md)。
[五后端对比](backend-comparison.md)另用 0.25 s 采样、2 Hz Nyquist 频率、1.25 s 有效震源和 1 km 接收深度。
这些有限距离与频带的比较不能代替针对其他震相、深度和频率的收敛检验。

## 完整脚本

```{literalinclude} ../../examples/spgrn2012.py
:language: python
:linenos:
```
