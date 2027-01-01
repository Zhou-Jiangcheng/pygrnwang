# 科学约定

本页以 Python 读取接口为准。Fortran 原始文件可能采用不同的轴向和分量顺序。
导出数组时，建议同时保存地球模型、震源机制、震源时间函数、单位、分量名和每道记录的时间坐标。

## 距离、时间与单位

| 物理量或参数 | Python 接口约定 |
| --- | --- |
| 震源深度、接收深度 | km，向下为正 |
| 震中距 | km。换算球心角时采用 6371 km 的地球半径 |
| 方位角 `az_deg` | 从震源指向接收点，自北顺时针，单位为度 |
| `sampling_interval`、`time_window` | 采样间隔和时间窗长度，单位为 s |
| 读取时的 `srate` | 采样率，单位为 Hz，即每秒的采样点数 |
| `vp`、`vs`、密度 | 六列模型中分别为 km/s、km/s、g/cm³ |
| `Qp`、`Qs` | 无量纲品质因子 |
| 标量地震矩、矩张量 | N·m |
| 拉梅参数 `lam`、`mu` | Pa |
| 空间震源尺度 | SPGRN、QSSP 的 `source_radius` 用 km，QSEIS2027 和 QSEIS2025 的 `source_radius_ratio` 为无量纲比值 |
| 慢度与射线参数 | 球形地球后端输入为 s/km，SPGRN2020 原生走时表为 s/m，TauP 射线参数为 s/rad |

按实际地震矩缩放后，位移、速度、加速度的单位分别为 m、m/s、m/s²，应变无量纲，应力用 Pa，旋转用 rad。相应变化率的单位再乘以 s⁻¹。单位地震矩的响应按每 N·m 计。
[EDGRN 与 EDCMP](edgrn-edcmp.md) 的输入由程序换算为国际单位制，无需预先修改 [ND 模型](models.md)的单位。

有三类输出需要特别区分。

- QSSP 的 `gravitation` 是三分量引力加速度，单位为 m/s²。
- QSSP 的 `gravimeter` 是标量重力变化，**向下为正**，包含地面加速度和自由空气重力梯度的影响，单位也为 m/s²。
- QSEIS2027 和 QSEIS2025 的 `volume` 是体积相对变化量，即无量纲体积应变。其震源时间函数的处理与应变相同。

## 震源机制与振幅

动力学读取函数通过 `check_convert_fm` 将下列四种输入转换为矩张量。走向、倾角、滑动角均以度为单位。

| `focal_mechanism` | 含义 |
| --- | --- |
| `[strike, dip, rake]` | 双力偶，标量矩为 1 N·m |
| `[M0, strike, dip, rake]` | 双力偶，标量矩为给定的 `M0` |
| `[Mnn, Mne, Mnd, Mee, Med, Mdd]` | 直接采用六个 NED 分量及其振幅 |
| `[M0, Mnn, Mne, Mnd, Mee, Med, Mdd]` | 将后六项归一化，再缩放至给定的 `M0` |

NED 表示北、东、下。六分量顺序为 **NN、NE、ND、EE、ED、DD**，三个对角元位于第 1、4、6 项。QSSP 读取程序在内部转为 `[Mrr, Mtt, Mpp, Mrt, Mrp, Mtp]`，调用者仍按 NED 顺序提供矩张量。
标量地震矩按下式定义。

$$
M_0=\sqrt{\frac{M_{nn}^2+M_{ee}^2+M_{dd}^2+
2(M_{ne}^2+M_{nd}^2+M_{ed}^2)}{2}} .
$$

`M0` 表示以 N·m 为单位的地震矩，不能直接填入矩震级 $M_w$。七项输入的后六项必须具有有限、非零的标量矩。
动力学读取函数保留转换后张量的振幅。只给三个角度时，得到单位地震矩响应。下例核对给定机制的标量矩。

```python
import numpy as np
from pygrnwang.focal_mechanism import check_convert_fm, moment_from_moment_tensor

mt = check_convert_fm([1e15, 30.0, 45.0, 90.0])
np.testing.assert_allclose(moment_from_moment_tensor(mt), 1e15)
```

### EDCMP 的归一化

静态接口 `seek_edcmp2` 和 `seek_edcmp2_bulk` 会重新把机制归一化到单位标量矩。
即使提供四项或七项输入，也要另行指定物理缩放。默认的 `check_convert_pure_dp=True` 还会把机制投影到双力偶。
设为 `False` 后，程序用五个偏矩张量基元合成归一化后的响应，不能独立表示各向同性源。

- **已知标量矩。** 采用默认的 `times_mu=False`，不传面积或滑动量。程序将单位面积、单位滑动量的基元响应除以震源层剪切模量 $\mu$。再将返回值乘以 $M_0$，得到实际静态形变。
- **已知面积和滑动量。** 采用 `times_mu=True`，保留单位面积、单位滑动量的响应。`area_km_sq=A` 将结果乘以 $A\times10^6$，换算为面积为 $A$ km² 时的单位滑动响应。再乘以用 m 表示的滑动量即可。批量接口可直接传入 `area_km_sq_arr` 和 `slip_m_arr`。这条路径无需再乘 $M_0$。

无论 `times_mu` 取何值，指定面积都会触发面积换算。对均匀滑动，$M_0=\mu A D$，其中 $\mu$ 用 Pa、$A$ 用 m²、滑动量 $D$ 用 m。归一化时按 $\mu=\rho v_s^2\times10^9$ 从模型单位换算为 Pa。`model_name` 应提供与建库一致的四列 `noQ.nd` 或内置 `ak135fc`。材料查询不接受六列传播模型或 TauP 的 `ak135` 名称。

## 矢量与张量分量

### 三分量矢量

主要动力学 `seek_*` 读取函数返回形状为 `(分量数, 采样点数)` 的数组。标量也保留第一维，形状为 `(1, n_samples)`。
`rotate=True` 时矢量按 **E、N、Z** 排列，即东、北、上。Z 与部分示例中的 U 同义，与震源输入 NED 中的 D 方向相反。

`rotate=False` 时按 **R、T、Z** 排列。R 从震源指向外侧，俯视时 T 指向 R 左侧。方位角为 0° 时，R 指北、T 指西。将方位角 $a$ 换算为弧度后，分量变换为

$$
E=R\sin a-T\cos a,\qquad
N=R\cos a+T\sin a,\qquad
Z_{\mathrm{out}}=Z_{\mathrm{in}} .
$$

QSEIS2027、QSEIS2025 和 QSSP 的旋转量也遵循这一矢量顺序。EDCMP 的单点位移是长度为 3 的一维数组，倾斜为长度为 2 的数组，旋转后按 E、N 排列，未旋转时按 R、T 排列。

### 六分量对称张量

开启旋转时，应变、应力及其变化率按 **EE、EN、EZ、NN、NZ、ZZ** 排列。非对角应变采用张量剪应变，计算应力时 $\sigma_{EN}=2\mu\varepsilon_{EN}$。若输入是工程剪应变，需先除以 2。

| 读取接口 | `rotate=True` | `rotate=False` |
| --- | --- | --- |
| QSEIS2027、QSSP2027、QSEIS2025、QSSP2020 的应变、应力及变化率 | EE、EN、EZ、NN、NZ、ZZ | 以正北为参考方位的 ENZ 张量 |
| EDCMP 应变和应力 | EE、EN、EZ、NN、NZ、ZZ | RR、RT、RZ、TT、TZ、ZZ |
| QSEIS06 主读取接口、SPGRN2012 和 SPGRN2020 | 无张量输出 | 无张量输出 |

以正北为参考方位的 ENZ 张量，是完成合成但尚未做最终方位角旋转的张量。用读取程序的局部 RTZ 坐标表示，它的六项对应 `[TT, -TR, -TZ, RR, RZ, ZZ]`。
以 QSEIS2027 和 QSEIS2025 文件中的符号表示，实际组合为 `[s_tt, s_rt, -s_zt, s_rr, -s_zr, s_zz]`，应变将前缀换为 `e_`。原始 Fortran 的 z 轴向下，横向 t 取从北向东的方向。

比较不同后端的张量时建议统一使用 `rotate=True`。对称张量应同时变换两个指标，不能把六个分量当作两组三分量矢量旋转。
旧版 QSEIS06 的独立有限差分接口还可利用额外的接收深度和距离节点构造应变率及应力率。它有自己的方位变换，不提供 `rotate` 参数。使用前要针对空间导数、符号和收敛性单独验证。首次计算张量可使用 [QSEIS2027 应力示例](first-library.md)。

## 震源时间函数

| 后端 | 参数与单位 | 含义 |
| --- | --- | --- |
| QSEIS06、QSEIS2025、QSEIS2027 | `wavelet_duration`，采样间隔的个数 | 取整数，乘以 `sampling_interval` 得到持续时间（s） |
| SPGRN2012、SPGRN2020 | `source_duration`，s | 平方正弦脉冲的持续时间 |
| QSSP2020、QSSP2027 | `source_duration`，s | 平方正弦矩率脉冲的持续时间 |
| EDGRN、EDCMP | 无 | 静态形变 |

### QSEIS 如何处理存储的响应

| `wavelet_type` | 震源输入 | 矢量库中存储的物理量 |
| --- | --- | --- |
| `1` | 归一化半正弦的平方，近似脉冲 | 速度 |
| `2` | 上述脉冲的积分，即平滑阶跃 | 位移 |
| `0` | 自定义样本，读取程序按矩率函数处理 | 按速度处理 |

读取程序按所需输出进行积分或微分。QSEIS2027 和 QSEIS2025 的应变、应力、体积应变、旋转及相应变化率也遵循同一规则。
内置震源的持续时间写成整数。非正值会使用 Fortran 默认的两个采样间隔，不能据此指定无限短的物理震源。

`wavelet_type=0` 要在底层输入文件中提供完整的样本段。高层预处理器没有自定义数组参数。
读取程序无法推断自定义样本是否已归一化。请求 `disp`、`strain`、`stress`、`volume` 或 `rota` 时，它按 `cumsum * dt` 积分一次。
若自定义输入本身是矩函数，想直接取得库中存储的响应，应请求对应的速率选项，例如 `velo`，并根据实际输入解释其物理量。

### 区域对比如何统一物理震源

[区域对比](backend-comparison.md)使用深度为 10 km 的点源，接收深度为 3 km。标量地震矩为 $10^{15}$ N·m，走向、倾角和滑动角依次为 30°、45°、90°。三个台站的方位角均为 30°，震中距分别为 300、600、900 km。取 $T=32$ s，归一化矩率脉冲为

$$
r_T(t)=\frac{2}{T}\sin^2\!\left(\frac{\pi t}{T}\right),\qquad 0\leq t\leq T .
$$

脉冲在区间外为零，面积为 1，质心为 16 s。两个脚本均以发震时刻为零点，不另做质心平移。采用 $e^{-2\pi i f t}$ 的傅里叶变换约定，在复频率 $\nu$ 上有

$$
R_T(\nu)=\int_0^T r_T(t)e^{-2\pi i\nu t}\,dt
=\frac{i\,[e^{-2\pi i x}-1]}{2\pi x(1-x^2)},\qquad x=T\nu .
$$

当 $x=0$ 和 $x=\pm1$ 时，分别取连续极限 $1$ 和 $-1/2$。频率虚部 $f_i<0$ 对应时域阻尼因子 $d(t)=e^{2\pi f_i t}$。两个程序按各自的数值阻尼约定处理同一物理震源。

- **QSSP2027** 设 `source_duration=32`，在 $\nu=f+i f_i$ 上直接计算震源谱，其中 $f_i=\ln(0.01)/(2\pi\,1024\,\mathrm{s})$。脚本直接读取位移、应变和应力。
- **QSEIS2027** 设 `wavelet_type=1`、`wavelet_duration=2`。原生脉冲持续两个采样间隔，即 4 s，其频谱在实频率上计算。先读取全部 512 点的 `velo`、`strain_rate` 和 `stress_rate`。取 $f_i=\ln(0.01)/(2\pi\,1022\,\mathrm{s})$，将各道乘以 $d(t)$，变换到频域，再将保留的频点乘以 $R_{32}(f+i f_i)/R_4(f)$，下标表示持续秒数。将 Nyquist 频点置零，逆变换后再除以 $d(t)$。

用 $v_j$ 表示经上述处理得到的 QSEIS2027 速率样点。为与 QSSP2027 的离散积分约定一致，取

$$
u_0=0,\qquad u_n=\Delta t\sum_{j=1}^{n}v_j .
$$

完成震源匹配和积分后，才截取下标 0–255 的 256 个样点，覆盖发震后 0–510 s。上述处理仅用于区域对比。[入门示例](first-library.md)中的 QSEIS2027 采用内置第 2 类震源和较短时窗。

### 采样频带与空间震源

两个区域脚本均取 $N=512$、$\Delta t=2$ s。首末样点相隔 1022 s，FFT 周期为 1024 s，频率间隔为 $1/1024$ Hz。Nyquist 频率为 0.25 Hz，最高保留频率为 $255/1024$ Hz。脉冲的特征频率 $1/T$ 与数值截断频率独立。普通频率 $f$ 用 Hz，角频率 $\omega=2\pi f$ 用 rad/s。

点源计算在 QSEIS2027 中设 `source_radius_ratio=0`，在 QSSP2027 中设 `source_radius=0` km。地球展平和半空间底界深度仍会影响 QSEIS2027 的波形，球形地球计算则保留地球曲率和深部层状结构。

## 时间零点、约化与初至

若记录尚未平移或重采样，原生时间间隔为 $\Delta t$，下标从 0 开始，则第 $i$ 个样本的实际时刻为 $t_i=t_{\rm start}+i\Delta t$。

| 后端 | 相对发震时刻的原生记录起点 |
| --- | --- |
| QSEIS06、QSEIS2025、QSEIS2027 | `time_reduction_velo` 为正时，求解器实际使用的距离除以约化速度，否则为 0 |
| SPGRN2012 | `t0 + distance / v0` 取最近整数秒 |
| SPGRN2020 | 直达 P 波到时减去 `green_before_p`，取最近整数秒 |
| QSSP2020、QSSP2027 | `time_reduction`，单位为 s。负值表示记录从发震前开始 |

启用地球展平变换后，QSEIS 实际使用的距离为 `grn_dist * (6371 - receiver_depth_km) / 6371`，单位为 km，约化速度用 km/s。
原生时间步长为 `time_window / (sampling_num - 1)`。库信息将实际值存入 `sampling_interval`，用户请求值另存入 `requested_sampling_interval`。

两版 SPGRN 均从每条二进制记录头读取实际起点。**整数秒未必是整数个采样间隔。** 例如采样间隔为 4 s，起点为 2 s，发震后 4 s 的取值需在原记录的 2 s 和 6 s 两点之间插值。
空间插值时，程序先将相邻记录对齐到最近节点的时间网格，指定 `pad_zeros=True` 时则对齐到发震时刻。旧版 QSSP 的速率输出与当前版本存在采样起点差异，复用时请先核对[建库版本](changes.md)。

| 读取参数 | 对时间轴和数据的影响 |
| --- | --- |
| `before_p` | 指定返回窗口在库中 P 波到时之前保留的秒数。SPGRN 按最近的整采样点调整窗口 |
| `pad_zeros=True` | 以发震时刻为首点，将记录外的时刻补零。QSSP、SPGRN 在非整采样点处使用线性插值 |
| `shift=True` | 在查询位置重算 P、S 走时，按两个到时的差值分别校正，在 P 与 S 之间沿原时间轴插值 |

`before_p` 与 `pad_zeros=True` 不能同时使用。两种窗口调整都保留数组长度，可能舍弃另一端的样本，超出部分不会循环移到另一端。
`shift=True` 要求库中和查询位置的两个 P 到时都有限。若缺少 S 到时，只进行 P 波时移。对相位敏感或震相分支发生切换时，应先用直接计算检验近似精度。

指定 `only_seismograms=False` 后，主要动力学接口返回七项。

```text
(seismograms, tpts_table, first_p, first_s, source_depth, receiver_depth, distance)
```

即使对波形进行了空间插值，最后三个值仍指向最近的库节点。`shift=False` 时 `first_p` 和 `first_s` 均为 `None`，即使设置了 `before_p` 也一样。QSEIS 和 QSSP 仅在时间操作需要时读取走时表，否则 `tpts_table=None`。SPGRN 每次查询都读取走时表。
`None` 表示没有请求该项，[TauP](taup.md) 查询不到物理到时时返回的是 `NaN`。绘图前还应核对[读取与后处理](reading.md)中的重采样和时间轴设置。

## 收敛与复现

先确定研究所需的最短周期与最晚到时，再逐项检验频率与慢度上限、球谐截断、时间窗、波数采样、震源持续时间和模型离散精度。
文件完整、数组形状正确、数值有限，只能说明结果能够读取。更换震源、距离或频带后仍需重新检验收敛性。

[QSSP2027](qssp2027.md) 中，`max_slowness`、`min_harmonic` 和 `max_harmonic` 任一参数设为零时，程序会自动估算对应界限，此时 `harmonic_tolerance` 默认为 `1e-4`。该指标衡量径向谱的变化。应在目标震中距检验实际波形的收敛性，尤其是点源与接收点同深度时。若二者还处于同一位置，点源响应存在奇异性。

可逐步收紧 QSSP2027 的球谐截断容差或加密 QSEIS2027 的波数采样。在同一物理时间轴、频带和分量顺序下，分别检验位移与应力的变化。

保留模型原文件、生成的输入文件、软件及可执行文件版本、网格、震源和后处理配置，便于复算。异常结果可结合[故障排查](troubleshooting.md)和[后端对比](backend-comparison.md)定位。
