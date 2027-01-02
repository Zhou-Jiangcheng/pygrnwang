# QSEIS2027 · 分层半空间波场

QSEIS2027 计算水平分层半空间中的动态波场。同一震源深度下，一批接收点可以共享传播计算，再按各自的深度、距离和局部介质参数恢复波形与应力。

{ref}`快速入门 <quick-qseis>` · [Python 建库与读取](#qseis-python) · [独立运行 Fortran](#qseis-fortran) · [数学推导](qseis2027-derivation.md) · [有限断层](finite-fault.md)

```{toctree}
:hidden:
:maxdepth: 2

数学推导 <qseis2027-derivation>
```

(qseis-mode)=
## 选择多接收深度计算模式

**multi** 是新建库的默认值。固定震源深度和距离组，使用各接收点所需的最深模型和最细波数间隔。在同一批次中，一次计算可同时得到源上方、源下方和与源等深的结果。比较不同批次前先检验数值收敛性。

**grouped** 保留各深度原有的截断和网格，只在它们相容时共享传播。适合复核已有单深度库。若网格都不同，一次启动中仍可能有多个独立求解。

**single** 按原单深度输入逐个运行。各深度需要不同波形或模型时用此模式。缺少模式字段的旧库仍按此模式调度。

(qseis-python)=
## 用 Python 建库与读取

在已安装 QSEIS2027 接口的 pygrnwz 源码仓库根目录运行以下脚本。使用新的输出目录。示例采用该仓库中的六列模型。同一震源的两个距离组各调用一次 Fortran，同时处理六个接收深度。

```python
from pathlib import Path
import numpy as np
from pygrnwz.create_qseis2027_bulk import (
    pre_process_qseis2027, create_grnlib_qseis2027_sequential,
    check_grnlib_qseis2027,
)
from pygrnwz.read_qseis2027 import seek_qseis2027

if __name__ == "__main__":
    root = Path.cwd()
    model = root / "docs/_static/models/model-ak135fc.nd"
    out = root / "examples/output/qseis2027_depth_demo"
    assert model.is_file() and not out.exists()
    lib = str(out)
    pre_process_qseis2027(
        processes_num=2, path_green=lib, path_nd=str(model),
        event_depth_list=[10], receiver_depth_list=[0, 3, 7, 13, 20, 24],
        receiver_depth_mode="multi", receiver_depth_batch_size=None,
        dist_range=[15, 45], delta_dist=15, N_each_group=2,
        time_window=31.5, sampling_interval=0.5,
        output_observables=[1, 1, 1, 1, 1],
        flat_earth_transform=True, earth_model_layer_num=24,
        wavelet_type=2, wavelet_duration=4, time_reduction_velo=8.0,
        source_radius_ratio=0.05, wavenumber_sampling_rate=12,
        eps_estimate_wavenumber=1e-6,
    )
    create_grnlib_qseis2027_sequential(lib, remove_pd=True)
    assert check_grnlib_qseis2027(lib, check_values=True) == []
    stress = seek_qseis2027(
        path_green=lib, event_depth_km=10, receiver_depth_km=7,
        az_deg=37, dist_km=30, srate=2, output_type="stress",
        focal_mechanism=[1e16, 2e16, 3e16, 4e16, 5e16, 6e16],
        rotate=True, pad_zeros=True,
    )
    assert stress.shape == (6, 64) and np.isfinite(stress).all()
    print(stress.shape, np.max(np.abs(stress), axis=1))
```

读取结果按 EE、EN、EU、NN、NU、UU 排列，共 6 行、64 个采样点，单位为 Pa。设置 pad_zeros=True 后，归算时间按最近采样点补零对齐。

已有库可直接从 `seek_qseis2027` 调用开始，令 `lib` 指向库根目录。要改为应力率，设置 `output_type="stress_rate"`。读取其他量时需在建库时打开对应开关。

### 震源形状

若建立圆盘格林函数库，将上方示例中的半径比参数替换为 `source_shape="disk", source_radius=2.0`。高斯源改用 `source_shape="gaussian", source_radius=2.0`，无平滑的点源采用 `source_shape="point"`。`pre_process_qseis2027` 和 `create_inp_qseis2027` 均支持这些关键字。省略时沿用默认自适应比例 0.05。显式指定形状时有效比例置零。库元数据保存所选形状与尺度，断点续算会比对整个深度批次的输入。后续若要按有限断层逐点叠加，建议先建立点源库，避免重复平滑同一面积。

(qseis-fortran)=
## 独立运行 Fortran 程序

下列命令默认使用 `--text`。在可执行程序后加 `--binary` 即可直接写入[二进制格林函数](storage.md)。示例第二个深度的 `grn_z0002_szz.bin` 用 NumPy 读取后可恢复为 `(3, 6, 128)`。任意震源合成和回放使用文本模式。Python 建库默认选四个矩张量基源，直接写入二进制波形。

以下命令在 pygrnwz 源码根目录运行。独立运行 Fortran 程序无需 Python。

### 编译与启动

在 Linux 或 Windows 上安装 GNU Fortran 和 GNU Make，然后在仓库根目录执行 `make -C fortran_src_codes/qseis2027_src`。程序从标准输入读取输入文件路径，结果写入当前工作目录。请使用新的空目录，路径不要超过 160 个字符。

```bash
make -C fortran_src_codes/qseis2027_src
mkdir run_depths && cd run_depths &&
  echo ../fortran_src_codes/qseis2027_src/qseis_multi.inp | ../fortran_src_codes/qseis2027_src/qseis2027.bin
```

```powershell
# PowerShell
make -C fortran_src_codes/qseis2027_src
$src = (Resolve-Path .\fortran_src_codes/qseis2027_src).Path
$inp = (Resolve-Path .\fortran_src_codes/qseis2027_src\qseis_multi.inp).Path
New-Item -ItemType Directory -Path .\run_depths -ErrorAction Stop
Set-Location -LiteralPath .\run_depths
$inp | & (Join-Path $src "qseis2027.exe")
```

### 接收深度和距离记录

示例 `qseis_multi.inp` 的第一条数据为震源深度 10 km。紧随其后的是下列五行。单深度输入用一行数值代替前两行即可，后面的距离格式保持不变。

```text
MULTI 6
0 3 7 13 20 24
0 1
3
10 45 80
```

`MULTI 6` 指定 6 个接收深度，可写 1 至 500 个。列表可跨行，列表中间不要插入注释。`0 1` 表示不等距、km，下一行的 3 是道数。等距用 `1 1` 并给首尾距离。第二个开关为 0 时单位为度。

以下替换段使用各自的积分网格。`2 1` 为多深度专用的等距 km 格式。共同道数之后每个深度一对起止值。单道需重复同一距离。

```text
GROUPED 2
0 7
2 1
3
15.000000 45.000000
14.983519 44.950557
```

默认的 `--text` 模式写出 558 个波形文件和 `layered_model.dat`。深度按输入顺序编号，`ss_z0002.szz` 对应 3 km，`ss_z0005.szz` 对应 20 km。

### 输入记录与输出文件

接收距离之后按下列顺序填写。建议复制 `qseis_multi.inp` 再改值，保留示例中的零点、极点占位行。`getdata` 跳过以井号开头的注释行，直接按列表读取的数值行中不能插入注释。

**01　时间。** `0 63.5 128` 为起点、窗长（秒）和点数。`1 0` 为 km/s 归算速度，非正值关闭归算。首项为 0 时第二项为 s/度。每组 1 至 101 道，至少 2 点。点数由输入决定，补零后的 FFT 长度须能用 32 位有符号整数表示。

**02　波数。** 依次为差分阶数 0 至 4、截断容差和源半径比、四个慢度角点、波数采样率及抗混叠因子。用 `0 0 0 0` 自动搜索。`source_radius_ratio=0` 关闭平滑，需重新检查高波数收敛。

**03　边界与滤波。** 自由表面开关 0 保留反射，1 去除，2 加振幅修正且只允许地表。接着写路径开关与深度、部分波过滤段数及各段上下界和剔除码（1、2、3、4 依次为上行 P、下行 P、上行 SV、下行 SV）。

**04　源谱与仪器。** 写时长和类型，类型 0 再写样点数与列表。随后给复增益、零点数和复数列表、极点数和复数列表。零、极点各不超过 10 个。

**05　基本源。** 六个源开关和六个名称按{ref}`六个基本源 <qseis-sources>`排列。五个物理量开关依次对应运动、体积应变、应变、应力、旋转。只求应力用 `0 0 0 1 0`。类型 1 此时得到应力率，类型 2 得到应力。

**06　附加合成。** 0 关闭。1 后接六个矩张量值和文件名前缀。2 后接各向同性、CLVD、双力偶矩及走向、倾角、滑动角和前缀。3 后接北东下力（N）和前缀。随后给方位开关及角度（度），0 共用一个角，其余逐道给定。选择 1 至 3 且六个基本源全关时，程序会读取已有同名 ASCII 基响应，须保持距离和深度顺序一致。选择 4 时按{ref}`面源公式 <qseis-finite>`逐块积分。

**07　模型。** 展平开关后给三个分辨率和模型行数，再按行写序号、深度、P 速、S 速、密度、$Q_P,Q_S$。最后给接收侧模型行数，0 共用源侧结构，否则继续给相同格式的记录。

### 源窗与矩形断层输入

自适应平滑使用波数记录中的截断容差和源半径比。指定源形状时，用以下三行中的**一行**替换这两个参数，最后一项的单位为 km。

```text
1e-6 0 point 0
1e-6 0 gaussian 2
1e-6 0 disk 2
```

第二个参数必须为零。高斯分布延伸到无穷远，标准差 2 km 的高斯源与半径 2 km 的圆盘响应不同。源接收等深时需改变慢度带与波数间隔检查收敛性。有限波数截断本身不能消除源点奇异性。

按上面的独立运行示例使用 `--text` 运行 `fortran_src_codes/qseis2027_src/qseis_fault.inp`。在输入文件第 6 部分将六个基源输出开关全部设为零，保留文件名前缀。第 7 部分的方位开关之前填写以下记录。

```text
4 2 'fault'
-2 0 8 4 2 20 42 75 1e16 0 2 2 2.5 1 0.5
4 -3 9 2 1 35 56 -10 3e15 1.3 1 1 0 0 0
```

选择码 4 后接子断层数和输出前缀。每个子断层一行，每行至多 180 个字符，15 个参数的排列顺序为

```text
north east depth L W strike dip rake M0 t0 Nx Ny Vr ah bh
```

长度与深度均用 km，角度用度，$M_0$ 用 N m，$t_0$ 用 s，$V_r$ 用 km/s。示例第一块有四个积分点，第二块在 1.3 s 同时起裂。各行的机制与地震矩可不同。单行即可表示均匀矩形。点子源取 $L=W=0$、$N_x=N_y=1$。起始时刻、标量矩和破裂速度非负，倾角范围为 0° 至 90°。

首行震源深度仅占位。采用平面模型，源点位于固体内，各深度共用以 km 表示的接收距离表。归算速度设零，关闭独立接收端模型、路径与相位滤波，自由表面模式取 0 或 1。每个台站可单独给定参考方位，接收点不得与积分点重合。多接收深度下 `MULTI` 在每个内存批次内共享网格，`GROUPED` 逐深度计算。示例中 `fault_z0002.szz` 给出 3 km 深度处的垂直正应力。

(qseis-storage)=
## 输出分量、存储与内存

### 文件扩展名与 Python 输出名

下表按 Fortran 内部编号排列。扩展名中的 `t` 表示横向，`tt` 单独作为运动扩展名时表示横向运动。`tv` 为体积应变或其速率。`volume` 返回体积应变，当前 Python 接口无单独的 `volume_rate` 选项。

```text
 1- 3   tz   tr   tt                   disp / velo / acce
 4      tv                             volume
 5-10   ezz  ezr  ezt  ett  err  ert   strain / strain_rate
11-16   szz  szr  szt  stt  srr  srt   stress / stress_rate
17-19   oz   or   ot                   rota / rota_rate
```

合成后位移、速度、加速度单位依次为 m、m/s 和 m/s²。体积应变和应变无量纲，应力为 Pa，旋转为 rad。速率另除以秒。四个矩源每深度共 $12\times4+7\times2=62$ 个文件，另加两个单力的 31 个文件，故六深度全输出为 $6\times93=558$ 个波形文件。

预处理保留逐深度 `grn.inp`、`group_list.pkl`、`green_lib_info.json`、`noQ.nd` 和各深度对的 `tp_table.bin`、`ts_table.bin`。深度目录保留两位小数，节点须按升序给出且舍入后互不冲突。Python 示例的应力文件示例为 `10.00/7.00/0_0/grn_szz.bin`。

### 记录布局与续算

距离全局索引 $i$ 从零开始。组号为 $\lfloor i/N_g\rfloor$，组内道号 $u=i\bmod N_g$，$N_g=$ `N_each_group`。每个分量文件按距离、基本源、时间存储 float32。源索引 $b$ 的样点 $n$ 的字节偏移为

$$
\operatorname{offset}=4[(u n_b+b)n_t+n],\quad n_b=\begin{cases}2&\text{ss, ds}\\4&\text{ex, ss, ds, cl}.\end{cases}\tag{44}
$$

已准备好各深度输入时，底层也可调用 `call_qseis2027(10, [0, 3, 7], 0, lib)`。它只处理编号为 0 的距离组并写出 ASCII。修改 `wavelet_type=0` 的自定义样值时，同批各深度的样值必须完全相同。

新库的 `waveform_dtype` 为 `float32`。波形、走时表和合成结果每个样点均占 4 字节。回读合成用的是已经舍入的 float32 基响应，与直接合成可有微小差异。请在新目录重建旧的四位有效数字库。

{ref}`震源合成 <qseis-rotation>`中的横向组仅存两个基本源。读取器逐分量优先选二进制，缺失时读取 ASCII。`interpolate_type=1` 对源深、接收深度、距离进行三线性插值，再合成和旋转。返回的网格信息仍指最近点。速率与积分量的转换在重采样后进行。

串行入口可换成 `create_grnlib_qseis2027_parallel`。MPI 只预处理一次，再由各进程调用 `create_grnlib_qseis2027_parallel_multi_nodes`。临时输出按编号校验后写回原深度目录。`check_finished=True` 跳过完整批次，缺项时按原批次重算，仅发布不完整深度。改变模型或批次须重新建库，标记不验证输入来源。

### 单进程内存

$n_c$ 为实际保留的源与分量组合数，$B$ 为内部批量，$n_r$ 为道数。复双精度按 16 字节计算。主要数组的字节数和批量上限为

$$
\begin{aligned}M_{\rm bank}&=16n_fn_r n_c B,\quad B_{\max}=\max(1,\lfloor2^{26}/(n_fn_r n_c)\rfloor),\\ M_{\rm field}&=16(6)(6)B(512+2p_d),\quad M_{\rm FFT}=32n_fn_r+24n_f,\\ M_{\rm grns}&=112n_fn_r I_s,\quad M_t=4n_t I_r.\end{aligned}\tag{45}
$$

逆 FFT 和子波频谱按实际网格分配并复用。普通建库直接读取频谱缓存。额外合成震源时 $I_s=1$，回读已有波形时 $I_r=1$，其余取零。回读无需传播和 FFT。单深度可超过 1 GiB 分批目标。贝塞尔缓存最多 256 MiB，模型和其他工作区另计。`memory_per_job_gb=1.4` 只用于预警。并行进程独立占用内存，内存不足时可减小进程数、批量或每组道数。

(qseis-checks)=
## 精度、性能与故障排查

逐个接收深度运行一次，拼成参考结果。模型、距离、采样和编译参数保持相同，分别与 MULTI 和 GROUPED 模式比较。

### 误差指标

同一物理量的分量、距离、深度和采样点按相同次序拼接。单位矩源和单位力源分别统计，用双精度计算。参考范数为零时报告绝对误差。

$$
E_{\rm rel}=\frac{\|G_{\rm test}-G_{\rm ref}\|_2}{\|G_{\rm ref}\|_2},\qquad S=\frac{\operatorname{median}(t_{\rm ref})}{\operatorname{median}(t_{\rm test})}.\tag{46}
$$

```python
import numpy as np

def relative_l2(reference, candidate):
    a = np.asarray(reference, dtype=np.float64).ravel()
    b = np.asarray(candidate, dtype=np.float64).ravel()
    assert a.shape == b.shape and np.isfinite([a, b]).all()
    if np.linalg.norm(a) == 0:
        raise ValueError("Zero reference, use an absolute error")
    return np.linalg.norm(b - a) / np.linalg.norm(a)
```

### 速度和可重复性

交替运行两种配置，取至少三次总耗时的中位数，计入进程启动与文件写出。

若共享传播耗时为 $P$，每个深度的积分、变换与输出耗时为 $C$，则 $B$ 个深度的理想加速比为 $B(P+C)/(P+BC)$。新增接收节点、波数截断、内存分批和磁盘吞吐都会影响实际耗时。

### 零震中距与界面

零震中距时震源与接收点须位于不同深度。检验{ref}`轴线极限 <qseis-axis>`时，固定差分阶数，与邻近正距离的结果比较。求界面应力时还应分别计算界面上下两侧的结果。

### 如何定位差异

**速度。** 查 `.finished` 的 `Depth batch`。路径或部分波过滤、独立接收侧结构、模式 2 表面修正以及复用旧基响应时逐深度求解。`GROUPED` 在各深度网格都不同时也可能只得到单深度批次。

**波形。** 依次检查源张量顺序、展平距离、归算起点、波形类型和输出单位。用自由表面牵引接近零、体应变等于应变迹、轴对称源无横向响应作自检。再分别改变波数采样率、截断容差、时间窗和源半径。源半径还改变物理平滑尺度。

**中断。** 查 `.failed`、源面匹配警告和文件完整性。保留相同网格后再续算。`lmax=500` 限制均匀层数，`nbsjmax=80000` 限制波数点数。改变 `qsglobal.h` 后需重新编译。
