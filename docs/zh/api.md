# Python 接口速查

分层弹性半空间的静态计算推荐使用 [EDGRN 与 EDCMP](edgrn-edcmp.md)。动态计算按地球模型选择，分层半空间推荐使用 [QSEIS2027](qseis2027.md)，球形地球推荐使用 [QSSP2027](qssp2027.md)。

使用 [EDSTAT2027](edstat2027.md) 时，从 `pygrnwang.edstat2027` 导入 `run_edstat2027` 建库并合成，或导入 `seek_edstat2027` 读取六表二进制库。使用[三种后端统一的有限断层接口](finite-fault.md)时，从 `pygrnwang.finite_fault` 导入 `synthesize_finite_fault`。

**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020 或 QSSP2020 开展新的动态计算。这五个后端的接口保留用于读取旧库和复现已有结果。

本页按建库、读取、合成和走时计算等步骤列出常用接口。请从对应模块导入所需函数。可先运行[入门示例](first-library.md)，建立 QSEIS2027 和 QSSP2027 格林函数库。
各项输入的物理意义和单位见[参数表](parameters.md)。点击接口名可以查询参数顺序、默认值和返回类型。
函数签名、返回值和[实现索引](../api/advanced.md)链接到英文接口参考。

```{toctree}
:hidden:

parameters
```

```python
from pygrnwang.read_syn import read_syn

def vertical_displacement(library):
    enu = read_syn(
        method="qssp2027", path_green=str(library),
        event_depth_km=10.0, receiver_depth_km=3.0,
        az_deg=37.0, dist_km=300.0,
        focal_mechanism=[1e15, 30.0, 45.0, 90.0],
        srate=0.25, output_type="disp", rotate=True,
        pad_zeros=False, shift=False,
    )
    return enu[2]

vertical = vertical_displacement("qssp-demo")
assert vertical.shape == (32,)
```

`library` 指向入门示例中的 QSSP2027 库根目录。上例以 0.25 Hz 读取竖向位移，单位为米。沿用该库的起始时间 −8 s，最后一个样点为 116 s。
使用自己的库时，先核对震源深度、接收深度、距离范围和采样率。

## 建库、转换与完整性检查

每种后端有独立的预处理器和执行函数。先用 `pre_process_*` 准备输入，再选择串行、
单机多进程或 MPI 中的一种执行方式。建库后调用 `check_grnlib_*`，返回空列表表示
没有检出文件或格式问题。要扫描非有限值可启用 `check_values=True`。
分层静态计算先做 EDGRN 再做 EDCMP。QSSP2027 的 MPI 可一次建库，也可拆成频谱和时域两步。

### 2027 版入口

| 建库参数 | 波形文件 |
| --- | --- |
| `convert_pd2bin=True, remove_pd=True`（默认） | Fortran 直接写出 `float32` 二进制文件，省去波形文本中间文件。 |
| `convert_pd2bin=False` | 只写文本。 |
| `convert_pd2bin=True, remove_pd=False` | 先写文本，再转换为二进制，两种格式均保留。 |

串行、多进程、MPI 建库和 QSSP 分阶段波形任务使用同一组开关。独立运行默认使用 `--text`，直接建库时可加 `--binary`。低层函数 `call_qseis2027` 和 `call_qssp2027` 可传入 `binary=True`。旧可执行程序须重新编译。仅在模型、输入和接收深度分批不变时使用 `check_finished=True`。详见[存储布局](storage.md)。

两个程序的内部传播及重力积分均用双精度。文本模式下时间与波形列按 9 位有效数字写出。新库的元数据记录 `waveform_dtype="float32"` 和 `waveform_digits=9`。二进制波形每样点占 4 字节。原始道、插值、独立基、缓存和合成波形均返回 `numpy.float32`。返回七元组时，第一项为波形，其他项的含义不变。计算单位矩张量小振幅波形的误差时，请先转为 float64 再求范数，避免平方下溢。

对于 QSEIS2027，请用原模型和网格重新预处理并重建受影响的波形。续算时程序会检查求解日志中的输出精度。仅将旧文本转换为二进制无法恢复缺失的有效数字。

在 `pre_process_qssp2027` 中，`max_slowness`、`min_harmonic` 和 `max_harmonic` 可分别设为 0，让程序自动估算对应参数。`max_harmonic` 取正值时为硬上限，须至少为 12 且不小于 `min_harmonic`。省略 `harmonic_tolerance` 或设为 `None` 时，只要有一项自动估算，就以 `1e-4` 为目标进行自适应截断。三项均为正值时默认沿用原有的固定计算方式。显式设为 0 可关闭自适应，设为小于 1 的正值可启用。

建库前请重新编译 QSSP2027。建库程序在 `green_lib_info.json` 中记录实际容差和 `spectral_revision=3`。自动估算、自适应截断或点源与接收点同深度时，求解日志须包含 `QSSP2027 spectral revision 3`，否则建库程序会报错。容差控制径向谱的截断，仍需单独检验目标波形，尤其是近源应力。

- 使用自动估算或自适应截断时，升级程序或更改截断参数后需重新预处理，并设置 `cal_spec=True` 重算频谱。
- 固定截断且容差为零时，需重新合成与点源同深度的波形。若径向谱兼容，可设置 `cal_spec=False, check_finished=False`。
- 点源与接收点同深度且震中距为正时，全波场求解器可使用 Abel 极限求和拟合的高阶参考项。**同深度且震中距为零**时，点源响应存在奇异性。建库和读取该节点时会发出 `RuntimeWarning`，并保留截断值。即使查询距离大于零，也需确认插值是否用到了该节点。详见 [QSSP2027 建库示例](qssp2027.md)。

如有频点因球谐度上限或路径筛选限制而未达到容差，Python 会对每个受影响的批次发出一次 `RuntimeWarning`，并保留计算结果。可在 `GreenSpec/<源深>/<首个接收深度>/qssp2027.log` 中核对各频点。复用自动估算或自适应截断的频谱时，合成日志单独写至 `qssp2027-reuse.log`，原收敛记录保留。即使建库完成，也可能需要进一步提高精度。

对于 QSSP2027，若频谱生成于线性密度层重力积分修正之前，或更改了慢度、球谐度、容差等频谱参数，请重新预处理并设 `cal_spec=True` 重算频谱。分阶段 MPI 建库时先执行频谱阶段。若仅改变波形基底或角向求和方法，可设置 `cal_spec=False, check_finished=False` 复用兼容的径向谱。

从 `pygrnwang.create_qseis2027_bulk` 或 `pygrnwang.create_qssp2027_bulk` 导入对应函数。QSEIS 的 `receiver_depth_mode` 可选 `multi`、`grouped` 或 `single`。QSSP 的 `basis_mode` 可选 `spgrn` 或 `full`。

| 步骤 | QSEIS2027 | QSSP2027 |
| --- | --- | --- |
| 预处理 | {py:obj}`pre_process_qseis2027 <pygrnwang.create_qseis2027_bulk.pre_process_qseis2027>` | {py:obj}`pre_process_qssp2027 <pygrnwang.create_qssp2027_bulk.pre_process_qssp2027>` |
| 串行 | {py:obj}`create_grnlib_qseis2027_sequential <pygrnwang.create_qseis2027_bulk.create_grnlib_qseis2027_sequential>` | {py:obj}`create_grnlib_qssp2027_sequential <pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_sequential>` |
| 本地并行 | {py:obj}`create_grnlib_qseis2027_parallel <pygrnwang.create_qseis2027_bulk.create_grnlib_qseis2027_parallel>` | {py:obj}`create_grnlib_qssp2027_parallel <pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_parallel>` |
| MPI | {py:obj}`create_grnlib_qseis2027_parallel_multi_nodes <pygrnwang.create_qseis2027_bulk.create_grnlib_qseis2027_parallel_multi_nodes>` | {py:obj}`create_grnlib_qssp2027_parallel_multi_nodes <pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_parallel_multi_nodes>` |
| 完整性检查 | {py:obj}`check_grnlib_qseis2027 <pygrnwang.create_qseis2027_bulk.check_grnlib_qseis2027>` | {py:obj}`check_grnlib_qssp2027 <pygrnwang.create_qssp2027_bulk.check_grnlib_qssp2027>` |

QSSP2027 若分两次启动 MPI，先运行 {py:obj}`create_grnlib_qssp2027_spec_parallel_multi_nodes <pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_spec_parallel_multi_nodes>`，再运行 {py:obj}`create_grnlib_qssp2027_func_parallel_multi_nodes <pygrnwang.create_qssp2027_bulk.create_grnlib_qssp2027_func_parallel_multi_nodes>`。

从 `pygrnwang.read_qseis2027` 导入 {py:obj}`seek_qseis2027 <pygrnwang.read_qseis2027.seek_qseis2027>`，或从 `pygrnwang.read_qssp2027` 导入 {py:obj}`seek_qssp2027 <pygrnwang.read_qssp2027.seek_qssp2027>`。两者默认选择最近节点。

QSSP2027 提供以下接口，便于重复使用同一套基响应。

- {py:obj}`seek_raw_qssp2027 <pygrnwang.read_qssp2027.seek_raw_qssp2027>` 返回原始 RTP 列序，{py:obj}`seek_basis_qssp2027 <pygrnwang.read_qssp2027.seek_basis_qssp2027>` 返回独立基响应。
- {py:obj}`synthesize_qssp2027 <pygrnwang.read_qssp2027.synthesize_qssp2027>` 用独立基响应合成一组波形。
- {py:obj}`GridGFCache <pygrnwang.read_qssp2027.GridGFCache>` 缓存格点响应，{py:obj}`synthesize_from_cache <pygrnwang.read_qssp2027.synthesize_from_cache>` 可一次处理多个震源机制，默认使用三线性插值。与单点读取对比时应设置相同的 `interpolate_type`。

例如，在入门示例的同一接收点将走向从 30° 改为 60°，两组震源机制共用缓存中的基响应。返回数组依次按震源机制、东、北、向上三分量位移和时间排列，位移单位为米。

```python
from pathlib import Path
from pygrnwang.read_qssp2027 import GridGFCache, synthesize_from_cache

cache = GridGFCache(str(Path("qssp-demo").resolve()), max_blocks=4)
waveforms, arrivals = synthesize_from_cache(
    cache, event_depth_km=10, receiver_depth_km=3, az_deg=37, dist_km=300,
    focal_mechanisms=[[1e15, 30, 45, 90], [1e15, 60, 45, 90]],
    srate=0.25, output_type="disp", rotate=True, interpolate_type=0,
)
assert waveforms.shape == (2, 3, 32)
```

| 常用参数 | 怎样设置 |
| --- | --- |
| `path_green` | 库根目录绝对路径。部分执行器会改变当前工作目录 |
| `processes_num` | 预处理时安排的并行任务数。实际并发还受任务数和内存限制 |
| `check_finished` | 复用已成功的任务。改变模型或计算配置时请用新目录 |
| `max_retries` | 失败后的额外尝试次数，0 表示只运行一次 |
| `convert_pd2bin`、`remove_pd` | 两个 2027 后端默认直接写二进制。若需要同时保留文本，设 `convert_pd2bin=True, remove_pd=False` |

[入门示例](first-library.md)使用不同的距离与采样间隔演示两种建库方法。需要同一组台站的波形时，请使用[区域对比](backend-comparison.md)的设置。并发和重试见[并行计算](parallel.md)。

### `pygrnwang.create_edgrn_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_edgrn2 <pygrnwang.create_edgrn_bulk.pre_process_edgrn2>` | 写入分层模型、距离和带额外插值层的源深网格。 |
| {py:obj}`create_grnlib_edgrn2_sequential <pygrnwang.create_edgrn_bulk.create_grnlib_edgrn2_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_edgrn2_parallel <pygrnwang.create_edgrn_bulk.create_grnlib_edgrn2_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_edgrn2_parallel_multi_nodes <pygrnwang.create_edgrn_bulk.create_grnlib_edgrn2_parallel_multi_nodes>` | 多节点 MPI 计算。启动前在共享路径完成一次预处理。 |
| {py:obj}`check_grnlib_edgrn2 <pygrnwang.create_edgrn_bulk.check_grnlib_edgrn2>` | 核对文件与网格，返回问题列表。 |

### `pygrnwang.create_edcmp_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_edcmp2 <pygrnwang.create_edcmp_bulk.pre_process_edcmp2>` | 为源深、观测深度和五种基解生成静态计算任务。 |
| {py:obj}`create_grnlib_edcmp2_sequential <pygrnwang.create_edcmp_bulk.create_grnlib_edcmp2_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_edcmp2_parallel <pygrnwang.create_edcmp_bulk.create_grnlib_edcmp2_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_edcmp2_parallel_multi_nodes <pygrnwang.create_edcmp_bulk.create_grnlib_edcmp2_parallel_multi_nodes>` | 多节点 MPI 计算。启动前在共享路径完成一次预处理。 |
| {py:obj}`convert_pd2bin_edcmp2_all <pygrnwang.create_edcmp_bulk.convert_pd2bin_edcmp2_all>` | 把已完成任务的文本结果转为供读取器使用的二进制文件。 |
| {py:obj}`check_grnlib_edcmp2 <pygrnwang.create_edcmp_bulk.check_grnlib_edcmp2>` | 核对文件与网格，返回问题列表。 |

### `pygrnwang.create_qseis06_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_qseis06 <pygrnwang.create_qseis06_bulk.pre_process_qseis06>` | 按源深、接收深度和距离网格写入模型、输入及任务分组。 |
| {py:obj}`pre_process_qseis06_strain_rate <pygrnwang.create_qseis06_bulk.pre_process_qseis06_strain_rate>` | 生成含空间扰动节点的专用差分库输入。 |
| {py:obj}`create_grnlib_qseis06_sequential <pygrnwang.create_qseis06_bulk.create_grnlib_qseis06_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_qseis06_parallel <pygrnwang.create_qseis06_bulk.create_grnlib_qseis06_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_qseis06_parallel_multi_nodes <pygrnwang.create_qseis06_bulk.create_grnlib_qseis06_parallel_multi_nodes>` | 多节点 MPI 计算。启动前在共享路径完成一次预处理。 |
| {py:obj}`convert_pd2bin_qseis06_all <pygrnwang.create_qseis06_bulk.convert_pd2bin_qseis06_all>` | 把已完成任务的文本结果转为供读取器使用的二进制文件。 |
| {py:obj}`check_grnlib_qseis06 <pygrnwang.create_qseis06_bulk.check_grnlib_qseis06>` | 核对文件与网格，返回问题列表。 |

### `pygrnwang.create_qseis2025_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_qseis2025 <pygrnwang.create_qseis2025_bulk.pre_process_qseis2025>` | 按源深、接收深度和距离网格写入模型、输入及任务分组。 |
| {py:obj}`create_grnlib_qseis2025_sequential <pygrnwang.create_qseis2025_bulk.create_grnlib_qseis2025_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_qseis2025_parallel <pygrnwang.create_qseis2025_bulk.create_grnlib_qseis2025_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_qseis2025_parallel_multi_nodes <pygrnwang.create_qseis2025_bulk.create_grnlib_qseis2025_parallel_multi_nodes>` | 多节点 MPI 计算。启动前在共享路径完成一次预处理。 |
| {py:obj}`convert_pd2bin_qseis2025_all <pygrnwang.create_qseis2025_bulk.convert_pd2bin_qseis2025_all>` | 把已完成任务的文本结果转为供读取器使用的二进制文件。 |
| {py:obj}`check_grnlib_qseis2025 <pygrnwang.create_qseis2025_bulk.check_grnlib_qseis2025>` | 核对文件与网格，返回问题列表。 |

### `pygrnwang.create_spgrn2012_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_spgrn2012 <pygrnwang.create_spgrn2012_bulk.pre_process_spgrn2012>` | 按源深、接收深度和距离网格写入模型、输入及任务分组。 |
| {py:obj}`create_grnlib_spgrn2012_sequential <pygrnwang.create_spgrn2012_bulk.create_grnlib_spgrn2012_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_spgrn2012_parallel <pygrnwang.create_spgrn2012_bulk.create_grnlib_spgrn2012_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_spgrn2012_parallel_multi_nodes <pygrnwang.create_spgrn2012_bulk.create_grnlib_spgrn2012_parallel_multi_nodes>` | 多节点 MPI 计算。启动前在共享路径完成一次预处理。 |
| {py:obj}`check_grnlib_spgrn2012 <pygrnwang.create_spgrn2012_bulk.check_grnlib_spgrn2012>` | 核对文件与网格，返回问题列表。 |

### `pygrnwang.create_spgrn2020_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_spgrn2020 <pygrnwang.create_spgrn2020_bulk.pre_process_spgrn2020>` | 按源深、接收深度和距离网格写入模型、输入及任务分组。 |
| {py:obj}`create_grnlib_spgrn2020_sequential <pygrnwang.create_spgrn2020_bulk.create_grnlib_spgrn2020_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_spgrn2020_parallel <pygrnwang.create_spgrn2020_bulk.create_grnlib_spgrn2020_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_spgrn2020_parallel_multi_nodes <pygrnwang.create_spgrn2020_bulk.create_grnlib_spgrn2020_parallel_multi_nodes>` | 多节点 MPI 计算。启动前在共享路径完成一次预处理。 |
| {py:obj}`check_grnlib_spgrn2020 <pygrnwang.create_spgrn2020_bulk.check_grnlib_spgrn2020>` | 核对文件与网格，返回问题列表。 |

### `pygrnwang.create_qssp2020_bulk`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`pre_process_qssp2020 <pygrnwang.create_qssp2020_bulk.pre_process_qssp2020>` | 准备频谱和六个矩张量基解的输入及任务分组。 |
| {py:obj}`create_grnlib_qssp2020_sequential <pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_sequential>` | 串行执行准备好的任务并检查结果。 |
| {py:obj}`create_grnlib_qssp2020_parallel <pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_parallel>` | 使用本机多个进程执行准备好的任务。 |
| {py:obj}`create_grnlib_qssp2020_spec_parallel_multi_nodes <pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_spec_parallel_multi_nodes>` | 使用 MPI 计算频谱。完成并检查后再运行时域阶段。 |
| {py:obj}`create_grnlib_qssp2020_func_parallel_multi_nodes <pygrnwang.create_qssp2020_bulk.create_grnlib_qssp2020_func_parallel_multi_nodes>` | 使用 MPI 从完整频谱合成时域，随后单独转换输出。 |
| {py:obj}`convert_pd2bin_qssp2020_all <pygrnwang.create_qssp2020_bulk.convert_pd2bin_qssp2020_all>` | 把已完成任务的文本结果转为供读取器使用的二进制文件。 |
| {py:obj}`check_grnlib_qssp2020 <pygrnwang.create_qssp2020_bulk.check_grnlib_qssp2020>` | 核对文件与网格，返回问题列表。 |

## 读取、合成与缓存

对于动力学库，`only_seismograms=True` 返回形状为（分量数，采样点数）的数组。
设为 False 后，常规读取接口还会返回走时信息、重算到时以及所选节点位置。
`shift=False` 时重算到时为 None。静态结果没有时间维。完整示例见[读取与处理](reading.md)。

| 读取参数 | 单位或选择 |
| --- | --- |
| `event_depth_km`、`receiver_depth_km`、`dist_km` | km，深度向下为正 |
| `az_deg` | 从震源指向台站，从北顺时针量取的角度 |
| `focal_mechanism` | 三个角、地震矩加三个角、六分量矩张量或标量矩加六分量。静态库另按面积与滑移缩放 |
| `srate`、`freq_band` | 输出采样率与滤波截止频率均按 Hz 给出，后者为频带上下限 |
| `before_p`、`pad_zeros` | 分别选择相对 P 波或相对震源的时间窗，不能同时指定 |
| `shift` | 按新位置的 P/S 到时修正波形。对照原始到时请保持 False |

### `pygrnwang.read_syn`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`read_syn <pygrnwang.read_syn.read_syn>` | 按 `method` 选择动态库。静态库使用 `seek_edcmp2` 或 `seek_edcmp2_bulk`。 |

### `pygrnwang.read_edcmp`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_edcmp2 <pygrnwang.read_edcmp.seek_edcmp2>` | 查询一个静态源的分量向量。核对位错面积与滑移量。 |
| {py:obj}`seek_edcmp2_bulk <pygrnwang.read_edcmp.seek_edcmp2_bulk>` | 按最近网格批量读汇总二进制文件。每行对应一次查询。 |

### `pygrnwang.read_qseis2025`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_qseis2025 <pygrnwang.read_qseis2025.seek_qseis2025>` | 读取 QSEIS2025 启用的向量、应变、应力或旋转等结果。 |

### `pygrnwang.read_qseis06`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_qseis06 <pygrnwang.read_qseis06.seek_qseis06>` | 读取旧版 QSEIS06 三分量波形。空间导数另用差分接口。 |

### `pygrnwang.read_qseis06_diff`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_qseis06_strain_rate_diff <pygrnwang.read_qseis06_diff.seek_qseis06_strain_rate_diff>` | 用扰动网格计算六分量应变率。需要预先建立差分库。 |
| {py:obj}`seek_qseis06_stress_rate_diff <pygrnwang.read_qseis06_diff.seek_qseis06_stress_rate_diff>` | 从差分库及弹性参数计算六分量应力率。 |
| {py:obj}`convert_strain2stress <pygrnwang.read_qseis06_diff.convert_strain2stress>` | 用各向同性弹性关系将应变张量换成应力张量。 |

### `pygrnwang.read_spgrn2012`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_spgrn2012 <pygrnwang.read_spgrn2012.seek_spgrn2012>` | 用旧版 SPGRN 距离折合时间记录合成三分量波形。 |

### `pygrnwang.read_spgrn2020`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_spgrn2020 <pygrnwang.read_spgrn2020.seek_spgrn2020>` | 从 SPGRN2020 十个基解合成波形，可按源深、接收深度与距离插值。 |
| {py:obj}`GridGFCache <pygrnwang.read_spgrn2020.GridGFCache>` | 为一套 SPGRN2020 库缓存节点波形和走时。更换底层库时重新建缓存。 |
| {py:obj}`GridGFCache.get_block <pygrnwang.read_spgrn2020.GridGFCache.get_block>` | 按准确深度节点和距离下标取基解块，并更新缓存访问顺序。 |
| {py:obj}`GridGFCache.time_series <pygrnwang.read_spgrn2020.GridGFCache.time_series>` | 在共同时间网格上插值得到基解。n_cols 限制保留的列数。 |
| {py:obj}`GridGFCache.tpts_table <pygrnwang.read_spgrn2020.GridGFCache.tpts_table>` | 从缓存读取最近节点的 P 和 S 走时信息。 |
| {py:obj}`synthesize_from_cache <pygrnwang.read_spgrn2020.synthesize_from_cache>` | 对同一几何位置的多组震源机制批量合成，返回波形数组与走时表。 |

### `pygrnwang.read_qssp2020`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`seek_qssp2020 <pygrnwang.read_qssp2020.seek_qssp2020>` | 从已生成的 QSSP 时域库合成所选物理量。输出种类须在建库时开启。 |

### `pygrnwang.read_by_qssp`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`read_by_qssp <pygrnwang.read_by_qssp.read_by_qssp>` | 用现有 QSSP 频谱直接算一个台站。保留原始时标时设 center_source=False。 |

### `pygrnwang.read_green_info_spgrn`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`read_green_info_spgrn <pygrnwang.read_green_info_spgrn.read_green_info_spgrn>` | 解析 GreenInfo 文件里的原生步长、点数和实际距离表。 |

### `pygrnwang.read_tpts_table`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`read_tpts_table <pygrnwang.read_tpts_table.read_tpts_table>` | 按最近距离读取 SPGRN 原生到时、出射角与慢度。 |

### `pygrnwang.utils`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`read_tpts_table <pygrnwang.utils.read_tpts_table>` | 按距离下标读取平直二进制走时表，返回 P、S 到时。 |

## 走时与模型文件

深度和距离以 km 输入，到时以秒返回。震相缺失时先检查有限性，再换算成样本号。
用自定义模型时，先在主进程准备模型文件。见[走时与模型缓存](taup.md)。

### `pygrnwang.pytaup`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`cal_first_p <pygrnwang.pytaup.cal_first_p>` | 计算首个可用 P 到时。 |
| {py:obj}`cal_first_s <pygrnwang.pytaup.cal_first_s>` | 计算首个可用 S 到时。 |
| {py:obj}`cal_first_p_s <pygrnwang.pytaup.cal_first_p_s>` | 一次返回 P、S 到时，单位为秒。 |
| {py:obj}`taup_time_java <pygrnwang.pytaup.taup_time_java>` | 指定 Java TauP 后端查询震相、时间和射线参数，要求 JDK 可用。 |
| {py:obj}`taup_create_npz_file <pygrnwang.pytaup.taup_create_npz_file>` | 准备模型并返回后续应使用的路径。Java 返回 ND，ObsPy 返回 NPZ。 |
| {py:obj}`create_tpts_table <pygrnwang.pytaup.create_tpts_table>` | 按给定距离顺序写入 P、S 两个单精度二进制表。 |

## 震源、坐标与信号处理

震源张量通常使用北、东、下坐标。波形结果默认东、北、上，不能直接混用。
尤其注意下面的地心坐标换算函数采用米。参见[科学约定](conventions.md)与[模型文件](models.md)。

### `pygrnwang.focal_mechanism`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`check_convert_fm <pygrnwang.focal_mechanism.check_convert_fm>` | 把支持的震源参数统一为六分量矩张量，检查归一化条件。 |
| {py:obj}`plane2mt <pygrnwang.focal_mechanism.plane2mt>` | 把走向、倾角、滑动角转换成矩张量。 |
| {py:obj}`convert_mt_axis <pygrnwang.focal_mechanism.convert_mt_axis>` | 在 NED 和球坐标分量顺序之间转换。 |
| {py:obj}`tensor2full_tensor_matrix <pygrnwang.focal_mechanism.tensor2full_tensor_matrix>` | 把六分量还原为 3×3 对称矩阵。 |
| {py:obj}`moment_from_moment_tensor <pygrnwang.focal_mechanism.moment_from_moment_tensor>` | 按对称矩张量的范数计算标量矩，支持分量在前的批量输入。 |
| {py:obj}`cal_m0_from_mt <pygrnwang.focal_mechanism.cal_m0_from_mt>` | 计算标量矩，单位与输入张量一致。 |
| {py:obj}`mt2plane <pygrnwang.focal_mechanism.mt2plane>` | 从矩张量求双力偶节面、法向、滑动方向、主轴和特征值。 |
| {py:obj}`plane2nd <pygrnwang.focal_mechanism.plane2nd>` | 由走向、倾角、滑动角求法向量和滑动向量。 |
| {py:obj}`plane2tbp <pygrnwang.focal_mechanism.plane2tbp>` | 求张轴、中间轴、压轴三个方向。 |

### `pygrnwang.geo`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`rotate_2d_points <pygrnwang.geo.rotate_2d_points>` | 按角度旋转平面点集。 |
| {py:obj}`rotate_rtz_to_enz <pygrnwang.geo.rotate_rtz_to_enz>` | 把径向、横向和向上分量转换为东、北、上。 |
| {py:obj}`create_rotate_z_mat <pygrnwang.geo.create_rotate_z_mat>` | 构造绕第三轴的旋转矩阵，输入角度为弧度。 |
| {py:obj}`rotate_symmetric_tensor_series <pygrnwang.geo.rotate_symmetric_tensor_series>` | 按弧度旋转一系列对称张量，输入每行一个六分量张量。 |
| {py:obj}`geo_2_r_earth <pygrnwang.geo.geo_2_r_earth>` | 经纬度和深度转换为地心直角坐标，深度与坐标均为米。 |
| {py:obj}`r_earth_2_geo <pygrnwang.geo.r_earth_2_geo>` | 由地心坐标恢复纬度、经度和深度。 |
| {py:obj}`convert_axis_delta_geo2ned <pygrnwang.geo.convert_axis_delta_geo2ned>` | 将两点之间的弦向量投影到参考点的北、东、下方向，输出米。 |
| {py:obj}`convert_axis_delta_ned2geo <pygrnwang.geo.convert_axis_delta_ned2geo>` | 根据参考点和局部 NED 偏移反算目标点位置。 |

### `pygrnwang.signal_process`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`taper <pygrnwang.signal_process.taper>` | 给一维记录两端加 Hann 窗。 |
| {py:obj}`cal_sos <pygrnwang.signal_process.cal_sos>` | 生成巴特沃斯滤波器的二阶节系数。 |
| {py:obj}`filter_butter <pygrnwang.signal_process.filter_butter>` | 按频带滤波，zero_phase=True 使用双向处理。 |
| {py:obj}`resample <pygrnwang.signal_process.resample>` | 将等间隔数据转换到目标采样率，输入采样率用 Hz。 |
| {py:obj}`linear_interp <pygrnwang.signal_process.linear_interp>` | 按指定输出点数作线性插值。 |

### `pygrnwang.utils`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`read_nd <pygrnwang.utils.read_nd>` | 读取 ND 数值行，用 with_Q 区分四列和六列。 |
| {py:obj}`read_material_nd <pygrnwang.utils.read_material_nd>` | 从 ak135fc 或四列 ND 文件选取目标深度处或更深的首个材料节点。 |
| {py:obj}`read_layerd_material <pygrnwang.utils.read_layerd_material>` | 从分层厚度表选择材料。函数名沿用原拼写。 |
| {py:obj}`convert_earth_model_nd2inp <pygrnwang.utils.convert_earth_model_nd2inp>` | 把六列模型转为带层号的求解器输入。 |
| {py:obj}`convert_earth_model_nd2nd_without_Q <pygrnwang.utils.convert_earth_model_nd2nd_without_Q>` | 去掉 Q 值两列，保留走时模型需要的速度、密度和分界。 |
| {py:obj}`create_stf <pygrnwang.utils.create_stf>` | 按持续时间和采样率生成归一化的 sin² 震源率函数。 |
| {py:obj}`cal_grid <pygrnwang.utils.cal_grid>` | 生成等距网格。无法整除时末点可超过目标上限。 |

### `pygrnwang.create_nd_by_crust1_ak135`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`create_nd_by_crust1_ak135 <pygrnwang.create_nd_by_crust1_ak135.create_nd_by_crust1_ak135>` | 用当地 CRUST1 地壳和 AK135 地幔拼接速度模型。 |

### `pygrnwang.crust1`

| 接口 | 用途与注意事项 |
| --- | --- |
| {py:obj}`CrustModel <pygrnwang.crust1.CrustModel>` | 载入 CRUST1 地壳模型数据。 |
| {py:obj}`CrustModel.get_point <pygrnwang.crust1.CrustModel.get_point>` | 按经纬度查询地壳各层参数。 |
