# pygrnwang

[English](README.md) · **简体中文** · [中文手册](https://zhou-jiangcheng.github.io/pygrnwang/zh/index.html) · [版本变化](docs/zh/changes.md)

pygrnwang 用于建立地震格林函数库，并从库中合成不同震源机制和方位角下的波形。Python 负责建库、读取和合成，Fortran 求解器基于汪荣江博士的程序开发。两个 2027 后端均可在一次计算中处理多个接收深度。

| 推荐后端 | 地球模型 | 本文算例 | 独立运行 |
| --- | --- | --- | --- |
| [QSEIS2027](docs/zh/qseis2027.md) | 分层半空间 | 30 km 处的六分量应力 | [源码](fortran_src_codes/qseis2027_src) · [中文手册（PDF）](docs/_static/manuals/QSEIS2027-zh.pdf) |
| [QSSP2027](docs/zh/qssp2027.md) | 球形地球 | 300 km 处的三分量位移 | [源码](fortran_src_codes/qssp2027_src) · [中文手册（PDF）](docs/_static/manuals/QSSP2027-zh.pdf) |

**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020、QSSP2020 和 EDGRN/EDCMP 开展新计算。保留[旧算例](examples)供复现使用。EDGRN/EDCMP 用于单独的静态形变计算。

## 安装

使用 Python 3.9 或更高版本。以下示例基于 **pygrnwang 4.0.0**。如果当前平台有对应的预编译包，在已激活的环境中运行以下命令。

```bash
python -m pip install "pygrnwang>=4.0.0"
python -c "import pygrnwang; print(pygrnwang.__version__)"
```

在 Linux 和 macOS 上批量建库时，请采用可编辑安装，确保建库程序能找到求解器。将 `gfortran` 加入系统路径后，在仓库根目录运行 `python -m pip install -e .`。编译器和各平台的配置见[安装指南](docs/zh/installation.md)。当环境中有 `java` 和 `javac` 时，程序通过 Java 调用 TauP 计算走时，否则使用 ObsPy。

<!-- examples-start -->

## 准备共用模型

在新的工作目录中运行以下代码一次。然后任选一个后端，将建库和读取代码分别保存为 Python 脚本，在同一目录中依次运行。模型文件或建库目录已存在时，相应的创建步骤会停止。如果已有参数相同的库，可以直接修改读取脚本中的 `root`，跳过模型准备和建库。

模型采用随包提供的 AK135-FC 波速和密度，衰减参数统一设为 **`Qp=600` 和 `Qs=300`**。算例使用短时间窗和较粗的网格。用于研究前，请根据目标频段检查模型和数值收敛性。

```python
from pathlib import Path
from pygrnwang.ak135fc import s as ak135

with Path("ak135-demo.nd").open("x", encoding="ascii") as model:
    for line in ak135.splitlines():
        q = " 600 300" if len(line.split()) > 1 else ""
        model.write(line + q + "\n")
```

两个算例都将震源深度设为 10 km，同时存储位移和应力。深度向下为正，距离和深度均以 km 为单位。`read_syn` 中的 `[1e15, 30, 45, 90]` 依次为标量地震矩（N·m）、走向、倾角和滑动角（度）。从震源指向接收点的方位角从正北顺时针量取，本例为 37°。也可以直接输入北、东、下坐标系的六分量矩张量，顺序为 `[Mnn, Mne, Mnd, Mee, Med, Mdd]`。

## QSEIS2027

### 建立分层半空间格林函数库

保留模型的前 24 条数值记录，界面名称不计入行数。最后一条记录定义输入模型的下部半空间。接收深度为 0、3、7 km，震中距为 15、30、45 km。建库完成后检查文件及其数值。

```python
from pathlib import Path
from pygrnwang.create_qseis2027_bulk import (
    pre_process_qseis2027,
    create_grnlib_qseis2027_sequential,
    check_grnlib_qseis2027,
)

if __name__ == "__main__":
    root = Path("qseis-demo").resolve()
    root.mkdir()
    pre_process_qseis2027(
        path_green=str(root), path_nd=str(Path("ak135-demo.nd").resolve()),
        processes_num=1, earth_model_layer_num=24,
        event_depth_list=[10], receiver_depth_list=[0, 3, 7],
        receiver_depth_mode="multi",
        dist_range=[15, 45], delta_dist=15, N_each_group=3,
        time_window=31.5, sampling_interval=0.5, time_reduction_velo=0,
        wavelet_type=2, wavelet_duration=4,
        output_observables=[1, 0, 0, 1, 0],
    )
    create_grnlib_qseis2027_sequential(str(root))
    problems = check_grnlib_qseis2027(str(root), check_values=True)
    assert not problems, problems
```

### 读取应力基响应并合成六分量应力

目录 `10.00/3.00/0_0` 依次指定震源深度、接收深度和距离分组。组内索引从 0 开始，`start_count=1` 对应第二个距离，即 30 km。底层读取函数返回分量名和基响应，`read_syn` 根据震源机制合成应力并旋转坐标系。

```python
from pathlib import Path
import numpy as np
from pygrnwang.read_qseis2027 import read_time_series_qseis2027_bin
from pygrnwang.read_syn import read_syn

root = Path("qseis-demo").resolve()
group = root / "10.00" / "3.00" / "0_0"
psv, sh, kernels = read_time_series_qseis2027_bin(
    group, start_count=1, output_type="stress", sampling_num=64,
)
print(psv + sh, [k.shape for k in kernels])

stress = read_syn(
    method="qseis2027", path_green=str(root),
    event_depth_km=10, receiver_depth_km=3, dist_km=30, az_deg=37,
    focal_mechanism=[1e15, 30, 45, 90], srate=2,
    output_type="stress", rotate=True,
)
time_s = np.arange(stress.shape[1]) * 0.5
assert stress.shape == (6, 64) and np.isfinite(stress).all()
print(stress.shape, stress.dtype, time_s[[0, -1]])
```

应力数组为 `(6, 64) float32`，单位为 Pa，行顺序为 `EE, EN, EU, NN, NU, UU`。采样率为 2 Hz，共 64 点，时间范围为 0 至 31.5 s。如需位移，将 `read_syn` 的参数改为 `output_type="disp"`，返回三行数据。

## QSSP2027

### 建立球形地球格林函数库

使用完整地球模型，接收深度为 0、3、10、15 km，震中距为 300、600、900 km。首次建库计算频谱并存入 `GreenSpec`，时域记录保存在 `GreenFunc`。只有频谱计算所需的输入一致时，才可用 `cal_spec=False` 复用已有频谱。

```python
from pathlib import Path
from pygrnwang.create_qssp2027_bulk import (
    pre_process_qssp2027,
    create_grnlib_qssp2027_sequential,
    check_grnlib_qssp2027,
)

if __name__ == "__main__":
    root = Path("qssp-demo").resolve()
    root.mkdir()
    pre_process_qssp2027(
        path_green=str(root), path_nd=str(Path("ak135-demo.nd").resolve()),
        processes_num=1, basis_mode="spgrn",
        event_depth_list=[10], receiver_depth_list=[0, 3, 10, 15],
        dist_range=[300, 900], delta_dist=300,
        spec_time_window=252, time_window=124, sampling_interval=4,
        time_reduction=-8, max_frequency=0.0625, max_slowness=0.3,
        anti_alias=0.01, turning_point_filter=0,
        turning_point_d1=0, turning_point_d2=6371, free_surface_filter=1,
        gravity_fc=0, gravity_harmonic=0, cal_sph=1, cal_tor=1,
        min_harmonic=60, max_harmonic=800,
        source_radius=0, source_duration=16,
        output_observables=[1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
    )
    create_grnlib_qssp2027_sequential(str(root), cal_spec=True)
    problems = check_grnlib_qssp2027(str(root), check_values=True)
    assert not problems, problems
```

### 读取十条独立基响应并合成三分量位移

在接收深度 3 km、震中距 300 km 处，`seek_basis_qssp2027` 读取十条独立位移基响应。改变震源机制后，可直接从同一库合成新的位移波形。

```python
from pathlib import Path
import numpy as np
from pygrnwang.read_qssp2027 import seek_basis_qssp2027
from pygrnwang.read_syn import read_syn

root = Path("qssp-demo").resolve()
basis = seek_basis_qssp2027(
    str(root), event_depth=10, receiver_depth=3, dist=300, output_type="disp",
)
print(basis.shape)

disp = read_syn(
    method="qssp2027", path_green=str(root),
    event_depth_km=10, receiver_depth_km=3, dist_km=300, az_deg=37,
    focal_mechanism=[1e15, 30, 45, 90], srate=0.25,
    output_type="disp", rotate=True,
)
time_s = -8 + np.arange(disp.shape[1]) * 4
assert disp.shape == (3, 32) and np.isfinite(disp).all()
print(disp.shape, disp.dtype, time_s[[0, -1]])
```

基响应数组的形状为 `(10, 32)`。合成位移为 `(3, 32) float32`，单位为 m，行顺序为东、北、上。采样率为 0.25 Hz，共 32 点，时间范围为 −8 至 116 s。如需应力，将 `read_syn` 的参数改为 `output_type="stress"`，返回六行数据。

<!-- examples-end -->

## 存储与复用

- 请将 `green_lib_info.json` 与各深度和距离目录一起保存。两个后端建库时均由 Fortran 直接写入 `float32` 二进制波形。读库和合成结果为 `float32`，内部传播和重力积分保留双精度。
- 如需[文本输出](docs/zh/api.md)，设置 `convert_pd2bin=False`。如需同时保留文本和二进制，保持转换开启并设置 `remove_pd=False`。独立运行时默认输出文本，可加 `--binary` 写入二进制。
- QSSP2027 支持全部 11 类物理量。默认 `basis_mode="spgrn"` 对每种平动量存储 10 条记录、对称张量 20 条、旋转量 8 条、重力仪响应 4 条。如需完整基响应，可设为 `basis_mode="full"`。
- QSEIS2027 旧版仅保留 4 位有效数字的波形需要重算才能提高精度。QSSP2027 在线性密度层重力积分修正前生成的频谱，请用 `cal_spec=True` 重算。

更多内容见[分量与时间约定](docs/zh/conventions.md)、[并行建库](docs/zh/parallel.md)、[读库与合成](docs/zh/reading.md)和[算例验证](docs/zh/validation.md)。

## 参考文献

请按实际使用的计算方法引用相应文献，并记录软件版本、地球模型和数值参数。走时计算等相关文献见[引用说明](docs/zh/references.md)。

### QSEIS2027

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733). *Bulletin of the Seismological Society of America*, 89(3), 733–741.
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modeling dynamic coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, ggaf534.

### QSSP2027

- Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). [Complete synthetic seismograms based on a spherical self-gravitating earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). *Geophysical Journal International*, 210(3), 1739–1764.

### QSEIS / QSSP

- Wang, R., & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). *Geophysical Journal International*, 170(1), 239–248.

### EDGRN / EDCMP

- Wang, R. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004%2802%2900111-5). *Computers & Geosciences*, 29(2), 195–207.
