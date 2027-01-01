<p align="center">
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/"><img src="./docs/_static/pygrnwang.svg" alt="pygrnwang" width="380" /></a>
</p>

<p align="center">
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang"><img alt="Code size" src="https://img.shields.io/github/languages/code-size/Zhou-Jiangcheng/pygrnwang" /></a>
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang/actions/workflows/docs.yml"><img alt="Documentation" src="https://img.shields.io/github/actions/workflow/status/Zhou-Jiangcheng/pygrnwang/docs.yml?label=docs" /></a>
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/installation.html"><img alt="Python 3.9+" src="https://img.shields.io/badge/Python-3.9%2B-3776AB" /></a>
  <a href="./LICENSE"><img alt="License" src="https://img.shields.io/github/license/Zhou-Jiangcheng/pygrnwang" /></a>
</p>

<h2 align="center">
  <a href="https://github.com/Zhou-Jiangcheng/pygrnwang">pygrnwang</a> &mdash; 用 Python 建立地震格林函数库<br />计算静态形变、地震记录和应力时程
</h2>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong><br />
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/">English documentation</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/">中文手册</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/changes.html">版本说明</a>
</p>

## 主要功能

**静态计算**推荐 EDSTAT2027 或 EDGRN/EDCMP。**动态计算**推荐 QSEIS2027 和 QSSP2027。EDSTAT2027、QSEIS2027 和 QSSP2027 共用[有限断层合成接口](docs/zh/finite-fault.md)。给定地球模型、震源深度和接收网格后，可复用同一套格林函数库，改变震源机制或方位角进行合成。

| 推荐后端 | 地球模型 | 算例 | 独立 Fortran 程序 |
| --- | --- | --- | --- |
| [EDSTAT2027](docs/zh/edstat2027.md) | 静态弹性半空间 | [全矩张量与单力](examples/edstat2027.py) | [Fortran](fortran_src_codes/edstat2027_src/) |
| [EDGRN/EDCMP](https://zhou-jiangcheng.github.io/pygrnwang/zh/edgrn-edcmp.html) | 分层弹性半空间 | [三个台站的静态位移](examples/edgrn_edcmp.py) | [EDGRN](fortran_src_codes/edgrn2.0_src/) · [EDCMP](fortran_src_codes/edcmp2.0_src/) |
| [QSEIS2027](https://zhou-jiangcheng.github.io/pygrnwang/zh/qseis2027.html) · [数学推导](https://zhou-jiangcheng.github.io/pygrnwang/zh/qseis2027-derivation.html) | 分层半空间 | 30 km 处的六分量应力 | [仓库](https://github.com/Zhou-Jiangcheng/qseis2027) · [PDF](docs/_static/manuals/QSEIS2027-zh.pdf) |
| [QSSP2027](https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027.html) · [数学推导](https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027-derivation.html) | 球形地球 | 300 km 处的三分量位移 | [仓库](https://github.com/Zhou-Jiangcheng/qssp2027) · [PDF](docs/_static/manuals/QSSP2027-zh.pdf) |

- **静态形变**。EDGRN 计算静态格林函数，EDCMP 计算位错响应，可合成位移、应变、应力和倾斜。
- **多接收深度计算**。QSEIS2027 和 QSSP2027均可在多个接收深度间共用传播计算。可串行建库，也可用[多进程或 MPI 并行建库](https://zhou-jiangcheng.github.io/pygrnwang/zh/parallel.html)。
- **波形合成**。向 [`read_syn`](https://zhou-jiangcheng.github.io/pygrnwang/zh/reading.html) 传入矩张量或双力偶震源参数。QSSP2027 支持 11 类物理量，采用精简基响应时，位移存储 10 条记录，应力存储 20 条。
- **二进制存储**。QSEIS2027 和 QSSP2027 直接写入 `float32` 波形，读库和合成结果均为 `float32` 数组。内部传播和重力积分保留双精度。

这些后端基于汪荣江博士的 Fortran 程序。**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020 和 QSSP2020 开展新的动态计算。[区域算例](examples/README.md)使用同一组台站[对比 QSEIS2027 与 QSSP2027](https://zhou-jiangcheng.github.io/pygrnwang/zh/backend-comparison.html)。

## 快速安装

要安装下列示例使用的版本，请激活 Python 3.9 或更高版本的环境并运行

```bash
python -m pip install "pygrnwang==4.0.0"
```

匹配平台的 wheel 已包含编译好的求解器。若 pip 选择源码包，则需要 `gfortran`。如需在 Git 仓库中运行算例，可按以下步骤从源码安装。

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwang.git
cd pygrnwang
python -m pip install -e .
python -c "import pygrnwang; print(pygrnwang.__version__)"
```

如果更新前安装过 QSSP2027，请检查建库日志 `qssp2027.log` 是否包含 `QSSP2027 spectral revision 3`。Linux 和 macOS 下优先使用当前环境 `bin` 目录中的求解器，其次才使用包内的程序。环境中同时有 `java` 和 `javac` 时，程序通过 Java 调用 TauP 计算走时，否则使用 ObsPy。详见[安装指南](https://zhou-jiangcheng.github.io/pygrnwang/zh/installation.html)。

### 建立和读取第一个格林函数库

两个算例均以 10 km 为震源深度，一次计算多个接收深度，再读取 3 km 深处的波形。可查看[分步教程](https://zhou-jiangcheng.github.io/pygrnwang/zh/first-library.html)，或展开下方脚本。

<details>
<summary><strong>运行 QSEIS2027 应力算例和 QSSP2027 位移算例</strong></summary>

<!-- examples-start -->

## 准备共用模型

在空目录中运行以下代码一次。任选一个后端，将建库和读取代码分别保存为同一目录中的两个 Python 脚本，先建库，再读取。若已有参数相同的库，直接修改读取脚本中的 `root` 即可跳过模型准备和建库。

算例采用 AK135-FC 的波速和密度，衰减参数统一设为 `Qp=600` 和 `Qs=300`。为缩短运行时间，算例使用较短的时间窗和较粗的网格。解读波形前，请在目标频段内检验数值收敛性。

```python
from pathlib import Path
from pygrnwang.ak135fc import s as ak135

with Path("ak135-demo.nd").open("x", encoding="ascii") as model:
    for line in ak135.splitlines():
        q = " 600 300" if len(line.split()) > 1 else ""
        model.write(line + q + "\n")
```

两个算例均存储位移和应力。深度向下为正，深度和距离的单位均为 km。震源参数 `[1e15, 30, 45, 90]` 依次表示标量地震矩（N·m）、走向、倾角和滑动角（度）。从震源指向接收点的方位角从正北顺时针量取，本例为 37°。若输入矩张量，采用北、东、下坐标系，分量顺序为 `[Mnn, Mne, Mnd, Mee, Med, Mdd]`。

## QSEIS2027

### 建立分层半空间格林函数库

读取模型的前 24 条数值记录，最后一条定义下部半空间。一次计算 0、3、7 km 三个接收深度在 15、30、45 km 三个震中距处的格林函数，建库后检查文件中的数值。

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

### 读取并合成应力

目录 `10.00/3.00/0_0` 的前两级表示震源深度和接收深度，最后一级表示距离分组。组内索引从 0 开始，`start_count=1` 选中第二个距离，即 30 km。先查看基响应，再用 `read_syn` 根据震源机制合成波形并旋转坐标系。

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
assert stress.shape == (6, 64) and stress.dtype == np.float32
assert np.isfinite(stress).all()
print(stress.shape, stress.dtype, time_s[[0, -1]])
```

应力数组为 `(6, 64) float32`，单位为 Pa，行顺序为 `EE, EN, EU, NN, NU, UU`。采样率为 2 Hz，时间范围为 0 至 31.5 s。如需三分量位移，将 `read_syn` 的参数改为 `output_type="disp"`。

### QSEIS2027 的零震中距计算

仅当震源和接收点深度不同时，才可取 $r=0$。用 $d$ 表示计算模型中两者深度差的绝对值（米），启用地球展平时取展平后的深度。波数记为 $k$。差分阶数 $p_d$ 由 `slowness_int_algorithm` 指定，默认为 0。[数学推导](https://zhou-jiangcheng.github.io/pygrnwang/zh/qseis2027-derivation.html)的式（47）给出了轴上应变和应力的计算方法。

- 当 $p_d=0$ 时，几何因子为 $g(0)=1$。
- 当 $p_d>0$ 且 $d>0$ 时，几何因子为 $g(0)=d^{-2p_d}$。
- 两种情况下均有 $\lim_{r\to 0}\frac{J_1(kr)}{r}=\frac{k}{2}$。

若旧版求解器漏乘了 $g(0)$，且建库时 $p_d>0$，请在使用水平应变或应力前重算包含零震中距的距离分组。体积应变项已包含该因子，不能将整个应力张量统一乘以一个系数来修正。

## QSSP2027

### 建立球形地球格林函数库

使用完整地球模型，接收深度为 0、3、10、15 km，震中距为 300、600、900 km。QSSP2027 将频谱存入 `GreenSpec`，将时域记录存入 `GreenFunc`。仅当频谱计算所需的输入一致时，才可用 `cal_spec=False` 复用频谱。

**本例固定使用 60 和 800 两个球谐度参数，以缩短运行时间。** 如需自动估算慢度和球谐度，请将下方调用中的参数改为 `max_slowness=0`、`min_harmonic=0` 和 `max_harmonic=0`。此时默认以 `harmonic_tolerance=1e-4` 启用自适应截断。更改这些设置后需重算频谱。请在目标震中距和频段内分别检查位移和应力的收敛性。

接收点与点源同深度时，建议选取大于零的震中距。若震中距为零，接收点恰好落在点源奇点上，[建库和读库程序](https://zhou-jiangcheng.github.io/pygrnwang/zh/api.html)会保留该节点的截断值并发出警告。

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

### 读取并合成位移

读取接收深度 3 km、震中距 300 km 处的十条独立位移基响应。保持震源深度不变，修改 `focal_mechanism` 并再次调用 `read_syn`，即可合成另一种震源机制的位移波形。

```python
from pathlib import Path
import numpy as np
from pygrnwang.read_qssp2027 import seek_basis_qssp2027
from pygrnwang.read_syn import read_syn

root = Path("qssp-demo").resolve()
basis = seek_basis_qssp2027(
    str(root), event_depth=10, receiver_depth=3, dist=300, output_type="disp",
)
assert basis.shape == (10, 32)
print(basis.shape)

disp = read_syn(
    method="qssp2027", path_green=str(root),
    event_depth_km=10, receiver_depth_km=3, dist_km=300, az_deg=37,
    focal_mechanism=[1e15, 30, 45, 90], srate=0.25,
    output_type="disp", rotate=True,
)
time_s = -8 + np.arange(disp.shape[1]) * 4
assert disp.shape == (3, 32) and disp.dtype == np.float32
assert np.isfinite(disp).all()
print(disp.shape, disp.dtype, time_s[[0, -1]])
```

基响应数组的形状为 `(10, 32)`。合成位移为 `(3, 32) float32`，单位为 m，行顺序为东、北、上。采样率为 0.25 Hz，时间范围为 −8 至 116 s。如需六分量应力，将 `read_syn` 的参数改为 `output_type="stress"`。

<!-- examples-end -->

</details>

<details>
<summary><strong>存储、输出格式与旧库升级</strong></summary>

- 请将 `green_lib_info.json` 与各深度和距离目录一起保存。对比波形前，核对[分量、单位和时间约定](https://zhou-jiangcheng.github.io/pygrnwang/zh/conventions.html)。
- 如需[文本输出](https://zhou-jiangcheng.github.io/pygrnwang/zh/api.html)，设置 `convert_pd2bin=False`。如需同时保留两种格式，设置 `convert_pd2bin=True, remove_pd=False`。独立运行时默认输出文本，加 `--binary` 可输出二进制。
- QSSP2027 默认使用 `basis_mode="spgrn"`，对每种平动量存储 10 条记录、对称张量 20 条、旋转量 8 条、重力仪响应 4 条。如需完整基响应，设置 `basis_mode="full"`。
- QSEIS2027 旧版仅保留 4 位有效数字的波形需要重算才能提高精度。QSSP2027 在线性密度层重力积分修正前生成的频谱，请用 `cal_spec=True` 重算。

</details>

### QSSP2027 的零震中距计算与自适应求和

震源与接收点深度不同时，`spgrn` 和 `full` 两种模式均支持 `dist_km=0`。在固定的东、北、上坐标系中，改变零距的方位角，合成波形应在舍入精度内保持一致。理想点源和接收点完全重合时存在物理奇异性。

计算全波场时，QSSP2027 逐频率比较两个截断阶数下的谱，根据估计的截断误差选择差分阶数（0、1 或 2）。若点源的 Kummer 参考谱通过高阶留出检验，程序将解析求和参考项，并对残差做差分求和。两种存储模式采用同一算法，参考子午线剖面跨过 90° 时沿线方向保持连续。请查看日志中的 `Kummer fits` 和实际计算的球谐阶数。

同深度、非零震中距时，求解器通过 Abel 极限计算拟合的参考项。若网格还包含与点源重合的节点，程序会单独处理该节点。

升级至 `spectral_revision=3` 后，请重新预处理。自动估算或自适应截断时，设置 `cal_spec=True` 重算频谱。固定截断且容差为零时，请重新合成与点源同深度的波形，以及零震中距修正和自适应求和更新前的波形。仅当径向谱兼容时，才可设置 `cal_spec=False, check_finished=False` 复用频谱。数值方法见[数学推导第 7、9–10 节](https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027-derivation.html)，旧库迁移见[手册第 18 节](https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027.html)。

## 许可证

请参阅 [Python 包的许可证](LICENSE)以及随 [QSEIS2027](fortran_src_codes/qseis2027_src/LICENSE) 和 [QSSP2027](fortran_src_codes/qssp2027_src/LICENSE) 提供的许可证。

## 联系与反馈

可通过 [GitHub Issues](https://github.com/Zhou-Jiangcheng/pygrnwang/issues) 报告问题或提出建议。若涉及数值结果，请附上软件版本、求解器、地球模型、输入参数和可复现问题的最小示例。

## 引用

请按实际使用的计算方法引用相应文献，并记录软件版本。走时计算等相关文献见[引用说明](https://zhou-jiangcheng.github.io/pygrnwang/zh/references.html)。

### QSEIS2027 参考文献

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733). *Bulletin of the Seismological Society of America*, 89(3), 733–741.
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.

### QSSP2027 参考文献

- Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). *Geophysical Journal International*, 210(3), 1739–1764.

### QSEIS / QSSP

- Wang, R., & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). *Geophysical Journal International*, 170(1), 239–248.

### EDGRN / EDCMP

数学推导见 [EDGRN](https://zhou-jiangcheng.github.io/pygrnwang/zh/edgrn-derivation.html) 和 [EDCMP](https://zhou-jiangcheng.github.io/pygrnwang/zh/edcmp-derivation.html)。

- Wang, R., Lorenzo-Martín, F., & Roth, F. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004%2802%2900111-5). *Computers & Geosciences*, 29(2), 195–207.
