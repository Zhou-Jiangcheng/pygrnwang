# 建立和读取格林函数库

先按[安装指南](installation.md)安装 pygrnwz。以下两个算例均可单独运行。

静态位移、应力和倾斜的建库与读取见 [EDSTAT2027 示例](edstat2027.md)。

## 准备共用模型

在空目录中运行以下代码一次。任选一个后端，将建库和读取代码分别保存为同一目录中的两个 Python 脚本，先建库，再读取。若已有参数相同的库，直接修改读取脚本中的 `root` 即可跳过模型准备和建库。

算例采用 AK135-FC 的波速和密度，衰减参数统一设为 `Qp=600` 和 `Qs=300`。为缩短运行时间，算例使用较短的时间窗和较粗的网格。解读波形前，请在目标频段内检验数值收敛性。

```python
from pathlib import Path
from pygrnwz.ak135fc import s as ak135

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
from pygrnwz.create_qseis2027_bulk import (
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
from pygrnwz.read_qseis2027 import read_time_series_qseis2027_bin
from pygrnwz.read_syn import read_syn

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

仅当震源和接收点深度不同时，才可取 $r=0$。用 $d$ 表示计算模型中两者深度差的绝对值（米），启用地球展平时取展平后的深度。波数记为 $k$。差分阶数 $p_d$ 由 `slowness_int_algorithm` 指定，默认为 0。[数学推导](qseis2027-derivation.md)的式（47）给出了轴上应变和应力的计算方法。

- 当 $p_d=0$ 时，几何因子为 $g(0)=1$。
- 当 $p_d>0$ 且 $d>0$ 时，几何因子为 $g(0)=d^{-2p_d}$。
- 两种情况下均有 $\lim_{r\to 0}\frac{J_1(kr)}{r}=\frac{k}{2}$。

若旧版求解器漏乘了 $g(0)$，且建库时 $p_d>0$，请在使用水平应变或应力前重算包含零震中距的距离分组。体积应变项已包含该因子，不能将整个应力张量统一乘以一个系数来修正。

## QSSP2027

### 建立球形地球格林函数库

使用完整地球模型，接收深度为 0、3、10、15 km，震中距为 300、600、900 km。QSSP2027 将频谱存入 `GreenSpec`，将时域记录存入 `GreenFunc`。仅当频谱计算所需的输入一致时，才可用 `cal_spec=False` 复用频谱。

**本例固定使用 60 和 800 两个球谐度参数，以缩短运行时间。** 如需自动估算慢度和球谐度，请将下方调用中的参数改为 `max_slowness=0`、`min_harmonic=0` 和 `max_harmonic=0`。此时默认以 `harmonic_tolerance=1e-4` 启用自适应截断。更改这些设置后需重算频谱。请在目标震中距和频段内分别检查位移和应力的收敛性。

接收点与点源同深度时，建议选取大于零的震中距。若震中距为零，接收点恰好落在点源奇点上，[建库和读库程序](qssp2027.md)会保留该节点的截断值并发出警告。

```python
from pathlib import Path
from pygrnwz.create_qssp2027_bulk import (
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
from pygrnwz.read_qssp2027 import seek_basis_qssp2027
from pygrnwz.read_syn import read_syn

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

## 进一步阅读

参阅 [QSEIS2027](qseis2027.md) 和 [QSSP2027](qssp2027.md) 手册了解数值参数与其他物理量。使用自己的震源时，请核对[分量顺序与时间约定](conventions.md)和[读库参数](reading.md)。
