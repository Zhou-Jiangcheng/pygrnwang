# 静态与动态格林函数快速入门

按[安装指南](installation.md)安装 pygrnwz 后，任选一项计算。将建库和读取代码分别保存为 Python 脚本，在同一空目录中先建库、再读取。若只修改震源机制，且源和接收点仍在库的范围内，只需重新运行读取脚本。

| 计算示例 | 库目录 | 读取结果 |
| --- | --- | --- |
| [EDSTAT2027](#quick-edstat) | `edstat-example/` | 三个地表接收点的静态应力 |
| [QSEIS2027](#quick-qseis) | `qseis-demo/` | 震中距 30 km 处的六分量应力时程 |
| [QSSP2027](#quick-qssp) | `qssp-demo/` | 震中距 300 km 处的三分量位移时程 |

两个动态示例共用一份[速度模型](#quick-model)，各自采用不同的网格和时间窗。如需在同一组台站比较相同震源时间函数下的波形，请运行[区域算例](#quick-regional)。

(quick-edstat)=
## EDSTAT2027 静态形变

### 建立 FULL 模式的六张表

每行模型参数依次为深度（m）、P 波和 S 波速度（m/s）、密度（kg/m³）。深度 4000 m 处的两行分别给出界面上、下两侧的材料参数。网格参数依次为节点数、最小值和最大值。此库的接收点位于地表，震源深度为 5900–6300 m，水平距离为 0–10000 m。

```python
from pathlib import Path
from pygrnwz.edstat2027 import run_edstat2027

root = Path("edstat-example")
root.mkdir()
model = [
    (0,     5200, 3000, 2500),
    (4000,  5200, 3000, 2500),
    (4000,  6000, 3464, 2700),
    (12000, 6000, 3464, 2700),
]
run_edstat2027(
    root, basis="full", model=model, receiver_depth_m=0,
    distances_m=(101, 0, 10000), source_depths_m=(5, 5900, 6300),
)
assert (root / "edstat2027.json").is_file()
```

同时省略震源和接收点参数时，程序只建库。请将 `edstat2027.json` 和六个 `.npy` 文件保存在一起。计算其他接收深度时，在新目录中另建一个库。

### 读取并叠加矩张量源和单力源

`seek_edstat2027` 直接读表。震源位置按北、东、下（NED）给出，接收点只需北、东两个坐标，单位均为 m。矩张量按 `NN, NE, ND, EE, ED, DD` 排列，单位为 N·m。单力按 NED 排列，单位为 N。

```python
import numpy as np
from pygrnwz.edstat2027 import seek_edstat2027

sources = [
    {"position_m": (0, 0, 6000),
     "moment_tensor_nm": (1e15, -4e15, -3e15, 2e15, 5e15, 1e15)},
    {"position_m": (0, 0, 6100), "force_n": (-1e11, 3e11, -1e11)},
]
receivers = [(0, 0), (3000, 4000), (0, 10000)]
fields = seek_edstat2027("edstat-example", sources, receivers)
stress = fields["stress"]
assert stress.shape == (3, 6) and stress.dtype == np.float32
assert np.isfinite(stress).all()
print(stress[1])
```

第二行是水平距离 5 km 处的应力，单位为 Pa。请注意应力的**输出顺序**为 `NN, EE, DD, NE, ED, DN`。每行对应一个接收点，没有时间轴。结果字典还包括位移 `disp`（m）、应变 `strain`（无量纲）和倾斜 `tilt`（rad）。独立运行方法见 [EDSTAT2027](edstat2027.md)。

5 km 台站的 `stress[1]` 约为 `[-770, -3445, 0, 884, 0, 0]` Pa。自由表面上的竖直正应力与两个竖直剪应力均为零。

(quick-model)=
## 准备两个动态后端共用的模型

在动态建库前，在工作目录中运行以下代码**一次**，生成 `ak135-demo.nd`。算例采用包内 AK135-FC 的波速和密度，衰减参数固定为 `Qp=600` 和 `Qs=300`。短时间窗和粗网格适合熟悉流程。解读振幅前，请先在目标频段内检查收敛性。

```python
from pathlib import Path
from pygrnwz.ak135fc import s as ak135

with Path("ak135-demo.nd").open("x", encoding="ascii") as model:
    for line in ak135.splitlines():
        q = " 600 300" if len(line.split()) > 1 else ""
        model.write(line + q + "\n")
```

两个动态库都保存震源深度为 10 km 的位移和应力响应。距离和深度用 **km**，深度向下为正。`read_syn` 中的 `[1e15, 30, 45, 90]` 依次表示标量地震矩（N·m）、走向、倾角和滑动角（度）。`az_deg=37` 表示从震源指向接收点的方位角为北偏东 37°。若输入六分量矩张量，顺序与 EDSTAT2027 的 NED 输入一致。

(quick-qseis)=
## QSEIS2027 分层半空间

### 一次计算三个接收深度

采用[共用模型](#quick-model)的前 24 条数值记录，最后一条定义下部半空间。`multi` 模式一次计算 0、3、7 km 三个接收深度在 15、30、45 km 三个震中距处的格林函数。建库后检查文件中是否存在无效值。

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

按上述参数计算，北向正应力的绝对峰值 `np.max(np.abs(stress[3]))` 约为 123 Pa。[QSEIS2027 使用指南](qseis2027.md)进一步演示六个接收深度与两个距离组的计算。

计算零震中距时，接收深度必须与震源深度不同。这种情况下的应变与应力见{ref}`轴线极限 <qseis-axis>`。

(quick-qssp)=
## QSSP2027 球形地球

### 计算频谱与时域波形

使用完整的[共用模型](#quick-model)，接收深度为 0、3、10、15 km，震中距为 300、600、900 km。这里将球谐度参数固定为 60 和 800，以控制计算量。`GreenSpec` 保存频谱，`GreenFunc` 保存波形。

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

如需[自动估算球谐度](qssp2027.md)，设置 `max_slowness=0`、`min_harmonic=0`、`max_harmonic=0`，此时默认容差为 `harmonic_tolerance=1e-4`。更改后需重算频谱。仅当频谱输入参数一致时，才可用 `cal_spec=False` 复用频谱。接收点与点源同深度时，请使用正震中距以避开点源奇点。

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

东向位移的绝对峰值 `np.max(np.abs(disp[0]))` 约为 $6.14\times10^{-8}$ m。[QSSP2027 使用指南](qssp2027.md)演示如何复用该库合成应力、查询缓存的基响应。

(quick-regional)=
## 在相同台站比较区域波形

[区域算例脚本](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/examples)另建两个库，震中距均为 300、600、900 km，震源深度为 10 km，接收深度为 3 km，方位角为 30°。两个脚本统一采用持续 32 s 的矩率脉冲，保存位移、应变和应力。QSEIS2027 展平上部地球模型，QSSP2027 使用完整球形地球并自动估算球谐度。

按[安装指南](installation.md)安装 Matplotlib 后，在源码仓库根目录执行以下命令。请为球形模型的频谱预留数 GB 磁盘空间。前两个脚本可单独运行，第三个脚本需要前两个脚本的输出。

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

两个求解器分别在 `examples/output/<后端名>/library/` 下建库，上一级目录保存 `summary.json` 和各物理量对应的 PNG 图及 NPZ 数组。以下代码提取 600 km 台站东向正应力的绝对值最大时刻，并保留应力的正负号。

```python
import numpy as np

for name in ("qseis2027", "qssp2027"):
    with np.load(f"examples/output/{name}/stress.npz") as data:
        assert data["distance_km"][1] == 600
        assert data["components"][0] == "EE"
        t, stress = data["time_s"][1], data["values"][1, 0]
        i = np.argmax(np.abs(stress))
        print(name, t[i], stress[i], data["unit"].item())
```

导出的时程覆盖发震后 0–510 s，采样间隔为 2 s。`examples/output/backend-comparison/` 中的叠图解读见[波形对比](backend-comparison.md)。用原库重新合成时，在相应的建库命令后加 `--reuse`。更改建库参数时，用 `--output-dir` 指定新目录。

## 进一步阅读

修改震源前请核对[单位和分量顺序](conventions.md)。插值和时间对齐见[读库指南](reading.md)。也可使用上述静态库或区域算例库进行[有限断层合成](finite-fault.md)。
