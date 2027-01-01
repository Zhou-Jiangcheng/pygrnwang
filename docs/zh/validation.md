# 怎样验证计算结果

## 检查区域波形算例

动态计算推荐使用分层半空间的 [QSEIS2027](qseis2027.md) 或球形地球的 [QSSP2027](qssp2027.md)。运行[区域算例](quickstart.md)后，先核对各自的 `summary.json` 和台站坐标，再检查振幅。

| 物理量 | 保存的数组形状 | 单位 | 分量顺序 |
| --- | --- | --- | --- |
| 位移 | (3, 3, 256) | m | E、N、U |
| 应变 | (3, 6, 256) | 无量纲 | EE、EN、EU、NN、NU、UU |
| 应力 | (3, 6, 256) | Pa | EE、EN、EU、NN、NU、UU |

下载{download}`波形数组 <../_static/comparisons/2027/waves.npz>`，在同一目录下运行以下代码，可复算[对比表](backend-comparison.md)的 600 km 一列。波形以 float32 存储，求和时转为双精度。

```python
import numpy as np

with np.load("waves.npz") as data:
    assert data["distance_km"][1] == 600
    np.testing.assert_array_equal(data["time_s"], np.arange(256) * 2)
    for kind in ("disp", "strain", "stress"):
        a = data["qseis2027_" + kind][1].astype(float)
        b = data["qssp2027_" + kind][1].astype(float)
        assert np.isfinite(a).all() and np.isfinite(b).all()
        difference = 100 * np.linalg.norm(a - b) / np.linalg.norm(b)
        print(kind, f"{difference:.4f}%")
```

600 km 处位移、应变和应力的相对差异依次为 11.8885%、8.2508% 和 7.5627%。检查同一后端的复算结果时，应采用相同模型与时间窗。两种地球模型之间的差异不能用作单个程序回归测试的误差容限。

## 检查新模型

1. 核对采样间隔、发震时刻、时间归算、距离单位、张量分量顺序与正负号，只比较双方都有效的时间段。
2. 先选一个震源和几个恰好落在库网格上的台站，排查缺失记录和非有限值。积分参数收敛后，核对同时计算多个深度和逐深度计算的结果。
3. 增大 QSEIS2027 的波数采样倍率，或减小 QSSP2027 的球谐截断容差，分别检查各物理量的到时、峰值和全时窗波形是否稳定。

## 检查静态形变

验证 [EDSTAT2027](edstat2027.md) 时，逐项对照九个单位矩张量和单力分量与均匀半空间解，另行对比原生结果与二进制读库结果。验证[动态面源](finite-fault.md)时，先使用完全相同的子源坐标、机制、破裂时刻和时间函数独立叠加，再细分断层估计空间积分误差。

静态计算推荐使用 [EDGRN/EDCMP](edgrn-edcmp.md)。静态示例的位移数组形状为 (3, 3)，没有时间轴。核对断层面积、滑动量、插值表覆盖范围和断层参考点，选择远离奇异边缘的位置检验表格间距和子断层尺寸的影响。

### 分层静态模型的两项检验

安装 gfortran 和 Python 依赖后，在源码根目录执行下列命令。测试会在临时目录中编译两个后端，并启用浮点异常捕获。

```console
python -m unittest discover -s tests -p test_edcmp_layered.py -v
```

**拆分均匀层。** 取 $V_P=6000$ m/s、$V_S=3464$ m/s、密度 2700 kg/m³，接收深度 1 km，震源深度 6.0、6.1、6.2 km。距离范围为 0–10 km，间隔为 100 m，波数采样倍率为 16。在 3500、3501、7500 和 7501 m 处插入界面，界面两侧材料参数完全相同。两个 1 m 的传播步长可分别检验向下和向上传播。将走滑、倾滑和 CLVD 三张表与未拆层结果逐列比较。测试要求非零列的相对范数差不超过 $10^{-5}$，参考值全为零的列仍应全为零。

**检验轴线倾斜。** 在相同介质中，将点源放在地表接收点正下方 6 km 处。取单位位错体积、水平断层、走向 0°，滑动角为 0° 和 90° 时，倾斜分别指向北和西。[未平滑的解析解](edcmp-derivation.md) 给出的倾斜幅值为 $2.21049\times10^{-12}$ rad，采用上述网格时计算值约为 $2.20537\times10^{-12}$ rad。两者的差异来自高斯平滑和有限波数积分。对于地下接收点，还应利用插值后的剪应变和竖直位移径向导数核对两个水平分量。
