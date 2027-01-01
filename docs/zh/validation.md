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

静态计算推荐使用 [EDGRN/EDCMP](edgrn-edcmp.md)。静态示例的位移数组形状为 (3, 3)，没有时间轴。核对断层面积、滑动量、插值表覆盖范围和断层参考点，选择远离奇异边缘的位置检验表格间距和子断层尺寸的影响。
