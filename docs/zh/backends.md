# 选择计算后端

分层弹性半空间的静态形变计算推荐使用 [EDGRN 与 EDCMP](edgrn-edcmp.md)。计算动态波形时，分层半空间推荐使用 [QSEIS2027](qseis2027.md)，球形地球推荐使用 [QSSP2027](qssp2027.md)。两个动态后端均支持多接收深度。

| 后端 | 模型与适用场景 | 主要读取结果 |
| --- | --- | --- |
| [QSEIS2027](qseis2027.md) **推荐** | 分层半空间，多接收深度共享传播，支持分组 | 位移、速度、加速度、应变、应力、旋转和体积应变 |
| [QSSP2027](qssp2027.md) **推荐** | 球对称分层地球，多接收深度，默认采用 SPGRN 基响应 | 位移、速度、加速度、应变、应力、旋转与重力 |
| [EDSTAT2027](edstat2027.md) **推荐** | 分层弹性半空间，静态位错、全矩张量和单力 | 位移、应变、应力和倾斜 |
| [EDGRN 与 EDCMP](edgrn-edcmp.md) **推荐** | 分层弹性半空间，静态位错 | 位移、应变、应力和倾斜 |
| [QSEIS2025](qseis2025.md) **不推荐** | 分层半空间，动力学波形 | 位移、速度、加速度、应变与应力及其变化率、旋转及其变化率、体积应变 |
| [QSEIS06](qseis06.md)（已弃用） **不推荐** | 分层半空间，复现旧版计算 | 位移、速度和加速度，空间导数另有专用建库流程 |
| [SPGRN2020](spgrn2020.md) **不推荐** | 径向分层球形地球，按直达 P 波到时设定各道时间窗 | 位移、速度、加速度和原生 P、S 到时信息 |
| [SPGRN2012](spgrn2012.md)（已弃用） **不推荐** | 径向分层球形地球，按约化速度和距离设定时间窗 | 位移、速度、加速度 |
| [QSSP2020](qssp2020.md) **不推荐** | 径向分层球形地球，可启用自引力 | 三分量波形、应变与应力、旋转、各类变化率和重力响应 |

QSSP2027 新库默认采用 `basis_mode="spgrn"`，保留 QSSP 的目录、时间窗和全部 11 类物理量。五个旧动态后端仍可用于复现已有结果。
更换动态后端时需重新建库，逐项核对模型、采样、震源时间函数和记录起点。

## 运行示例

按照[安装指南](installation.md)准备环境并安装 Matplotlib。在仓库根目录运行以下命令。

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
python examples/edgrn_edcmp.py
```

[区域波形算例](quickstart.md)采用 10 km 震源深度和 3 km 接收深度，可在 300、600 和 900 km 处[对比两种模型的位移、应变和应力](backend-comparison.md)。多接收深度的具体操作见[建立和读取格林函数库](first-library.md)。

[静态算例](edgrn-edcmp.md)计算 10 km 深的震源在地表产生的位移。它使用单独的断层几何和空间采样参数。

各求解器默认写入 `examples/output/<后端名>/`。可用 `--output-dir PATH` 指定目录。仅在输入相同时使用 `--reuse` 复用已有库。

```{toctree}
:maxdepth: 1
:caption: 旧库迁移

qseis2025
qseis2025-multidepth
qseis06
spgrn2012
spgrn2020
qssp2020
```
