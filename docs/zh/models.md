# 准备地球模型

一次建库可能同时用到传播模型、材料参数表和走时模型。三者应描述相同的介质。给预处理器指定 `path_nd` 后，仍要检查读取函数的 `model_name` 和已有走时表是否与它一致。

## EDSTAT2027 静态模型

FULL 和 SHEAR 模式通过 `run_edstat2027(model=...)` 传入数组，每行依次为**深度（m）、P 波与 S 波速度（m/s）、密度（kg/m³）**。模型从地表开始，共 2–1000 行，深度不递减，波速与密度均须为正。在材料间断处重复同一深度，最后一种材料向下延伸至无穷远。

{ref}`静态示例 <quick-edstat>`使用两种材料。若从动态模型转换，先选定固体剖面，将前四个数值列分别乘以 1000，去掉衰减参数列。OKADA 模式仅传入两个拉梅常数（Pa）。静态计算无需走时模型。

## QSEIS2027 与 QSSP2027 动态模型

| 用途 | 输入 | 说明 |
| --- | --- | --- |
| 动态格林函数建库 | 六列 `.nd`，传给 `path_nd` | 深度、P 波速度、S 波速度、密度、Qp、Qs |
| 查询材料参数 | 四列 `noQ.nd` 或内置 `ak135fc` | `read_material_nd` 返回深度、两种波速和密度 |
| 计算走时 | 四列 `.nd` 或 TauP 内置模型名，例如 `ak135` | Java 可直接读取 `.nd`，ObsPy 还会生成同目录的 `.npz` |

`ak135` 是 TauP 的内置名称。查询材料时可用的内置名称是 `ak135fc`。如果要确保使用自定义模型，请显式传入预处理生成的四列 `noQ.nd`。

## 六列传播模型的写法

每个数值行按深度（km）、$v_p$（km/s）、$v_s$（km/s）、密度（g/cm³）、$Q_p$ 和 $Q_s$（无量纲）的顺序排列，用空格或制表符分隔。以下为教程模型的浅部片段。

```text
0.0   5.8   3.46  2.6    600.0  300.0
20.0  5.8   3.46  2.6    600.0  300.0
20.0  6.5   3.85  2.9    600.0  300.0
35.0  6.5   3.85  2.9    600.0  300.0
mantle
35.0  8.04  4.48  3.502  600.0  300.0
```

深度从浅到深排列。20 km 出现两次，第一行是界面上侧的材料，第二行是界面下侧的材料。保留这两行及其顺序。TauP 使用的 `mantle`、`outer-core`、`inner-core` 等界面标记各占一行。转换程序按字段数区分数值行和单词标签，请勿添加表头、行尾注释或其他列。

[快速入门](quickstart.md)使用包内 AK135-FC 的弹性波速和密度，另加固定的 `Qp=600`、`Qs=300`，无需下载模型。固定 Q 值是教程设置，与原始 AK135-F 的衰减参数不同。

## 检查模型范围与数值行数

- QSEIS2027 使用分层半空间，可选地球展平变换。QSEIS2027 示例取前 24 个数值行，末行深度为 809.5 km。
- QSSP2027 采用径向分层的球形地球。入门示例保留完整地球模型。只含浅部地壳的片段不能直接代替全球模型。
- `earth_model_layer_num` 按**数值行数**计数。它包括界面两侧重复深度的行，跳过单词标签。使用文件的全部数值行时保留 `None`。截取模型后，核对 QSEIS2027 的 `grn.inp` 或 QSSP2027 的 `qssp2027_model.dat` 中声明的行数、实际行数和底界深度。走时模型 `noQ.nd` 保留完整深度范围。

在启动求解器之前，把 `path_nd` 和 `path_green` 解析为绝对路径。有些底层调用会改变工作目录，相对路径可能在第二个任务开始时失效。

按[快速入门](quickstart.md)准备 `ak135-demo.nd` 后，在同一目录中运行以下代码，检查传给 QSEIS2027 或 QSSP2027 的六列模型和深度顺序。

```python
from pathlib import Path

import numpy as np
from pygrnwz.utils import read_nd

path_nd = str(Path("ak135-demo.nd").resolve())
model = read_nd(path_nd, with_Q=True)
if not len(model) or not np.isfinite(model).all():
    raise ValueError("Empty model or non-finite material values")
if np.any(np.diff(model[:, 0]) < 0):
    raise ValueError("Depths must be nondecreasing")
print(model.shape, model[0], model[-1])
```

`read_nd` 默认要求每个数值行有四列，返回形状为 `(N, 4)` 的数组。对六列文件使用 `with_Q=True`，返回 `(N, 6)`。这个开关描述文件的实际格式，不会删除 Q 列。预处理时从六列输入生成四列 `noQ.nd`，已有四列文件无需再次转换。

## 查询材料参数和弹性模量

`read_material_nd(model_name, depth)` 返回 `[深度, vp, vs, 密度]`。它选取深度大于或等于查询深度的第一行，不做线性插值。查询点深于模型底界时返回最后一行。恰好位于有重复深度的界面时，会选中第一行。若需要界面下侧的参数，应明确检查相邻行并据此选取。

在上述模型单位下，固体介质的剪切模量和第一拉梅参数可按下式换算为 Pa。

$$
\mu=\rho v_s^2\,10^9,\qquad
\lambda=\rho(v_p^2-2v_s^2)\,10^9 .
$$

```python
from pathlib import Path

from pygrnwz.utils import read_material_nd

model_name = str(Path("qseis-demo/noQ.nd").resolve())
depth_row, vp, vs, rho = read_material_nd(model_name, depth=10.0)
mu = rho * vs**2 * 1e9
lam = rho * (vp**2 - 2 * vs**2) * 1e9
print(depth_row, mu, lam)
```

这段代码使用[快速入门](quickstart.md)生成的四列模型。由面积和滑动量计算地震矩时需要**震源层**剪切模量。$v_s=0$ 表示流体，剪切位错应置于固体层。由局部应变求应力时应使用**接收层**的材料参数。

## 更新走时模型与建库前检查

先在主进程中对四列 `.nd` 调用 `taup_create_npz_file`，再启动工作进程。用其返回值作为走时模型路径，ObsPy 模式需要模型目录可写。传播模型变更后应更新 `noQ.nd`，重新准备走时模型并重算 P、S 走时表。已有输出文件无法证明使用的是当前模型。详见 [TauP 走时](taup.md)和[续算](parallel.md)。

扩大网格前，先按下列顺序检查。

1. 按[快速入门](quickstart.md)建库，记录网格与计算参数。
2. 换用自定义模型和新的输出目录，核对生成的输入文件。
3. 选择实际使用的深度和距离，检查需要的震相是否有有限走时。
4. 先计算一组震源与接收深度，检查结果形状、单位及已知到时或极限情况，再扩大计算范围。
