# 准备地球模型

一次建库可能同时用到传播模型、材料参数表和走时模型。三者应描述相同的介质。给预处理器指定 `path_nd` 后，仍要检查读取函数的 `model_name` 和已有走时表是否与它一致。

## 根据用途选择文件

| 用途 | 输入 | 说明 |
| --- | --- | --- |
| 格林函数建库 | 六列 `.nd`，传给 `path_nd` | 深度、P 波速度、S 波速度、密度、Qp、Qs |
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

教程直接使用包内 AK135 的弹性波速和密度，另加固定的 `Qp=600`、`Qs=300`，无需下载模型。固定 Q 值是教程设置，与原始 AK135-F 的衰减参数不同。EDGRN 会自行转换为国际单位制，不需要预先把深度、速度和密度改为 m、m/s 和 kg/m³。

## 检查模型范围与数值行数

- QSEIS 使用分层半空间，可选地球展平变换。QSEIS 和 EDGRN 教程取前 24 个数值行，末行深度为 809.5 km。
- SPGRN 和 QSSP 采用径向分层的球形地球。相应教程保留完整地球模型。只含浅部地壳的片段不能直接代替全球模型。
- `earth_model_layer_num` 按**数值行数**计数。它包括界面两侧重复深度的行，跳过单词标签。使用文件的全部数值行时保留 `None`。如果截取模型，要核对生成的 `grn.inp` 或 `spec.inp` 中声明的行数、实际行数和底界深度。不要据此假定 `noQ.nd` 也被截短。

在启动求解器之前，把 `path_nd` 和 `path_green` 解析为绝对路径。有些底层调用会改变工作目录，相对路径可能在第二个任务开始时失效。

以下代码检查[快速入门](quickstart.md)区域示例生成的模型。若使用其他输出目录，修改 `root` 即可。

```python
from pathlib import Path

import numpy as np
from pygrnwang.utils import read_nd

root = Path("examples/output/qseis2025-regional").resolve()
path_nd = str(root / "ak135_tutorial.nd")
path_green = str(root / "library")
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

from pygrnwang.utils import read_material_nd

model_name = str(Path("examples/output/edgrn_edcmp/library/noQ.nd").resolve())
depth_row, vp, vs, rho = read_material_nd(model_name, depth=10.0)
mu = rho * vs**2 * 1e9
lam = rho * (vp**2 - 2 * vs**2) * 1e9
print(depth_row, mu, lam)
```

这段代码使用[静态形变示例](edgrn-edcmp.md)的模型。EDCMP 按地震矩归一化时需要**震源层**剪切模量。$v_s=0$ 表示流体，此时不能除以 $\mu$，应检查震源是否位于合适的固体层。由局部应变求应力时应使用**接收层**的材料参数。

## 更新走时模型与建库前检查

先在主进程中对四列 `.nd` 调用 `taup_create_npz_file`，再启动工作进程。用其返回值作为走时模型路径，ObsPy 模式需要模型目录可写。传播模型变更后应更新 `noQ.nd`，重新准备走时模型并重算 P、S 走时表。已有输出文件无法证明使用的是当前模型。详见 [TauP 走时](taup.md)和[续算](parallel.md)。

扩大网格前，先按下列顺序检查。

1. 运行原始后端示例并保留摘要，作为安装与流程的基准。
2. 换用自定义模型和新的输出目录，核对生成的输入文件。
3. 选择实际使用的深度和距离，检查需要的震相是否有有限走时。
4. 先计算一组震源与接收深度，检查结果形状、单位及已知到时或极限情况，再扩大计算范围。

## 教程如何生成模型

各示例共用以下函数设置路径、写入模型并记录计算条件。复用已有示例时，函数会核对模型文件内容。

```{literalinclude} ../../examples/common.py
:language: python
:start-at: def prepare(
:end-before: def require_library_settings(
:linenos:
```
