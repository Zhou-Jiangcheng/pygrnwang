# EDSTAT2027 · 静态形变

一个程序读取一份配置，在水平分层、各向同性弹性半空间中计算位移、应变、应力和倾斜。EDSTAT2027 合并了 [Wang、Lorenzo-Martín 和 Roth（2003）](https://doi.org/10.1016/S0098-3004%2802%2900111-5) 的 EDGRN 传播计算和 EDCMP 震源叠加，支持含体积变化的**全对称矩张量**和独立的三分量集中力。

{ref}`快速入门 <quick-edstat>` · [Python 建库与读取](#edstat-python) · [独立运行 Fortran](#edstat-fortran) · [数学推导](edstat2027-derivation.md) · [有限断层](finite-fault.md)

```{toctree}
:hidden:
:maxdepth: 2

数学推导 <edstat2027-derivation>
```

## 选择计算方式

| 文件首行 | 计算内容 |
| --- | --- |
| `EDSTAT2027 RUN FULL` | 建立六张单位响应表，叠加任意数量的 MT、FORCE 和 BOTH 点源。 |
| `EDSTAT2027 RUN SHEAR` | 建立三张单位位错体积响应表，计算剪切点源、线源和矩形断层。 |
| `EDSTAT2027 RUN OKADA` | 直接用均匀半空间解析解计算位错，无需建表。 |

FULL 和 SHEAR 可以把 RUN 改为 BUILD，输入写到速度模型为止。改为 SYNTH 时保留表目录，跳过网格和模型，直接写接收点布局。复用时应保持目录和基元类型一致。一次计算对应一个接收深度。不同库及并发任务应使用独立工作目录。相对路径以运行目录为准，目录需预先建立。同名输出会被覆盖。

(edstat-python)=
## 用 Python 建库与读取

安装带有 EDSTAT2027 可执行文件的版本后即可运行下例。仅建库时省略震源和接收点。调用 Fortran 复用文本表时省略模型和网格参数。直接读取内存映射的二进制库时，调用 `seek_edstat2027`，传入同样的震源和接收点，无需启动 Fortran。

Python 在 FULL 建库后保留 `edgrn.mss`、`edgrn.mds`、`edgrn.mcl`、`edgrn.iso`、`edgrn.fz`、`edgrn.fx` 六张表供独立程序复用。每张表另存为按震源深度、水平距离和物理量排列的 float32 NumPy 数组，共用 `edstat2027.json` 表头。读取器用双精度累加，返回 float32。

**重建静态库。** 更新或重新编译 EDSTAT2027，给 `run_edstat2027` 传入原模型、距离网格、源深网格和接收深度，在新目录建库。打包前程序检查六张 FULL 文本表的 `# EDSTAT2027 quadrature 2` 标记，在 `edstat2027.json` 写入 `"quadrature_revision": 2`。直接读取未确认积分版本的旧库时会发出警告。

**检查远场。** 固定网格，分别设置 `sampling_rate=12` 和 `sampling_rate=16`（Python 接口默认 16）。比较带符号的 $r^3\sigma$（矩张量）和 $r^2\sigma$（单力），再单独加密网格。增大采样系数无法可靠修复旧查表算法的尖峰。参见[远场误差与积分公式](edstat2027-derivation.md)。

下面的示例先比较直接计算与查表结果，再复用同一个库合成有限断层的应力。

```{literalinclude} ../../examples/edstat2027.py
:language: python
```

(edstat-fortran)=
## 独立运行 Fortran 程序

将下方示例保存为 `edstat2027.inp` 后运行 `edstat2027 edstat2027.inp`，也可通过标准输入提供文件名。FULL 模式的配置顺序如下。

1. 首行后写带引号并以斜杠结尾的格林函数目录。RUN 或 BUILD 依次写接收深度、水平距离网格、震源深度网格。每行网格给出点数、下限和上限。然后写波数采样参数、模型行数。模型每行按国际单位制给出编号、深度、纵波速度、横波速度和密度。同一界面用两行相同深度表示两侧参数，最后一层向下延伸至无穷远。
2. RUN 或 SYNTH 接着指定接收点布局。布局 0 写站数及括号内的北、东坐标对。布局 1 写站数和线段两端坐标。布局 2 分北、东两行写点数、下限和上限。之后写输出目录、四个 0 或 1 开关、四个文件名，顺序为位移、应变、应力、倾斜。
3. 写 `POINTS n` 及每个点源的数据。`MT` 后先给北、东、下三坐标，单位为米，再给 NN、NE、ND、EE、ED、DD 六个矩张量分量，单位为 N m。`FORCE` 后给相同的三坐标，再给北、东、下三个力分量，单位为 N。`BOTH` 只写一次位置，再依次给六个矩分量和三个力分量。向下为正。

SHEAR 将 POINTS 段替换为断层数量和各行的编号、滑动量、上边起点北坐标、东坐标、深度、长度、宽度、走向、倾角和滑动角。长度用米，角度用度。退化成线源时输入沿宽度或长度积分的滑动量，单位为平方米，点源时输入位错体积，单位为立方米。OKADA 用一行接收深度和两个以 Pa 为单位的拉梅常数取代表目录、网格及模型，接收点、输出和位错格式不变。该解析分支仅处理位错。均匀半空间中的矩张量源和单力源请在 FULL 中给出常参数模型。

```{literalinclude} ../../fortran_src_codes/edstat2027_src/edstat2027.inp
:language: text
```

(edstat-storage)=
## 输出分量、存储与网格限制

独立程序使用北、东、下坐标。Python 的[有限断层合成接口](finite-fault.md) `synthesize_finite_fault` 读取 FULL 二进制库，输入位置用 km，输入矩张量按 NED 排列。其返回矢量使用 ENU，对称张量顺序为 EE、EN、EU、NN、NU、UU。直接读取函数 `seek_edstat2027` 保留原生单位与坐标。

FULL 使用 `edgrn.mss`、`edgrn.mds`、`edgrn.mcl`、`edgrn.iso`、`edgrn.fz` 和 `edgrn.fx`。SHEAR 使用 `edgrn.ss`、`edgrn.ds` 和 `edgrn.cl`。务必覆盖全部子源与接收点组合。SHEAR 可能警告并跳过超出范围的贡献，同深度零距节点可能由第一个非零半径的样本替代。该近似值不能解释为点源极限。FULL 会拒绝经过奇异节点的插值。

Python 建库时，两种表的径向节点数均为 2–10000。独立 Fortran 程序中，FULL 的径向节点数为 2–10001，SHEAR 为 2–10000，震源深度节点数均为 2–402。模型从地表开始，包含 2–1000 行，深度、速度和密度单位依次为 m、m/s 和 kg/m³。独立 Fortran 程序遇到非正横波速度时，用 $V_s=0.01V_p$ 的弹性固体近似。Python 建库要求速度为正。接收点上限为 500000，位错矩形上限为 1000，SHEAR 的离散面元总数上限为 1000000。

(edstat-checks)=
## 检验静态解

在均匀半空间中逐个比较{ref}`九个单位源分量 <edstat-full>`。对剪切位错，在远离断层边缘的位置比较 SHEAR 与 OKADA。水平距离为零时可用{ref}`轴线倾斜 <edstat-axis>`检验。计算模型与误差见[结果验证](validation.md)。
