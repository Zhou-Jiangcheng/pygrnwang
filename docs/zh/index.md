# pygrnwang 中文使用手册

pygrnwang 用于建立地震格林函数库、合成波形和计算静态形变。
第一次使用时，建议先跑通一个小算例，再替换自己的模型、震源和台站。
如果已经有库，先核对库的计算参数和记录起点，再决定能否复用。

| 我想做什么 | 从这里开始 |
| --- | --- |
| 第一次计算三分量波形 | [安装](installation.md) → [运行 QSEIS2025](quickstart.md) → [检查输出](storage.md) |
| 准备自己的计算 | [选择后端](backends.md) → [准备地球模型](models.md) → [核对单位与坐标](conventions.md) |
| 从已有库合成多台站波形 | [读取与处理](reading.md) · [走时](taup.md) · [Python 接口](api.md) |
| 计算断层位错引起的静态形变 | [EDGRN 与 EDCMP](edgrn-edcmp.md) |
| 查明两个程序的波形为何差一格 | [QSSP 与 SPGRN 时间对照](spherical-timing.md) |
| 继续未完成的计算，或判断旧库是否需要重建 | [并行与重试](parallel.md) · [旧库处理](changes.md) · [常见问题](troubleshooting.md) |

```{toctree}
:maxdepth: 1
:caption: 入门与模型

installation
quickstart
backends
models
conventions
```

```{toctree}
:maxdepth: 1
:caption: 按后端建库

qseis2025
spgrn2020
qssp2020
edgrn-edcmp
qseis06
spgrn2012
```

```{toctree}
:maxdepth: 1
:caption: 读取与运行

reading
taup
storage
parallel
cli
troubleshooting
```

```{toctree}
:maxdepth: 1
:caption: 对比与查阅

spherical-timing
backend-comparison
validation
api
parameters
changes
references
development
```
