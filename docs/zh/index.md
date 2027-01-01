# pygrnwz 中文手册

[项目源码](https://github.com/Zhou-Jiangcheng/pygrnwz) · [示例程序](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/examples) · [反馈问题](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

计算弹性半空间中的静态形变，可选 **EDSTAT2027**。计算动态波场，分层半空间用 **QSEIS2027**，自引力球形地球用 **QSSP2027**。三个后端均支持格林函数建库、读取和有限断层合成。

按[安装指南](installation.md)完成本地安装后，可先算[静态形变](edstat2027.md)，或[建立第一个波形库](first-library.md)。要在相同震源和台站下比较两个动态后端，可运行[区域波形算例](quickstart.md)。

| 计算目标 | 阅读入口 |
| --- | --- |
| 由矩张量或单力计算位移、应变、应力和倾斜 | [静态形变](edstat2027.md) |
| 一次合成多个接收深度的应力时程 | [QSEIS2027](qseis2027.md) |
| 考虑地球曲率、自引力和球谐截断 | [QSSP2027](qssp2027.md) |
| 用统一的 Python 接口叠加各子断层的贡献 | [有限断层](finite-fault.md) |
| 核对单位、符号、时间轴和张量分量顺序 | [科学约定](conventions.md) |

```{toctree}
:caption: 入门
:maxdepth: 1

installation
first-library
quickstart
conventions
```

```{toctree}
:caption: 求解器与数学推导
:maxdepth: 1

edstat2027
edstat2027-kernels
edstat2027-shear
qseis2027
qseis2027-derivation
qssp2027
qssp2027-derivation
finite-fault
```

```{toctree}
:caption: 建库与读取
:maxdepth: 1

models
parallel
storage
reading
taup
```

```{toctree}
:caption: 验证与参考文献
:maxdepth: 1

backend-comparison
validation
troubleshooting
references
```
