# pygrnwz 中文手册

[项目源码](https://github.com/Zhou-Jiangcheng/pygrnwz) · [示例程序](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/examples) · [反馈问题](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

pygrnwz 用格林函数计算静态形变和动态波场。初次使用请先[安装](installation.md)，再按[快速入门](quickstart.md)建立一个小型库，读取结果并检查分量和单位。

**推荐使用下列 2027 后端建立格林函数库。** pygrnwz 不再为旧后端和旧库格式提供兼容接口。已有数据能否复用，请先查看{ref}`安装与迁移说明 <library-migration>`。

| 计算目标 | 使用指南 | 数学推导 |
| --- | --- | --- |
| 分层半空间中的静态形变 | [EDSTAT2027](edstat2027.md) | [静力平衡、矩张量、单力与位错](edstat2027-derivation.md) |
| 分层半空间中的地震波 | [QSEIS2027](qseis2027.md) | [波数积分与应力恢复](qseis2027-derivation.md) |
| 球形地球中的地震波与重力变化 | [QSSP2027](qssp2027.md) | [自引力与球谐展开](qssp2027-derivation.md) |

已有格林函数库时，可直接查看[读取与插值](reading.md)或[有限断层合成](finite-fault.md)。选择动态后端时，可参考[同一震源和台站下的波形对比](backend-comparison.md)。

```{toctree}
:caption: 入门
:maxdepth: 1

installation
quickstart
conventions
```

```{toctree}
:caption: 求解器与数学推导
:maxdepth: 1

edstat2027
qseis2027
qssp2027
finite-fault
```

```{toctree}
:caption: 建库与读取
:maxdepth: 1

models
storage
reading
parallel
taup
```

```{toctree}
:caption: 验证与参考文献
:maxdepth: 1

validation
backend-comparison
troubleshooting
references
```
