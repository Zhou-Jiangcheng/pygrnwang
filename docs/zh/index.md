# pygrnwang 中文手册 ({sub-ref}`release`)

```{figure} ../_static/pygrnwang.svg
:alt: pygrnwang
:align: center
:width: 52%
:target: https://github.com/Zhou-Jiangcheng/pygrnwang

用 Python 建立地震格林函数库，计算静态形变、地震记录与应力时程
```

::::{grid} 1 1 2 3
:gutter: 3

:::{grid-item-card} 入门

- [安装与环境配置](installation.md)
- [选择计算后端](backends.md)
- [建立和读取格林函数库](first-library.md)
- [QSEIS2027 分层半空间](qseis2027.md) · [推导](qseis2027-derivation.md)
- [QSSP2027 球形地球](qssp2027.md) · [推导](qssp2027-derivation.md)
- [静态和动态有限断层](finite-fault.md) · [静态矩张量与单力](edstat2027.md)
- [静态形变](edgrn-edcmp.md) · [EDGRN 推导](edgrn-derivation.md) · [EDCMP 推导](edcmp-derivation.md)
- [地球模型](models.md)
:::

:::{grid-item-card} 使用指南

- [QSEIS2027 与 QSSP2027 对比](backend-comparison.md)
- [分量、单位与时间](conventions.md)
- [并行建库](parallel.md)
- [存储格式](storage.md)
- [读取与合成](reading.md)
- [命令行工具](cli.md)
- [常见问题](troubleshooting.md)
:::

:::{grid-item-card} 参考资料

- [Python 接口](api.md)
- [算例验证](validation.md)
- [检查安装环境](development.md)
- [版本变化](changes.md)
- [参考文献](references.md)
- [GitHub 源码](https://github.com/Zhou-Jiangcheng/pygrnwang)
:::
::::

**静态计算**推荐使用 [EDGRN/EDCMP](edgrn-edcmp.md)，计算分层弹性半空间中位错引起的位移、应变、应力和倾斜。

**动态计算**推荐在分层半空间中使用 [QSEIS2027](qseis2027.md)，在球形地球模型中使用 [QSSP2027](qssp2027.md)。两者均可一次计算多个接收深度，并直接写入 `float32` 二进制波形。

**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020 或 QSSP2020 开展新的动态计算。已有格林函数库可查阅[后端迁移说明](backends.md)。

```{toctree}
:caption: 入门
:hidden:
:maxdepth: 1

安装与环境配置 <installation>
选择计算后端 <backends>
建立和读取格林函数库 <first-library>
区域波形算例 <quickstart>
QSEIS2027 <qseis2027>
QSSP2027 <qssp2027>
静态和动态有限断层 <finite-fault>
EDSTAT2027 <edstat2027>
EDGRN/EDCMP <edgrn-edcmp>
```

```{toctree}
:caption: 数学推导
:hidden:
:maxdepth: 1

QSEIS2027 <qseis2027-derivation>
QSSP2027 <qssp2027-derivation>
EDGRN <edgrn-derivation>
EDCMP <edcmp-derivation>
```

```{toctree}
:caption: 使用指南
:hidden:
:maxdepth: 1

科学约定 <conventions>
操作指南 <guides>
命令行工具 <cli>
```

```{toctree}
:caption: 参考资料
:hidden:
:maxdepth: 1

Python 接口 <api>
算例验证 <validation>
检查安装环境 <development>
版本变化 <changes>
参考文献 <references>
```
