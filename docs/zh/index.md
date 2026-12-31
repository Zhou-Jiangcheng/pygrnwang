# pygrnwang 中文手册 ({sub-ref}`release`)

```{figure} ../_static/pygrnwang.svg
:alt: pygrnwang
:align: center
:width: 52%
:target: https://github.com/Zhou-Jiangcheng/pygrnwang

用 Python 建立地震格林函数库，合成地震记录与应力时程
```

::::{grid} 1 1 2 3
:gutter: 3

:::{grid-item-card} 入门

- [安装与环境配置](installation.md)
- [选择计算后端](backends.md)
- [建立和读取格林函数库](first-library.md)
- [QSEIS2027 分层半空间](qseis2027.md) · [推导](qseis2027-derivation.md)
- [QSSP2027 球形地球](qssp2027.md) · [推导](qssp2027-derivation.md)
- [地球模型](models.md)
:::

:::{grid-item-card} 使用指南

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
- [开发与测试](development.md)
- [版本变化](changes.md)
- [参考文献](references.md)
- [GitHub 源码](https://github.com/Zhou-Jiangcheng/pygrnwang)
:::
::::

新建库时，分层半空间模型推荐使用 [QSEIS2027](qseis2027.md)，球形地球模型推荐使用 [QSSP2027](qssp2027.md)。两个后端均可一次计算多个接收深度，并直接写入 `float32` 二进制波形。

**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020、QSSP2020 或 EDGRN/EDCMP 开展新计算。复现旧结果时可查阅[后端对比](backend-comparison.md)和[静态形变算例](edgrn-edcmp.md)。

```{toctree}
:caption: 入门
:hidden:
:maxdepth: 1

安装与环境配置 <installation>
选择计算后端 <backends>
建立和读取格林函数库 <first-library>
QSEIS2027 <qseis2027>
QSSP2027 <qssp2027>
```

```{toctree}
:caption: 数学推导
:hidden:
:maxdepth: 1

QSEIS2027 <qseis2027-derivation>
QSSP2027 <qssp2027-derivation>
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
开发与测试 <development>
版本变化 <changes>
参考文献 <references>
```
