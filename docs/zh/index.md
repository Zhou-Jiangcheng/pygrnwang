# 合成地震记录的 Python 前端

```{raw} html
<p class="hero-kicker">pygrnwang · 计算地震学</p>
<p class="hero-copy">pygrnwang 是一个 Python 前端，用于计算格林函数，并为合成地震记录建立格林函数库。后端采用汪荣江博士开发的 EDGRN/EDCMP、QSEIS、SPGRN 和 QSSP 等 Fortran 程序的修改版。</p>
```

::::{grid} 1 1 3 3
:gutter: 3

:::{grid-item-card} 第一次合成波形
:link: quickstart
:link-type: doc

用 QSEIS2025 和 AK135 模型建库，绘制三个震中距上的三分量位移。
:::

:::{grid-item-card} 选择计算后端
:link: backends
:link-type: doc

根据地球模型、震中距和所需的物理量，选择适合的计算程序。
:::

:::{grid-item-card} 读取已有的库
:link: reading
:link-type: doc

从一条三分量记录开始，设置震源机制、分量方向、时间窗和采样率。
:::
::::

## 用自己的模型和台站计算

1. [安装 pygrnwang](installation.md)，运行一个小算例，确认可以调用所需的 Fortran 程序。
2. [准备地球模型](models.md)，检查深度、波速、密度和衰减参数。根据震源和台站的分布，确定建库的深度和距离范围。
3. 按[后端教程](backends.md)生成输入文件并建库。大规模计算可以[并行运行](parallel.md)。计算结束后，核对[输出文件](storage.md)和实际采样点数。
4. 从库中合成波形。与观测记录比较前，先核对[单位、分量顺序和时间起点](conventions.md)。

如果只关心同震静态位移、应变或应力，可直接按 [EDGRN 与 EDCMP 教程](edgrn-edcmp.md)计算。

## 怎样比较不同程序的结果？

[五后端对比](backend-comparison.md)展示了 300、600 和 900 km 处的位移波形，以及 QSEIS2025 和 QSSP2020 的六分量应力。复用旧库前，先查看[版本变化与旧库处理](changes.md)，判断哪些文件需要重新生成。

```{toctree}
:maxdepth: 2
:caption: 入门

installation
快速入门 <quickstart>
```

```{toctree}
:maxdepth: 2
:caption: 使用指南

计算后端 <backends>
conventions
操作指南 <guides>
命令行 <cli>
```

```{toctree}
:maxdepth: 2
:caption: 参考资料与开发

Python 接口 <api>
算例验证 <validation>
本地检查 <development>
版本变化 <changes>
参考文献 <references>
```
