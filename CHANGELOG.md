# Changelog · 更新记录

## 4.0.1

### English

- Use EDSTAT2027 for static libraries, QSEIS2027 for a layered half-space and QSSP2027 for a spherical Earth. The package provides no adapters for earlier solvers or their library formats.
- Correct far-field stress spikes in EDSTAT2027 by evaluating Bessel functions with local series and correcting the low-wavenumber endpoint. Rebuild static tables with the updated executable. FULL metadata records `quadrature_revision=2`.
- Keep the existing QSEIS2027 and QSSP2027 library formats and numerical methods.

### 简体中文

- 推荐使用 EDSTAT2027 建立静态库，使用 QSEIS2027 和 QSSP2027 分别建立分层半空间和球形地球的动态库。软件不再为旧后端及其库格式提供兼容接口。
- 修正 EDSTAT2027 的远场应力尖峰，采用局部级数计算贝塞尔函数并校正低波数端点。请用更新后的可执行文件重建静态库。FULL 元数据记录 `quadrature_revision=2`。
- QSEIS2027 和 QSSP2027 的库格式和数值算法保持不变。

## 4.0.0

### English

- Introduces `pygrnwz` as a standalone package derived from [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/9fabc3fab3a5f6513c92d1d4f51dc05767878be3). It includes EDSTAT2027, QSEIS2027 and QSSP2027.
- Keeps the 2027 library layouts, binary formats and synthesis interfaces. To reuse an existing 2027 library, change the Python import prefix from `pygrnwang` to `pygrnwz`.
- Builds the three Fortran programs from the bundled sources. Run `pygrnwz --list` to locate the installed executables.
- Provides [worked examples](examples/README.md) and a [manual](https://zhou-jiangcheng.github.io/pygrnwz/) covering multi-depth libraries, finite faults and the underlying equations.

### 简体中文

- `pygrnwz` 从 [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/9fabc3fab3a5f6513c92d1d4f51dc05767878be3) 独立而来，仅包含 EDSTAT2027、QSEIS2027 和 QSSP2027 三个后端。
- 沿用 2027 格林函数库的目录结构、二进制格式和合成接口。将 Python 导入语句中的包名从 `pygrnwang` 改为 `pygrnwz`，即可复用原有的 2027 库。
- 从随包提供的源码编译三个 Fortran 程序。使用 `pygrnwz --list` 查看可执行文件的位置。
- 提供[可运行算例](examples/README.md)和[中文手册](https://zhou-jiangcheng.github.io/pygrnwz/zh/)，介绍多接收深度建库、有限断层合成与数学推导。
