# pygrnwz

[![4.0.1](https://img.shields.io/badge/version-4.0.1-006E80)](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/CHANGELOG.md)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB)](https://zhou-jiangcheng.github.io/pygrnwz/zh/installation.html)
[![测试](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml)
[![文档](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/docs.yml)

[English](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/README.md) · **简体中文** · [使用手册](https://zhou-jiangcheng.github.io/pygrnwz/zh/) · [算例](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/README.md) · [更新记录](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/CHANGELOG.md) · [问题反馈](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

在分层地球模型中建立格林函数库，计算静态形变、合成地震记录和应力时程。同一个库可用于不同的震源机制和方位角，也可叠加有限断层各单元的贡献。

三个 Fortran 后端均修改自汪荣江（Rongjiang Wang）及其合作者开发的程序。**EDSTAT2027** 合并并扩展了 **EDGRN** 和 **EDCMP**，**QSEIS2027** 与 **QSSP2027** 分别在 **QSEIS** 与 **QSSP** 的基础上修改而成。

| 求解器 | 模型与用途 | 算例 | 源码 |
| --- | --- | --- | --- |
| [EDSTAT2027](https://zhou-jiangcheng.github.io/pygrnwz/zh/edstat2027.html) | 分层弹性半空间，静态矩张量、单力与断层滑动 | [静态建库和读取](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/edstat2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/edstat2027_src) |
| [QSEIS2027](https://zhou-jiangcheng.github.io/pygrnwz/zh/qseis2027.html) | 分层半空间，动态波场 | [区域地震记录和应力](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/qseis2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/qseis2027_src) |
| [QSSP2027](https://zhou-jiangcheng.github.io/pygrnwz/zh/qssp2027.html) | 自引力球形地球，动态波场及重力变化 | [球形模型合成](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/qssp2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/qssp2027_src) |

QSEIS2027 和 QSSP2027 可在一次传播计算中求取多个接收深度的结果，直接写出 `float32` 二进制波形，并支持[多进程和 MPI 并行建库](https://zhou-jiangcheng.github.io/pygrnwz/zh/parallel.html)。

## 安装

安装 4.0.1 请使用下方的源码安装步骤。PyPI 命令安装的是已发布的最新版本。

建议使用独立的 Python 3.9 或更高版本环境。[PyPI](https://pypi.org/project/pygrnwz/) 上与当前环境匹配的 wheel 包含三个编译好的求解器。

```bash
python -m pip install pygrnwz
pygrnwz --list
```

安装后可直接按[快速入门](https://zhou-jiangcheng.github.io/pygrnwz/zh/quickstart.html)建立和读取小型静态库与动态库。

### 从源码编译

建议使用独立的 Python 3.9 或更高版本环境，并确保命令行可以运行 Git 和 GNU Fortran（`gfortran`）。[构建平台](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml)包括 Windows x64、Linux x86_64 和搭载 Apple 芯片的 macOS。

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwz.git
cd pygrnwz
python -m pip install -e ".[plot]"
pygrnwz --list
```

以上命令安装绘图依赖并编译三个求解器。修改 Fortran 源码后需重新安装。走时计算优先使用 Java TauP，未安装 JDK 时使用 ObsPy。

## 建库与读取

可先从仓库根目录运行静态示例。程序在 `edstat-example/` 生成六张格林函数表，比较 `seek_edstat2027` 的读取结果和直接解，再输出有限断层产生的应力，单位为 Pa。

```bash
python examples/edstat2027.py
```

下方区域对比算例将结果写入 `examples/output/`，球形模型的频谱需要数 GB 磁盘空间。

```bash
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

建好两个区域库后，即可读取震中距 300 km 处未经裁剪的应力时程。

```python
from pathlib import Path
from pygrnwz.read_syn import read_syn

for backend in ("qseis2027", "qssp2027"):
    library = Path("examples/output") / backend / "library"
    stress = read_syn(
        method=backend, path_green=str(library.resolve()),
        event_depth_km=10, receiver_depth_km=3,
        dist_km=300, az_deg=30, focal_mechanism=[1e15, 30, 45, 90],
        srate=0.5, output_type="stress", rotate=True,
    )
    print(backend, stress.shape, stress.dtype)
```

两个数组均含 6 个分量、512 个时间采样点，单位为 Pa，分量顺序为 EE、EN、EU、NN、NU、UU。若需在相同震源脉冲下对比波形，请使用[区域算例](https://zhou-jiangcheng.github.io/pygrnwz/zh/backend-comparison.html)中处理后的 256 点记录。

## 有限断层合成

三个后端共用 [`synthesize_finite_fault`](https://zhou-jiangcheng.github.io/pygrnwz/zh/finite-fault.html)。静态合成返回 `(None, values)`，动态合成返回 `(time_s, waveforms)`。以下命令使用上述 QSEIS2027 区域库合成两个子断层产生的应力时程。

```bash
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
```

## 后端选择与格林函数库迁移

**推荐使用 EDSTAT2027、QSEIS2027 或 QSSP2027 建立新的格林函数库。** pygrnwz 不再为旧后端提供兼容接口，也不自动转换旧库。若已有 EDGRN/EDCMP、早期 QSEIS、早期 QSSP 或 SPGRN 生成的库，请保留原始数据，使用相同的介质模型、震源和接收网格，在[新目录中重新建库](https://zhou-jiangcheng.github.io/pygrnwz/zh/quickstart.html)。

对于早期 EDSTAT2027 静态库，请使用更新后的求解器重新建库。新 FULL 库的 `edstat2027.json` 应包含 `"quadrature_revision": 2`，仅修改表头无法修正旧表的远场误差。

对已用 QSEIS2027 或 QSSP2027 建立的动态库，可将 Python 导入前缀从 `pygrnwang` 改为 `pygrnwz`。请一起保留元数据与数据文件，复用前核对一条参考波形或一组静态场值。QSSP2027 中的 `basis_mode="spgrn"` 表示该后端的紧凑存储方式。

## 引用与许可

Python 接口源自 [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/9fabc3fab3a5f6513c92d1d4f51dc05767878be3)。请注明软件版本，并引用[所用方法的文献](https://zhou-jiangcheng.github.io/pygrnwz/zh/references.html)。QSEIS2027、EDSTAT2027 和 QSSP2027 的基础方法分别见 Wang（1999）、Wang 等（2003）和 Wang 等（2017）。球谐与柱谐展开的求和方法见 Wang 和 Wang（2007）。QSEIS2027 所用的动态应力计算方法见 Zhou 等（2026）的附录 A。

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733). *Bulletin of the Seismological Society of America*, 89(3), 733–741.
- Wang, R., Lorenzo Martín, F., & Roth, F. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004%2802%2900111-5). *Computers & Geosciences*, 29(2), 195–207.
- Wang, R., & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). *Geophysical Journal International*, 170(1), 239–248.
- Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). *Geophysical Journal International*, 210(3), 1739–1764.
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.

[包许可证](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/LICENSE) · [EDSTAT2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/edstat2027_src/LICENSE) · [QSEIS2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/qseis2027_src/LICENSE) · [QSSP2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/qssp2027_src/LICENSE) · [第三方声明](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/THIRD_PARTY_NOTICES.md)
