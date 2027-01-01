# Component licenses and sources · 组件许可与源码

The [MIT license](LICENSE) covers the original Python package code by Zhou Jiangcheng.
The bundled programs and libraries retain their own licenses and copyright notices.

Zhou Jiangcheng 编写的 Python 包代码适用 [MIT 许可证](LICENSE)。随包提供的程序和库保留各自的许可证及版权声明。

## Native solvers · Fortran 求解器

The distribution includes the Fortran sources, build instructions and example inputs for all three programs. The repository stores them under `fortran_src_codes/`. Installed wheels store them under `pygrnwz/fortran_src_codes/`.

三个程序的 Fortran 源码、编译说明和示例输入均随包提供。源码仓库中的位置为 `fortran_src_codes/`，安装 wheel 后的位置为 `pygrnwz/fortran_src_codes/`。

| Program and source · 程序及源码 | Upstream · 上游 | License · 许可证 |
| --- | --- | --- |
| [EDSTAT2027](fortran_src_codes/edstat2027_src/) | [EDGRN/EDCMP 2.0](https://github.com/RongjiangWang/EDGRN_EDCMP_2.0/tree/57838b8b6d0b8de769972ab0b986ed969d09b94a) | [GNU GPL v3](fortran_src_codes/edstat2027_src/LICENSE) |
| [QSEIS2027](fortran_src_codes/qseis2027_src/) | [QSEIS2027](https://github.com/Zhou-Jiangcheng/qseis2027) | [GNU GPL v3](fortran_src_codes/qseis2027_src/LICENSE) |
| [QSSP2027](fortran_src_codes/qssp2027_src/) | [QSSP2027](https://github.com/Zhou-Jiangcheng/qssp2027) | [GNU GPL v3](fortran_src_codes/qssp2027_src/LICENSE) |

EDSTAT2027 combines and extends EDGRN and EDCMP by Rongjiang Wang, Frank Roth and Francisco Lorenzo. It includes Y. Okada’s DC3D and DC3D0 routines. QSEIS2027 and QSSP2027 extend Rongjiang Wang’s seismic wavefield programs. Zhou Jiangcheng developed the 2027 extensions.

EDSTAT2027 将 Rongjiang Wang、Frank Roth 和 Francisco Lorenzo 的 EDGRN 与 EDCMP 合并并扩展，包含 Y. Okada 的 DC3D 和 DC3D0 子程序。QSEIS2027 和 QSSP2027 基于 Rongjiang Wang 的地震波场计算程序。三个程序的 2027 版扩展由 Zhou Jiangcheng 开发。

## TauP Toolkit 2.6.1 · 地震走时计算

`pygrnwz/exec/TauP.jar` contains [TauP 2.6.1](https://github.com/crotwell/TauP/tree/v2.6.1) from the University of South Carolina. The upstream release provides the [GNU LGPL v3](pygrnwz/java/LICENSE.TauP), which incorporates [GNU GPL v3](fortran_src_codes/qseis2027_src/LICENSE). Individual source files retain their original notices. [Download the matching source and build scripts](https://github.com/crotwell/TauP/archive/refs/tags/v2.6.1.tar.gz).

`pygrnwz/exec/TauP.jar` 包含美国南卡罗来纳大学的 TauP 2.6.1。该版本上游提供 GNU LGPL v3 许可证，其中包含 GNU GPL v3 的条款。各源文件保留原有声明。[下载对应的源码和构建脚本](https://github.com/crotwell/TauP/archive/refs/tags/v2.6.1.tar.gz)。
