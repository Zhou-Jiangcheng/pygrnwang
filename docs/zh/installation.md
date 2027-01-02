# 安装

建议为 pygrnwz 使用独立的 Python 环境，以免其他包提供的同名求解器命令相互影响。

使用 4.0.1 请按下文[从源码安装](#install-source)。以下 PyPI 命令会安装已发布的最新版本。

(install-pypi)=
## 从 PyPI 安装

```console
python -m pip install pygrnwz
pygrnwz --version
pygrnwz --list
```

匹配当前环境的 [wheel](https://pypi.org/project/pygrnwz/#files) 已包含 EDSTAT2027、QSEIS2027 和 QSSP2027。若 pip 选用源码包，需要下节所列的编译环境。[快速入门](quickstart.md)的三个小型算例安装后即可运行。可选的区域对比和独立程序示例还需使用[源码仓库](https://github.com/Zhou-Jiangcheng/pygrnwz)中的文件。

需要绘图时使用 `python -m pip install "pygrnwz[plot]"`。使用 MPI 时安装 `"pygrnwz[mpi]"` 和匹配的 MPI 运行环境。

(install-source)=
## 从源码编译

从源码安装需要 Python 3.9 或更高版本及 GNU Fortran（`gfortran`）。

| 系统 | 编译环境 |
| --- | --- |
| Windows x86-64 | 使用 64 位 MinGW-w64 工具链，将 `gfortran.exe` 所在目录加入 `PATH`。 |
| Linux x86-64 | 安装 GNU Fortran 和链接所需的静态运行库。 |
| macOS Apple 芯片 | 使用 arm64 版 Python 和同架构的 GNU Fortran，确认能以 `gfortran` 调用编译器。 |

先克隆[源码仓库](https://github.com/Zhou-Jiangcheng/pygrnwz)，再创建虚拟环境。若已有独立的 Python 环境，可跳过创建和激活虚拟环境的命令。

```console
git clone https://github.com/Zhou-Jiangcheng/pygrnwz.git
cd pygrnwz
python -m venv .venv
```

在 PowerShell 中用 `.\.venv\Scripts\Activate.ps1` 激活环境，Bash 或 Zsh 则用 `source .venv/bin/activate`。在包含 `pyproject.toml` 的源码根目录执行以下命令。

```console
gfortran --version
python -m pip install .
pygrnwz --version
pygrnwz --list
```

如需直接修改 Python 源码，可改用 `python -m pip install -e .`。运行[区域算例](quickstart.md)时用 `python -m pip install -e ".[plot]"` 安装绘图依赖。[MPI 建库](parallel.md)还需安装 `python -m pip install -e ".[mpi]"` 和匹配的 MPI 运行环境。修改 Fortran 源码后需要重新安装。

## 核对安装结果

`pygrnwz --help` 显示命令选项。`--list` 应列出 `pygrnwz/exec` 下的三个可执行文件。Python 建库函数直接调用这三个文件。若文件缺失，`PATH` 中的同名程序无法补上。

常规安装后，请在源码目录之外运行以下代码，核对实际导入的包路径和版本。

```python
import pygrnwz

print(pygrnwz.__file__)
print(pygrnwz.__version__)
```

动态走时可用 [TauP](taup.md) 配合 JDK 运行包内 Java 程序，也可使用 ObsPy。静态计算无需走时表。

(library-migration)=
## 已有格林函数库如何迁移

先确认生成数据的程序，再选择读取接口。pygrnwz 只支持三个 2027 后端，不再为旧后端的可执行程序、Python 接口或库格式提供兼容措施。

| 原计算方式 | 新建格林函数库推荐使用的后端 |
| --- | --- |
| EDGRN/EDCMP 静态形变 | [EDSTAT2027](edstat2027.md)，Python 静态合成使用 FULL 表 |
| 早期 QSEIS 波形 | [QSEIS2027](qseis2027.md)，适用于分层半空间 |
| 早期 QSSP 或 SPGRN 波形 | [QSSP2027](qssp2027.md)，适用于球形地球 |

旧后端的库请保留原目录，按[快速入门](quickstart.md)在空目录重新计算。比较结果前，请核对介质模型、震源归一化方式、分量符号、网格覆盖范围和时间采样。重命名目录或修改元数据不能转换库格式。

对于早期 EDSTAT2027 静态库，请使用更新后的求解器重新建库。新 FULL 库的 `edstat2027.json` 应包含 `"quadrature_revision": 2`，仅修改表头无法修正旧表的远场误差。

若原库由 pygrnwang 4.0.0 中的 QSEIS2027 或 QSSP2027 生成，可将导入前缀更新为 `pygrnwz`。请保留完整的[库目录结构](storage.md)、元数据和已有走时表，复用前选取一个已知台站核对结果。

```python
from pygrnwz.edstat2027 import seek_edstat2027
from pygrnwz.read_syn import read_syn
from pygrnwz.finite_fault import synthesize_finite_fault
```

本包只包含上述三个 2027 求解器。QSSP2027 中的 `basis_mode="spgrn"` 表示采用紧凑存储方式，计算和读取均由 QSSP2027 接口完成。若还要读取其他后端生成的库，请保留原软件包的运行环境。

## 直接运行求解器

每个算例使用单独的空目录。先检查配置中的输出路径，再从 `fortran_src_codes/<求解器>_src/` 复制相应的 `.inp` 文件，选择下方对应的命令运行。两个动态程序从标准输入读取文件名，静态程序还接受文件名参数。

```console
edstat2027 edstat2027.inp
echo qseis_multi.inp | qseis2027
echo qssp_multi.inp | qssp2027
```

在动态程序命令末尾添加 `--binary` 可直接写二进制波形。独立 Fortran 编译方法、网格和输出文件名见 [QSEIS2027](qseis2027.md) 和 [QSSP2027](qssp2027.md) 手册。
