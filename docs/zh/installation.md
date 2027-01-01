# 从源码安装

请准备 Python 3.9 或更高版本及 GNU Fortran（`gfortran`）。建议使用独立环境，以免其他发行包的同名命令覆盖三个求解器入口。在包含 `pyproject.toml` 的源码根目录执行以下命令。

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

[TauP](taup.md) 可借助 JDK 运行包内的 Java 程序，也可使用 ObsPy。初次计算可选择[静态示例](edstat2027.md)，或建立一个[小型动态库](first-library.md)。

## 直接运行求解器

每个算例使用单独的空目录。先检查配置中的输出路径，再从 `fortran_src_codes/<求解器>_src/` 复制相应的 `.inp` 文件，选择下方对应的命令运行。两个动态程序从标准输入读取文件名，静态程序还接受文件名参数。

```console
edstat2027 edstat2027.inp
echo qseis_multi.inp | qseis2027
echo qssp_multi.inp | qssp2027
```

在动态程序命令末尾添加 `--binary` 可直接写二进制波形。独立 Fortran 编译方法、网格和输出文件名见 [QSEIS2027](qseis2027.md) 和 [QSSP2027](qssp2027.md) 手册。
