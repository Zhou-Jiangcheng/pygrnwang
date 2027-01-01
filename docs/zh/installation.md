# 安装

QSEIS2027 和 QSSP2027 教程需要 pygrnwang 4.0.0 或更高版本。建议按[准备教程环境](#准备教程环境)中的步骤从源码安装。

## 用 pip 安装

如果已经有匹配的本地 wheel，可直接安装文件。下面以 Windows 64 位、
CPython 3.12 为例，请在文件所在目录运行，或将文件名换成完整路径。

```powershell
python -m pip install .\pygrnwang-4.0.0-cp312-cp312-win_amd64.whl
```

若从软件源安装，请先核对可用版本。

在已激活的 Python 环境中执行：

```bash
python -m pip install --upgrade pip
python -m pip install --upgrade "pygrnwang>=4.0.0"
python -c "import pygrnwang; print(pygrnwang.__version__)"
```

Python 最低版本为 **3.9**。常用平台包括 Linux x86-64、Windows x86-64 和 macOS Apple Silicon。安装前核对 Python 版本与处理器架构。没有匹配 wheel 时，pip 可能转为源码编译，需要 `gfortran`。可用 `--only-binary=pygrnwang` 要求仅安装本库的 wheel。

```{important}
在 Linux 和 macOS 上，QSEIS2027 和 QSSP2027 建库时先在当前环境的
`bin` 目录查找 `<solver>.bin`，找不到时再查找包内的 `pygrnwang/exec` 目录。
若找不到求解器的可执行文件，请参阅[故障排查](troubleshooting.md)。
```

## 准备教程环境

教程脚本在 Git 仓库中。建议用源码对应的环境运行当前文档：

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwang.git
cd pygrnwang
conda create -n pygrnwang -c conda-forge python=3.12 numpy scipy pandas obspy tqdm matplotlib
conda activate pygrnwang
```

**Windows** 使用本教程验证的编译器构建：

```powershell
conda install -c conda-forge "gfortran=15.2.0=hf1b5d6d_19"
```

**Linux 或 macOS** 使用：

```bash
conda install -c conda-forge gfortran
```

然后在同一激活环境中安装源码：

```bash
python -m pip install -e .
```

若 Windows 上的 Conda gfortran 16.2.0 build 4 在链接阶段找不到 `crt2.o` 或 `default-manifest.o`，请使用上面的 15.2.0 构建并重新安装源码。

源码构建要求 `setuptools>=77`，pip 会处理隔离构建依赖。安装过程中将编译十个 Fortran 程序，包括 EDSTAT2027、QSEIS2027 和 QSSP2027。修改 Fortran 后需要重新构建。

Windows 下必须在已激活的 Conda 环境中运行，以便找到数值库和编译器的 DLL。如需非交互地检查导入，可运行下面的命令。

```powershell
conda run -n pygrnwang python -c "from pygrnwang import create_qseis2027_bulk, create_qssp2027_bulk"
```

不要通过未激活环境中的 `python.exe` 绝对路径启动计算。

## 可选的 Java 与 MPI

- **Java TauP：**需要 JDK 提供的 `java` 和 `javac` 同时位于 PATH。首次查询才编译桥接程序；导入 pygrnwang 不启动 JVM。通用走时接口在缺少 Java 后端时使用 ObsPy，显式 `taup_time_java` 调用则要求 Java 可用。
- **TauP.jar：**wheel 包内保留副本，并将另一份安装到环境的 `Scripts`（Windows）或 `bin`（Unix）；程序优先读取包内副本。
- **MPI：**仅多节点计算需要 `mpi4py` 和匹配的 MPI 运行时。默认串行教程无需 MPI。

## 验证安装

运行 `pygrnwang` 命令可以检查入口能否启动。安装仓库中的源码后，在仓库根目录按需运行以下示例，验证求解器能否建库并读取结果。

```bash
python examples/qseis2027.py
python examples/qssp2027.py
```

指定输出目录或复用结果请见[命令行指南](cli.md)。也可按[入门示例](first-library.md)逐步建库和读取。若求解器、编译器或模型缺失，请参阅[故障排查](troubleshooting.md)。
