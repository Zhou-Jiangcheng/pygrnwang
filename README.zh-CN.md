# pygrnwz

[English](README.md) · 简体中文

在分层地球模型中计算静态形变、合成地震记录和应力时程。可建立格林函数库，在不同震源机制和接收点上读取结果，也可叠加有限断层各单元的贡献。

| 求解器 | 模型和用途 | 示例 | 源码 |
| --- | --- | --- | --- |
| EDSTAT2027 | 弹性半空间，静态矩张量、单力与断层滑动 | [静态建库和读取](examples/edstat2027.py) | [Fortran](fortran_src_codes/edstat2027_src) |
| QSEIS2027 | 分层半空间，动态波场 | [区域地震记录和应力](examples/qseis2027.py) | [Fortran](fortran_src_codes/qseis2027_src) |
| QSSP2027 | 球形地球，动态波场及重力变化 | [球形模型合成](examples/qssp2027.py) | [Fortran](fortran_src_codes/qssp2027_src) |

## 从本地仓库安装

需要 Python 3.9 或更高版本及可用的 GNU Fortran 编译器（`gfortran`）。三个求解器命令可能与其他发行包同名，建议使用独立环境。在仓库根目录运行以下命令。

```bash
python -m pip install -e ".[plot]"
pygrnwz --list
```

常规安装可运行 `python -m pip install .`。修改 Fortran 源码后需要重新安装。Python 接口使用 `pygrnwz/exec` 内的求解器。走时计算优先使用 Java TauP，未安装 JDK 时使用 ObsPy。

## 建库与读取

```bash
python examples/edstat2027.py
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

静态示例在 `edstat-example/` 中建立 FULL 库，并将 `seek_edstat2027` 的读取结果与直接计算对比。两个动态示例分别在 `examples/output/` 下建库。球形模型的频谱需要预留数 GB 空间。在仓库根目录执行以下代码，可读取未经裁剪的应力时程。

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

两个数组均包含 6 个分量、512 个时间采样点，单位为 Pa，分量顺序为 EE、EN、EU、NN、NU、UU。如需匹配震源脉冲并采用相同的 256 点时间窗，请使用[区域算例](examples/README.md)生成的处理后数组。

## 有限断层合成

三个后端共用 `pygrnwz.finite_fault.synthesize_finite_fault`。静态合成返回 `(None, values)`，动态合成返回 `(time_s, waveforms)`。以下命令使用 QSEIS2027 库合成两个子断层产生的应力时程。

```bash
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
```

## 迁移已有的 2027 计算

将 2027 模块的导入名从 `pygrnwang` 改为 `pygrnwz`，保留已有的 2027 格林函数库目录、元数据及二进制格式。QSSP2027 支持紧凑基底（`basis_mode="spgrn"`）与完整基底。紧凑基底仅指定 QSSP2027 的存储方式。三个求解器也可使用各自 Fortran 源码目录中的输入示例独立运行。

[中文手册](docs/zh/index.md) · [English manual](docs/index.md) · [示例](examples/README.md)

## 来源与许可

本项目源自 [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/v4.0.0)，数值程序以汪荣江博士的工作为基础。动态应力计算可参考 Zhou, J., Wang, R., & Zhang, Y. (2026), [DynCFS](https://doi.org/10.1093/gji/ggaf534), *Geophysical Journal International*, 244(3), ggaf534。

[包许可证](LICENSE) · [QSEIS2027 许可证](fortran_src_codes/qseis2027_src/LICENSE) · [QSSP2027 许可证](fortran_src_codes/qssp2027_src/LICENSE)
