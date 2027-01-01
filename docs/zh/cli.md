# 从命令行运行

## 先选脚本还是求解器

推荐使用 [EDGRN/EDCMP](edgrn-edcmp.md) 计算静态形变。在仓库根目录运行以下命令。

```bash
python examples/edgrn_edcmp.py
```

动态建库推荐使用 [QSEIS2027](qseis2027.md) 或 [QSSP2027](qssp2027.md)。以下 QSEIS2025 脚本用于复现旧算例。
在仓库根目录运行下列命令，第一行查看选项，第二行计算位移、应变和应力。

```bash
python examples/qseis2025.py --help
python examples/qseis2025.py --observables all --output-dir examples/output/tensors
```

Windows 使用 Conda 时，请在激活环境后运行，或在命令前加
`conda run -n pygrnwang`。六个后端示例均可用 `--output-dir` 指定输出目录。
`--reuse` 用于读取已完成且参数一致的计算。恢复中断任务请看[并行与重试](parallel.md)。

## 直接运行原生程序

`qseis2027` 和 `qssp2027` 从标准输入读取输入文件路径。加 `--binary` 直接写无表头的 float32 波形，默认或加 `--text` 写文本。QSEIS2027 的任意震源合成及基响应回放需使用文本模式。[Python 建库接口](api.md)默认写入二进制。

需要检查某个输入文件时，可以在其所在目录启动对应程序，再按提示输入文件名。
例如，在已准备好 QSEIS2025 输入的任务目录中运行 `qseis2025`，出现提示后输入
`grn.inp`。输入文件中相对路径的基准是当前工作目录。请先确认输出路径，
避免改写已有结果。

| 命令 | 用途 |
| --- | --- |
| `pygrnwang` | 检查 Python 命令入口。此命令不运行数值计算 |
| `qseis2027` **推荐** | 分层半空间动态格林函数 |
| `qssp2027` **推荐** | 球形地球动态格林函数 |
| [`edgrn2`、`edcmp2`](edgrn-edcmp.md) **推荐** | 用 EDGRN 建立分层静态格林函数表，再用 EDCMP 计算静态位错响应 |
| `qseis2025`、`qseis06` **不推荐** | 分层半空间波形 |
| `spgrn2020`、`spgrn2012` **不推荐** | 球形地球的格林函数 |
| `qssp2020` **不推荐** | 球形地球的频谱或时域合成，阶段由输入文件决定 |

命令入口把参数及标准输入输出交给原生程序。各程序的输入协议并不统一，
不能假定都能通过 `--help` 查询选项，或直接把输入文件名写在命令后。
单次程序运行也不会代替批量建库的元数据、格式转换和完整性检查。
若程序无法启动，先检查[安装环境](installation.md)及[常见问题](troubleshooting.md)。
