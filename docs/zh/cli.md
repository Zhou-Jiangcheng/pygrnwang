# 从命令行运行

## 先选脚本还是求解器

推荐使用 [EDGRN/EDCMP](edgrn-edcmp.md) 计算静态形变。在仓库根目录运行以下命令。

```bash
python examples/edgrn_edcmp.py
```

动态建库推荐使用 [QSEIS2027](qseis2027.md) 或 [QSSP2027](qssp2027.md)。在仓库根目录按需运行以下脚本，在相同的区域台站计算位移、应变和应力，并将结果保存到指定目录。震源、时间窗和处理方法见[波形对比](backend-comparison.md)。

```bash
python examples/qseis2027.py --output-dir examples/output/qseis2027
python examples/qssp2027.py --output-dir examples/output/qssp2027
```

读取已完成且参数一致的库时，保持输出目录不变，添加 `--reuse`。

```bash
python examples/qseis2027.py --output-dir examples/output/qseis2027 --reuse
python examples/qssp2027.py --output-dir examples/output/qssp2027 --reuse
```

Windows 使用 Conda 时，请在激活环境后运行，或在命令前加 `conda run -n pygrnwang`。恢复中断任务请看[并行与重试](parallel.md)。[入门示例](first-library.md)给出了建库与读库的 Python 调用。

## 直接运行原生程序

`qseis2027` 和 `qssp2027` 从标准输入读取输入文件路径。加 `--binary` 直接写无表头的 float32 波形，默认或加 `--text` 写文本。QSEIS2027 的任意震源合成及基响应回放需使用文本模式。[Python 建库接口](api.md)默认写入二进制。

单独检查 QSEIS2027 任务时，在含有 `grn.inp` 的目录中运行 `qseis2027`，按提示输入 `grn.inp`。
运行 QSSP2027 时，在库根目录启动 `qssp2027`，按提示输入 `GreenSpec` 下对应的 `qssp2027.inp` 路径。
输入文件中的相对路径以当前工作目录为基准。请先确认输出路径，避免改写已有结果。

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
