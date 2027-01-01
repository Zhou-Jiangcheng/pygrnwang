# 用 QSEIS2027 和 QSSP2027 计算区域波形

初次安装可先运行[小型建库算例](first-library.md)。本例在两种地球模型中使用相同的震源和台站，计算三个震中距处的位移、应变与应力。

## 建立格林函数库

按[安装指南](installation.md)从源码安装 pygrnwang、Fortran 程序及 Matplotlib，在仓库根目录运行以下命令。两个脚本也可以单独运行。

```console
python examples/qseis2027.py
python examples/qssp2027.py
```

QSEIS2027 将 AK135 上部结构展平为分层半空间，QSSP2027 保留完整球形地球。建议为球形模型的频谱预留数 GB 磁盘空间。震源深度为 10 km，接收深度为 3 km，震中距分别为 300、600 和 900 km。

## 读取波形

两个脚本分别在 `examples/output/<后端名>/library/` 下建库。上一级目录中有模型、`summary.json` 和三组结果。位移、应变与应力的文件名分别为 `disp`、`strain`、`stress`，每组包含 PNG 图和 NPZ 数组。

以下示例提取 600 km 台站的东向正应力。距离索引为 1，分量索引为 0。

```python
import numpy as np

for name in ("qseis2027", "qssp2027"):
    with np.load(f"examples/output/{name}/stress.npz") as data:
        assert data["distance_km"][1] == 600
        assert data["components"][0] == "EE"
        t, stress = data["time_s"][1], data["values"][1, 0]
        i = np.argmax(np.abs(stress))
        print(name, t[i], stress[i], data["unit"].item())
```

输出的是绝对应力达到峰值的时刻及该时刻的有符号应力。时间从发震时刻算起，范围为 0–510 s，采样间隔为 2 s。

## 对比与复用

```console
python examples/compare_backends.py
```

打开 `examples/output/backend-comparison/` 下的 `disp.png`、`strain.png` 和 `stress.png` 查看叠图。[波形对比](backend-comparison.md)介绍震源时间函数与时间轴的统一方法。
对相同计算重新合成时，在建库命令后加 `--reuse`。更换建库参数时，用 `--output-dir` 指定新目录。

计算静态位移请参阅 [EDGRN 与 EDCMP](edgrn-edcmp.md)。
