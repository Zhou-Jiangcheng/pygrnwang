# QSEIS2025：从模型到位移波形

**不推荐**使用 QSEIS2025 开展新计算。新建分层半空间库请使用 [QSEIS2027](qseis2027.md)。本页保留旧版流程，供复现已有计算。

用 QSEIS2025 建立一个分层半空间格林函数库，合成并绘制三个地表台站的东、北、上三分量位移。整个示例在一台计算机上串行运行，无需 MPI。

## 1. 运行位移示例

按[安装指南](installation.md)准备好 pygrnwang 和 Matplotlib，激活环境后进入仓库根目录。首次计算请给 `--output-dir` 指定一个新目录。

```bash
python examples/qseis2025.py --regional --output-dir examples/output/qseis2025-regional
```

在 Windows 上也可以用 `conda run`。请将 `pygrnwang` 换成实际的环境名。

```powershell
conda run -n pygrnwang python examples/qseis2025.py --regional --output-dir examples/output/qseis2025-regional
```

`--regional` 选择区域算例，通常需要几分钟。脚本写入地球模型和震源时间函数，运行 QSEIS2025 并将结果转换为二进制文件，最后用 `output_type="disp"` 合成位移。

| 参数 | 区域算例的设置 |
| --- | --- |
| 地球模型 | 取 AK135 弹性参数的前 24 个数值行，启用平地球变换。示例固定 `Qp=600`、`Qs=300`，未使用 AK135-F 中随深度变化的衰减参数 |
| 震源与台站 | 震源深度 10 km，地表接收，震中距为 300、600、900 km |
| 采样 | 每 4 s 取一个样本，奈奎斯特频率为 0.125 Hz |
| 记录长度 | 库中保留 0–4092 s 的 1024 点。图和数组只取 0–1020 s，包含两端，共 256 点 |

## 2. 查看结果

打开输出目录中的 `disp.png` 查看波形。`summary.json` 记录运行环境、耗时和输出形状，`source_time_function.json` 记录震源时间函数，`library/` 保存格林函数库。

在仓库根目录执行下面的代码，检查 `disp.npz` 的维度、时间轴和数值。`values` 的三个轴依次是震中距、分量和采样点。比如 `values[1, 2]` 是 600 km 处的竖向位移，横轴取 `time_s[1]`。

```python
import numpy as np

with np.load("examples/output/qseis2025-regional/disp.npz") as data:
    values, time_s = data["values"], data["time_s"]
    assert values.shape == (3, 3, 256)
    np.testing.assert_array_equal(data["distance_km"], [300, 600, 900])
    np.testing.assert_array_equal(data["components"], ["E", "N", "U"])
    assert time_s.shape == (3, 256)
    assert np.all(time_s == np.arange(256) * 4.0)
    assert np.isfinite(values).all()
    assert np.any(values != 0, axis=(1, 2)).all()
    print(np.max(np.abs(values[1, 2])), data["unit"].item())
```

全部检查通过后，最后一行打印 600 km 台站竖向位移的绝对峰值和单位。若更改过 `--output-dir`，请同步修改 `np.load` 中的路径。

```{figure} ../_static/examples/qseis2025-regional.png
:alt: QSEIS2025 小算例在 300、600、900 公里处的三分量位移波形。
:width: 100%

震源深度为 10 km。图中显示 300、600、900 km 处发震后 0–1020 秒的合成位移。
```

此示例的 `rotate=True` 对应 **东、北、上** 三分量。图中位移单位为米，震源矩为脚本中指定的 $10^{15}$ N m。图的横轴使用示例设定的时间零点；改变约化时间或平移选项后，应重新核对横轴含义。

区域算例设置 `wavelet_type=0`，写入 1024 个自定义矩率样本。持续 64 s 的 sin² 脉冲经过数值阻尼补偿后，面积为 1，质心为 32 s。格林函数库保存速率核，`output_type="disp"` 已在读取时积分一次。

## 3. 计算应变与应力

用 `--observables all` 同时输出位移、应变和应力。请另选输出目录。

```bash
python examples/qseis2025.py --regional --observables all --output-dir examples/output/qseis2025-regional-tensors
```

新增 `strain` 和 `stress` 的数组与图，脚本直接向读取程序请求位移、应变和应力，均保存 0–1020 秒；应变与应力数组形状为 `(3, 6, 256)`。启用地理旋转时，对称张量排列为 `[EE, EN, EU, NN, NU, UU]`，U 表示向上，也对应代码中的 Z。应变无量纲，应力单位为 Pa。不同后端未旋转张量的排列并不统一，详见[科学约定](conventions.md)。

## 4. 复用已完成的计算

```bash
python examples/qseis2025.py --regional --output-dir examples/output/qseis2025-regional --reuse
```

复用运行会另写 `summary-reuse.json`，保留首次计算的摘要。仅对同一模型、网格和输出设置复用。改变计算参数时使用新目录，以免将旧库误认为新参数的结果。

模型取前 24 个数值行形成分层半空间，与完整球形地球是不同近似，不能只凭相同距离判断结果应完全相等。参见[QSEIS2025 教程](qseis2025.md)和[后端对比](backend-comparison.md)。

## 更短的入门计算

省略 `--regional` 可运行一个通常几秒就能完成的小算例。震中距为 30、60、90 km，采样间隔为 0.5 s。原生记录长 127.5 s，共 256 点，导出前 100 s 的 201 个采样点。

```bash
python examples/qseis2025.py --output-dir examples/output/qseis2025
```

## 完整脚本

如果把 `qseis2025.py` 复制到其他目录，请同时复制 `examples/` 下的 `common.py`、`source_time_function.py` 和 `spectral_settings.py`，将四个文件放在一起。进入该目录后可运行 `python qseis2025.py --regional --output-dir output/regional`。读取结果时使用 `output/regional/disp.npz`。

```{literalinclude} ../../examples/qseis2025.py
:language: python
:linenos:
```

下一步可阅读 [QSEIS2025 后端指南](qseis2025.md)、[读取与后处理](reading.md)及[验证记录](validation.md)。小算例用于学习完整流程；正式研究还需检查空间采样、频率范围和数值收敛。
