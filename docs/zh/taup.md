# 用 TauP 计算走时

单个台站可用 `cal_first_p_s` 同时查询 P、S 初至。为一组震源深度和接收深度建立距离表时，用 `create_tpts_table` 一次提交所有震中距。下文的深度和距离均以 km 输入，走时均为相对发震时刻的秒数。

## 确认使用的后端

导入 `pygrnwang.pytaup` 时，程序检查 `PATH` 中是否同时存在 `java`、`javac`，并查找随包安装的 `TauP.jar`。三者齐备时，公共初至函数用 Java 子进程查询；否则使用 ObsPy。无需 JPype。导入模块本身不会启动 Java 或编译桥接程序。

要使用 Java 模式，请在运行 Python 的同一环境中检查以下两个命令。仅安装含 `java` 的运行时无法编译桥接程序，需要 JDK。

```console
java -version
javac -version
```

程序先查找包内的 `exec/TauP.jar`，再查找 Windows 环境的 `sys.exec_prefix/Scripts/TauP.jar` 或其他系统的 `sys.exec_prefix/bin/TauP.jar`。标准 wheel 包含这两处安装所需的资源。随包版本为 TauP 2.6.1，使用时以本包的 Python 接口为准。修改 `PATH` 后启动新的 Python 进程以重新选择后端。

每个 Python 进程首次查询时会在临时目录编译桥接程序，此后复用编译结果。每次独立查询仍会启动一个 Java 子进程。若已选中 Java，编译失败、模型加载失败或查询出错会抛出异常，请根据错误信息处理。此类运行时错误不会自动触发 ObsPy 重试。

## 单点初至

```python
import numpy as np
from pygrnwang.pytaup import cal_first_p_s

tp, ts = cal_first_p_s(
    event_depth_km=10.0,
    receiver_depth_km=0.0,
    dist_km=300.0,
    model_name="ak135",
)
for phase, arrival in (("P", tp), ("S", ts)):
    print(phase, f"{arrival:.3f} s" if np.isfinite(arrival) else "No arrival")
```

`cal_first_p` 或 `cal_first_s` 单独返回一个走时，`cal_first_p_s` 返回 `(first_p, first_s)`。默认接收深度为 0 km，默认模型为 `ak135`。接收点比震源深时，初至函数利用互易性将较深端作为震源。距离按每度 111.19492664455874 km 换算。

初至指各自列表中最早到达的震相。列表并未穷尽所有可能的分支。

| 类别 | 参与查询的震相 |
| --- | --- |
| P | `p, P, pP, Pg, Pn, Pdiff, PKP` |
| S | `s, S, sS, pS, Sg, Sn, Sdiff, SKS` |

每个类别独立判断是否有到时。没有到时的类别返回 `NaN`。对齐波形或换算采样下标前，先用 `np.isfinite` 检查。若需跨越震相分支切换区，先确认所比较的是同一个分支，详见[读取与后处理](reading.md)。

## 指定震相并读取射线参数

`taup_time_java` 仅支持 Java，可用 `phases_list` 查询指定震相的所有到时。返回字典中的 `phase`、`puristphase`、`time`、`rayparameter` 为逐项对应的列表，没有到时时列表为空。

```python
from math import pi
from pygrnwang.pytaup import taup_time_java

arrivals = taup_time_java(10.0, 300.0, phases_list=["P", "p", "S"])
for phase, time_s, p_rad in zip(
    arrivals["phase"], arrivals["time"], arrivals["rayparameter"]
):
    print(phase, time_s, "s", p_rad * pi / 180, "s/deg")
```

`rayparameter` 的原始单位是 **s/rad**。乘以 $\pi/180$ 得到 s/°。若还需要与以 s/km 表示的慢度比较，应继续除以每度对应的公里数。

## 准备自定义模型

预处理程序会从六列传播模型去掉 Qp、Qs，生成含深度、P 波速度、S 波速度和密度的 `noQ.nd`。详见[地球模型](models.md)。先在主进程中准备模型，再启动并行任务。按[入门示例](first-library.md)建立 QSSP2027 库后，可用库内的模型查询接收深度为 3 km、震中距为 300 km 处的 P、S 初至。

```python
from pathlib import Path
from pygrnwang.pytaup import cal_first_p_s, taup_create_npz_file

nd = Path("qssp-demo/noQ.nd").resolve()
model = taup_create_npz_file(str(nd))
tp, ts = cal_first_p_s(
    event_depth_km=10.0, dist_km=300.0, receiver_depth_km=3.0, model_name=model,
)
print(model, tp, ts)
```

脚本应直接使用 `taup_create_npz_file` 的返回值。

- **Java** 返回传入的 `.nd` 路径，直接读取模型。不能将 ObsPy 生成的 `.npz` 传给 Java。
- **ObsPy** 在原模型旁生成同名 `.npz` 并返回其路径，模型目录需要可写。直接传入 `.nd` 查询时，如果 `.npz` 缺失或 `.nd` 的修改时间较新，程序会重新生成缓存。若替换模型时保留了旧时间戳，应显式调用 `taup_create_npz_file` 重建。

更新模型缓存后，已有走时表仍是原先的数值。需要重新建表，避免沿用旧的震相校正。

## 建立和核对距离表

以下示例在单独目录中建立三组距离的 P、S 走时表，并按写入顺序读回，不会修改已有格林函数库。

```python
from pathlib import Path

import numpy as np
from pygrnwang.pytaup import create_tpts_table


def main():
    root = Path("examples/output/taup-demo").resolve()
    source, receiver = 10.0, 0.0
    distances = [300.0, 600.0, 900.0]
    create_tpts_table(
        path_green=str(root),
        event_depth_km=source,
        receiver_depth_km=receiver,
        dist_km_list=distances,
        model_name="ak135",
        check_finished=False,
        max_workers=2,
    )
    folder = root / f"{source:.2f}" / f"{receiver:.2f}"
    tp = np.fromfile(folder / "tp_table.bin", dtype=np.float32)
    ts = np.fromfile(folder / "ts_table.bin", dtype=np.float32)
    if tp.size != len(distances) or ts.size != len(distances):
        raise ValueError("Arrival table length does not match the distance grid")
    print(np.column_stack((distances, tp, ts)))


if __name__ == "__main__":
    main()
```

`create_tpts_table` 将结果写入 `<path_green>/<震源深度>/<接收深度>/`，不返回数组。两个深度目录名均保留两位小数，示例中为 `10.00/0.00/`。`tp_table.bin` 和 `ts_table.bin` 均为无文件头的 `float32` 数组，每个输入距离占 4 字节，顺序与 `dist_km_list` 完全一致。文件本身不保存距离，需另行保留距离序列。

Java 用一个子进程加载一次模型并计算整张表，通常比循环调用单点查询更合适。ObsPy 在主进程预加载模型，距离数少于 50 时串行执行，否则可以通过 `max_workers` 限制工作进程数，默认按 CPU 数量设置。使用多进程时请保留示例中的主程序入口保护。

`check_finished=True` 只要发现两个输出文件都存在就跳过计算，不校验文件长度、距离顺序或模型是否相同。任一输入改变时，使用新目录或设为 `False` 重算。完整后端示例已包含相应的走时准备步骤。

## 在 2027 版库中定位走时表

以[入门示例](first-library.md)中 10 km 震源、3 km 接收深度为例，QSEIS2027 将两张表存入 `qseis-demo/10.00/3.00/`，QSSP2027 则存入 `qssp-demo/GreenFunc/10.00/3.00/`。每个文件含三个走时，分别对应 15、30、45 km 与 300、600、900 km 两组距离。旧 SPGRN2020 库内的 Fortran 记录格式另见[库文件说明](storage.md)。
