# 规划任务、并行建库与续算

先跑通[小型串行算例](quickstart.md)。每个工作进程一次运行一个 Fortran 任务。同一个动态任务中的多个接收深度可以共享传播计算，独立任务之间可以并行。

| 后端 | 单个任务的范围 | 扩展方法 |
| --- | --- | --- |
| [EDSTAT2027](edstat2027.md) | 每个库固定一个接收深度 | 将不同目录的任务分配给独立进程 |
| [QSEIS2027](qseis2027.md) | 一个震源深度、一批接收深度、一个距离组 | 调整 `receiver_depth_batch_size` 和 `N_each_group` |
| [QSSP2027](qssp2027.md) | 一个震源深度、一批接收深度、全部距离与矩张量基源 | 调整 `receiver_depth_batch_size` |

## EDSTAT2027 · 按接收深度分目录

需要多个接收深度时，按深度分别调用 `run_edstat2027`，每次指定独立的 `path_green` 和以米为单位的 `receiver_depth_m`。例如地表和 3 km 的库分别放入 `static-z0000/` 和 `static-z3000/`。静态建库程序使用固定文件名，并发任务必须使用不同目录。

若只更换已有 FULL 网格范围内的点源或台站，可直接用 `seek_edstat2027` [读取二进制表](reading.md)。Fortran 也可以复用原始 FULL 或 SHEAR 文本表。调用 `run_edstat2027` 时沿用相同的 `basis`，提供 `sources` 和 `receivers_m`，省略 `model`、网格和 `receiver_depth_m`。OKADA 直接计算每次请求。

FULL 建库中断后需重建该深度的库。六张表全部转换完成后，程序才写入 `edstat2027.json`。复用前请[核对数组形状和数值](storage.md)。下文的进程池、MPI 接口和续算选项仅适用于两个动态后端。

## 动态任务与接收深度分批

在 `pre_process_qseis2027` 或 `pre_process_qssp2027` 中用 `processes_num` 设置本机工作进程数上限。模型和库目录使用绝对路径。QSEIS2027 逐深度写入输入文件和 `group_list.pkl`，运行时按震源深度和距离组组织可合并的任务。QSSP2027 按 `green_lib_info.json` 生成任务。

- 两个动态小网格示例都只有一个震源深度、一批接收深度和一组距离。无论设置多少工作进程，每个示例都只有一个任务。
- 若有两个震源深度，六个接收深度按每批三个分组，距离划为四组，则 QSEIS2027 多深度模式有 `2 × 2 × 4 = 16` 个任务。QSSP2027 一次处理全部距离，只有 `2 × 2 = 4` 个任务。
- 减小批次可降低内存峰值并增加可并行任务数，但会重复部分传播计算。改变批次后，公共深度网格或频谱截断位置可能变化，建议用同一参考结果进行核验。

QSEIS2027 每批最多 500 个深度，每组最多 101 个距离，预处理时检查输入路径 160 个字符的限制。QSSP2027 的求解器输入使用相对于库根目录的路径。

## 单机多进程

预处理后，将串行建库函数替换为 `create_grnlib_qseis2027_parallel` 或 `create_grnlib_qssp2027_parallel`。进程池最多同时运行 `processes_num` 和任务数两者中的较小值。保留主程序入口保护，使 Windows 创建子进程时可以安全导入脚本。

将下面的 QSEIS2027 脚本保存为 `run_local.py`，传入预处理后的库目录。它会跳过已完成的任务，并在建库后检查样值。

```python
from pathlib import Path
import sys

from pygrnwz.create_qseis2027_bulk import (
    check_grnlib_qseis2027,
    create_grnlib_qseis2027_parallel,
)


def main():
    path_green = str(Path(sys.argv[1]).resolve())
    create_grnlib_qseis2027_parallel(
        path_green, check_finished=True, max_retries=2
    )
    problems = check_grnlib_qseis2027(path_green, check_values=True)
    if problems:
        raise RuntimeError("\n".join(problems))


if __name__ == "__main__":
    main()
```

```console
python run_local.py qseis-demo
```

### 估算内存

每个工作进程都需要独立的 Fortran 工作数组。可先测量代表性任务的内存峰值，再以 GiB 为单位设置 `memory_per_job_gb`。

| 后端 | 默认值 | 主要开销 |
| --- | --- | --- |
| QSEIS2027 | `1.4` | 取决于频率、距离、物理量和深度数。频谱缓存按约 1 GiB 分批，贝塞尔函数缓存最多另占 256 MiB。单个深度也可能超过分批目标。 |
| QSSP2027 | `None` | 取决于球谐度容量、接收深度数、时间采样、台站和输出通道。按计划采用的截断设置实测。 |

若估算内存超过可用量，程序会发出 `RuntimeWarning`，在 Linux 上还会考虑可识别的 Slurm 或 cgroup 限额。程序提示合适的进程数，仍按原设置继续运行。可在预处理时降低 `processes_num`，避免因内存不足导致失败。设 `memory_per_job_gb=None` 可关闭预警。

### 重试失败任务

某个后端失败时，其余任务继续执行。首轮结束后，建库函数重算未完成任务，默认 `max_retries=2`，即最多再试两轮。仍有错误时，程序抛出 `RuntimeError` 并列出任务或文件信息。在本地执行中按 Ctrl+C 会停止启动新任务，并终止正在运行的后端进程。

## 多节点 MPI

在各节点安装 `mpi4py`、兼容的 MPI 运行环境以及相同的 Python 包和后端程序。使用所有节点均可按相同绝对路径访问的文件系统，**只做一次预处理**。各 MPI 进程直接调用 `create_grnlib_*_parallel_multi_nodes`，避免在每个 MPI 进程内启动本地进程池。

让 MPI 进程数与第一组的任务数一致。合并接收深度后，这个数可能小于 `processes_num`。QSSP2027 允许额外的进程。对 QSEIS2027，若使用 `single` 以外的模式且分批后第一组的任务数小于 `processes_num`，也允许额外的进程。没有分配到任务的进程会跳过该组。

若 QSEIS2027 第一组恰有 4 个任务，可将下列脚本保存为 `run_mpi.py`，按集群提供的启动方式执行。

```python
from pathlib import Path
import sys

from pygrnwz.create_qseis2027_bulk import (
    create_grnlib_qseis2027_parallel_multi_nodes,
)


if __name__ == "__main__":
    create_grnlib_qseis2027_parallel_multi_nodes(
        str(Path(sys.argv[1]).resolve()), check_finished=True
    )
```

```console
mpiexec -n 4 python run_mpi.py /shared/project/library
```

QSSP2027 可直接调用 `create_grnlib_qssp2027_parallel_multi_nodes`。若要分阶段运行，应先完成 `create_grnlib_qssp2027_spec_parallel_multi_nodes`，再启动 `create_grnlib_qssp2027_func_parallel_multi_nodes`。

启用内存预警时，每个节点由一个进程检查本节点预计内存需求。首轮结束后，各进程汇总并重新分配失败任务，最后由 rank 0 执行收尾与库检查。正式计算前先用小网格检查通信和共享目录。

## 续算与库检查

先检查 `.failed` 和任务日志，排除故障后用 `check_finished=True` 续算。程序核对 `.finished` 标记和输出后跳过已完成的任务。MPI 建库中断后，也可在能访问同一共享目录的单节点上续算。

- **QSEIS2027** 检查波形精度或二进制格式和所需文件。完成标记不记录地球模型和数值参数。更改这些设置时请使用新目录。
- **QSSP2027** 检查频谱参数、接收深度批次及顺序和所需文件。波形任务还检查合成设置和波形文件。首次建库使用 `cal_spec=True`。修改频谱参数后重新预处理并设 `cal_spec=True, check_finished=False` 重建。仅在频谱兼容时使用 `cal_spec=False`。
- **走时表** 有单独的 `check_finished_tpts_table` 选项。QSSP2027 还会比较速度模型和网格。底层 `create_tpts_table(check_finished=True)` 只检查两张表是否存在，模型或网格改变后请重新生成走时表。

`check_grnlib_*` 返回问题列表，空列表表示所查文件和维度符合预期，检查范围包括走时表。`check_values=True` 还会遍历二进制波形，检查 NaN 和无穷大。QSSP2027 的波形库检查不涵盖 `GreenSpec/` 的全部文件。请另行检验[数值收敛性](validation.md)。

{ref}`区域算例脚本 <quick-regional>`的 `--reuse` 选项用于读取已建好的库。为便于复算，建议随[格林函数库](storage.md)保留原始求解器输入、模型、日志、软件版本、进程数、运行时间和文件大小。
