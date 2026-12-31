# 并行建库、重试与续算

建议先跑通一个串行示例，确认模型、物理量和时间轴，再扩大网格。
并行建库把独立的 Fortran 任务分配给多个进程。单个求解任务仍由一个后端进程执行，
计算精度由模型和数值参数决定。

## 单机多进程

1. 按[后端指南](backends.md)调用相应的 `pre_process_*` 函数，设定 `processes_num`。
   QSEIS 预处理会写入任务列表。QSSP2027 按 `green_lib_info.json` 中的震源深度与接收深度批次生成任务。先把模型与输出目录转换为绝对路径，部分底层调用会改变当前工作目录。
2. 将串行建库函数换成对应的 `create_grnlib_*_parallel`。进程池同时运行的任务数最多为
   `processes_num` 与待执行任务数中的较小值。
3. 检查建库结果，再读取波形。独立运行的两个脚本请使用不同的任务目录。

按[入门示例](first-library.md)完成 QSEIS2027 预处理后，可将下面的脚本保存为 `run_local.py`。
脚本接受库根目录，默认直接生成二进制波形，运行后检查样值。
Windows 创建子进程时会重新导入脚本，建库调用应置于主程序入口保护之内。

```python
from pathlib import Path
import sys

from pygrnwang.create_qseis2027_bulk import (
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

新目录需先有预处理生成的输入及任务列表。若沿用入门脚本的 `processes_num=1`，本例仍只开一个工作进程。
应根据任务类型评估可并行数量。

| 后端 | 可分配的任务 |
| --- | --- |
| QSEIS06 | 震源深度、接收深度及距离分组。每组最多 101 个距离 |
| QSEIS2027、QSEIS2025 | 震源深度、接收深度批次及距离分组。每组最多 101 个距离 |
| QSSP2027 | 每个震源深度和接收深度批次构成一个任务，同一次求解覆盖全部距离及矩张量基。减小批次可降低单个任务的内存用量并增加可并行任务数，但会重复部分传播计算 |
| SPGRN2012、SPGRN2020 | 每对震源与接收深度为一个任务，单一深度组合增加进程无益 |
| QSSP2020 | 频谱按深度组合分配。时域阶段每个组合再拆为六个矩张量基底任务 |
| EDGRN2、EDCMP2 | EDGRN2 按接收深度计算表格，EDCMP2 按深度组合和震源基底分配 |

QSEIS 预处理会检查 160 字符的路径长度限制，路径过长时抛出 `ValueError`。QSSP2027 生成的求解器输入使用相对于库根目录的路径。
使用较短的库根目录，并留意任务分组及距离数限制。

### 估算内存

每个工作进程都需要自己的 Fortran 工作数组。下表中 `memory_per_job_gb` 的单位是 GiB，
用于启动前的内存估算。静态数组即使在小网格下也可能占用较多内存。

| 后端 | 每进程参考用量 | 默认 `memory_per_job_gb` |
| --- | ---: | ---: |
| QSEIS06 | 约 0.7 GiB | 0.75 |
| QSEIS2027、QSEIS2025 | 随频率、距离、输出分量和批内深度数变化 | 1.4 |
| EDCMP2 | 约 0.95 GiB | 1.0 |
| EDGRN2 | 约 10 MiB | 0.05 |
| SPGRN2012、SPGRN2020、QSSP2020、QSSP2027 | 随输入动态分配 | `None` |

[QSEIS2027](qseis2027.md) 和 QSEIS2025 动态分配主要数组。频谱缓存约按 1 GiB 分批，贝塞尔函数缓存最多 256 MiB。
还需计入积分、逆变换和其他工作数组。1.4 GiB 是启动前的估算参考值，实际峰值可能更高。
可减小 `receiver_depth_batch_size` 或 `N_each_group`，并根据代表性任务的实测峰值调整预警参数。

当预计内存超过可用量时，程序发出 `RuntimeWarning`，提示目前可容纳的最大进程数。
Linux 上还会考虑可识别的 Slurm 或容器 cgroup 限额。警告后计算继续，进程数不会自动调低。
内存不足时请降低预处理中的 `processes_num`，并为系统与 Python 留出余量。
球形后端可先测量一个代表性任务的峰值，再把相应的 GiB 数传给 `memory_per_job_gb`。
设为 `None` 会跳过这项预警。

### 重试与中断

某个后端无法启动、被系统终止或输出不完整时，其余任务继续执行。
首轮结束后，建库函数按原并发上限重算失败任务，默认 `max_retries=2`，即最多再尝试两轮。
仍有错误时，程序抛出 `RuntimeError`，列出未完成任务、日志信息或不完整的文件。
在本地执行中按 Ctrl+C 会停止启动新任务，并终止正在运行的后端进程。

## 多节点 MPI

集群需安装 `mpi4py` 和兼容的 MPI 运行环境。所有节点都应能在相同的绝对路径访问共享库目录，
并已安装相同的 Python 包、后端可执行文件和运行依赖。

**启动 MPI 前只做一次预处理。** 使用 `create_grnlib_*_parallel_multi_nodes`，
避免在每个 MPI 进程内再启动本地进程池。一般要求 MPI 进程总数与预处理后第一组的任务数一致。
任务少时，这个数可能小于 `processes_num`。QSEIS2027 和 QSEIS2025 合并接收深度后若任务数少于进程数，多余的进程会空闲。最后一组任务较少时，没有分配到任务的进程会跳过该组。

下面的 `run_mpi.py` 适用于已预处理好的 QSEIS2027 库。假设第一组恰有 4 个任务，
可按下方命令启动，实际提交方式以集群的 `mpiexec`、`srun` 和调度配置为准。

```python
from pathlib import Path
import sys

from pygrnwang.create_qseis2027_bulk import (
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

每个 MPI 进程同一时刻运行一个后端任务。每个节点由一个进程检查本节点的预计内存需求。
各进程完成首轮后汇总失败任务，再分配给全部进程重试，重试次数由 `max_retries` 控制。
最后由 rank 0 执行相应的建库收尾与完整性检查。

- **QSSP2027** 可用 `create_grnlib_qssp2027_parallel_multi_nodes` 一次完成建库。若分阶段执行，先运行 `create_grnlib_qssp2027_spec_parallel_multi_nodes`，成功后再运行 `create_grnlib_qssp2027_func_parallel_multi_nodes`。两个 2027 后端默认直接写二进制波形。
- **QSSP2020** 的频谱与时域分组分别保存在 `group_list_spec.pkl` 和 `group_list_func.pkl`。
  先运行 `create_grnlib_qssp2020_spec_parallel_multi_nodes`，成功后再运行
  `create_grnlib_qssp2020_func_parallel_multi_nodes`。两阶段允许进程数超过各自首组宽度，
  多出的进程在首轮空闲，可参与重试。全部任务结束后，若要生成二进制库，由单个进程调用
  `convert_pd2bin_qssp2020_all` 一次。
- **SPGRN** 的 rank 0 将实际距离和样本数写入元数据。SPGRN2012 还会生成 Python 读取所需的 P、S 走时表。
- **QSEIS06、EDCMP2** 的 MPI 流程保留 ASCII 输出。如需二进制库，分别调用
  `convert_pd2bin_qseis06_all` 和 `convert_pd2bin_edcmp2_all`。QSEIS2025 则支持在收尾阶段自动转换。

本地串行示例与文档构建无法验证多节点通信和集群配置，首次提交时请先用小网格检查两者。

## 续算与库检查

`check_finished=True` 根据 `.finished` 标记和输出文件判断能否跳过任务。具体检查因后端而异。

- QSEIS2027 检查日志中的波形精度或二进制格式，以及任务所需的输出文件。完成标记不记录模型和数值参数。
- QSSP2027 核对频谱参数、接收深度批次及其顺序、所需文件。波形任务还会核对合成参数与波形文件。早于频谱修订版 3 的自动估算或自适应库应重新预处理，并设 `cal_spec=True, check_finished=False` 重建。详见[建库接口](api.md)。

后端执行失败时，请查看 `.failed` 和求解器日志。仅凭目录中已有文件无法确定上次计算是否成功。若出现内存不足、路径过长等错误，先排除原因，再用 `check_finished=True` 续算。
MPI 中断后，也可在能访问原目录的单节点上调用本地并行建库函数补算。

`check_grnlib_*` 返回问题列表，空列表表示所查文件完整。检查范围通常包括预处理指定的所有任务、
读取所需的二进制文件大小或 ASCII 表格完整性，以及相应的走时表。
支持 `check_values=True` 的接口还会遍历二进制格林函数，检查 NaN 和无穷大。
这会增加磁盘读取量。SPGRN 和 QSSP 的读取库检查不涵盖 `GreenSpec/` 中全部频谱的兼容性。

### 哪些设置变化后需要重算

- 仅在模型、网格、时窗、采样、震源、输出量及求解设置一致时复用原结果。
  更改这些设置时优先使用新目录，或明确重建受影响的阶段和元数据。
- QSSP 新库使用 `cal_spec=True`。`cal_spec=False` 需要已有兼容频谱。
  SPGRN 用 `cal_gf=1` 计算或更新频谱，用 0 复用兼容频谱。模型和频谱采样等设置改变后需重新计算频谱。
- 部分预处理函数另有 `check_finished_tpts_table`。`create_tpts_table(check_finished=True)`
  只检查两张表是否存在。QSSP2027 预处理还会比较速度模型和网格。模型或网格改变后应重新生成走时表。
- 教程的 `--reuse` 用来从已完成的库重新读取结果，另写 `summary-reuse.json` 并保留原有 `summary.json`。
  若大规模任务中断，应使用建库接口的续算参数，并保留原始输入与未完成任务的日志。

## 保存运行记录

建议记录主机平台、Python 与依赖版本、包和后端版本、并发数、运行时间和输出大小。
保留输入模型、实际生成的求解器输入、摘要和日志。清理 ASCII 中间文件前，先核对文件数量和读取结果。
更多细节见[文件与存储](storage.md)、[常见问题](troubleshooting.md)和 [Python 接口](api.md)。
