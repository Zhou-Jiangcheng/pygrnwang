# Plan, parallelize and resume builds

Run a [small sequential build](../quickstart.md) first. A worker runs one Fortran job at a time. Multiple receiver depths within a dynamic job can share propagation. Independent jobs can run concurrently.

| Backend | Unit of work | How to scale |
| --- | --- | --- |
| [EDSTAT2027](../backends/edstat2027.md) | One receiver depth per library | Assign independent directories to different processes |
| [QSEIS2027](../backends/qseis2027.md) | One source depth, receiver-depth batch and distance group | Vary `receiver_depth_batch_size` and `N_each_group` |
| [QSSP2027](../backends/qssp2027.md) | One source depth and receiver-depth batch, all distances and moment bases | Vary `receiver_depth_batch_size` |

## EDSTAT2027 · Independent depth directories

For several receiver depths, call `run_edstat2027` once per depth with a separate `path_green` and `receiver_depth_m` in metres. For example, keep surface and 3 km results in `static-z0000/` and `static-z3000/`. The static builder writes fixed filenames, so concurrent calls must use different directories.

To change only the point sources or stations within an existing FULL grid, [read the binary tables](reading.md) with `seek_edstat2027`. Fortran can also reuse the original FULL or SHEAR text tables. Pass `sources` and `receivers_m` to `run_edstat2027` with the same `basis`, omitting `model`, the grids and `receiver_depth_m`. OKADA evaluates each request directly.

An interrupted FULL build needs a new build for that depth. The builder writes `edstat2027.json` only after packing all six tables. Check their [shapes and values](storage.md) before reuse. The process pools, MPI routines and restart flags below apply only to the two dynamic solvers.

## Dynamic jobs and receiver batching

In `pre_process_qseis2027` or `pre_process_qssp2027`, set `processes_num` to the maximum local worker count. Use absolute model and library paths. QSEIS2027 writes per-depth inputs and `group_list.pkl`. The runner combines compatible work by source depth and distance group. QSSP2027 builds its tasks from `green_lib_info.json`.

- The two small dynamic examples each have one source depth, one receiver batch and one distance group. Each has only one job regardless of the worker count.
- With two source depths, six receiver depths in batches of three and four QSEIS2027 distance groups, the multi-depth runner has `2 × 2 × 4 = 16` jobs. QSSP2027 covers the same distances in `2 × 2 = 4` jobs.
- Smaller batches reduce peak memory and create more jobs, but repeat some propagation. Compare against a fixed reference after changing batches because the common depth grid or spectral cutoff can change.

QSEIS2027 allows up to 500 depths per batch and 101 distances per group. Its preprocessor checks a 160-character input-path limit. QSSP2027 uses paths relative to the library root in its solver input.

## Single-node multiprocessing

After preprocessing, replace the sequential call with `create_grnlib_qseis2027_parallel` or `create_grnlib_qssp2027_parallel`. The pool runs at most the smaller of `processes_num` and the number of jobs. Keep the main guard so Windows workers can import the script safely.

Save this QSEIS2027 driver as `run_local.py`. It accepts a prepared library root, skips completed jobs and checks the samples.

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

### Estimate memory

Each active worker needs its own Fortran arrays. Set `memory_per_job_gb` in GiB using the measured peak of a representative job.

| Backend | Default | Main costs |
| --- | --- | --- |
| QSEIS2027 | `1.4` | Frequency, distance, observable and depth arrays. Packed spectra target about 1 GiB per batch and the Bessel cache can use another 256 MiB. A single depth can exceed the target. |
| QSSP2027 | `None` | Degree capacity, receiver depth count, time sampling, stations and selected channels. Measure with the intended truncation settings. |

The builder emits a `RuntimeWarning` if the estimate exceeds available memory, including detected Linux Slurm or cgroup limits. It suggests a worker count and continues with the requested count. Reduce `processes_num` during preprocessing to avoid memory failures. Setting `memory_per_job_gb=None` disables this warning.

### Retry failed jobs

A failed job leaves the other workers running. The builder then retries incomplete jobs for up to `max_retries=2` extra passes by default. Remaining failures raise `RuntimeError` with job or file details. In a local build, Ctrl+C stops new jobs and terminates the running backends.

## Multi-node MPI

Install `mpi4py` and a compatible MPI runtime on each node with the same Python package and solver executables. **Preprocess once** on a filesystem accessible under the same absolute paths on all nodes. Call `create_grnlib_*_parallel_multi_nodes` directly on each rank. Avoid starting a local pool per rank.

Match the number of ranks to the first job group's width. After depth batching, this can be smaller than `processes_num`. QSSP2027 permits extra ranks. QSEIS2027 permits them when batching reduces the first group below `processes_num` in a mode other than `single`. Ranks without a job skip that group.

For a QSEIS2027 grid with four jobs in the first group, save this script as `run_mpi.py` and use the launcher provided by your cluster.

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

For QSSP2027, call `create_grnlib_qssp2027_parallel_multi_nodes` or split the stages. Complete `create_grnlib_qssp2027_spec_parallel_multi_nodes` before starting `create_grnlib_qssp2027_func_parallel_multi_nodes`.

One rank per node checks the node's estimated memory when enabled. After the first pass, all ranks exchange failed tasks and share retries. Rank 0 finishes the build and checks the library. Test communication and shared paths on a small grid before scaling up.

## Resuming a calculation

Inspect `.failed` and the job log. Correct the cause, then rerun with `check_finished=True` to skip tasks with valid `.finished` markers and outputs. A shared MPI build can also be resumed with a single-node builder.

- **QSEIS2027** checks waveform precision or binary format and required files. The completion marker does not identify the Earth model or numerical settings. Choose a new library when changing them.
- **QSSP2027** checks the spectral inputs, ordered receiver batch and files. A waveform run also checks synthesis settings and traces. Use `cal_spec=True` for a first build. After changing spectral parameters, repeat preprocessing and rebuild with `cal_spec=True, check_finished=False`. Use `cal_spec=False` only with compatible spectra.
- **Arrival tables** have a separate `check_finished_tpts_table` option. QSSP2027 also compares the velocity model and grid. Low-level `create_tpts_table(check_finished=True)` checks only that both files exist. Regenerate the tables after changing the model or grid.

The `check_grnlib_*` functions return a list of problems. An empty list confirms the expected files and dimensions, including the travel-time tables. `check_values=True` also reads binary waveforms for NaN or infinite values. The QSSP2027 waveform check does not validate every file in `GreenSpec/`. Check [numerical convergence](../validation.md) separately.

The {ref}`regional scripts <quick-regional>` use `--reuse` to read a completed library. For a reproducible run, keep the original solver inputs, model, logs, software versions, worker count, timings and file sizes with the [library](storage.md).
