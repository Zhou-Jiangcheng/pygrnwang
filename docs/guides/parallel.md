# Parallel execution and resuming

Run the sequential tutorial first, then enlarge the calculation. Parallel
workers distribute independent backend jobs; they do not change the physical
resolution or compute a single backend solve across multiple Python cores.

## Single-node multiprocessing

Preprocessing records `processes_num`. QSEIS stores the task list on disk.
QSSP2027 creates tasks from the source depths and receiver batches in `green_lib_info.json`. Corresponding
`create_grnlib_*_parallel` functions use a process pool to execute those
jobs. Select a worker count that fits both CPU and memory: each Fortran
process has its own working arrays and can be memory-intensive.

### Memory

EDCMP2 uses about 0.95 GiB per process.
QSEIS2027 dynamically sizes the main arrays by frequencies, distances,
selected components and receiver depths. The packed spectrum uses batches
of about 1 GiB at most, and the Bessel cache holds up to 256 MiB. Other
working arrays add to this total. Adjust `memory_per_job_gb` to a measured
peak or reduce `receiver_depth_batch_size` or `N_each_group` when needed.

Parallel builds issue a `RuntimeWarning` when the estimated memory for
all active workers exceeds available memory. The default `memory_per_job_gb`
is 1.4 GiB for QSEIS2027 and 1.0 GiB for
EDCMP2. On Linux the estimate accounts for detected Slurm or container cgroup limits.
The warning gives the largest worker count that fits. The run goes on: jobs
that run out of memory fail and are computed again after the others (see
below). To avoid those retries, reduce `processes_num` in the preprocessor.
`memory_per_job_gb=None` skips the warning. EDGRN2 needs about 10 MiB per
process. QSSP2027 allocates its arrays from the input. Its warning is
off by default. Pass the peak memory of one job as `memory_per_job_gb`
to enable it.

### Failed jobs, retries and Ctrl+C

A failed job does not stop the others, for example a job the operating
system killed or refused to start for lack of memory. After all jobs ran,
the builders compute the jobs that did not complete again, with the same
worker count, up to `max_retries=2` times. They then check the library and
raise `RuntimeError` listing the jobs that still fail, with their logs, and
the incomplete files. Ctrl+C stops the run at once: no new job starts and
the running backend processes are killed.

Check an existing library with the matching `check_grnlib_*` function.
Run this example from the working directory of the [first library](../first-library.md).

```python
from pathlib import Path
from pygrnwang.create_qseis2027_bulk import check_grnlib_qseis2027

path_green = str(Path("qseis-demo").resolve())
problems = check_grnlib_qseis2027(path_green, check_values=True)  # [] when complete
```

Each check requires every file the readers use, for every prepared job, in
binary form with the expected size or as complete ASCII output, and the
travel-time tables where the backend has them. `check_values=True` also
reads the binary files and reports NaN or infinite values.

Keep paths short. The QSEIS preprocessors check a 160-character path limit
and accept at most 101 distances per group (`N_each_group`). QSSP2027 uses
paths relative to the library root in its generated solver input.

Keep the calculation driver under `if __name__ == "__main__":`.
This is required for Windows spawning and makes scripts portable. Use
absolute model and output paths because low-level calls can change working
directories. Do not share one job directory between simultaneous independent
runs.

For [QSEIS2027](../backends/qseis2027.md), each task handles
one source depth, one distance group and one receiver-depth batch.
For [QSSP2027](../backends/qssp2027.md) each task handles one source depth,
one receiver-depth batch and the entire distance grid. The solver evaluates
all moment bases together. With one source and all receivers in a single batch,
QSSP2027 has only one job. Smaller batches reduce memory use and increase the
number of jobs, but repeat some propagation work.

Both [first-library examples](../first-library.md) use one source depth,
one receiver batch and one distance group. Increasing `processes_num`
alone cannot speed up these single-job runs.

## Multi-node MPI

MPI is optional. Install `mpi4py` and an MPI runtime compatible with the
cluster, and launch a dedicated driver with the site’s launcher.
A scheduler may require `srun` or other
site-specific allocation flags.

Use the `create_grnlib_*_parallel_multi_nodes` API, not the multiprocessing
API inside every MPI rank. Preprocess **once** before launching ranks, on
a filesystem visible with the same absolute paths on all nodes. Every node
needs the package, backend binaries and their runtime libraries.

The MPI routines associate ranks with the precomputed task groups. Match
the number of ranks to the size of the first group, which may be smaller
than requested `processes_num` when there are few jobs. Do not independently
rerun preprocessing on every rank.

For a preprocessed QSEIS2027 library with four jobs in the first group,
save this driver as `run_mpi.py` and substitute the shared library path.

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

QSSP2027 supports a single `create_grnlib_qssp2027_parallel_multi_nodes` run
or separate spectrum and waveform stages. For separate stages, finish
`create_grnlib_qssp2027_spec_parallel_multi_nodes` before starting
`create_grnlib_qssp2027_func_parallel_multi_nodes`. Both 2027 solvers write
binary waveforms directly by default. For bulk EDCMP queries, run
`convert_pd2bin_edcmp2_all` once after all ranks finish.

Every rank runs one backend process at a time. Before any job starts, one
rank per node warns when the ranks of its node may need more than the
available memory (`memory_per_job_gb`); the run goes on. A failed job does not stop the
others; after all ranks finish, the jobs that did not complete are shared
among the ranks and computed again, up to `max_retries` times. Rank 0
checks the library and raises `RuntimeError` if it is incomplete.
QSSP2027 MPI functions
accept more ranks than the group width; the extra ranks help with retries.
Multi-node MPI is not validated by the local tutorial runs or ordinary
documentation builds.

## Resuming a calculation

`check_finished=True` skips completed tasks after checking their `.finished`
markers and outputs. The checks depend on the solver.

- QSEIS2027 checks the waveform precision or binary format recorded by the
  solver and the files required for each task. The marker does not identify
  the model or numerical settings. Use a new library if those change.
- QSSP2027 checks the spectrum settings, ordered receiver batch and required
  files. Waveform jobs also check the synthesis settings and output files.
  If an input changes, repeat preprocessing. For automatic or adaptive
  spectra created before spectral revision 3, rebuild with `cal_spec=True`
  and `check_finished=False`. See [upgrading a library](../api/builders.md).

Inspect the job log and `.failed` after a failure. A completed task still
needs checks for finite values and numerical convergence.

After a builder raised `RuntimeError`, fix the cause (for example reduce
`processes_num` if jobs ran out of memory) and rerun with
`check_finished=True` to compute only the unfinished jobs; an MPI build can
also be completed with the local parallel builder on one node.

Reuse only with identical model, grids, time window, sampling, source
function, enabled observables and solver settings. After changing any of
these, use a new output directory or deliberately rebuild the affected
stages. Do not preserve stale metadata with newly generated Green's files.

For QSSP2027, use `cal_spec=True` for the first build and after changing
the spectral model or sampling. Set `cal_spec=False` only when compatible
spectra are already available.

Travel-time tables have a separate `check_finished_tpts_table` setting
where exposed. QSSP2027 also compares the velocity model and grid before
reusing the tables. The low-level `create_tpts_table(check_finished=True)`
checks only whether both files exist. Regenerate them after model or grid changes.

The tutorial scripts' `--reuse` mode reuses a completed tutorial library
and regenerates its saved results through the documented reader path,
writing `summary-reuse.json` while preserving `summary.json`.
Use the backend completion flags in your own driver for interrupted large
calculations; keep the original generated inputs and inspect incomplete jobs.

## Record a useful run

Save the host/platform, Python/package/dependency versions, worker count,
backend elapsed time, resulting bytes, input model and exact generated
files. The tutorials write `summary.json` with reproducibility and array
checks. For a production grid, also retain backend logs and review completed
file counts before deleting intermediate ASCII results.
