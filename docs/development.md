# Check your installation

## Confirm the package and function signature

Run this in the Python environment you use for calculations. If Python
reports an unexpected argument, compare the installed function signature
with the [reader reference](api/readers.md).

```python
from inspect import signature

import pygrnwang
from pygrnwang.read_syn import read_syn

print(pygrnwang.__version__, pygrnwang.__file__)
print(signature(read_syn))
```

If the path points to an older copy, activate the intended environment,
leave the old source directory and run the check again. See the
[installation guide](installation.md) for compiler and executable paths.

## Check the solver and the output

Build a small library in an empty directory using the
[QSEIS2027 stress or QSSP2027 displacement example](first-library.md).
Check the solver log, the requested depths and distances, the time axis
and the component order. Check that the samples are finite and that the
waveform is nonzero for the example source.

If the build stops, locate the first error in the solver log and see
[troubleshooting](guides/troubleshooting.md). For a new Earth model or
frequency band, check convergence using the
[QSEIS2027](backends/qseis2027.md) or [QSSP2027](backends/qssp2027.md) manual.
