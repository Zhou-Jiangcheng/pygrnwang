# Reading, synthesis and caching

For static calculations in a layered elastic half-space, we recommend [EDGRN and EDCMP](../backends/edgrn_edcmp.md). For dynamic calculations, we recommend [QSEIS2027](../backends/qseis2027.md) for a layered half-space and [QSSP2027](../backends/qssp2027.md) for a spherical Earth.

QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020 and QSSP2020 are **not recommended** for new dynamic calculations. Their interfaces remain available for existing libraries.

Most dynamic readers share geometry, sampling, filtering and time-window arguments. Their tensor layouts and native time origins differ. Read each function's Notes before combining results.

With `only_seismograms=False`, the dynamic `seek_*` functions return **seven values**. `first_p` and `first_s` remain `None` unless `shift=True`; nearest-grid metadata can differ from the geometry used for interpolation. EDCMP readers return static arrays and normalize the mechanism magnitude.

## 2027 readers

Use `read_syn("qseis2027", ...)` or `read_syn("qssp2027", ...)` with the same geometry as `seek_qseis2027` or `seek_qssp2027`. For repeated moment tensors, `pygrnwang.read_qssp2027.GridGFCache` retains blocks by geometry and observable. `synthesize_from_cache` returns an array indexed by mechanism, component and sample, plus nearest-node arrival metadata. `seek_basis_qssp2027` gives independent basis rows. `seek_raw_qssp2027` preserves the full RTP column order.

The 2027 readers return `numpy.float32` waveforms, including raw records, interpolated traces, cached basis blocks and synthesized results. With `only_seismograms=False`, the first item holds the float32 traces. Arrival and geometry metadata keep their original conventions. Compute residuals and norms in float64 to avoid underflow when squaring small unit-moment strains.

The [reading guide](../guides/reading.md) demonstrates a single query and an interpolated query. Single-query readers default to the nearest node. The QSSP2027 cache helper `synthesize_from_cache` defaults to trilinear interpolation. Set `interpolate_type` explicitly when comparing the two.

### Compare two focal mechanisms

After building the [QSSP2027 first library](../first-library.md), vary the
strike from 30° to 60° at the same receiver. Using the same cache lets both
mechanisms share the basis traces. The result has two mechanisms, three
ENU displacement components in metres and 32 samples per component.

```python
from pathlib import Path
from pygrnwang.read_qssp2027 import GridGFCache, synthesize_from_cache

cache = GridGFCache(str(Path("qssp-demo").resolve()), max_blocks=4)
waveforms, arrivals = synthesize_from_cache(
    cache, event_depth_km=10, receiver_depth_km=3, az_deg=37, dist_km=300,
    focal_mechanisms=[[1e15, 30, 45, 90], [1e15, 60, 45, 90]],
    srate=0.25, output_type="disp", rotate=True, interpolate_type=0,
)
assert waveforms.shape == (2, 3, 32)
```

### QSEIS2027

```{eval-rst}
.. autofunction:: pygrnwang.read_qseis2027.seek_qseis2027
```

### QSSP2027

```{eval-rst}
.. autofunction:: pygrnwang.read_qssp2027.seek_qssp2027

.. autofunction:: pygrnwang.read_qssp2027.seek_raw_qssp2027

.. autofunction:: pygrnwang.read_qssp2027.seek_basis_qssp2027

.. autofunction:: pygrnwang.read_qssp2027.synthesize_qssp2027

.. autoclass:: pygrnwang.read_qssp2027.GridGFCache

.. autofunction:: pygrnwang.read_qssp2027.synthesize_from_cache
```

## read_syn

```{eval-rst}
.. autofunction:: pygrnwang.read_syn.read_syn
```

## Static sources and finite faults

[Static and dynamic finite faults](../backends/finite-fault.md) share the same source records. EDSTAT2027 returns a static field and a null time axis. QSEIS2027 and QSSP2027 return time series.

```{eval-rst}
.. autofunction:: pygrnwang.edstat2027.seek_edstat2027
```

```{eval-rst}
.. autofunction:: pygrnwang.finite_fault.synthesize_finite_fault
```

## read_edcmp

```{eval-rst}
.. autofunction:: pygrnwang.read_edcmp.seek_edcmp2
```

```{eval-rst}
.. autofunction:: pygrnwang.read_edcmp.seek_edcmp2_bulk
```

## read_qseis2025

```{eval-rst}
.. autofunction:: pygrnwang.read_qseis2025.seek_qseis2025
```

## read_qseis06

**Deprecated backend: QSEIS06.** Use the QSEIS2027 reader with a new QSEIS2027 library and revalidate the results.

```{eval-rst}
.. autofunction:: pygrnwang.read_qseis06.seek_qseis06
```

## read_qseis06_diff

**Deprecated backend: QSEIS06.** Its strain-rate and stress-rate readers are deprecated. Use QSEIS2027 direct tensor outputs with a newly built and validated library for new calculations. The generic convert_strain2stress utility below is not deprecated.

This is an advanced historical workflow. It requires a dedicated perturbation
library. Each component can be binary or ASCII. Check the historical
azimuthal rotation convention in the docstrings before comparing tensors.
The QSEIS2027 manual describes directly computed strain and stress.

```{eval-rst}
.. autofunction:: pygrnwang.read_qseis06_diff.seek_qseis06_strain_rate_diff
```

```{eval-rst}
.. autofunction:: pygrnwang.read_qseis06_diff.seek_qseis06_stress_rate_diff
```

```{eval-rst}
.. autofunction:: pygrnwang.read_qseis06_diff.convert_strain2stress
```

## read_spgrn2012

**Deprecated backend: SPGRN2012.** Use the QSSP2027 reader with a new QSSP2027 library. Revalidate parameter choices, time alignment and results.

```{eval-rst}
.. autofunction:: pygrnwang.read_spgrn2012.seek_spgrn2012
```

## read_spgrn2020

```{eval-rst}
.. autofunction:: pygrnwang.read_spgrn2020.seek_spgrn2020
```

```{eval-rst}
.. autoclass:: pygrnwang.read_spgrn2020.GridGFCache
```

```{eval-rst}
.. automethod:: pygrnwang.read_spgrn2020.GridGFCache.get_block
```

```{eval-rst}
.. automethod:: pygrnwang.read_spgrn2020.GridGFCache.time_series
```

```{eval-rst}
.. automethod:: pygrnwang.read_spgrn2020.GridGFCache.tpts_table
```

```{eval-rst}
.. autofunction:: pygrnwang.read_spgrn2020.synthesize_from_cache
```

## read_qssp2020

```{eval-rst}
.. autofunction:: pygrnwang.read_qssp2020.seek_qssp2020
```

## read_by_qssp

```{eval-rst}
.. autofunction:: pygrnwang.read_by_qssp.read_by_qssp
```

## read_green_info_spgrn

```{eval-rst}
.. autofunction:: pygrnwang.read_green_info_spgrn.read_green_info_spgrn
```

## read_tpts_table

```{eval-rst}
.. autofunction:: pygrnwang.read_tpts_table.read_tpts_table
```

## utils

```{eval-rst}
.. autofunction:: pygrnwang.utils.read_tpts_table
```
