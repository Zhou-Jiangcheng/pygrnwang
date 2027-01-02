# Prepare an Earth model

Use the same physical model for Green's functions, material normalization and
travel times. A model filename in one step does not override all other steps.

## Static model for EDSTAT2027

Pass an array to `run_edstat2027(model=...)` for FULL or SHEAR. Each row contains **depth in m, P and S speeds in m/s, density in kg/m³**. Supply 2–1000 rows starting at the surface, with nondecreasing depths and positive speeds and density. Repeat a depth at a material discontinuity. The last material extends downwards as a half-space.

The {ref}`static example <quick-edstat>` uses two materials. Converting a dynamic model requires a solid profile, the first four numeric columns multiplied by 1000 and no attenuation columns. For OKADA supply only the two Lamé constants in Pa. Static calculations use no TauP model.

## Dynamic models for QSEIS2027 and QSSP2027

The dynamic preprocessors accept `path_nd` containing six numeric columns:

```text
depth_km  vp_km_s  vs_km_s  density_g_cm3  Qp  Qs
```

Repeated depths represent discontinuities: rows above/below give the material
on each side. Preserve depth order and named boundaries such as `mantle`,
`outer-core` and `inner-core` where the TauP format uses them. Do not add
arbitrary prose, extra columns or headings: the conversion helpers distinguish
numeric rows from one-word boundary labels.

The {ref}`quickstart <quick-model>` uses the AK135-FC velocities and
densities distributed with the package. The example sets `Qp=600` and
`Qs=300` throughout the model. Use the original depth-dependent Q values
when you need to reproduce AK135-F attenuation.

After preparing `ak135-demo.nd`, verify the six columns and depth order
before passing this file to either QSEIS2027 or QSSP2027.

```python
from pathlib import Path

import numpy as np
from pygrnwz.utils import read_nd

path_nd = str(Path("ak135-demo.nd").resolve())
model = read_nd(path_nd, with_Q=True)
if not len(model) or not np.isfinite(model).all():
    raise ValueError("Empty model or non-finite material values")
if np.any(np.diff(model[:, 0]) < 0):
    raise ValueError("Depths must be nondecreasing")
print(model.shape, model[0], model[-1])
```

Resolve `path_nd` and `path_green` to absolute paths before launching a
backend. Some low-level calls change the current working directory, so
relative paths can fail after the first job starts.

## Extent and row selection

QSEIS2027 models a layered half-space with optional Earth flattening.
Its quickstart example uses the first 24 numeric
rows, ending at 809.5 km. QSSP2027 models a radially layered sphere and
uses the full Earth model in the example.

`earth_model_layer_num` counts numeric rows, including both sides of a
discontinuity. Leave it at `None` to use all rows. To check the lower
boundary and row count, inspect `grn.inp` for QSEIS2027 or
`qssp2027_model.dat` for QSSP2027. Selecting fewer rows for propagation
does not truncate the separate `noQ.nd` travel-time model.

Zero shear velocity represents fluid. For a shear dislocation,
choose a solid source layer with a positive shear modulus.
Strain-to-stress conversion also needs the intended receiver-layer material.

## Material values

`read_material_nd(model_name, depth)` returns
`[depth, vp, vs, density]` at or just below the requested depth. It recognizes
`ak135fc` or a **four-column** model filename, a different model-name
convention from TauP. Pass the generated `noQ.nd`, not the six-column
propagation input. `read_nd` checks each numeric row for four columns by
default. Use `with_Q=True` for a six-column model.

For solid material in these units,

$$
\mu=\rho v_s^2\,10^9,\qquad
\lambda=\rho(v_p^2-2v_s^2)\,10^9
$$

give Pa. Use source-layer material for slip-to-moment conversion and receiver-layer
material for local strain-to-stress conversion. At an interface, choose the
physically relevant side explicitly.

## Travel-time input

Preprocessing writes `noQ.nd` by removing attenuation columns. Java reads
this model directly; ObsPy builds an adjacent `.npz`, requiring a writable
model directory. `taup_create_npz_file` returns a path usable by the active
backend: `.nd` for Java, `.npz` for ObsPy.

Prepare the model before starting workers. Regenerate travel-time tables
when the velocity model or distance grid changes. QSSP2027 checks these
inputs before reusing tables. The low-level `create_tpts_table` helper
checks only that both files exist. See [TauP](taup.md) and [resuming](parallel.md#resuming-a-calculation).

## Before scaling up

1. Build a [small dynamic library](../quickstart.md) and record the grid and settings.
2. Substitute your model in a new directory and inspect `grn.inp` or
   `qssp2027.inp` and `qssp2027_model.dat`.
3. Calculate a few P/S times at the intended depths and distances; check
   finite arrivals for the phases the reader will use.
4. Build one source/receiver pair and check units, shape and a known arrival
   or limiting case before expanding the grid.
