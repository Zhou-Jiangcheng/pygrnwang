# EDSTAT2027 · Static deformation

One executable reads one configuration and computes displacement, strain, stress and tilt in an isotropic, horizontally layered elastic half-space. The layered solver combines the EDGRN propagator and EDCMP source summation of [Wang, Lorenzo-Martín and Roth (2003)](https://doi.org/10.1016/S0098-3004%2802%2900111-5). It supports a general **symmetric** moment tensor, including volume change, and independent body forces.

{ref}`Quickstart <quick-edstat>` · [Python](#edstat-python) · [Standalone Fortran](#edstat-fortran) · [Mathematical derivation](edstat2027-derivation.md) · [Finite faults](finite-fault.md)

```{toctree}
:hidden:
:maxdepth: 2

Mathematical derivation <edstat2027-derivation>
```

## Choose the calculation

| Header | Use |
| --- | --- |
| `EDSTAT2027 RUN FULL` | Build six unit-response tables and sum any mixture of MT, FORCE and BOTH points. |
| `EDSTAT2027 RUN SHEAR` | Build three potency tables and sum point, line and rectangular shear dislocations. |
| `EDSTAT2027 RUN OKADA` | Calculate dislocations in a homogeneous half-space with the analytical solution. No tables are needed. |

For FULL and SHEAR, replace RUN by BUILD to end after the velocity model. With SYNTH, retain the directory line, omit the grid and model, and continue at the receiver layout. Use the same directory and basis as the preceding build. One run has one receiver depth. Use a separate working directory for each library and for concurrent runs. All paths are relative to the working directory. Create directories before running. Named output files are replaced.

(edstat-python)=
## Build and read a library in Python

Run this example from an installation that includes the EDSTAT2027 executable. To build only, omit both sources and receivers. To reuse the text tables with Fortran, omit the model and all grid parameters. To read the memory-mapped binary library, call `seek_edstat2027`. It accepts the same sources and receivers without launching Fortran.

The Python FULL build retains the six tables `edgrn.mss`, `edgrn.mds`, `edgrn.mcl`, `edgrn.iso`, `edgrn.fz`, `edgrn.fx` for standalone reuse. It also stores one float32 NumPy array per table, indexed by source depth, radius and field, with a shared `edstat2027.json` header. The reader accumulates in double precision and returns float32.

**Rebuild static libraries.** Update or recompile EDSTAT2027 and pass the original model, distance grid, source-depth grid and receiver depth to `run_edstat2027` in a fresh directory. The packer checks all six FULL text tables for `# EDSTAT2027 quadrature 2` and writes `"quadrature_revision": 2` to `edstat2027.json`. Direct reads of unverified libraries issue a warning.

**Check the far field.** Compare `sampling_rate=12` and `sampling_rate=16` (the Python default) on the same grid. Examine signed $r^3\sigma$ for moments and $r^2\sigma$ for forces. Refine the spatial grids separately. Raising the sampling factor alone cannot reliably remove spikes from the old interpolation scheme. See the [derivation and far-field test](edstat2027-derivation.md).

This example compares a direct calculation with a table lookup and then uses the same library to synthesize stress on a finite fault.

```{literalinclude} ../../examples/edstat2027.py
:language: python
```

(edstat-fortran)=
## Run the standalone Fortran program

Save the input below as `edstat2027.inp` and run `edstat2027 edstat2027.inp` or supply the input filename on standard input. In a FULL calculation the order is as follows.

1. Give the header and a quoted table directory ending in a slash. For RUN or BUILD specify receiver depth, the radial grid and the source-depth grid, each grid as count, minimum and maximum. Then specify the wavenumber sampling parameter and the model row count. Each model row contains index, depth, P speed, S speed and density in SI. Repeat a depth to represent a discontinuity. The last material extends to infinity.
2. For RUN or SYNTH, layout 0 takes the receiver count then north/east pairs in parentheses. Layout 1 takes a count and two endpoints. Layout 2 takes two rows giving count, minimum and maximum, first north and then east. Supply the output directory, four binary switches and four names in displacement, strain, stress, tilt order.
3. Give `POINTS n` and one row per point. `MT` takes N, E, D in metres then NN, NE, ND, EE, ED, DD in N m. `FORCE` takes the same position followed by north, east and down forces in N. `BOTH` takes the position once, then the six moments followed by the three forces. A positive down component acts into the Earth.

SHEAR replaces the POINTS block by a count and rows containing index, slip, north, east, depth of the upper corner, length, width, strike, dip and rake. Use metres and degrees. Integrated slip is in square metres for a line and cubic metres for a point. For OKADA replace the table directory, grids and model by one row giving receiver depth and the two Lamé constants in Pa. Retain the same receiver, output and dislocation blocks. The analytical route handles dislocations only. Use a constant elastic model in FULL for moments and forces in a uniform half-space.

```{literalinclude} ../../fortran_src_codes/edstat2027_src/edstat2027.inp
:language: text
```

(edstat-storage)=
## Output components, storage and grid limits

The standalone program uses north, east and down. The [finite-fault function](finite-fault.md) `synthesize_finite_fault` accepts a FULL binary library, positions in km and NED input moments. It returns ENU vectors and symmetric tensors in EE, EN, EU, NN, NU, UU order. The direct Python function `seek_edstat2027` retains the native units and axes.

FULL uses `edgrn.mss`, `edgrn.mds`, `edgrn.mcl`, `edgrn.iso`, `edgrn.fz` and `edgrn.fx`. SHEAR uses `edgrn.ss`, `edgrn.ds` and `edgrn.cl`. Cover every source cell and receiver pair. In SHEAR, out-of-range contributions can be skipped with a warning and a coincident axial node can be replaced by the first nonzero radial sample. Avoid interpreting that sample as a point-source limit. FULL rejects interpolation through a singular node.

The Python builder accepts 2–10000 radial nodes for either table type. In standalone Fortran, use 2–10001 radial nodes for FULL or 2–10000 for SHEAR and 2–402 source depths. The model accepts 2–1000 rows, starting at the surface. Specify depth in m, velocities in m/s and density in kg/m³. Fortran approximates a layer with nonpositive S speed by an elastic solid with $V_s=0.01V_p$. The Python builder expects positive velocities. Use at most 500000 receivers and 1000 dislocation rectangles. SHEAR permits up to 1000000 quadrature points.

(edstat-checks)=
## Check the static solution

Compare the {ref}`nine unit sources <edstat-full>` in a uniform half-space. For a shear dislocation compare SHEAR and OKADA away from fault edges. At zero horizontal distance use the {ref}`tilt check <edstat-axis>`. See [validation](../validation.md) for the model and expected errors.
