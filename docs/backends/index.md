# Choose a backend

For static deformation in a layered elastic half-space, use [EDGRN and EDCMP](edgrn_edcmp.md). For dynamic waveforms, use [QSEIS2027](qseis2027.md) for a layered half-space or [QSSP2027](qssp2027.md) for a spherical Earth. Both dynamic solvers support multiple receiver depths.

| Backend | Formulation and use | Main reader outputs |
| --- | --- | --- |
| [QSEIS2027](qseis2027.md) **Recommended** | Layered half-space with shared propagation and grouped grids | Motion, strain, stress, rotation and volume strain |
| [QSSP2027](qssp2027.md) **Recommended** | Spherical Earth with shared depth sweeps and SPGRN basis responses by default | Motion, strain, stress, rotation and gravity |
| [EDGRN → EDCMP](edgrn_edcmp.md) **Recommended** | Static dislocation response in a layered elastic half-space | Displacement, strain, stress and tilt |
| [QSEIS2025](qseis2025.md) **Not recommended** | Layered half-space; dynamic waveforms with direct tensor/rotation outputs | Displacement, velocity, acceleration, strain/stress and rates, rotation and rate, volume |
| [QSEIS06](qseis06.md) **(deprecated)** **Not recommended** | Layered half-space; established vector waveform workflow | Displacement, velocity, acceleration; separate derivative-library tools |
| [SPGRN2012](spgrn2012.md) **(deprecated)** **Not recommended** | Spherical layered Earth; reduced-time waveform library | Displacement, velocity, acceleration |
| [SPGRN2020](spgrn2020.md) **Not recommended** | Spherical layered Earth; windows tied to direct P onset | Displacement, velocity, acceleration |
| [QSSP2020](qssp2020.md) **Not recommended** | Spherical layered Earth with optional self-gravitation and broad observables | Vector, tensor, rotation and gravity families; see conversion limitation |

New QSSP2027 libraries use `basis_mode="spgrn"` by default, preserving QSSP directories, time windows and all 11 observable families. The five earlier dynamic backends remain available for reproducing past calculations. When switching dynamic backends, rebuild the library and verify sampling, source conventions and timing.

## Run the static example

From a checkout root, install the package and plotting dependency, then run
a tutorial with the active Python environment:

```console
python -m pip install -e .
python -m pip install matplotlib
python examples/edgrn_edcmp.py
```

Use [installation](../installation.md) for wheels and platform requirements.
A source/editable installation requires gfortran. The scripts require the
compiled executables from the package and write only to their output
directories.

The static example and the earlier dynamic examples support `--output-dir PATH` and `--reuse`. The default is
`examples/output/<backend>`. A successful run writes `disp.npz`,
`disp.png`, `summary.json` and a `library/` directory; QSEIS2025's tensor
option adds strain/stress arrays and figures. Scripts check shape,
finiteness and nonzero response. The common helpers are documented in
[model preparation](../guides/models.md).

Tutorial physics is explicit: a 10 km source, surface receiver, 30° azimuth,
strike/dip/rake 30°/45°/90°, and moment `10^15 N m`. Elastic velocities and
density come from the bundled AK135 model; attenuation is the illustrative
constant `Qp=600, Qs=300`, not AK135-F attenuation. QSEIS/EDGRN use the first
24 numeric model rows (to 809.5 km); spherical examples use the full Earth.
The static example requests source depths of 10 and 11 km. EDGRN adds a 12 km node for interpolation, and the example reads the 10 km response.

The small frequency bands and coarse grids demonstrate computation and
data interpretation. They are not numerical-convergence evidence for a
research application. Consult [scientific conventions](../conventions.md)
before comparing backend amplitudes, tensor components or time origins.

```{toctree}
:maxdepth: 1
:caption: Earlier dynamic examples (not recommended for new calculations)

QSEIS2025 example (Not recommended) <../quickstart>
qseis2025
qseis2025-multidepth
qseis06
spgrn2012
spgrn2020
qssp2020
```
