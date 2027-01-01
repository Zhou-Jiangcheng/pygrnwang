# Choose a backend

For static deformation in a layered elastic half-space, use [EDGRN and EDCMP](edgrn_edcmp.md). For dynamic waveforms, use [QSEIS2027](qseis2027.md) for a layered half-space or [QSSP2027](qssp2027.md) for a spherical Earth. Both dynamic solvers support multiple receiver depths.

| Backend | Formulation and use | Main reader outputs |
| --- | --- | --- |
| [QSEIS2027](qseis2027.md) **Recommended** | Layered half-space with shared propagation and grouped grids | Motion, strain, stress, rotation and volume strain |
| [QSSP2027](qssp2027.md) **Recommended** | Spherical Earth with shared depth sweeps and SPGRN basis responses by default | Motion, strain, stress, rotation and gravity |
| [EDSTAT2027](edstat2027.md) **Recommended** | Static dislocations, full moment tensors and forces in one program | Displacement, strain, stress and tilt |
| [EDGRN → EDCMP](edgrn_edcmp.md) **Recommended** | Static dislocation response in a layered elastic half-space | Displacement, strain, stress and tilt |
| [QSEIS2025](qseis2025.md) **Not recommended** | Layered half-space; dynamic waveforms with direct tensor/rotation outputs | Displacement, velocity, acceleration, strain/stress and rates, rotation and rate, volume |
| [QSEIS06](qseis06.md) **(deprecated)** **Not recommended** | Layered half-space; established vector waveform workflow | Displacement, velocity, acceleration; separate derivative-library tools |
| [SPGRN2012](spgrn2012.md) **(deprecated)** **Not recommended** | Spherical layered Earth; reduced-time waveform library | Displacement, velocity, acceleration |
| [SPGRN2020](spgrn2020.md) **Not recommended** | Spherical layered Earth; windows tied to direct P onset | Displacement, velocity, acceleration |
| [QSSP2020](qssp2020.md) **Not recommended** | Spherical layered Earth with optional self-gravitation and broad observables | Vector, tensor, rotation and gravity families |

New QSSP2027 libraries use `basis_mode="spgrn"` by default, preserving QSSP directories, time windows and all 11 observable families. The five earlier dynamic backends remain available for reproducing past calculations. When switching dynamic backends, rebuild the library and verify sampling, source conventions and timing.

## Run the examples

Follow the [installation guide](../installation.md) and install Matplotlib. Run the scripts from the repository root.

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
python examples/edgrn_edcmp.py
```

The [regional examples](../quickstart.md) use a source at 10 km and three receivers at 3 km depth. [Compare displacement, strain and stress](../guides/backend-comparison.md) at 300, 600 and 900 km. For multiple depths, start with [building and reading a library](../first-library.md).

The [static example](edgrn_edcmp.md) computes surface displacement for the 10 km source. Its fault geometry and spatial sampling differ from the dynamic examples.

Each solver writes to `examples/output/<backend>/`. Pass `--output-dir PATH` to use a separate folder. Use `--reuse` only with matching inputs.

```{toctree}
:maxdepth: 1
:caption: Migrating existing libraries

qseis2025
qseis2025-multidepth
qseis06
spgrn2012
spgrn2020
qssp2020
```
