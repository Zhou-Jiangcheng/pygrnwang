# pygrnwz

[Source code](https://github.com/Zhou-Jiangcheng/pygrnwz) · [Examples](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/examples) · [Report an issue](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

pygrnwz computes static deformation and dynamic wavefields from Green functions. Start with [installation](installation.md) and the [quickstart](quickstart.md) to build a small library, read it and check the result.

**Use the 2027 solvers for new libraries.** Earlier backends and their file formats have no compatibility layer. See {ref}`installation and migration <library-migration>` before reusing existing data.

| Computation | User guide | Mathematical derivation |
| --- | --- | --- |
| Static deformation in a layered half-space | [EDSTAT2027](backends/edstat2027.md) | [Equilibrium, moments, forces and slip](backends/edstat2027-derivation.md) |
| Seismic waves in a layered half-space | [QSEIS2027](backends/qseis2027.md) | [Wavenumber integration and stress](backends/qseis2027-derivation.md) |
| Seismic waves and gravity in a spherical Earth | [QSSP2027](backends/qssp2027.md) | [Self-gravity and spherical harmonics](backends/qssp2027-derivation.md) |

If you already have a library, go to [reading and interpolation](guides/reading.md) or [finite-fault synthesis](backends/finite-fault.md). To compare the two dynamic solvers, see the [regional waveforms](guides/backend-comparison.md).

```{toctree}
:caption: Getting started
:maxdepth: 1

installation
quickstart
conventions
```

```{toctree}
:caption: Solvers and derivations
:maxdepth: 1

backends/edstat2027
backends/qseis2027
backends/qssp2027
backends/finite-fault
```

```{toctree}
:caption: Building and reading libraries
:maxdepth: 1

guides/models
guides/storage
guides/reading
guides/parallel
guides/taup
```

```{toctree}
:caption: Validation and references
:maxdepth: 1

validation
guides/backend-comparison
guides/troubleshooting
references
```
