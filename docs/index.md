# pygrnwz

[Source code](https://github.com/Zhou-Jiangcheng/pygrnwz) · [Examples](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/examples) · [Report an issue](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

Use **EDSTAT2027** to compute permanent deformation in an elastic half-space. For time histories, choose **QSEIS2027** for a layered half-space or **QSSP2027** for a spherical Earth with self-gravity. All three solvers support Green's function libraries and finite-fault synthesis.

[Install from source](installation.md) and try a [static calculation](backends/edstat2027.md) or [build your first waveform library](first-library.md). To compare the dynamic solvers on the same source and stations, use the [regional example](quickstart.md).

| Task | Start here |
| --- | --- |
| Calculate displacement, strain, stress or tilt from a moment tensor or force | [Static deformation](backends/edstat2027.md) |
| Synthesize stress at several receiver depths | [QSEIS2027](backends/qseis2027.md) |
| Include Earth curvature, gravity and spherical harmonic truncation | [QSSP2027](backends/qssp2027.md) |
| Combine subfaults with a common Python interface | [Finite faults](backends/finite-fault.md) |
| Check units, signs, record times and tensor order | [Scientific conventions](conventions.md) |

```{toctree}
:caption: Getting started
:maxdepth: 1

installation
first-library
quickstart
conventions
```

```{toctree}
:caption: Solvers and derivations
:maxdepth: 1

backends/edstat2027
backends/edstat2027-kernels
backends/edstat2027-shear
backends/qseis2027
backends/qseis2027-derivation
backends/qssp2027
backends/qssp2027-derivation
backends/finite-fault
```

```{toctree}
:caption: Working with libraries
:maxdepth: 1

guides/models
guides/parallel
guides/storage
guides/reading
guides/taup
```

```{toctree}
:caption: Validation and references
:maxdepth: 1

guides/backend-comparison
validation
guides/troubleshooting
references
```
