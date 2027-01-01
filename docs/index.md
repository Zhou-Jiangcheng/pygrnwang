# pygrnwang documentation ({sub-ref}`release`)

```{figure} _static/pygrnwang.svg
:alt: pygrnwang
:align: center
:width: 52%
:target: https://github.com/Zhou-Jiangcheng/pygrnwang

Build Green’s function libraries in Python for static deformation, synthetic seismograms and stress histories.
```

::::{grid} 1 1 2 3
:gutter: 3

:::{grid-item-card} Getting started

- [Installation](installation.md)
- [Choose a backend](backends/index.md)
- [Build and read a library](first-library.md)
- [QSEIS2027 · Half-space](backends/qseis2027.md) · [Theory](backends/qseis2027-derivation.md)
- [QSSP2027 · Spherical Earth](backends/qssp2027.md) · [Theory](backends/qssp2027-derivation.md)
- [Static and dynamic finite faults](backends/finite-fault.md) · [Static moments and forces](backends/edstat2027.md)
- [Static deformation](backends/edgrn_edcmp.md) · [EDGRN](backends/edgrn-derivation.md) · [EDCMP](backends/edcmp-derivation.md)
- [Earth models](guides/models.md)
:::

:::{grid-item-card} User guide

- [Compare QSEIS2027 and QSSP2027](guides/backend-comparison.md)
- [Components, units and time](conventions.md)
- [Parallel builds](guides/parallel.md)
- [Storage formats](guides/storage.md)
- [Reading and synthesis](guides/reading.md)
- [Command line](cli.md)
- [Troubleshooting](guides/troubleshooting.md)
:::

:::{grid-item-card} Reference

- [Python API](api/index.md)
- [Validation](validation.md)
- [Check your installation](development.md)
- [Release notes](changelog.md)
- [References](references.md)
- [Source on GitHub](https://github.com/Zhou-Jiangcheng/pygrnwang)
:::
::::

**Static calculations.** We recommend [EDGRN/EDCMP](backends/edgrn_edcmp.md) for displacement, strain, stress and tilt due to fault slip in a layered elastic half-space.

**Dynamic calculations.** We recommend [QSEIS2027](backends/qseis2027.md) for a layered half-space and [QSSP2027](backends/qssp2027.md) for a spherical Earth. Both compute multiple receiver depths together and write `float32` binary waveforms directly.

QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020 and QSSP2020 are **not recommended for new dynamic calculations**. See [migration notes](backends/index.md) for existing libraries.

```{toctree}
:caption: Getting started
:hidden:
:maxdepth: 1

Installation <installation>
Choose a backend <backends/index>
Build and read a library <first-library>
Regional examples <quickstart>
QSEIS2027 <backends/qseis2027>
QSSP2027 <backends/qssp2027>
Finite faults <backends/finite-fault>
EDSTAT2027 <backends/edstat2027>
EDGRN/EDCMP <backends/edgrn_edcmp>
```

```{toctree}
:caption: Mathematical derivations
:hidden:
:maxdepth: 1

QSEIS2027 <backends/qseis2027-derivation>
QSSP2027 <backends/qssp2027-derivation>
EDGRN <backends/edgrn-derivation>
EDCMP <backends/edcmp-derivation>
```

```{toctree}
:caption: User guide
:hidden:
:maxdepth: 1

Conventions <conventions>
Workflows <guides/index>
Command line <cli>
```

```{toctree}
:caption: Reference
:hidden:
:maxdepth: 1

Python API <api/index>
Validation <validation>
Check your installation <development>
Release notes <changelog>
References <references>
```
