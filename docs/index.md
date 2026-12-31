# A Python frontend for synthetic seismograms

```{raw} html
<p class="hero-kicker">pygrnwang · computational seismology</p>
<p class="hero-copy">This Python package serves as the frontend for calculating and building a Green's function library for synthetic seismograms. The backend consists of modified versions of Dr. Wang Rongjiang's Fortran programs, including EDGRN/EDCMP, QSEIS, SPGRN, and QSSP.</p>
```

For new libraries, use [QSEIS2027](backends/qseis2027.md) for a layered half-space and [QSSP2027](backends/qssp2027.md) for a spherical Earth.

**Not recommended** for new calculations — QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020, QSSP2020, EDGRN and EDCMP. Existing workflows remain available.

::::{grid} 1 1 3 3
:gutter: 3

:::{grid-item-card} Start with QSEIS2027
:link: backends/qseis2027
:link-type: doc

Build a multi-depth library and read stress using the Python example in Section 15.
:::

:::{grid-item-card} Choose a backend
:link: backends/index
:link-type: doc

Compare static and dynamic workflows, spherical and layered models, and supported observables.
:::

:::{grid-item-card} Read an existing library
:link: guides/reading
:link-type: doc

Set the source mechanism, choose components and check the time window and sampling rate.
:::
::::

## A complete workflow

1. **Prepare the model.** Define layered velocities, density, attenuation and the source/receiver geometry.
2. **Compute the library.** Preprocess the solver input, run the backend and convert its output where required.
3. **Synthesize observables.** Select a source mechanism, distance, sampling and output quantity.
4. **Interpret the result.** Check component order, amplitude normalization and the time origin before comparing observations.

The [scientific conventions](conventions.md) are part of the interface. In particular, vector and tensor orders, time reduction and source-duration units vary across backends.

## Compare displacement and stress

The [earlier backend comparison](guides/backend-comparison.md) shows displacement
from five earlier dynamic backends and six-component QSEIS2025/QSSP2020 stress at
300, 600 and 900 km. It includes matched-source controls, downloadable arrays
and a script to replot the results.

## What is included

Both 2027 solvers support multiple receiver depths in one run. Python provides preprocessing, serial and parallel orchestration, library lookup, source synthesis, coordinate transforms and signal processing. TauP travel times run through Java subprocesses or an ObsPy fallback.

Python **3.9 or newer** is supported. Binary wheels cover the platforms listed in the [installation guide](installation.md). This site follows `main`; the package version appears in the header.

```{toctree}
:maxdepth: 2
:caption: Getting started

installation
QSEIS2025 example (Not recommended) <quickstart>
```

```{toctree}
:maxdepth: 2
:caption: User guide

Backends <backends/index>
Conventions <conventions>
Guides <guides/index>
CLI <cli>
```

```{toctree}
:maxdepth: 2
:caption: Reference and development

api/index
validation
development
changelog
references
```
