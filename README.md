# pygrnwz

[![4.0.1](https://img.shields.io/badge/version-4.0.1-006E80)](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/CHANGELOG.md)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB)](https://zhou-jiangcheng.github.io/pygrnwz/installation.html)
[![Tests](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml)
[![Documentation](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/docs.yml)

**English** · [简体中文](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/README.zh-CN.md) · [Manual](https://zhou-jiangcheng.github.io/pygrnwz/) · [Examples](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/README.md) · [Changelog](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/CHANGELOG.md) · [Issues](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

Build Green’s function libraries for static deformation, synthetic seismograms and stress histories. Reuse a library to change the focal mechanism or azimuth, or sum the contributions of a finite fault.

All three Fortran backends are modified versions of programs developed by Rongjiang Wang and collaborators. **EDSTAT2027** combines and extends **EDGRN** and **EDCMP**. **QSEIS2027** and **QSSP2027** extend **QSEIS** and **QSSP**, respectively.

| Solver | Model and application | Example | Source |
| --- | --- | --- | --- |
| [EDSTAT2027](https://zhou-jiangcheng.github.io/pygrnwz/backends/edstat2027.html) | Layered elastic half-space, static moments, forces and fault slip | [Static tables](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/edstat2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/edstat2027_src) |
| [QSEIS2027](https://zhou-jiangcheng.github.io/pygrnwz/backends/qseis2027.html) | Layered half-space, dynamic wavefields | [Regional waveforms](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/qseis2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/qseis2027_src) |
| [QSSP2027](https://zhou-jiangcheng.github.io/pygrnwz/backends/qssp2027.html) | Self-gravitating sphere, dynamic wavefields and gravity | [Spherical synthesis](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/qssp2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/qssp2027_src) |

QSEIS2027 and QSSP2027 share propagation calculations across receiver depths and write `float32` waveforms directly. Both support [multiprocessing and MPI](https://zhou-jiangcheng.github.io/pygrnwz/guides/parallel.html).

## Installation

For version 4.0.1, use the source installation below. The PyPI command installs the latest published version.

Use Python 3.9 or later in an isolated environment. A compatible [PyPI wheel](https://pypi.org/project/pygrnwz/) includes all three solvers.

```bash
python -m pip install pygrnwz
pygrnwz --list
```

The [quickstart](https://zhou-jiangcheng.github.io/pygrnwz/quickstart.html) shows how to build and read small static and dynamic libraries with the installed package.

### Build from source

Use a dedicated Python 3.9+ environment with Git and GNU Fortran (`gfortran`) on your path. The [builds](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml) target Windows x64, Linux x86_64 and macOS on Apple silicon.

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwz.git
cd pygrnwz
python -m pip install -e ".[plot]"
pygrnwz --list
```

This installs the plotting tools and compiles all three solvers. Reinstall after editing Fortran. Travel times use Java TauP with a JDK or fall back to ObsPy.

## Build and read libraries

For a quick check, run the static example from the repository root. It builds six tables in `edstat-example/`, compares `seek_edstat2027` with a direct calculation, then prints finite-fault stress in pascals.

```bash
python examples/edstat2027.py
```

The regional comparison below writes to `examples/output/` and requires several GB for the spherical spectra.

```bash
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

After building both regional libraries, read the uncropped stress histories at 300 km.

```python
from pathlib import Path
from pygrnwz.read_syn import read_syn

for backend in ("qseis2027", "qssp2027"):
    library = Path("examples/output") / backend / "library"
    stress = read_syn(
        method=backend, path_green=str(library.resolve()),
        event_depth_km=10, receiver_depth_km=3,
        dist_km=300, az_deg=30, focal_mechanism=[1e15, 30, 45, 90],
        srate=0.5, output_type="stress", rotate=True,
    )
    print(backend, stress.shape, stress.dtype)
```

Both arrays contain 6 components × 512 samples in pascals, ordered EE, EN, EU, NN, NU, UU. To compare waveforms with matched source pulses, use the 256-sample records in the [regional comparison](https://zhou-jiangcheng.github.io/pygrnwz/guides/backend-comparison.html).

## Finite faults

All three solvers support [`synthesize_finite_fault`](https://zhou-jiangcheng.github.io/pygrnwz/backends/finite-fault.html). Static synthesis returns `(None, values)` and dynamic synthesis returns `(time_s, waveforms)`. Use the regional QSEIS2027 library above to model a two-cell rupture.

```bash
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
```

## Choosing a backend and migrating libraries

**Build new libraries with EDSTAT2027, QSEIS2027 or QSSP2027.** pygrnwz does not provide compatibility wrappers for earlier backends or convert their files. For EDGRN/EDCMP, earlier QSEIS or QSSP versions, and SPGRN, keep the original data and [rebuild in a fresh directory](https://zhou-jiangcheng.github.io/pygrnwz/quickstart.html) using the same model, source and receiver grid.

Rebuild older EDSTAT2027 static libraries with the updated solver. New FULL libraries include `"quadrature_revision": 2` in `edstat2027.json`. Editing the header alone cannot correct far-field errors in the stored values.

For a dynamic library already built with QSEIS2027 or QSSP2027, change the Python import prefix from `pygrnwang` to `pygrnwz`. Keep the metadata and data files together and verify a reference trace or static field before reuse. In QSSP2027, `basis_mode="spgrn"` selects compact storage within QSSP2027.

## Citation and licenses

The Python interface derives from [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/9fabc3fab3a5f6513c92d1d4f51dc05767878be3). Report the package version and cite the [methods you used](https://zhou-jiangcheng.github.io/pygrnwz/references.html). For QSEIS2027, see Wang (1999). For EDSTAT2027, see Wang et al. (2003). For QSSP2027, see Wang et al. (2017). Wang & Wang (2007) describe the harmonic summation method. Appendix A of Zhou et al. (2026) derives the stress calculation used in QSEIS2027.

- Wang, R. (1999). [A simple orthonormalization method for stable and efficient computation of Green’s functions](https://doi.org/10.1785/BSSA0890030733). *Bulletin of the Seismological Society of America*, 89(3), 733–741.
- Wang, R., Lorenzo Martín, F., & Roth, F. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004%2802%2900111-5). *Computers & Geosciences*, 29(2), 195–207.
- Wang, R., & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). *Geophysical Journal International*, 170(1), 239–248.
- Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). *Geophysical Journal International*, 210(3), 1739–1764.
- Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.

[Package license](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/LICENSE) · [EDSTAT2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/edstat2027_src/LICENSE) · [QSEIS2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/qseis2027_src/LICENSE) · [QSSP2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/qssp2027_src/LICENSE) · [Third-party notices](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/THIRD_PARTY_NOTICES.md)
