# pygrnwz

[![4.0.0](https://img.shields.io/badge/version-4.0.0-006E80)](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/CHANGELOG.md)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB)](https://zhou-jiangcheng.github.io/pygrnwz/installation.html)
[![Tests](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml)
[![Documentation](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/docs.yml)

**English** · [简体中文](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/README.zh-CN.md) · [Manual](https://zhou-jiangcheng.github.io/pygrnwz/) · [Examples](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/README.md) · [Changelog](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/CHANGELOG.md) · [Issues](https://github.com/Zhou-Jiangcheng/pygrnwz/issues)

Build Green’s function libraries for static deformation, synthetic seismograms and stress histories. Reuse a library to change the focal mechanism or azimuth, or sum the contributions of a finite fault.

| Solver | Model and application | Example | Source |
| --- | --- | --- | --- |
| [EDSTAT2027](https://zhou-jiangcheng.github.io/pygrnwz/backends/edstat2027.html) | Layered elastic half-space, static moments, forces and fault slip | [Static tables](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/edstat2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/edstat2027_src) |
| [QSEIS2027](https://zhou-jiangcheng.github.io/pygrnwz/backends/qseis2027.html) | Layered half-space, dynamic wavefields | [Regional waveforms](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/qseis2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/qseis2027_src) |
| [QSSP2027](https://zhou-jiangcheng.github.io/pygrnwz/backends/qssp2027.html) | Self-gravitating sphere, dynamic wavefields and gravity | [Spherical synthesis](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/examples/qssp2027.py) | [Fortran](https://github.com/Zhou-Jiangcheng/pygrnwz/tree/main/fortran_src_codes/qssp2027_src) |

QSEIS2027 and QSSP2027 share propagation calculations across receiver depths and write `float32` waveforms directly. Both support [multiprocessing and MPI](https://zhou-jiangcheng.github.io/pygrnwz/guides/parallel.html).

## Install from GitHub

Use a dedicated Python 3.9+ environment with Git and GNU Fortran (`gfortran`) on your path. The [builds](https://github.com/Zhou-Jiangcheng/pygrnwz/actions/workflows/tests.yml) target Windows x64, Linux x86_64 and macOS on Apple silicon.

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwz.git
cd pygrnwz
python -m pip install -e ".[plot]"
pygrnwz --list
```

This installs the plotting tools and compiles all three solvers. Reinstall after editing Fortran. Travel times use Java TauP with a JDK or fall back to ObsPy. Once a release is on PyPI, `python -m pip install pygrnwz` can install it without a compiler if a compatible wheel is available.

## Build and read libraries

For a quick check, run the static example from the repository root. It builds six tables in `edstat-example/`, compares `seek_edstat2027` with a direct calculation, then prints finite-fault stress in pascals.

```bash
python examples/edstat2027.py
```

For dynamic calculations, start with the [small multi-depth libraries](https://zhou-jiangcheng.github.io/pygrnwz/first-library.html) or run the regional comparison below. The latter writes to `examples/output/` and requires several GB for the spherical spectra.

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

## Migrating from pygrnwang

Replace `pygrnwang` with `pygrnwz` in imports of the 2027 modules. Existing 2027 libraries retain their paths, metadata and binary formats. QSSP2027 reads both compact (`basis_mode="spgrn"`) and full libraries. The compact mode requires only QSSP2027. Keep the two packages in separate environments because they provide the same solver commands.

## Citation and licenses

Derived from [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/v4.0.0) and based on Rongjiang Wang’s numerical programs. Cite the [method used](https://zhou-jiangcheng.github.io/pygrnwz/references.html) and record the package version. For the stress calculation used in QSEIS2027, see Appendix A of the DynCFS paper.

Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534.

[Package license](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/LICENSE) · [EDSTAT2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/edstat2027_src/LICENSE) · [QSEIS2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/qseis2027_src/LICENSE) · [QSSP2027](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/fortran_src_codes/qssp2027_src/LICENSE) · [Third-party notices](https://github.com/Zhou-Jiangcheng/pygrnwz/blob/main/THIRD_PARTY_NOTICES.md)
