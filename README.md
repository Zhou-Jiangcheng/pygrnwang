# pygrnwz

English · [简体中文](README.zh-CN.md)

Compute static deformation, synthetic seismograms and stress histories in layered Earth models. The Python package builds Green’s function libraries, reads them for different sources and receivers, and sums finite-fault contributions.

| Solver | Earth model and use | Example | Source |
| --- | --- | --- | --- |
| EDSTAT2027 | Elastic half-space, static moments, forces and fault slip | [Build and query static tables](examples/edstat2027.py) | [Fortran](fortran_src_codes/edstat2027_src) |
| QSEIS2027 | Layered half-space, dynamic wavefields | [Regional seismograms and stress](examples/qseis2027.py) | [Fortran](fortran_src_codes/qseis2027_src) |
| QSSP2027 | Spherical Earth, dynamic wavefields and gravity | [Spherical synthesis](examples/qssp2027.py) | [Fortran](fortran_src_codes/qssp2027_src) |

## Install from this checkout

Use Python 3.9 or later and a working GNU Fortran compiler (`gfortran`). Run the following commands from the repository root in a dedicated environment. The three solver commands share names with those installed by other distributions.

```bash
python -m pip install -e ".[plot]"
pygrnwz --list
```

Use `python -m pip install .` for a regular installation. Reinstall after changing Fortran sources. The Python readers use the executables in `pygrnwz/exec`. Travel-time calculations use Java TauP when a JDK is available and ObsPy otherwise.

## Build and read libraries

```bash
python examples/edstat2027.py
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

The static example builds a FULL library in `edstat-example/` and compares `seek_edstat2027` with direct computation. The two dynamic examples write separate libraries under `examples/output/`. Allow several GB for the spherical spectra. Read the original, uncropped stress records from the repository root with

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

Both arrays contain 6 components × 512 time samples in pascals, ordered EE, EN, EU, NN, NU, UU. For a comparison with the same source pulse and a common 256-sample window, use the processed arrays from [the regional examples](examples/README.md).

## Finite faults

Use `pygrnwz.finite_fault.synthesize_finite_fault` for all three libraries. Static synthesis returns `(None, values)`. Dynamic synthesis returns `(time_s, waveforms)`. For a two-cell rupture on the QSEIS2027 library, run

```bash
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
```

## Migrating 2027 calculations

Change imports from `pygrnwang` to `pygrnwz` for the 2027 modules. Existing 2027 library paths, metadata and binary formats are retained. QSSP2027 supports compact (`basis_mode="spgrn"`) and full records. The compact option selects a storage format within QSSP2027. All three solvers can also run independently using the input examples in their Fortran directories.

[English manual](docs/index.md) · [中文手册](docs/zh/index.md) · [Examples](examples/README.md)

## Credits and licenses

Derived from [pygrnwang 4.0.0](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/v4.0.0). The numerical programs build on Rongjiang Wang’s work. For dynamic stress calculations see Zhou, J., Wang, R., & Zhang, Y. (2026), [DynCFS](https://doi.org/10.1093/gji/ggaf534), *Geophysical Journal International*, 244(3), ggaf534.

[Package license](LICENSE) · [QSEIS2027 license](fortran_src_codes/qseis2027_src/LICENSE) · [QSSP2027 license](fortran_src_codes/qssp2027_src/LICENSE)
