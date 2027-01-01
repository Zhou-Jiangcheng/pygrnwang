# Executable examples

Install the package from the repository root with a Fortran compiler and Java available.
Use the same Python environment for installation, calculation and plotting.

```console
python -m pip install -e .
python -m pip install matplotlib
```

## Dynamic displacement, strain and stress

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/compare_backends.py
```

[QSEIS2027](qseis2027.py) models a layered half-space and [QSSP2027](qssp2027.py) a spherical Earth.
Both use the same point source, receiver depth and distances (300, 600 and 900 km).
[The shared calculation](regional.py) matches the 32 s moment-rate pulse before cropping.
See the [comparison](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison.html)
or [中文对比](https://zhou-jiangcheng.github.io/pygrnwang/zh/backend-comparison.html) for the physical and numerical settings.

Each solver writes `output/<backend>/` beside the scripts. The folder contains
`ak135_tutorial.nd`, `library/`, `summary.json`, figures and NPZ arrays.
Allow several GB for the spherical spectra. Use a new `--output-dir PATH` to avoid reusing other inputs,
or add `--reuse` to synthesize again from an unchanged library.
Pass custom result directories to `compare_backends.py` with `--qseis2027 PATH` and `--qssp2027 PATH`.

| File | Shape (distance, component, time) | Components | Unit |
| --- | --- | --- | --- |
| `disp.npz` | (3, 3, 256) | E, N, U | m |
| `strain.npz` | (3, 6, 256) | EE, EN, EU, NN, NU, UU | dimensionless |
| `stress.npz` | (3, 6, 256) | EE, EN, EU, NN, NU, UU | Pa |

Each NPZ contains `values`, `time_s`, `distance_km`, `components` and `unit`.
The comparison script writes overlays, `waves.npz` and `comparison.json` in `output/backend-comparison/`.
To redraw the bundled waveforms without solving either model, run the following with NumPy and Matplotlib.

```console
python examples/plot_documented_comparison.py
```

For small multi-depth libraries, see the [multi-depth tutorial](https://zhou-jiangcheng.github.io/pygrnwang/first-library.html).
The [archived scripts](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/0cdb7b8b27ab2739993a2ef5eb542c7a46cf75f8/examples) reproduce the earlier solver comparison.

## Static deformation

```console
python examples/edgrn_edcmp.py
python examples/edstat2027.py
```

[EDSTAT2027](edstat2027.py) builds a six-table static library and computes stress from a full moment, a force and a dipping finite fault. The fault call shares its source format with the [dynamic example](finite_fault.py).

[EDGRN and EDCMP](edgrn_edcmp.py) return static displacement at 30, 60 and 90 km.
See the [static tutorial](https://zhou-jiangcheng.github.io/pygrnwang/backends/edgrn_edcmp.html)
for the model, interpolation grid and finite dislocation.
