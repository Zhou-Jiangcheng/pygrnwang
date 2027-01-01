# Executable examples

Install the package from the repository root with gfortran available.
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
See the [comparison](../docs/guides/backend-comparison.md)
or [中文对比](../docs/zh/backend-comparison.md) for the physical and numerical settings.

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

## Static deformation and finite faults

```console
python examples/edstat2027.py
```

[EDSTAT2027](edstat2027.py) builds six tables in `edstat-example/` and compares
the cached and direct solutions for a full moment tensor and a single force.
The script then computes static stress from a dipping finite fault.

[The dynamic fault example](finite_fault.py) uses the same fault convention.
Run either command after building the corresponding library above.

```console
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
python examples/finite_fault.py examples/output/qssp2027/library --output-type stress
```

See the [finite-fault guide](../docs/backends/finite-fault.md) or [有限断层合成](../docs/zh/finite-fault.md) for input units and component order.
