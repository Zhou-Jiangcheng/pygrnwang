[English Manual](https://zhou-jiangcheng.github.io/pygrnwang/) · [中文手册](https://zhou-jiangcheng.github.io/pygrnwang/zh/index.html)

## Backend selection

For new calculations, use [QSEIS2027](docs/backends/qseis2027.md) for a layered half-space or [QSSP2027](docs/backends/qssp2027.md) for a spherical Earth. Both can compute multiple receiver depths together. Their Fortran sources are in [qseis2027_src](fortran_src_codes/qseis2027_src) and [qssp2027_src](fortran_src_codes/qssp2027_src).

New QSSP2027 libraries default to `basis_mode="spgrn"`. This setting retains QSSP directories, time windows and all 11 observable families. It stores 10 traces per motion quantity, 20 per symmetric tensor, 8 per rotation quantity and 4 for the gravimeter response.

Both 2027 builders now ask Fortran to write `float32` waveform binaries directly. Existing library layouts and readers are unchanged. Standalone programs default to nine-digit text and accept `--binary` for library output. See [builder options](docs/api/builders.md) to keep text, binary or both.

Propagation and self-gravity retain double precision. Recompute four-digit QSEIS2027 traces to recover the available precision. Rebuild QSSP2027 spectra from before the linear-density gravity correction with `cal_spec=True`.

**Not recommended** for new calculations — QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020, QSSP2020, EDGRN and EDCMP. Their interfaces and examples remain available for reproducing existing work. The 2027 dynamic solvers do not replace the EDGRN/EDCMP static workflow.

**新计算仅推荐** [QSEIS2027](docs/zh/qseis2027.md)（分层半空间）和 [QSSP2027](docs/zh/qssp2027.md)（球形地球）。**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020、QSSP2020、EDGRN 或 EDCMP 开展新计算。旧接口与示例保留，便于复现已有计算。

两个 2027 后端建库时默认由 Fortran 直接写入 `float32` 二进制波形，目录结构和读库方式不变。独立运行默认输出 9 位有效数字的文本，建库时可加 `--binary`。三种存储方式的设置见[建库参数](docs/zh/api.md)。

内部传播与重力计算保留双精度。QSEIS2027 旧版仅保留 4 位有效数字的波形需重算。QSSP2027 在线性密度层重力积分修正前生成的频谱，请用 `cal_spec=True` 重算。

The Windows wheel includes the two standalone source trees under
`pygrnwang/fortran_src_codes/`. In a source checkout they live in
`fortran_src_codes/`. The Makefiles, sample inputs and licenses accompany
the sources. The [QSEIS2027 manual](docs/_static/manuals/QSEIS2027-en.pdf)
covers dynamic FFT allocation. The [QSSP2027 manual](docs/_static/manuals/QSSP2027-en.pdf)
covers the independent source responses and compatibility with full libraries.

# Installation

Python 3.9 or later is supported. Building from source requires gfortran and
setuptools >=77; installing a compatible wheel does not require gfortran.

Travel times use TauP 2.6.1 through a Java subprocess when a JDK (`java` and
`javac` on PATH) is available, and otherwise fall back to ObsPy. JPype is not
required. The Java bridge is compiled on the first query and cached for the
current Python process; importing the library does not start Java. Travel-time
tables send all distances to one Java process. Individual queries start one
Java process per call, so use `create_tpts_table` for large distance grids.

Wheels include `TauP.jar` inside the package and install a second copy in the
target environment's `Scripts` (Windows) or `bin` directory. Resource lookup
prefers the package copy and falls back to the environment copy.

1. For user mode

```
pip install pygrnwang
```

On Linux and macOS, the current bulk runners require an editable source
installation because of an existing executable-path limitation. Follow the
[installation guide](https://zhou-jiangcheng.github.io/pygrnwang/installation.html)
for the complete platform instructions.

2. For developer mode

Prepare and activate the environment and platform-specific compiler described
in the [installation guide](https://zhou-jiangcheng.github.io/pygrnwang/installation.html), then:

```bash
git clone https://github.com/Zhou-Jiangcheng/pygrnwang.git
cd pygrnwang
pip install -e .
```

# Usage

See the Python examples in the two 2027 manuals above for new libraries.

## Reproduce the QSEIS2025 example (Not recommended for new calculations)

The following commands run from the repository root after installation.

```bash
python examples/qseis2025.py --output-dir examples/output/qseis2025
python examples/qseis2025.py --observables all --output-dir examples/output/qseis2025-all
```

The scripts prepare a model from bundled AK135 elastic parameters, compute three
distances, read displacement (and optionally strain/stress), and save NPZ files,
figures and a JSON run summary. Constant attenuation and small numerical grids
are explicit tutorial choices, not convergence recommendations for research.

For a separate 300/600/900 km calculation with a longer output window:

```bash
python examples/qseis2025.py --regional --observables all
python examples/qseis06.py --regional
```

The [backend comparison](https://zhou-jiangcheng.github.io/pygrnwang/guides/backend-comparison.html)
now includes a separate fresh 2 Hz / 1.25 s source calculation: five-backend
regional displacement, QSEIS2025/QSSP2020 six-component stress, and Gaussian
smoothing controls. The commands above retain the lighter 64 s tutorial
protocol. Replot the documented new result from its committed arrays with:

```bash
python examples/plot_documented_comparison.py --output-dir examples/output/documented-comparison
```

Other complete workflows are listed in [the example scripts](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/main/examples).
Read the [scientific conventions](https://zhou-jiangcheng.github.io/pygrnwang/conventions.html) before interpreting
amplitudes, component order or time origins. The [validation record](https://zhou-jiangcheng.github.io/pygrnwang/validation.html)
records measured results and platform coverage.

For installation checks and local testing, see the [development guide](docs/development.md).

# Reference

Wang, R. (1999). A simple orthonormalization method for stable and efficient computation of Green’s functions.  *Bulletin of the Seismological Society of America* ,  *89* (3), 733–741. https://doi.org/10.1785/BSSA0890030733

Wang, R. (2003). Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP. Computers & Geosciences, 29(2), 195–207. https://doi.org/10.1016/S0098-3004(02)00111-5

Wang, R., & Wang, H. (2007). A fast converging and anti-aliasing algorithm for green’s functions in terms of spherical or cylindrical harmonics. Geophysical Journal International, 170(1), 239–248. https://doi.org/10.1111/j.1365-246X.2007.03385.x

Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017). Complete synthetic seismograms based on a spherical self-gravitating earth model with an atmosphere–ocean–mantle–core structure. Geophysical Journal International, 210(3), 1739–1764. https://doi.org/10.1093/gji/ggx259

Zhou, J., Wang, R., & Zhang, Y. (2026). DynCFS: a program for modeling dynamic coulomb failure stress changes in layered elastic media. Geophysical Journal International, ggaf534. https://doi.org/10.1093/gji/ggaf534