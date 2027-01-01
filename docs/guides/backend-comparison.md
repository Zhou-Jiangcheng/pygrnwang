# Comparing QSEIS2027 and QSSP2027

How closely do a flattened layered half-space and a spherical Earth agree at regional distances? The two solvers use the same point source and stations in this example. At 300 km the main arrivals nearly overlap. At 900 km the difference is more visible, particularly in the horizontal displacements between 180 and 250 s.

## Displacement

```{figure} ../_static/comparisons/2027/disp.png
:alt: East, north and up displacement at 300, 600 and 900 km for QSEIS2027 and QSSP2027.

Columns show epicentral distance. Rows show east, north and up displacement in nanometres. The solid teal line is QSEIS2027. The dashed orange line is QSSP2027. Both traces in each panel share a physical amplitude scale.
```

## Stress and strain

```{figure} ../_static/comparisons/2027/stress.png
:alt: Six components of the stress tensor at three distances for the two 2027 solvers.

Stress in millipascals, positive in tension. The arrays store pascals. The horizontal axes show seconds from the earthquake origin.
```

```{figure} ../_static/comparisons/2027/strain.png
:alt: Six tensor strain components from QSEIS2027 and QSSP2027.

Strain in units of $10^{-12}$. Both tensors use the component order EE, EN, EU, NN, NU, UU in east, north and up coordinates. Shear entries are tensor components.
```

## Differences over the full time window

For each distance and observable, let $a$ denote QSEIS2027 and $b$ denote QSSP2027. Sum over all saved components $c$ and all 256 time samples $j$ from 0 to 510 s. Each independent tensor entry appears once.

$$
E = 100\sqrt{\frac{\sum_{c,j}(a_{cj}-b_{cj})^2}
                       {\sum_{c,j} b_{cj}^2}}\ \%.
$$

| Observable | 300 km | 600 km | 900 km |
| --- | ---: | ---: | ---: |
| Displacement | 8.1693% | 11.8885% | 14.0915% |
| Strain | 5.2425% | 8.2508% | 10.6472% |
| Stress | 4.7064% | 7.5627% | 10.1102% |

QSSP2027 supplies the denominator. Neither solver provides a known exact solution here. The metric includes phase, amplitude and late offsets. There is no fitted time shift, amplitude normalization, baseline subtraction or additional display filter. The difference increases with distance in this example. To identify the contribution of geometry, first check convergence under grid refinement in each solver.

## Common parameters and model differences

| Setting | Value |
| --- | --- |
| Source and receiver depth | 10 km and 3 km |
| Epicentral distance and azimuth | 300, 600 and 900 km, 30° clockwise from north |
| Scalar moment, strike, dip, rake | $10^{15}$ N m, 30°, 45°, 90° |
| Material properties | AK135 velocities and densities, constant $Q_P=600$, $Q_S=300$ |
| Moment rate | Unit-area squared sine, duration 32 s, centroid 16 s |
| Time samples | 512 at 2 s intervals, 0–1022 s, no time reduction |
| FFT period, Nyquist, alias suppression | 1024 s, 0.25 Hz, 0.01 |

[QSEIS2027](../backends/qseis2027.md) uses the first 24 numeric rows of the model, Earth flattening and a half-space below 809.5 km. The disk radius ratio is zero. The wavenumber sampling factor is 12.
[QSSP2027](../backends/qssp2027.md) uses the full sphere, a zero source radius and both wave families. The slowness and both degree bounds are automatic, with `harmonic_tolerance=1e-4`. Self-gravity and physical dispersion are disabled. Both calculations include the free surface. They differ in geometry, deep structure and numerical integration.

## Matching the source pulse

For $0\le t\le T$ use $s(t)=2\sin^2(\pi t/T)/T$ and zero elsewhere. Its spectrum at dimensionless frequency $x$ is

$$
W(x)=\frac{e^{-i\pi x}\,\mathrm{sinc}(x)}{1-x^2},
\qquad \mathrm{sinc}(x)=\frac{\sin(\pi x)}{\pi x}.
$$

The QSEIS2027 script reads velocity, strain rate and stress rate for a short type-1 pulse of duration $2\Delta t$. It restores the numerical damping, takes the FFT of the complete record and multiplies each retained bin by $W(32(f+i f_i))/W(2\Delta t f)$, where $f_i=\ln(0.01)/(2\pi\cdot1022)$ Hz. The short pulse keeps the denominator away from zero. The Nyquist bin stays zero. After inverse transformation and damping removal, each rate $v$ is integrated as

$$
a_0=0,\qquad a_j=\Delta t\sum_{k=1}^{j}v_k.
$$

QSSP2027 applies the 32 s pulse at its own complex frequencies and uses the same accumulation convention internally. The script reads its displacement, strain and stress directly. Only then are both results cropped. See [source and time conventions](../conventions.md) for details.

## Reproduce the comparison

Follow the [regional example](../quickstart.md) to build both libraries. To inspect the curves without running Fortran, download the {download}`waveforms <../_static/comparisons/2027/waves.npz>`, {download}`metrics <../_static/comparisons/2027/comparison.json>` and {download}`plotting script <../../examples/plot_documented_comparison.py>`. With NumPy and Matplotlib installed, run the following in the download directory.

```console
python plot_documented_comparison.py --data waves.npz --output-dir redrawn
```

The archive contains `time_s`, `distance_km` and six float32 arrays named by solver and observable, such as `qssp2027_stress`. Axes are distance, component and time. The [validation guide](../validation.md) shows how to recompute a table entry.
