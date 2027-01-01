# Scientific conventions

These conventions describe the Python readers in this repository. They differ
from some coordinate systems and component orders used by the Fortran programs.
Keep the model, source convention, source time function, units and time origin
with every exported array.

## Distances, models and units

| Quantity | Python convention |
| --- | --- |
| Source and receiver depth | km, positive downward |
| Epicentral distance | km; spherical conversion uses a radius of 6371 km |
| Azimuth `az_deg` | Degrees clockwise from north, from source to receiver |
| `sampling_interval`, `time_window` | Seconds |
| Reader `srate` | Samples per second (Hz) |
| Model `vp`, `vs`, density | km/s, km/s, g/cm³ in six-column `.nd` input |
| Model `Qp`, `Qs` | Dimensionless quality factors |
| Scalar moment and moment tensor | N m |
| Elastic moduli `lam`, `mu` | Pa |
| Source radius | km for SPGRN/QSSP; QSEIS2027 and QSEIS2025 expose dimensionless `source_radius_ratio` |
| Slowness | s/km for spherical backend input; SPGRN2020 native arrival tables use s/m; TauP ray parameter uses s/radian |

For moment-scaled dynamic synthetics, displacement is in m, velocity in m/s,
acceleration in m/s², strain is dimensionless, stress is in Pa, and rotation is
in radians. Rates add s⁻¹. A unit-moment calculation has the corresponding units
per N m. QSSP `gravitation` is a three-component acceleration; `gravimeter` is
scalar gravity change with **downward positive**, including ground acceleration
and the free-air-gradient effect.

QSEIS2027 and QSEIS2025 `volume` is the fractional volume-change observable (volumetric
strain), not a volume in cubic metres. Its source-time-function handling follows
the strain family. The wrappers convert EDGRN/EDCMP inputs to SI internally;
do not pre-convert a `.nd` model to metres or kg/m³.

## Source mechanisms and amplitude

Dynamic readers call `check_convert_fm`:

| Input | Meaning |
| --- | --- |
| `[strike, dip, rake]` | Double couple, scalar moment 1 N m; angles in degrees |
| `[M0, strike, dip, rake]` | Double couple, scalar moment `M0` in N m |
| `[Mnn, Mne, Mnd, Mee, Med, Mdd]` | Six NED components in N m, used directly |
| `[M0, Mnn, Mne, Mnd, Mee, Med, Mdd]` | Tensor shape normalized and scaled to scalar moment `M0` |

The six-element order is **NN, NE, ND, EE, ED, DD**, not diagonal-first.
NED means north, east, down. The QSSP reader performs the conversion to
`[Mrr, Mtt, Mpp, Mrt, Mrp, Mtp]` internally. Dynamic readers preserve the
amplitude of the converted tensor. Three angles alone produce a unit-moment
kernel, not a typical earthquake waveform amplitude.

Scalar moment is

$$
M_0 = \sqrt{\frac{M_{nn}^2+M_{ee}^2+M_{dd}^2
+2(M_{ne}^2+M_{nd}^2+M_{ed}^2)}{2}}.
$$

The seven-element form requires a nonzero tensor shape. An `M0` parameter
does not interpret its input as moment magnitude.

### EDCMP normalization

`seek_edcmp2` and its bulk counterpart normalize the mechanism to unit scalar
moment, even if an amplitude was supplied. `check_convert_pure_dp=True` also
projects the shape onto a double couple. With `False`, the normalized tensor
is synthesized from the five available deviatoric basis sources; this is not
a full isotropic-source library.

The basis dislocations use unit slip and unit area. By default,
`times_mu=False` divides the result by source-layer shear modulus, giving a
kernel per N m. Multiply this default output by `M0` to obtain physical static
deformation. Supplying `[M0, strike, dip, rake]` alone does **not** scale EDCMP
output.

`times_mu=True` leaves the raw unit-slip, unit-area normalization.
`area_km_sq` always multiplies by `area_km_sq * 1e6`, whichever normalization
was selected. Thus `times_mu=True, area_km_sq=A` yields the unit-slip response
for area `A`; multiply by slip in metres. Do not also multiply that result by
seismic moment.

The modulus lookup uses `rho * vs**2 * 1e9` for model units. Pass the same
material model used to build the library. The lookup accepts `ak135fc` or a
four-column model filename such as `noQ.nd`. Do not pass the six-column
propagation input to the material reader. `ak135` is a TauP model name,
not a built-in material-model option.

## Vector components

Main dynamic `seek_*` readers return `(n_components, n_samples)`, including
`(1, n_samples)` for a scalar observable. For vectors, `rotate=True` returns
**E, N, Z**, with Z upward; it does not return NED. `rotate=False` returns
**R, T, Z**. R points outward from the source and T points to the left of R
viewed from above. At azimuth 0°, R is north and T is west.

The implemented transform is

$$
E=R\sin a-T\cos a,\qquad N=R\cos a+T\sin a,\qquad Z=Z.
$$

This order also applies to QSEIS2027, QSEIS2025 and QSSP rotation observables. EDCMP
displacement is a one-dimensional vector of length 3; its tilt has length 2,
ordered E/N when rotated and R/T otherwise.

## Six-component tensors

Rotated tensors use **EE, EN, EZ, NN, NZ, ZZ**. Off-diagonal strains are tensor
strains, not engineering shear strains; stress conversion uses
`2 * mu * strain_en`.

| Reader | `rotate=True` | `rotate=False` |
| --- | --- | --- |
| QSEIS2027 and QSEIS2025 strain/stress and rates | EE, EN, EZ, NN, NZ, ZZ | North-reference ENZ basis |
| QSSP2027 and QSSP2020 strain/stress and rates | EE, EN, EZ, NN, NZ, ZZ | North-reference ENZ basis |
| EDCMP strain/stress | EE, EN, EZ, NN, NZ, ZZ | RR, RT, RZ, TT, TZ, ZZ |
| QSEIS06 main reader; SPGRN2012/2020 | No tensor observable | No tensor observable |

The **north-reference basis** is the synthesized tensor before the final
azimuthal rotation. It differs from the vector reader's RTZ output.
Expressed in the reader's local RTZ axes, its entries correspond to
`[TT, -TR, -TZ, RR, RZ, ZZ]`. In QSEIS2027 and QSEIS2025 source-file notation the actual
assembled array is `[s_tt, s_rt, -s_zt, s_rr, -s_zr, s_zz]`, with `e_*`
instead for strain. Fortran uses downward z and north-to-east transverse t.

Use `rotate=True` for tensor comparisons between backends. Do not apply a
vector rotation to six components or assume `rotate=False` has one universal
tensor order.

The separate QSEIS06 finite-difference readers construct strain-rate and
stress-rate from extra receiver-depth and distance samples. They have no
`rotate` argument and use their own azimuthal transformation. Their accuracy
and signs need a dedicated convergence check. For an introductory tensor
calculation, use the [QSEIS2027 stress example](first-library.md).

## Source time functions

| Backend | Parameter and unit | Interpretation |
| --- | --- | --- |
| QSEIS06/2025/2027 | `wavelet_duration`, **number of sampling intervals** | Integer duration; multiply by `sampling_interval` to interpret in seconds |
| SPGRN2012/2020 | `source_duration`, seconds | Squared half-sinusoid duration |
| QSSP2020/2027 | `source_duration`, seconds | Squared half-sinusoid moment-rate duration |
| EDGRN/EDCMP | None | Static response |

QSEIS `wavelet_type=1` selects a normalized squared half-sinusoid approximating
a delta impulse; stored vector kernels represent velocity. Type 2 selects its
integral, a tapered Heaviside; stored vector kernels represent displacement.
Type 0 supplies custom wavelet samples, which the readers treat as a
moment-rate function: its kernels represent velocity, as for type 1.
The reader integrates/differentiates to obtain the requested observable.
The same distinction applies to rate/non-rate strain, stress, volume and
rotation kernels in QSEIS2027 and QSEIS2025. A nonpositive duration requests the Fortran
default of two samples, not an infinitely short physical source. The writer
formats duration as an integer.

For `wavelet_type=0`, supply the custom samples in the native input file.
The high-level preprocessor has no custom-array argument. The reader assumes
a moment-rate function and integrates the stored response once using
`cumsum * dt` for `disp`, `strain`, `stress`, `volume` or `rota`.
If the custom samples describe the moment itself, request the corresponding
rate (for example `velo`) to obtain the stored response without integrating
it again. Check the normalization of the supplied samples.

### Matching the regional source

The [regional comparison](guides/backend-comparison.md) uses a point source
at 10 km depth and receivers at 3 km depth. The scalar moment is
$10^{15}$ N·m. Strike, dip and rake are 30°, 45° and 90°, respectively.
The receivers lie at azimuth 30° and epicentral distances of 300, 600 and
900 km. For $T=32$ s the normalized moment rate is

$$
r_T(t)=\frac{2}{T}\sin^2\!\left(\frac{\pi t}{T}\right),\qquad 0\leq t\leq T,
$$

and zero elsewhere. Its area is one and its centroid is 16 s. Both scripts
keep the earthquake origin as time zero. With the Fourier convention
$e^{-2\pi i f t}$, define the pulse spectrum at complex frequency $\nu$ by

$$
R_T(\nu)=\int_0^T r_T(t)e^{-2\pi i\nu t}\,dt
=\frac{i\,[e^{-2\pi i x}-1]}{2\pi x(1-x^2)},\qquad x=T\nu .
$$

At $x=0$ and $x=\pm1$ use the continuous limits $1$ and $-1/2$,
respectively. A negative imaginary frequency $f_i$ damps the time series
by $d(t)=e^{2\pi f_i t}$. Each solver uses its own damping convention.

- **QSSP2027** evaluates the pulse with `source_duration=32` at
  $\nu=f+i f_i$, with $f_i=\ln(0.01)/(2\pi\,1024\,\mathrm{s})$.
  The script reads displacement, strain and stress directly.
- **QSEIS2027** uses `wavelet_type=1` and `wavelet_duration=2`.
  The native pulse lasts two sampling intervals, or 4 s, and its spectrum
  is evaluated at real frequency. Read `velo`, `strain_rate` and
  `stress_rate` over all 512 samples. Multiply each record by $d(t)$
  with $f_i=\ln(0.01)/(2\pi\,1022\,\mathrm{s})$. Transform to the
  frequency domain and multiply each retained bin by
  $R_{32}(f+i f_i)/R_4(f)$, where subscripts denote seconds.
  Set the Nyquist bin to zero. Invert the transform and divide by $d(t)$.

Let $v_j$ denote the resulting QSEIS2027 rate samples. To match the
QSSP2027 integration convention, set

$$
u_0=0,\qquad u_n=\Delta t\sum_{j=1}^{n}v_j .
$$

Crop the integrated series only after source matching. The comparison
keeps samples 0–255, spanning 0–510 s. This processing is specific to
the regional scripts. The QSEIS2027 [first library](first-library.md)
uses a built-in type-2 pulse and a shorter time window.

### Sampling band and spatial source

Both regional scripts use $N=512$ samples and $\Delta t=2$ s. The first
and last samples are 1022 s apart. The FFT period is 1024 s, so the
frequency spacing is $1/1024$ Hz. The Nyquist frequency is 0.25 Hz and
the highest retained frequency is $255/1024$ Hz. The pulse scale $1/T$
is independent of this numerical cutoff. Convert frequency in Hz to
angular frequency in rad/s using $\omega=2\pi f$.

To model a point source, the scripts set `source_radius_ratio=0` in
QSEIS2027 and `source_radius=0` km in QSSP2027. Earth flattening and the
depth of the half-space boundary still affect QSEIS2027. The spherical
calculation retains the deeper layers and Earth's curvature.

## Time origin, reduction and arrivals

At the native sampling interval `dt`, unadjusted sample `i` represents
`t_start + i * dt`:

| Backend | Native `t_start` relative to source origin |
| --- | --- |
| QSEIS06/2025/2027 | Distance written to the solver divided by positive `time_reduction_velo`, otherwise zero |
| SPGRN2012 | Nearest integer second to `t0 + distance / v0` |
| SPGRN2020 | Nearest integer second to direct-P onset minus `green_before_p` |
| QSSP2020/2027 | `time_reduction`, in seconds |

Both SPGRN readers read the actual start time from each binary record
header. When interpolating, they first reference neighboring records to
the nearest node's time grid, or to source-origin time for `pad_zeros=True`.
A negative QSSP reduction starts the record before source origin.
For both QSSP and SPGRN, `pad_zeros=True` uses linear interpolation for
fractional sample offsets and zeros outside the original record.

In QSEIS with Earth flattening, the solver distance in km is
`grn_dist * (6371 - receiver_depth_km) / 6371`. The reduction velocity
is in km/s. The native sampling interval is `time_window / (sampling_num - 1)`.
QSEIS stores this value as `sampling_interval` and records the original
request separately as `requested_sampling_interval`.

`before_p` selects seconds preceding the library P onset in the returned
array. `pad_zeros=True` shifts a reduced-time trace toward source-origin time
and fills exposed samples with zeros. Do not combine these options. They
preserve array length and can discard samples at the opposite end.

`shift=True` recomputes P/S times at the requested location and applies
the P and S offsets on the original time axis, interpolating the segment
between arrivals. A missing S arrival leaves only the P shift. Both P times
must be finite. Validate this approximation against a direct calculation
before phase-sensitive work or crossing phase branches.

With `only_seismograms=False`, main dynamic readers return
`(seismograms, tpts_table, first_p, first_s, source_depth, receiver_depth, distance)`.
The last three values identify nearest library nodes even with waveform
interpolation. `first_p` and `first_s` remain `None` when `shift=False`,
including with `before_p`. QSEIS/QSSP also leave `tpts_table=None` unless a
timing operation needs it. SPGRN reads its table on every query. A missing
physical arrival in TauP is `NaN`, distinct from `None`.

See [reading](guides/reading.md) before assigning plot time axes. These
conventions were checked against current Python assembly/rotation code and
Fortran input/output routines. Inconsistencies are recorded in
[known limitations](guides/troubleshooting.md#known-implementation-limitations).

## Convergence and reproducibility

Choose the shortest period and latest arrival your study needs, then
converge frequency/slowness or harmonic cutoffs, time window, wavenumber
sampling, source duration and model discretization. A small tutorial
demonstrates the workflow; it does not establish numerical accuracy for
another source, distance or frequency band. Save the exact model, generated
inputs, package version, grid and processing settings with published results.

In [QSSP2027](backends/qssp2027.md), set `max_slowness`, `min_harmonic` or
`max_harmonic` to zero to estimate that bound automatically. The default
`harmonic_tolerance` is then `1e-4`. It measures changes in the radial
spectra. Check convergence of the actual waveforms at the distances of
interest, especially for a point source at the receiver depth. At zero
distance and equal depth the point-source response is singular.

Compare both displacement and stress after tightening the QSSP2027
harmonic tolerance or refining the QSEIS2027 wavenumber sampling.
Use the same physical time grid, bandwidth and component order as in the
[regional comparison](guides/backend-comparison.md). A finite array of
the expected shape can still contain truncation error.
