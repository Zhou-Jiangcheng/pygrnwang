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
| QSEIS06/2025/2027 | `wavelet_duration`, **number of samples** | Integer duration; multiply by `sampling_interval` to interpret in seconds |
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

SPGRN stores velocity kernels and its reader integrates displacement or
differentiates acceleration. QSSP writes each selected observable directly.
All five regional examples target the same normalized squared half-sinusoid
moment-rate pulse on 0 to `T=64` s, with unit area and centroid 32 s.
They do not apply a separate centroid shift. SPGRN2020 and QSSP2020
apply this pulse natively at the complex frequency used for numerical damping.

For a **positive native** `source_duration`, SPGRN2012's older wavelet
routine evaluates the pulse at real frequency and omits the imaginary
frequency. With a 64 s duration, 4096 s FFT period and 0.01 anti-aliasing
factor, its effective area after damping correction is about 1.0367.
That native API behavior remains unchanged; the factor depends on the
source duration and damping and is not a universal amplitude conversion.
The current SPGRN2012 example avoids that source bias: it sets native
`source_duration=0`, requests the complete 4092 s / 1024-sample impulse
velocity, and applies the analytic 64 s pulse to every Green function in the
damped frequency domain. It writes these to a sibling source-matched library;
reading that library with `output_type="disp"` integrates the matched velocity
once, and only then does the script retain 256 samples.
This forward convolution uses neither source-spectrum division nor fitted
amplitudes or time shifts. The physical source therefore matches the other
regional examples. See the [SPGRN2012 tutorial](backends/spgrn2012.md) for
its native-header, source-sample and archive-hash checks.

The QSEIS regional examples use `wavelet_type=0` with 1024 custom
moment-rate nodes spanning 64 s. For target rate
`r(t) = (2/64) * sin(pi*t/64)**2` on 0–64 s, the written samples are
`r(t) * exp(2*pi*fi*t)`, where
`fi = log(0.01) / (2*pi*4092)`. This compensates for the solver's
real-frequency wavelet transform and subsequent damping correction.
The input samples have area about 0.9647094 and must not be renormalized:
the effective physical pulse has unit area and centroid 32 s.
The verified time-domain and spectral relative L2 errors are below
`1e-5` against the target. See the
[STF construction and checks](guides/backend-comparison.md#matching-the-effective-source-time-function).

Custom QSEIS wavelets require a sample block in the low-level input;
the high-level preprocessor has no custom-array parameter. The regional
example helper installs this block after preprocessing. The readers do not
infer the normalization of type 0; they assume a moment-rate function and
integrate once with `cumsum * dt` for `disp`, `strain`, `stress`, `volume`
or `rota`. The regional examples therefore request those observables
directly. For a custom wavelet shaped as a moment function rather than its
rate, request the rate output (for example `velo`) to receive the stored
kernels unchanged. The default near-distance
tutorials retain their built-in type-2 pulse.

### Sampling band and spatial source

All five regional calculations use `dt=4` s and a requested maximum
frequency of `0.125` Hz, equal to Nyquist. Their 1024-point FFT grid has
spacing `1/4096` Hz; the native inverse transforms zero the Nyquist bin,
so the highest computed frequency is `511/4096 = 0.124755859375` Hz.
These frequency settings are distinct from the source duration or pulse
shape: the 64 s pulse has a characteristic scale `1/64` Hz but is not a
hard frequency cutoff. Frequency `f` is in Hz; angular frequency is
`omega=2*pi*f` in radians per second. The default near-distance QSEIS
introductions retain their 0.5 s sampling and original short windows.

The standard QSEIS06/QSEIS2025 pair uses Gaussian spatial source smoothing
with dimensionless `source_radius_ratio=0.05`; the spherical examples use
point sources with `source_radius=0` km. The QSEIS2025 regional
`--point-source` control sets its ratio to zero while retaining the same
mechanism, effective temporal pulse and frequency band. It reduces part
of the measured residual but does not make the half-space and full-Earth
calculations equivalent. See the
[controlled comparison](guides/backend-comparison.md) for the measured
source-radius effect and remaining differences.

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

For spherical backends, equal positive slowness limits do not guarantee
equal low-frequency harmonic content. In SPGRN2020, `max_slowness=0`
selects a separate full-wavefield branch with automatic slowness selection.
In QSSP2020, `min_harmonic` controls the low-frequency baseline of an
upper cutoff, while `max_harmonic` also affects spatial differential
transformation. Neither parameter describes a band that drops all lower
degrees. The [controlled example comparison](guides/backend-comparison.md)
shows why file, shape and finite-value checks alone cannot establish
waveform accuracy.
