"""Run matching 2027 point-source tutorials on the same time and distance grids."""
import numpy as np

from common import (MECHANISM, MOMENT_NM, finish, parser_for, prepare,
                    require_library_settings, save_waveforms)
from pygrnwang.read_syn import read_syn

DISTANCES = [300., 600., 900.]
DT, N, DURATION = 2., 512, 32.
WINDOW = (N - 1) * DT
KEEP = 256
SUPPRESSION = 0.01
RECEIVER = 3.


def matched_integral(rates):
    """Replace the short real-frequency pulse with the damped 32 s pulse."""
    # qswavelet uses real frequencies. At 2*dt the denominator stays away
    # from zero below Nyquist, so no spectral water level is required.
    f = np.fft.rfftfreq(N, DT)[:-1]
    x = 2 * DT * f
    source = np.exp(-1j * np.pi * x) * np.sinc(x) / (1 - x*x)
    fi = np.log(SUPPRESSION) / (2 * np.pi * WINDOW)
    z = DURATION * (f + 1j * fi)
    target = 1j * np.expm1(-2j * np.pi * z) / (2 * np.pi * z * (1 - z*z))
    damping = np.exp(2 * np.pi * fi * np.arange(N) * DT)
    spectrum = np.fft.rfft(rates * damping)
    spectrum[..., :-1] *= target / source
    spectrum[..., -1] = 0
    v = np.fft.irfft(spectrum, n=N) / damping
    # QSSP's integrated records start at zero, then accumulate v(dt), v(2dt), ...
    result = np.zeros_like(v)
    result[..., 1:] = DT * np.cumsum(v[..., 1:], axis=-1)
    return result.astype(np.float32)


def run(backend, build, check, settings):
    args = parser_for(backend).parse_args()
    output, library, model, report, started = prepare(
        args, backend.upper(), dict(receiver_depth_km=RECEIVER))
    common = dict(event_depth_list=[10.], receiver_depth_list=[RECEIVER],
                  sampling_interval=DT, time_window=WINDOW, anti_alias=SUPPRESSION)
    if not args.reuse:
        build(dict(common, processes_num=1, path_green=library, path_nd=model,
                   dist_range=[DISTANCES[0], DISTANCES[-1]], delta_dist=300.))
    require_library_settings(library, backend=backend, sampling_num=N,
                             grn_dist_range=[DISTANCES[0], DISTANCES[-1]],
                             grn_delta_dist=300., **common, **settings)
    problems = check(library, check_values=True)
    if problems:
        raise ValueError(problems)
    for name, rate, labels, unit in [
        ("disp", "velo", ["E", "N", "U"], "m"),
        ("strain", "strain_rate", ["EE", "EN", "EU", "NN", "NU", "UU"], "1"),
        ("stress", "stress_rate", ["EE", "EN", "EU", "NN", "NU", "UU"], "Pa"),
    ]:
        records = []
        for distance in DISTANCES:
            raw = read_syn(method=backend, path_green=library, event_depth_km=10.,
                           receiver_depth_km=RECEIVER, dist_km=distance, az_deg=30.,
                           focal_mechanism=[MOMENT_NM, *MECHANISM], srate=1 / DT,
                           output_type=rate if backend == "qseis2027" else name,
                           rotate=True, before_p=None, shift=False, pad_zeros=False)
            if raw.shape != (len(labels), N) or not np.isfinite(raw).all():
                raise ValueError(f"Invalid full record for {name} at {distance} km")
            waves = matched_integral(raw) if backend == "qseis2027" else raw
            records.append(waves[:, :KEEP].astype(np.float32))
        save_waveforms(output, report, name, records, DISTANCES, DT, labels, unit,
                       expected_samples=KEEP, time_limits=(0, (KEEP - 1) * DT))
    report.update(distances_km=DISTANCES, native_samples=N, sampling_interval_s=DT,
                  source_duration_s=DURATION, source_radius_km=0., settings=settings,
                  time_window_s=WINDOW, max_frequency_hz=0.5 / DT,
                  output_time_range_s=[0., (KEEP - 1) * DT])
    finish(output, report, started)
