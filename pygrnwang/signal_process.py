import numpy as np
from scipy import signal


def _shift_window(data, offset):
    """Sample the last axis at input index i + offset, keeping the same shape.

    A positive offset advances the trace by starting the window later.
    Fractional offsets use linear interpolation only between recorded
    samples. Times outside the record are zero. A zero offset returns the
    input array itself.
    """
    n = data.shape[-1]
    # Ignore roundoff when converting a time difference into sample units.
    nearest = round(offset)
    if abs(offset - nearest) <= 8 * np.finfo(float).eps * max(1, abs(offset)):
        offset = nearest
    if offset == 0:
        return data
    out = np.zeros_like(data)
    if abs(offset) >= n:
        return out
    # A fractional sample needs both neighbors inside the record.
    left = int(np.floor(offset))
    fraction = offset - left
    i = max(0, -left)
    j = min(n, n - left - int(fraction != 0))
    if i < j:
        src = data[..., i + left:j + left]
        if fraction:
            src = src + fraction * (data[..., i + left + 1:j + left + 1] - src)
        out[..., i:j] = src
    return out


def taper(data, taper_length=None, max_percentage=0.05) -> np.ndarray:
    """Apply a Hann taper to both ends of a one-dimensional trace.

    Parameters
    ----------
    data : numpy.ndarray
        One-dimensional uniformly sampled signal; input is not modified.
    taper_length : int or None, optional
        Number of samples tapered at each end. None uses max(2, round(len(data)*max_percentage)); keep within the signal length. Default: None.
    max_percentage : float, optional
        Fraction of trace length used at each tapered end when taper_length is None. Default: 0.05.

    Returns
    -------
    tapered : numpy.ndarray
        Same shape and units as the input.

    Raises
    ------
    ValueError
        The taper does not fit the trace.

    Notes
    -----
    The function copies the input and converts integer and boolean samples
    to floating point. For short traces, supply a compatible taper_length.
    """
    data = np.asarray(data)
    data = data.astype(float) if data.dtype.kind in "biu" else data.copy()
    if taper_length is None:
        taper_length = max(2, round(len(data) * max_percentage))
    taper_window = signal.windows.hann(2 * taper_length)
    data[:taper_length] = data[:taper_length] * taper_window[:taper_length]
    data[-taper_length:] = data[-taper_length:] * taper_window[-taper_length:]
    return data


def cal_sos(srate, freq_band, butter_order=4):
    """Design lowpass, highpass or bandpass Butterworth second-order sections.

    Parameters
    ----------
    srate : float
        Sampling rate of the input signal in Hz.
    freq_band : sequence of float or None
        Cutoff pair [low, high] in Hz. Use None or zero for an open end.
    butter_order : int, optional
        Butterworth filter order. Default: 4.

    Returns
    -------
    sos : numpy.ndarray or None
        Shape (number_of_sections, 6); None means that no filtering is needed.

    Raises
    ------
    ValueError
        Requested filter order or nonzero cutoff frequencies are invalid.

    Notes
    -----
    A high cutoff at or above Nyquist is ignored. A nonzero low cutoff
    then selects a highpass filter.
    """
    fn = srate / 2
    low = 0 if freq_band[0] is None else freq_band[0]
    high = 0 if freq_band[1] is None else freq_band[1]
    if (low == 0) and (high != 0) and (high / fn < 1):
        sos = signal.butter(butter_order, high / fn, btype="lowpass", output="sos")
    elif (low != 0) and ((high == 0) or (high / fn >= 1)):
        sos = signal.butter(butter_order, low / fn, btype="highpass", output="sos")
    elif (low != 0) and (high != 0) and (high / fn < 1):
        sos = signal.butter(
            butter_order,
            [low / fn, high / fn],
            btype="bandpass",
            output="sos",
        )
    else:
        sos = None
    return sos


def filter_butter(data: np.ndarray, srate, freq_band, butter_order=4, zero_phase=False):
    """Filter an array along its last axis with a Butterworth filter.

    Parameters
    ----------
    data : numpy.ndarray
        Signal array; filtering acts along the final axis. The input is copied.
    srate : float
        Sampling rate of the input signal in Hz.
    freq_band : sequence of float or None
        Cutoff pair [low, high] in Hz. Use None or zero for an open end.
    butter_order : int, optional
        Butterworth filter order. Default: 4.
    zero_phase : bool, optional
        Filter forward and backward if True. The default single forward
        pass is causal and can shift the timing of waveform features.

    Returns
    -------
    filtered : numpy.ndarray
        Same shape and units as data; a copy is returned even when filtering is disabled.

    Raises
    ------
    ValueError
        Filter parameters are invalid or the trace is too short for zero-phase padding.

    Notes
    -----
    Use [None, None] to skip filtering. Forward and backward filtering
    requires enough samples for padding along the last axis.
    """
    data = data.copy()
    sos = cal_sos(srate, freq_band, butter_order)
    if sos is not None:
        if zero_phase:
            data = signal.sosfiltfilt(sos, data)
        else:
            data = signal.sosfilt(sos, data)
    return data


def resample(data, srate_old: float, srate_new: float, zero_phase=True):
    """Resample a one-dimensional signal with rate-dependent antialias handling.

    Parameters
    ----------
    data : numpy.ndarray
        One-dimensional uniformly sampled signal; input is not modified.
    srate_old : float
        Original positive sampling rate in Hz.
    srate_new : float
        Desired positive sampling rate in Hz.
    zero_phase : bool, optional
        Use zero-phase resampling and filtering by default. False selects
        causal filters, which can introduce a delay.

    Returns
    -------
    resampled : numpy.ndarray
        The length is len(data) * srate_new / srate_old, rounded up for
        polyphase resampling and FIR decimation or to the nearest integer
        for FFT resampling.

    Raises
    ------
    ValueError
        Rates or resulting filter parameters are invalid, or zero-phase padding cannot fit.

    Notes
    -----
    With zero_phase=True, two integer rates use polyphase resampling.
    Otherwise the zero-phase path uses Fourier resampling and applies a
    lowpass filter after upsampling.

    With zero_phase=False, downsampling by an integer factor uses FIR
    decimation. Other rate changes use Fourier resampling with a causal
    lowpass filter before downsampling or after upsampling. Fourier
    resampling assumes the trace repeats periodically.
    """
    if zero_phase:
        if float(srate_old).is_integer() and float(srate_new).is_integer():
            srate_old = int(srate_old)
            srate_new = int(srate_new)
            gcd = np.gcd(srate_new, srate_old)
            p = srate_new // gcd
            q = srate_old // gcd
            data = signal.resample_poly(data, p, q)
        else:
            data = signal.resample(data, round(len(data) * srate_new / srate_old))
            data = filter_butter(
                data=data,
                srate=srate_new,
                freq_band=[0, srate_old / 2],
                zero_phase=zero_phase,
            )
    else:
        q = srate_old / srate_new
        if srate_new < srate_old:
            if q.is_integer():
                data = signal.decimate(
                    data, q=int(q), ftype="fir", zero_phase=zero_phase
                )
            else:
                data = filter_butter(
                    data=data,
                    srate=srate_old,
                    freq_band=[0, srate_new / 2],
                    zero_phase=zero_phase,
                )
                data = signal.resample(x=data, num=round(len(data) / q))
        elif srate_new > srate_old:
            data = signal.resample(data, round(len(data) / q))
            data = filter_butter(
                data=data,
                srate=srate_new,
                freq_band=[0, srate_old / 2],
                zero_phase=zero_phase,
            )
    return data


def linear_interp(data, N_new) -> np.ndarray:
    """Resample a trace by linear interpolation while preserving both endpoints.

    Parameters
    ----------
    data : numpy.ndarray
        One-dimensional uniformly sampled signal; input is not modified.
    N_new : int
        Number of output samples; must be positive.

    Returns
    -------
    interpolated : numpy.ndarray
        Shape (N_new,), retaining the signal units.

    Raises
    ------
    ValueError
        The input is empty or N_new is invalid.

    Notes
    -----
    This function supplies no antialias lowpass filter; use resample for sampled waveform rate changes.
    """
    points_loc = np.arange(0, len(data))
    points_loc_new = np.linspace(0, len(data) - 1, N_new)
    data_new = np.interp(points_loc_new, points_loc, data)
    return data_new
