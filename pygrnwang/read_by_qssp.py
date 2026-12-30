import hashlib
import json
import os

import numpy as np
import pandas as pd

from .qssp2020inp import s as str_inp
from .signal_process import _shift_window, resample
from .create_qssp2020 import (
    _component_suffixes,
    output_names_qssp2020,
    output_type_list,
    qssp_sampling_num,
)
from .utils import call_exe, check_ascii_table, convert_earth_model_nd2inp, read_failure_log
from .focal_mechanism import check_convert_fm, convert_mt_axis


def hash_read_pars(
    event_lat,
    event_lon,
    event_depth,
    receiver_lat,
    receiver_lon,
    receiver_depth,
    focal_mechanism=None,
    output_observables=None,
):
    geometry = (event_lat, event_lon, event_depth, receiver_lat, receiver_lon, receiver_depth)
    inputs = [list(map(float, geometry))]
    if focal_mechanism is not None:
        inputs.append(list(map(float, check_convert_fm(focal_mechanism))))
    if output_observables is not None:
        inputs.append(list(map(int, output_observables)))
    return hashlib.md5(json.dumps(inputs).encode()).hexdigest()


def create_inp_qssp2020_read(
    read_name,
    path_green,
    event_lat,
    event_lon,
    event_depth,
    receiver_lat,
    receiver_lon,
    receiver_depth,
    focal_mechanism,
    green_info,
):
    spec_time_window = green_info["spec_time_window"]
    sampling_interval = green_info["sampling_interval"]
    max_frequency = green_info["max_frequency"]
    max_slowness = green_info["max_slowness"]
    anti_alias = green_info["anti_alias"]
    turning_point_filter = green_info["turning_point_filter"]
    turning_point_d1 = green_info["turning_point_d1"]
    turning_point_d2 = green_info["turning_point_d2"]
    free_surface_filter = green_info["free_surface_filter"]
    gravity_fc = green_info["gravity_fc"]
    gravity_harmonic = green_info["gravity_harmonic"]
    cal_sph = green_info["cal_sph"]
    cal_tor = green_info["cal_tor"]
    min_harmonic = green_info["min_harmonic"]
    max_harmonic = green_info["max_harmonic"]
    source_radius = green_info["source_radius"]
    source_duration = green_info["source_duration"]
    output_observables = green_info["output_observables"]
    time_window = green_info["time_window"]
    time_reduction = green_info["time_reduction"]
    path_nd = green_info["path_nd"]
    earth_model_layer_num = green_info["earth_model_layer_num"]
    physical_dispersion = green_info["physical_dispersion"]

    path_spec = str(
        os.path.join(
            path_green,
            "GreenSpec",
            "%.2f" % event_depth,
            "%.2f" % receiver_depth,
            "",
        )
    )
    if read_name == "hash":
        read_name = hash_read_pars(
            event_lat,
            event_lon,
            event_depth,
            receiver_lat,
            receiver_lon,
            receiver_depth,
            focal_mechanism,
            output_observables,
        )
    path_func = str(os.path.join(path_green, "read", read_name, ""))
    os.makedirs(path_func, exist_ok=True)

    lines = str_inp.split("\n")
    lines = [line + "\n" for line in lines]
    last_line = [lines[-1]]
    lines_earth_head = lines[141:155]
    lines_earth = lines[155:-1]
    lines = lines[:140]  # cutoff locs

    lines[24] = "%.2f\n" % receiver_depth

    lines[52] = "%.17g  %.17g\n" % (spec_time_window, sampling_interval)
    lines[53] = "%.2f\n" % max_frequency
    lines[54] = "%.2f\n" % max_slowness
    lines[55] = "%.2f\n" % anti_alias
    lines[56] = "%d %.2f %.2f\n" % (
        turning_point_filter,
        turning_point_d1,
        turning_point_d2,
    )
    lines[57] = "6371.0 %d\n" % free_surface_filter

    lines[65] = "%f %d\n" % (gravity_fc, gravity_harmonic)

    lines[75] = "%d %d %d %d\n" % (cal_sph, cal_tor, min_harmonic, max_harmonic)

    lines[86] = "1 %f '%s'\n" % (source_radius, path_spec)
    lines[87] = "%.2f 'Green_%.2fkm' %d\n" % (event_depth, event_depth, 0)

    lines[111] = "1 1\n"
    mt_ned = check_convert_fm(focal_mechanism)
    mt = convert_mt_axis(mt=mt_ned, convert_flag="ned2rtp")
    lines[112] = (
        "1.0 "
        + " ".join("%.17g" % value for value in mt)
        + " %.17g %.17g %.2f 0.0 %f\n" % (event_lat, event_lon, event_depth, source_duration)
    )
    lines[135] = " ".join(["%d" % output_observables[_] for _ in range(11)]) + "\n"
    lines[136] = "'%s'\n" % path_func
    lines[137] = "%.17g\n" % time_window
    lines[138] = "0 0 0\n"
    lines[139] = "0 %f\n" % max_slowness

    lines_receiver = [
        "1\n",
        "%.17g %.17g 'read' %.17g\n" % (receiver_lat, receiver_lon, time_reduction),
    ]

    lines = lines + lines_receiver
    path_inp = os.path.join(path_func, "read.inp")

    if path_nd is not None:
        lines_earth = convert_earth_model_nd2inp(
            path_nd=path_nd, path_output="earth_model.dat"
        )
    if earth_model_layer_num is None:
        earth_model_layer_num = len(lines_earth)
    lines_earth = lines_earth[:earth_model_layer_num]
    lines_earth_head[7] = "%d  %d\n" % (earth_model_layer_num, physical_dispersion)

    with open(path_inp, "w") as fw:
        fw.writelines(lines + lines_earth_head + lines_earth + last_line)
    return path_inp


def call_qssp2020_read(path_green, path_inp, check_finished=False, *, green_info=None):
    """Run the direct synthesis and reuse only verified outputs of the same input."""
    path_inp = os.path.abspath(path_inp)
    sub_dir = os.path.dirname(path_inp)
    path_finished = os.path.join(sub_dir, ".finished")
    with open(path_inp, "rb") as fr:
        signature = "input_sha256=" + hashlib.sha256(fr.read()).hexdigest()

    def output_problem():
        if green_info is None:
            return None
        count = qssp_sampling_num(green_info["time_window"], green_info["sampling_interval"])
        for stem in output_names_qssp2020(green_info["output_observables"]):
            problem = check_ascii_table(os.path.join(sub_dir, stem + ".dat"), count, 2)
            if problem:
                return problem
        return None

    if check_finished and os.path.exists(path_finished):
        with open(path_finished, encoding="utf-8") as fr:
            if signature in fr.read().splitlines() and not output_problem():
                return

    if not call_exe(path_inp, path_finished, "qssp2020"):
        raise RuntimeError("QSSP2020 failed: " + read_failure_log(sub_dir))
    problem = output_problem()
    if problem:
        path_failed = os.path.join(sub_dir, ".failed")
        os.replace(path_finished, path_failed)
        with open(path_failed, "a", encoding="utf-8") as fw:
            fw.write("\n" + problem + "\n")
        raise RuntimeError(problem)
    with open(path_finished, "a", encoding="utf-8") as fw:
        fw.write("\n" + signature + "\n")


def read_by_qssp(
    path_green,
    event_lat,
    event_lon,
    event_depth_km,
    receiver_lat,
    receiver_lon,
    receiver_depth_km,
    focal_mechanism,
    srate,
    read_name="hash",
    output_type="disp",
    green_info=None,
    check_finished=False,
    *,
    center_source=True,
):
    """Run QSSP for one source and receiver using an existing spectral library.

    Parameters
    ----------
    path_green : str
        Absolute library root containing green_lib_info.json and backend subdirectories.
    event_lat : float
        Source latitude in degrees.
    event_lon : float
        Source longitude in degrees.
    event_depth_km : float
        Requested source depth in km, positive down.
    receiver_lat : float
        Receiver latitude in degrees.
    receiver_lon : float
        Receiver longitude in degrees.
    receiver_depth_km : float
        Requested receiver depth in km, positive down.
    focal_mechanism : array_like
        Either [strike, dip, rake] in degrees; [M0, strike, dip, rake]; six NED components [Mnn, Mne, Mnd, Mee, Med, Mdd]; or [M0, six components]. Three angles imply unit moment; seven entries normalize the six-component shape to M0. Moments are in N m.
    srate : float
        Positive output sampling rate in Hz.
    read_name : str, optional
        Output subdirectory name; hash derives it from query parameters. Default: 'hash'.
    output_type : str, optional
        Observable enabled in the library, such as 'disp' (m) or 'velo'
        (m/s). Default: 'disp'.
    green_info : dict or None, optional
        Preloaded green_lib_info.json mapping; None loads it from path_green. Default: None.
    check_finished : bool, optional
        Reuse complete files from a successful run with identical generated inputs. Default: False.
    center_source : bool, optional
        Advance by half the source duration, rounded to native samples.
        Set to False to retain QSSP's native timing. Default: True.

    Returns
    -------
    seismograms : numpy.ndarray
        Shape (components, samples) at the requested sampling rate. Vector
        components are east, north and up. Tensor components are EE, EN,
        EU, NN, NU and UU. Gravimeter output has one component.

    Raises
    ------
    OSError
        Required inputs or outputs cannot be accessed.
    ValueError
        Parameters do not describe a supported grid or observable.
    RuntimeError
        The backend failed or produced incomplete output.

    Notes
    -----
    The default directory name includes geometry, mechanism and output flags.
    Reuse checks the generated input file but cannot detect changed spectra
    with identical filenames. Recompute after replacing those spectra.
    Use center_source=False to compare with seek_qssp2020. With a 1 s
    source and 0.5 s native samples, the default advances the waveform
    by one sample before resampling and fills the exposed tail with zeros.
    """
    if green_info is None:
        with open(os.path.join(path_green, "green_lib_info.json"), "r") as fr:
            green_info = json.load(fr)
    srate_grn = 1 / green_info["sampling_interval"]
    if output_type not in output_type_list or not green_info["output_observables"][
        output_type_list.index(output_type)
    ]:
        raise ValueError("Unsupported or disabled QSSP output_type: %s" % output_type)
    sampling_num = qssp_sampling_num(
        green_info["time_window"], green_info["sampling_interval"]
    )
    grn_dep_list = green_info["event_depth_list"]
    grn_receiver_list = green_info["receiver_depth_list"]
    if not isinstance(grn_dep_list, list):
        grn_dep_source = grn_dep_list
    else:
        grn_dep_source = grn_dep_list[
            np.argmin(np.abs(event_depth_km - np.array(grn_dep_list)))
        ]
    if not isinstance(grn_receiver_list, list):
        grn_dep_receiver = grn_receiver_list
    else:
        grn_dep_receiver = grn_receiver_list[
            np.argmin(np.abs(receiver_depth_km - np.array(grn_receiver_list)))
        ]

    path_inp = create_inp_qssp2020_read(
        read_name=read_name,
        path_green=path_green,
        event_lat=event_lat,
        event_lon=event_lon,
        event_depth=grn_dep_source,
        receiver_lat=receiver_lat,
        receiver_lon=receiver_lon,
        receiver_depth=grn_dep_receiver,
        focal_mechanism=focal_mechanism,
        green_info=green_info,
    )
    call_qssp2020_read(
        path_green=path_green, path_inp=path_inp, check_finished=check_finished,
        green_info=green_info,
    )

    enz_list = _component_suffixes(output_type)

    path_func = os.path.dirname(path_inp)
    data_enz = np.zeros((sampling_num, len(enz_list)))
    for i_enz in range(len(enz_list)):
        df = pd.read_csv(
            os.path.join(path_func, "_%s%s.dat" % (output_type, enz_list[i_enz])),
            sep="\\s+",
        )
        data_enz[:, i_enz] = df["read"].values

    seismograms = data_enz.T

    if center_source:
        conv_shift = round(green_info["source_duration"] * srate_grn / 2)
        seismograms = _shift_window(seismograms, conv_shift)

    len_after_resample = round(sampling_num * srate / srate_grn)
    seismograms_resample = np.zeros((seismograms.shape[0], len_after_resample))
    for i in range(seismograms.shape[0]):
        seismograms_resample[i] = resample(
            seismograms[i], srate_old=srate_grn, srate_new=srate, zero_phase=True
        )[:len_after_resample]

    return seismograms_resample
