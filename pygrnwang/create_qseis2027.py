"""Prepare and run QSEIS2027 with the QSEIS2025 library layout."""

from .create_qseis2025 import (
    QSEIS2025_MEMORY_PER_JOB_GB as QSEIS2027_MEMORY_PER_JOB_GB,
    QSEIS2025_NDEPMAX as QSEIS2027_NDEPMAX,
    QSEIS2025_NRMAX as QSEIS2027_NRMAX,
    _call_qseis,
    check_output_qseis2025 as check_output_qseis2027,
    convert_pd2bin_qseis2025 as convert_pd2bin_qseis2027,
    create_dir_qseis2025 as create_dir_qseis2027,
    create_inp_qseis2025 as create_inp_qseis2027,
    qseis2025_output_coms as qseis2027_output_coms,
    read_output_observables_qseis2025 as read_output_observables_qseis2027,
)


def call_qseis2027(
    event_depth, receiver_depth, n_group, path_green, check_finished=False,
    receiver_depth_mode="multi", *, binary=False,
):
    """Run QSEIS2027 on one distance group of prepared per-depth inputs.

    A scalar selects the original one-depth input. A sequence uses MULTI,
    GROUPED or separate invocations according to receiver_depth_mode.
    Set binary=True to write the final grn_<component>.bin files directly.
    """
    return _call_qseis(
        "qseis2027", event_depth, receiver_depth, n_group, path_green,
        check_finished, receiver_depth_mode, binary=binary,
    )
