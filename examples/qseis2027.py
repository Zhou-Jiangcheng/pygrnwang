"""Build a QSEIS2027 point-source library and synthesize three observables."""
from pathlib import Path

from regional import run
from pygrnwang.create_qseis2027_bulk import (
    pre_process_qseis2027, create_grnlib_qseis2027_sequential, check_grnlib_qseis2027,
)

SETTINGS = dict(earth_model_layer_num=24, time_reduction_velo=0, N_each_group=3,
                wavelet_type=1, wavelet_duration=2, flat_earth_transform=True,
                free_surface=0, wavenumber_sampling_rate=12)


def build(common):
    pre_process_qseis2027(**common, **SETTINGS, source_radius_ratio=0.,
                          output_observables=[1, 0, 1, 1, 0])
    create_grnlib_qseis2027_sequential(common["path_green"])


def check(library, check_values):
    # The library metadata omits the disk radius. Check the actual solver
    # record before comparing a reused library with the spherical point source.
    inp = Path(library) / "10.00" / "3.00" / "0_0" / "grn.inp"
    text = inp.read_text(encoding="utf-8-sig")
    _, marker, tail = text.partition("WAVENUMBER INTEGRATION PARAMETERS")
    rows = [line.split("#", 1)[0].strip() for line in tail.splitlines()]
    records = [row for row in rows if row]
    if not marker or len(records) < 2 or list(map(float, records[1].split())) != [1e-6, 0.]:
        raise ValueError("Expected a point source with wavenumber tolerance 1e-6")
    return check_grnlib_qseis2027(library, check_values=check_values)


if __name__ == "__main__":
    run("qseis2027", build, check, SETTINGS)
