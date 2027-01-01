"""Build QSSP2027 spectra and synthesize three observables for a point source."""
from regional import DT, WINDOW, DURATION, run
from pygrnwang.create_qssp2027_bulk import (
    pre_process_qssp2027, create_grnlib_qssp2027_sequential, check_grnlib_qssp2027,
)

SETTINGS = dict(spec_time_window=WINDOW, max_frequency=0.5 / DT, time_reduction=0.,
                max_slowness=0., min_harmonic=0, max_harmonic=0, harmonic_tolerance=1e-4,
                turning_point_filter=0, turning_point_d1=0., turning_point_d2=6371.,
                free_surface_filter=1, gravity_fc=0., gravity_harmonic=0,
                cal_sph=1, cal_tor=1, source_radius=0., source_duration=DURATION,
                output_observables=[1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0],
                physical_dispersion=0, basis_mode="spgrn")


def build(common):
    pre_process_qssp2027(**common, **SETTINGS)
    create_grnlib_qssp2027_sequential(common["path_green"], cal_spec=True)


if __name__ == "__main__":
    run("qssp2027", build, check_grnlib_qssp2027, SETTINGS)
