"""Synthesize a two-cell rupture on either 2027 regional tutorial library."""
import argparse

import numpy as np

from pygrnwang.finite_fault import synthesize_finite_fault


# The tutorial has one source depth, so the two cells lie in a horizontal plane.
FAULT = dict(
    shape="rectangle", top=(-2., -1., 10.), length_km=4., width_km=2.,
    strike_deg=0., dip_deg=0., n_strike=2, n_dip=1,
    shear_modulus_pa=30e9, slip_m=[[0.10, 0.25]], rake_deg=[[20., 45.]],
    hypocenter_km=(1., 1.), rupture_velocity_km_s=2., rise_time_s=4.,
)
RECEIVER = (600., 0., 3.)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", help="Directory containing green_lib_info.json")
    parser.add_argument("--output-type", default="disp", choices=("disp", "strain", "stress"))
    args = parser.parse_args()
    time, data = synthesize_finite_fault(
        args.library, FAULT, RECEIVER, output_type=args.output_type,
    )
    print(f"{args.output_type}  {time[0]:g} to {time[-1]:g} s  {data.shape}  {data.dtype}")
    print("Peak absolute values in SI units", np.abs(data).max(axis=1))
