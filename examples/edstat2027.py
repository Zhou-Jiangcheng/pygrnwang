"""Build a static library and sum a full moment tensor and a single force."""

from pathlib import Path
import numpy as np

from pygrnwang.edstat2027 import run_edstat2027, seek_edstat2027
from pygrnwang.finite_fault import synthesize_finite_fault


def main():
    root = Path("edstat-example")
    model = [(0, 5200, 3000, 2500), (4000, 5200, 3000, 2500),
             (4000, 6000, 3464, 2700), (12000, 6000, 3464, 2700)]
    sources = [
        {"position_m": (0, 0, 6000), "moment_tensor_nm": (1e15, -4e15, -3e15, 2e15, 5e15, 1e15)},
        {"position_m": (0, 0, 6100), "force_n": (-1e11, 3e11, -1e11)},
    ]
    xy = [(0, 0), (3000, 4000), (0, 10000)]
    direct = run_edstat2027(root, model=model, distances_m=(101, 0, 10000),
                            source_depths_m=(5, 5900, 6300), sources=sources,
                            receivers_m=xy)
    cached = seek_edstat2027(root, sources, xy)
    for name, ref in direct.items():
        np.testing.assert_allclose(cached[name], ref, rtol=2e-6, atol=1e-7*np.max(abs(ref)))
    print("Stress (NN EE DD NE ED DN), Pa")
    print(cached["stress"])

    # The shared fault interface takes km and returns ENU components.
    fault = dict(
        shape="rectangle", center=(0., 0., 6.1), length_km=2., width_km=0.4,
        n_strike=2, n_dip=2, strike_deg=15., dip_deg=30., rake_deg=90.,
        slip_m=[[0.1, 0.2], [0., 0.15]], shear_modulus_pa=30e9,
    )
    time_s, stress = synthesize_finite_fault(
        "edstat-example", fault, [[3., 4., 0.], [-2., 1., 0.]], output_type="stress",
    )
    assert time_s is None and stress.shape == (2, 6)
    print("Finite-fault stress (EE EN EU NN NU UU), Pa")
    print(stress)


if __name__ == "__main__":
    main()
