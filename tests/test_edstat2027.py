"""Static SI basis, rotation, interpolation and self-interaction checks."""

import json
from pathlib import Path
import tempfile
import unittest
import numpy as np

from pygrnwz.edstat2027 import run_edstat2027, seek_edstat2027
from pygrnwz.wrappers import _get_binary_path


MODEL = [(0, 6000, 3464, 2700), (12000, 6000, 3464, 2700)]
XY = [(0, 0), (3000, 4000), (0, 10000), (6000, -8000), (-1000, 0), (0, 200),
      (-4000, -3000), (100, 0)]


def source(a, pos=(0, 0, 6000)):
    return dict(position_m=pos, moment_tensor_nm=a[:6], force_n=a[6:])


def relative(x, y):
    # Square tiny strains in float64 to avoid underflow at unit moment.
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return np.linalg.norm(x - y) / np.linalg.norm(y)


class TestValidation(unittest.TestCase):
    def test_bad_input(self):
        for kw in ({}, {"sources": []}, {"basis": "not-a-basis"},
                   {"model": MODEL, "source_depths_m": (1, 1, 2), "distances_m": (10, 0, 10)},
                   {"sources": [{"position_m": [0, 0, 10]}], "receivers_m": XY},
                   {"sources": [source(np.ones(8))], "receivers_m": XY}):
            with self.assertRaises(ValueError):
                run_edstat2027(".", **kw)


@unittest.skipUnless(Path(_get_binary_path("edstat2027")).is_file(), "Build EDSTAT2027 first")
class TestStatic(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def test_nine_sources(self):
        run_edstat2027(self.root, model=MODEL, distances_m=(201, 0, 10000),
                       source_depths_m=(2, 6000, 6050))
        for a in np.eye(9):
            ref = run_edstat2027(self.root, sources=[source(a)], receivers_m=XY)
            result = seek_edstat2027(self.root, [source(a)], XY)
            for key in ref:
                self.assertEqual(result[key].dtype, np.float32)
                self.assertLess(relative(result[key].astype(float), ref[key]), 3e-7)
            for name, values in zip(("disp", "strain", "stress", "tilt"),
                                    zip(*(exact(r, a) for r in XY))):
                self.assertLess(relative(result[name], values), .0007, name)

    def test_far_field_sampling(self):
        # These radii were sensitive to the old lookup-table period. Test
        # the signed stress, including weak terms, after removing radial decay.
        r = np.arange(10., 1001.) * 1000
        stations = np.column_stack((r, np.zeros_like(r)))
        model = [[h, 5691.579224966835, 3395.3213997215944, 2700.] for h in (0., 30500.)]
        previous = None
        for rate in (12, 16):
            run_edstat2027(self.root, model=model, distances_m=(1001, 0., 1e6),
                           source_depths_m=(2, 14500., 15500.), receiver_depth_m=15000.,
                           sampling_rate=rate)
            fields = []
            for depth in (14500., 15500.):
                for j, unit in enumerate(np.eye(9)):
                    response = seek_edstat2027(self.root, [source(unit, (0, 0, depth))], stations)
                    fields.append(response["stress"] * r[:, None] ** (3 if j < 6 else 2))
            fields = np.array(fields)
            self.assertTrue(np.isfinite(fields).all())
            self.assertLess(np.abs(fields).max(), 1.)
            # M_NE at 15.5 km, sigma_NE at 880 km. DC3D0 averaged with
            # the table's horizontal Gaussian gives +0.15918169.
            self.assertAlmostEqual(fields[10, 870, 3], .15918169, delta=2e-6)
            if previous is not None:
                np.testing.assert_allclose(fields, previous, rtol=0., atol=2e-6)
            previous = fields

    def test_unverified_quadrature(self):
        run_edstat2027(self.root, model=MODEL, distances_m=(3, 0, 10000),
                       source_depths_m=(2, 6000, 6050))
        path = self.root / "edstat2027.json"
        info = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(info.pop("quadrature_revision"), 2)
        path.write_text(json.dumps(info), encoding="utf-8")
        with self.assertWarnsRegex(RuntimeWarning, "quadrature"):
            seek_edstat2027(self.root, [source(np.eye(9)[1])], XY)

    def test_buried(self):
        src = [source([1e15, -2e15, 3e15, 2e15, 5e15, 8e15, 2e11, -1e11, 0.],
                      (17, 23, 6050)), source(np.ones(9), (0, 0, 6200))]
        xy = [(0, 0), (303, 407), (6000, -8000), (100, 0)]
        ref = run_edstat2027(self.root, model=MODEL, receiver_depth_m=3000,
                             distances_m=(61, 0, 12000), source_depths_m=(3, 6000, 6200),
                             sources=src, receivers_m=xy)
        out = seek_edstat2027(self.root, src, xy)
        for field in out:
            self.assertLess(relative(out[field], ref[field]), 4e-7)

    def test_singular_cell(self):
        run_edstat2027(self.root, model=MODEL, receiver_depth_m=6000,
                       distances_m=(21, 0, 1000), source_depths_m=(3, 6000, 6200))
        for r, depth in [(0, 6000), (20, 6040), (1001, 6200), (400, 6300)]:
            sources = [source(np.ones(9), (0, 0, depth))]
            with self.assertRaises(ValueError):
                seek_edstat2027(self.root, sources, [(r, 0)])
            with self.assertRaises(RuntimeError):
                run_edstat2027(self.root, sources=sources, receivers_m=[(r, 0)])
        out = seek_edstat2027(self.root, [source(np.ones(9))], [(500, 0)])
        for array in out.values():
            self.assertTrue(np.isfinite(array).all())

    def test_shear(self):
        rect = [[1., 0, 0, 6000, 200, 100, 10, 50, 90]]
        kw = dict(sources=rect, receivers_m=XY)
        out = run_edstat2027(self.root, basis="shear", model=MODEL,
                             distances_m=(101, 0, 12000), source_depths_m=(5, 5900, 6300), **kw)
        reused = run_edstat2027(self.root, basis="shear", **kw)
        for name in reused:
            np.testing.assert_array_equal(out[name], reused[name])
        homogeneous = run_edstat2027(self.root, basis="okada", model=(3.24e10, 3.24e10), **kw)
        self.assertTrue(np.isfinite(homogeneous["stress"]).all())

# Reciprocity with surface loads. Differentiate source position by complex step.
mu=2700*3464**2
lam=2700*6000**2-2*mu
nu=lam/(2*(lam+mu))
def green(x):
    r=np.sqrt(x@x)
    h=x[2]
    v=x[:2]
    b=np.zeros((3,3),dtype=x.dtype)
    b[:2,:2]=np.eye(2)/r+np.outer(v,v)/r**3+(1-2*nu)*(np.eye(2)/(r+h)-np.outer(v,v)/r/(r+h)**2)
    b[2,:2]=h*v/r**3+(1-2*nu)*v/r/(r+h)
    b[:2,2]=h*v/r**3-(1-2*nu)*v/r/(r+h)
    b[2,2]=2*(1-nu)/r+h*h/r**3
    return b.T/(4*np.pi*mu)
def exact(rx,a):
    m=a[np.array([[0,1,2],[1,3,4],[2,4,5]])]
    def u(p):
        x=np.array([-p[0],-p[1],6000.])
        return green(x)@a[6:]+sum(green(x+1e-18j*e).imag@v/1e-18 for e,v in zip(np.eye(3),m))
    dx,dy=[(8*(u(rx+h)-u(rx-h))-u(rx+2*h)+u(rx-2*h))/12 for h in np.eye(2)]
    eps=np.array([dx[0],dy[1],-lam/(lam+2*mu)*(dx[0]+dy[1]),(dx[1]+dy[0])/2,0.,0.])
    sig=2*mu*eps
    sig[:3]+=lam*sum(eps[:3])
    return u(rx),eps,sig,np.array([-dx[2],-dy[2]])


if __name__ == "__main__":
    unittest.main()
