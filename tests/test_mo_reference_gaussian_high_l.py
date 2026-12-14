"""Reference tests for SP shells, mixed 5D/10F & 6D/7F, and h/i (l=5, 6) shells.

Checks both the .fchk path and the .log-only path against Gaussian 16's own
cubegen reference cubes across all ten new reference jobs under
tests/sample_outputs/mo_reference/.
"""

import gzip
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_mo_reference_gaussian as _ref

L = gui_harness.load_isolated("loading")
E = gui_harness.load_isolated("mo_engine")
U = gui_harness.load_isolated("utils")
_BOHR = U.BOHR_TO_ANGSTROM

_ROOT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
)

_JOBS = [
    ("g16_h2o_631gd", 19),
    ("g16_h2o_6311pg2df2p", 52),
    ("g16_ch2t_631gd_uhf", 19),
    ("g16_h2o_ccpvtz_5d10f", 61),
    ("g16_h2o_ccpvtz_6d7f", 62),
    ("g16_h2o_ccpvqz_5d10f", 133),
    ("g16_h2o_ccpv5z", 201),
    ("g16_h2o_ccpv5z_cart", 266),
    ("g16_h2o_ccpv6z", 322),
    ("g16_h2o_ccpv6z_cart", 462),
]


def _unpack_one(src, dest_dir):
    name = os.path.basename(src)
    out_name = name[:-3] if name.endswith(".gz") else name
    dest = os.path.join(dest_dir, out_name)
    opener = gzip.open if name.endswith(".gz") else open
    with opener(src, "rb") as handle, open(dest, "wb") as out:
        out.write(handle.read())
    return dest


def _find_file(job_dir, ext):
    for fn in sorted(os.listdir(job_dir)):
        if fn.endswith(ext) or fn.endswith(ext + ".gz"):
            return os.path.join(job_dir, fn)
    raise FileNotFoundError(f"No {ext} in {job_dir}")


def _build_engine(parser):
    shells = [
        {
            "type": s["l"],
            "center": np.array(s["origin"], dtype=float) / _BOHR,
            "exps": np.array(s["exps"], dtype=float),
            "coeffs": np.array(s["coeffs"], dtype=float),
            "cartesian": bool(s.get("cartesian", False)),
        }
        for s in parser.data["basis_set_shells"]
    ]
    return E.BasisSetEngine(shells)


class TestGaussianReferenceHighL(unittest.TestCase):
    """Verify SP, mixed spherical/Cartesian, h (l=5), and i (l=6) against cubegen."""

    def test_fchk_matches_all_reference_cubes(self):
        for job, expected_nbasis in _JOBS:
            jdir = os.path.join(_ROOT, job)
            fchk_src = _find_file(jdir, ".fchk")
            cubes = sorted(
                os.path.join(jdir, fn)
                for fn in os.listdir(jdir)
                if fn.endswith(".cube.gz")
            )
            self.assertGreaterEqual(len(cubes), 4, job)
            with tempfile.TemporaryDirectory() as td:
                fchk_path = _unpack_one(fchk_src, td)
                parser = L.GaussianParser()
                with open(fchk_path, encoding="utf-8") as handle:
                    L.parse_into(parser, fchk_path, handle.read())
                eng = _build_engine(parser)
                self.assertEqual(eng.n_basis, expected_nbasis, job)
                for cube_path in cubes:
                    cube = _ref.read_cube(cube_path)
                    mo_num = cube["orbitals"][0]
                    fn = os.path.basename(cube_path)
                    spin = (
                        "beta"
                        if "_bmo" in fn
                        else ("alpha" if "_amo" in fn else "restricted")
                    )
                    key = f"{mo_num - 1}_{spin}"
                    coeffs = _ref._overlap.canonical_coefficients(
                        eng,
                        [x["coeff"] for x in parser.data["mo_coeffs"][key]["coeffs"]],
                    )
                    pts = _ref.points(cube["origin"], cube["axes"], cube["counts"])
                    # Stride 8 gives 64,000 points from an 80^3 cube (fast & thorough)
                    vals = eng.evaluate_mo_on_grid(mo_num - 1, pts[::8], coeffs)
                    ref_v = cube["values"][::8]
                    rel_l2 = float(
                        np.linalg.norm(vals - ref_v) / np.linalg.norm(ref_v)
                    )
                    cos = float(
                        np.dot(vals, ref_v)
                        / (np.linalg.norm(vals) * np.linalg.norm(ref_v))
                    )
                    with self.subTest(job=job, cube=fn):
                        self.assertLess(rel_l2, 5e-4)
                        self.assertGreater(cos, 1.0 - 1e-7)

    def test_log_only_matches_shells_and_key_cubes(self):
        """Log-only parsing (no .fchk) gets Cartesian flags and evaluates h/i cubes."""
        for job, expected_nbasis in _JOBS:
            jdir = os.path.join(_ROOT, job)
            log_src = _find_file(jdir, ".log")
            cubes = sorted(
                os.path.join(jdir, fn)
                for fn in os.listdir(jdir)
                if fn.endswith(".cube.gz")
            )
            with tempfile.TemporaryDirectory() as td:
                log_path = _unpack_one(log_src, td)
                parser = L.GaussianParser()
                with open(log_path, encoding="utf-8") as handle:
                    L.parse_into(parser, log_path, handle.read())
                eng = _build_engine(parser)
                self.assertEqual(eng.n_basis, expected_nbasis, job)
                # Check the highest-MO cube (exercises h/i/mixed shells)
                cube_path = cubes[-1]
                cube = _ref.read_cube(cube_path)
                mo_num = cube["orbitals"][0]
                fn = os.path.basename(cube_path)
                spin = (
                    "beta"
                    if "_bmo" in fn
                    else ("alpha" if "_amo" in fn else "restricted")
                )
                key = f"{mo_num - 1}_{spin}"
                coeffs = _ref._overlap.canonical_coefficients(
                    eng,
                    [x["coeff"] for x in parser.data["mo_coeffs"][key]["coeffs"]],
                )
                pts = _ref.points(cube["origin"], cube["axes"], cube["counts"])
                vals = eng.evaluate_mo_on_grid(mo_num - 1, pts[::16], coeffs)
                ref_v = cube["values"][::16]
                cos = float(
                    np.dot(vals, ref_v)
                    / (np.linalg.norm(vals) * np.linalg.norm(ref_v))
                )
                with self.subTest(job=job, cube=fn):
                    self.assertGreater(cos, 1.0 - 1e-5)


if __name__ == "__main__":
    unittest.main()
