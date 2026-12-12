"""MO evaluation against Gaussian 16's own cubegen, from a checkpoint alone.

Reference job (tests/sample_outputs/mo_reference/gaussian_h2o/): H2O,
B3LYP/def2QZVP, Gaussian 16 C.02, pure 5D/7F/9G functions, O-H 0.9572 A,
H-O-H 104.52 deg. 117 basis functions and 117 orbitals, with g functions on O
and f functions on both atoms. The checkpoint is h2o_def2qzvp.fchk; the three
cubes were written by cubegen from that checkpoint on a 40x40x40 grid and are
stored gzip-compressed, byte for byte otherwise. Orbital numbers below are
Gaussian's (1-based): 5 is the HOMO, 6 the LUMO, and 93 the virtual with the
largest O g weight.

No .log of this job was supplied, so only the checkpoint-only load path
(loading.parse_into on a .fchk with no output file beside it) is checked here.
The log path (MO coefficients read from a Pop=Full table at five decimals) and
attaching this checkpoint to its log cannot be checked against these files.

Measured when written (tolerances are in the tests):

(a) C^T S C over all 117 orbitals, with analytic overlaps over the engine's own
    basis functions placed with the checkpoint's Bohr (0.52917721067):
    max |C^T S C - I| = 5.1e-8. The checkpoint stores 9 significant digits.
    With the coordinates the MO dialog gives the engine (Angstrom from
    fchk.py, divided by mo_analysis's 0.529177249) the molecule is scaled by
    7e-8 and the deviation is 1.0e-6, between orbitals 114 and 3 (1-based):
    the two constants disagree, so that number is not the checkpoint's
    precision. Reported, not changed here.

(b) The MO dialog's own path (tree row -> _generate_single_mo -> CalcWorker's
    engine and coefficient vector -> evaluate_mo_on_grid) on all 64000 points
    of each cube, at the origin, axes and counts the cube header prints, in
    Bohr. cubegen writes the checkpoint's coefficients as they are, so the
    phase is fixed and no sign flip is allowed.

        MO  max|diff|  max|cube|  rel. L2   cosine
         5  3.5e-5     0.6358     2.0e-5    1 - 1.9e-10
         6  1.6e-5     0.2747     8.9e-6    1 - 3.8e-11
        93  4.2e-5     0.8525     4.4e-5    1 - 9.6e-10

    The residual is the header, not the orbital. The spacing prints as
    0.254910 (0.305891 for the LUMO's larger box), and cubegen's box is
    symmetric about its centre, so the spacing is 2|x0|/(n-1) = 0.25490954;
    the printed value is off by 4.6e-7 per step, 1.8e-5 Bohr at the far edge,
    and the largest differences sit within 1 Bohr of O, where the orbitals
    are steepest. With the reconstructed spacing the differences fall to the
    cube's six printed digits:

        MO  max|diff|  rel. L2
         5  8.7e-7     1.4e-6
         6  5.4e-7     1.0e-6
        93  1.5e-6     2.0e-6

    Choosing the neighbouring orbital instead (off by one in the numbering)
    gives |cosine| below 5e-6 against these cubes.

What the tests catch (each run against a scratch copy of the package with the
fault put back; the package itself was not changed):

- d(x^2-y^2) with the 6-digit 0.866025 of before 1.8.0: (a) 8.9e-7. The grids
  do not move; these three orbitals carry too little of it.
- f components without the division by N(l,m,n) (the historical f bug):
  (a) 3.1; (b) relative L2 2.9e-3 (MO 5), 1.1e-2 (MO 6), 0.53 (MO 93).
- every g component scaled by g0's normalization instead of its own (the
  historical inconsistent g norms): (a) 0.68; (b) MO 6 5.8e-4, MO 93 0.28
  (cosine 0.985) on the printed grid, MO 5 3.1e-5 on the unrounded one.
- g(+3) with the opposite sign: (a) 2.1; (b) MO 93 0.42 (cosine 0.915), MO 5
  1.2e-4.
- g(-4) with the opposite sign: (a) 1.3; (b) unchanged. MO 93 holds only
  g(+1) and g(+3) on O (coefficients 0.978 and -0.211), so only (a) sees the
  other g components.
"""

import gzip
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_mo_orthonormality as _overlap

_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
    "gaussian_h2o",
)
_FCHK = os.path.join(_DIR, "h2o_def2qzvp.fchk")
# Gaussian's own orbital number -> cube file and the dialog's HOMO/LUMO label.
_CUBES = {
    5: ("h2o_def2qzvp_homo.cube.gz", "HOMO"),
    6: ("h2o_def2qzvp_lumo.cube.gz", "LUMO"),
    93: ("h2o_def2qzvp_mo93.cube.gz", "LUMO+87"),
}
# The checkpoint's own Bohr (CODATA 2014, as fchk.py uses it).
_FCHK_BOHR = 0.52917721067

# 9 significant digits per stored coefficient leave ~5e-8 over 117 orbitals.
_CTSC_TOL = 2e-7
# Against the printed grid: the rounded spacing dominates (see the docstring).
_GRID_REL_L2 = 1e-4
_GRID_MAX = 1e-4  # max|diff| / max|cube|
_GRID_COSINE = 1 - 1e-8
# Against the reconstructed spacing: the cube's six printed digits.
_EXACT_REL_L2 = 5e-6
_EXACT_MAX = 5e-6

L = gui_harness.load_isolated("loading")
M = gui_harness.load_isolated("mo_analysis")


def _load():
    """The checkpoint through the plugin's file loading, with no output beside it."""
    parser = L.GaussianParser()
    with open(_FCHK, encoding="utf-8") as handle:
        L.parse_into(parser, _FCHK, handle.read())
    return parser


def _read_cube(name):
    """Origin, axis vectors and counts (Bohr), the orbital number, and the values."""
    with gzip.open(os.path.join(_DIR, name), "rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    n_atoms, *origin = lines[2].split()[:4]
    n_atoms = int(n_atoms)
    axis_rows = [lines[3 + i].split() for i in range(3)]
    counts = [int(a[0]) for a in axis_rows]
    # A positive count means Bohr; cubegen writes Bohr by default.
    assert all(c > 0 for c in counts)
    axes = np.array([[float(x) for x in a[1:4]] for a in axis_rows])
    atoms = np.array(
        [[float(x) for x in lines[6 + i].split()[2:5]] for i in range(abs(n_atoms))]
    )
    row = 6 + abs(n_atoms)
    orbitals = []
    if n_atoms < 0:
        # Negative atom count: one line listing the orbitals in the file.
        header = [int(x) for x in lines[row].split()]
        orbitals = header[1 : 1 + header[0]]
        row += 1
    values = np.array(" ".join(lines[row:]).split(), dtype=float)
    return np.array(origin, float), axes, counts, atoms, orbitals, values


def _points(origin, axes, counts):
    """Grid points in cube order (z fastest)."""
    i, j, k = np.meshgrid(*(np.arange(n) for n in counts), indexing="ij")
    steps = np.stack([i.ravel(), j.ravel(), k.ravel()], axis=1)
    return origin + steps @ axes


def _compare(values, cube):
    diff = values - cube
    return {
        "max_diff": float(np.abs(diff).max()),
        "max_cube": float(np.abs(cube).max()),
        "rel_l2": float(np.linalg.norm(diff) / np.linalg.norm(cube)),
        "cosine": float(values @ cube / np.linalg.norm(values) / np.linalg.norm(cube)),
    }


class _Reference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parser = _load()
        cls.data = cls.parser.data


class TestCheckpointOnlyLoad(_Reference):
    def test_no_output_file_was_merged(self):
        self.assertEqual(self.data["termination_status"], "Formatted checkpoint")
        self.assertEqual(self.data["atoms"], ["O", "H", "H"])
        self.assertAlmostEqual(self.data["scf_energy"], -76.4728085, places=6)

    def test_pure_shells_up_to_g(self):
        shells = self.data["basis_set_shells"]
        self.assertFalse(any(s["cartesian"] for s in shells))
        self.assertIn(4, {s["l"] for s in shells if s["atom_idx"] == 0})
        self.assertEqual(len(self.data["mo_coeffs"]), 117)


class TestOrbitalsAreOrthonormal(_Reference):
    """(a) C^T S C = I over every orbital, analytic overlaps of the engine's functions."""

    def _engine(self, bohr):
        shells = [
            {
                "type": s["l"],
                "center": np.array(s["origin"], float) / bohr,
                "exps": np.array(s["exps"], float),
                "coeffs": np.array(s["coeffs"], float),
                "cartesian": bool(s["cartesian"]),
            }
            for s in self.data["basis_set_shells"]
        ]
        return _overlap.ENGINE.BasisSetEngine(shells)

    def test_every_orbital_to_the_checkpoints_precision(self):
        engine = self._engine(_FCHK_BOHR)
        overlap = _overlap._overlap_matrix(_overlap._basis_functions(engine))
        mos = sorted(self.data["mo_coeffs"].values(), key=lambda mo: mo["id"])
        c = np.array([_overlap._coefficients(mo) for mo in mos]).T
        self.assertEqual(c.shape, (engine.n_basis, 117))
        # Measured 5.1e-8.
        deviation = np.abs(c.T @ overlap @ c - np.eye(c.shape[1])).max()
        self.assertLess(deviation, _CTSC_TOL)

    def test_orbital_93_has_the_most_oxygen_g(self):
        def g_share(mo):
            c = np.array(_overlap._coefficients(mo))
            on_o_g = np.array(
                [
                    f["atom_idx"] == 0 and f["orb"].lstrip("0123456789").startswith("G")
                    for f in mo["coeffs"]
                ]
            )
            return float((c[on_o_g] ** 2).sum() / (c**2).sum())

        shares = {mo["id"] + 1: g_share(mo) for mo in self.data["mo_coeffs"].values()}
        # Measured 0.41 by squared coefficients (0.79 as a Mulliken share);
        # 95 is next at 0.40. Keeps (b) a test of the g functions.
        self.assertEqual(max(shares, key=shares.get), 93)
        self.assertGreater(shares[93], 0.35)


class TestAgainstCubegen(_Reference):
    """(b) The MO dialog's evaluation on cubegen's grid points."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        saved = M.__file__
        M.__file__ = os.path.join(cls._tmp.name, "mo_analysis.py")
        try:
            # Cubes the dialog would write go to the temp dir, not the fixtures.
            cls.parser.filename = os.path.join(cls._tmp.name, "h2o_def2qzvp.fchk")
            host = MagicMock()
            host.parser = cls.parser
            host.file_path = cls.parser.filename
            cls.dialog = M.MODialog(
                host, cls.data["mo_coeffs"], result_dir=cls._tmp.name
            )
            cls.dialog.parent_dlg = host
            cls.dialog.settings_file = os.path.join(cls._tmp.name, "settings.json")
            cls.workers = {n: cls._worker_for(n) for n in _CUBES}
        finally:
            M.__file__ = saved

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    @classmethod
    def _worker_for(cls, number):
        """Pick Gaussian's orbital *number* in the dialog's tree and capture its worker."""
        rows = {}
        it = M.QTreeWidgetItemIterator(cls.dialog.tree)
        while it.value():
            item = it.value()
            rows[item.text(0)] = (
                item.data(0, M.Qt.ItemDataRole.UserRole),
                item.text(1),
            )
            it += 1
        # The tree numbers orbitals from 0 (an MO dict's id), Gaussian from 1.
        key, label = rows[str(number - 1)]
        captured = []

        class _Worker:
            def __init__(self, *args):
                captured.append(args)
                self.progress_sig = MagicMock()
                self.finished_sig = MagicMock()
                self.finished = MagicMock()

            def start(self):
                pass

        with patch.object(M, "CalcWorker", _Worker):
            cls.dialog._generate_single_mo(key)
        engine, mo_idx, _, _, _, _, coeffs, _ = captured[0]
        return {
            "key": key,
            "label": label,
            "engine": engine,
            "mo_idx": mo_idx,
            "coeffs": coeffs,
        }

    def _evaluate(self, number, points):
        worker = self.workers[number]
        return worker["engine"].evaluate_mo_on_grid(
            worker["mo_idx"], points, worker["coeffs"]
        )

    def test_the_tree_row_is_gaussians_orbital(self):
        for number, (_, label) in _CUBES.items():
            with self.subTest(mo=number):
                worker = self.workers[number]
                self.assertEqual(worker["key"], f"{number - 1}_restricted")
                self.assertEqual(worker["label"], label)
                self.assertEqual(
                    self.data["mo_coeffs"][worker["key"]]["id"], number - 1
                )

    def test_cube_header_matches_the_checkpoint(self):
        coords = np.array(self.data["coords"]) / _FCHK_BOHR
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                _, _, counts, atoms, orbitals, values = _read_cube(name)
                self.assertEqual(orbitals, [number])
                self.assertEqual(counts, [40, 40, 40])
                self.assertEqual(values.size, 40**3)
                # Six printed decimals.
                self.assertLess(np.abs(atoms - coords).max(), 1e-6)

    def test_on_the_printed_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                origin, axes, counts, _, _, cube = _read_cube(name)
                found = _compare(
                    self._evaluate(number, _points(origin, axes, counts)), cube
                )
                # No sign freedom: cubegen uses the checkpoint's own phase.
                self.assertGreater(found["cosine"], _GRID_COSINE, found)
                self.assertLess(found["rel_l2"], _GRID_REL_L2, found)
                self.assertLess(found["max_diff"], _GRID_MAX * found["max_cube"], found)

    def test_on_the_unrounded_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                origin, axes, counts, _, _, cube = _read_cube(name)
                # A symmetric box: spacing = 2|x0|/(n-1), which must round to
                # the printed spacing on every axis.
                step = 2 * abs(origin[0]) / (counts[0] - 1)
                np.testing.assert_allclose(np.diag(axes), step, atol=5e-7)
                self.assertLess(np.abs(axes - np.diag(np.diag(axes))).max(), 1e-12)
                points = _points(origin, np.eye(3) * step, counts)
                found = _compare(self._evaluate(number, points), cube)
                self.assertLess(found["rel_l2"], _EXACT_REL_L2, found)
                self.assertLess(
                    found["max_diff"], _EXACT_MAX * found["max_cube"], found
                )


if __name__ == "__main__":
    unittest.main()
