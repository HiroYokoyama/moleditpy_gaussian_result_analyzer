"""MO evaluation against Gaussian 16's own cubegen: checkpoint, log, and both.

Reference job (tests/sample_outputs/mo_reference/gaussian_h2o/): H2O,
B3LYP/def2QZVP, Gaussian 16 C.02, pure 5D/7F/9G functions, O-H 0.9572 A,
H-O-H 104.52 deg. 117 basis functions and 117 orbitals, with g functions on O
and f functions on both atoms. The checkpoint is h2o_def2qzvp.fchk; the three
cubes were written by cubegen from that checkpoint on a 40x40x40 grid and are
stored gzip-compressed, byte for byte otherwise. Orbital numbers below are
Gaussian's (1-based): 5 is the HOMO, 6 the LUMO, and 93 the virtual with the
largest O g weight.

The job's log, h2o_def2qzvp.log (Pop=Full GFInput IOp(6/7=3), put through
tools/sanitize_gaussian_log.py), is stored gzip-compressed and unpacked into a
temporary directory, so the file loading (loading.parse_into) sees it alone or
beside the checkpoint, as a user would open it. Its MO table prints five
decimals. (a)-(c) load the checkpoint alone, (d) the log alone, (e) the log
with the checkpoint beside it.

Measured when written (tolerances are in the tests):

(a) C^T S C over all 117 orbitals, with analytic overlaps over the engine's own
    basis functions: max |C^T S C - I| = 5.1e-8, both with the centres put back
    in Bohr here and through the MO dialog's own engine. The checkpoint stores
    9 significant digits. Up to 1.8.0 fchk.py converted the checkpoint's Bohr
    with 0.52917721067 and the dialog converted back with mo_engine's
    0.529177249, so the molecule the dialog evaluated was scaled by 7e-8 and
    the deviation was 1.0e-6, between orbitals 114 and 3; both now use
    utils.BOHR_TO_ANGSTROM (mo_engine's value), and the shell centres the
    engine receives are the checkpoint's Bohr to within one rounding.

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

(c) Numbering. The tree, the cube file name and the cube's comment carry
    Gaussian's number: row "93" is the dict key "92_restricted" (id 92), and
    its cube is h2o_def2qzvp_MO_93.cube, commented "MO 93_restricted". Up to
    1.8.0 the tree showed the id, so row "93" was Gaussian's MO 94, and the
    cube of MO 93 was written as h2o_def2qzvp_MO_92.cube.

(d) The log alone. The same 37 shells, function labels and order as the
    checkpoint; exponents and contraction coefficients within 3.7e-9 and
    1.6e-9 relative, shell centres (Angstrom, six decimals) within 4.6e-7.
    Orbital by orbital under the same key: coefficients within 4.999e-6 (half
    a unit in the fifth decimal), energies within 4.96e-6 Eh, the same
    occupations, and no orbital with the opposite phase (Gaussian writes the
    same phase into both files, so no sign is matched). C^T S C over all 117
    orbitals through the dialog's engine: 2.3e-5 (orbital 4 with itself),
    against test_mo_orthonormality's 1e-4 for five decimals. On the grids the
    five decimals dominate:

        MO  printed: max|diff|/max  rel. L2    unrounded: max|diff|/max  rel. L2
         5           5.8e-5         2.8e-5                9.3e-6         1.9e-5
         6           1.2e-4         2.9e-5                6.9e-5         2.9e-5
        93           5.5e-5         5.1e-5                1.1e-5         2.3e-5

    cosine at least 1 - 1.3e-9.

(e) The log with the checkpoint beside it. Opening the log reads it and takes
    the orbitals from the checkpoint ("Orbitals from h2o_def2qzvp.fchk."), and
    opening the checkpoint reads the log beside it; either way the
    coefficients, energies and occupations are the checkpoint's exactly,
    C^T S C is 5.1e-8 and the grids are those of (b).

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
- primitive normalizations averaged over a shell: (a) 3.7e5; (b) cosine 0.78
  (MO 5) down to 0.22 (MO 93).
- the log's column numbers taken as 0-based (every orbital shifted by one):
  (d) the keys differ; on the grids cosine below 5e-6 and relative L2 1.41.
- the log's coefficients kept to four decimals: (d) 5.5e-5 against the
  checkpoint; grids from the log relative L2 1.7e-4 (MO 5), 2.3e-4 (MO 6).
- the checkpoint beside the log not attached: (e) the note, the exact
  coefficients, C^T S C, and the unrounded grids (1.8e-5 to 2.9e-5, the log's).
- the log beside an opened checkpoint not read: (e) the status stays
  "Formatted checkpoint".
- orbital numbers shown from 0: (b), (c), (d) and (e) all fail; the row "93"
  then draws MO 94 (cosine 1.4e-7).
"""

import gzip
import os
import re
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_fixture_privacy as _privacy
import test_mo_orthonormality as _overlap

_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
    "gaussian_h2o",
)
_FCHK = os.path.join(_DIR, "h2o_def2qzvp.fchk")
_ENGINE_SRC = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "..",
    "gaussian_result_analyzer",
    "mo_engine.py",
)
# Gaussian's own orbital number -> cube file and the dialog's HOMO/LUMO label.
_CUBES = {
    5: ("h2o_def2qzvp_homo.cube.gz", "HOMO"),
    6: ("h2o_def2qzvp_lumo.cube.gz", "LUMO"),
    93: ("h2o_def2qzvp_mo93.cube.gz", "LUMO+87"),
}
L = gui_harness.load_isolated("loading")
M = gui_harness.load_isolated("mo_analysis")
F = gui_harness.load_isolated("fchk")
U = gui_harness.load_isolated("utils")

# The plugin's one Bohr: fchk.py, the MO dialog, vis.py and mo_engine.
_BOHR = U.BOHR_TO_ANGSTROM

# 9 significant digits per stored coefficient leave ~5e-8 over 117 orbitals.
_CTSC_TOL = 2e-7
# Against the printed grid: the rounded spacing dominates (see the docstring).
_GRID_REL_L2 = 1e-4
_GRID_MAX = 1e-4  # max|diff| / max|cube|
_GRID_COSINE = 1 - 1e-8
# Against the reconstructed spacing: the cube's six printed digits.
_EXACT_REL_L2 = 5e-6
_EXACT_MAX = 5e-6
# The log's Pop=Full table prints five decimals: 5e-6 per coefficient.
_LOG_DIGITS = 5.1e-6
# From the log those five decimals dominate both grids (see the docstring).
_LOG_GRID_MAX = 2e-4
_LOG_EXACT_REL_L2 = 5e-5
_LOG_EXACT_MAX = 1e-4


def _load(path=_FCHK):
    """One file through the plugin's file loading, with whatever sits beside it."""
    parser = L.GaussianParser()
    with open(path, encoding="utf-8") as handle:
        L.parse_into(parser, path, handle.read())
    return parser


def unpack(source, names, target):
    """Copy fixtures into *target*, decompressing the ones stored as .gz."""
    os.makedirs(target, exist_ok=True)
    for name in names:
        src = os.path.join(source, name)
        dest = os.path.join(target, name[:-3] if name.endswith(".gz") else name)
        opener = gzip.open if name.endswith(".gz") else open
        with opener(src, "rb") as handle, open(dest, "wb") as out:
            out.write(handle.read())
    return target


def read_cube(path):
    """Origin, axis vectors and counts (Bohr), the orbital numbers, the values, and
    the two comment lines."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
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
    return {
        "origin": np.array(origin, float),
        "axes": axes,
        "counts": counts,
        "atoms": atoms,
        "orbitals": orbitals,
        "values": values,
        "comments": [lines[0].strip(), lines[1].strip()],
    }


def _read_cube(name):
    """The fields of one of this job's cubes, as a tuple."""
    cube = read_cube(os.path.join(_DIR, name))
    return (
        cube["origin"],
        cube["axes"],
        cube["counts"],
        cube["atoms"],
        cube["orbitals"],
        cube["values"],
    )


def points(origin, axes, counts):
    """Grid points in cube order (z fastest)."""
    i, j, k = np.meshgrid(*(np.arange(n) for n in counts), indexing="ij")
    steps = np.stack([i.ravel(), j.ravel(), k.ravel()], axis=1)
    return origin + steps @ axes


_points = points


def unrounded_step(cube):
    """cubegen's spacing: its box is symmetric, so 2|x0|/(n-1)."""
    return 2 * abs(cube["origin"][0]) / (cube["counts"][0] - 1)


def compare(values, cube):
    """max|diff|, max|cube|, relative L2 and cosine of *values* against *cube*."""
    diff = values - cube
    return {
        "max_diff": float(np.abs(diff).max()),
        "max_cube": float(np.abs(cube).max()),
        "rel_l2": float(np.linalg.norm(diff) / np.linalg.norm(cube)),
        "cosine": float(values @ cube / np.linalg.norm(values) / np.linalg.norm(cube)),
    }


_compare = compare


def ctsc_deviation(engine, mos):
    """max |C^T S C - I| over *mos*, with analytic overlaps of the engine's functions."""
    overlap = _overlap._overlap_matrix(_overlap._basis_functions(engine))
    ordered = sorted(mos, key=lambda mo: mo["id"])
    c = np.array(
        [
            _overlap.canonical_coefficients(engine, _overlap._coefficients(mo))
            for mo in ordered
        ]
    ).T
    assert c.shape == (engine.n_basis, len(ordered))
    return float(np.abs(c.T @ overlap @ c - np.eye(c.shape[1])).max())


def open_mo_dialog(parser, tmp):
    """The MO dialog over *parser*, with its settings and cubes kept in *tmp*."""
    saved = M.__file__
    M.__file__ = os.path.join(tmp, "mo_analysis.py")
    try:
        # Cubes the dialog would write go to the temp dir, not the fixtures.
        parser.filename = os.path.join(tmp, os.path.basename(parser.filename))
        host = MagicMock()
        host.parser = parser
        host.file_path = parser.filename
        dialog = M.MODialog(host, parser.data["mo_coeffs"], result_dir=tmp)
        dialog.parent_dlg = host
        dialog.settings_file = os.path.join(tmp, "settings.json")
        return dialog
    finally:
        M.__file__ = saved


def tree_rows(dialog):
    """{number shown: (dict key, HOMO/LUMO label, occupation shown)} of the tree."""
    rows = {}
    it = M.QTreeWidgetItemIterator(dialog.tree)
    while it.value():
        item = it.value()
        assert item.text(0) not in rows, item.text(0)
        rows[item.text(0)] = (
            item.data(0, M.Qt.ItemDataRole.UserRole),
            item.text(1),
            item.text(2),
        )
        it += 1
    return rows


def capture_worker(dialog, row):
    """Pick the tree row *row* and capture the worker the dialog would start."""
    key, label, occupation = tree_rows(dialog)[row]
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
        dialog._generate_single_mo(key)
    engine, mo_idx, _, _, _, _, coeffs, out_path = captured[0]
    return {
        "key": key,
        "label": label,
        "occupation": occupation,
        "engine": engine,
        "mo_idx": mo_idx,
        "coeffs": coeffs,
        "out_path": out_path,
    }


def evaluate(worker, grid):
    """The orbital the dialog's worker would write, on *grid* (Bohr)."""
    return worker["engine"].evaluate_mo_on_grid(
        worker["mo_idx"], grid, worker["coeffs"]
    )


class _Reference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parser = _load()
        cls.data = cls.parser.data


class TestReferenceFixturesArePrivate(unittest.TestCase):
    """test_fixture_privacy's rules, for every file under mo_reference/."""

    def test_no_identifying_text(self):
        root = os.path.dirname(_DIR)
        names = sorted(
            os.path.join(folder, name)
            for folder, _, files in os.walk(root)
            for name in files
        )
        self.assertGreater(len(names), 10)
        for path in names:
            opener = gzip.open if path.endswith(".gz") else open
            with opener(path, "rt", encoding="utf-8") as handle:
                lines = handle.read().splitlines()
            text = "\n".join(lines)
            for label, pattern in _privacy._FORBIDDEN.items():
                with self.subTest(fixture=os.path.relpath(path, root), kind=label):
                    self.assertIsNone(pattern.search(text))
            for i, line in enumerate(lines):
                if _privacy._ARCHIVE.match(line):
                    fields = re.split(r"[\\|]", "".join(r[1:] for r in lines[i : i + 3]))
                    with self.subTest(fixture=os.path.relpath(path, root)):
                        self.assertEqual(fields[2], "HOST")
                        self.assertEqual(fields[7], "USER")
                        self.assertEqual(fields[8], "DATE")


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


class TestOneBohrConstant(unittest.TestCase):
    """fchk.py, vis.py and mo_engine convert with the same Bohr as the dialog."""

    def test_mo_engine_converts_with_the_shared_constant(self):
        with open(_ENGINE_SRC, encoding="utf-8") as handle:
            found = re.findall(r"BOHR_TO_ANG = ([0-9.]+)", handle.read())
        self.assertEqual(len(found), 2)
        self.assertEqual({float(v) for v in found}, {_BOHR})

    def test_the_checkpoint_reader_and_the_viewer_share_it(self):
        self.assertEqual(F.BOHR_TO_ANGSTROM, _BOHR)
        self.assertEqual(gui_harness.load_isolated("vis").BOHR_TO_ANG, _BOHR)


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
        engine = self._engine(_BOHR)
        overlap = _overlap._overlap_matrix(_overlap._basis_functions(engine))
        mos = sorted(self.data["mo_coeffs"].values(), key=lambda mo: mo["id"])
        c = np.array(
            [
                _overlap.canonical_coefficients(engine, _overlap._coefficients(mo))
                for mo in mos
            ]
        ).T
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


class _CubegenChecks:
    """The MO dialog's evaluation on cubegen's grid points, for one way of loading."""

    #: Tolerances against the printed and the unrounded grid (see the docstring).
    grid_rel_l2 = _GRID_REL_L2
    grid_max = _GRID_MAX
    exact_rel_l2 = _EXACT_REL_L2
    exact_max = _EXACT_MAX

    @classmethod
    def load(cls, tmp):
        """The parser for this way of opening the job; *tmp* is free to use."""
        raise NotImplementedError

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        cls.parser = cls.load(cls._tmp.name)
        cls.data = cls.parser.data
        cls.dialog = open_mo_dialog(cls.parser, cls._tmp.name)
        cls.workers = {n: capture_worker(cls.dialog, str(n)) for n in _CUBES}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def _evaluate(self, number, grid):
        return evaluate(self.workers[number], grid)

    def test_the_tree_row_is_gaussians_orbital(self):
        for number, (_, label) in _CUBES.items():
            with self.subTest(mo=number):
                worker = self.workers[number]
                self.assertEqual(worker["key"], f"{number - 1}_restricted")
                self.assertEqual(worker["label"], label)
                self.assertEqual(
                    self.data["mo_coeffs"][worker["key"]]["id"], number - 1
                )

    def test_the_cube_file_carries_gaussians_number(self):
        for number in _CUBES:
            with self.subTest(mo=number):
                self.assertEqual(
                    os.path.basename(self.workers[number]["out_path"]),
                    f"h2o_def2qzvp_MO_{number}.cube",
                )

    def test_on_the_printed_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                origin, axes, counts, _, _, cube = _read_cube(name)
                found = _compare(
                    self._evaluate(number, _points(origin, axes, counts)), cube
                )
                # No sign freedom: cubegen uses the checkpoint's own phase.
                self.assertGreater(found["cosine"], _GRID_COSINE, found)
                self.assertLess(found["rel_l2"], self.grid_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.grid_max * found["max_cube"], found
                )

    def test_on_the_unrounded_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                origin, axes, counts, _, _, cube = _read_cube(name)
                # A symmetric box: spacing = 2|x0|/(n-1), which must round to
                # the printed spacing on every axis.
                step = 2 * abs(origin[0]) / (counts[0] - 1)
                np.testing.assert_allclose(np.diag(axes), step, atol=5e-7)
                self.assertLess(np.abs(axes - np.diag(np.diag(axes))).max(), 1e-12)
                grid = _points(origin, np.eye(3) * step, counts)
                found = _compare(self._evaluate(number, grid), cube)
                self.assertLess(found["rel_l2"], self.exact_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.exact_max * found["max_cube"], found
                )


class TestAgainstCubegen(_CubegenChecks, unittest.TestCase):
    """(b) and (c): the checkpoint alone."""

    @classmethod
    def load(cls, tmp):
        return _load()

    def test_the_written_cube_names_the_same_orbital_as_its_file(self):
        worker = self.workers[93]
        out = worker["out_path"]
        self.addCleanup(lambda: os.path.exists(out) and os.remove(out))
        M.CalcWorker(
            worker["engine"],
            worker["key"],
            3,
            1.0,
            self.data["atoms"],
            self.data["coords"],
            worker["coeffs"],
            out,
        ).run()
        with open(out, encoding="utf-8") as handle:
            self.assertEqual(
                handle.readline().strip(),
                "Gaussian Result Analyzer Cube File: MO 93_restricted",
            )
        # The dialog reuses it for row 93.
        self.assertEqual(self.dialog.cached_cube_path("93"), out)

    def test_a_cube_named_from_0_is_not_reused(self):
        """1.8.0 wrote MO 94 (id 93) to the name that now means MO 93."""
        out = self.workers[93]["out_path"]
        os.makedirs(os.path.dirname(out), exist_ok=True)
        self.addCleanup(lambda: os.path.exists(out) and os.remove(out))
        with open(out, "w", encoding="utf-8") as handle:
            handle.write("Gaussian Analyzer Cube File: MO 94_restricted\n")
        self.assertIsNone(self.dialog.cached_cube_path("93"))

    def test_the_dialogs_engine_is_orthonormal_to_the_checkpoints_precision(self):
        """(a) through the engine the dialog built, not one placed by the test."""
        engine = self.workers[5]["engine"]
        # Measured 5.1e-8; 1.0e-6 when the two Bohr constants disagreed.
        deviation = ctsc_deviation(engine, self.data["mo_coeffs"].values())
        self.assertLess(deviation, _CTSC_TOL)

    def test_the_engine_gets_the_checkpoints_bohr_back(self):
        with open(_FCHK, encoding="utf-8") as handle:
            sections = F.read_sections(handle.read())
        bohr = np.array(sections["Current cartesian coordinates"], float).reshape(-1, 3)
        engine = self.workers[5]["engine"]
        shells = self.data["basis_set_shells"]
        self.assertEqual(len(engine.shells), len(shells))
        centres = np.array([sh["center"] for sh in engine.shells])
        expected = bohr[[s["atom_idx"] for s in shells]]
        # x * c / c: at most one rounding (7e-8 relative before 1.8.1).
        relative = np.abs(centres - expected).max() / np.abs(expected).max()
        self.assertLess(relative, 4e-16)

    def test_cube_header_matches_the_checkpoint(self):
        coords = np.array(self.data["coords"]) / _BOHR
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                _, _, counts, atoms, orbitals, values = _read_cube(name)
                self.assertEqual(orbitals, [number])
                self.assertEqual(counts, [40, 40, 40])
                self.assertEqual(values.size, 40**3)
                # Six printed decimals.
                self.assertLess(np.abs(atoms - coords).max(), 1e-6)


def _orbital_table(data):
    """{dict key: (function labels, coefficients, energy, occupation)}."""
    return {
        key: (
            [(c["atom_idx"], c["orb"]) for c in mo["coeffs"]],
            np.array([c["coeff"] for c in mo["coeffs"]]),
            mo["energy"],
            mo["occ"],
        )
        for key, mo in data["mo_coeffs"].items()
    }


def compare_orbitals(test, log_data, fchk_data):
    """(d) The log's orbitals against the checkpoint's, number by number."""
    log, fchk = _orbital_table(log_data), _orbital_table(fchk_data)
    test.assertEqual(sorted(log), sorted(fchk))
    worst = worst_energy = 0.0
    for key, (labels, c_log, energy, occupation) in log.items():
        labels_f, c_fchk, energy_f, occupation_f = fchk[key]
        # The same functions in the same order.
        test.assertEqual(labels, labels_f, key)
        test.assertEqual(occupation, occupation_f, key)
        # The log and the checkpoint carry the same phase: no sign is matched.
        test.assertGreater(float(c_log @ c_fchk), 0.0, key)
        worst = max(worst, float(np.abs(c_log - c_fchk).max()))
        worst_energy = max(worst_energy, abs(energy - energy_f))
    # Five printed decimals: at most half a unit in the last place, plus the
    # checkpoint's own rounding.
    test.assertLess(worst, _LOG_DIGITS)
    test.assertLess(worst_energy, _LOG_DIGITS)
    return worst, worst_energy


class TestLogOnly(_CubegenChecks, unittest.TestCase):
    """(d) The log alone: orbitals from its Pop=Full table, at five decimals."""

    grid_max = _LOG_GRID_MAX
    exact_rel_l2 = _LOG_EXACT_REL_L2
    exact_max = _LOG_EXACT_MAX

    @classmethod
    def load(cls, tmp):
        folder = unpack(_DIR, ["h2o_def2qzvp.log.gz"], os.path.join(tmp, "log"))
        return _load(os.path.join(folder, "h2o_def2qzvp.log"))

    def test_read_from_the_log_alone(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertFalse(self.data["fchk_path"])
        self.assertFalse(self.data["fchk_note"])
        self.assertAlmostEqual(self.data["scf_energy"], -76.4728085028, places=10)
        self.assertEqual(len(self.data["mo_coeffs"]), 117)
        self.assertFalse(any(s["cartesian"] for s in self.data["basis_set_shells"]))
        occupied = sorted(
            mo["id"] for mo in self.data["mo_coeffs"].values() if mo["occ"] == 2.0
        )
        self.assertEqual(occupied, [0, 1, 2, 3, 4])

    def test_the_basis_is_the_checkpoints(self):
        shells, reference = (
            self.data["basis_set_shells"],
            _load().data["basis_set_shells"],
        )
        self.assertEqual(
            [(s["atom_idx"], s["l"], len(s["exps"])) for s in shells],
            [(s["atom_idx"], s["l"], len(s["exps"])) for s in reference],
        )
        for mine, theirs in zip(shells, reference):
            # GFInput prints exponents and contraction coefficients to 7-10
            # significant digits (measured 3.7e-9 and 1.6e-9 relative).
            np.testing.assert_allclose(mine["exps"], theirs["exps"], rtol=1e-7)
            np.testing.assert_allclose(mine["coeffs"], theirs["coeffs"], rtol=1e-8)
            # Standard orientation in Angstrom at six decimals.
            np.testing.assert_allclose(mine["origin"], theirs["origin"], atol=1e-6)

    def test_every_orbital_matches_the_checkpoint(self):
        # Measured 4.999e-6 (coefficients) and 4.96e-6 Eh (energies).
        compare_orbitals(self, self.data, _load().data)

    def test_orthonormal_to_the_logs_precision(self):
        engine = self.workers[5]["engine"]
        # Measured 2.3e-5 (orbital 4 with itself).
        deviation = ctsc_deviation(engine, self.data["mo_coeffs"].values())
        self.assertLess(deviation, _overlap._TOLERANCE)


class TestLogWithCheckpoint(_CubegenChecks, unittest.TestCase):
    """(e) The log with the checkpoint beside it: the checkpoint's orbitals."""

    @classmethod
    def load(cls, tmp):
        folder = unpack(
            _DIR, ["h2o_def2qzvp.log.gz", "h2o_def2qzvp.fchk"], os.path.join(tmp, "both")
        )
        return _load(os.path.join(folder, "h2o_def2qzvp.log"))

    def test_the_checkpoint_was_attached(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual(self.data["fchk_note"], "Orbitals from h2o_def2qzvp.fchk.")

    def test_the_orbitals_are_the_checkpoints_exactly(self):
        mine, reference = _orbital_table(self.data), _orbital_table(_load().data)
        self.assertEqual(sorted(mine), sorted(reference))
        for key, (labels, coeffs, energy, occupation) in mine.items():
            self.assertEqual(labels, reference[key][0])
            np.testing.assert_array_equal(coeffs, reference[key][1])
            self.assertEqual((energy, occupation), reference[key][2:])

    def test_orthonormal_to_the_checkpoints_precision(self):
        engine = self.workers[5]["engine"]
        # Measured 5.1e-8, as for the checkpoint alone.
        deviation = ctsc_deviation(engine, self.data["mo_coeffs"].values())
        self.assertLess(deviation, _CTSC_TOL)

    def test_opening_the_checkpoint_reads_the_log_beside_it(self):
        parser = _load(os.path.join(self._tmp.name, "both", "h2o_def2qzvp.fchk"))
        self.assertEqual(parser.data["termination_status"], "Terminated normally")
        self.assertEqual(parser.data["fchk_note"], "Orbitals from h2o_def2qzvp.fchk.")
        mine = _orbital_table(parser.data)
        for key, (_, coeffs, _, _) in _orbital_table(self.data).items():
            np.testing.assert_array_equal(mine[key][1], coeffs)
