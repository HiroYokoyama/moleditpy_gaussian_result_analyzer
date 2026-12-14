"""Open-shell orbitals against Gaussian 16's own cubegen: triplet CH2.

Reference job (tests/sample_outputs/mo_reference/gaussian_ch2_triplet/): CH2
triplet, UB3LYP/def2TZVP, Gaussian 16 C.02, 5D/7F, r(CH) 1.078 A, HCH 133.9 deg,
43 basis functions and 43 orbitals per spin; 8 electrons, 5 alpha and 3 beta.
ch2_triplet.log (Pop=Full GFInput IOp(6/7=3), put through
tools/sanitize_gaussian_log.py) and ch2_triplet.fchk are stored
gzip-compressed and unpacked into a temporary directory, so the file loading
sees the log alone, the checkpoint alone, or both side by side. The four cubes
were written by cubegen from the checkpoint on a 40x40x40 grid (AMO=4, AMO=5,
BMO=3, BMO=4) and are stored gzip-compressed, byte for byte otherwise; their
comment lines read "... AMO=4" / "Alpha MO coefficients" and so on, and the
orbital line names the same number. Orbital numbers below are Gaussian's
(1-based), per spin.

Measured when written (tolerances are in the tests):

(a) Spins and occupations, from the log alone and from the checkpoint alone:
    43 alpha and 43 beta orbitals and nothing restricted; alpha 1-5 hold one
    electron each and beta 1-3, 8 in all. In the MO dialog's tree alpha and
    beta are separate rows, "5 (a)" and "5 (b)", 86 in all: alpha 5 is HOMO,
    alpha 6 LUMO, beta 3 HOMO, beta 4 LUMO; alpha 4 is HOMO-1. <S**2> is
    2.0053 as the log prints it before annihilation (2.0000 after), and
    2.005303 from the checkpoint; ideal 2.

(b) C^T S C per spin over all 43 orbitals, analytic overlaps of the engine's
    own basis functions: log alone 2.1e-5 (alpha) and 1.9e-5 (beta), at the
    MO table's five decimals; checkpoint alone 1.3e-8 and 1.1e-8.

(c) Log against checkpoint, orbital by orbital, same key: the same functions
    in the same order, coefficients within 4.98e-6 (five decimals), energies
    within 5.0e-6 Eh, no orbital with the opposite phase.

(d) The MO dialog's own path (tree row -> _generate_single_mo -> CalcWorker's
    engine and coefficient vector -> evaluate_mo_on_grid) on all 64000 points
    of each cube. cubegen writes the checkpoint's phase, so no sign flip.
    Printed grid (spacing 0.333987) and unrounded grid (2|x0|/39 =
    0.33398728, as in test_mo_reference_gaussian), relative L2:

        row    cube              checkpoint         log alone
                                 printed  exact     printed  exact
        4 (a)  alpha_mo4         9.2e-6   1.5e-6    1.5e-5   1.1e-5
        5 (a)  alpha_mo5         8.6e-6   1.4e-6    1.0e-5   4.5e-6
        3 (b)  beta_mo3          8.1e-6   1.5e-6    1.2e-5   9.5e-6
        4 (b)  beta_mo4          8.0e-6   1.5e-6    2.0e-5   1.8e-5

    The other spin's orbital of the same number is close but measurably
    different: against these cubes its relative L2 is 0.20 (alpha 4 / beta
    4), 0.19 (alpha 5 / beta 5) and 0.034 (beta 3 / alpha 3), cosine down to
    0.9796; a neighbour in the same spin gives |cosine| below 0.1.

(e) Cube files: the dialog writes the beta 3 row to ch2_triplet_MO_3_b.cube
    with the comment "MO 3_beta"; that file is reused for "3 (b)" and refused
    for "3 (a)".

What the tests catch (each run against a scratch copy of the package with the
fault put back; the package itself was not changed):

- the log's alpha and beta tables swapped: (c) and, from the log, (d): cosine
  0.9796, 0.9823, 0.9994 and 0.9796, relative L2 0.20, 0.19, 0.033 and 0.20.
  C^T S C does not see it; both sets are orthonormal.
- the checkpoint's alpha and beta tables swapped: the same numbers from the
  checkpoint and from the log with the checkpoint, and (c).
- the dialog taking the other spin's coefficients for a row: (d), the same
  numbers, and the coefficient vector each row hands the worker.
- the tree's (a) and (b) swapped: (a), (d), (e) and the energy diagram's
  routing.
- beta occupations counted against the alpha electrons (in the log reader or
  the checkpoint reader): (a) 10 electrons, beta 3 shown as HOMO-2 and beta 4
  as HOMO-1.
- HOMO/LUMO found over both spins together: beta 3 shown as LUMO+2.
- orbital numbers shown from 0: (a), (d) and (e).
- <S**2> taken after annihilation: 2.0000 against 2.0053.
- the checkpoint's Bohr read as 0.52917721067 again: (b) 3.4e-7 (alpha),
  3.5e-7 (beta) from the checkpoint; the grids do not move.
- f and g components without the division by N(l,m,n): (b) 0.52; (d)
  relative L2 5.3e-4, 6.3e-4, 4.6e-3 and 1.5e-3.
- d(x^2-y^2) with the 6-digit 0.866025: (b) 9.1e-7 / 9.7e-7 from the
  checkpoint; the log's five decimals hide it.
"""

import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_mo_orthonormality as _overlap
import test_mo_reference_gaussian as R

_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
    "gaussian_ch2_triplet",
)
_LOG = "ch2_triplet.log.gz"
_FCHK = "ch2_triplet.fchk.gz"
# Tree row -> (dict key, label, cube file, cubegen's comment ending, spin line).
_CUBES = {
    "4 (a)": ("3_alpha", "HOMO-1", "ch2_triplet_alpha_mo4.cube.gz", "AMO=4", "Alpha"),
    "5 (a)": ("4_alpha", "HOMO", "ch2_triplet_alpha_mo5.cube.gz", "AMO=5", "Alpha"),
    "3 (b)": ("2_beta", "HOMO", "ch2_triplet_beta_mo3.cube.gz", "BMO=3", "Beta"),
    "4 (b)": ("3_beta", "LUMO", "ch2_triplet_beta_mo4.cube.gz", "BMO=4", "Beta"),
}
_N_ALPHA, _N_BETA, _N_BASIS = 5, 3, 43
# <S**2> before annihilation, as the log prints it (four decimals).
_S2 = 2.0053

# Five decimals in the log, nine significant digits in the checkpoint.
_LOG_CTSC = _overlap._TOLERANCE
_FCHK_CTSC = 1e-7
_LOG_DIGITS = 5.1e-6
_GRID_COSINE = 1 - 1e-8
_GRID_REL_L2 = 5e-5
_GRID_MAX = 1e-4  # max|diff| / max|cube|
_FCHK_EXACT_REL_L2 = 5e-6
_FCHK_EXACT_MAX = 5e-6
_LOG_EXACT_REL_L2 = 5e-5
_LOG_EXACT_MAX = 5e-5
# The other spin's orbital of the same number is at least this far off.
_OTHER_SPIN_REL_L2 = 0.03


def _cube(name):
    return R.read_cube(os.path.join(_DIR, name))


class _Triplet:
    """One way of opening the job, with the MO dialog over it."""

    files = ()
    opened = ""
    exact_rel_l2 = _FCHK_EXACT_REL_L2
    exact_max = _FCHK_EXACT_MAX
    ctsc = _FCHK_CTSC

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        folder = R.unpack(_DIR, cls.files, os.path.join(cls._tmp.name, "job"))
        cls.parser = R._load(os.path.join(folder, cls.opened))
        cls.data = cls.parser.data
        cls.dialog = R.open_mo_dialog(cls.parser, cls._tmp.name)
        cls.rows = R.tree_rows(cls.dialog)
        cls.workers = {row: R.capture_worker(cls.dialog, row) for row in _CUBES}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def _spin(self, spin):
        return [mo for mo in self.data["mo_coeffs"].values() if mo["spin"] == spin]

    def test_alpha_and_beta_are_both_there(self):
        spins = sorted({mo["spin"] for mo in self.data["mo_coeffs"].values()})
        self.assertEqual(spins, ["alpha", "beta"])
        for spin in spins:
            with self.subTest(spin=spin):
                ids = sorted(mo["id"] for mo in self._spin(spin))
                self.assertEqual(ids, list(range(_N_BASIS)))
                for mo in self._spin(spin):
                    self.assertEqual(len(mo["coeffs"]), _N_BASIS)

    def test_five_alpha_and_three_beta_electrons(self):
        for spin, count in (("alpha", _N_ALPHA), ("beta", _N_BETA)):
            with self.subTest(spin=spin):
                occupied = sorted(mo["id"] for mo in self._spin(spin) if mo["occ"])
                self.assertEqual(occupied, list(range(count)))
                self.assertEqual({mo["occ"] for mo in self._spin(spin)}, {0.0, 1.0})
        total = sum(mo["occ"] for mo in self.data["mo_coeffs"].values())
        self.assertEqual(total, 8.0)
        self.assertEqual(self.data["mult"], 3)

    def test_the_tree_shows_each_spin_with_its_own_homo_and_lumo(self):
        self.assertEqual(len(self.rows), 2 * _N_BASIS)
        expected = {
            "4 (a)": ("3_alpha", "HOMO-1", "1.00"),
            "5 (a)": ("4_alpha", "HOMO", "1.00"),
            "6 (a)": ("5_alpha", "LUMO", "0.00"),
            "3 (b)": ("2_beta", "HOMO", "1.00"),
            "4 (b)": ("3_beta", "LUMO", "0.00"),
            "5 (b)": ("4_beta", "LUMO+1", "0.00"),
        }
        for row, values in expected.items():
            with self.subTest(row=row):
                self.assertEqual(self.rows[row], values)

    def test_spin_contamination(self):
        s2 = self.data["spin_s2"]
        self.assertEqual(s2["ideal"], 2.0)
        # The log prints 2.0053 before annihilation and 2.0000 after.
        self.assertAlmostEqual(s2["actual"], _S2, delta=5e-5)

    def test_orthonormal_per_spin(self):
        engine = self.workers["4 (a)"]["engine"]
        self.assertEqual(engine.n_basis, _N_BASIS)
        for spin in ("alpha", "beta"):
            with self.subTest(spin=spin):
                deviation = R.ctsc_deviation(engine, self._spin(spin))
                self.assertLess(deviation, self.ctsc)

    def test_each_row_draws_its_own_spin(self):
        for row, (key, label, _, _, _) in _CUBES.items():
            with self.subTest(row=row):
                worker = self.workers[row]
                self.assertEqual(worker["key"], key)
                self.assertEqual(worker["label"], label)
                number, spin = row.split()
                self.assertEqual(
                    os.path.basename(worker["out_path"]),
                    f"ch2_triplet_MO_{number}_{spin.strip('()')}.cube",
                )
                coeffs = [c["coeff"] for c in self.data["mo_coeffs"][key]["coeffs"]]
                np.testing.assert_array_equal(worker["coeffs"], coeffs)

    def test_on_the_printed_grid(self):
        for row, (_, _, name, _, _) in _CUBES.items():
            with self.subTest(row=row):
                cube = _cube(name)
                grid = R.points(cube["origin"], cube["axes"], cube["counts"])
                found = R.compare(R.evaluate(self.workers[row], grid), cube["values"])
                # No sign freedom: cubegen uses the checkpoint's own phase.
                self.assertGreater(found["cosine"], _GRID_COSINE, found)
                self.assertLess(found["rel_l2"], _GRID_REL_L2, found)
                self.assertLess(found["max_diff"], _GRID_MAX * found["max_cube"], found)

    def test_on_the_unrounded_grid(self):
        for row, (_, _, name, _, _) in _CUBES.items():
            with self.subTest(row=row):
                cube = _cube(name)
                step = R.unrounded_step(cube)
                np.testing.assert_allclose(np.diag(cube["axes"]), step, atol=5e-7)
                grid = R.points(cube["origin"], np.eye(3) * step, cube["counts"])
                found = R.compare(R.evaluate(self.workers[row], grid), cube["values"])
                self.assertLess(found["rel_l2"], self.exact_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.exact_max * found["max_cube"], found
                )

    def test_the_other_spin_would_be_seen(self):
        """The tolerances above can tell alpha n from beta n on these cubes."""
        for row, (_, _, name, _, _) in _CUBES.items():
            with self.subTest(row=row):
                number, spin = row.split()
                other = f"{number} {'(b)' if spin == '(a)' else '(a)'}"
                worker = R.capture_worker(self.dialog, other)
                cube = _cube(name)
                grid = R.points(cube["origin"], cube["axes"], cube["counts"])
                found = R.compare(R.evaluate(worker, grid), cube["values"])
                # Measured 0.20, 0.19, 0.034 and 0.20.
                self.assertGreater(found["rel_l2"], _OTHER_SPIN_REL_L2, found)


class TestCubegenFiles(unittest.TestCase):
    """The reference cubes are the orbitals their names say."""

    def test_headers(self):
        for row, (_, _, name, comment, spin) in _CUBES.items():
            with self.subTest(cube=name):
                cube = _cube(name)
                self.assertTrue(cube["comments"][0].endswith(comment))
                self.assertEqual(cube["comments"][1], f"{spin} MO coefficients")
                self.assertEqual(cube["orbitals"], [int(row.split()[0])])
                self.assertEqual(cube["counts"], [40, 40, 40])
                self.assertEqual(cube["values"].size, 40**3)


class TestLogAlone(_Triplet, unittest.TestCase):
    files = (_LOG,)
    opened = "ch2_triplet.log"
    exact_rel_l2 = _LOG_EXACT_REL_L2
    exact_max = _LOG_EXACT_MAX
    ctsc = _LOG_CTSC

    def test_read_from_the_log(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertFalse(self.data["fchk_note"])
        self.assertAlmostEqual(self.data["scf_energy"], -39.1691621053, places=10)

    def test_every_orbital_matches_the_checkpoint(self):
        folder = R.unpack(_DIR, (_FCHK,), os.path.join(self._tmp.name, "fchk"))
        reference = R._load(os.path.join(folder, "ch2_triplet.fchk")).data
        # Measured 4.98e-6 (coefficients) and 5.0e-6 Eh (energies).
        R.compare_orbitals(self, self.data, reference)


class TestCheckpointAlone(_Triplet, unittest.TestCase):
    files = (_FCHK,)
    opened = "ch2_triplet.fchk"

    def test_read_from_the_checkpoint(self):
        self.assertEqual(self.data["termination_status"], "Formatted checkpoint")
        self.assertAlmostEqual(self.data["scf_energy"], -39.1691621053, places=9)

    def test_a_cube_is_reused_only_for_its_own_spin(self):
        worker = self.workers["3 (b)"]
        out = worker["out_path"]
        alpha = self.dialog.get_cube_path("3 (a)")
        for path in (out, alpha):
            self.addCleanup(lambda p=path: os.path.exists(p) and os.remove(p))
        R.M.CalcWorker(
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
                "Gaussian Result Analyzer Cube File: MO 3_beta"
            )
        self.assertEqual(self.dialog.cached_cube_path("3 (b)"), out)
        # The beta cube under the alpha row's name is not taken for alpha 3.
        shutil.copy(out, alpha)
        self.assertIsNone(self.dialog.cached_cube_path("3 (a)"))

    def test_the_energy_diagram_opens_the_right_spin(self):
        picked = []
        with patch.object(
            self.dialog,
            "visualize_selected_mos",
            lambda *a, **k: picked.append(self.dialog.tree.currentItem().text(0)),
        ):
            # The diagram passes the 0-based id and the column's spin.
            for index, suffix in ((3, "_A"), (4, "_A"), (2, "_B"), (3, "_B")):
                self.dialog.generate_specific_orbital(index, "", suffix)
        self.assertEqual(picked, ["4 (a)", "5 (a)", "3 (b)", "4 (b)"])


class TestLogWithCheckpoint(_Triplet, unittest.TestCase):
    files = (_LOG, _FCHK)
    opened = "ch2_triplet.log"

    def test_the_checkpoints_orbitals_are_used(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual(self.data["fchk_note"], "Orbitals from ch2_triplet.fchk.")


if __name__ == "__main__":
    unittest.main()
