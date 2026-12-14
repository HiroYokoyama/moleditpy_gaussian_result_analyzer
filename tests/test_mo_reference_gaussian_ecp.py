"""A basis with an effective core potential against Gaussian 16's cubegen: HI.

Reference job (tests/sample_outputs/mo_reference/gaussian_hi_ecp/): HI,
B3LYP/def2TZVP, Gaussian 16 C.02, r(H-I) 1.609 A, pure 5D/7F. Gaussian puts
the def2 ECP on I by itself: the log prints "Effective core potential in the
form of general ECP input" and "I2-ECP 4 28", so 28 core electrons of I are
replaced and 54 - 28 = 26 remain, 13 alpha and 13 beta. 56 basis functions
and 56 orbitals (f functions on I). hi_ecp.log (Pop=Full GFInput IOp(6/7=3),
put through tools/sanitize_gaussian_log.py) and hi_ecp.fchk are stored
gzip-compressed and unpacked into a temporary directory, so the file loading
sees the log alone, the checkpoint alone, or both side by side. The two cubes
were written by cubegen from the checkpoint on a 40x40x40 grid and are stored
gzip-compressed, byte for byte otherwise. Orbital numbers below are Gaussian's
(1-based): 13 is the HOMO (one of the degenerate I lone pairs 12 and 13,
-0.28241 Eh) and 14 the LUMO.

How the ECP reaches the files: the checkpoint's "Atomic numbers" are 1 and 53
and its "Nuclear charges" 1.0 and 25.0 (ECP-RNFroz 0 and 28); cubegen writes I
as "53 25.000000". The plugin reads the atomic numbers only, never the nuclear
charges, and takes the electron counts Gaussian prints ("13 alpha electrons
13 beta electrons" in the log, "Number of alpha electrons 13" in the
checkpoint), so nothing it shows is derived from the nuclear charge.

Measured when written (tolerances are in the tests):

(a) From the log alone, the checkpoint alone and both: atoms H and I, charge 0,
    multiplicity 1, 26 electrons in orbitals 1-13. The MO dialog's tree shows
    "13" as HOMO and "14" as LUMO (occupations "2.00" and "0.00"); the CLI
    summary reads "Molecule:    HI, 2 atoms, charge 0, multiplicity 1" and
    "HOMO/LUMO:   -7.685 / -1.084 eV (gap 6.601 eV)". Mulliken charges (0.119752 and
    -0.119752) and the dipole (0.4621 D) are those Gaussian prints, the same
    from the log and from the checkpoint.

(b) C^T S C over all 56 orbitals, analytic overlaps of the engine's own basis
    functions: checkpoint (alone or beside the log) 3.2e-8, log alone 1.3e-5.

(c) Log against checkpoint, orbital by orbital, same key: the same 20 shells
    (exponents within 4.2e-9 relative, contraction coefficients 1.9e-9,
    centres 3.0e-7 Angstrom), the same labels, coefficients within 4.96e-6,
    energies within 5.0e-6 Eh, no orbital with the opposite phase.

(d) The MO dialog's own path (tree row -> _generate_single_mo -> CalcWorker's
    engine and coefficient vector -> evaluate_mo_on_grid) on all 64000 points
    of each cube. No sign freedom. Printed spacing 0.584478; the box is
    symmetric in x and y about the bond axis, so the unrounded spacing is
    2|x0|/39 = 0.58447774. max|diff|/max|cube|, relative L2, 1 - cosine:

        row  label  from    printed                 unrounded
                            max     rel.L2  1-cos   max     rel.L2  1-cos
        13   HOMO   fchk    2.7e-5  7.3e-6  2.7e-11 2.7e-6  1.4e-6  9.2e-13
        14   LUMO   fchk    2.3e-5  6.8e-6  2.3e-11 2.3e-6  1.4e-6  1.0e-12
        13   HOMO   log     4.1e-5  1.2e-5  6.1e-11 2.1e-5  1.0e-5  4.8e-11
        14   LUMO   log     2.0e-5  1.1e-5  6.5e-11 1.8e-5  1.2e-5  7.1e-11

    The log with the checkpoint beside it gives the checkpoint's numbers. The
    neighbouring rows 12 and 14 (for the HOMO; 12 is its degenerate partner)
    and 13 and 15 give |cosine| at most 5.3e-3 and relative L2 1.41-1.42.

(e) The cube the dialog writes for row 14 carries the checkpoint's positions
    (within 2e-6 Bohr of cubegen's). Its element column is looked up in RDKit,
    which MoleditPy always has; this environment and CI's test job do not, and
    without it the writer puts 0 for every atom, so the test checks 1 and 53
    only where RDKit is importable (not run here). The charge column repeats
    the element number where cubegen writes the ECP-reduced 25.000000; neither
    the plugin nor the viewer reads it.

What the tests catch (each run against a scratch copy of the package with the
fault put back; the package itself was not changed):

- electrons counted from the atomic numbers in the checkpoint reader (27 per
  spin, as if there were no ECP): (a) from the checkpoint and from
  log+checkpoint, 54 electrons, rows 13 and 14 both occupied, the tree's and
  the CLI's HOMO moved to 27; (c) from the log, the occupations differ.
- the same in the log reader: (a) from the log alone, and (c).
- the checkpoint beside the log not attached: the note, (b) 1.3e-5 against
  1e-7, and the unrounded grids (the log's five decimals).
- orbital numbers shown from 0: the tree rows, (d) and the written cube's
  name; row "13" then draws MO 14.
"""

import gzip
import importlib.util
import os
import re
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_mo_reference_gaussian as R

_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
    "gaussian_hi_ecp",
)
_LOG = "hi_ecp.log.gz"
_FCHK = "hi_ecp.fchk.gz"
# Gaussian's own orbital number -> cube file and the dialog's HOMO/LUMO label.
_CUBES = {
    13: ("hi_ecp_mo13.cube.gz", "HOMO"),
    14: ("hi_ecp_mo14.cube.gz", "LUMO"),
}
_N_BASIS = 56
_CORE = 28  # "I2-ECP 4 28"
_ATOMIC_NUMBERS = [1, 53]
_N_ELECTRONS = sum(_ATOMIC_NUMBERS) - _CORE
_SCF = -298.405190323
CLI = gui_harness.load_isolated("cli")

_FCHK_CTSC = 1e-7
_LOG_CTSC = R._overlap._TOLERANCE
_GRID_COSINE = 1 - 1e-8
_FCHK_EXACT_REL_L2 = 5e-6
_FCHK_EXACT_MAX = 5e-6


def _fchk_array(text, name):
    """One numeric array of the checkpoint, read straight from its text."""
    match = re.search(
        rf"^{re.escape(name)}\s+[IR]\s+N=\s*(\d+)\n((?:\s.*\n)+?)(?=\S)",
        text,
        re.MULTILINE,
    )
    values = [float(v) for v in match.group(2).split()]
    assert len(values) == int(match.group(1))
    return values


def _real_rdkit():
    """True when the real RDKit is importable, not a test stub left in sys.modules."""
    module = sys.modules.get("rdkit")
    if module is not None:
        return getattr(module, "__spec__", None) is not None
    return importlib.util.find_spec("rdkit") is not None


class _HI:
    """One way of opening the job, with the MO dialog over it."""

    files = ()
    opened = ""
    ctsc = _FCHK_CTSC
    grid_rel_l2 = R._GRID_REL_L2
    grid_max = R._GRID_MAX
    exact_rel_l2 = _FCHK_EXACT_REL_L2
    exact_max = _FCHK_EXACT_MAX

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        folder = R.unpack(_DIR, cls.files, os.path.join(cls._tmp.name, "job"))
        cls.parser = R._load(os.path.join(folder, cls.opened))
        cls.data = cls.parser.data
        cls.dialog = R.open_mo_dialog(cls.parser, cls._tmp.name)
        cls.rows = R.tree_rows(cls.dialog)
        cls.workers = {n: R.capture_worker(cls.dialog, str(n)) for n in range(12, 16)}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def test_iodine_stays_element_53(self):
        self.assertEqual(self.data["atoms"], ["H", "I"])
        self.assertEqual(self.data["charge"], 0)
        self.assertEqual(self.data["mult"], 1)

    def test_26_electrons_in_orbitals_1_to_13(self):
        mos = self.data["mo_coeffs"]
        self.assertEqual(len(mos), _N_BASIS)
        self.assertEqual({mo["spin"] for mo in mos.values()}, {"restricted"})
        occupied = sorted(mo["id"] for mo in mos.values() if mo["occ"])
        self.assertEqual(occupied, list(range(_N_ELECTRONS // 2)))
        self.assertEqual(sum(mo["occ"] for mo in mos.values()), float(_N_ELECTRONS))
        for mo in mos.values():
            self.assertEqual(len(mo["coeffs"]), _N_BASIS)

    def test_the_tree_shows_homo_13_and_lumo_14(self):
        self.assertEqual(len(self.rows), _N_BASIS)
        expected = {
            "12": ("11_restricted", "HOMO-1", "2.00"),
            "13": ("12_restricted", "HOMO", "2.00"),
            "14": ("13_restricted", "LUMO", "0.00"),
            "15": ("14_restricted", "LUMO+1", "0.00"),
        }
        for row, values in expected.items():
            with self.subTest(row=row):
                self.assertEqual(self.rows[row], values)

    def test_the_summary_names_hi_and_its_frontier_orbitals(self):
        lines = CLI.summary_lines("hi_ecp", self.data)
        self.assertIn("Molecule:    HI, 2 atoms, charge 0, multiplicity 1", lines)
        homo, lumo = (
            self.data["mo_coeffs"][f"{n}_restricted"]["energy"] for n in (12, 13)
        )
        self.assertAlmostEqual(homo, -0.28241, delta=5e-6)
        frontier = [line for line in lines if line.startswith("HOMO/LUMO:")]
        self.assertEqual(
            frontier,
            [
                f"HOMO/LUMO:   {homo * CLI._HARTREE_TO_EV:.3f} / "
                f"{lumo * CLI._HARTREE_TO_EV:.3f} eV "
                f"(gap {(lumo - homo) * CLI._HARTREE_TO_EV:.3f} eV)"
            ],
        )
        self.assertEqual(frontier[0], "HOMO/LUMO:   -7.685 / -1.084 eV (gap 6.601 eV)")

    def test_printed_charges_and_dipole(self):
        mulliken = self.data["charges"]["Mulliken"]
        self.assertEqual(len(mulliken), 2)
        values = [m["charge"] if isinstance(m, dict) else m for m in mulliken]
        np.testing.assert_allclose(values, [0.119752, -0.119752], atol=1e-6)
        self.assertAlmostEqual(
            self.data["dipole"]["magnitude_debye"], 0.4621, delta=1e-4
        )

    def test_orthonormal(self):
        engine = self.workers[13]["engine"]
        self.assertEqual(engine.n_basis, _N_BASIS)
        self.assertEqual(
            [s["l"] for s in self.data["basis_set_shells"] if s["atom_idx"] == 1][-1], 3
        )
        self.assertFalse(any(s["cartesian"] for s in self.data["basis_set_shells"]))
        deviation = R.ctsc_deviation(engine, self.data["mo_coeffs"].values())
        self.assertLess(deviation, self.ctsc)

    def test_the_tree_row_is_gaussians_orbital(self):
        for number, (_, label) in _CUBES.items():
            with self.subTest(mo=number):
                worker = self.workers[number]
                self.assertEqual(worker["key"], f"{number - 1}_restricted")
                self.assertEqual(worker["label"], label)
                self.assertEqual(
                    os.path.basename(worker["out_path"]), f"hi_ecp_MO_{number}.cube"
                )
                coeffs = [
                    c["coeff"] for c in self.data["mo_coeffs"][worker["key"]]["coeffs"]
                ]
                np.testing.assert_array_equal(worker["coeffs"], coeffs)

    def test_on_the_printed_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                cube = R.read_cube(os.path.join(_DIR, name))
                grid = R.points(cube["origin"], cube["axes"], cube["counts"])
                found = R.compare(
                    R.evaluate(self.workers[number], grid), cube["values"]
                )
                # No sign freedom: cubegen uses the checkpoint's own phase.
                self.assertGreater(found["cosine"], _GRID_COSINE, found)
                self.assertLess(found["rel_l2"], self.grid_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.grid_max * found["max_cube"], found
                )

    def _unrounded(self, name):
        cube = R.read_cube(os.path.join(_DIR, name))
        # Symmetric in x and y about the H-I axis; z is centred on the bond.
        self.assertAlmostEqual(cube["origin"][0], cube["origin"][1], places=6)
        step = R.unrounded_step(cube)
        np.testing.assert_allclose(np.diag(cube["axes"]), step, atol=5e-7)
        return cube, R.points(cube["origin"], np.eye(3) * step, cube["counts"])

    def test_on_the_unrounded_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                cube, grid = self._unrounded(name)
                found = R.compare(
                    R.evaluate(self.workers[number], grid), cube["values"]
                )
                self.assertLess(found["rel_l2"], self.exact_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.exact_max * found["max_cube"], found
                )

    def test_the_neighbouring_rows_would_be_seen(self):
        for number, (name, _) in _CUBES.items():
            cube, grid = self._unrounded(name)
            for other in (number - 1, number + 1):
                with self.subTest(cube=number, row=other):
                    found = R.compare(
                        R.evaluate(self.workers[other], grid), cube["values"]
                    )
                    # Measured |cosine| at most 5.3e-3, relative L2 1.41-1.42.
                    self.assertLess(abs(found["cosine"]), 0.05, found)
                    self.assertGreater(found["rel_l2"], 1.0, found)

    def test_the_written_cube_names_iodine(self):
        worker = self.workers[14]
        out = worker["out_path"]
        self.addCleanup(lambda: os.path.exists(out) and os.remove(out))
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
            lines = handle.read().splitlines()
        self.assertEqual(
            lines[0].strip(), "Gaussian Result Analyzer Cube File: MO 14_restricted"
        )
        atoms = [lines[6 + i].split() for i in range(int(lines[2].split()[0]))]
        self.assertEqual(len(atoms), 2)
        if _real_rdkit():
            # The writer looks element numbers up in RDKit, which the host has.
            self.assertEqual([int(a[0]) for a in atoms], _ATOMIC_NUMBERS)
        reference = R.read_cube(os.path.join(_DIR, _CUBES[14][0]))["atoms"]
        written = np.array([[float(x) for x in a[2:5]] for a in atoms])
        np.testing.assert_allclose(written, reference, atol=2e-6)
        self.assertEqual(self.dialog.cached_cube_path("14"), out)


class TestCubegenFiles(unittest.TestCase):
    """The reference cubes are the orbitals their names say, with cubegen's ECP charge."""

    def test_headers(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(cube=name):
                cube = R.read_cube(os.path.join(_DIR, name))
                self.assertTrue(cube["comments"][0].endswith(f"MO={number}"))
                self.assertEqual(cube["orbitals"], [number])
                self.assertEqual(cube["counts"], [40, 40, 40])
                self.assertEqual(cube["values"].size, 40**3)
                with gzip.open(os.path.join(_DIR, name), "rt", encoding="utf-8") as h:
                    lines = h.read().splitlines()
                self.assertEqual(lines[6].split()[:2], ["1", "1.000000"])
                self.assertEqual(lines[7].split()[:2], ["53", "25.000000"])


class TestTheJobHasAnEcp(unittest.TestCase):
    def test_the_log_prints_a_28_electron_core_on_iodine(self):
        with gzip.open(os.path.join(_DIR, _LOG), "rt", encoding="utf-8") as handle:
            text = handle.read()
        self.assertIn("Effective core potential in the form of general ECP input", text)
        self.assertRegex(text, r"\n I2-ECP\s+4\s+28\n")
        self.assertRegex(text, r"\b13 alpha electrons\s+13 beta electrons")

    def test_the_checkpoint_has_nuclear_charge_25_on_atomic_number_53(self):
        with gzip.open(os.path.join(_DIR, _FCHK), "rt", encoding="utf-8") as handle:
            text = handle.read()
        self.assertEqual(_fchk_array(text, "Atomic numbers"), _ATOMIC_NUMBERS)
        self.assertEqual(_fchk_array(text, "Nuclear charges"), [1.0, 25.0])
        self.assertEqual(_fchk_array(text, "ECP-RNFroz"), [0.0, float(_CORE)])


class TestLogAlone(_HI, unittest.TestCase):
    files = (_LOG,)
    opened = "hi_ecp.log"
    ctsc = _LOG_CTSC
    grid_max = R._LOG_GRID_MAX
    exact_rel_l2 = R._LOG_EXACT_REL_L2
    exact_max = R._LOG_EXACT_MAX

    def test_read_from_the_log(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertFalse(self.data["fchk_note"])
        self.assertAlmostEqual(self.data["scf_energy"], _SCF, places=9)

    def _checkpoint(self, name):
        folder = R.unpack(_DIR, (_FCHK,), os.path.join(self._tmp.name, name))
        return R._load(os.path.join(folder, "hi_ecp.fchk")).data

    def test_the_basis_stops_before_the_ecp_block(self):
        shells = self.data["basis_set_shells"]
        theirs = self._checkpoint("fchk")["basis_set_shells"]
        self.assertEqual(len(shells), 20)
        self.assertEqual(
            [(s["atom_idx"], s["l"], len(s["exps"])) for s in shells],
            [(s["atom_idx"], s["l"], len(s["exps"])) for s in theirs],
        )
        for mine, other in zip(shells, theirs):
            # Measured 4.2e-9 and 1.9e-9 relative, 3.0e-7 Angstrom.
            np.testing.assert_allclose(mine["exps"], other["exps"], rtol=1e-7)
            np.testing.assert_allclose(mine["coeffs"], other["coeffs"], rtol=1e-8)
            np.testing.assert_allclose(mine["origin"], other["origin"], atol=1e-6)

    def test_every_orbital_matches_the_checkpoint(self):
        # Measured 4.96e-6 (coefficients) and 5.0e-6 Eh (energies).
        R.compare_orbitals(self, self.data, self._checkpoint("fchk2"))

    def test_the_same_charges_and_dipole_as_the_checkpoint(self):
        reference = self._checkpoint("fchk3")
        self.assertAlmostEqual(
            self.data["dipole"]["magnitude_debye"],
            reference["dipole"]["magnitude_debye"],
            delta=1e-4,
        )
        mine = self.data["charges"]["Mulliken"]
        theirs = reference["charges"]["Mulliken"]
        self.assertEqual(len(mine), len(theirs))


class TestCheckpointAlone(_HI, unittest.TestCase):
    files = (_FCHK,)
    opened = "hi_ecp.fchk"

    def test_read_from_the_checkpoint(self):
        self.assertEqual(self.data["termination_status"], "Formatted checkpoint")
        self.assertAlmostEqual(self.data["scf_energy"], _SCF, places=9)


class TestLogWithCheckpoint(_HI, unittest.TestCase):
    files = (_LOG, _FCHK)
    opened = "hi_ecp.log"

    def test_the_checkpoints_orbitals_are_used(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual(self.data["fchk_note"], "Orbitals from hi_ecp.fchk.")


if __name__ == "__main__":
    unittest.main()
