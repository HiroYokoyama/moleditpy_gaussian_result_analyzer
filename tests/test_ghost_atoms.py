"""Ghost centres (Bq, e.g. NICS points) are told apart from real atoms.

Water with two Bq points, in the layout Gaussian prints its orientation table
and GIAO shielding block; Bq rows carry atomic number 0.
"""

import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")

_RULE = " " + "-" * 69
WATER_WITH_BQ = f"""
 Charge =  0 Multiplicity = 1
                         Standard orientation:
{_RULE}
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
{_RULE}
      1          8           0        0.000000    0.000000    0.117300
      2          1           0        0.000000    0.757200   -0.469200
      3          1           0        0.000000   -0.757200   -0.469200
      4          0           0        0.000000    0.000000    1.117300
      5          0           0        0.000000    0.000000    2.117300
{_RULE}
 SCF Done:  E(RB3LYP) =  -76.4000000000     A.U. after   10 cycles
 SCF GIAO Magnetic shielding tensor (ppm):
      1  O    Isotropic =   330.0000   Anisotropy =    50.0000
      2  H    Isotropic =    31.0000   Anisotropy =    20.0000
      3  H    Isotropic =    31.0000   Anisotropy =    20.0000
      4  Bq   Isotropic =     4.5000   Anisotropy =     8.0000
      5  Bq   Isotropic =    -1.2500   Anisotropy =     3.0000
 Normal termination of Gaussian 16
"""


class TestGhostCentres(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.path = os.path.join(cls._tmp.name, "water_nics.log")
        with open(cls.path, "w", encoding="utf-8") as fh:
            fh.write(WATER_WITH_BQ)
        cls.data = M.parse_file(cls.path)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_ghosts_are_flagged_beside_the_atom_list(self):
        self.assertEqual(self.data["atom_ghost"], [False, False, False, True, True])

    def test_each_shielding_says_whether_it_is_a_ghost(self):
        flags = [e["ghost"] for e in self.data["nmr_shielding"]]
        self.assertEqual(flags, [False, False, False, True, True])

    def test_nics_is_minus_sigma_at_the_ghost_points(self):
        nics = self.data["nics"]
        self.assertEqual([p["atom_idx"] for p in nics], [3, 4])
        self.assertEqual([p["nics"] for p in nics], [-4.5, 1.25])

    def test_summary_leaves_ghosts_out_of_the_formula(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(M.main(["parse", self.path]), 0)
        self.assertIn("Molecule:    H2O, 3 atoms (+2 ghost)", out.getvalue())
        self.assertIn("NMR:         3 shieldings, 2 NICS points", out.getvalue())


if __name__ == "__main__":
    unittest.main()
