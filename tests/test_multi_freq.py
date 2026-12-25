"""Tests for multiple Harmonic frequencies blocks within a single Gaussian job."""

import os
import unittest

from gaussian_result_analyzer.parser import GaussianParser


_MULTI_FREQ_LOG = """\
 Entering Gaussian System, Link 0=g16
 Gaussian 16:  ES64L-G16RevC.01 3-Jul-2019
 # opt=(ts,calcall) freq b3lyp/6-31g(d)
 --------------------------------------------------
 Charge =  0 Multiplicity = 1
                         Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          8           0        0.000000    0.000000    0.000000
      2          1           0        0.000000    0.750000    0.600000
 ---------------------------------------------------------------------
 Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 activities (A**4/AMU), depolarization ratios for plane and unpolarized
 incident light, reduced masses (AMU), force constants (mDyne/A),
 and normal coordinates:
                      1                      2
                     A                      A
 Frequencies --   -250.0000               -40.0000
 Red. masses --      1.0000                 1.0000
 Frc consts  --      0.1000                 0.0100
 IR Inten    --      0.0000                 0.0000
  Atom  AN      X      Y      Z        X      Y      Z
     1   8     0.10   0.00   0.00     0.20   0.00   0.00
     2   1    -0.10   0.00   0.00    -0.20   0.00   0.00
 - Thermochemistry -
 Step number   1 out of a maximum of  20

                         Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          8           0        0.000000    0.000000    0.100000
      2          1           0        0.000000    0.800000    0.650000
 ---------------------------------------------------------------------
 Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 activities (A**4/AMU), depolarization ratios for plane and unpolarized
 incident light, reduced masses (AMU), force constants (mDyne/A),
 and normal coordinates:
                      1                      2
                     A                      A
 Frequencies --   -180.0000              1620.0000
 Red. masses --      1.0000                 1.0000
 Frc consts  --      0.1000                 1.5000
 IR Inten    --      5.0000                40.0000
  Atom  AN      X      Y      Z        X      Y      Z
     1   8     0.40   0.00   0.00     0.50   0.00   0.00
     2   1    -0.40   0.00   0.00    -0.50   0.00   0.00
 - Thermochemistry -
 Step number   2 out of a maximum of  20

 Optimization completed.
    -- Stationary point found.
                         Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          8           0        0.000000    0.000000    0.200000
      2          1           0        0.000000    0.950000    0.700000
 ---------------------------------------------------------------------
 Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 activities (A**4/AMU), depolarization ratios for plane and unpolarized
 incident light, reduced masses (AMU), force constants (mDyne/A),
 and normal coordinates:
                      1                      2
                     A                      A
 Frequencies --    510.0000              3650.0000
 Red. masses --      1.0000                 1.0000
 Frc consts  --      0.5000                 7.0000
 IR Inten    --     15.5000                72.3000
  Atom  AN      X      Y      Z        X      Y      Z
     1   8     0.70   0.00   0.00     0.80   0.00   0.00
     2   1    -0.70   0.00   0.00    -0.80   0.00   0.00
 - Thermochemistry -
 Normal termination of Gaussian 16
"""


class TestMultiFrequencyBlocks(unittest.TestCase):
    def test_parses_all_blocks_with_matching_geometries(self):
        parser = GaussianParser()
        parser.load_from_memory(_MULTI_FREQ_LOG)

        sets = parser.data["frequency_sets"]
        self.assertEqual(len(sets), 3)

        self.assertEqual(sets[0]["label"], "#1: Opt Step 1 (2 imag)")
        self.assertEqual(sets[1]["label"], "#2: Opt Step 2 (1 imag)")
        self.assertEqual(sets[2]["label"], "#3: Final Freq (0 imag)")

        self.assertAlmostEqual(sets[0]["coords"][0][2], 0.0)
        self.assertAlmostEqual(sets[0]["coords"][1][1], 0.75)
        self.assertAlmostEqual(sets[1]["coords"][0][2], 0.1)
        self.assertAlmostEqual(sets[1]["coords"][1][1], 0.80)
        self.assertAlmostEqual(sets[2]["coords"][0][2], 0.2)
        self.assertAlmostEqual(sets[2]["coords"][1][1], 0.95)

        self.assertAlmostEqual(sets[0]["frequencies"][0]["freq"], -250.0)
        self.assertAlmostEqual(sets[0]["frequencies"][0]["vector"][0][0], 0.1)
        self.assertAlmostEqual(sets[1]["frequencies"][0]["freq"], -180.0)
        self.assertAlmostEqual(sets[1]["frequencies"][0]["vector"][0][0], 0.4)
        self.assertAlmostEqual(sets[2]["frequencies"][0]["freq"], 510.0)
        self.assertAlmostEqual(sets[2]["frequencies"][0]["vector"][0][0], 0.7)
        self.assertAlmostEqual(sets[2]["frequencies"][0]["ir"], 15.5)

        # Default top-level frequencies points to the last block
        self.assertIs(parser.data["frequencies"], sets[-1]["frequencies"])
        self.assertEqual(parser.data["freq_coords"], sets[-1]["coords"])

    def test_empty_output_has_no_frequency_sets(self):
        parser = GaussianParser()
        parser.load_from_memory(" Normal termination of Gaussian 16\n")
        self.assertEqual(parser.data["frequency_sets"], [])
        self.assertEqual(parser.data["frequencies"], [])

    def test_real_g16_multi_freq_output(self):
        path = os.path.join(
            os.path.dirname(__file__),
            "sample_outputs",
            "basic",
            "water_multi_freq.out",
        )
        with open(path, encoding="utf-8") as fh:
            content = fh.read()
        parser = GaussianParser()
        parser.load_from_memory(content)

        sets = parser.data["frequency_sets"]
        self.assertEqual(len(sets), 2)
        self.assertEqual(len(sets[0]["frequencies"]), 3)
        self.assertEqual(len(sets[1]["frequencies"]), 3)
        self.assertEqual(len(sets[0]["frequencies"][0]["vector"]), 3)
        self.assertEqual(len(sets[1]["frequencies"][0]["vector"]), 3)
        self.assertNotAlmostEqual(
            sets[0]["coords"][1][1], sets[1]["coords"][1][1], places=2
        )
        self.assertNotAlmostEqual(
            sets[0]["frequencies"][0]["freq"],
            sets[1]["frequencies"][0]["freq"],
            places=1,
        )
        self.assertIs(parser.data["frequencies"], sets[-1]["frequencies"])
        self.assertEqual(parser.data["freq_coords"], sets[-1]["coords"])


def _sample(name):
    path = os.path.join(os.path.dirname(__file__), "sample_outputs", "basic", name)
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def _parse(text):
    parser = GaussianParser()
    parser.load_from_memory(text)
    return parser.data


class TestBlockSelection(unittest.TestCase):
    def test_a_block_with_only_its_header_does_not_hide_the_finished_ones(self):
        text = _sample("water_multi_freq.out")
        header = "Harmonic frequencies (cm**-1), IR intensities"
        cut = text[: text.rindex(header) + len(header)] + "\n"
        whole, data = _parse(text), _parse(cut)
        self.assertEqual(
            len(data["frequency_sets"]), len(whole["frequency_sets"]) - 1
        )
        self.assertTrue(data["frequencies"])
        self.assertIs(data["frequencies"], data["frequency_sets"][-1]["frequencies"])
        self.assertNotIn("Final", data["frequency_sets"][-1]["label"])

    def test_labels_of_a_real_freq_then_opt_freq_file(self):
        sets = _parse(_sample("water_multi_freq.out"))["frequency_sets"]
        self.assertEqual(
            [s["label"] for s in sets],
            ["#1: Freq 1 (0 imag)", "#2: Final Freq (0 imag)"],
        )

    def test_the_header_text_in_a_title_adds_no_set(self):
        text = _sample("water_raman.out")
        data = _parse(" Harmonic frequencies (cm**-1) of water\n" + text)
        self.assertEqual(len(data["frequency_sets"]), 1)

    def test_blocks_of_another_molecule_are_left_out(self):
        water, benzene = _sample("water_raman.out"), _sample("benzene_opt_freq.out")
        data = _parse(benzene + water)
        self.assertEqual([len(s["frequencies"]) for s in data["frequency_sets"]], [3])
        for mode in data["frequencies"]:
            self.assertEqual(len(mode["vector"]), len(data["atoms"]))

    def test_a_repeated_block_is_listed_once(self):
        sets = _parse(_sample("water_freq_anharm.out"))["frequency_sets"]
        self.assertEqual(len(sets), 1)

    def test_a_job_without_frequencies_gets_no_frequency_geometry(self):
        self.assertNotIn("freq_coords", _parse(_sample("water_mp2.out")))


if __name__ == "__main__":
    unittest.main()
