"""Property tables, vibronic spectrum and density of states.

The outputs in sample_outputs/result_tables were run for this suite with Gaussian 16.
Expected values are the numbers printed there. What the plugin computes itself is
tested in test_against_cubegen.py.
"""

import os
import sys
import unittest
from unittest.mock import MagicMock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "result_tables")
_PARSED = {}


def _data(name):
    if name not in _PARSED:
        parser = load_standalone_parser("result_tables").GaussianParser()
        path = os.path.join(FOLDER, name + ".out")
        with open(path, encoding="utf-8") as handle:
            parser.load_from_memory(handle.read(), path)
        _PARSED[name] = parser.data
    return _PARSED[name]


class TestElectricProperties(unittest.TestCase):
    def test_moments_and_rotational_constants(self):
        data = _data("polar_dynamic")
        self.assertEqual(
            data["rotational_constants"], [820.7510204, 437.3013824, 285.294599]
        )
        moments = {m["title"]: dict(m["components"]) for m in data["multipoles"]}
        self.assertEqual(
            [len(m) for m in moments.values()],
            [6, 6, 10, 15],
        )
        self.assertEqual(moments["Quadrupole"]["XX"], -7.9161)
        self.assertEqual(moments["Traceless quadrupole"]["YY"], 1.8555)
        self.assertEqual(moments["Octapole"]["YYZ"], -1.3980)
        self.assertEqual(moments["Hexadecapole"]["YYZZ"], -2.0916)

    def test_dynamic_tensors_keep_their_wavelength_and_orientation(self):
        data = _data("polar_dynamic")
        found = {
            (t["orientation"], t["wavelength_nm"]): {r[0]: r[1:] for r in t["rows"]}
            for t in data["polarizabilities"]
        }
        self.assertEqual(
            set(found),
            {(o, w) for o in ("input", "dipole") for w in (None, 589.3)},
        )
        self.assertEqual(found["dipole", None]["iso"], (6.78550, 1.00551, 1.11878))
        self.assertEqual(found["dipole", 589.3]["yy"], (7.60789, 1.12737, 1.25437))
        beta = {
            (t["orientation"], t["wavelength_nm"]): {r[0]: r[1] for r in t["rows"]}
            for t in data["hyperpolarizabilities"]
        }
        self.assertEqual(beta["dipole", None]["|| (z)"], 13.0894)
        self.assertEqual(beta["input", None]["zzz"], -6.28957)
        self.assertEqual(beta["input", 589.3]["zyy"], -12.7667)

    def test_optical_rotation(self):
        self.assertEqual(
            _data("optical_rotation")["optical_rotation"],
            [
                {"wavelength_nm": 589.3, "degrees": -85.07},
                {"wavelength_nm": 365.0, "degrees": -363.07},
            ],
        )

    def test_overflowing_moment_is_left_empty(self):
        parser = load_standalone_parser("overflow").GaussianParser()
        parser.load_from_memory(
            " Quadrupole moment (field-independent basis, Debye-Ang):\n"
            "   XX=*************** YY=             -4.4214 ZZ=             -6.4933\n",
            "x.out",
        )
        (moment,) = parser.data["multipoles"]
        self.assertEqual(
            moment["components"], [("XX", None), ("YY", -4.4214), ("ZZ", -6.4933)]
        )


class TestEpr(unittest.TestCase):
    def test_g_tensor(self):
        g = _data("epr")["g_tensor"]
        self.assertEqual(
            [g["tensor"][k][k] for k in range(3)], [2.0021724, 2.0077222, 2.0038274]
        )
        self.assertEqual(g["shifts_ppm"], [-146.9, 1508.1, 5402.9])

    def test_a_log_may_end_at_any_line(self):
        for name, first in (
            ("epr", "g tensor [g = g_e"),
            ("epr", "Isotropic Fermi Contact Couplings"),
            ("vibronic_absorption", "Energy of the 0-0 transition"),
        ):
            path = os.path.join(FOLDER, name + ".out")
            with open(path, encoding="utf-8") as fh:
                lines = fh.read().split("\n")
            start = next(i for i, line in enumerate(lines) if first in line)
            cuts = ["\n".join(lines[:i]) for i in range(start, start + 14)]
            cuts.append(cuts[1][:-25])
            for k, text in enumerate(cuts):
                with self.subTest(section=first, cut=k):
                    parser = load_standalone_parser("cut").GaussianParser()
                    parser.load_from_memory(text, "x.out")

    def test_an_unreadable_value_stays_with_its_atom(self):
        with open(os.path.join(FOLDER, "epr.out"), encoding="utf-8") as fh:
            text = fh.read()
        whole = _data("epr")["hyperfine"]
        head = text.index("Isotropic Fermi Contact Couplings")
        fermi = f"{whole[0]['fermi'][1]:.5f}"
        baa = f"{whole[0]['dipolar'][0]['values'][1]:.3f}"
        tail = text[head:].replace(fermi, "*" * len(fermi), 1)
        self.assertIn(baa, tail)
        tail = tail.replace(baa, "*" * len(baa), 1)
        parser = load_standalone_parser("stars").GaussianParser()
        parser.load_from_memory(text[:head] + tail, "x.out")
        found = parser.data["hyperfine"]
        self.assertIsNone(found[0]["fermi"][1])
        self.assertIsNone(found[0]["dipolar"][0]["values"][1])
        self.assertEqual(found[1:], whole[1:])

    def test_hyperfine_couplings_belong_to_their_atom(self):
        nitrogen, first, second = _data("epr")["hyperfine"]
        self.assertEqual(
            (nitrogen["atom_sym"], nitrogen["isotope"], first["isotope"]), ("N", 14, 1)
        )
        self.assertAlmostEqual(nitrogen["fermi"][1], 26.852, 2)
        self.assertAlmostEqual(second["fermi"][1], -61.887, 2)
        labels = [p["label"] for p in nitrogen["dipolar"]]
        self.assertEqual(labels, ["Baa", "Bbb", "Bcc"])
        self.assertAlmostEqual(nitrogen["dipolar"][2]["values"][1], 82.95, 2)
        self.assertEqual(first["dipolar"][0]["axis"], [0.0, 0.5995, 0.8003])
        self.assertEqual(second["dipolar"][0]["axis"], [0.0, -0.5995, 0.8003])


class TestEnvironment(unittest.TestCase):
    def test_smd(self):
        solvation = _data("smd")["solvation"]
        settings = dict(solvation["settings"])
        self.assertEqual(settings["Atomic radii"], "SMD-Coulomb")
        self.assertTrue(settings["Solvent"].startswith("Water, Eps=  78.355300"))
        energies = {e["label"]: (e["eh"], e["kcal"]) for e in solvation["energies"]}
        self.assertEqual(
            energies,
            {
                "PCM non-electrostatic energy": (0.0022655610, None),
                "SMD-CDS (non-electrostatic) energy": (None, "1.42"),
            },
        )

    def test_counterpoise(self):
        rows = _data("counterpoise")["counterpoise"]
        self.assertEqual(
            [(r["eh"], r["kcal"]) for r in rows],
            [
                (-152.826665454686, None),
                (0.002590484098, None),
                (-152.817590004863, None),
                (None, "-7.32"),
                (None, "-5.69"),
            ],
        )
        tables = gui_harness.load_isolated("result_tables")
        ((_title, _headers, shown),) = tables.counterpoise_tabs(_data("counterpoise"))
        self.assertEqual(shown[-1], ["Complexation energy (corrected)", "", "-5.69"])

    def test_vcd(self):
        modes = _data("vcd")["frequencies"]
        self.assertEqual(
            [m["vcd"] for m in modes],
            [205.6436, -7.3524, 20.2827, -18.7722, 19.9312, -35.2340],
        )
        self.assertNotIn("vcd", _data("vibronic_ionization")["frequencies"][0])


class TestNuclearCharges(unittest.TestCase):
    def test_both_layouts_of_the_pseudopotential_list(self):
        # GFPrint prints a table, GFInput the general-ECP input.
        self.assertEqual(_data("ecp_table")["nuclear_charges"], [19.0, 17.0, 17.0])
        text = (
            " Effective core potential in the form of general ECP input:\n"
            "      1      3 0\n Ag1-ECP   4 28\n G component\n  1\n"
            "  2        1.0000000        0.00000000    0.00000000\n"
            "      2 0\n I2-ECP    3 28\n F component\n  1\n\n"
        )
        parser = load_standalone_parser("ecp").GaussianParser()
        parser.lines = text.split("\n")
        self.assertEqual(parser._ecp_cores(), {1: 28, 3: 28, 2: 28})


class TestVibronic(unittest.TestCase):
    def test_bands_and_curve(self):
        for name, origin, points, count, unit in (
            ("vibronic_absorption", 19413.0349, 1126, 13, "Molar absorption"),
            ("vibronic_emission", 19413.0349, 1126, 14, "Emitted intensity"),
            ("vibronic_ionization", 98213.8649, 1126, 5, "Molar absorption"),
        ):
            with self.subTest(output=name):
                vibronic = _data(name)["vibronic"]
                self.assertEqual(vibronic["origin"], origin)
                self.assertEqual(len(vibronic["bands"]), count)
                spectrum = vibronic["spectrum"]
                self.assertTrue(spectrum["unit"].startswith(unit))
                self.assertEqual(len(spectrum["energy"]), points)
                total = np.array(spectrum["total"])
                parts = sum(np.array(c) for c in spectrum["classes"].values())
                self.assertLess(np.abs(parts - total).max(), 1e-5 * total.max())
                # The strongest band lies under the maximum of the curve.
                top = max(vibronic["bands"], key=lambda b: b["intensity"])
                peak = spectrum["energy"][int(total.argmax())]
                self.assertLess(abs(origin + top["energy"] - peak), 135.0)

    def test_emission_bands_are_listed_below_the_origin(self):
        tables = gui_harness.load_isolated("result_tables")
        tabs = tables.vibronic_tabs(_data("vibronic_emission")["vibronic"])
        rows = {row[2]: row for row in tabs[0][2]}
        self.assertEqual(rows["|0> -> |6^2>"][:2], ["-2141.8461", "17271.1888"])

    def test_curve_in_each_unit(self):
        curves = gui_harness.load_isolated("curve_analysis")
        dialog = curves.VibronicDialog.__new__(curves.VibronicDialog)
        dialog.vibronic = _data("vibronic_ionization")["vibronic"]
        dialog.chk_norm = MagicMock(isChecked=MagicMock(return_value=True))
        for index, peak in enumerate((1e7 / 98213.8649, 12.17697, 98213.8649)):
            dialog.combo_unit = MagicMock(currentIndex=MagicMock(return_value=index))
            headers, columns = dialog.curves()
            self.assertEqual(
                headers[2:], ["C0 to C0", "C0 to C1", "C0 to C2", "C0 to C3"]
            )
            self.assertAlmostEqual(columns[0][int(columns[1].argmax())], peak, 4)
            self.assertAlmostEqual(columns[1].max(), 1.0)

    def test_a_job_that_stopped_before_the_spectrum(self):
        path = os.path.join(FOLDER, "vibronic_absorption.out")
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        parser = load_standalone_parser("cut").GaussianParser()
        parser.load_from_memory(text[: text.index("Final Spectrum")], path)
        self.assertIsNone(parser.data["vibronic"]["spectrum"])
        self.assertEqual(len(parser.data["vibronic"]["bands"]), 13)


class TestTabs(unittest.TestCase):
    def setUp(self):
        self.tables = gui_harness.load_isolated("result_tables")
        self.makers = [
            getattr(self.tables, name)
            for name in (
                "electric_tabs",
                "epr_tabs",
                "solvation_tabs",
                "counterpoise_tabs",
            )
        ]

    def test_every_row_fills_its_columns(self):
        names = [n[:-4] for n in sorted(os.listdir(FOLDER)) if n.endswith(".out")]
        titles = set()
        for name in names:
            for make in self.makers:
                for title, headers, rows in make(_data(name)):
                    titles.add(title)
                    with self.subTest(output=name, tab=title):
                        self.assertTrue(rows)
                        self.assertEqual({len(r) for r in rows}, {len(headers)})
        self.assertGreaterEqual(len(titles), 11)

    def test_no_data_means_no_tabs(self):
        for make in self.makers:
            self.assertEqual(make({}), [])


class TestDensityOfStates(unittest.TestCase):
    def setUp(self):
        self.curves = gui_harness.load_isolated("curve_analysis")

    def test_integrates_to_the_number_of_levels(self):
        grid = np.linspace(-20, 20, 8001)
        dos = self.curves.density_of_states([-5.0, 0.0, 3.0], grid, 0.5)
        self.assertAlmostEqual(float(dos.sum() * (grid[1] - grid[0])), 3.0, 6)
        half = self.curves.density_of_states([0.0], [0.0, 0.25], 0.5)
        self.assertAlmostEqual(half[1] / half[0], 0.5)

    def test_occupied_part_counts_electrons(self):
        """A singly occupied ROHF level holds one electron, not two."""
        dialog = self.curves.DosDialog.__new__(self.curves.DosDialog)
        dialog.levels = {"restricted": [(-9.0, 2.0), (-5.0, 1.0), (3.0, 0.0)]}
        dialog.homo = -5.0
        for name, value in (("spin_min", -20), ("spin_max", 15), ("spin_fwhm", 0.5)):
            setattr(dialog, name, MagicMock(value=MagicMock(return_value=value)))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        _headers, (grid, total, occupied) = dialog.curves()
        step = grid[1] - grid[0]
        self.assertAlmostEqual(float(total.sum() * step), 6.0, 6)
        self.assertAlmostEqual(float(occupied.sum() * step), 3.0, 6)

    def _dialog(self, levels, low, high, fwhm, cut=False):
        dialog = self.curves.DosDialog.__new__(self.curves.DosDialog)
        dialog.levels, dialog.homo, dialog.cut = {"restricted": levels}, None, cut
        for name, value in (("spin_min", low), ("spin_max", high), ("spin_fwhm", fwhm)):
            setattr(dialog, name, MagicMock(value=MagicMock(return_value=value)))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        return dialog

    def test_narrow_levels_keep_their_height(self):
        dialog = self._dialog([(-5.00314, 2.0)], -20, 10, 0.01)
        _headers, columns = dialog.curves()
        peak = 2.0 * 2.0 * np.sqrt(np.log(2.0) / np.pi) / 0.01
        self.assertAlmostEqual(columns[1].max() / peak, 1.0, 2)

    def test_levels_by_spin(self):
        levels = self.curves.orbital_levels(_data("epr")["orbital_energies"])
        self.assertEqual(set(levels), {"alpha", "beta"})
        self.assertEqual(sum(o for _e, o in levels["alpha"]), 5)
        self.assertEqual(sum(o for _e, o in levels["beta"]), 4)


if __name__ == "__main__":
    unittest.main()
