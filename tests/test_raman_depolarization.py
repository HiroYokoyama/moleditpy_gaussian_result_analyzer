"""Raman depolarization ratios against real Gaussian 16 output.

Gaussian prints two rows under each Freq=Raman block's activities:

    water_raman.out      Depolar (P) --  0.5300  0.1830  0.7500
                         Depolar (U) --  0.6928  0.3094  0.8571
    water_fk_raman.out   Depolar (P) --  0.5300  0.1831  0.7500
                         Depolar (U) --  0.6928  0.3095  0.8571
    hcn_irc.out          Depolar (P) --  0.5930  0.1498  0.3123
                         Depolar (U) --  0.7445  0.2605  0.4759

A checkpoint keeps them in rows 6 and 7 of Vib-E2 (water_fk_raman.fchk:
0.530041327, 0.183072266, 0.75 and 0.692845766, 0.309486193, 0.857142857),
which round to the log's. The benzene jobs computed no Raman: no ratios.
"""

import csv
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness

CLI = gui_harness.load_isolated("cli")
F = gui_harness.load_isolated("freq_analysis")

SAMPLES = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "basic"
)

PRINTED = {
    "water_raman.out": ([0.5300, 0.1830, 0.7500], [0.6928, 0.3094, 0.8571]),
    "water_fk_raman.out": ([0.5300, 0.1831, 0.7500], [0.6928, 0.3095, 0.8571]),
    "hcn_irc.out": ([0.5930, 0.1498, 0.3123], [0.7445, 0.2605, 0.4759]),
}
FCHK = ([0.530041327, 0.183072266, 0.75], [0.692845766, 0.309486193, 0.857142857])


def parse_alone(tmp, name):
    """Parse one fixture copied alone into *tmp*, so no sibling file is merged."""
    target = os.path.join(tmp, name)
    shutil.copy(os.path.join(SAMPLES, name), target)
    return CLI.parse_file(target)


def ratios(data, count=3):
    """The (P) and (U) ratios of the first *count* modes."""
    modes = data["frequencies"][:count]
    return [m.get("depolar_p") for m in modes], [m.get("depolar_u") for m in modes]


class TestParsed(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = self._tmp.name

    def test_logs_give_the_printed_ratios(self):
        for name, expected in PRINTED.items():
            with self.subTest(name=name):
                self.assertEqual(ratios(parse_alone(self.tmp, name)), expected)

    def test_the_raman_activity_beside_them_is_unchanged(self):
        data = parse_alone(self.tmp, "water_raman.out")
        self.assertEqual(
            [m["raman"] for m in data["frequencies"]], [5.7237, 75.5374, 39.0870]
        )

    def test_a_checkpoint_alone_gives_the_stored_ratios(self):
        data = parse_alone(self.tmp, "water_fk_raman.fchk")
        self.assertEqual(data["termination_status"], "Formatted checkpoint")
        self.assertEqual(ratios(data), FCHK)
        printed = PRINTED["water_fk_raman.out"]
        for got, want in zip(ratios(data), printed):
            self.assertEqual([f"{v:.4f}" for v in got], [f"{v:.4f}" for v in want])

    def test_log_with_its_checkpoint_keeps_the_log_values(self):
        data = CLI.parse_file(os.path.join(SAMPLES, "water_fk_raman.out"))
        self.assertTrue(data.get("fchk_path"))
        self.assertEqual(ratios(data), PRINTED["water_fk_raman.out"])

    def test_jobs_without_raman_have_no_ratios(self):
        for name in ("benzene_opt_freq.out", "benzene_fk_opt_freq.fchk"):
            with self.subTest(name=name):
                modes = parse_alone(self.tmp, name)["frequencies"]
                self.assertEqual(len(modes), 30)
                self.assertFalse(F.has_depolarization(modes))


class _Headers(F.QTreeWidget):
    """QTreeWidget stand-in that remembers its header labels."""

    def setHeaderLabels(self, labels):
        self.__dict__["_headers"] = list(labels)


class TestFrequencyWindow(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = self._tmp.name
        saved = F.__file__
        F.__file__ = os.path.join(self.tmp, "freq_analysis.py")
        self.addCleanup(lambda: setattr(F, "__file__", saved))

    def window(self, name):
        data = parse_alone(self.tmp, name)
        mw = MagicMock()
        mw.init_manager.current_file_path = os.path.join(self.tmp, "job.out")
        with patch.object(F, "QTreeWidget", _Headers):
            dlg = F.FrequencyDialog(
                mw, data["frequencies"], data["atoms"], data["coords"], MagicMock()
            )
        dlg.settings_file = os.path.join(self.tmp, "settings.json")
        return dlg

    def rows(self, dlg):
        tree = dlg.tree
        return [
            [tree.topLevelItem(r).text(c) for c in range(dlg._n_columns)]
            for r in range(tree.topLevelItemCount())
        ]

    def test_ratios_sit_beside_the_raman_activity(self):
        dlg = self.window("water_raman.out")
        self.assertEqual(
            dlg.tree._headers[4:], ["Raman (Å⁴/amu)", "Depolar (P)", "Depolar (U)"]
        )
        self.assertEqual(
            [row[4:] for row in self.rows(dlg)],
            [
                ["5.72", "0.5300", "0.6928"],
                ["75.54", "0.1830", "0.3094"],
                ["39.09", "0.7500", "0.8571"],
            ],
        )

    def test_a_checkpoint_alone_shows_them_as_printed(self):
        dlg = self.window("water_fk_raman.fchk")
        self.assertEqual(
            [row[5:] for row in self.rows(dlg)],
            [["0.5300", "0.6928"], ["0.1831", "0.3095"], ["0.7500", "0.8571"]],
        )

    def test_scaling_keeps_the_ratio_columns(self):
        dlg = self.window("water_raman.out")
        dlg.spin_sf_a.setValue(0.9)
        dlg.update_data()
        self.assertEqual(self.rows(dlg)[0][5:], ["0.5300", "0.6928"])

    def test_no_ratio_columns_without_raman(self):
        dlg = self.window("benzene_opt_freq.out")
        self.assertEqual(len(dlg.tree._headers), 5)
        self.assertEqual(len(self.rows(dlg)[0]), 5)

    def sticks(self, dlg, raman):
        win = F.FreqSpectrumWindow(dlg, dlg.frequencies)
        win.radio_raman.setChecked(raman)
        win.radio_ir.setChecked(not raman)
        win.switch_spectrum_type()
        path = os.path.join(self.tmp, "sticks.csv")
        with patch.object(F.QFileDialog, "getSaveFileName", return_value=(path, "")):
            win.save_sticks()
        with open(path, encoding="utf-8") as handle:
            return list(csv.reader(handle))

    def test_raman_sticks_carry_the_ratios(self):
        rows = self.sticks(self.window("water_raman.out"), True)
        self.assertEqual(
            rows,
            [
                [
                    "Raman Shift (cm-1)",
                    "Activity (Å⁴/amu)",
                    "Depolar (P)",
                    "Depolar (U)",
                ],
                ["1826.5605", "5.7237", "0.53", "0.6928"],
                ["4070.4305", "75.5374", "0.183", "0.3094"],
                ["4188.6737", "39.087", "0.75", "0.8571"],
            ],
        )

    def test_ir_sticks_are_unchanged(self):
        rows = self.sticks(self.window("water_raman.out"), False)
        self.assertEqual(rows[0], ["Frequency (cm-1)", "Intensity (km/mol)"])
        self.assertEqual(rows[1], ["1826.5605", "107.2699"])


if __name__ == "__main__":
    unittest.main()
