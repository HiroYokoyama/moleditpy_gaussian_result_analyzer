"""
tests/test_bugfix_gaussian_other.py
Regressions for wrong results shown by the force, properties and bond-analysis
dialogs on real Gaussian outputs.
"""

import csv
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

_SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs", "basic")
_PARSER = load_standalone_parser()

F = gui_harness.load_isolated("force_analysis")
P = gui_harness.load_isolated("property_analysis")
B = gui_harness.load_isolated("bond_analysis")


def _data(name):
    parser = _PARSER.GaussianParser()
    path = os.path.join(_SAMPLES, name)
    with open(path, encoding="utf-8", errors="replace") as fh:
        parser.load_from_memory(fh.read(), path)
    return parser.data


def _fchk_data(name):
    parser = _PARSER.GaussianParser()
    path = os.path.join(_SAMPLES, name)
    with open(path, encoding="utf-8", errors="replace") as fh:
        parser.load_fchk(fh.read(), path)
    return parser.data


class TestConvergenceGraphReadsGaussianRows(unittest.TestCase):
    """Gaussian names its rows "Maximum Force" etc., not "max gradient"."""

    def setUp(self):
        self.steps = _data("ethane_scan.out")["scan_steps"]
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = os.path.join(tmp.name, "conv.csv")

    def test_the_csv_carries_the_printed_force_and_displacement(self):
        dlg = F.ConvergenceGraphDialog(MagicMock(), self.steps)
        file_dialog = MagicMock()
        file_dialog.getSaveFileName.return_value = (self.path, "")
        with gui_harness.qt_available(QFileDialog=file_dialog):
            with patch.object(F, "QMessageBox", MagicMock()):
                dlg.export_csv()
        with open(self.path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        filled = [r for r in rows if r["MAX Grad Value"] != ""]
        self.assertTrue(filled)
        conv = next(s["convergence"] for s in self.steps if s["convergence"])
        first = filled[0]
        self.assertAlmostEqual(
            float(first["MAX Grad Value"]), float(conv["Maximum Force"]["value"])
        )
        self.assertAlmostEqual(
            float(first["RMS Grad Value"]), float(conv["RMS Force"]["value"])
        )
        self.assertAlmostEqual(
            float(first["MAX Step Value"]),
            float(conv["Maximum Displacement"]["value"]),
        )
        self.assertAlmostEqual(
            float(first["RMS Step Tolerance"]),
            float(conv["RMS Displacement"]["tolerance"]),
        )
        self.assertEqual(
            first["MAX Grad Converged"], conv["Maximum Force"]["converged"]
        )

    def test_the_generic_key_still_wins(self):
        conv = {"max gradient": {"value": "1"}, "Maximum Force": {"value": "2"}}
        self.assertEqual(F.conv_entry(conv, "max gradient")["value"], "1")
        self.assertEqual(F.conv_entry({}, "energy change"), None)


class TestPropertiesRows(unittest.TestCase):
    @staticmethod
    def _rows(data):
        return dict(P.property_rows(data))

    def test_a_single_point_does_not_report_a_failed_convergence(self):
        rows = self._rows(_data("h2co_tddft.out"))
        self.assertNotIn("Converged", rows)
        self.assertNotIn("Optimization converged", rows)

    def test_a_rigid_scan_does_not_report_a_failed_optimization(self):
        rows = self._rows(_data("ethane_rigid_scan.out"))
        self.assertNotIn("Optimization converged", rows)

    def test_a_converged_optimization_is_reported(self):
        rows = self._rows(_data("benzene_opt_freq.out"))
        self.assertEqual(rows["Optimization converged"], "Yes")

    def test_an_unfinished_optimization_is_reported(self):
        data = _data("benzene_opt_freq.out")
        data["converged"] = False
        self.assertEqual(self._rows(data)["Optimization converged"], "No")

    def test_a_checkpoint_alone_does_not_claim_a_failed_optimization(self):
        rows = self._rows(_fchk_data("water_fk_opt.fchk"))
        self.assertNotIn("Optimization converged", rows)

    def test_the_hf_energy_of_a_ccsdt_job_is_not_called_the_final_energy(self):
        data = _data("water_ccsdt.out")
        rows = self._rows(data)
        self.assertNotIn("Final Single Point Energy (Eh)", rows)
        self.assertEqual(rows["SCF Energy (Eh)"], f"{data['scf_energy']:.8f}")


class TestNboDetailAtomNumbers(unittest.TestCase):
    def test_hybrids_are_numbered_like_the_orbital_title(self):
        data = _data("c33cl_nbo7.out")
        row = next(
            i for i, o in enumerate(data["nbo_orbitals"]) if o["atoms"] == "C  1- H 34"
        )
        dlg = B.BondAnalysisDialog(MagicMock(), data)
        box = MagicMock()
        with patch.object(B, "QMessageBox", box):
            dlg._show_nbo_detail(row)
        text = box.information.call_args.args[2]
        self.assertIn("  C 1:  s 23.43%", text)
        self.assertIn("  H 34:  s 99.90%", text)
        self.assertNotIn("C 0:", text)
        self.assertNotIn("H 33:", text)


if __name__ == "__main__":
    unittest.main()
