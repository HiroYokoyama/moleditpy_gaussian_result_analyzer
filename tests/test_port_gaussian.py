"""
tests/test_port_gaussian.py
Regressions for wrong results fixed in a sibling plugin and present here too:
IR/Raman band width, TD-DFT broadening in eV, the energy diagram's occupied
threshold, stale NMR merge groups, the optimisation convergence tables and
the command line's convergence claim for a checkpoint alone.
"""

import contextlib
import csv
import io
import math
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

_SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs", "basic")
_PARSER = load_standalone_parser()

F = gui_harness.load_isolated("freq_analysis")
T = gui_harness.load_isolated("tddft_analysis")
E = gui_harness.load_isolated("energy_diag")
N = gui_harness.load_isolated("nmr_analysis")
C = gui_harness.load_isolated("cli")


def _data(name):
    parser = _PARSER.GaussianParser()
    path = os.path.join(_SAMPLES, name)
    with open(path, encoding="utf-8", errors="replace") as fh:
        parser.load_from_memory(fh.read(), path)
    return parser.data


def _ir_modes():
    return [{"freq": 0.0, "ir": 0.0, "raman": 0.0, "vector": []}] * 6 + [
        {"freq": 1700.0, "ir": 100.0, "raman": 0.0, "vector": []}
    ]


class TestIRSigmaIsTheStandardDeviation(unittest.TestCase):
    """The IR/Raman window's "Sigma" is the band's Gaussian standard deviation."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        saved = F.__file__
        F.__file__ = os.path.join(self._tmp.name, "freq_analysis.py")
        self.addCleanup(lambda: setattr(F, "__file__", saved))
        mw = MagicMock()
        mw.init_manager.current_file_path = os.path.join(self._tmp.name, "job.out")
        self.dlg = F.FrequencyDialog(
            mw, _ir_modes(), ["C"], [[0.0, 0.0, 0.0]], MagicMock()
        )
        self.dlg.settings_file = os.path.join(self._tmp.name, "settings.json")
        self.win = F.FreqSpectrumWindow(self.dlg, _ir_modes())

    def _drawn_fwhm(self):
        path = os.path.join(self._tmp.name, "ir.csv")
        self.win.chk_auto_x.setChecked(True)
        self.win.spectrum.set_auto_x_range()
        self.assertTrue(self.win.spectrum.save_csv(path))
        with open(path, encoding="utf-8") as f:
            rows = [(float(a), float(b)) for a, b in list(csv.reader(f))[1:]]
        top = max(y for _, y in rows)
        above = [x for x, y in rows if y >= top / 2]
        return max(above) - min(above)

    def test_default_sigma_draws_its_fwhm(self):
        sigma = self.win.spin_sigma.value()
        fwhm = 2.0 * math.sqrt(2.0 * math.log(2.0)) * sigma
        self.assertAlmostEqual(self._drawn_fwhm(), fwhm, delta=0.05 * fwhm)

    def test_a_changed_sigma_draws_its_fwhm(self):
        self.win.spin_sigma.setValue(8.0)
        self.win.spin_sigma.valueChanged.emit(8.0)
        fwhm = 2.0 * math.sqrt(2.0 * math.log(2.0)) * 8.0
        self.assertAlmostEqual(self._drawn_fwhm(), fwhm, delta=0.05 * fwhm)


class _QtRoundingSpinBox(T.QDoubleSpinBox):
    """QDoubleSpinBox that rounds to its decimals (2 unless set), as Qt does."""

    def setDecimals(self, d):
        self.__dict__["_decimals"] = d

    def decimals(self):
        return self.__dict__.get("_decimals", 2)

    def setValue(self, v):
        super().setValue(round(v, self.decimals()))


class TestTDDFTBroadeningInEV(unittest.TestCase):
    """Switching the FWHM to eV must not round the band width."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        excitations = [
            {"state": 1, "energy_nm": 250.0, "energy_cm": 40000.0, "osc": 0.1}
        ]
        with patch.object(T, "QDoubleSpinBox", _QtRoundingSpinBox):
            self.dlg = T.TDDFTDialog(MagicMock(), excitations)
        self.dlg.settings_file = os.path.join(self._tmp.name, "settings.json")
        self.dlg.spin_sigma.setValue(3000.0)
        self.dlg.update_spectrum_sigma()

    def _fwhm_cm(self):
        return self.dlg.spectrum.sigma * T.FWHM_TO_SIGMA

    def test_switching_to_ev_keeps_the_drawn_fwhm(self):
        self.dlg.combo_sigma_unit.setCurrentIndex(1)
        self.dlg.on_sigma_unit_changed()
        self.assertAlmostEqual(self._fwhm_cm(), 3000.0, delta=1.0)

    def test_a_round_trip_restores_the_wavenumber_value(self):
        self.dlg.combo_sigma_unit.setCurrentIndex(1)
        self.dlg.on_sigma_unit_changed()
        self.dlg.combo_sigma_unit.setCurrentIndex(0)
        self.dlg.on_sigma_unit_changed()
        self.assertAlmostEqual(self.dlg.spin_sigma.value(), 3000.0, delta=1.0)


class _Point:
    def __init__(self, x, y):
        self._x, self._y = x, y

    def x(self):
        return self._x

    def y(self):
        return self._y


class _Rect:
    def __init__(self, x, y, w, h):
        self._x, self._y, self._w, self._h = x, y, w, h

    def left(self):
        return self._x

    def right(self):
        return self._x + self._w

    def center(self):
        return _Point(self._x + self._w // 2, self._y + self._h // 2)


def _diagram(data):
    dlg = E.EnergyDiagramDialog(data)
    dlg.width = lambda: 500
    dlg.height = lambda: 600
    dlg.unit_combo = MagicMock()
    dlg.unit_combo.currentText.return_value = "eV"
    dlg.status_label = MagicMock()
    return dlg


class TestDiagramFractionalOccupation(unittest.TestCase):
    """Near-zero occupations above the gap are not the HOMO, as in the MO table."""

    DATA = {
        "type": "RHF",
        "energies": [-1.0, -0.8, -0.5, 0.20, 0.25, 0.6],
        "occupations": [2.0, 2.0, 1.9994, 0.0004, 0.0002, 0.0],
    }

    def setUp(self):
        saved = E.QRect
        E.QRect = _Rect
        self.addCleanup(lambda: setattr(E, "QRect", saved))

    def test_frontier_energies_follow_the_mo_table_threshold(self):
        dlg = _diagram(self.DATA)
        self.assertEqual(dlg.homo_energy, -0.5)
        self.assertEqual(dlg.lumo_energy, 0.20)

    def test_labels_put_homo_below_the_gap(self):
        dlg = _diagram(self.DATA)
        dlg.current_min, dlg.current_max = -1.5, 1.0
        dlg.paintEvent(object())
        labels = {zone[1]: zone[2] for zone in dlg.hit_zones}
        self.assertEqual(labels[2], "HOMO")
        self.assertEqual(labels[3], "LUMO")
        self.assertEqual(labels[4], "LUMO+1")

    def test_integer_occupations_are_unchanged(self):
        dlg = _diagram(
            {"type": "RHF", "energies": [-1.0, -0.5, 0.2], "occupations": [2, 2, 0]}
        )
        self.assertEqual((dlg.homo_energy, dlg.lumo_energy), (-0.5, 0.2))


def _methanol_like_dialog(merged):
    """C0 and two H atoms, shown in the H view against TMS."""
    dlg = N.NMRDialog.__new__(N.NMRDialog)
    dlg.data = [
        {"atom_idx": 0, "atom_sym": "C", "shielding": 152.05},
        {"atom_idx": 1, "atom_sym": "H", "shielding": 29.15},
        {"atom_idx": 2, "atom_sym": "H", "shielding": 29.23},
    ]
    dlg.displayed_data = [d for d in dlg.data if d["atom_sym"] == "H"]
    dlg.couplings = []
    dlg.delta_ref = 0.0
    dlg.sigma_ref = 31.80
    dlg.merged_peaks = merged
    return dlg


class TestStaleMergeGroups(unittest.TestCase):
    """A merge file saved for an earlier molecule under the same job name
    must not average shieldings of different nuclei or count missing atoms."""

    def test_group_mixing_nuclei_is_not_averaged(self):
        dlg = _methanol_like_dialog([{"indices": [0, 1]}])
        peaks = N.NMRDialog._get_current_peaks(dlg)
        shifts = sorted(round(p[0], 2) for p in peaks)
        self.assertEqual(shifts, [2.57, 2.65])
        self.assertTrue(all(p[1] == 1.0 for p in peaks))

    def test_group_with_missing_atom_does_not_inflate_the_count(self):
        dlg = _methanol_like_dialog([{"indices": [2, 7]}])
        peaks = N.NMRDialog._get_current_peaks(dlg)
        self.assertEqual(sum(p[1] for p in peaks), 2.0)

    def test_valid_group_is_still_merged(self):
        dlg = _methanol_like_dialog([{"indices": [1, 2]}])
        peaks = N.NMRDialog._get_current_peaks(dlg)
        self.assertEqual(len(peaks), 1)
        self.assertAlmostEqual(peaks[0][0], 31.80 - (29.15 + 29.23) / 2)
        self.assertEqual(peaks[0][1], 2.0)

    def test_table_matches_the_plot(self):
        dlg = _methanol_like_dialog([{"indices": [0, 1]}])
        cells = {}
        dlg.table = MagicMock()
        dlg.table.setItem.side_effect = lambda r, c, item: cells.__setitem__(
            (r, c), item.text()
        )
        dlg.plot_spectrum = MagicMock()
        N.NMRDialog.recalc(dlg)
        shifts = sorted(v for (_, c), v in cells.items() if c == 3)
        self.assertEqual(shifts, ["2.57", "2.65"])


def _force_rows(steps):
    return [
        (
            s["scan_step_id"],
            s["step"],
            s["convergence"].get("Maximum Force", {}).get("value"),
            s["convergence"].get("Maximum Force", {}).get("converged"),
        )
        for s in steps
    ]


class TestConvergenceTableBelongsToItsStep(unittest.TestCase):
    """Gaussian prints each step's table after its "Step number" line, before
    the next geometry; the table is that step's, not the next one's."""

    def test_an_optimisation_keeps_each_table_on_its_geometry(self):
        steps = _data("benzene_opt_freq.out")["scan_steps"]
        self.assertEqual(
            _force_rows(steps), [(1, 1, "0.001764", "NO"), (1, 2, "0.000210", "YES")]
        )
        self.assertAlmostEqual(steps[0]["energy"], -232.248632640)
        self.assertAlmostEqual(steps[1]["energy"], -232.248651275)

    def test_a_scan_point_ends_converged_and_the_next_starts_unconverged(self):
        rows = _force_rows(_data("ethane_scan.out")["scan_steps"])
        self.assertEqual(rows[0], (1, 1, "0.018078", "NO"))
        self.assertEqual(rows[3], (1, 4, "0.000156", "YES"))
        self.assertEqual(rows[4], (2, 1, "0.006190", "NO"))
        self.assertEqual(rows[-1][3], "YES")
        self.assertTrue(all(r[2] is not None for r in rows))


class TestCheckpointAloneMakesNoConvergenceClaim(unittest.TestCase):
    """A checkpoint records the optimisation steps but not whether it converged."""

    @staticmethod
    def _run(path):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            code = C.main(["parse", path])
        return code, out.getvalue()

    def test_a_lone_checkpoint_does_not_say_not_converged(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "water_fk_opt.fchk")
            shutil.copy(os.path.join(_SAMPLES, "water_fk_opt.fchk"), path)
            code, out = self._run(path)
        self.assertEqual(code, 0)
        self.assertIn("4 opt_cycle", out)
        self.assertNotIn("Optimised:", out)

    def test_the_output_beside_it_still_reports_convergence(self):
        code, out = self._run(os.path.join(_SAMPLES, "water_fk_opt.out"))
        self.assertEqual(code, 0)
        self.assertIn("Optimised:   converged", out)


if __name__ == "__main__":
    unittest.main()
