"""Regression tests for wrong-result bugs in the spectrum dialogs."""

import csv
import os
import sys
import tempfile
import threading
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

N = gui_harness.load_isolated("nmr_analysis")
NP = sys.modules[N.__package__ + ".nmr_plot"]
S = gui_harness.load_isolated("spectrum_widget")

#: FWHM-to-width factor of the widget's exp(-((x-x0)/sigma)^2) lineshape
FWHM_TO_SIGMA = 1.6651092223153954


def _peak_height(x, y, centre, window):
    """Largest curve value within *window* of *centre*."""
    near = np.abs(np.asarray(x) - centre) < window
    return float(np.max(np.asarray(y)[near]))


class TestSimulatedPeakHeights(unittest.TestCase):
    """The simulated NMR spectrum must keep relative peak heights."""

    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmpdir.cleanup)
        host = MagicMock()
        data = [{"atom_idx": i, "atom_sym": "H", "shielding": 30.0} for i in range(4)]
        self.dlg = N.NMRDialog(host, data, couplings=[], file_path=None)
        self.dlg.settings_file = os.path.join(self._tmpdir.name, "settings.json")
        self.dlg.merged_peaks = []
        self.dlg.chk_real_spectrum.setChecked(False)
        self.dlg.chk_auto_x.setChecked(False)
        self.dlg.spin_mhz.setValue(400.0)
        self.dlg.spin_real_width.setValue(1.0)

    def _simulate(self, symbol, peaks, x_max, x_min):
        """Run plot_real_spectrum on *peaks* and return the plotted (ppm, y)."""
        self.dlg.current_nucleus = symbol
        self.dlg.data = [
            {"atom_idx": i, "atom_sym": symbol, "shielding": 0.0}
            for i in range(len(peaks))
        ]
        self.dlg.displayed_data = self.dlg.data
        self.dlg._get_current_peaks = lambda: list(peaks)
        self.dlg.spin_x_max.setValue(x_max)
        self.dlg.spin_x_min.setValue(x_min)
        ax = MagicMock()

        def run(specs, grid, width):
            return NP._simulate_lineshape(specs, grid, width, threading.Event())

        with (
            patch.object(NP, "first_order_multiplet", lambda sig, cpl: [sig]),
            patch.object(self.dlg, "_run_coupling_simulation", side_effect=run),
        ):
            self.dlg.plot_real_spectrum(ax)
        x, y = ax.plot.call_args.args[:2]
        return x, y

    def test_proton_integrals_survive_the_grid(self):
        # A merged 3H peak and a 1H peak at the default 400 MHz, 1 Hz, 12..-1
        # ppm: the 8192-point grid was 0.76 Hz apart and showed 3:1 as 2.6:1.
        peaks = [(7.26, 3.0, True, [0, 1, 2]), (1.2, 1.0, False, [3])]
        x, y = self._simulate("H", peaks, 12.0, -1.0)
        ratio = _peak_height(x, y, 7.26, 0.01) / _peak_height(x, y, 1.2, 0.01)
        self.assertAlmostEqual(ratio, 3.0, delta=0.06)

    def test_carbon_peaks_are_not_lost_between_grid_points(self):
        # 13C at 100.6 MHz over 220..-10 ppm put grid points 3.4 Hz apart
        # around 1 Hz wide lines: equal peaks came out at 9 % to 78 % height.
        peaks = [(128.5, 1.0, False, [0]), (50.01, 1.0, False, [1])]
        x, y = self._simulate("C", peaks, 220.0, -10.0)
        h1 = _peak_height(x, y, 128.5, 0.05)
        h2 = _peak_height(x, y, 50.01, 0.05)
        self.assertAlmostEqual(h2 / h1, 1.0, delta=0.03)

    def test_grid_size_is_bounded(self):
        self.assertEqual(NP.simulation_grid_points(10.0, 1.0), 8192)
        self.assertEqual(NP.simulation_grid_points(1e9, 0.01), 1 << 18)


class TestWavelengthRangeOfEnergyBroadenedBands(unittest.TestCase):
    """A band broadened in cm-1 must fit the nm window it is shown and exported in."""

    # One 700 nm state, 3000 cm-1 FWHM: its half-maximum points lie at
    # 633.5 nm and 782.1 nm. The fixed 50 nm margin showed and exported only
    # 650..750 nm, cutting the band at 69 % and 76 % of its height.
    BLUE_HALF_MAX = 1e7 / (1e7 / 700.0 + 1500.0)
    RED_HALF_MAX = 1e7 / (1e7 / 700.0 - 1500.0)

    def _widget(self):
        w = S.SpectrumWidget(
            [{"energy_nm": 700.0, "osc": 0.1}],
            x_key="energy_nm",
            y_key="osc",
            x_unit="Wavelength (nm)",
        )
        w.broaden_in_energy = True
        w.normalization_mode = "area"
        w.sigma = 3000.0 / FWHM_TO_SIGMA
        w.plot_spectrum()
        return w

    def test_auto_range_shows_the_whole_band(self):
        lo, hi = sorted(self._widget().canvas.axes.get_xlim())
        self.assertLess(lo, self.BLUE_HALF_MAX)
        self.assertGreater(hi, self.RED_HALF_MAX)

    def test_csv_export_holds_the_whole_band(self):
        w = self._widget()
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = os.path.join(tmp.name, "uv.csv")
        self.assertTrue(w.save_csv(path))
        with open(path, encoding="utf-8") as f:
            rows = [[float(v) for v in r] for r in list(csv.reader(f))[1:]]
        y = [r[1] for r in rows]
        self.assertLess(y[0], 1e-3 * max(y))
        self.assertLess(y[-1], 1e-3 * max(y))

    def test_curve_spans_a_wider_manual_range(self):
        # The curve stopped at 800 nm, at 37 % of its height, whatever the range.
        w = self._widget()
        w.set_x_range(500.0, 1000.0)
        x = w.canvas.axes.lines[0].get_xdata()
        self.assertGreaterEqual(max(x), 1000.0)
        self.assertLessEqual(min(x), 500.0)


if __name__ == "__main__":
    unittest.main()
