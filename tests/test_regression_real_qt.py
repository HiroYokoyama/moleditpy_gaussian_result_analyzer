"""Fixes that only real Qt shows, each checked in a child process.

Skipped without PySide6 and the scientific packages, unless REQUIRE_REAL_QT=1,
which the Real Qt workflow sets.
"""

import os
import subprocess
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PREFIX = """
import sys
from unittest.mock import MagicMock
try:
    import matplotlib, numpy, pyvista, rdkit
    from PySide6.QtWidgets import QApplication, QWidget
except ImportError as error:
    print(error, file=sys.stderr)
    sys.exit(77)
app = QApplication([])
"""


class TestRealQt(unittest.TestCase):
    def _run(self, body):
        env = dict(os.environ, QT_QPA_PLATFORM="offscreen", PYVISTA_OFF_SCREEN="true")
        env.update(PYTHONPATH=ROOT, PYTHONUTF8="1")
        result = subprocess.run(
            [sys.executable, "-X", "faulthandler", "-c", PREFIX + body],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            cwd=ROOT,
            env=env,
            timeout=120,
            check=False,
        )
        if result.returncode == 77 and os.environ.get("REQUIRE_REAL_QT") != "1":
            self.skipTest("real Qt and the scientific packages are not installed")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    TDDFT = """
from gaussian_result_analyzer import tddft_analysis as T
T.load_section = lambda *a: {}
T.save_section = lambda *a: None
parent = QWidget()
parent.mw, parent.context, parent.file_path = MagicMock(), MagicMock(), "job.out"
parent.parser = MagicMock()
states = [{"state": 1, "energy_ev": 4.0, "energy_nm": 309.96, "energy_cm": 32262.0,
           "osc": 0.1, "mult": 1, "transitions": []}]
"""

    def test_reset_defaults_draws_the_sticks_again(self):
        self._run(
            self.TDDFT
            + """
d = T.TDDFTDialog(parent, states)
d.chk_sticks.setChecked(True)
d.chk_sticks.setChecked(False)
assert d.spectrum.show_sticks is False
d.reset_defaults()
assert d.chk_sticks.isChecked() and d.spectrum.show_sticks is True
"""
        )

    def test_a_narrow_band_keeps_its_width_in_ev(self):
        self._run(
            self.TDDFT
            + """
d = T.TDDFTDialog(parent, states)
d.combo_sigma_unit.setCurrentIndex(0)
d.spin_sigma.setValue(500.0)
d.combo_sigma_unit.setCurrentIndex(1)
assert abs(d.spin_sigma.value() - 0.062) < 1e-4, d.spin_sigma.value()
assert abs(d.spectrum.sigma * T.FWHM_TO_SIGMA - 500.0) < 1.0
d.combo_sigma_unit.setCurrentIndex(0)
assert abs(d.spin_sigma.value() - 500.0) < 1.0

T.load_section = lambda *a: {"sigma": 0.05, "sigma_unit_idx": 1}
d = T.TDDFTDialog(parent, states)
d.settings_file = sys.executable  # any file that exists
d.load_settings()
assert abs(d.spin_sigma.value() - 0.05) < 1e-9, d.spin_sigma.value()
"""
        )

    def test_the_simulated_splitting_is_the_mean_of_the_signed_couplings(self):
        self._run("""
from gaussian_result_analyzer.nmr_analysis import NMRDialog
shielding = [{"atom_idx": i, "atom_sym": "H", "shielding": s, "isotropic": s}
             for i, s in enumerate((28.0, 28.0, 28.0, 31.0))]
for values, mean in (((-0.5, 2.5, -0.5), 0.5), ((0.0, 12.0, 0.0), 4.0)):
    couplings = [{"atom_idx1": i, "atom_idx2": 3, "coupling": j}
                 for i, j in enumerate(values)]
    parent = QWidget()
    parent.parser, parent.mw, parent.context = MagicMock(), MagicMock(), MagicMock()
    parent.file_path = None
    d = NMRDialog(parent, shielding, couplings=couplings, file_path=None)
    d.merged_peaks = [{"indices": [0, 1, 2]}]
    specs = []
    d._run_coupling_simulation = lambda s, x, w: specs.append(s)
    d.chk_real_spectrum.setChecked(True)
    d.plot_spectrum()
    found = [j for _shift, _height, js in specs[-1] for j, _n in js]
    assert found and all(abs(j - mean) < 1e-9 for j in found), found
""")


if __name__ == "__main__":
    unittest.main()
