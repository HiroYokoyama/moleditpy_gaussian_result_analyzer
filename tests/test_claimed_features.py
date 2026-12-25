"""Every feature the README claims, against real Gaussian output.

The table below is the list of claims. Parsing a job that has the result must
enable that feature's button; a job without it must leave the button off. The
windows themselves are opened under real Qt by test_real_windows.py.
"""

import importlib
import os
import sys
import types
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
from claimed_features import BUTTONS, DISABLED, RESULTS

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLES = os.path.join(_ROOT, "tests", "sample_outputs")
_PKG = "_gaussian_claims"
G = gui_harness.load_isolated("gui")


def _parse(name):
    """Parser data from one fixture, read without running the plugin's __init__."""
    if _PKG not in sys.modules:
        package = types.ModuleType(_PKG)
        package.__path__ = [os.path.join(_ROOT, "gaussian_result_analyzer")]
        package.PLUGIN_VERSION = "test"
        sys.modules[_PKG] = package
    parser = importlib.import_module(f"{_PKG}.parser").GaussianParser()
    path = os.path.join(_SAMPLES, name if name.endswith(".fchk") else name + ".out")
    with open(path, encoding="utf-8") as handle:
        if name.endswith(".fchk"):
            parser.load_fchk(handle.read(), path)
        else:
            parser.load_from_memory(handle.read(), path)
    return parser.data


class TestButtonsFollowTheOutput(unittest.TestCase):
    def _dialog(self, name):
        parser = MagicMock()
        parser.data = _parse(name)
        parser.filename = name + ".out"
        dlg = G.GaussianResultAnalyzerDialog(
            MagicMock(), parser, name + ".out", context=MagicMock()
        )
        dlg.update_button_states()
        return dlg

    def test_a_job_with_the_result_enables_its_button(self):
        for name, button in BUTTONS:
            with self.subTest(fixture=name, button=button):
                self.assertTrue(getattr(self._dialog(name), button).isEnabled())

    def test_a_job_without_the_result_leaves_its_button_off(self):
        for name, button in DISABLED:
            with self.subTest(fixture=name, button=button):
                self.assertFalse(getattr(self._dialog(name), button).isEnabled())


class TestClaimedResults(unittest.TestCase):
    def test_every_claimed_value_is_read(self):
        for name, section, key in RESULTS:
            with self.subTest(fixture=name, section=section, key=key):
                entries = _parse(name)[section]
                self.assertTrue(entries)
                self.assertTrue(
                    all(e.get(key) not in (None, "") for e in entries), entries
                )

    def test_triplets_of_a_td_50_50_job_are_offered(self):
        shown, every = G.tddft_window_states(_parse("basic/h2co_tddft"))
        self.assertEqual({s["mult"] for s in shown}, {1})
        self.assertEqual({s["mult"] for s in every}, {1, 3})

    def test_velocity_gauge_and_rotatory_strengths_are_read(self):
        state = next(
            s for s in _parse("basic/h2co_tddft")["tddft"] if s["osc_len"] > 0.01
        )
        self.assertGreater(state["osc_vel"], 0.0)
        self.assertIn("rot_len", state)
        self.assertIn("rot_vel", state)

    def test_j_couplings_are_read(self):
        self.assertEqual(len(_parse("basic/methanol_nmr")["nmr_couplings"]), 15)

    def test_nbo_results_are_read(self):
        data = _parse("basic/water_6d_mo")
        self.assertTrue(data["nbo_orbitals"])
        self.assertTrue(data["nbo_perturbation"])

    def test_mayer_is_not_claimed(self):
        self.assertNotIn("mayer_bond_orders", _parse("basic/water_6d_mo"))

    def test_every_listed_charge_scheme_is_read(self):
        found = set()
        for name in (
            "basic/water_6d_mo",
            "basic/water_chelpg",
            "basic/water_mk",
            "basic/water_raman",
        ):
            found.update(_parse(name)["charges"])
        self.assertEqual(
            found,
            {"Mulliken", "APT", "CHELPG", "Merz-Kollman", "Hirshfeld", "CM5", "NBO"},
        )


if __name__ == "__main__":
    unittest.main()
