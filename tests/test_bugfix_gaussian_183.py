"""Regression tests for the results fixed in 1.8.3, against real Gaussian 16 jobs."""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_feature_reference_gaussian_td as R

F = gui_harness.load_isolated("fchk")


def _checkpoint_alone(source, name, opened):
    with tempfile.TemporaryDirectory() as tmp:
        return R.open_job(tmp, source, (name,), opened)


class CheckpointTripletsAreLabelled(unittest.TestCase):
    """h2co_td5050.fchk alone: its 6 triplets were unlabelled and reached the window."""

    @classmethod
    def setUpClass(cls):
        cls.data = _checkpoint_alone(R.H2CO_DIR, R.H2CO_FCHK, R.H2CO_FCHK)

    def test_multiplicity_comes_from_etran_spin(self):
        self.assertEqual(
            [s["mult"] for s in self.data["tddft"]],
            [m for _, _, m, *_ in R.H2CO_STATES],
        )

    def test_the_tddft_window_gets_only_the_singlets(self):
        kept = R.G.spin_allowed_states(self.data)
        self.assertEqual([s["state"] for s in kept], R.H2CO_SINGLETS)

    def test_an_open_shell_checkpoint_stays_unlabelled(self):
        sections = {
            "Multiplicity": 2,
            "SCF Energy": -1.0,
            "ETran scalars": [1, 4],
            "ETran spin": [2],
            "ETran state values": [-0.9, 0.1, 0.0, 0.0],
        }
        self.assertIsNone(F.excited_states(sections)[0]["mult"])


class CheckpointRotatoryStrengths(unittest.TestCase):
    """methyloxirane_td.fchk alone: rotatory strengths were N/A and CD empty."""

    @classmethod
    def setUpClass(cls):
        cls.data = _checkpoint_alone(R.MO_DIR, R.MO_FCHK, "methyloxirane_td.fchk")

    def test_both_gauges_match_the_log(self):
        got = [(s["rot_len"], s["rot_vel"]) for s in self.data["tddft"]]
        self.assertEqual(got, [(row[6], row[7]) for row in R.MO_STATES])

    def test_without_magnetic_dipoles_they_stay_unknown(self):
        sections = {
            "SCF Energy": -1.0,
            "ETran scalars": [1, 7],
            "ETran state values": [-0.9, 0.1, 0.0, 0.0, 0.05, 0.0, 0.0],
        }
        state = F.excited_states(sections)[0]
        self.assertIsNone(state["rot_len"])
        self.assertIsNone(state["rot_vel"])


if __name__ == "__main__":
    unittest.main()
