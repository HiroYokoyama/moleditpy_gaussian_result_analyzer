"""TD=(50-50) runs: every excited state carries the multiplicity of its label."""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")
G = gui_harness.load_isolated("gui")

SAMPLE = os.path.join(
    os.path.dirname(__file__), "sample_outputs", "basic", "h2co_tddft.out"
)


class TestMultiplicityFromLabel(unittest.TestCase):
    def test_singlets_and_triplets_are_both_kept_and_labelled(self):
        states = M.parse_file(SAMPLE)["tddft"]
        by_label = {s["label"].split("-")[0]: s["mult"] for s in states}
        self.assertEqual(by_label, {"Singlet": 1, "Triplet": 3})
        self.assertEqual(sum(s["mult"] == 3 for s in states), 6)
        self.assertTrue(all(s["osc"] == 0.0 for s in states if s["mult"] == 3))

    def test_summary_counts_states_per_multiplicity(self):
        lines = M.summary_lines(SAMPLE, M.parse_file(SAMPLE))
        self.assertIn("Excited:     12 states (6 mult 1, 6 mult 3)", lines)


class TestSpectrumStates(unittest.TestCase):
    def test_closed_shell_run_drops_triplets(self):
        data = M.parse_file(SAMPLE)
        kept = G.spin_allowed_states(data)
        self.assertEqual({s["mult"] for s in kept}, {1})
        self.assertEqual(len(kept), 6)

    def test_open_shell_run_keeps_every_state(self):
        states = [{"mult": 2}, {"mult": 4}]
        self.assertEqual(G.spin_allowed_states({"mult": 2, "tddft": states}), states)

    def test_unlabelled_checkpoint_states_are_kept(self):
        states = [{"mult": None}]
        self.assertEqual(G.spin_allowed_states({"mult": 1, "tddft": states}), states)


class TestWindowStates(unittest.TestCase):
    def test_a_closed_shell_run_shows_singlets_and_offers_every_state(self):
        data = M.parse_file(SAMPLE)
        shown, every = G.tddft_window_states(data)
        self.assertEqual({s["mult"] for s in shown}, {1})
        self.assertEqual(len(every), 12)

    def test_a_triplets_only_run_opens_on_its_triplets(self):
        states = [{"state": 1, "mult": 3}, {"state": 2, "mult": 3}]
        shown, every = G.tddft_window_states({"mult": 1, "tddft": states})
        self.assertEqual(shown, states)
        self.assertEqual(every, states)


if __name__ == "__main__":
    unittest.main()
