"""Link1 job steps: every step is listed with the values it produced itself.

methanol_nmr.out is a two-step run whose steps use different basis sets, so
its top-level SCF energy (step 2) differs from step 1's.
"""

import contextlib
import io
import os
import sys
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")
G = gui_harness.load_isolated("gui")
L = gui_harness.load_isolated("loading")
P = gui_harness.load_isolated("parser")
U = gui_harness.load_isolated("utils")

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")


def _sample(name):
    return os.path.join(SAMPLES, name)


def _run(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = M.main(list(argv))
    return code, out.getvalue(), err.getvalue()


class TestJobsList(unittest.TestCase):
    def test_each_step_has_its_route_and_energy(self):
        jobs = M.parse_file(_sample("basic/methanol_nmr.out"))["jobs"]
        self.assertEqual([j["index"] for j in jobs], [1, 2])
        self.assertTrue(jobs[0]["keywords"].startswith("#P B3LYP/6-31G(d,p) NMR"))
        self.assertNotEqual(jobs[0]["scf_energy"], jobs[1]["scf_energy"])
        self.assertEqual(jobs[1]["n_nmr_shieldings"], 6)

    def test_top_level_keys_are_unchanged(self):
        data = M.parse_file(_sample("basic/methanol_nmr.out"))
        self.assertEqual(data["scf_energy"], data["jobs"][1]["scf_energy"])

    def test_opt_freq_steps_are_listed_with_thermochemistry_on_the_freq_step(self):
        jobs = M.parse_file(_sample("basic/benzene_opt_freq.out"))["jobs"]
        self.assertEqual(len(jobs), 2)
        self.assertIsNone(jobs[0]["thermal"])
        self.assertIsNotNone(jobs[1]["thermal"]["gibbs"])

    def test_job_option_returns_one_step(self):
        step1 = M.parse_file(_sample("basic/methanol_nmr.out"), job=1)
        self.assertEqual(step1["nmr_shielding"], [])
        with self.assertRaises(KeyError):
            M.parse_file(_sample("basic/methanol_nmr.out"), job=3)


class TestSummary(unittest.TestCase):
    def test_values_are_tagged_when_steps_disagree(self):
        code, out, _ = _run("parse", _sample("basic/methanol_nmr.out"))
        self.assertEqual(code, 0)
        scf = next(l for l in out.splitlines() if l.startswith("SCF energy:"))
        self.assertTrue(scf.endswith("[job 2]"))
        self.assertIn("  Job 1:     #P B3LYP/6-31G(d,p)", out)

    def test_opt_freq_summary_stays_untagged(self):
        _, out, _ = _run("parse", _sample("basic/benzene_opt_freq.out"))
        self.assertNotIn("[job", out)
        self.assertNotIn("Jobs:", out)

    def test_unknown_job_is_an_error(self):
        code, _, err = _run("parse", _sample("basic/methanol_nmr.out"), "--job", "5")
        self.assertEqual(code, 2)
        self.assertIn("no job 5", err)


class TestViews(unittest.TestCase):
    """What the main window offers: the whole file and each calculation in it."""

    def _parser(self, name):
        parser = P.GaussianParser()
        with open(_sample(name), encoding="utf-8") as fh:
            parser.load_from_memory(fh.read(), name)
        return parser

    def test_steps_gaussian_adds_itself_are_no_choice(self):
        for name in (
            "basic/water_cbsqb3.out",
            "basic/benzene_opt_freq.out",
            "basic/water_mp2.out",
        ):
            with self.subTest(name):
                self.assertEqual(self._parser(name).views, [])

    def test_a_later_job_is_told_from_an_internal_step(self):
        labels = [
            label.split(" #")[0]
            for label, _d in self._parser("basic/hcn_irc.out").views
        ]
        self.assertEqual(
            labels, ["Whole file (last value of each kind)", "Jobs 1-2:", "Job 3:"]
        )

    def test_the_whole_file_opens_when_all_jobs_have_the_same_molecule(self):
        self.assertEqual(self._parser("basic/hcn_irc.out").default_view(), 0)

    def test_the_last_job_opens_when_the_charge_differs(self):
        parser = self._parser("job_outputs/cation_after_neutral.out")
        self.assertEqual(parser.default_view(), 2)
        neutral, cation = parser.views[1][1], parser.views[2][1]
        self.assertEqual((neutral["charge"], cation["charge"]), (0, 1))
        self.assertIsNone(neutral.get("spin_s2"))
        self.assertAlmostEqual(cation["spin_s2"]["actual"], 0.7525, places=2)
        self.assertEqual(
            {o["spin"] for o in neutral["orbital_energies"]}, {"restricted"}
        )

    def test_coefficients_of_an_earlier_method_do_not_open_with_later_energies(self):
        parser = self._parser("job_outputs/water_mp4_cisd.out")
        self.assertEqual(parser.default_view(), 0)
        parser.data["mo_coeffs"] = parser.views[1][1]["mo_coeffs"] = {
            "0_restricted": {}
        }
        parser.views[1][1]["scf_energy"] -= 0.1
        self.assertEqual(parser.default_view(), len(parser.views) - 1)

    def test_a_checkpoint_belongs_to_the_whole_file_and_the_last_job(self):
        path = _sample("job_outputs/heptadecane_allcheck_run2.out")
        parser = L.GaussianParser()
        L.parse_into(parser, path, L.read_gaussian_text(path))
        self.assertTrue(parser.data["mo_coeffs"])
        self.assertIs(parser.views[2][1]["mo_coeffs"], parser.data["mo_coeffs"])
        self.assertFalse(parser.views[1][1].get("mo_coeffs"))


class TestJobSelector(unittest.TestCase):
    def setUp(self):
        self.path = _sample("job_outputs/cation_after_neutral.out")
        self.parser = P.GaussianParser()
        with open(self.path, encoding="utf-8") as fh:
            self.parser.load_from_memory(fh.read(), self.path)
        self.dlg = G.GaussianResultAnalyzerDialog(
            MagicMock(), self.parser, "", context=MagicMock()
        )
        for name in ("load_structure_3d", "update_button_states"):
            patcher = patch.object(self.dlg, name)
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_the_last_job_is_shown_on_opening(self):
        self.assertIs(self.parser.data, self.parser.views[2][1])
        self.assertEqual(self.dlg.cmb_job.currentIndex(), 2)

    def test_selecting_a_job_swaps_the_data_every_dialog_reads(self):
        self.dlg.select_job(1)
        self.assertIs(self.parser.data, self.parser.views[1][1])
        self.assertEqual(self.parser.data["charge"], 0)
        self.dlg.select_job(0)
        self.assertEqual(len(self.parser.data["jobs"]), 2)

    def test_the_button_switches_between_the_two_sets_of_orbitals(self):
        path = _sample("result_tables/nto_rhf.out")
        parser = L.GaussianParser()
        L.parse_into(parser, path, L.read_gaussian_text(path))
        dlg = G.GaussianResultAnalyzerDialog(
            MagicMock(), parser, "", context=MagicMock()
        )
        with (
            patch.object(dlg, "load_structure_3d"),
            patch.object(dlg, "show_mo_analyzer") as opened,
        ):
            dlg.select_job(1)
            dlg.cmb_job.setCurrentIndex(1)
            own = parser.data
            for expected in (parser.checkpoint_view, own):
                dlg.switch_orbitals()
                self.assertIs(parser.data, expected)
        self.assertEqual(opened.call_count, 2)

    def test_a_refused_close_keeps_the_current_job(self):
        shown = self.parser.data
        with patch.object(self.dlg, "close_all_sub_dialogs", return_value=False):
            self.dlg.select_job(1)
        self.assertIs(self.parser.data, shown)

    def test_each_job_has_its_own_cube_names(self):
        self.assertEqual(U.job_suffix(self.parser), "_job2")
        self.dlg.select_job(0)
        self.assertEqual(U.job_suffix(self.parser), "")
        self.parser.views[1] = ("Jobs 1-2: #p Opt Freq", self.parser.data)
        self.parser.views[0] = ("Whole file", {})
        self.assertEqual(U.job_suffix(self.parser), "_job1-2")


if __name__ == "__main__":
    unittest.main()
