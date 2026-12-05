"""Link1 job steps: every step is listed with the values it produced itself.

methanol_nmr.out is a two-step run whose steps use different basis sets, so
its top-level SCF energy (step 2) differs from step 1's.
"""

import contextlib
import io
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")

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
        jobs = M.parse_file(_sample("methanol_nmr.out"))["jobs"]
        self.assertEqual([j["index"] for j in jobs], [1, 2])
        self.assertTrue(jobs[0]["keywords"].startswith("#P B3LYP/6-31G(d,p) NMR"))
        self.assertNotEqual(jobs[0]["scf_energy"], jobs[1]["scf_energy"])
        self.assertEqual(jobs[1]["n_nmr_shieldings"], 6)

    def test_top_level_keys_are_unchanged(self):
        data = M.parse_file(_sample("methanol_nmr.out"))
        self.assertEqual(data["scf_energy"], data["jobs"][1]["scf_energy"])

    def test_opt_freq_steps_are_listed_with_thermochemistry_on_the_freq_step(self):
        jobs = M.parse_file(_sample("benzene_opt_freq.out"))["jobs"]
        self.assertEqual(len(jobs), 2)
        self.assertIsNone(jobs[0]["thermal"])
        self.assertIsNotNone(jobs[1]["thermal"]["gibbs"])

    def test_job_option_returns_one_step(self):
        step1 = M.parse_file(_sample("methanol_nmr.out"), job=1)
        self.assertEqual(step1["nmr_shielding"], [])
        with self.assertRaises(KeyError):
            M.parse_file(_sample("methanol_nmr.out"), job=3)


class TestSummary(unittest.TestCase):
    def test_values_are_tagged_when_steps_disagree(self):
        code, out, _ = _run("parse", _sample("methanol_nmr.out"))
        self.assertEqual(code, 0)
        scf = next(l for l in out.splitlines() if l.startswith("SCF energy:"))
        self.assertTrue(scf.endswith("[job 2]"))
        self.assertIn("  Job 1:     #P B3LYP/6-31G(d,p)", out)

    def test_opt_freq_summary_stays_untagged(self):
        _, out, _ = _run("parse", _sample("benzene_opt_freq.out"))
        self.assertNotIn("[job", out)
        self.assertNotIn("Jobs:", out)

    def test_unknown_job_is_an_error(self):
        code, _, err = _run("parse", _sample("methanol_nmr.out"), "--job", "5")
        self.assertEqual(code, 2)
        self.assertIn("no job 5", err)


if __name__ == "__main__":
    unittest.main()
