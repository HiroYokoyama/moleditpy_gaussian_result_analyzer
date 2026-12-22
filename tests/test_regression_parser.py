"""Regression tests for wrong results found by checking the parser against real logs."""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

_SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
_P = load_standalone_parser("gaussian_parser_bugfix")
CLI = gui_harness.load_isolated("cli")


def _text(name):
    with open(os.path.join(_SAMPLES, name), encoding="utf-8") as handle:
        return handle.read()


def _parse_text(text, name="job.out"):
    parser = _P.GaussianParser()
    parser.load_from_memory(text, name)
    return parser.data


class NboTablesFollowTheFinalAnalysis(unittest.TestCase):
    """Opt Freq runs NBO at the first geometry, the last, and in the Freq step."""

    @classmethod
    def setUpClass(cls):
        cls.data = _parse_text(_text("methyl_radical_nbo.out"))

    def test_population_matches_the_npa_charges(self):
        population = [(r["element"], r["charge"]) for r in self.data["nbo_population"]]
        charges = [(r["atom_sym"], r["charge"]) for r in self.data["charges"]["NBO"]]
        self.assertEqual(population, charges)
        self.assertAlmostEqual(self.data["nbo_population"][0]["charge"], -0.53797)

    def test_totals_come_from_the_final_geometry(self):
        self.assertAlmostEqual(self.data["nbo_totals"]["lewis"], 4.99907)
        self.assertAlmostEqual(self.data["nbo_totals"]["valence_nonlewis"], 0.00070)

    def test_configuration_and_nao_come_from_the_final_geometry(self):
        self.assertEqual(
            self.data["nbo_configurations"][0]["raw"],
            "[core]2S( 1.21)2p( 3.32)3p( 0.01)",
        )
        self.assertAlmostEqual(self.data["nbo_nao"][1]["occupancy"], 1.20641)


class ScanSummaryWithTouchingColumns(unittest.TestCase):
    """A scanned dihedral passing -100 degrees fuses two F10.5 columns."""

    def test_values_are_split_rather_than_aborting_the_load(self):
        text = _text("ethane_scan.out").replace("Scan    ", "estimate")
        text = text.replace(
            " ! D3    D(3,1,2,8)             60.0006         estimate D2E/DX2",
            " ! D3    D(3,1,2,8)             60.0006         Scan    D2E/DX2",
        )
        steps = _parse_text(text)["scan_steps"]
        points = {}
        for step in steps:
            points[step["scan_step_id"]] = step["scan_coord"]
        self.assertEqual(points[6], 161.22710)
        self.assertEqual(points[7], -180.00605)
        self.assertEqual(points[2], 78.76894)


class VelocityGaugeOscillatorStrength(unittest.TestCase):
    """Osc.(frdel) is the mixed length-velocity form; the velocity table has its own."""

    def test_velocity_strengths_come_from_the_velocity_table(self):
        states = {s["state"]: s for s in _parse_text(_text("h2co_tddft.out"))["tddft"]}
        self.assertEqual(states[5]["osc_vel"], 0.0154)
        self.assertEqual(states[8]["osc_vel"], 0.0508)
        self.assertEqual(states[12]["osc_vel"], 0.0045)
        self.assertEqual(states[5]["osc_len"], 0.0171)


_OVERFLOW = """\
 Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1         53           0        0.000000    0.000000    0.000000
      2          1           0        0.000000    0.000000    1.610000
 ---------------------------------------------------------------------
     6 alpha electrons        6 beta electrons
 SCF Done:  E(RHF) =  -6917.12345678     A.U. after   12 cycles
 The electronic state is 1-SG.
 Alpha  occ. eigenvalues -- **********-180.12345-170.23456 -28.12345 -26.54321
 Alpha  occ. eigenvalues --   -0.50000
 Alpha virt. eigenvalues --    0.10000   0.20000
"""


class OverflowedOrbitalEnergy(unittest.TestCase):
    """An iodine 1s energy does not fit F10.5 and prints as asterisks."""

    def setUp(self):
        self.orbitals = _parse_text(_OVERFLOW)["orbital_energies"]

    def test_later_orbitals_keep_their_numbers(self):
        energies = {o["index"]: o["energy"] for o in self.orbitals}
        self.assertEqual(len(self.orbitals), 8)
        self.assertEqual(energies[1], -180.12345)
        self.assertEqual(energies[5], -0.5)
        self.assertEqual(energies[6], 0.1)
        self.assertEqual([o["type"] for o in self.orbitals].count("occupied"), 6)

    def test_cli_frontier_orbitals(self):
        homo, lumo = CLI._frontier(self.orbitals)
        self.assertEqual((homo, lumo), (-0.5, 0.1))


class ConvergedMeansTheLastOptimization(unittest.TestCase):
    def test_finished_jobs_are_converged(self):
        for name in ("benzene_opt_freq.out", "ethane_scan.out", "water_raman.out"):
            with self.subTest(name):
                self.assertTrue(_parse_text(_text(name))["converged"])

    def test_a_later_scan_point_still_running_is_not_converged(self):
        text = _text("ethane_scan.out")
        done = [m.start() for m in re.finditer("Optimization completed", text)]
        step = text.rindex("Step number", 0, done[3])
        self.assertTrue(_parse_text(text[: done[2] + 60])["converged"])
        self.assertFalse(_parse_text(text[: text.index("\n", step) + 1])["converged"])

    def test_a_later_optimization_that_stops_is_not_converged(self):
        good, bad = _text("benzene_opt_freq.out"), _text("tetratriacontane_opt.out")
        self.assertFalse(_parse_text(good + bad)["converged"])


if __name__ == "__main__":
    unittest.main()
