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
        cls.data = _parse_text(_text("basic/methyl_radical_nbo.out"))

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
        text = _text("basic/ethane_scan.out").replace("Scan    ", "estimate")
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
        states = {s["state"]: s for s in _parse_text(_text("basic/h2co_tddft.out"))["tddft"]}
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
        for name in ("basic/benzene_opt_freq.out", "basic/ethane_scan.out", "basic/water_raman.out"):
            with self.subTest(name):
                self.assertTrue(_parse_text(_text(name))["converged"])

    def test_a_later_scan_point_still_running_is_not_converged(self):
        text = _text("basic/ethane_scan.out")
        done = [m.start() for m in re.finditer("Optimization completed", text)]
        step = text.rindex("Step number", 0, done[3])
        self.assertTrue(_parse_text(text[: done[2] + 60])["converged"])
        self.assertFalse(_parse_text(text[: text.index("\n", step) + 1])["converged"])

    def test_a_later_optimization_that_stops_is_not_converged(self):
        good, bad = _text("basic/benzene_opt_freq.out"), _text("basic/tetratriacontane_opt.out")
        self.assertFalse(_parse_text(good + bad)["converged"])


class EnergiesAreTheMethodsOwn(unittest.TestCase):
    """MP2, double hybrids and TD-DFT print their total after the SCF energy."""

    def _steps(self, extra):
        count = iter(range(1, 100))
        text = re.sub(
            r" SCF Done:.*",
            lambda m: m.group(0) + "\n" + extra % next(count),
            _text("basic/water_fk_opt.out"),
        )
        return [s["energy"] for s in _parse_text(text)["scan_steps"]]

    def test_optimization_steps(self):
        for extra, first in (
            (" E2 =  -0.1861463440D+00 EUMP2 =  -0.7619662791%04dD+02", -76.1966279100),
            (" E2(B2PLYP) = -0.5D-01 E(B2PLYP) =  -0.7633%06dD+02", -76.3300010),
            (" Total Energy, E(TD-HF/TD-DFT) =  -75.7%05d0000", -75.700001),
        ):
            with self.subTest(extra):
                self.assertAlmostEqual(self._steps(extra)[0], first, places=5)

    def test_an_mp2_reaction_path_has_no_false_well(self):
        def mp2(match):
            energy = float(match.group(1)) - 0.28
            return f"{match.group(0)}\n E2 = -0.28D+00 EUMP2 =  {energy / 100:.14f}D+02"

        text = _text("basic/hcn_irc.out")
        plain = _parse_text(text)["scan_steps"]
        text = re.sub(r" SCF Done:\s+E\(\S+\)\s*=\s*(-\d+\.\d+).*", mp2, text)
        text = text.replace("Chk =    -92.7919534", "Chk =    -93.0719534")
        for a, b in zip(plain, _parse_text(text)["scan_steps"]):
            self.assertAlmostEqual(a["energy"] - 0.28, b["energy"], places=6)

    def test_an_energy_with_an_exponent(self):
        text = re.sub(
            r"E\(RHF\) = +-?\d+\.\d+", "E(RPM6) = -0.865377E-01", _text("basic/water_fk_opt.out")
        )
        data = _parse_text(text)
        self.assertAlmostEqual(data["scf_energy"], -0.0865377)
        self.assertAlmostEqual(data["scan_steps"][0]["energy"], -0.0865377)


class UnfinishedStepsOfPostScfJobs(unittest.TestCase):
    """A running step prints its SCF energy long before that of the method."""

    NAMES = (
        "h2co_ccsd_opt.out",
        "h2co_b2plyp_opt.out",
        "h2co_td_opt.out",
        "water_mp2_optfreq.out",
        "water_mp4sdq_opt.out",
    )

    def _energies(self, lines):
        steps = _parse_text("\n".join(lines))["scan_steps"]
        return [s["energy"] for s in steps]

    def _cuts(self, name, pattern):
        """(all steps, the lines up to and with the second match of *pattern*)."""
        lines = _text(f"job_outputs/{name}").splitlines()
        found = [i for i, line in enumerate(lines) if re.search(pattern, line)]
        return self._energies(lines), lines[: found[1] + 1]

    def test_an_optimization_step_waits_for_its_forces(self):
        for name in self.NAMES:
            with self.subTest(name):
                complete, running = self._cuts(name, "SCF Done:")
                self.assertEqual(self._energies(running), complete[:1])

    def test_a_step_with_forces_is_shown(self):
        complete, running = self._cuts("h2co_ccsd_opt.out", "Internal +Forces:")
        self.assertEqual(self._energies(running), complete[:2])

    def test_an_scf_optimization_shows_its_running_step(self):
        complete, running = self._cuts("methanol_frozen_freq.out", "SCF Done:")
        self.assertEqual(self._energies(running), complete[:2])

    def test_a_rigid_scan_point_waits_for_its_method(self):
        complete, running = self._cuts("water_mp2_rigidscan.out", "SCF Done:")
        self.assertEqual(self._energies(running), complete[:1])


class ScansOverThreeCoordinates(unittest.TestCase):
    """H2O2: a relaxed scan of redundant coordinates, a rigid one of a Z-matrix."""

    def _points(self, name):
        steps = _parse_text(_text(f"job_outputs/{name}"))["scan_steps"]
        last = {s["scan_step_id"]: s for s in steps}
        return steps, [
            tuple(last[n][k] for k in ("scan_coord", "scan_coord2", "scan_coord3"))
            for n in sorted(last)
        ]

    def test_relaxed(self):
        steps, points = self._points("h2o2_scan3d.out")
        self.assertEqual(steps[0]["scan_labels"], ("R(1,2)", "A(2,1,3)", "D(3,1,2,4)"))
        self.assertEqual(len(set(points)), 12)
        self.assertEqual(points[3], (1.45, 105.14554, 114.94391))
        self.assertEqual(points[4], (1.45, 105.14554, 134.94391))

    def test_rigid(self):
        steps, points = self._points("h2o2_zmat_scan3d.out")
        self.assertEqual(steps[0]["scan_labels"], ("R", "A", "D"))
        want = [
            (r, a, d) for d in (100, 120, 140) for a in (98, 103) for r in (1.4, 1.45)
        ]
        self.assertEqual(points, want)

    def test_the_coordinates_are_those_of_the_structures(self):
        for name in ("h2o2_scan3d.out", "h2o2_zmat_scan3d.out"):
            for step in self._points(name)[0]:
                a, b = step["coords"][:2]
                distance = sum((p - q) ** 2 for p, q in zip(a, b)) ** 0.5
                self.assertAlmostEqual(distance, step["scan_coord"], places=4)


class AnOniomReactionPath(unittest.TestCase):
    def test_its_energies_are_the_extrapolated_ones(self):
        text = _text("job_outputs/acetaldehyde_oniom_irc.out")
        steps = _parse_text(text)["scan_steps"]
        table = text[text.index("Summary of reaction path following") :]
        rows = re.findall(r"(?m)^ +\d+ +(-?\d\.\d{5}) +(-?\d\.\d{5})$", table)
        self.assertEqual(len(rows), 9)
        top = max(s["energy"] for s in steps)
        self.assertAlmostEqual(top, -113.081190565939, places=9)
        for step, (energy, coordinate) in zip(steps, rows):
            self.assertAlmostEqual(step["energy"] - top, float(energy), places=4)
            self.assertAlmostEqual(step["scan_coord"], float(coordinate), places=5)


class IntensitiesTooWideForTheirField(unittest.TestCase):
    def test_they_are_unknown_not_zero(self):
        text, n = re.subn(
            r"(?m)^( Raman Activ --\s+)\S+", r"\g<1>************", _text("basic/water_raman.out")
        )
        self.assertTrue(n)
        modes = _parse_text(text)["frequencies"]
        self.assertIsNone(modes[0]["raman"])
        self.assertIsInstance(modes[1]["raman"], float)


class GradientsBelongToTheirGeometry(unittest.TestCase):
    def test_forces_of_an_earlier_geometry_are_left_out(self):
        text = _text("basic/water_raman.out")
        moved = _parse_text(text)
        self.assertTrue(moved["gradients"])
        i = text.rindex("Standard orientation:")
        table = text[text.rindex("\n", 0, i) : text.index("Rotational", i)]
        rows = re.sub(r"(?m)^(\s+3\s+1\s+0\s+\S+\s+)\S+", r"\g<1>3.000000", table)
        self.assertNotEqual(rows, table)
        self.assertEqual(_parse_text(text + rows)["gradients"], [])

    def test_a_large_molecule_read_from_the_checkpoint(self):
        text = _text("basic/heptadecane_force.out")
        lines = text.split("\n")
        i = next(k for k, l in enumerate(lines) if "Symbolic Z-matrix" in l)
        j, rows = i + 2, []
        while lines[j].strip():
            sym, *xyz = lines[j].split()
            rows.append(f" {sym},0,{','.join(xyz)}")
            j += 1
        chk = [' Structure from the checkpoint file:  "mol.chk"', lines[i + 1]]
        chk += [" Redundant internal coordinates found in file.  (old form)."]
        chk += rows + [" Recover connectivity data from disk."]
        altered = "\n".join(lines[:i] + chk + lines[j:])
        for a, b in zip(
            _parse_text(text)["gradients"], _parse_text(altered)["gradients"]
        ):
            for x, y in zip(a["vector"], b["vector"]):
                self.assertAlmostEqual(x, y, places=7)


class SeveralJobsInOneFile(unittest.TestCase):
    def test_a_second_scan_goes_on_numbering(self):
        text = _text("basic/ethane_scan.out")
        one = _parse_text(text)["scan_steps"]
        two = _parse_text(text + text)["scan_steps"]
        ids = {s["scan_step_id"] for s in one}
        self.assertEqual({s["scan_step_id"] for s in two}, set(range(1, 2 * len(ids) + 1)))
        self.assertEqual(
            [s["scan_coord"] for s in two], [s["scan_coord"] for s in one] * 2
        )

    def test_an_optimization_after_a_scan_is_not_a_scan_point(self):
        scan = _text("basic/ethane_scan.out")
        data = _parse_text(scan + _text("basic/water_fk_opt.out"))
        self.assertEqual(
            len(CLI.trajectory_steps(data)),
            len(CLI.trajectory_steps(_parse_text(scan))),
        )

    def test_each_esp_scheme_keeps_its_name(self):
        chelpg, mk = _text("basic/water_chelpg.out"), _text("basic/water_mk.out")
        both = _parse_text(chelpg + mk)["charges"]
        self.assertEqual(both["CHELPG"], _parse_text(chelpg)["charges"]["CHELPG"])
        self.assertEqual(
            both["Merz-Kollman"], _parse_text(mk)["charges"]["Merz-Kollman"]
        )


if __name__ == "__main__":
    unittest.main()
