"""Energies, reaction paths and orbital energies, each against Gaussian's own numbers.

The outputs in sample_outputs/result_tables named here were run with Gaussian 16 C.02.
"""

import os
import re
import shutil
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

try:
    import numpy as np
except ImportError:  # the pytest-only CI job has no numpy
    np = None

FOLDER = os.path.join(HERE, "sample_outputs", "result_tables")
JOBS = os.path.join(HERE, "sample_outputs", "job_outputs")
CLI = gui_harness.load_isolated("cli")
_DATA = {}


def _path(name):
    return os.path.join(FOLDER, name)


def _text(name):
    with open(_path(name), encoding="utf-8") as handle:
        return handle.read()


def _data(name):
    if name not in _DATA:
        _DATA[name] = CLI.parse_file(_path(name))
    return _DATA[name]


def _parse_text(text):
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "job.out")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)
        return CLI.parse_file(path)


def _checkpoint_alone(path):
    """A checkpoint read without the log of the same name beside it."""
    with tempfile.TemporaryDirectory() as folder:
        return CLI.parse_file(shutil.copy(path, folder))


def _numbers(pattern, text):
    return [float(v.replace("D", "E")) for v in re.findall(pattern, text)]


class TestExcitedStateOptimization(unittest.TestCase):
    def test_each_step_has_the_energy_of_the_optimized_state(self):
        printed = _numbers(r"E\(CIS/TDA\) = +(-\d+\.\d+)", _text("tda_opt.out"))
        steps = _data("tda_opt.out")["scan_steps"]
        self.assertEqual(len(printed), 6)
        self.assertEqual([s["energy"] for s in steps], printed)
        self.assertEqual(steps[-1]["energy"], -114.361333211)


class TestTwoIrcJobs(unittest.TestCase):
    """Forward and reverse half in one file: one path, with one transition state."""

    def test_the_points_are_numbered_once_along_the_path(self):
        steps = _data("irc_pair.out")["scan_steps"]
        self.assertEqual([s["scan_step_id"] for s in steps], list(range(1, 14)))
        coordinates = [s["scan_coord"] for s in steps]
        self.assertEqual(coordinates, sorted(coordinates))
        self.assertEqual(coordinates.count(0.0), 1)
        ts = steps[coordinates.index(0.0)]
        self.assertAlmostEqual(ts["energy"], -92.7921784676, places=7)
        self.assertEqual(max(s["energy"] for s in steps), ts["energy"])

    def test_no_point_is_lost(self):
        # The points of both jobs, as each prints them in its own summary.
        text = _text("irc_pair.out")
        self.assertEqual(text.count("Summary of reaction path following"), 2)
        steps = _data("irc_pair.out")["scan_steps"]
        self.assertAlmostEqual(steps[0]["energy"], -92.8041246966, places=7)
        self.assertAlmostEqual(steps[-1]["energy"], -92.8013551579, places=7)

    @unittest.skipIf(np is None, "numpy is not installed")
    def test_neighbouring_points_are_near_each_other(self):
        points = [np.array(s["coords"]) for s in _data("irc_pair.out")["scan_steps"]]
        for a, b in zip(points, points[1:]):
            self.assertLess(np.abs(a - b).max(), 0.06)

    def test_two_transition_states_in_one_file(self):
        text = _text("irc_pair.out")
        other = text.replace("-92.", "-95.")
        steps = _parse_text(text + other)["scan_steps"]
        self.assertEqual([s["scan_step_id"] for s in steps], list(range(1, 27)))
        for half in (steps[:13], steps[13:]):
            coordinates = [s["scan_coord"] for s in half]
            self.assertEqual(coordinates, sorted(coordinates))
            self.assertEqual(coordinates.count(0.0), 1)

    def test_a_single_direction_keeps_its_points(self):
        text = _text("irc_pair.out")
        cut = text.index("Normal termination") + 60
        steps = _parse_text(text[:cut])["scan_steps"]
        self.assertEqual([s["scan_step_id"] for s in steps], list(range(1, 8)))


class TestRigidScanWithASecondScf(unittest.TestCase):
    def test_the_converged_energy_is_shown(self):
        text = _text("scan_xqc.out")
        failed = _numbers(r"SCF Done: .*= +(-\d+\.\d+) +A\.U\.", text)
        converged = _numbers(r"SCF Done: .*= +(-\d+\.\d+) +a\.u\.", text)
        steps = _data("scan_xqc.out")["scan_steps"]
        self.assertEqual([s["energy"] for s in steps], converged)
        self.assertGreater(failed[-1] - converged[-1], 1e-3)


class TestOrbitalEnergies(unittest.TestCase):
    def test_an_energy_printed_as_asterisks(self):
        data = _data("hi_ae.out")
        first = data["orbital_energies"][0]
        self.assertEqual((first["energy"], first["energy_ev"]), (None, None))
        self.assertEqual(data["orbital_energies"][1]["energy"], -180.07810)
        self.assertIsNone(data["mo_coeffs"]["0_restricted"]["energy"])
        self.assertEqual(CLI._frontier(data["orbital_energies"]), (-0.38119, 0.11665))
        curve = gui_harness.load_isolated("curve_analysis")
        levels = curve.orbital_levels(data["orbital_energies"])["restricted"]
        self.assertEqual(len(levels), len(data["orbital_energies"]) - 1)

    def test_pop_regular_lists_every_level(self):
        text = _text("pop_regular.out")
        listed = sum(
            len(line.split("--", 1)[1].split())
            for line in text.splitlines()
            if re.match(r"\s+Alpha +(occ|virt)\. eigenvalues --", line)
        )
        self.assertEqual(listed, 19)
        self.assertEqual(len(_data("pop_regular.out")["orbital_energies"]), listed)

    def test_casscf_after_hartree_fock_is_recognised(self):
        data = _data("hf_casscf.out")
        self.assertIs(data["multiconfigurational"], True)
        self.assertEqual({o["energy"] for o in data["orbital_energies"]}, {None})
        self.assertEqual({o["energy"] for o in data["mo_coeffs"].values()}, {None})
        self.assertEqual(CLI._frontier(data["orbital_energies"]), (None, None))

    def test_casscf_orbitals_printed_again_by_a_later_job(self):
        # A job with Guess=(Read,Only) prints the same zeros, checked with Gaussian.
        text = _text("hf_casscf.out")
        start = text.index("CASSCF(4,3)")
        later = text[start:].replace(
            "CASSCF(4,3)/6-31G(d) Guess=Read ", "Guess=(Read,Only) "
        )
        self.assertNotEqual(later, text[start:])
        self.assertIs(_parse_text(text[:start] + later)["multiconfigurational"], True)

    def test_a_casscf_checkpoint_beside_a_log_without_orbitals(self):
        with tempfile.TemporaryDirectory() as folder:
            shutil.copy(os.path.join(JOBS, "ch2_casscf_opt.fchk"), folder)
            with open(os.path.join(JOBS, "ch2_casscf_opt.out"), encoding="utf-8") as fh:
                text = fh.read()
            text = text.replace("CASSCF", "HF")  # only the checkpoint names it now
            path = os.path.join(folder, "ch2_casscf_opt.out")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(text)
            self.assertIs(CLI.parse_file(path)["multiconfigurational"], True)

    def test_no_density_of_states_without_energies(self):
        gui = gui_harness.load_isolated("gui")
        for name, opened in (("hf_casscf.out", False), ("pop_regular.out", True)):
            window = MagicMock()
            window.parser.data = _data(name)
            with (
                patch.object(gui, "QMessageBox") as box,
                patch.object(gui, "DosDialog"),
            ):
                gui.GaussianResultAnalyzerDialog.show_dos(window)
            with self.subTest(output=name):
                self.assertEqual(window._replace_dialog.called, opened)
                self.assertEqual(box.information.called, not opened)

    def test_the_hartree_fock_job_before_it_is_not(self):
        text = _text("hf_casscf.out")
        first = _parse_text(text[: text.index("Normal termination") + 60])
        self.assertIs(first["multiconfigurational"], False)
        self.assertNotIn(None, [o["energy"] for o in first["orbital_energies"]])


class TestNaturalOrbitals(unittest.TestCase):
    """Guess=(Save,Only,NaturalOrbitals) stores occupations as orbital energies."""

    def test_closed_shell(self):
        data = _data("natural_mp2.fchk")
        orbitals = data["orbital_energies"]
        self.assertEqual({o["energy"] for o in orbitals}, {None})
        self.assertAlmostEqual(sum(o["occ"] for o in orbitals), 16.0, places=5)
        self.assertAlmostEqual(orbitals[8]["occ"], 0.05338, places=5)
        self.assertEqual(
            [o["occ"] for o in data["mo_coeffs"].values()],
            [o["occ"] for o in orbitals],
        )

    def test_unrestricted_orbitals_are_counted_once(self):
        data = _data("natural_uhf.fchk")
        orbitals = data["orbital_energies"]
        self.assertEqual({o["spin"] for o in orbitals}, {"restricted"})
        self.assertAlmostEqual(sum(o["occ"] for o in orbitals), 9.0, places=5)
        self.assertAlmostEqual(orbitals[4]["occ"], 1.0, places=6)
        self.assertEqual(len(data["mo_coeffs"]), 19)

    def test_occupations_below_zero_are_kept(self):
        """Relaxed MP2 and CI densities have them, and they add up only with them."""
        parser = load_standalone_parser("natural_orbitals").GaussianParser()
        values = [2.0, 1.99, 0.02, -0.01]
        rows = [("alpha", i, v, 2.0 * (i < 2)) for i, v in enumerate(values)]
        parser.data["mo_coeffs"] = {
            str(i): {"id": i, "spin": "alpha", "energy": v, "occ": 0.0}
            for i, v in enumerate(values)
        }
        found = parser._natural_occupations(rows)
        self.assertEqual([occ for *_rest, occ in found], values)
        self.assertEqual([o["occ"] for o in parser.data["mo_coeffs"].values()], values)

    @unittest.skipIf(np is None, "numpy is not installed")
    def test_their_density_holds_every_electron(self):
        density = gui_harness.load_isolated("density")
        for name, electrons in (("natural_mp2.fchk", 16), ("natural_uhf.fchk", 9)):
            data = _data(name)
            _rows, weights = density.occupied_orbitals(
                data["mo_coeffs"], data["orbital_energies"]
            )
            with self.subTest(checkpoint=name):
                self.assertAlmostEqual(sum(weights), electrons, places=5)

    def test_ordinary_energies_are_left_alone(self):
        for name in sorted(os.listdir(JOBS)):
            if not name.endswith(".fchk") or "casscf" in name:
                continue
            try:
                data = _checkpoint_alone(os.path.join(JOBS, name))
            except ValueError:  # a job that failed before it had a structure
                continue
            with self.subTest(checkpoint=name):
                self.assertNotIn(
                    None, [o["energy"] for o in data.get("orbital_energies") or []]
                )


class TestTransitionOrbitals(unittest.TestCase):
    """Pop=(NTO,SaveNTO) stores weights where the energies belong."""

    def test_the_checkpoint_shows_weights(self):
        for name, spin, homo, weight in (
            ("nto_rhf.fchk", "restricted", 7, 1.00136),
            ("nto_uhf.fchk", "alpha", 4, 0.00177),
            ("nto_uhf.fchk", "beta", 3, 2.00077),
        ):
            rows = [o for o in _data(name)["orbital_energies"] if o["spin"] == spin]
            with self.subTest(checkpoint=name, spin=spin):
                self.assertEqual({o["energy"] for o in rows}, {None})
                self.assertAlmostEqual(rows[homo]["nto_weight"], weight, places=5)
                self.assertAlmostEqual(rows[homo + 1]["nto_weight"], weight, places=5)
                self.assertEqual(
                    (rows[homo]["occ"] > 0, rows[homo + 1]["occ"]), (True, 0)
                )

    def test_a_checkpoint_alone_is_shown_as_written(self):
        # Nothing in the file says what the values are.
        data = _checkpoint_alone(_path("nto_rhf.fchk"))
        self.assertAlmostEqual(data["orbital_energies"][7]["energy"], 1.00136, places=5)
        self.assertNotIn("nto_weight", data["orbital_energies"][7])

    def test_weights_need_the_keyword_in_the_route(self):
        text = _text("nto_rhf.out")
        self.assertIn("SaveNTO", text)
        with tempfile.TemporaryDirectory() as folder:
            shutil.copy(_path("nto_rhf.fchk"), folder)
            path = os.path.join(folder, "nto_rhf.out")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(text.replace("SaveNTO", "Regular"))
            data = CLI.parse_file(os.path.join(folder, "nto_rhf.fchk"))
        self.assertNotIn("nto_weight", data["orbital_energies"][0])

    def test_the_second_job_alone_prints_weights(self):
        text = _text("nto_rhf.out")
        data = _parse_text(text[text.index("Normal termination") :])
        self.assertEqual({o["energy"] for o in data["orbital_energies"]}, {None})
        self.assertEqual(data["orbital_energies"][7]["nto_weight"], 1.00136)

    def test_the_output_beside_it_keeps_its_own_orbitals(self):
        for name, energy, transition in (
            ("nto_rhf.out", -0.26801, "8 -> 9 "),
            ("nto_uhf.out", -0.31344, "4B -> 5B "),
        ):
            data = _data(name)
            with self.subTest(output=name):
                self.assertTrue(
                    data["tddft"][0]["transitions"][0].startswith(transition)
                )
                self.assertIn(energy, [o["energy"] for o in data["orbital_energies"]])
                self.assertFalse(
                    any("nto_weight" in o for o in data["orbital_energies"])
                )
                self.assertIn("separate entry", data["fchk_note"])
                self.assertFalse(data.get("fchk_path"))

    def test_opening_the_checkpoint_shows_them_beside_the_output(self):
        data = _data("nto_rhf.fchk")
        self.assertIn("nto_weight", data["orbital_energies"][0])
        self.assertEqual(
            data["fchk_note"],
            "Natural Transition Orbitals (State 1) from nto_rhf.fchk.",
        )
        self.assertTrue(data["jobs"])  # the output was read too
        self.assertEqual([s["transitions"] for s in data["tddft"]], [[]] * 3)

    def test_the_state_is_the_one_asked_for(self):
        state = gui_harness.load_isolated("parser_electronic")._transition_state
        for route, expected in (
            ("#p Density=(Check,Transition=3) Pop=(NTO,SaveNTO)", "3"),
            ("#p density=transition=2 pop=(savento)", "2"),
            ("#p Density=(Check,Transition=(3,1)) Pop=SaveNTO", "3-1"),
            ("#p Density=(Check,Transition=(2,0)) Pop=SaveNTO", "2"),
            ("#p Density=Transition=1 Pop=SaveNTO\n#p TD Density=Transition=4", "1"),
            ("#p Pop=SaveNTO", ""),
        ):
            with self.subTest(route):
                self.assertEqual(state(route), expected)

    def test_a_job_of_its_own_for_another_state(self):
        for name in ("nto_state3.out", "nto_state3.fchk"):
            with self.subTest(name):
                data = _data(name)
                self.assertEqual(data["nto_state"], "3")
                weights = [o["nto_weight"] for o in data["orbital_energies"]]
                self.assertAlmostEqual(weights[7], 1.00125, places=5)
                self.assertAlmostEqual(weights[7], weights[8], places=7)

    def test_both_sets_can_be_chosen(self):
        loading = gui_harness.load_isolated("loading")
        for name in ("nto_rhf.out", "nto_rhf.fchk"):
            parser = loading.GaussianParser()
            loading.parse_into(parser, _path(name), _text(name))
            label, other = parser.views[-1]
            with self.subTest(opened=name):
                self.assertEqual(
                    label, "Natural Transition Orbitals (State 1) (nto_rhf.fchk)"
                )
                self.assertIs(other, parser.checkpoint_view)
                self.assertIn("nto_weight", other["orbital_energies"][0])
                self.assertEqual(parser.data is other, name.endswith(".fchk"))
                self.assertIs(parser.views[parser.default_view()][1], parser.data)
                self.assertTrue(parser.views[0][1]["tddft"][0]["transitions"])
                self.assertEqual(
                    [o["energy"] for o in parser.views[0][1]["orbital_energies"]][7],
                    -0.26801,
                )

    def test_each_has_its_own_folder_of_cubes(self):
        loading = gui_harness.load_isolated("loading")
        utils = gui_harness.load_isolated("utils")
        for name, wanted in (
            ("nto_rhf.out", "nto_rhf.out_cubes"),
            ("nto_rhf.fchk", "nto_rhf_cubes"),
        ):
            parser = loading.GaussianParser()
            loading.parse_into(parser, _path(name), _text(name))
            folder = utils.cube_folder(_path(name), parser)
            with self.subTest(file=name):
                self.assertEqual(os.path.basename(folder), wanted)

    @unittest.skipIf(np is None, "numpy is not installed")
    def test_their_density_is_that_of_the_molecular_orbitals(self):
        # The occupied transition orbitals only mix the occupied molecular orbitals.
        density = gui_harness.load_isolated("density")
        for name in ("nto_rhf", "nto_uhf"):
            matrices = []
            for data in (
                _data(name + ".out"),
                _data(name + ".fchk"),
            ):
                rows, weights = density.occupied_orbitals(
                    data["mo_coeffs"], data["orbital_energies"]
                )
                rows = np.asarray(rows)
                matrices.append((rows.T * np.asarray(weights)) @ rows)
            with self.subTest(job=name):
                self.assertLess(np.abs(matrices[0] - matrices[1]).max(), 2e-4)

    def test_the_orbital_window_names_the_pairs(self):
        module = gui_harness.load_isolated("mo_analysis")
        with tempfile.TemporaryDirectory() as folder:
            with patch.object(module, "__file__", os.path.join(folder, "mo.py")):
                host = MagicMock()
                host.parser.filename = os.path.join(folder, "job.fchk")
                data = _data("nto_rhf.fchk")
                window = module.MODialog(host, data["mo_coeffs"], result_dir=folder)
        items = [
            window.tree.topLevelItem(i) for i in range(window.tree.topLevelItemCount())
        ]
        rows = {i.text(0): [i.text(c) for c in range(1, 5)] for i in items}
        self.assertEqual(rows["8"], ["Hole 1", "2.00", "1.0014", "-"])
        self.assertEqual(rows["9"], ["Electron 1", "0.00", "1.0014", "-"])
        self.assertEqual(rows["7"][0], "Hole 2")
        self.assertEqual(rows["10"][0], "Electron 2")


class TestLastGeometry(unittest.TestCase):
    """A job that stops after printing a new structure has no energy for it."""

    def _cut(self):
        text = _text("two_opt.out")
        text = text[: text.index("Normal termination")]
        last = text.rindex("SCF Done")
        cut = text.rindex("Standard orientation", 0, last)
        # up to the end of the last structure, without the energy that follows
        return text[: text.index("Rotational constants", cut)]

    def test_the_structure_shown_is_the_one_of_the_energy(self):
        text = self._cut()
        energies = _numbers(r"SCF Done: .*= +(-\d+\.\d+)", text)
        data = _parse_text(text)
        self.assertEqual(data["scf_energy"], energies[-1])
        tables = re.findall(
            r"Standard orientation:.*?\n(?:.*\n){4}((?: +\d+ .*\n)+)", text
        )
        self.assertGreater(len(tables), 1)
        shown = [[float(v) for v in row.split()[3:]] for row in tables[-2].splitlines()]
        last = [[float(v) for v in row.split()[3:]] for row in tables[-1].splitlines()]
        self.assertNotEqual(shown, last)
        self.assertEqual(data["coords"], shown)

    def test_the_layers_of_an_oniom_job_do_not_count(self):
        with open(os.path.join(JOBS, "ethanol_oniom_opt.out"), encoding="utf-8") as fh:
            text = fh.read()
        total = [m.end() for m in re.finditer(r"ONIOM: extrapolated energy.*", text)]
        # just after the first layer's SCF of the fourth structure
        cut = text.index("\n", text.index("SCF Done", total[2]))
        between = _parse_text(text[: total[2] + 1])
        running = _parse_text(text[: cut + 1])
        self.assertEqual(running["scf_energy"], between["scf_energy"])
        self.assertEqual(running["coords"], between["coords"])

    def test_a_finished_job_shows_its_last_structure(self):
        text = _text("two_opt.out")
        last = text[text.rindex("Standard orientation") :].splitlines()[5:8]
        self.assertEqual(
            _data("two_opt.out")["coords"],
            [[float(v) for v in row.split()[3:]] for row in last],
        )


class TestTwoOptimizations(unittest.TestCase):
    def test_all_steps_are_listed(self):
        steps = _data("two_opt.out")["scan_steps"]
        self.assertEqual({s["type"] for s in steps}, {"opt_cycle"})
        traj = gui_harness.load_isolated("traj_analysis")
        points = traj.TrajectoryResultDialog.compute_scan_points(None, steps)
        self.assertEqual(points, steps)


class TestIntensitiesOfACheckpoint(unittest.TestCase):
    def test_no_raman_column_without_a_raman_calculation(self):
        samples = os.path.join(HERE, "sample_outputs", "basic")
        ir = _checkpoint_alone(os.path.join(JOBS, "water_mp2_optfreq.fchk"))
        self.assertNotIn("raman", ir["frequencies"][0])
        raman = _checkpoint_alone(os.path.join(samples, "water_fk_raman.fchk"))
        self.assertGreater(raman["frequencies"][-1]["raman"], 1.0)
        module = gui_harness.load_isolated("freq_analysis")
        window = types.SimpleNamespace(current_freq_set_idx=-1, frequency_sets=[])
        text = module.FrequencyDialog._intensity_text
        self.assertEqual(text(window, ir["frequencies"][0], "raman"), "-")
        self.assertEqual(text(window, {"raman": None}, "raman"), "N/A")
        self.assertEqual(text(window, {"raman": 0.0}, "raman"), "0.00")


class TestCouplingPartners(unittest.TestCase):
    @unittest.skipIf(np is None, "numpy is not installed")
    def test_fluorine_splits_a_proton_and_carbon_does_not(self):
        nmr = gui_harness.load_isolated("nmr_analysis")
        data = [
            {"atom_idx": i, "atom_sym": s, "shielding": 30.0 - i}
            for i, s in enumerate(["H", "F", "C", "H"])
        ]
        couplings = [
            {"atom_idx1": 0, "atom_idx2": 1, "coupling": 47.0},
            {"atom_idx1": 0, "atom_idx2": 2, "coupling": 150.0},
            {"atom_idx1": 0, "atom_idx2": 3, "coupling": -11.0},
        ]
        with tempfile.TemporaryDirectory() as folder:
            host = MagicMock()
            host.file_path = os.path.join(folder, "job.out")
            dialog = nmr.NMRDialog(host, data, couplings=couplings, file_path=None)
            dialog.settings_file = os.path.join(folder, "settings.json")
            dialog.merged_peaks = []
            dialog.current_nucleus = "H"
            dialog.displayed_data = [data[0], data[3]]
            dialog.chk_real_spectrum.setChecked(True)
            dialog._get_current_peaks = lambda: [(1.0, 1.0, False, [0])]
            module = sys.modules[type(dialog).plot_real_spectrum.__module__]
            with (
                patch.object(
                    dialog, "_run_coupling_simulation", return_value=None
                ) as run,
            ):
                dialog.plot_real_spectrum(MagicMock())
        ((_frequency, _intensity, found),) = run.call_args.args[0]
        self.assertEqual(sorted(found), [(11.0, 1), (47.0, 1)])


class TestFiles(unittest.TestCase):
    def test_utf_16_written_by_powershell(self):
        package = gui_harness.load_isolated("__init__")
        head = _text("pop_regular.out")[:6000]
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "job.out")
            for encoding in ("utf-8", "utf-16", "utf-8-sig"):
                with open(path, "w", encoding=encoding) as handle:
                    handle.write(head)
                with self.subTest(encoding=encoding):
                    self.assertTrue(package.is_gaussian_output(path))
            with open(path, "w", encoding="utf-16") as handle:
                handle.write("nothing of the kind")
            self.assertFalse(package.is_gaussian_output(path))

    def test_a_log_and_an_out_of_one_name_get_a_cube_folder_each(self):
        utils = gui_harness.load_isolated("utils")
        with tempfile.TemporaryDirectory() as folder:
            log, out = (os.path.join(folder, n) for n in ("job.log", "job.out"))
            for path, wanted in ((log, "job_cubes"), (out, "job.out_cubes")):
                with open(path, "w", encoding="utf-8"):
                    pass
                self.assertEqual(os.path.basename(utils.cube_folder(path)), wanted)
            self.assertEqual(os.path.basename(utils.cube_folder(log)), "job.log_cubes")


class TestWindows(unittest.TestCase):
    def test_a_search_that_did_not_converge_is_not_called_optimized(self):
        module = gui_harness.load_isolated("force_analysis")
        for converged in (True, False):
            window = MagicMock()
            window.traj_steps = []
            window.parser.data = {"converged": converged}
            window.btn_visualize.isChecked.return_value = False
            module.ForceViewerDialog.on_trajectory_change(window, 0)
            text = window.traj_info.setText.call_args.args[0]
            self.assertEqual("optimized" in text, converged)

    def test_charges_drawn_follow_the_method(self):
        module = gui_harness.load_isolated("charge_analysis")
        host = MagicMock()
        host.parser.data = {"coords": [[0.0, 0.0, 0.0]] * 2}
        rows = [{"atom_idx": i, "atom_sym": "H", "charge": 0.1} for i in range(2)]
        with tempfile.TemporaryDirectory() as folder:
            saved = module.__file__
            module.__file__ = os.path.join(folder, "charge_analysis.py")
            self.addCleanup(setattr, module, "__file__", saved)
            dialog = module.ChargeDialog(host, {"Mulliken": rows, "ESP": rows})
            with patch.object(dialog, "apply_colors") as colours:
                dialog._charge_scalar_bar = None
                dialog.on_type_change("ESP")
                colours.assert_not_called()
                dialog._charge_scalar_bar = object()
                dialog.on_type_change("Mulliken")
                colours.assert_called_once()


if __name__ == "__main__":
    unittest.main()
