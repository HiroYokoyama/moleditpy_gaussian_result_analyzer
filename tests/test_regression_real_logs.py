"""Regression tests for the wrong results fixed in 1.8.2, checked against real logs."""

import csv
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

try:
    import numpy as np
except ImportError:  # the pytest-only CI job has no numpy
    np = None

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

_SAMPLES = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "basic"
)
_P = load_standalone_parser("gaussian_parser_bugfix_182")
G = gui_harness.load_isolated("gui")
N = gui_harness.load_isolated("nmr_analysis")
C = gui_harness.load_isolated("charge_analysis")
B = gui_harness.load_isolated("bond_analysis")
CLI = gui_harness.load_isolated("cli")


def _text(name):
    with open(os.path.join(_SAMPLES, name), encoding="utf-8") as handle:
        return handle.read()


def _parse(name):
    parser = _P.GaussianParser()
    parser.load_from_memory(_text(name), name)
    return parser.data


class FrequencyModesUseTheirOwnGeometry(unittest.TestCase):
    """hcn_irc.out: Opt Freq, then an IRC; the modes belong to the Freq step."""

    @classmethod
    def setUpClass(cls):
        cls.data = _parse("hcn_irc.out")

    def test_the_modes_carry_the_freq_steps_standard_orientation(self):
        # Standard orientation printed just before "Harmonic frequencies".
        self.assertEqual(
            self.data["freq_coords"],
            [
                [0.080532, 0.602479, 0.0],
                [0.080532, -0.566695, 0.0],
                [-1.046912, 0.351989, 0.0],
            ],
        )

    def test_the_final_structure_is_still_the_last_irc_point(self):
        self.assertEqual(self.data["coords"][0], [-0.634059, 0.015772, 0.0])

    def test_a_plain_frequency_job_pairs_modes_with_its_structure(self):
        data = _parse("benzene_opt_freq.out")
        self.assertEqual(data["freq_coords"], data["coords"])

    def test_the_frequency_window_animates_on_the_freq_geometry(self):
        parser = MagicMock()
        parser.data = self.data
        dlg = G.GaussianResultAnalyzerDialog(
            MagicMock(), parser, os.path.join(_SAMPLES, "hcn_irc.out"), MagicMock()
        )
        with (
            patch.object(dlg, "load_structure_3d"),
            patch.object(G, "FrequencyDialog") as freq_dialog,
        ):
            dlg.show_freq()
        coords = freq_dialog.call_args.args[3]
        self.assertEqual(coords, self.data["freq_coords"])


class DoubleHybridHasNoMp2Correlation(unittest.TestCase):
    """water_b2plyp.out prints spin-component E2 rows and E2(B2PLYP), no "E2 =" line."""

    def test_the_beta_beta_component_is_not_reported_as_mp2_correlation(self):
        components = {
            c["label"]: c["value"]
            for c in _parse("water_b2plyp.out")["energy_components"]
        }
        self.assertNotIn("MP2 Correlation", components)
        self.assertAlmostEqual(components["Double-Hybrid Correlation"], -0.05997931296)
        self.assertAlmostEqual(components["Double-Hybrid Total"], -76.334890892898)

    def test_an_mp2_job_keeps_its_total_correlation(self):
        components = {
            c["label"]: c["value"] for c in _parse("water_mp2.out")["energy_components"]
        }
        self.assertAlmostEqual(components["MP2 Correlation"], -0.1870759287)


class NmrTableFollowsGaussiansNumbers(unittest.TestCase):
    """methanol_nmr.out: C1, O2, H3-H6; Gaussian prints J(O2,H6) = -58.784 Hz."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        data = _parse("methanol_nmr.out")
        host = MagicMock()
        host.file_path = os.path.join(tmp.name, "methanol_nmr.out")
        self.dlg = N.NMRDialog(
            host, data["nmr_shielding"], couplings=data["nmr_couplings"]
        )
        self.dlg.parent_dlg = host
        self.dlg.settings_file = os.path.join(tmp.name, "settings.json")
        self.dlg.merged_peaks_file = os.path.join(tmp.name, "merges.json")
        self.dlg.merged_peaks = []
        patcher = patch.object(self.dlg, "plot_spectrum")
        patcher.start()
        self.addCleanup(patcher.stop)
        self.dlg.displayed_data = list(self.dlg.data)
        self.dlg.recalc()

    def _rows(self):
        return {
            self.dlg.table.item(r, 0).text(): self.dlg.table.item(r, 4).text()
            for r in range(self.dlg.table.rowCount())
        }

    def test_the_idx_column_counts_from_one(self):
        rows = self._rows()
        self.assertEqual(sorted(rows, key=int), ["1", "2", "3", "4", "5", "6"])

    def test_coupling_partners_carry_gaussians_numbers(self):
        self.assertTrue(self._rows()["1"].startswith("O2=20.7, H3=136.9"))

    def test_a_negative_coupling_keeps_its_sign(self):
        self.assertIn("H6=-58.8", self._rows()["2"])


class ChargeTableFollowsGaussiansNumbers(unittest.TestCase):
    """water_mk.out: Gaussian numbers O as atom 1."""

    def setUp(self):
        charges = _parse("water_mk.out")["charges"]
        host = MagicMock()
        host.parser.data = {"coords": [[0.0, 0.0, 0.0]] * 3}
        self.dlg = C.ChargeDialog(host, {"Mulliken": charges["Mulliken"]})

    def test_the_idx_column_counts_from_one(self):
        column = [self.dlg.table.item(r, 0).text() for r in range(3)]
        self.assertEqual(column, ["1", "2", "3"])

    def test_the_csv_index_counts_from_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "charges.csv")
            with patch.object(C, "QFileDialog") as dialog:
                dialog.getSaveFileName.return_value = (path, "")
                self.dlg.export_csv()
            with open(path, encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle))
        self.assertEqual(rows[0][0], "Index")
        self.assertEqual([r[0] for r in rows[1:]], ["1", "2", "3"])


class OpenShellNboKeepsSpinSetsApart(unittest.TestCase):
    """methyl_radical_nbo.out: the alpha set has LP C1 1.00000, the beta set LP* 0.00000."""

    @classmethod
    def setUpClass(cls):
        cls.data = _parse("methyl_radical_nbo.out")

    def _orbital(self, spin, index):
        return next(
            o
            for o in self.data["nbo_orbitals"]
            if o["spin"] == spin and o["index"] == index
        )

    def test_both_spin_sets_are_read(self):
        alpha = self._orbital("alpha", 5)
        beta = self._orbital("beta", 5)
        self.assertEqual((alpha["type"], alpha["occupancy"]), ("LP ( 1)", 1.0))
        self.assertEqual((beta["type"], beta["occupancy"]), ("LP*( 1)", 0.0))
        self.assertEqual(len(self.data["nbo_orbitals"]), 42)

    def test_hybrids_come_from_the_same_spin_set(self):
        self.assertEqual(self._orbital("alpha", 5)["hybrids"][0]["p_pct"], 100.0)
        self.assertEqual(self._orbital("beta", 5)["hybrids"][0]["s_pct"], 100.0)

    def test_totals_are_given_per_spin_set(self):
        self.assertEqual(self.data["nbo_totals"]["spin"], "alpha")
        self.assertAlmostEqual(self.data["nbo_totals"]["lewis"], 4.99907)
        self.assertEqual(self.data["nbo_totals_beta"]["spin"], "beta")
        self.assertAlmostEqual(self.data["nbo_totals_beta"]["lewis"], 3.99969)

    def test_perturbation_and_bending_rows_name_their_spin_set(self):
        e2 = [(p["spin"], p["e2_kcal"]) for p in self.data["nbo_perturbation"]]
        self.assertEqual(e2, [("alpha", 0.31)] * 3 + [("beta", 0.29)] * 3)
        bending = [(b["spin"], b["type"]) for b in self.data["nbo_bending"]]
        self.assertEqual(bending, [("alpha", "LP")])

    def test_a_closed_shell_job_has_no_spin_labels(self):
        data = _parse("water_6d_mo.out")
        self.assertFalse(any("spin" in o for o in data["nbo_orbitals"]))
        self.assertNotIn("spin", data["nbo_totals"])
        self.assertIsNone(data["nbo_totals_beta"])

    def test_the_dialog_labels_each_row_and_total_with_its_spin_set(self):
        added, labels = [], []

        class _Tabs:
            currentChanged = MagicMock()

            def addTab(self, widget, title):
                added.append((title, widget))

            def count(self):
                return len(added)

        class _Label:
            def __init__(self, text="", *a, **k):
                labels.append(text)

            def setStyleSheet(self, *a, **k):
                pass

        host = MagicMock()
        host.parser.data = {"coords": [], "atoms": []}
        with (
            patch.object(B, "QTabWidget", lambda *a, **k: _Tabs()),
            patch.object(B, "QLabel", _Label),
        ):
            B.BondAnalysisDialog(host, self.data)
        table = dict(added)["NBO Orbitals (42)"]
        self.assertEqual(table.horizontalHeaderItem(0).text(), "Spin")
        lp = [
            (table.item(r, 0).text(), table.item(r, 4).text())
            for r in range(table.rowCount())
            if table.item(r, 1).text() == "5"
        ]
        self.assertEqual(lp, [("alpha", "1.00000"), ("beta", "0.00000")])
        summary = [t for t in labels if "Lewis structure" in t][0].splitlines()
        self.assertIn("(alpha spin set): 4.99907", summary[0])
        self.assertIn("(beta spin set): 3.99969", summary[1])


class CheckpointVelocityOscillatorStrengths(unittest.TestCase):
    """h2co_fk_tddft: the log's velocity-gauge f is 0.0192, 0.0500, 0.0527, 0.0040."""

    @classmethod
    def setUpClass(cls):
        parser = _P.GaussianParser()
        parser.load_fchk(_text("h2co_fk_tddft.fchk"), "h2co_fk_tddft.fchk")
        cls.states = parser.data["tddft"]

    def test_velocity_strengths_match_the_log(self):
        self.assertEqual(
            [round(s["osc_vel"], 4) for s in self.states],
            [0.0, 0.0192, 0.0500, 0.0527, 0.0, 0.0040],
        )

    def test_length_strengths_are_unchanged(self):
        self.assertEqual(
            [round(s["osc_len"], 4) for s in self.states],
            [0.0, 0.0212, 0.0424, 0.0554, 0.0, 0.0008],
        )

    def test_rotatory_strengths_are_the_logs_zeros(self):
        """Planar formaldehyde: the log prints 0.0000 in both gauges (1.8.3)."""
        for state in self.states:
            self.assertEqual(abs(state["rot_len"]), 0.0)
            self.assertEqual(abs(state["rot_vel"]), 0.0)


class RigidScanPropertiesBelongToTheirGeometry(unittest.TestCase):
    """ethane_rigid_scan.out prints a population analysis only for point 1 (60 deg)."""

    def test_point_1_properties_are_not_paired_with_point_4(self):
        data = _parse("ethane_rigid_scan.out")
        self.assertAlmostEqual(data["scf_energy"], -78.7885222839)
        self.assertEqual(data["charges"], {})
        self.assertIsNone(data["dipole"])
        self.assertEqual(data["mos"], [])
        self.assertEqual(data["orbital_energies"], [])

    def test_a_relaxed_scan_keeps_its_final_properties(self):
        data = _parse("ethane_scan.out")
        self.assertIn("Mulliken", data["charges"])
        self.assertIsNotNone(data["dipole"])
        self.assertTrue(data["mos"])

    def test_an_irc_keeps_its_final_properties(self):
        data = _parse("hcn_irc.out")
        self.assertIn("Mulliken", data["charges"])
        self.assertIsNotNone(data["dipole"])


class XyzAllWritesOneFramePerScanPoint(unittest.TestCase):
    """ethane_scan.out: 7 points of 4 optimisation cycles each."""

    def test_each_point_is_written_once_at_its_optimised_structure(self):
        data = _parse("ethane_scan.out")
        frames = CLI.trajectory_steps(data)
        self.assertEqual([s["scan_step_id"] for s in frames], list(range(1, 8)))
        last_cycles = {}
        for step in data["scan_steps"]:
            last_cycles[step["scan_step_id"]] = step["energy"]
        self.assertEqual([s["energy"] for s in frames], list(last_cycles.values()))
        self.assertAlmostEqual(frames[0]["energy"], -78.793948, places=6)

    def test_an_irc_keeps_every_point(self):
        self.assertEqual(len(CLI.trajectory_steps(_parse("hcn_irc.out"))), 13)


class OniomJobsReportTheWholeMolecule(unittest.TestCase):
    """ethanol_oniom.out: ONIOM(B3LYP/6-31G(d):PM6), three layer calculations."""

    @classmethod
    def setUpClass(cls):
        cls.data = _parse("ethanol_oniom.out")

    def test_the_energy_is_the_extrapolated_one(self):
        # The last layer's "SCF Done" is -0.0759815599 (PM6, model system).
        self.assertAlmostEqual(self.data["scf_energy"], -115.726628887012)
        self.assertAlmostEqual(self.data["jobs"][0]["scf_energy"], -115.726628887012)

    def test_the_dipole_is_the_combined_one(self):
        self.assertEqual(self.data["dipole"]["vector"], (1.2502, -0.3195, 1.2205))
        self.assertEqual(self.data["dipole"]["magnitude"], 1.7762)

    def test_results_of_one_layer_are_left_out(self):
        for key in ("orbital_energies", "mo_coeffs", "charges", "energy_components"):
            with self.subTest(key=key):
                self.assertFalse(self.data.get(key))

    def test_every_optimization_step_has_the_extrapolated_energy(self):
        parser = _P.GaussianParser()
        parser.lines = [
            " SCF Done:  E(RPM6) =  -0.759815599420E-01 A.U. after   12 cycles",
            " ONIOM: extrapolated energy =    -115.726628887012",
            " Step number   1 out of a maximum of   49",
            " SCF Done:  E(RPM6) =  -0.760000000000E-01 A.U. after   12 cycles",
            " ONIOM: extrapolated energy =    -115.727817000000",
            " Step number   2 out of a maximum of   49",
        ]
        parser.data = {"all_gradients": [], "scan_steps": []}
        parser._scan_offsets = {}
        with patch.object(parser, "_input_geometry", return_value=(["H"], [[0, 0, 0]])):
            for at in (0, 4):
                parser.lines.insert(at, "                          Input orientation:")
            parser._read_optimization(0, len(parser.lines))
        self.assertEqual(
            [step["energy"] for step in parser.data["scan_steps"]],
            [-115.726628887012, -115.727817],
        )


class OniomJobsBesideOthersOrUnfinished(unittest.TestCase):
    """What a layer prints must not stand in for the molecule's own results."""

    def _data(self, text):
        parser = _P.GaussianParser()
        parser.load_from_memory(text, "job.out")
        return parser.data

    def test_nothing_of_a_layer_is_shown_before_the_first_extrapolation(self):
        text = _text("ethanol_oniom.out")
        data = self._data(text[: text.index(" ONIOM: calculating energy.")])
        self.assertIsNone(data["scf_energy"])
        self.assertIsNone(data["dipole"])
        self.assertEqual(data["charges"], {})
        self.assertEqual(data["orbital_energies"], [])

    def test_an_unfinished_step_does_not_get_the_energy_of_a_layer(self):
        parser = _P.GaussianParser()
        parser.lines = [
            " #p ONIOM(B3LYP/6-31G(d):PM6) Opt",
            "                          Input orientation:",
            " SCF Done:  E(RPM6) = -0.759815599424E-01 A.U. after   12 cycles",
            " ONIOM: extrapolated energy =    -115.726628887012",
            " Step number   1 out of a maximum of   43",
            "                          Input orientation:",
            " SCF Done:  E(RPM6) = -0.900536684857E-01 A.U. after   11 cycles",
        ]
        parser.data = {"all_gradients": [], "scan_steps": []}
        parser._scan_offsets = {}
        with patch.object(parser, "_input_geometry", return_value=(["H"], [[0, 0, 0]])):
            parser._read_optimization(0, len(parser.lines))
        self.assertEqual(
            [step["energy"] for step in parser.data["scan_steps"]], [-115.726628887012]
        )

    def test_a_rigid_scan_has_one_point_for_each_extrapolated_energy(self):
        parser = _P.GaussianParser()
        point = [
            "                          Input orientation:",
            " SCF Done:  E(RPM6) = -0.892994980664E-01 A.U. after   12 cycles",
            " SCF Done:  E(RB3LYP) =  -115.713310949     A.U. after   11 cycles",
            " SCF Done:  E(RPM6) = -0.759815599424E-01 A.U. after   12 cycles",
            " ONIOM: extrapolated energy =    -115.726628887012",
        ]
        parser.lines = [" #p ONIOM(B3LYP/6-31G(d):PM6) Scan"] + 2 * point + point[:3]
        parser.data = {"all_gradients": [], "scan_steps": []}
        parser._scan_offsets = {}
        with patch.object(parser, "_input_geometry", return_value=(["H"], [[0, 0, 0]])):
            parser._read_rigid_scan(0, len(parser.lines))
        self.assertEqual(
            [step["energy"] for step in parser.data["scan_steps"]],
            2 * [-115.726628887012],
        )

    def test_a_plain_job_after_it_keeps_its_own_results(self):
        data = self._data(_text("ethanol_oniom.out") + _text("water_mp2.out"))
        alone = _parse("water_mp2.out")
        for key in ("charges", "orbital_energies", "energy_components", "dipole"):
            with self.subTest(key=key):
                self.assertTrue(alone[key])
                self.assertEqual(data[key], alone[key])

    def test_a_plain_job_before_it_does_not_lend_its_results(self):
        data = self._data(_text("water_mp2.out") + _text("ethanol_oniom.out"))
        self.assertAlmostEqual(data["scf_energy"], -115.726628887012)
        self.assertEqual(data["charges"], {})
        self.assertEqual(data["energy_components"], [])

    @unittest.skipIf(np is None, "numpy is needed to rotate the dipole")
    def test_the_dipole_of_a_job_with_forces_is_turned_onto_the_structure(self):
        """The first step of the optimization of ethanol_oniom.out's structure.

        The same dipole is printed in the input orientation there.
        """
        forces = """\
 -------------------------------------------------------------------
 Center     Atomic             Integrated Forces (Hartrees/Bohr)
 Number     Number              X              Y              Z
 -------------------------------------------------------------------
      1        6          -0.007927498   -0.001719699    0.002759157
      2        6           0.007827057    0.003340127    0.005302461
      3        8           0.007078622    0.003454567   -0.001305268
      4        1          -0.002358609    0.001138751    0.000779241
      5        1          -0.001865315    0.001674339   -0.000621521
      6        1          -0.002976624    0.000263764    0.001239344
      7        1          -0.003648492   -0.010382235    0.000374957
      8        1           0.003249777    0.001638899   -0.004437228
      9        1           0.000621082    0.000591487   -0.004091144
 -------------------------------------------------------------------
"""
        text = _text("ethanol_oniom.out")
        title = " ONIOM: Dipole moment (Debye):\n"
        begin = text.index(title) + len(title)
        end = text.index("\n", begin) + 1
        printed = (
            "    X=    -1.1623    Y=    -0.6404    Z=     1.1806  Tot=     1.7762\n"
        )
        dipole = self._data(text[:begin] + printed + forces + text[end:])["dipole"]
        for value, expected in zip(dipole["vector"], (1.2502, -0.3195, 1.2205)):
            self.assertAlmostEqual(value, expected, delta=2e-4)
        self.assertEqual(dipole["magnitude"], 1.7762)


class OniomExcitedStatesAndShieldings(unittest.TestCase):
    def test_the_shieldings_are_the_combined_ones(self):
        # O: 319.3339 (low, real) + 312.8857 (high, model) - 350.0145 (low, model)
        shieldings = _parse("ethanol_oniom_nmr.out")["nmr_shielding"]
        self.assertEqual(
            [(n["atom_sym"], n["shielding"]) for n in shieldings],
            [
                ("C", 194.5055),
                ("C", 135.6983),
                ("O", 282.2051),
                ("H", 32.5118),
                ("H", 31.7988),
                ("H", 32.6449),
                ("H", 28.6707),
                ("H", 28.8330),
                ("H", 32.8143),
            ],
        )

    def test_shieldings_of_a_layer_are_not_shown_before_that(self):
        text = _text("ethanol_oniom_nmr.out")
        parser = _P.GaussianParser()
        parser.load_from_memory(
            text[: text.index(" ONIOM Magnetic shielding tensor")], "running.out"
        )
        self.assertEqual(parser.data["nmr_shielding"], [])

    def test_the_energy_of_an_excited_state_is_named_as_one(self):
        # -153.220839621 - 115.437438063 (first excited state) + 114.395957119
        data = _parse("ethanol_oniom_td.out")
        self.assertAlmostEqual(data["scf_energy"], -154.262320565136)
        self.assertEqual(data["energy_label"], "ONIOM energy (excited state)")
        self.assertEqual(
            [(s["energy_ev"], s["osc"]) for s in data["tddft"]],
            [(7.5069, 0.0003), (9.5145, 0.0236), (9.5151, 0.0249)],
        )
        self.assertIn(
            "ONIOM energy (excited state): -154.2623205651 Eh",
            CLI.summary_lines("td.out", data),
        )

    def test_other_energies_keep_their_names(self):
        self.assertEqual(
            _parse("ethanol_oniom_nmr.out")["energy_label"], "ONIOM energy"
        )
        self.assertNotIn("energy_label", _parse("water_mp2.out"))

    def test_three_layers_have_one_charge_and_energy(self):
        """1-Propanol, ONIOM(B3LYP/6-31G(d):HF/3-21G:PM6)."""
        parser = _P.GaussianParser()
        parser.lines = [
            " Charge =  0 Multiplicity = 1 for low   level calculation on real  system.",
            " Charge =  0 Multiplicity = 1 for med   level calculation on mid   system.",
            " Charge =  0 Multiplicity = 1 for low   level calculation on mid   system.",
            " Charge =  1 Multiplicity = 2 for high  level calculation on model system.",
            " ONIOM: gridpoint  5 method:  med   system:  mid   energy:  -153.220871696323",
            " ONIOM: gridpoint  6 method:  low   system:  real  energy:    -0.093262423099",
            " ONIOM: extrapolated energy =    -154.546260057684",
        ]
        parser.parse_basic()
        self.assertEqual((parser.data["charge"], parser.data["mult"]), (0, 1))
        self.assertEqual(parser.data["scf_energy"], -154.546260057684)


class FrozenAtomsKeepTheirPlaceInTheModes(unittest.TestCase):
    """methanol_frozen_freq.out: only atoms 2, 4, 5 and 6 move and are listed."""

    def test_each_displacement_belongs_to_the_printed_atom(self):
        mode = _parse("methanol_frozen_freq.out")["frequencies"][0]
        self.assertEqual(mode["freq"], 6.5597)
        vector = mode["vector"]
        self.assertEqual(len(vector), 6)
        self.assertEqual(vector[1], (-0.04, 0.42, -0.23))
        self.assertEqual(vector[3], (-0.29, -0.12, 0.19))
        for frozen in (0, 2):
            self.assertEqual(vector[frozen], (0.0, 0.0, 0.0))


class CompositeMethodsHaveNoDoubleHybridEnergy(unittest.TestCase):
    def test_the_cbs_extrapolation_term_is_not_one(self):
        # " E2(CBS)=      -0.285989 CBS-Int=       0.008272"
        components = {
            c["label"]: c["value"]
            for c in _parse("water_cbsqb3.out")["energy_components"]
        }
        self.assertNotIn("Double-Hybrid Correlation", components)
        self.assertAlmostEqual(components["MP2 Total"], -76.314918, places=5)


class CorrelatedEnergiesCarryTheirMethod(unittest.TestCase):
    def test_mp4_and_qcisd_t_totals_are_listed(self):
        for name, expected in (
            ("water_mp4_rigid_scan2d.out", {"MP4 Total": -76.20625306}),
            (
                "water_qcisdt_rigid_scan.out",
                {"QCISD Total": -76.205889937, "QCISD(T) Total": -76.207681378},
            ),
        ):
            with self.subTest(job=name):
                listed = {
                    c["label"]: c["value"]
                    for c in _parse(name)["energy_components"]
                    if not c["label"].startswith("MP2")
                }
                self.assertEqual(listed, expected)

    def test_the_archive_entry_does_not_replace_the_ccsd_t_energy(self):
        # The archive repeats it rounded and may break it across two lines.
        parser = _P.GaussianParser()
        parser.lines = [
            " CCSD(T)= -0.76220673473D+02",
            " MP4DQ=-76.2162398\\MP4SDQ=-76.217617\\CCSD=-76.2179004\\CCSD(T)=-76.22067",
            " 35\\RMSD=6.451e-09\\PG=C02V [C2(O1),SGV(H2)]\\\\@",
        ]
        parser.parse_energy_components()
        self.assertEqual(
            parser.data["energy_components"],
            [
                {
                    "label": "CCSD(T) Total",
                    "value": -76.220673473,
                    "dimensionless": False,
                }
            ],
        )

    def test_other_methods_are_not_listed_as_ccsd(self):
        parser = _P.GaussianParser()
        parser.lines = [
            " #p CISD/6-31G(d)",
            " ----------------",
            " Wavefunction amplitudes converged. E(Corr)=     -76.198067725    ",
            " Normal termination of Gaussian 16",
            " #p BD(T)/6-31G(d)",
            " -----------------",
            " Wavefunction amplitudes converged. E(Corr)=     -76.205552544    ",
        ]
        parser.parse_energy_components()
        self.assertEqual(
            [(c["label"], c["value"]) for c in parser.data["energy_components"]],
            [("CISD Total", -76.198067725), ("BD Total", -76.205552544)],
        )

    def test_the_energy_of_a_step_is_that_of_the_method(self):
        mp4 = [
            " SCF Done:  E(RHF) =  -76.0105049953     A.U. after   10 cycles",
            " E2 =    -0.1861195369D+00 EUMP2 =    -0.76196624532172D+02",
            " E3=       -0.59321557D-02        EUMP3=      -0.76202556688D+02",
            " E4(DQ)=   -0.21097075D-02        UMP4(DQ)=   -0.76204666395D+02",
            " E4(SDQ)=  -0.27072770D-02        UMP4(SDQ)=  -0.76205263965D+02",
            " E4(SDTQ)= -0.44855713D-02        UMP4(SDTQ)= -0.76207042259D+02",
        ]
        bdt = [
            " Wavefunction amplitudes converged. E(Corr)=     -76.205552544    ",
            " BD(T)= -0.76207481209D+02",
            " 4DQ=-76.2046664\\BDRef=-76.0097329\\BD=-76.2055525\\BD(T)=-76.2074812\\RMS",
        ]
        for lines, energy in ((mp4, -76.207042259), (bdt, -76.207481209)):
            with self.subTest(energy=energy):
                parser = _P.GaussianParser()
                parser.lines = ["                          Input orientation:"] + lines
                parser.data = {"all_gradients": [], "scan_steps": []}
                parser._scan_offsets = {}
                with patch.object(
                    parser, "_input_geometry", return_value=(["H"], [[0, 0, 0]])
                ):
                    parser._read_optimization(0, len(parser.lines))
                self.assertEqual(parser.data["scan_steps"][0]["energy"], energy)


class ScansCarryEveryScannedCoordinate(unittest.TestCase):
    def _points(self, name):
        last = {}
        for step in _parse(name)["scan_steps"]:
            last[step["scan_step_id"]] = step
        return [last[key] for key in sorted(last)]

    def test_a_relaxed_scan_over_two_coordinates(self):
        points = self._points("h2o2_scan2d.out")
        self.assertEqual(
            [(p["scan_coord"], p["scan_coord2"]) for p in points],
            [
                (1.45, 114.94391),
                (1.5, 114.94391),
                (1.55, 114.94391),
                (1.55, 129.94391),
                (1.5, 129.94391),
                (1.45, 129.94391),
                (1.45, 144.94391),
                (1.5, 144.94391),
                (1.55, 144.94391),
            ],
        )
        self.assertEqual(points[0]["scan_labels"], ("R(1,2)", "D(3,1,2,4)"))
        # "Eigenvalues -- -0.94436 ... -0.94155 (add -149.0 to energies)"
        self.assertAlmostEqual(points[0]["energy"], -149.94436, places=5)
        self.assertAlmostEqual(points[-1]["energy"], -149.94155, places=5)

    def _scanned(self, lines, n_points):
        parser = _P.GaussianParser()
        parser.data = {"scan_steps": [{"scan_step_id": n + 1} for n in range(n_points)]}
        parser._attach_scan_values(lines, 0)
        return parser.data["scan_steps"]

    def test_a_scan_over_a_variable_of_a_symbolic_z_matrix(self):
        steps = self._scanned(
            [
                " !       oo          1.45     estimate D2E/DX2                          !",
                " !        d         90.0      Scan                                      !",
                " Summary of Optimized Potential Surface Scan (add -149.0 to energies):",
                "                           1         2         3         4",
                "     Eigenvalues --    -0.94199  -0.94376  -0.94486  -0.94545",
                "           oo           1.46411   1.46492   1.46706   1.46940",
                "           d           90.00000 105.00000 120.00000 135.00000",
            ],
            4,
        )
        self.assertEqual([s["scan_coord"] for s in steps], [90.0, 105.0, 120.0, 135.0])
        self.assertNotIn("scan_coord2", steps[0])

    def test_a_bond_variable_named_b1_is_scanned_like_d1(self):
        steps = self._scanned(
            [
                " !       B1          1.45     Scan                                      !",
                " !       D1         90.0      Scan                                      !",
                " Summary of Optimized Potential Surface Scan (add -149.0 to energies):",
                "                           1         2         3         4         5",
                "           B1           1.45000   1.50000   1.55000   1.55000   1.50000",
                "           D1          90.00000  90.00000  90.00000 110.00000 110.00000",
                "                           6         7         8         9",
                "           B1           1.45000   1.45000   1.50000   1.55000",
                "           D1         110.00000 130.00000 130.00000 130.00000",
            ],
            9,
        )
        self.assertEqual(
            [(s["scan_coord"], s["scan_coord2"]) for s in steps],
            [
                (1.45, 90.0),
                (1.5, 90.0),
                (1.55, 90.0),
                (1.55, 110.0),
                (1.5, 110.0),
                (1.45, 110.0),
                (1.45, 130.0),
                (1.5, 130.0),
                (1.55, 130.0),
            ],
        )
        self.assertEqual(steps[0]["scan_labels"], ("B1", "D1"))

    def test_an_mp2_rigid_scan_over_one(self):
        points = self._points("water_mp2_rigid_scan.out")
        self.assertEqual(
            [p["scan_coord"] for p in points], [0.86, 0.91, 0.96, 1.01, 1.06]
        )
        self.assertNotIn("scan_coord2", points[0])
        for point, energy in zip(
            points, (-76.18226, -76.19306, -76.19671, -76.19526, -76.19024)
        ):
            self.assertAlmostEqual(point["energy"], energy, places=5)

    def test_an_mp4_rigid_scan_over_two(self):
        points = self._points("water_mp4_rigid_scan2d.out")
        self.assertEqual(points[0]["scan_labels"], ("r", "a"))
        # N, r, a and MP4SDTQ of the summary; the SCF column ends at -76.00973.
        printed = (
            (0.86, 100.0, -76.19149),
            (0.91, 100.0, -76.20260),
            (0.96, 100.0, -76.20661),
            (0.86, 105.0, -76.19254),
            (0.91, 105.0, -76.20339),
            (0.96, 105.0, -76.20712),
            (0.86, 110.0, -76.19217),
            (0.91, 110.0, -76.20277),
            (0.96, 110.0, -76.20625),
        )
        self.assertEqual(len(points), len(printed))
        for point, (r, a, energy) in zip(points, printed):
            self.assertEqual((point["scan_coord"], point["scan_coord2"]), (r, a))
            self.assertAlmostEqual(point["energy"], energy, places=5)

    def test_a_qcisd_t_rigid_scan(self):
        points = self._points("water_qcisdt_rigid_scan.out")
        self.assertEqual(
            [(p["scan_coord"], p["energy"]) for p in points],
            [(0.86, -76.192959097), (0.91, -76.203873977), (0.96, -76.207681378)],
        )

    def test_a_rigid_scan_over_two_variables(self):
        parser = _P.GaussianParser()
        parser.lines = [
            " Summary of the potential surface scan:",
            "   N       r          a          SCF    ",
            " ----  ---------  ---------  -----------",
            "    1     0.8600   100.0000    -76.00017",
            "    2     0.8600   105.0000    -76.00885",
            " ----  ---------  ---------  -----------",
        ]
        self.assertEqual(
            parser._rigid_scan_values(0, len(parser.lines)),
            (["r", "a"], [[0.86, 100.0], [0.86, 105.0]]),
        )


class Nbo7OpenShellTablesOfTheWholeMolecule(unittest.TestCase):
    """NBO 7 adds a spin column to the first tables of an open-shell job."""

    TEXT = """\
 NATURAL POPULATIONS:  Natural atomic orbital occupancies

  NAO Atom No lang   Type(AO)    Occupancy     Spin
 -----------------------------------------------------
   1    C  1  s      Cor( 1s)     1.99994     0.00000
   2    C  1  s      Val( 2s)     1.20162     0.04347

 Summary of Natural Population Analysis:

  Atom No    Charge        Core      Valence    Rydberg      Total      Density
 -------------------------------------------------------------------------------
    C  1   -0.48671      1.99994     4.47534    0.01143     6.48671     1.08514
    H  2    0.16224      0.00000     0.83617    0.00159     0.83776    -0.02838
 ===============================================================================
"""

    def setUp(self):
        self.parser = _P.GaussianParser()
        self.parser.lines = self.TEXT.splitlines()

    def test_the_spin_density_is_not_an_orbital_energy(self):
        self.parser.parse_nbo_nao()
        rows = self.parser.data["nbo_nao"]
        self.assertEqual([r["occupancy"] for r in rows], [1.99994, 1.20162])
        self.assertEqual([r["energy"] for r in rows], [None, None])

    def test_the_population_table_is_read(self):
        self.parser.parse_nbo_population()
        rows = self.parser.data["nbo_population"]
        self.assertEqual([r["charge"] for r in rows], [-0.48671, 0.16224])
        self.assertEqual(rows[0]["total"], 6.48671)


class DipoleOfTheMethodsDensity(unittest.TestCase):
    """The population analysis of a correlated job is of the SCF density."""

    BASE = os.path.dirname(_SAMPLES)

    def _data(self, name):
        parser = _P.GaussianParser()
        path = os.path.join(self.BASE, *name.split("/"))
        with open(path, encoding="utf-8") as handle:
            parser.load_from_memory(handle.read(), path)
        return parser.data

    def _dipole(self, name):
        return self._data(name)["dipoles"]

    def test_it_is_the_dipole_of_the_forces(self):
        # "Dipole        =" of each log, in atomic units.
        for name in (
            "job_outputs/water_mp2_optfreq.out",
            "job_outputs/h2co_b2plyp_opt.out",
        ):
            with self.subTest(name):
                with open(
                    os.path.join(self.BASE, *name.split("/")), encoding="utf-8"
                ) as handle:
                    line = [l for l in handle if l.startswith(" Dipole        =")][-1]
                printed = [
                    float(line[16 + 15 * i : 31 + 15 * i].replace("D", "E"))
                    for i in range(3)
                ]
                dipole = self._dipole(name)
                for shown, expected in zip(dipole["vector_au"], printed):
                    self.assertAlmostEqual(shown, expected, places=6)
                self.assertEqual(dipole["density"], "same as the forces")

    def test_an_excited_state_is_listed_after_the_ground_state(self):
        for name, ground, excited in (
            ("job_outputs/h2co_td_opt.out", 2.5762, 1.6234),
            ("result_tables/tda_opt.out", 2.5734, 1.6401),
        ):
            with self.subTest(name):
                data = self._data(name)
                found = data["dipole_densities"]
                self.assertEqual([k for k, _ in found], ["SCF", "excited state 1"])
                self.assertIs(data["dipole"], found[0][1])
                for (_label, dipole), expected in zip(found, (ground, excited)):
                    self.assertAlmostEqual(
                        dipole["magnitude_debye"], expected, places=4
                    )
                self.assertEqual(data["charge_densities"], {"Mulliken": "SCF"})

    def test_a_transition_density_gives_no_charges_or_dipole(self):
        data = self._data("result_tables/nto_rhf.out")  # TD job, then NTO job
        self.assertAlmostEqual(data["dipole"]["magnitude_debye"], 2.16, places=3)
        self.assertAlmostEqual(sum(a["charge"] for a in data["charges"]["Mulliken"]), 0)
        data = self._data("result_tables/nto_state3.out")  # the NTO job alone
        self.assertIsNone(data["dipole"])
        self.assertEqual(data["charges"], {})

    def test_the_density_of_the_charges_is_kept(self):
        data = self._data("basic/water_fk_mp2.out")
        self.assertEqual(data["charge_densities"]["Mulliken"], "MP2")

    def test_a_checkpoint_names_the_density_of_its_dipole(self):
        for name, label in (
            ("job_outputs/h2co_td_opt.fchk", "excited state (TD / CIS)"),
            ("job_outputs/h2co_ccsd_opt.fchk", "CC"),
            ("basic/water_fk_mp2.fchk", "MP2"),
            ("basic/water_fk_mo.fchk", None),
        ):
            with self.subTest(name):
                parser = _P.GaussianParser()
                path = os.path.join(self.BASE, *name.split("/"))
                with open(path, encoding="utf-8") as handle:
                    parser.load_fchk(handle.read(), path)
                self.assertEqual(parser.data["dipole"].get("density"), label)

    def test_forces_of_another_geometry_are_not_used(self):
        # G4 optimises with B3LYP; its last population analysis is of a later step.
        self.assertNotEqual(
            self._dipole("job_outputs/water_g4.out")["density"], "same as the forces"
        )


if __name__ == "__main__":
    unittest.main()
