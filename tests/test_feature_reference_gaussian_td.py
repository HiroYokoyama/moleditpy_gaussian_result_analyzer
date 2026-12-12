"""TD-DFT against real Gaussian 16 C.02 output: rotatory strengths, Link1, 50-50.

Reference jobs (tests/sample_outputs/feature_reference/):

gaussian_methyloxirane_td/: (R)-methyloxirane, B3LYP/def2-SVP, Opt, then
``--Link1--`` TD(NStates=10) Geom=Check Guess=Read, both at E = -192.965264632
Eh. The log prints the length and velocity dipole tables, the R(velocity) and
R(length) tables and the excited-state list; all 10 states are chiral, state 1
R(length) -36.8866 and R(velocity) -38.5833 (10^-40 cgs).

gaussian_h2co_td5050/: formaldehyde, B3LYP/def2-SVP, TD(50-50,NStates=6),
E = -114.415318926 Eh. 12 states, singlets 2, 6, 7, 10, 11, 12 and triplets
1, 3, 4, 5, 8, 9; every rotatory strength prints as 0.0000 (planar molecule).

The logs went through tools/sanitize_gaussian_log.py. The checkpoints are
formchk's, less the "G to E trans densities" and "Excited state densities"
sections, which the plugin never reads (the parsed data is identical with and
without them). Files over 200 KB are stored gzip-compressed and unpacked into
a temporary directory, so the file loading sees the log alone, the checkpoint
alone, or both side by side.

Measured when written:

(a) Log, alone or with its checkpoint: every printed energy (eV, nm), length
    and velocity oscillator strength (the velocity dipole table's Osc.) and
    both rotatory strengths, exactly. The checkpoint adds its orbitals only.

(b) Checkpoint alone: rotatory strengths from its transition dipoles
    (R_len = -K mu.m, R_vel = K p.m / dE, K = 235.72182) reproduce all 20 of
    methyloxirane's printed values to the last digit (before rounding to four
    decimals, worst 4.8e-5); formaldehyde's are 0.0000. Energies agree with the
    printed ones within 6e-5 eV: the checkpoint keeps the excited-state total
    energies to 1e-6 Eh, so state 2 is 8.33655 eV (8.3366 rounded, log
    8.3365). Oscillator strengths within 5.0e-5, wavelengths within 0.005 nm.
    Multiplicities come from "ETran spin" (2S: 0 singlet, 2 triplet).

(c) Link1: the window shows the TD step (job 2), which recomputes the
    optimized geometry's SCF: -192.965264632 Eh, the standard orientation
    printed by job 2 (C1 at -1.511280, 0.105133, -0.146685), HOMO -0.26823 and
    LUMO 0.06607 Eh. Job 1 lists 0 excited states, job 2 lists 10.

(d) The TD-DFT window gets the 10 methyloxirane states and the 6 formaldehyde
    singlets from every way of opening; its stick CSVs, info panel and text
    report carry the values above in both gauges, CD and absorption.

(e) Formaldehyde's States selector (1.9.0) offers "Singlets (6)", "Triplets
    (6)" and "All states (12)", singlets first. Each state shows its
    multiplicity and, from the log, its label as printed (state 1
    "Triplet-A2"); from the checkpoint alone, whose "ETran sym" is all 0, no
    label. Showing the triplets leaves the absorption curve unchanged.
"""

import csv
import gzip
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness

CLI = gui_harness.load_isolated("cli")
G = gui_harness.load_isolated("gui")
T = gui_harness.load_isolated("tddft_analysis")

_ROOT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "feature_reference"
)
MO_DIR = os.path.join(_ROOT, "gaussian_methyloxirane_td")
MO_LOG, MO_FCHK = "methyloxirane_td.log.gz", "methyloxirane_td.fchk.gz"
H2CO_DIR = os.path.join(_ROOT, "gaussian_h2co_td5050")
H2CO_LOG, H2CO_FCHK = "h2co_td5050.log", "h2co_td5050.fchk"

# state, label, eV, nm, f(length), f(velocity), R(length), R(velocity), as printed
MO_STATES = [
    (1, "Singlet-A", 8.1162, 152.76, 0.0259, 0.0286, -36.8866, -38.5833),
    (2, "Singlet-A", 8.3365, 148.72, 0.0023, 0.0013, -0.0368, 0.4404),
    (3, "Singlet-A", 8.7188, 142.20, 0.0338, 0.0359, 28.1043, 31.1739),
    (4, "Singlet-A", 8.8964, 139.36, 0.0378, 0.0438, 19.9230, 20.8749),
    (5, "Singlet-A", 8.9581, 138.40, 0.0224, 0.0234, 4.8116, 2.9835),
    (6, "Singlet-A", 9.2876, 133.49, 0.0007, 0.0041, -4.9679, -3.1372),
    (7, "Singlet-A", 9.4912, 130.63, 0.0200, 0.0215, -0.1970, -0.8441),
    (8, "Singlet-A", 9.7471, 127.20, 0.0261, 0.0324, -27.6866, -31.8226),
    (9, "Singlet-A", 10.0163, 123.78, 0.0308, 0.0360, -8.3523, -11.3398),
    (10, "Singlet-A", 10.0766, 123.04, 0.0074, 0.0094, -4.0792, -3.8779),
]

# state, label, multiplicity, eV, nm, f(length), f(velocity), as printed
H2CO_STATES = [
    (1, "Triplet-A2", 3, 3.2360, 383.14, 0.0, 0.0),
    (2, "Singlet-A2", 1, 4.0104, 309.16, 0.0, 0.0),
    (3, "Triplet-A1", 3, 5.4622, 226.99, 0.0, 0.0),
    (4, "Triplet-B2", 3, 7.5169, 164.94, 0.0, 0.0),
    (5, "Triplet-B1", 3, 7.7880, 159.20, 0.0, 0.0),
    (6, "Singlet-B2", 1, 8.2121, 150.98, 0.1418, 0.1252),
    (7, "Singlet-B1", 1, 9.0891, 136.41, 0.0015, 0.0055),
    (8, "Triplet-A1", 3, 9.1038, 136.19, 0.0, 0.0),
    (9, "Triplet-A2", 3, 9.4497, 131.20, 0.0, 0.0),
    (10, "Singlet-A1", 1, 9.5031, 130.47, 0.0005, 0.0005),
    (11, "Singlet-A2", 1, 10.2353, 121.13, 0.0, 0.0),
    (12, "Singlet-A1", 1, 10.9611, 113.11, 0.4365, 0.4288),
]
H2CO_SINGLETS = [2, 6, 7, 10, 11, 12]

# Checkpoint alone against the printed values (see (b) in the docstring).
FCHK_EV = 6e-5
FCHK_NM = 0.01
FCHK_F = 6e-5


def unpack(source, names, target):
    """Copy fixtures into *target*, decompressing the ones stored as .gz."""
    os.makedirs(target, exist_ok=True)
    for name in names:
        opener = gzip.open if name.endswith(".gz") else open
        with opener(os.path.join(source, name), "rb") as handle:
            content = handle.read()
        with open(os.path.join(target, name.removesuffix(".gz")), "wb") as out:
            out.write(content)
    return target


def open_job(tmp, source, names, opened):
    """Parse *opened* through the plugin's file loading, siblings included."""
    folder = unpack(source, names, os.path.join(tmp, "job"))
    return CLI.parse_file(os.path.join(folder, opened))


def tddft_window(data, tmp):
    """The TD-DFT window show_tddft opens, on the states it passes."""
    host = MagicMock()
    host.file_path = os.path.join(tmp, "job.log")
    dialog = T.TDDFTDialog(host, *G.tddft_window_states(data))
    dialog.parent = lambda: host
    dialog.settings_file = os.path.join(tmp, "settings.json")
    return dialog


def set_mode(dialog, cd, gauge):
    """Pick absorption or CD and the gauge, as the radio buttons and combo do."""
    dialog.radio_cd.setChecked(cd)
    dialog.radio_abs.setChecked(not cd)
    dialog.combo_gauge.setCurrentIndex(gauge)
    dialog.switch_spectrum_type()


def stick_rows(dialog, tmp):
    """Rows of the stick CSV the Export Sticks button writes, or None if refused."""
    path = os.path.join(tmp, "sticks.csv")
    if os.path.exists(path):
        os.remove(path)
    chosen = patch.object(T.QFileDialog, "getSaveFileName", return_value=(path, ""))
    with chosen, patch.object(T.QMessageBox, "warning"):
        dialog.save_sticks()
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as handle:
        return list(csv.reader(handle))


def curve_rows(dialog, tmp):
    """Rows of the broadened-curve CSV the Export Data button writes."""
    path = os.path.join(tmp, "curve.csv")
    with patch.object(T.QFileDialog, "getSaveFileName", return_value=(path, "")):
        dialog.save_csv()
    with open(path, encoding="utf-8") as handle:
        return list(csv.reader(handle))


def choose_states(dialog, index):
    """Pick an entry of the States selector, as the combo box does."""
    dialog.combo_states.setCurrentIndex(index)
    dialog.on_states_changed()


def report_text(dialog, tmp):
    """The text the Export Full Data button writes."""
    path = os.path.join(tmp, "report.txt")
    with patch.object(T.QFileDialog, "getSaveFileName", return_value=(path, "")):
        dialog.save_gaussian_report()
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def panel_texts(dialog, item):
    """Label texts of the info panel for *item*."""
    made = []

    class Recording(T.QLabel):
        def __init__(self, text="", *a, **k):
            super().__init__(text, *a, **k)
            made.append(self)

    with patch.object(T, "QLabel", Recording):
        dialog._populate_info_panel(item)
    return [label.text() for label in made]


class _Job:
    """One way of opening a job; subclasses name the files and the one opened."""

    source = ""
    files = ()
    opened = ""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = cls._tmp.name
        cls.data = open_job(cls.tmp, cls.source, cls.files, cls.opened)
        cls.states = {s["state"]: s for s in cls.data["tddft"]}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def setUp(self):
        self.dialog = tddft_window(self.data, self.tmp)


class _Methyloxirane(_Job):
    source = MO_DIR
    from_log = True

    def test_ten_singlets(self):
        self.assertEqual(sorted(self.states), list(range(1, 11)))
        self.assertEqual({s["mult"] for s in self.states.values()}, {1})
        self.assertAlmostEqual(self.data["scf_energy"], -192.965264632, places=9)

    def test_energies_and_oscillator_strengths(self):
        for state, _, ev, nm, f_len, f_vel, _, _ in MO_STATES:
            got = self.states[state]
            with self.subTest(state=state):
                if self.from_log:
                    self.assertEqual(
                        (
                            got["energy_ev"],
                            got["energy_nm"],
                            got["osc_len"],
                            got["osc_vel"],
                        ),
                        (ev, nm, f_len, f_vel),
                    )
                else:
                    self.assertAlmostEqual(got["energy_ev"], ev, delta=FCHK_EV)
                    self.assertAlmostEqual(got["energy_nm"], nm, delta=FCHK_NM)
                    self.assertAlmostEqual(got["osc_len"], f_len, delta=FCHK_F)
                    self.assertAlmostEqual(got["osc_vel"], f_vel, delta=FCHK_F)

    def test_rotatory_strengths_in_both_gauges(self):
        for state, *_, r_len, r_vel in MO_STATES:
            with self.subTest(state=state):
                got = self.states[state]
                self.assertEqual((got["rot_len"], got["rot_vel"]), (r_len, r_vel))
                self.assertEqual(got["rotatory_strength"], r_len)

    def test_the_window_gets_all_ten_states(self):
        self.assertEqual(
            [s["state"] for s in self.dialog.excitations], list(range(1, 11))
        )

    def test_cd_sticks_in_both_gauges(self):
        for gauge, column in ((0, 6), (1, 7)):
            with self.subTest(gauge=gauge):
                set_mode(self.dialog, True, gauge)
                rows = stick_rows(self.dialog, self.tmp)
                self.assertEqual(rows[0], ["Wavelength (nm)", "R (10⁻⁴⁰ cgs)"])
                expected = [
                    row[column] for row in sorted(MO_STATES, key=lambda r: r[3])
                ]
                self.assertEqual([float(r[1]) for r in rows[1:]], expected)

    def test_absorption_sticks_in_both_gauges(self):
        for gauge, column in ((0, 4), (1, 5)):
            with self.subTest(gauge=gauge):
                set_mode(self.dialog, False, gauge)
                rows = stick_rows(self.dialog, self.tmp)
                self.assertEqual(rows[0], ["Wavelength (nm)", "f (osc)"])
                expected = [
                    row[column] for row in sorted(MO_STATES, key=lambda r: r[3])
                ]
                for got, want in zip(rows[1:], expected):
                    self.assertAlmostEqual(float(got[1]), want, delta=FCHK_F)
                self.assertEqual(len(rows), 11)

    def test_info_panel_of_state_1_in_cd(self):
        set_mode(self.dialog, True, 1)
        texts = panel_texts(self.dialog, self.dialog.excitations[0])
        self.assertIn("8.1162 eV", texts)
        self.assertIn("152.76 nm", texts)
        start = texts.index("Rotatory Strength  R  [10⁻⁴⁰ cgs]")
        self.assertEqual(
            texts[start + 1 : start + 5],
            ["  Length (L):", "-36.886600", "  Velocity (V):", "-38.583300 ★"],
        )

    def test_one_multiplicity_needs_no_state_selector(self):
        self.assertIsNone(self.dialog.combo_states)
        self.assertEqual(self.dialog.spectrum.extra_stick_columns, [])

    def test_state_picker_and_title_name_the_state(self):
        label = "Singlet-A" if self.from_log else "Singlet"
        picker = self.dialog.combo_state
        self.assertEqual(picker.count(), 11)
        self.assertTrue(picker.itemText(1).startswith(f"State 1 ({label})  8.116"))
        picker.setCurrentIndex(1)
        self.dialog.on_state_picked()
        self.assertEqual(self.dialog._current_item["state"], 1)
        self.assertEqual(self.dialog._lbl_state.text(), f"Excited State 1 ({label})")

    def test_report_lists_both_rotatory_strengths(self):
        text = report_text(self.dialog, self.tmp)
        self.assertIn("R (Rot): L=-36.886600  |  V=-38.583300", text)
        self.assertIn("R (Rot): L=19.923000  |  V=20.874900", text)
        self.assertIn("R (Rot): L=-4.079200  |  V=-3.877900", text)
        self.assertEqual(text.count("R (Rot):"), 10)


class TestMethyloxiraneLog(_Methyloxirane, unittest.TestCase):
    files = (MO_LOG,)
    opened = "methyloxirane_td.log"

    def test_labels_and_transitions(self):
        self.assertEqual({s["label"] for s in self.states.values()}, {"Singlet-A"})
        self.assertEqual(self.states[1]["transitions"], ["16 -> 17 (coeff: 0.69771)"])

    def test_link1_shows_the_td_step(self):
        jobs = self.data["jobs"]
        self.assertEqual([j["index"] for j in jobs], [1, 2])
        self.assertEqual([j["n_excited_states"] for j in jobs], [0, 10])
        self.assertTrue(jobs[0]["optimized"])
        self.assertIn("TD(NStates=10)", jobs[1]["keywords"])
        self.assertEqual([j["scf_energy"] for j in jobs], [-192.965264632] * 2)
        self.assertEqual(self.data["coords"][0], [-1.51128, 0.105133, -0.146685])
        occupied = [o for o in self.data["orbital_energies"] if o["occ"]]
        self.assertEqual(len(occupied), 16)
        self.assertAlmostEqual(occupied[-1]["energy_eh"], -0.26823, places=5)
        lumo = self.data["orbital_energies"][16]
        self.assertAlmostEqual(lumo["energy_eh"], 0.06607, places=5)

    def test_summary(self):
        lines = CLI.summary_lines("methyloxirane_td.log", self.data)
        self.assertIn("SCF energy:  -192.9652646320 Eh", lines)
        self.assertIn("Excited:     10 states", lines)
        self.assertIn("Optimised:   converged", lines)


class TestMethyloxiraneCheckpoint(_Methyloxirane, unittest.TestCase):
    files = (MO_FCHK,)
    opened = "methyloxirane_td.fchk"
    from_log = False

    def test_the_link1_geometry(self):
        self.assertAlmostEqual(self.data["coords"][0][0], -1.51128, places=5)
        self.assertAlmostEqual(self.data["coords"][0][2], -0.146685, places=5)


class TestMethyloxiraneLogWithCheckpoint(TestMethyloxiraneLog):
    files = (MO_LOG, MO_FCHK)

    def test_orbitals_come_from_the_checkpoint(self):
        self.assertEqual(len(self.data["mo_coeffs"]), 86)
        self.assertTrue(self.data["fchk_path"].endswith("methyloxirane_td.fchk"))


class _Formaldehyde(_Job):
    source = H2CO_DIR
    from_log = True

    def test_twelve_states_with_their_multiplicity(self):
        self.assertEqual(sorted(self.states), list(range(1, 13)))
        for state, _, mult, *_ in H2CO_STATES:
            with self.subTest(state=state):
                self.assertEqual(self.states[state]["mult"], mult)

    def test_energies_and_oscillator_strengths(self):
        for state, label, _, ev, nm, f_len, f_vel in H2CO_STATES:
            got = self.states[state]
            with self.subTest(state=state):
                if self.from_log:
                    self.assertEqual(got["label"], label)
                    self.assertEqual(
                        (
                            got["energy_ev"],
                            got["energy_nm"],
                            got["osc_len"],
                            got["osc_vel"],
                        ),
                        (ev, nm, f_len, f_vel),
                    )
                else:
                    self.assertAlmostEqual(got["energy_ev"], ev, delta=FCHK_EV)
                    self.assertAlmostEqual(got["energy_nm"], nm, delta=FCHK_NM)
                    self.assertAlmostEqual(got["osc_len"], f_len, delta=FCHK_F)
                    self.assertAlmostEqual(got["osc_vel"], f_vel, delta=FCHK_F)

    def test_rotatory_strengths_are_zero(self):
        for state in self.states.values():
            self.assertEqual((abs(state["rot_len"]), abs(state["rot_vel"])), (0.0, 0.0))

    def test_the_window_gets_the_six_singlets(self):
        self.assertEqual([s["state"] for s in self.dialog.excitations], H2CO_SINGLETS)

    def test_summary_counts_both_multiplicities(self):
        lines = CLI.summary_lines(self.opened, self.data)
        self.assertIn("Excited:     12 states (6 mult 1, 6 mult 3)", lines)

    def test_absorption_sticks(self):
        set_mode(self.dialog, False, 0)
        rows = stick_rows(self.dialog, self.tmp)
        self.assertEqual(
            rows[0], ["Wavelength (nm)", "f (osc)", "State", "Multiplicity", "Label"]
        )
        self.assertEqual(
            [r[2:4] for r in rows[1:]], [[s, "1"] for s in ("12", "10", "7", "6")]
        )
        got = [(float(x), float(y)) for x, y, *_ in rows[1:]]
        expected = [
            (113.11, 0.4365),
            (130.47, 0.0005),
            (136.41, 0.0015),
            (150.98, 0.1418),
        ]
        self.assertEqual(len(got), len(expected))
        for (x, y), (nm, f) in zip(got, expected):
            self.assertAlmostEqual(x, nm, delta=FCHK_NM)
            self.assertAlmostEqual(y, f, delta=FCHK_F)

    def test_cd_has_no_sticks(self):
        set_mode(self.dialog, True, 0)
        self.assertIsNone(stick_rows(self.dialog, self.tmp))

    def _label(self, state):
        """The label a state shows: as printed in the log, none from a checkpoint."""
        if not self.from_log:
            return ""
        return next(row[1] for row in H2CO_STATES if row[0] == state)

    def test_the_states_selector_defaults_to_the_singlets(self):
        combo = self.dialog.combo_states
        self.assertEqual(
            [combo.itemText(k) for k in range(combo.count())],
            ["Singlets (6)", "Triplets (6)", "All states (12)"],
        )
        self.assertEqual(combo.currentIndex(), 0)

    def test_the_triplets_can_be_shown(self):
        choose_states(self.dialog, 1)
        triplets = [row[0] for row in H2CO_STATES if row[2] == 3]
        self.assertEqual([s["state"] for s in self.dialog.excitations], triplets)
        picker = self.dialog.combo_state
        self.assertEqual(picker.count(), 7)
        title = f"State 1 ({self._label(1) or 'Triplet'})  3.236"
        self.assertTrue(picker.itemText(1).startswith(title), picker.itemText(1))

    def test_every_state_can_be_shown(self):
        choose_states(self.dialog, 2)
        self.assertEqual(
            [s["state"] for s in self.dialog.excitations], list(range(1, 13))
        )
        self.assertEqual(self.dialog.combo_state.count(), 13)

    def test_info_panel_of_a_triplet(self):
        choose_states(self.dialog, 1)
        self.dialog.combo_state.setCurrentIndex(1)
        self.dialog.on_state_picked()
        title = f"Excited State 1 ({self._label(1) or 'Triplet'})"
        self.assertEqual(self.dialog._lbl_state.text(), title)
        texts = panel_texts(self.dialog, self.dialog._current_item)
        self.assertEqual(texts[texts.index("Multiplicity:") + 1], "3 (Triplet)")
        self.assertIn("3.2360 eV", texts)
        self.assertIn("383.14 nm", texts)

    def test_a_click_on_the_spectrum_moves_the_state_picker(self):
        choose_states(self.dialog, 2)
        clicked = next(
            s for s in self.dialog.spectrum.data_list if s["state"] == 8
        )  # a copy of the state, as the spectrum emits it
        self.dialog.on_spectrum_click(clicked)
        picker = self.dialog.combo_state
        self.assertTrue(picker.currentText().startswith("State 8 ("))
        self.dialog.on_spectrum_click(None)
        self.assertEqual(picker.currentIndex(), 0)

    def test_triplet_sticks_list_each_triplet_with_zero_strength(self):
        choose_states(self.dialog, 1)
        set_mode(self.dialog, False, 0)
        rows = stick_rows(self.dialog, self.tmp)
        self.assertEqual(rows[0][2:], ["State", "Multiplicity", "Label"])
        expected = sorted(
            (row for row in H2CO_STATES if row[2] == 3), key=lambda row: row[4]
        )
        self.assertEqual(
            [r[2:] for r in rows[1:]],
            [[str(row[0]), "3", self._label(row[0])] for row in expected],
        )
        for got, row in zip(rows[1:], expected):
            self.assertAlmostEqual(float(got[0]), row[4], delta=FCHK_NM)
            self.assertAlmostEqual(float(got[1]), 0.0, delta=1e-12)

    def test_all_states_sticks_have_twelve_rows_with_multiplicity(self):
        choose_states(self.dialog, 2)
        set_mode(self.dialog, False, 1)
        rows = stick_rows(self.dialog, self.tmp)
        by_state = {int(r[2]): r for r in rows[1:]}
        self.assertEqual(sorted(by_state), list(range(1, 13)))
        for state, _label, mult, _ev, _nm, _f_len, f_vel in H2CO_STATES:
            with self.subTest(state=state):
                self.assertEqual(by_state[state][3], str(mult))
                self.assertEqual(by_state[state][4], self._label(state))
                self.assertAlmostEqual(float(by_state[state][1]), f_vel, delta=FCHK_F)

    def test_showing_the_triplets_leaves_the_absorption_curve_alone(self):
        for gauge in (0, 1):
            with self.subTest(gauge=gauge):
                choose_states(self.dialog, 0)
                set_mode(self.dialog, False, gauge)
                singlets = curve_rows(self.dialog, self.tmp)
                choose_states(self.dialog, 2)
                set_mode(self.dialog, False, gauge)
                self.assertEqual(curve_rows(self.dialog, self.tmp), singlets)

    def test_report_of_every_state_names_each_one(self):
        choose_states(self.dialog, 2)
        text = report_text(self.dialog, self.tmp)
        self.assertEqual(text.count("STATE "), 12)
        for state, _label, mult, *_ in H2CO_STATES:
            with self.subTest(state=state):
                name = "Singlet (1)" if mult == 1 else "Triplet (3)"
                line = f"  State  : {name}  {self._label(state)}".rstrip()
                self.assertIn(f"STATE {state:>3}  ---", text)
                block = text.split(f"STATE {state:>3}  ")[1].split("\n")[1]
                self.assertEqual(block, line)


class TestFormaldehydeLog(_Formaldehyde, unittest.TestCase):
    files = (H2CO_LOG,)
    opened = H2CO_LOG

    def test_scf_energy(self):
        self.assertEqual(self.data["scf_energy"], -114.415318926)


class TestFormaldehydeCheckpoint(_Formaldehyde, unittest.TestCase):
    files = (H2CO_FCHK,)
    opened = H2CO_FCHK
    from_log = False


class TestFormaldehydeLogWithCheckpoint(TestFormaldehydeLog):
    files = (H2CO_LOG, H2CO_FCHK)


if __name__ == "__main__":
    unittest.main()
