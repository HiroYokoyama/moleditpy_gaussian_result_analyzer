"""What the plugin computes itself, against the same quantity written by Gaussian's cubegen.

Electron density, spin density and electrostatic potential are compared at every one of
the 1,728 points of each cube file, once from the orbitals of the formatted checkpoint
and once from those printed in the log. The jobs in sample_outputs/program_grids
(xz-compressed) were run with Gaussian 16; the cubes were made by its cubegen from the
same checkpoint, with FDensity and FSpin because Density and Spin leave out the core
orbitals. The log prints five decimals per coefficient and the cube files six
significant digits, which sets the tolerances. Natural transition orbitals are compared
in the same way, one by one, with cubegen's MO, AMO and BMO.
"""

import lzma
import os
import re
import sys
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "program_grids")
BOHR = 0.529177210903

#: Job: (electrons, unpaired electrons or None without separate beta orbitals)
SYSTEMS = {
    "h2co": (16, None),
    "nh2": (9, 1),
    "feo": (34, 4),  # f functions on a transition metal
    "agcl": (36, None),  # effective core potential
    "oh": (9, 1),  # Cartesian d and f functions
    "o2": (16, None),  # ROHF triplet
}


#: Source: (relative and absolute density, spin density, potential) in atomic units.
LIMITS = {"fchk": (2e-5, 2e-8, 3e-6, 1e-6), "out": (6e-5, 6e-8, 1e-5, 1e-4)}


#: Cube of a transition orbital: (job in result_tables, key of the orbital)
TRANSITION = {
    "nto_rhf.hole": ("nto_rhf", "7_restricted"),
    "nto_rhf.electron": ("nto_rhf", "8_restricted"),
    "nto_state3.hole": ("nto_state3", "7_restricted"),
    "nto_state3.electron": ("nto_state3", "8_restricted"),
    "nto_uhf.a5": ("nto_uhf", "4_alpha"),
    "nto_uhf.a6": ("nto_uhf", "5_alpha"),
    "nto_uhf.b4": ("nto_uhf", "3_beta"),
    "nto_uhf.b5": ("nto_uhf", "4_beta"),
}


#: The grid asked of cubegen for them; its header rounds it to 5e-6 Bohr.
GRID = (
    np.array([-4.0, -4.2, -4.4])
    + np.indices((12, 12, 12)).reshape(3, -1).T * np.array([0.7, 0.71, 0.83])
) / BOHR


def _read(name):
    with lzma.open(os.path.join(FOLDER, name + ".xz"), "rt", encoding="utf-8") as fh:
        return fh.read()


def _cube(text):
    """(points in Bohr, values, volume element) of a cube file."""
    lines = text.split("\n")
    count, *origin = lines[2].split()
    axes = [line.split() for line in lines[3:6]]
    shape = [int(a[0]) for a in axes]
    steps = np.array([[float(x) for x in a[1:4]] for a in axes])
    # A cube of an orbital has a negative count and a line with its number.
    first = 6 + abs(int(count)) + (int(count) < 0)
    values = np.array(" ".join(lines[first:]).split(), dtype=float)
    points = np.array(origin[:3], dtype=float) + (
        np.indices(shape).reshape(3, -1).T @ steps
    )
    if len(values) != len(points):
        raise AssertionError("incomplete cube file")
    return points, values, abs(np.linalg.det(steps))


class TestAgainstCubegen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mo = gui_harness.load_isolated("mo_analysis")
        cls.density = gui_harness.load_isolated("density")
        cls.esp = gui_harness.load_isolated("esp")
        cls.parsers = {}
        for name in SYSTEMS:
            for source in ("fchk", "out"):
                parser = load_standalone_parser("cubegen").GaussianParser()
                text = _read(f"{name}.{source}")
                if source == "fchk":
                    parser.load_fchk(text, name + ".fchk")
                else:
                    parser.load_from_memory(text, name + ".out")
                cls.parsers[name, source] = parser

    def _orbitals(self, parser, spin=False):
        """(engine of the orbital window, coefficient matrix, weights)."""
        dialog = self.mo.MODialog.__new__(self.mo.MODialog)
        dialog.parent_dlg = MagicMock()
        dialog.parent_dlg.parser = parser
        engine = self.mo.MODialog.get_engine(dialog)
        rows, weights = self.density.occupied_orbitals(
            parser.data["mo_coeffs"], parser.data["orbital_energies"], spin
        )
        matrix = np.column_stack(
            [self.mo.canonical_mo_coeffs(engine, row) for row in rows]
        )
        return engine, matrix, weights

    def _compare_density(self, name, source, kind, electrons):
        engine, matrix, weights = self._orbitals(
            self.parsers[name, source], kind == "spin"
        )
        self.assertAlmostEqual(sum(weights), electrons, 6)
        points, expected, volume = _cube(_read(f"{name}.{kind}.cube"))
        self.assertEqual(len(points), 1728)
        found = self.density.DensityEngine(engine, matrix, weights).evaluate_mo_on_grid(
            "", points
        )
        difference = np.abs(found - expected)
        if kind == "density":
            large = expected > 1e-3
            relative = (difference[large] / expected[large]).max()
            self.assertLess(relative, LIMITS[source][0])
            self.assertLess(difference[~large].max(), LIMITS[source][1])
        else:
            self.assertLess(difference.max(), LIMITS[source][2])
        self.assertLess(abs(found.sum() - expected.sum()) * volume, 5e-4)

    def test_occupied_orbitals_are_normalised(self):
        """Every shell type, contraction and position enters the overlap."""
        for key, parser in self.parsers.items():
            engine, matrix, _weights = self._orbitals(parser)
            with self.subTest(job=key):
                norms = self.density.orbital_norms(engine, matrix)
                self.assertLess(np.abs(norms - 1.0).max(), 1e-4)

    def test_orbitals_that_do_not_fit_basis_or_structure_are_found(self):
        """PM6 uses an orthogonalised basis; Gaussian's scan checkpoint mixes points."""
        folder = os.path.join(HERE, "sample_outputs", "job_outputs")
        for name in ("water_pm6_optfreq.fchk", "water_mp2_rigidscan.fchk"):
            parser = load_standalone_parser("norms").GaussianParser()
            with open(os.path.join(folder, name), encoding="utf-8") as fh:
                parser.load_fchk(fh.read(), name)
            engine, matrix, _weights = self._orbitals(parser)
            with self.subTest(job=name):
                norms = self.density.orbital_norms(engine, matrix)
                self.assertGreater(np.abs(norms - 1.0).max(), 0.3)

    def test_the_orbital_window_announces_such_orbitals_once(self):
        folder = os.path.join(HERE, "sample_outputs", "job_outputs")
        for name, expected in (("water_mp2_rigidscan.fchk", 1), (None, 0)):
            parser = self.parsers["h2co", "fchk"]
            if name:
                parser = load_standalone_parser("norms").GaussianParser()
                with open(os.path.join(folder, name), encoding="utf-8") as fh:
                    parser.load_fchk(fh.read(), name)
            engine, matrix, _weights = self._orbitals(parser)
            dialog = self.mo.MODialog.__new__(self.mo.MODialog)
            tasks = [("k", "id", engine, column, "path") for column in matrix.T]
            with self.subTest(job=name):
                with patch.object(self.mo.QMessageBox, "warning") as warning:
                    dialog._check_norms(tasks)
                    dialog._check_norms(tasks)
                self.assertEqual(warning.call_count, expected)

    def test_orbitals_missing_from_a_log_are_noticed(self):
        """A few orbitals only, a cut table, and an alpha set without its beta one."""
        h2co, nh2 = _read("h2co.out"), _read("nh2.out")
        start = h2co.index("Molecular Orbital Coefficients:")
        start = h2co.index("\n", start) + 1
        block = re.search(r"\n +6 +7 +8 +9 +10\n", h2co[start:]).start() + start + 1
        partial = {
            "h2co, first block missing": h2co[:start] + h2co[block:],
            "h2co, cut after the first block": h2co[:block],
            "nh2, no beta set": nh2[
                : nh2.index("Beta Molecular Orbital Coefficients:")
            ],
        }
        for name, text in partial.items():
            parser = load_standalone_parser("partial").GaussianParser()
            parser.load_from_memory(text, "x.out")
            data = parser.data
            with self.subTest(case=name):
                self.assertTrue(data["mo_coeffs"])
                self.assertEqual(
                    sum(o["occ"] for o in data["orbital_energies"]),
                    16 if "h2co" in name else 9,
                )
                with self.assertRaises(self.density.IncompleteOrbitalsError):
                    self.density.occupied_orbitals(
                        data["mo_coeffs"], data["orbital_energies"]
                    )

    def test_electron_density_at_every_grid_point(self):
        for name, (electrons, _unpaired) in SYSTEMS.items():
            for source in ("fchk", "out"):
                with self.subTest(job=name, source=source):
                    self._compare_density(name, source, "density", electrons)

    def test_spin_density_at_every_grid_point(self):
        for name, (_electrons, unpaired) in SYSTEMS.items():
            if unpaired is None:
                continue
            for source in ("fchk", "out"):
                with self.subTest(job=name, source=source):
                    self._compare_density(name, source, "spin", unpaired)

    def test_electrostatic_potential_at_every_grid_point(self):
        for name in SYSTEMS:
            points, expected, _volume = _cube(_read(f"{name}.potential.cube"))
            for source in ("fchk", "out"):
                with self.subTest(job=name, source=source):
                    parser = self.parsers[name, source]
                    data = parser.data
                    engine, matrix, weights = self._orbitals(parser)
                    charges = data["nuclear_charges"]
                    self.assertAlmostEqual(sum(charges) - sum(weights), data["charge"])
                    potential = self.esp.ElectrostaticPotential(
                        engine,
                        matrix,
                        weights,
                        charges,
                        np.array(data["coords"]) / BOHR,
                    )
                    difference = np.abs(potential.evaluate(points) - expected)
                    # Close to a nucleus the six digits of its position count.
                    allowed = LIMITS[source][3] + 1e-5 * np.abs(expected)
                    self.assertLess((difference - allowed).max(), 0.0)

    def test_transition_orbitals_at_every_grid_point(self):
        """The sign of an orbital is arbitrary, but both read the same checkpoint."""
        for cube, (job, key) in TRANSITION.items():
            path = os.path.join(HERE, "sample_outputs", "result_tables", job + ".fchk")
            parser = gui_harness.load_isolated("loading").GaussianParser()
            with open(path, encoding="utf-8") as fh:
                parser.load_fchk(fh.read(), path)
            engine, _matrix, _weights = self._orbitals(parser)
            with self.subTest(cube):
                mo = parser.data["mo_coeffs"][key]
                _points, expected, _volume = _cube(_read(cube + ".cube"))
                column = self.mo.canonical_mo_coeffs(
                    engine, [c["coeff"] for c in mo["coeffs"]]
                )
                found = engine.evaluate_mo_on_grid("", GRID, column)
                self.assertLess(np.abs(found - expected).max(), 5.1e-7)

    def test_spin_density_without_a_beta_set_is_refused(self):
        """ROHF has one set; summing it would show the electron density."""
        data = self.parsers["o2", "fchk"].data
        with self.assertRaises(self.density.IncompleteOrbitalsError):
            self.density.occupied_orbitals(
                data["mo_coeffs"], data["orbital_energies"], True
            )


if __name__ == "__main__":
    unittest.main()
