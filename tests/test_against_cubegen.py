"""What the plugin computes itself, against the same quantity written by Gaussian's cubegen.

Electron density, spin density and electrostatic potential are compared at every one of
the 1,728 points of each cube file, once from the orbitals of the formatted checkpoint
and once from those printed in the log. The jobs in sample_outputs/cubegen
(xz-compressed) were run with Gaussian 16; the cubes were made by its cubegen from the
same checkpoint, with FDensity and FSpin because Density and Spin leave out the core
orbitals. The log prints five decimals per coefficient and the cube files six
significant digits, which sets the tolerances.
"""

import lzma
import os
import sys
import unittest
from unittest.mock import MagicMock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "cubegen")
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
    values = np.array(" ".join(lines[6 + int(count) :]).split(), dtype=float)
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

    def test_spin_density_without_a_beta_set_is_refused(self):
        """ROHF has one set; summing it would show the electron density."""
        data = self.parsers["o2", "fchk"].data
        with self.assertRaises(self.density.IncompleteOrbitalsError):
            self.density.occupied_orbitals(
                data["mo_coeffs"], data["orbital_energies"], True
            )


if __name__ == "__main__":
    unittest.main()
