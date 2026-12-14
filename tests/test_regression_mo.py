"""Regressions from a re-verification of the MO code against Gaussian's conventions.

* The pure d(x^2-y^2) function carried a 6-digit sqrt(3)/2 and was not unit norm.
* Orbitals from every checkpoint sample, pure g included, are orthonormal to the
  precision the file stores over the engine's own basis functions.
* The engine's d, f and g functions are the standard real solid harmonics in
  Gaussian's order 0, +1, -1, +2, -2, ... with no extra signs.
* The MO table converts Hartree to eV with CODATA.
* The orbital energy diagram identifies a level by its orbital number, so a
  partial MO table (Pop=Regular prints from HOMO-4) opens the right cube.
* Every MO number shown, and every cube file name, is Gaussian's (from 1); a
  cube named from 0 by 1.8.0 or earlier is not taken for the orbital its name
  now means.
"""

import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_fchk as _fchk_tests
import test_mo_orthonormality as _overlap

try:
    from scipy import special as _special
except ImportError:
    _special = None

M = gui_harness.load_isolated("mo_analysis")
E = gui_harness.load_isolated("energy_diag")

# fchk.py and the MO dialog share this Bohr (utils.BOHR_TO_ANGSTROM, mo_engine's
# value), so dividing by it gives back the checkpoint's own coordinates.
_FCHK_BOHR = 0.529177249


def _engine(shells):
    return _overlap.ENGINE.BasisSetEngine(shells)


class TestSphericalFunctionsAreUnitNorm(unittest.TestCase):
    def test_every_pure_d_f_g_function_has_unit_angular_norm(self):
        engine = _engine([])
        for l in (2, 3, 4):
            for k, comps in enumerate(engine.basis_definitions[l]):
                norm = sum(
                    wa * wb * engine._angular_overlap(a, b)
                    for wa, a in comps
                    for wb, b in comps
                )
                with self.subTest(l=l, component=k):
                    self.assertAlmostEqual(norm, 1.0, delta=1e-12)


def _real_solid_harmonic(l, m, polar, azimuth):
    """Standard real Y_lm without the Condon-Shortley phase, unit-normalized."""
    if hasattr(_special, "sph_harm_y"):
        y = _special.sph_harm_y(l, abs(m), polar, azimuth)
    else:
        y = _special.sph_harm(abs(m), l, azimuth, polar)
    if m == 0:
        return y.real
    sign = (-1) ** m  # scipy includes the Condon-Shortley phase
    return np.sqrt(2) * sign * (y.real if m > 0 else y.imag)


@unittest.skipIf(_special is None, "scipy is required for Y_lm")
class TestPureFunctionsAreGaussiansRealHarmonics(unittest.TestCase):
    def test_components_follow_gaussians_order_and_sign(self):
        rng = np.random.default_rng(7)
        polar = np.arccos(rng.uniform(-1, 1, 40))
        azimuth = rng.uniform(0, 2 * np.pi, 40)
        points = np.c_[
            np.sin(polar) * np.cos(azimuth),
            np.sin(polar) * np.sin(azimuth),
            np.cos(polar),
        ]
        for l in (2, 3, 4):
            engine = _engine(
                [
                    {
                        "type": l,
                        "center": np.zeros(3),
                        "exps": np.array([0.8]),
                        "coeffs": np.array([1.0]),
                        "cartesian": False,
                    }
                ]
            )
            ms = [0] + [s * m for m in range(1, l + 1) for s in (1, -1)]
            ratios = []
            for k, m in enumerate(ms):
                coeffs = np.zeros(2 * l + 1)
                coeffs[k] = 1.0
                value = engine.evaluate_mo_on_grid(0, points, coeffs)
                reference = _real_solid_harmonic(l, m, polar, azimuth)
                mask = np.abs(reference) > 1e-3
                ratios.append(value[mask] / reference[mask])
            ratios = np.concatenate(ratios)
            with self.subTest(l=l):
                self.assertGreater(ratios.min(), 0.0)
                self.assertAlmostEqual(ratios.max() / ratios.min(), 1.0, delta=1e-10)


class TestCheckpointOrbitalsAreExactlyOrthonormal(unittest.TestCase):
    """C^T S C over every orbital the checkpoint holds, with analytic overlaps."""

    def _deviation(self, name):
        data = _fchk_tests._fchk(name).data
        shells = [
            {
                "type": s["l"],
                "center": np.array(s["origin"], float) / _FCHK_BOHR,
                "exps": np.array(s["exps"], float),
                "coeffs": np.array(s["coeffs"], float),
                "cartesian": bool(s["cartesian"]),
            }
            for s in data["basis_set_shells"]
        ]
        engine = _engine(shells)
        overlap = _overlap._overlap_matrix(_overlap._basis_functions(engine))
        worst = 0.0
        mos = list(data["mo_coeffs"].values())
        for spin in {mo["spin"] for mo in mos}:
            c = np.array(
                [
                    _overlap.canonical_coefficients(engine, _overlap._coefficients(mo))
                    for mo in mos
                    if mo["spin"] == spin
                ]
            ).T
            self.assertEqual(c.shape[0], engine.n_basis)
            worst = max(worst, np.abs(c.T @ overlap @ c - np.eye(c.shape[1])).max())
        return worst

    def test_samples(self):
        for name in (
            "water_fk_plain",  # SP shells, 6D
            "h2co_fk_5d7f",  # pure d and f
            "h2co_fk_cart",  # Cartesian d and f
            "water_fk_pvqz",  # pure g
            "o2_fk_uhf",
            "o2_fk_rohf",
        ):
            with self.subTest(sample=name):
                self.assertLess(self._deviation(name), 3e-7)


def _host(tmp, mos):
    host = MagicMock()
    host.parser.filename = os.path.join(tmp, "job.out")
    host.parser.data = {"mo_coeffs": mos}
    host.file_path = host.parser.filename
    return host


class _DialogCase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = self._tmp.name
        self.addCleanup(self._tmp.cleanup)
        saved = M.__file__
        M.__file__ = os.path.join(self.tmp, "mo_analysis.py")
        self.addCleanup(lambda: setattr(M, "__file__", saved))

    def _dialog(self, mos):
        host = _host(self.tmp, mos)
        dlg = M.MODialog(host, mos, result_dir=self.tmp)
        dlg.parent_dlg = host
        dlg.settings_file = os.path.join(self.tmp, "settings.json")
        return dlg


class TestMoTableUsesCodata(_DialogCase):
    def test_oxygen_1s_in_ev(self):
        mos = {
            "0_restricted": {
                "id": 0,
                "energy": -19.13605,
                "occ": 2.0,
                "spin": "restricted",
            }
        }
        tree = self._dialog(mos).tree
        self.assertEqual(tree.topLevelItem(0).text(3), "-520.718")


class _Rect:
    def __init__(self, x, y, w, h):
        self._x, self._y, self._w, self._h = x, y, w, h

    def center(self):
        point = MagicMock()
        point.y.return_value = self._y + self._h // 2
        return point


def _partial_table():
    """Pop=Regular: orbitals 5-14 (0-based 4-13) of a 9-orbital closed shell."""
    return {
        f"{i}_restricted": {
            "id": i,
            "energy": -1.0 + 0.1 * i,
            "occ": 2.0 if i < 9 else 0.0,
            "spin": "restricted",
            "coeffs": [{"coeff": 1.0}],
        }
        for i in range(4, 14)
    }


class TestDiagramOfAPartialTable(_DialogCase):
    def _diagram(self, dlg):
        with patch.object(M, "EnergyDiagramDialog") as factory:
            dlg.show_mo_diagram()
        data = factory.call_args.args[0]
        diagram = E.EnergyDiagramDialog(data, parent=dlg, result_dir=self.tmp)
        diagram.width = lambda: 500
        diagram.height = lambda: 600
        diagram.unit_combo = MagicMock()
        diagram.unit_combo.currentText.return_value = "eV"
        diagram.status_label = MagicMock()
        diagram.parent = lambda: dlg
        diagram.current_min, diagram.current_max = -1.0, 1.0
        with patch.object(E, "QRect", _Rect):
            diagram.paintEvent(object())
        return diagram

    def test_levels_carry_their_orbital_numbers(self):
        diagram = self._diagram(self._dialog(_partial_table()))
        numbers = {label: index for _r, index, label, _s in diagram.hit_zones}
        self.assertEqual(numbers["HOMO"], 8)
        self.assertEqual(numbers["LUMO"], 9)
        self.assertEqual(numbers["HOMO-4"], 4)

    def test_the_homo_level_opens_the_homos_cube(self):
        dlg = self._dialog(_partial_table())
        cubes = os.path.join(self.tmp, "job_cubes")
        os.makedirs(cubes)
        # Ids 4 and 8 are Gaussian's MOs 5 and 9.
        for number in (5, 9):
            with open(os.path.join(cubes, f"job_MO_{number}.cube"), "w") as fh:
                fh.write("cube")
        diagram = self._diagram(dlg)
        homo = next(z for z in diagram.hit_zones if z[2] == "HOMO")
        with patch.object(dlg, "show_cube") as show:
            diagram.try_load_cube(homo[1], homo[2], homo[3])
        show.assert_called_once_with(os.path.join(cubes, "job_MO_9.cube"))

    def test_generating_from_the_diagram_picks_that_orbital(self):
        dlg = self._dialog(_partial_table())
        with patch.object(dlg, "visualize_selected_mos") as visualize:
            dlg.generate_specific_orbital(8, "HOMO")
        visualize.assert_called_once()
        current = dlg.tree.currentItem()
        self.assertEqual(current.data(0, M.Qt.ItemDataRole.UserRole), "8_restricted")


def _cube(path, number, spin="restricted"):
    """A cube whose comment names orbital *number*, as CalcWorker writes it."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"Gaussian Result Analyzer Cube File: MO {number}_{spin}\n")
    return path


class TestOrbitalNumbersAreGaussians(_DialogCase):
    """Ids 4-13 of _partial_table are Gaussian's MOs 5-14; HOMO is id 8, MO 9."""

    def _row(self, dlg, text):
        tree = dlg.tree
        for i in range(tree.topLevelItemCount()):
            if tree.topLevelItem(i).text(0) == text:
                return tree.topLevelItem(i)
        raise AssertionError(f"no row {text}")

    def test_the_tree_shows_gaussians_numbers(self):
        dlg = self._dialog(_partial_table())
        homo = self._row(dlg, "9")
        self.assertEqual(homo.text(1), "HOMO")
        self.assertEqual(homo.data(0, M.Qt.ItemDataRole.UserRole), "8_restricted")
        texts = {
            dlg.tree.topLevelItem(i).text(0)
            for i in range(dlg.tree.topLevelItemCount())
        }
        self.assertEqual(texts, {str(n) for n in range(5, 15)})

    def test_unrestricted_rows_keep_their_spin_tags(self):
        mos = {
            f"{i}_{spin}": {"id": i, "energy": -0.5 + i, "occ": occ, "spin": spin}
            for spin, occs in (("alpha", (1.0, 0.0)), ("beta", (0.0, 0.0)))
            for i, occ in enumerate(occs)
        }
        dlg = self._dialog(mos)
        self.assertEqual(self._row(dlg, "1 (a)").text(1), "HOMO")
        self.assertEqual(
            self._row(dlg, "2 (b)").data(0, M.Qt.ItemDataRole.UserRole), "1_beta"
        )

    def test_the_cube_is_named_with_gaussians_number(self):
        dlg = self._dialog(_partial_table())
        path = dlg.get_cube_path(self._row(dlg, "9").text(0))
        self.assertEqual(os.path.basename(path), "job_MO_9.cube")

    def test_a_cube_with_its_own_number_is_reused(self):
        dlg = self._dialog(_partial_table())
        path = _cube(os.path.join(self.tmp, "job_cubes", "job_MO_9.cube"), 9)
        self.assertEqual(dlg.cached_cube_path("9"), path)
        with patch.object(dlg, "show_cube") as show:
            dlg.on_item_changed(self._row(dlg, "9"), None)
        show.assert_called_once_with(path)

    def test_a_cube_named_from_0_is_not_shown_for_the_row(self):
        # 1.8.0 wrote id 9 (Gaussian's MO 10, comment "MO 10") as job_MO_9.cube.
        _cube(os.path.join(self.tmp, "job_cubes", "job_MO_9.cube"), 10)
        dlg = self._dialog(_partial_table())
        self.assertIsNone(dlg.cached_cube_path("9"))
        self.assertEqual(self._row(dlg, "9").backgrounds, {})
        with patch.object(dlg, "show_cube") as show:
            dlg.on_item_changed(self._row(dlg, "9"), None)
        show.assert_not_called()
        self.assertIn("another orbital", dlg.describe_cached_cube(self._row(dlg, "9")))

    def test_a_cube_named_from_0_is_regenerated_in_place(self):
        dlg = self._dialog(_partial_table())
        dlg.parent_dlg.parser.data.update({"atoms": ["H"], "coords": [(0.0, 0.0, 0.0)]})
        stale = _cube(os.path.join(self.tmp, "job_cubes", "job_MO_9.cube"), 10)
        engine = MagicMock()
        engine.n_basis = 1
        for name, value in (
            ("connect_queued", MagicMock()),
            ("_RUNNING_WORKERS", set()),
        ):
            patcher = patch.object(M, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        with patch.object(dlg, "get_engine", return_value=engine):
            with patch.object(M, "CalcWorker") as worker:
                with patch.object(dlg, "show_cube") as show:
                    dlg._generate_single_mo("8_restricted")
        show.assert_not_called()
        worker.assert_called_once()
        self.assertEqual(worker.call_args.args[1], "8_restricted")
        self.assertEqual(worker.call_args.args[-1], stale)

    def test_a_missing_orbital_is_reported_by_gaussians_number(self):
        dlg = self._dialog(_partial_table())
        with patch.object(M.QMessageBox, "warning") as warn:
            dlg.generate_specific_orbital(40, "LUMO+31")
        self.assertIn("MO 41", warn.call_args.args[2])


class TestDiagramNumbersAreGaussians(_DialogCase):
    _diagram = TestDiagramOfAPartialTable._diagram

    def test_the_tooltip_shows_gaussians_number(self):
        diagram = self._diagram(self._dialog(_partial_table()))
        homo = next(z for z in diagram.hit_zones if z[2] == "HOMO")
        event = MagicMock()
        event.position.return_value.toPoint.return_value = "inside"
        homo[0].contains = lambda point: point == "inside"
        diagram.hit_zones = [homo]
        diagram.dragging = False
        with patch.object(E.QToolTip, "showText") as tip:
            diagram.mouseMoveEvent(event)
        self.assertEqual(tip.call_args.args[1], "MO 9\nHOMO")

    def test_a_cube_named_from_0_is_skipped(self):
        dlg = self._dialog(_partial_table())
        cubes = os.path.join(self.tmp, "job_cubes")
        # 1.8.0's job_MO_9.cube is Gaussian's MO 10; the HOMO is MO 9.
        _cube(os.path.join(cubes, "job_MO_9.cube"), 10)
        diagram = self._diagram(dlg)
        homo = next(z for z in diagram.hit_zones if z[2] == "HOMO")
        no = E.QMessageBox.StandardButton.No
        with patch.object(E.QMessageBox, "question", return_value=no) as ask:
            with patch.object(dlg, "show_cube") as show:
                diagram.try_load_cube(homo[1], homo[2], homo[3])
        show.assert_not_called()
        self.assertIn("HOMO (MO 9)", ask.call_args.args[2])


if __name__ == "__main__":
    unittest.main()
