"""Cartesian d and f functions (6D 10F) against Gaussian 16's own cubegen: H2O.

Reference job (tests/sample_outputs/mo_reference/gaussian_h2o_cart/): H2O,
B3LYP/cc-pVTZ 6D 10F, Gaussian 16 C.02, O-H 0.9572 A, H-O-H 104.52 deg. Every d
and f shell is Cartesian: 65 basis functions ("65 basis functions ... 65
cartesian basis functions" in the log) and 65 orbitals, with two d shells and
one f shell on O and one d shell on each H. h2o_cart.log (Pop=Full GFInput
IOp(6/7=3), put through tools/sanitize_gaussian_log.py) and h2o_cart.fchk are
stored gzip-compressed and unpacked into a temporary directory, so the file
loading sees the log alone, the checkpoint alone, or both side by side. The
three cubes were written by cubegen from the checkpoint on a 40x40x40 grid and
are stored gzip-compressed, byte for byte otherwise. Orbital numbers below are
Gaussian's (1-based): 5 is the HOMO, 6 the LUMO, and 49 the virtual with the
largest O f weight.

Measured when written (tolerances are in the tests):

(a) Functions. The log's MO table labels each d shell XX, YY, ZZ, XY, XZ, YZ
    and the f shell XXX, YYY, ZZZ, XYY, XXY, XXZ, XZZ, YZZ, YYZ, XYZ; the
    checkpoint reader gives the same 65 labels in the same order; the dialog
    permutes the f coefficients into the shared engine's canonical order
    (XXX, YYY, ZZZ, XXY, XXZ, XYY, YYZ, XZZ, YZZ, XYZ), and every function
    the engine builds is the monomial its canonical-order label names.
    The same 22 shells from the log's GFInput block and from the checkpoint:
    exponents identical, contraction coefficients within 1.1e-9 relative,
    centres within 4.6e-7 Angstrom.

(b) C^T S C over all 65 orbitals, analytic overlaps of the engine's own basis
    functions: checkpoint (alone, or beside the log) 4.7e-8, log alone 2.3e-5
    (five decimals).

(c) Log against checkpoint, orbital by orbital, same key: the same labels,
    coefficients within 5.0e-6, energies within 4.9e-6 Eh, the same
    occupations, no orbital with the opposite phase.

(d) MO 49 is the virtual with the most O f by squared coefficients: 0.829
    (h2o_cart_f_weights.txt), then 55 at 0.470. It carries XXX -0.299, XYY
    -0.706 and XZZ +1.018 on O, so it mixes the (3,0,0) and (1,2,0)
    topologies whose normalizations differ by sqrt(5).

(e) The MO dialog's own path (tree row -> _generate_single_mo -> CalcWorker's
    engine and coefficient vector -> evaluate_mo_on_grid) on all 64000 points
    of each cube. No sign freedom. max|diff|/max|cube|, relative L2 and
    1 - cosine; printed spacing 0.254910 (0.305891 for the LUMO), unrounded
    2|x0|/39 = 0.25490954 (0.30589144):

        row  label    from      printed                 unrounded
                                max     rel.L2  1-cos   max     rel.L2  1-cos
         5   HOMO     fchk      5.6e-5  2.0e-5  1.9e-10 1.1e-6  1.4e-6  9.5e-13
         6   LUMO     fchk      5.5e-5  9.6e-6  4.4e-11 2.7e-6  1.0e-6  4.9e-13
        49   LUMO+43  fchk      4.0e-5  3.5e-5  6.0e-10 2.1e-6  1.8e-6  1.6e-12
         5   HOMO     log       5.9e-5  2.0e-5  1.8e-10 8.3e-6  9.0e-6  3.6e-11
         6   LUMO     log       9.3e-5  2.0e-5  2.0e-10 4.0e-5  1.9e-5  1.8e-10
        49   LUMO+43  log       5.0e-5  4.0e-5  8.1e-10 1.5e-5  1.4e-5  1.0e-10

    The log with the checkpoint beside it gives the checkpoint's numbers. The
    neighbouring rows (4, 6 for the HOMO; 5, 7; 48, 50) give |cosine| below
    1e-15 and relative L2 1.40-1.42 against these cubes.

(f) Wrong conventions, applied to the coefficients each row hands the worker,
    on the unrounded grid (relative L2; cosine for MO 49):

        convention                               MO 5    MO 6    MO 49
        f in PySCF's order (XXX, XXY, XXZ, ...)  0.020   0.015   1.44 (0.29)
        XYY and XXY swapped                      0.022   1.0e-6  1.00 (0.60)
        every f component normalized as XXX      0.013   0.0047  0.57 (0.87)
        d in PySCF's order (XX, XY, XZ, ...)     0.032   0.35    0.74 (0.78)
        XY, XZ, YZ normalized as XX              0.011   0.0046  0.22 (0.977)

    Only MO 49 is far off for every one, which is why the test applies them
    to MO 49; MO 6 holds no XYY or XXY.

What the tests catch (each run against a scratch copy of the package with the
fault put back; the package itself was not changed). Every engine fault fails
on all three ways of opening the job:

- every Cartesian f component normalized as XXX in mo_engine: (b) 3.6 from
  the checkpoint; (e) all three rows, relative L2 0.013 (MO 5), 0.0047
  (MO 6), 0.57 (MO 49, cosine 0.87).
- XYY and XXY swapped in mo_engine's Cartesian f definitions: (a) the
  monomials of 10XYY and 10XXY; (b) 17; (e) MO 49 1.00 (cosine 0.60), MO 5
  0.022; MO 6 does not move.
- the Cartesian f definitions in PySCF's order: (a) eight f functions; (b)
  35; (e) MO 49 1.44, MO 5 0.020, MO 6 0.015.
- the Cartesian d definitions in PySCF's order: (a) every d shell; (b) 140;
  (e) MO 5 0.032, MO 6 0.35, MO 49 0.74.
- XY, XZ, YZ normalized as XX: (b) 1.6; (e) MO 49 0.22, MO 5 0.011, MO 6
  0.0046.
- the checkpoint reader's f labels in PySCF's order: (a) from the checkpoint
  and from log+checkpoint, and (c) from the log, function by function.
- the log reader not marking the f shell Cartesian: the log alone no longer
  opens in the MO dialog (IndexError, 62 functions for 65 coefficients).
- the checkpoint beside the log not attached: the note, (b) 2.3e-5 against
  2e-7, and the unrounded grids (the log's five decimals).
- orbital numbers shown from 0: the tree rows and (e); row "49" then draws
  MO 50.
"""

import gzip
import os
import re
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_mo_reference_gaussian as R

_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
    "gaussian_h2o_cart",
)
_LOG = "h2o_cart.log.gz"
_FCHK = "h2o_cart.fchk.gz"
# Gaussian's own orbital number -> cube file and the dialog's HOMO/LUMO label.
_CUBES = {
    5: ("h2o_cart_mo5.cube.gz", "HOMO"),
    6: ("h2o_cart_mo6.cube.gz", "LUMO"),
    49: ("h2o_cart_mo49.cube.gz", "LUMO+43"),
}
_N_BASIS = 65
_D_ORDER = ("XX", "YY", "ZZ", "XY", "XZ", "YZ")
_F_ORDER = ("XXX", "YYY", "ZZZ", "XYY", "XXY", "XXZ", "XZZ", "YZZ", "YYZ", "XYZ")
# The shared engine's canonical (GAMESS print) Cartesian f order, which the
# dialog permutes Gaussian's coefficients into; d is already canonical.
_F_ORDER_CANONICAL = (
    "XXX", "YYY", "ZZZ", "XXY", "XXZ", "XYY", "YYZ", "XZZ", "YZZ", "XYZ",
)
# Shells per atom as (l, cartesian): O 4s3p2d1f, H 3s2p1d (cc-pVTZ).
_O_SHELLS = [(0, False)] * 4 + [(1, False)] * 3 + [(2, True)] * 2 + [(3, True)]
_H_SHELLS = [(0, False)] * 3 + [(1, False)] * 2 + [(2, True)]

# Nine significant digits in the checkpoint, five decimals in the log.
_FCHK_CTSC = 2e-7
_LOG_CTSC = R._overlap._TOLERANCE
_GRID_COSINE = 1 - 1e-8
_FCHK_EXACT_REL_L2 = 5e-6
_FCHK_EXACT_MAX = 5e-6
# A wrong convention moves MO 49 at least this far (see (f)).
_WRONG_REL_L2 = 0.05


def _letters(label):
    return re.sub(r"^\d+", "", label)


def _wrong_order(coeffs, labels, order, new_order):
    """*coeffs* with every shell in *order* read as if it were in *new_order*."""
    out = np.array(coeffs, float)
    i = 0
    while i < len(labels):
        if _letters(labels[i]) == order[0]:
            block = out[i : i + len(order)].copy()
            names = [_letters(x) for x in labels[i : i + len(order)]]
            assert tuple(names) == order, names
            # An engine in new_order gives function k the monomial new_order[k].
            out[i : i + len(order)] = [block[new_order.index(n)] for n in order]
            i += len(order)
        else:
            i += 1
    return out


def _shared_norm(coeffs, labels, size):
    """*coeffs* as an engine using one normalization per shell would weight them.

    Gaussian normalizes each Cartesian component on its own, N(l,m,n) carrying
    1/sqrt((2l-1)!!(2m-1)!!(2n-1)!!); a shared XX/XXX normalization scales each
    component by N(size,0,0)/N(l,m,n).
    """
    double = {0: 1, 1: 1, 2: 3, 3: 15}
    out = np.array(coeffs, float)
    for i, label in enumerate(labels):
        letters = _letters(label)
        if len(letters) == size and set(letters) <= set("XYZ"):
            own = np.prod([double[letters.count(a)] for a in "XYZ"])
            out[i] *= np.sqrt(own / double[size])
    return out


class _Cartesian:
    """One way of opening the job, with the MO dialog over it."""

    files = ()
    opened = ""
    ctsc = _FCHK_CTSC
    grid_rel_l2 = R._GRID_REL_L2
    grid_max = R._GRID_MAX
    exact_rel_l2 = _FCHK_EXACT_REL_L2
    exact_max = _FCHK_EXACT_MAX

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        folder = R.unpack(_DIR, cls.files, os.path.join(cls._tmp.name, "job"))
        cls.parser = R._load(os.path.join(folder, cls.opened))
        cls.data = cls.parser.data
        cls.dialog = R.open_mo_dialog(cls.parser, cls._tmp.name)
        cls.rows = R.tree_rows(cls.dialog)
        numbers = sorted({m for n in _CUBES for m in (n - 1, n, n + 1)})
        cls.workers = {n: R.capture_worker(cls.dialog, str(n)) for n in numbers}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def _labels(self):
        return [c["orb"] for c in self.data["mo_coeffs"]["0_restricted"]["coeffs"]]

    def _canonical_labels(self):
        """The labels in the order the worker's coefficient vector carries them."""
        labels = self._labels()
        out = []
        i = 0
        while i < len(labels):
            if _letters(labels[i]) == _F_ORDER[0]:
                block = labels[i : i + len(_F_ORDER)]
                by_letters = {_letters(x): x for x in block}
                out.extend(by_letters[name] for name in _F_ORDER_CANONICAL)
                i += len(_F_ORDER)
            else:
                out.append(labels[i])
                i += 1
        return out

    def test_65_cartesian_functions_in_gaussians_order(self):
        self.assertEqual(len(self.data["mo_coeffs"]), _N_BASIS)
        shells = self.data["basis_set_shells"]
        self.assertEqual(
            [(s["atom_idx"], s["l"], s["cartesian"]) for s in shells],
            [(0, *s) for s in _O_SHELLS]
            + [(1, *s) for s in _H_SHELLS]
            + [(2, *s) for s in _H_SHELLS],
        )
        letters = [_letters(x) for x in self._labels()]
        self.assertEqual(len(letters), _N_BASIS)
        d_blocks = [
            tuple(letters[i : i + 6]) for i, x in enumerate(letters) if x == "XX"
        ]
        f_blocks = [
            tuple(letters[i : i + 10]) for i, x in enumerate(letters) if x == "XXX"
        ]
        self.assertEqual(d_blocks, [_D_ORDER] * 4)
        self.assertEqual(f_blocks, [_F_ORDER])
        for mo in self.data["mo_coeffs"].values():
            self.assertEqual(len(mo["coeffs"]), _N_BASIS)

    def test_the_engine_builds_the_monomial_each_label_names(self):
        engine = self.workers[5]["engine"]
        self.assertEqual(engine.n_basis, _N_BASIS)
        functions = []
        for shell in engine.shells:
            if shell.get("cartesian"):
                functions.extend(d for d in shell["defs"])
            else:
                functions.extend([None] * len(shell["defs"]))
        for label, definition in zip(self._canonical_labels(), functions):
            letters = _letters(label)
            if definition is None:
                self.assertIsNone(re.fullmatch("[XYZ]{2,3}", letters), label)
                continue
            with self.subTest(function=label):
                self.assertEqual(len(definition), 1)
                weight, powers = definition[0]
                self.assertEqual(weight, 1.0)
                self.assertEqual(powers, tuple(letters.count(a) for a in "XYZ"))

    def test_orthonormal(self):
        engine = self.workers[5]["engine"]
        deviation = R.ctsc_deviation(engine, self.data["mo_coeffs"].values())
        self.assertLess(deviation, self.ctsc)

    def test_ten_electrons_homo_5_lumo_6(self):
        occupied = sorted(
            mo["id"] for mo in self.data["mo_coeffs"].values() if mo["occ"]
        )
        self.assertEqual(occupied, [0, 1, 2, 3, 4])
        self.assertEqual(sum(mo["occ"] for mo in self.data["mo_coeffs"].values()), 10.0)
        self.assertEqual(len(self.rows), _N_BASIS)
        self.assertEqual(self.rows["5"], ("4_restricted", "HOMO", "2.00"))
        self.assertEqual(self.rows["6"], ("5_restricted", "LUMO", "0.00"))

    def test_the_tree_row_is_gaussians_orbital(self):
        for number, (_, label) in _CUBES.items():
            with self.subTest(mo=number):
                worker = self.workers[number]
                self.assertEqual(worker["key"], f"{number - 1}_restricted")
                self.assertEqual(worker["label"], label)
                self.assertEqual(
                    os.path.basename(worker["out_path"]), f"h2o_cart_MO_{number}.cube"
                )
                coeffs = R._overlap.canonical_coefficients(
                    worker["engine"],
                    [
                        c["coeff"]
                        for c in self.data["mo_coeffs"][worker["key"]]["coeffs"]
                    ],
                )
                np.testing.assert_array_equal(worker["coeffs"], coeffs)

    def test_the_written_cube_holds_the_parsed_orbital(self):
        """End to end: parse -> dialog -> CalcWorker -> cube file -> values."""
        worker = self.workers[49]
        out = worker["out_path"]
        self.addCleanup(lambda: os.path.exists(out) and os.remove(out))
        R.M.CalcWorker(
            worker["engine"],
            worker["key"],
            9,
            2.0,
            self.data["atoms"],
            self.data["coords"],
            worker["coeffs"],
            out,
        ).run()
        with open(out, encoding="utf-8") as handle:
            lines = handle.read().splitlines()
        self.assertEqual(
            lines[0].strip(), "Gaussian Result Analyzer Cube File: MO 49_restricted"
        )
        n_atoms = int(lines[2].split()[0])
        origin = np.array([float(x) for x in lines[2].split()[1:4]])
        axes, counts = [], []
        for row in lines[3:6]:
            fields = row.split()
            counts.append(int(fields[0]))
            axes.append([float(x) for x in fields[1:4]])
        values = np.array(
            " ".join(lines[6 + n_atoms :]).split(), dtype=float
        )
        self.assertEqual(counts, [9, 9, 9])
        self.assertEqual(values.size, 9**3)
        grid = R.points(origin, np.array(axes), counts)
        expected = worker["engine"].evaluate_mo_on_grid(
            worker["mo_idx"], grid, worker["coeffs"]
        )
        # The cube stores six significant digits (13.5E).
        self.assertLess(np.abs(values - expected).max(), 1e-5)

    def test_on_the_printed_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                cube = R.read_cube(os.path.join(_DIR, name))
                grid = R.points(cube["origin"], cube["axes"], cube["counts"])
                found = R.compare(
                    R.evaluate(self.workers[number], grid), cube["values"]
                )
                # No sign freedom: cubegen uses the checkpoint's own phase.
                self.assertGreater(found["cosine"], _GRID_COSINE, found)
                self.assertLess(found["rel_l2"], self.grid_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.grid_max * found["max_cube"], found
                )

    def _unrounded(self, name):
        cube = R.read_cube(os.path.join(_DIR, name))
        step = R.unrounded_step(cube)
        np.testing.assert_allclose(np.diag(cube["axes"]), step, atol=5e-7)
        self.assertLess(
            np.abs(cube["axes"] - np.diag(np.diag(cube["axes"]))).max(), 1e-12
        )
        return cube, R.points(cube["origin"], np.eye(3) * step, cube["counts"])

    def test_on_the_unrounded_grid(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(mo=number):
                cube, grid = self._unrounded(name)
                found = R.compare(
                    R.evaluate(self.workers[number], grid), cube["values"]
                )
                self.assertLess(found["rel_l2"], self.exact_rel_l2, found)
                self.assertLess(
                    found["max_diff"], self.exact_max * found["max_cube"], found
                )

    def test_the_neighbouring_rows_would_be_seen(self):
        for number, (name, _) in _CUBES.items():
            cube, grid = self._unrounded(name)
            for other in (number - 1, number + 1):
                with self.subTest(cube=number, row=other):
                    found = R.compare(
                        R.evaluate(self.workers[other], grid), cube["values"]
                    )
                    # Measured |cosine| below 1e-15, relative L2 1.40-1.42.
                    self.assertLess(abs(found["cosine"]), 1e-3, found)
                    self.assertGreater(found["rel_l2"], 1.0, found)

    def test_a_wrong_cartesian_convention_would_be_seen(self):
        """(f): the tolerances above tell Gaussian's 6D/10F from its look-alikes."""
        worker = self.workers[49]
        labels = self._canonical_labels()
        pyscf_f = ("XXX", "XXY", "XXZ", "XYY", "XYZ", "XZZ", "YYY", "YYZ", "YZZ", "ZZZ")
        swapped_f = tuple(
            {"XYY": "XXY", "XXY": "XYY"}.get(x, x) for x in _F_ORDER_CANONICAL
        )
        pyscf_d = ("XX", "XY", "XZ", "YY", "YZ", "ZZ")
        wrong = {
            "f in PySCF's order": _wrong_order(
                worker["coeffs"], labels, _F_ORDER_CANONICAL, pyscf_f
            ),
            "XYY and XXY swapped": _wrong_order(
                worker["coeffs"], labels, _F_ORDER_CANONICAL, swapped_f
            ),
            "f normalized as XXX": _shared_norm(worker["coeffs"], labels, 3),
            "d in PySCF's order": _wrong_order(
                worker["coeffs"], labels, _D_ORDER, pyscf_d
            ),
            "d normalized as XX": _shared_norm(worker["coeffs"], labels, 2),
        }
        cube, grid = self._unrounded(_CUBES[49][0])
        for fault, coeffs in wrong.items():
            with self.subTest(fault=fault):
                self.assertGreater(np.abs(coeffs - worker["coeffs"]).max(), 0.01)
                values = worker["engine"].evaluate_mo_on_grid(
                    worker["mo_idx"], grid, coeffs
                )
                found = R.compare(values, cube["values"])
                # Measured 1.44, 1.00, 0.57, 0.74 and 0.22.
                self.assertGreater(found["rel_l2"], _WRONG_REL_L2, found)


class TestCubegenFiles(unittest.TestCase):
    """The reference cubes are the orbitals their names say."""

    def test_headers(self):
        for number, (name, _) in _CUBES.items():
            with self.subTest(cube=name):
                cube = R.read_cube(os.path.join(_DIR, name))
                self.assertTrue(cube["comments"][0].endswith(f"MO={number}"))
                self.assertEqual(cube["comments"][1], "MO coefficients")
                self.assertEqual(cube["orbitals"], [number])
                self.assertEqual(cube["counts"], [40, 40, 40])
                self.assertEqual(cube["values"].size, 40**3)


class TestTheLogNamesCartesianFunctions(unittest.TestCase):
    def test_gaussian_counts_65_cartesian_functions(self):
        with gzip.open(os.path.join(_DIR, _LOG), "rt", encoding="utf-8") as handle:
            text = handle.read()
        self.assertRegex(text, r"\b65 basis functions,.*\b65 cartesian basis functions")
        self.assertIn("6D 10F", text)


class TestLogAlone(_Cartesian, unittest.TestCase):
    files = (_LOG,)
    opened = "h2o_cart.log"
    ctsc = _LOG_CTSC
    grid_max = R._LOG_GRID_MAX
    exact_rel_l2 = R._LOG_EXACT_REL_L2
    exact_max = R._LOG_EXACT_MAX

    def test_read_from_the_log(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertFalse(self.data["fchk_note"])
        self.assertTrue(self.data["cartesian_d"])
        self.assertTrue(self.data["cartesian_f"])
        self.assertAlmostEqual(self.data["scf_energy"], -76.4612297809, places=10)

    def test_the_basis_is_the_checkpoints(self):
        folder = R.unpack(_DIR, (_FCHK,), os.path.join(self._tmp.name, "fchk"))
        reference = R._load(os.path.join(folder, "h2o_cart.fchk")).data
        shells, theirs = self.data["basis_set_shells"], reference["basis_set_shells"]
        self.assertEqual(
            [(s["atom_idx"], s["l"], len(s["exps"]), s["cartesian"]) for s in shells],
            [(s["atom_idx"], s["l"], len(s["exps"]), s["cartesian"]) for s in theirs],
        )
        for mine, other in zip(shells, theirs):
            # Measured: exponents identical, coefficients 1.1e-9 relative.
            np.testing.assert_allclose(mine["exps"], other["exps"], rtol=1e-7)
            np.testing.assert_allclose(mine["coeffs"], other["coeffs"], rtol=1e-8)
            np.testing.assert_allclose(mine["origin"], other["origin"], atol=1e-6)

    def test_every_orbital_matches_the_checkpoint(self):
        folder = R.unpack(_DIR, (_FCHK,), os.path.join(self._tmp.name, "fchk2"))
        reference = R._load(os.path.join(folder, "h2o_cart.fchk")).data
        # Measured 5.0e-6 (coefficients) and 4.9e-6 Eh (energies); the labels
        # (Gaussian's printout against fchk.py's) must agree function by function.
        R.compare_orbitals(self, self.data, reference)


class TestCheckpointAlone(_Cartesian, unittest.TestCase):
    files = (_FCHK,)
    opened = "h2o_cart.fchk"

    def test_read_from_the_checkpoint(self):
        self.assertEqual(self.data["termination_status"], "Formatted checkpoint")
        self.assertAlmostEqual(self.data["scf_energy"], -76.4612297809, places=9)

    def test_orbital_49_has_the_most_oxygen_f(self):
        def f_share(mo):
            c = np.array([x["coeff"] for x in mo["coeffs"]])
            on_o_f = np.array(
                [
                    x["atom_idx"] == 0 and len(_letters(x["orb"])) == 3
                    for x in mo["coeffs"]
                ]
            )
            return float((c[on_o_f] ** 2).sum() / (c**2).sum())

        shares = {
            mo["id"] + 1: f_share(mo)
            for mo in self.data["mo_coeffs"].values()
            if not mo["occ"]
        }
        # Measured 0.829, then 55 at 0.470 (h2o_cart_f_weights.txt).
        self.assertEqual(max(shares, key=shares.get), 49)
        self.assertAlmostEqual(shares[49], 0.829, delta=5e-4)
        self.assertAlmostEqual(shares[55], 0.470, delta=5e-4)


class TestLogWithCheckpoint(_Cartesian, unittest.TestCase):
    files = (_LOG, _FCHK)
    opened = "h2o_cart.log"

    def test_the_checkpoints_orbitals_are_used(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual(self.data["fchk_note"], "Orbitals from h2o_cart.fchk.")

    def test_opening_the_checkpoint_reads_the_log_beside_it(self):
        path = os.path.join(self._tmp.name, "job", "h2o_cart.fchk")
        parser = R._load(path)
        self.assertEqual(parser.data["termination_status"], "Terminated normally")
        self.assertEqual(parser.data["fchk_note"], "Orbitals from h2o_cart.fchk.")
        theirs = R._orbital_table(parser.data)
        for key, (labels, coeffs, _, _) in R._orbital_table(self.data).items():
            self.assertEqual(theirs[key][0], labels)
            np.testing.assert_array_equal(theirs[key][1], coeffs)


if __name__ == "__main__":
    unittest.main()
