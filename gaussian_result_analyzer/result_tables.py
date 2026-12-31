"""Windows that show parsed results as tables, one tab per section of the output.

``*_tabs`` functions turn ``GaussianParser.data`` into ``(title, headers, rows)``
tuples and return [] when the output has no such section, which is also how the
main window decides whether a menu entry is available.
"""

import csv
import logging
import os

from PySide6.QtWidgets import (
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QTabWidget,
    QVBoxLayout,
)

from .bond_analysis import _make_table
from .utils import get_default_export_path, notify

#: Atomic units of energy in kcal/mol, CODATA 2018.
HARTREE_TO_KCAL = 627.5096080305927


def _energy_rows(entries):
    """[label, Eh, kcal/mol] rows, the kcal/mol as printed when Gaussian prints it."""
    rows = []
    for e in entries:
        printed = e.get("kcal")
        kcal = f"{e['eh'] * HARTREE_TO_KCAL:.3f}" if printed is None else str(printed)
        rows.append([e["label"], "" if e["eh"] is None else f"{e['eh']:.9f}", kcal])
    return rows


def _general(value):
    """*value* with the six significant digits that the program prints; "" for None."""
    return "" if value is None else f"{value + 0.0:.6g}"


def _rotational_tab(data):
    constants = data.get("rotational_constants") or []
    if not constants:
        return []
    names = "ABC" if len(constants) == 3 else ["B"] * len(constants)
    rows = [
        [name, "" if v is None else f"{v:.7f}".rstrip("0").rstrip(".") or "0"]
        for name, v in zip(names, constants)
    ]
    return [("Rotational Constants", ["Constant", "GHz"], rows)]


def _multipole_tab(data):
    rows = [
        [
            moment["title"],
            name,
            "" if value is None else f"{value + 0.0:g}",
            moment["unit"],
        ]
        for moment in data.get("multipoles") or []
        for name, value in moment["components"]
    ]
    if not rows:
        return []
    return [("Multipole Moments", ["Moment", "Component", "Value", "Unit"], rows)]


def electric_tabs(data):
    """Rotational constants, multipoles, polarizabilities and optical rotation."""
    tabs = _rotational_tab(data) + _multipole_tab(data)
    for key, title, powers in (
        ("polarizabilities", "Polarizability", ("10⁻²⁴ esu", "10⁻⁴⁰ SI")),
        ("hyperpolarizabilities", "Hyperpolarizability", ("10⁻³⁰ esu", "10⁻⁵⁰ SI")),
    ):
        rows = []
        for tensor in data.get(key) or []:
            wavelength = tensor["wavelength_nm"]
            name = tensor["label"] + (f", {wavelength:g} nm" if wavelength else "")
            for component, *values in tensor["rows"]:
                rows.append(
                    [name, tensor["orientation"], component]
                    + [_general(v) for v in values]
                )
        if rows:
            headers = ["Quantity", "Orientation", "Component", "a.u.", *powers]
            tabs.append((title, headers, rows))
    if not data.get("polarizabilities"):
        rows = [
            [f"{e['frequency']:g}", f"{e['value']:g}"]
            for e in data.get("isotropic_polarizabilities") or []
        ]
        if rows:
            tabs.append(("Polarizability", ["ω (a.u.)", "Isotropic (a.u.)"], rows))
    rows = [
        [f"{e['wavelength_nm']:g}", f"{e['degrees']:.2f}"]
        for e in data.get("optical_rotation") or []
    ]
    if rows:
        tabs.append(("Optical Rotation", ["Wavelength (nm)", "[α] (deg)"], rows))
    return tabs


def _fixed(value, form):
    """*value* in *form*; asterisks for one that overflowed its field."""
    return "***" if value is None else format(value, form)


def epr_tabs(data):
    """g tensor, Fermi contact and spin-dipole couplings."""
    tabs = []
    g = data.get("g_tensor")
    if g:
        rows = [
            [axis] + [_fixed(v, ".7f") for v in row]
            for axis, row in zip("XYZ", g["tensor"])
        ]
        if len(g["shifts_ppm"]) == 3:
            rows.append(["Shifts of xx, yy, zz from the free electron (ppm)"])
            rows[-1] += [_fixed(v, ".1f") for v in g["shifts_ppm"]]
        tabs.append(("g Tensor", ["", "X", "Y", "Z"], rows))
    units = ["a.u.", "MHz", "Gauss", "10⁻⁴ cm⁻¹"]
    nuclei = data.get("hyperfine") or []
    rows = [
        [f"{n['atom_idx']} {n['atom_sym']}", f"{n['isotope']}{n['atom_sym']}"]
        + [_fixed(v, ".5f") for v in n["fermi"]]
        for n in nuclei
    ]
    if rows:
        tabs.append(("Isotropic Fermi Contact", ["Atom", "Isotope"] + units, rows))
    rows = [
        [f"{n['atom_idx']} {n['atom_sym']}", part["label"]]
        + [
            _fixed(v, ".4f") if k == 0 else _fixed(v, ".3f")
            for k, v in enumerate(part["values"])
        ]
        + ["  ".join(_fixed(v, ".4f") for v in part["axis"])]
        for n in nuclei
        for part in n["dipolar"]
    ]
    if rows:
        tabs.append(
            ("Anisotropic Spin Dipole", ["Atom", "Axis"] + units + ["Direction"], rows)
        )
    return tabs


def solvation_tabs(data):
    """Settings and non-electrostatic energies of the solvent model."""
    solvation = data.get("solvation")
    if not solvation:
        return []
    tabs = []
    rows = _energy_rows(solvation["energies"])
    if rows:
        tabs.append(("Energy Terms", ["Term", "Eh", "kcal/mol"], rows))
    rows = [list(item) for item in solvation["settings"]]
    tabs.append(("Model", ["Setting", "Value"], rows))
    return tabs


def counterpoise_tabs(data):
    """The counterpoise summary."""
    rows = _energy_rows(data.get("counterpoise") or [])
    return [("Counterpoise", ["Quantity", "Eh", "kcal/mol"], rows)] if rows else []


def vibronic_tabs(vibronic):
    """Bands and settings of a Franck-Condon / Herzberg-Teller calculation."""
    tabs = []
    origin = vibronic["origin"]
    rows = [
        [
            f"{band['energy']:.4f}",
            "" if origin is None else f"{origin + band['energy']:.4f}",
            band["transition"],
            f"{band['intensity']:.4g}",
            f"{band['dipole_strength']:.4g}",
        ]
        for band in vibronic["bands"]
    ]
    if rows:
        headers = [
            "From 0-0 (cm⁻¹)",
            "Energy (cm⁻¹)",
            "Transition",
            "Intensity",
            "Dipole strength",
        ]
        tabs.append(("Bands", headers, rows))
    rows = [list(item) for item in vibronic["settings"]]
    if origin is not None:
        rows.append(["0-0 transition (cm⁻¹)", f"{origin:.4f}"])
    if rows:
        tabs.append(("Calculation", ["Setting", "Value"], rows))
    return tabs


class ResultTableDialog(QDialog):
    """A window of tables that can be copied, or exported one tab at a time.

    *action* is the (label, slot) of one more button.
    """

    def __init__(self, parent, title, tabs, source=None, action=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(860, 520)
        self._tabs = list(tabs)
        self._source = source

        layout = QVBoxLayout(self)
        self.tab_widget = QTabWidget()
        for name, headers, rows in self._tabs:
            self.tab_widget.addTab(_make_table(headers, rows), name)
        layout.addWidget(self.tab_widget)
        layout.addWidget(QLabel("Ctrl+C copies the selection."))

        buttons = QHBoxLayout()
        btn_csv = QPushButton("Export Tab (CSV)")
        btn_csv.clicked.connect(self.save_csv)
        buttons.addWidget(btn_csv)
        if action:
            btn_action = QPushButton(action[0])
            btn_action.clicked.connect(action[1])
            buttons.addWidget(btn_action)
        buttons.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        buttons.addWidget(btn_close)
        layout.addLayout(buttons)

    def save_csv(self, _checked=False):
        """Export the current tab."""
        index = self.tab_widget.currentIndex()
        if not 0 <= index < len(self._tabs):
            return
        _name, headers, rows = self._tabs[index]
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export Table",
            get_default_export_path(self._source, suffix="_table", extension=".csv"),
            "CSV Files (*.csv)",
        )
        if path and write_csv(self, path, headers, rows):
            notify(self, f"Table saved to: {os.path.basename(path)}", 5000)


def write_csv(owner, path, headers, rows):
    """Write a table to *path*; reports a failure and returns whether it worked."""
    try:
        # The BOM makes Excel read the units in the headers as UTF-8.
        with open(path, "w", newline="", encoding="utf-8-sig") as fh:
            writer = csv.writer(fh)
            writer.writerow(headers)
            writer.writerows(rows)
    except OSError as e:
        logging.warning("Could not write %s: %s", path, e)
        QMessageBox.critical(owner, "Export Error", f"Could not save the table:\n{e}")
        return False
    return True
