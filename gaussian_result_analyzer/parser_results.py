"""Property tables of a Gaussian log: multipoles, polarizabilities, EPR, solvation, FC spectra."""

import re

from .fchk import _SYMBOLS, multiconfigurational
from .parser_structure import _GEOMETRY_HEADER, _route_text

_NUMBER = r"-?\d*\.\d+(?:[DdEe][-+]?\d+)?"
_NUMBERS = re.compile(_NUMBER)
_COMPONENT = re.compile(rf"\b([XYZ]{{1,4}})=\s*({_NUMBER}|\*+)")
_ROTATIONAL = re.compile(r"^\s*Rotational constants? \(GHZ\):(.*)$")
_VALENCE = re.compile(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s*$")
_ECP_NAME = re.compile(r"^\s*(\S+)\s+(\d+)\s+(\d+)\s*$")
_ECP_CENTRES = re.compile(r"^(?:\s*\d+)+\s+0\s*$")
_ALPHA_TITLE = re.compile(r"^\s*Dipole polarizability, Alpha \((\w+) orientation\)")
_BETA_TITLE = re.compile(
    r"^\s*First dipole hyperpolarizability, Beta \((\w+) orientation\)"
)
_TENSOR_LABEL = re.compile(r"^\s*((?:Alpha|Beta)\([^)]*\))(?:\s+w=\s*(\S+?)nm)?:")
_TENSOR_ROW = re.compile(
    rf"^\s+(\S+(?: ?\(z\))?)\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s*$"
)
_ISOTROPIC_ALPHA = re.compile(
    rf"Isotropic polarizability for W=\s*({_NUMBER})\s+({_NUMBER}) Bohr"
)
_ROTATION = re.compile(rf"\[Alpha\] \(\s*({_NUMBER}) A\)\s*=\s*({_NUMBER}) deg")
_FERMI_ROW = re.compile(
    r"^\s*(\d+)\s+([A-Z][a-z]?)\((\d+)\)" + rf"\s+({_NUMBER}|\*+)" * 4 + r"\s*$"
)
_DIPOLAR_ROW = re.compile(
    rf"^\s*(?:(\d+)\s+([A-Z][a-z]?)\((\d+)\)\s+)?(Baa|Bbb|Bcc)\s+"
    rf"((?:(?:{_NUMBER}|\*+)\s*){{7}})$"
)
_SCF_REFERENCE = re.compile(r"^\s*SCF Done:\s+E\((RO|U|R)?")
_DENSITY_NAME = re.compile(
    r"Population analysis using the (.+?) density", re.IGNORECASE
)
_G_ROW = re.compile(rf"(XX|YX|ZX|XY|YY|ZY|XZ|YZ|ZZ)=\s*({_NUMBER})")
_COUNTERPOISE = (
    ("Counterpoise corrected energy", "Counterpoise-corrected energy", "eh"),
    ("BSSE energy", "Basis set superposition error (BSSE)", "eh"),
    ("sum of fragments", "Sum of the fragment energies", "eh"),
    ("complexation energy", "Complexation energy", "kcal"),
)
_COUNTERPOISE_ROW = re.compile(
    rf"^\s*(Counterpoise corrected energy|BSSE energy|sum of fragments|"
    rf"complexation energy)\s*=\s*({_NUMBER})\s*(?:kcal/mole\s*\((\w+)\))?"
)
_PCM_SETTING = re.compile(r"^ (\S[^:]*?)\s*:\s+(\S.*?)\.?\s*$")
_PCM_ENERGY = re.compile(rf"^\s*PCM non-electrostatic energy\s*=\s*({_NUMBER})")
_CDS_ENERGY = re.compile(
    rf"^\s*SMD-CDS \(non-electrostatic\) energy\s+\(kcal/mol\)\s*=\s*({_NUMBER})"
)
_BAND = re.compile(rf"^\s*Energy\s*=\s*({_NUMBER}) cm\^-1:\s*(\|.*\S)\s*$")
_BAND_INTENSITY = re.compile(
    rf"->\s*Intensity\s*=\s*({_NUMBER}|\d+\.)\s*\(DipStr\s*=\s*({_NUMBER})\s*\)"
)
_COLUMN = re.compile(r"^\s*(\d+)(?:st|nd|rd|th) col\.:\s*(.*\S)")
_MULTIPOLES = (
    ("Traceless Quadrupole moment", "Traceless quadrupole", "Debye·Å"),
    ("Quadrupole moment", "Quadrupole", "Debye·Å"),
    ("Octapole moment", "Octapole", "Debye·Å²"),
    ("Hexadecapole moment", "Hexadecapole", "Debye·Å³"),
)


def _value(text):
    """Float of Fortran notation; None for a field of asterisks."""
    try:
        return float(text.replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


class _ResultsParsingMixin:
    """Parsing of the tables shown in the property windows."""

    def _last_line(self, text):
        """Index of the last line containing *text*, or None."""
        for i in range(len(self.lines) - 1, -1, -1):
            if text in self.lines[i]:
                return i
        return None

    # -- nuclei --------------------------------------------------------------

    def parse_nuclear_charges(self):
        """Charge of each nucleus as the electrons see it, lowered by an ECP."""
        self.data["nuclear_charges"] = []
        # The route of the job that printed the orbitals: CASSCF often follows HF.
        printed = max(self._last_mo_blocks().values(), default=None)
        job = self.lines
        if printed is not None:
            start, end = next(r for r in self._job_ranges() if r[0] <= printed < r[1])
            job = self.lines[start:end]
        if multiconfigurational(_route_text(job)):
            self.data["multiconfigurational"] = True
        atoms = self.data.get("atoms") or []
        ghosts = self.data.get("atom_ghost") or [False] * len(atoms)
        charges = []
        for symbol, ghost in zip(atoms, ghosts):
            if not ghost and symbol not in _SYMBOLS:
                return
            charges.append(0.0 if ghost else float(_SYMBOLS.index(symbol)))
        for atom, core in self._ecp_cores().items():
            if not 0 < atom <= len(charges):
                return
            charges[atom - 1] -= core
        self.data["nuclear_charges"] = charges

    def _ecp_cores(self):
        """{atom number: electrons its pseudopotential replaces}."""
        start = self._last_line("Pseudopotential Parameters")
        if start is not None:
            cores = {}
            for line in self.lines[start + 5 :]:
                if "=====" in line or not line.strip():
                    break
                match = _VALENCE.match(line)
                if match:
                    atom, number, valence = map(int, match.groups())
                    cores[atom] = number - valence
            return cores
        start = self._last_line("Effective core potential in the form of general ECP")
        cores = {}
        if start is None:
            return cores
        centres = []
        for line in self.lines[start + 1 :]:
            if not line.strip():
                break
            if _ECP_CENTRES.match(line) and not centres:
                centres = [int(v) for v in line.split()[:-1]]
                continue
            match = _ECP_NAME.match(line)
            if match and centres and not match.group(1).isdigit():
                cores.update({atom: int(match.group(3)) for atom in centres})
            if line.strip() == "****":
                centres = []
            elif match and not match.group(1).isdigit():
                centres = []
        return cores

    # -- electric properties ---------------------------------------------------

    def parse_multipoles(self):
        """Rotational constants and the moments beyond the dipole, as printed."""
        self.data["rotational_constants"] = []
        self.data["multipoles"] = []
        for line in reversed(self.lines):
            match = _ROTATIONAL.match(line)
            if match:
                self.data["rotational_constants"] = [
                    _value(v) for v in match.group(1).split()
                ]
                break
        for text, title, unit in _MULTIPOLES:
            start = next(
                (
                    i
                    for i in range(len(self.lines) - 1, -1, -1)
                    if self.lines[i].lstrip().startswith(text)
                ),
                None,
            )
            if start is None:
                continue
            components = []
            for line in self.lines[start + 1 :]:
                found = _COMPONENT.findall(line)
                if not found:
                    break
                components += [(name, _value(v)) for name, v in found]
            if components:
                self.data["multipoles"].append(
                    {"title": title, "unit": unit, "components": components}
                )

    def parse_polarizabilities(self):
        """Alpha and beta tensors, isotropic values and optical rotations."""
        self.data["polarizabilities"] = self._tensors(_ALPHA_TITLE)
        self.data["hyperpolarizabilities"] = self._tensors(_BETA_TITLE)
        isotropic, rotation = {}, {}
        for line in self.lines:
            match = _ISOTROPIC_ALPHA.search(line)
            if match:
                isotropic[float(match.group(1))] = float(match.group(2))
            match = _ROTATION.search(line)
            if match:
                rotation[float(match.group(1))] = float(match.group(2))
        self.data["isotropic_polarizabilities"] = [
            {"frequency": w, "value": v} for w, v in isotropic.items()
        ]
        self.data["optical_rotation"] = [
            {"wavelength_nm": a / 10.0, "degrees": v} for a, v in rotation.items()
        ]

    def _tensors(self, title):
        """[{orientation, label, wavelength_nm, rows}] of the last job with *title*.

        A row is (component, a.u., esu, SI); the powers of ten are Gaussian's.
        """
        # Gaussian repeats the title for every frequency, and a later job step
        # prints the static tensor again.
        ranges = [
            r
            for r in self._job_ranges()
            if any(title.match(line) for line in self.lines[r[0] : r[1]])
        ]
        if not ranges:
            return []
        found = {}
        start, end = ranges[-1]
        orientation = tensor = None
        for line in self.lines[start:end]:
            match = title.match(line)
            if match:
                orientation, tensor = match.group(1), None
                continue
            if orientation is None:
                continue
            match = _TENSOR_LABEL.match(line)
            if match:
                key = (orientation, match.group(1), match.group(2))
                wavelength = _value(match.group(2)) if match.group(2) else None
                tensor = found[key] = {
                    "orientation": orientation,
                    "label": match.group(1),
                    "wavelength_nm": wavelength,
                    "rows": [],
                }
                continue
            match = _TENSOR_ROW.match(line)
            if match and tensor is not None:
                tensor["rows"].append(
                    (match.group(1), *(_value(v) for v in match.groups()[1:]))
                )
            elif not line.strip():
                orientation = tensor = None
        return list(found.values())

    # -- EPR -------------------------------------------------------------------

    def parse_epr(self):
        """g tensor and hyperfine couplings."""
        self.data["g_tensor"] = None
        self.data["hyperfine"] = []
        self.data["hyperfine_source"] = None
        start = self._last_line("g tensor [g = g_e")
        if start is not None:
            g = {}
            for line in self.lines[start + 1 : start + 4]:
                g.update({k: _value(v) for k, v in _G_ROW.findall(line)})
            if len(g) == 9:
                shifts = []
                after = self.lines[start + 4 : start + 6]
                if len(after) == 2 and "g shifts relative" in after[0]:
                    shifts = [_value(v) for v in _NUMBERS.findall(after[1])]
                self.data["g_tensor"] = {
                    "tensor": [[g[a + b] for b in "XYZ"] for a in "XYZ"],
                    "shifts_ppm": shifts,
                    "outdated": self._geometry_after(start),
                }
        start = self._last_line("Isotropic Fermi Contact Couplings")
        if start is None:
            return
        self.data["hyperfine_source"] = self._hyperfine_source(start)
        nuclei = {}
        for line in self.lines[start + 2 :]:
            match = _FERMI_ROW.match(line)
            if not match:
                break
            atom = int(match.group(1))
            nuclei[atom] = {
                "atom_idx": atom,
                "atom_sym": match.group(2),
                "isotope": int(match.group(3)),
                "fermi": [_value(v) for v in match.groups()[3:]],
                "dipolar": [],
            }
        start = next(
            (
                i
                for i in range(start, len(self.lines))
                if "Anisotropic Spin Dipole Couplings in Principal" in self.lines[i]
            ),
            None,
        )
        if start is not None:
            groups = []
            for line in self.lines[start + 5 :]:
                if "-----" in line or "Leave Link" in line:
                    break
                match = _DIPOLAR_ROW.match(line)
                if match:
                    values = [_value(v) for v in match.group(5).split()]
                    if match.group(4) == "Baa" or not groups:
                        groups.append([])
                    groups[-1].append((match.group(1), match.group(4), values))
            # The atom is named on the middle one of its three rows.
            for rows in groups:
                atom = next((int(r[0]) for r in rows if r[0]), None)
                if atom in nuclei:
                    nuclei[atom]["dipolar"] = [
                        {"label": label, "values": v[:4], "axis": v[4:]}
                        for _atom, label, v in rows
                    ]
        self.data["hyperfine"] = list(nuclei.values())

    def _geometry_after(self, index):
        """Whether a structure was printed after the line at *index*."""
        return any(_GEOMETRY_HEADER.match(line) for line in self.lines[index:])

    def _hyperfine_source(self, index):
        """Density and wavefunction of the couplings printed at *index*."""
        start, end = next(r for r in self._job_ranges() if r[0] <= index < r[1])
        density = restricted = None
        for line in self.lines[start:index]:
            match = _DENSITY_NAME.search(line)
            if match:
                density = match.group(1)
            match = _SCF_REFERENCE.match(line)
            if match:
                restricted = match.group(1) in ("RO", "R")
        return {
            "density": density or "SCF",
            "restricted": bool(restricted),
            "oniom": self._is_oniom(self.lines[start:end]),
            "outdated": self._geometry_after(index),
        }

    # -- environment and fragments -----------------------------------------------

    def parse_solvation(self):
        """Settings and non-electrostatic energies of a continuum solvent model."""
        self.data["solvation"] = None
        start = None
        for i, line in enumerate(self.lines):
            if line.strip() == "Polarizable Continuum Model (PCM)":
                start = i
        if start is None:
            return
        settings = []
        for line in self.lines[start + 2 :]:
            if "------" in line or not line.strip():
                break
            match = _PCM_SETTING.match(line)
            if match:
                settings.append((match.group(1), match.group(2)))
        energies = {}
        for line in self.lines[start:]:
            match = _PCM_ENERGY.match(line)
            if match:
                energies["PCM non-electrostatic energy"] = (
                    _value(match.group(1)),
                    None,
                )
            match = _CDS_ENERGY.match(line)
            if match:
                energies["SMD-CDS (non-electrostatic) energy"] = (None, match.group(1))
        self.data["solvation"] = {
            "settings": settings,
            "energies": [
                {"label": label, "eh": eh, "kcal": kcal}
                for label, (eh, kcal) in energies.items()
            ],
        }

    def parse_counterpoise(self):
        """The counterpoise summary: corrected energy, BSSE, complexation energies."""
        self.data["counterpoise"] = []
        names = {text: (label, unit) for text, label, unit in _COUNTERPOISE}
        for line in self.lines:
            match = _COUNTERPOISE_ROW.match(line)
            if not match:
                continue
            label, unit = names[match.group(1)]
            if label == "Counterpoise-corrected energy":
                self.data["counterpoise"] = []
            if match.group(3):
                label += f" ({match.group(3)})"
            entry = {"label": label, "eh": None, "kcal": None}
            entry[unit] = match.group(2) if unit == "kcal" else _value(match.group(2))
            self.data["counterpoise"].append(entry)

    # -- vibronic spectrum -------------------------------------------------------

    def parse_vibronic(self):
        """Bands and curve of the last Franck-Condon / Herzberg-Teller spectrum."""
        self.data["vibronic"] = None
        start = self._last_line("Generation of the Franck-Condon spectrum")
        if start is None:
            return
        settings, bands, tables = [], [], []
        origin = pending = table = None
        unit = ""
        for line in self.lines[start:]:
            match = re.match(
                r"^ (General framework|Spectroscopy|Model for\D*transition|"
                r"Approx\. of the electronic transition moment\(s\)):\s*(.*\S)",
                line,
            )
            if match:
                settings.append((match.group(1), match.group(2)))
                continue
            if "Energy of the 0-0 transition" in line:
                origin = next(map(_value, _NUMBERS.findall(line)), None)
                continue
            if "Spectrum progression:" in line:
                progression = line.split(":", 1)[1].strip()
                settings = [s for s in settings if s[0] != "Spectrum progression"]
                settings.append(("Spectrum progression", progression))
                continue
            match = _BAND.match(line)
            if match:
                pending = (_value(match.group(1)), match.group(2))
                continue
            match = _BAND_INTENSITY.search(line)
            if match and pending:
                bands.append(
                    {
                        "energy": pending[0],
                        "transition": pending[1],
                        "intensity": float(match.group(1).replace("D", "E")),
                        "dipole_strength": _value(match.group(2)),
                    }
                )
                pending = None
                continue
            match = _COLUMN.match(line)
            if match:
                if match.group(1) == "1":
                    table = {"names": [], "rows": []}
                    tables.append(table)
                else:
                    table["names"].append(match.group(2))
                continue
            if table is None:
                continue
            if line.startswith(" Intensity: "):
                unit = line.split(":", 1)[1].strip()
                continue
            values = line.split()
            if len(values) == len(table["names"]) + 1:
                numbers = [_value(v) for v in values]
                if None not in numbers:
                    table["rows"].append(numbers)
                    continue
            if table["rows"]:
                table = None
        spectrum = None
        if tables and tables[0]["rows"]:
            columns = list(zip(*tables[0]["rows"]))
            spectrum = {
                "unit": unit,
                "energy": list(columns[0]),
                "total": list(columns[1]),
                "classes": {},
            }
            for extra in tables[1:]:
                columns = list(zip(*extra["rows"]))
                if columns and columns[0] == tuple(spectrum["energy"]):
                    for name, column in zip(extra["names"], columns[1:]):
                        spectrum["classes"][name] = list(column)
        self.data["vibronic"] = {
            "settings": settings,
            "origin": origin,
            "bands": bands,
            "spectrum": spectrum,
        }
