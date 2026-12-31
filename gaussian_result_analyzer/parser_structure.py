"""Geometry, job status, forces and optimization/scan steps from a Gaussian log."""

from __future__ import annotations

import logging
import re
import math

try:
    import numpy as np
except ImportError:  # the pytest-only CI job has no numpy
    np = None

#: Atomic symbols indexed by atomic number; 0 is a ghost/dummy centre.
ELEMENTS = [
    "X",
    "H",
    "He",
    "Li",
    "Be",
    "B",
    "C",
    "N",
    "O",
    "F",
    "Ne",
    "Na",
    "Mg",
    "Al",
    "Si",
    "P",
    "S",
    "Cl",
    "Ar",
    "K",
    "Ca",
    "Sc",
    "Ti",
    "V",
    "Cr",
    "Mn",
    "Fe",
    "Co",
    "Ni",
    "Cu",
    "Zn",
    "Ga",
    "Ge",
    "As",
    "Se",
    "Br",
    "Kr",
    "Rb",
    "Sr",
    "Y",
    "Zr",
    "Nb",
    "Mo",
    "Tc",
    "Ru",
    "Rh",
    "Pd",
    "Ag",
    "Cd",
    "In",
    "Sn",
    "Sb",
    "Te",
    "I",
    "Xe",
    "Cs",
    "Ba",
    "La",
    "Ce",
    "Pr",
    "Nd",
    "Pm",
    "Sm",
    "Eu",
    "Gd",
    "Tb",
    "Dy",
    "Ho",
    "Er",
    "Tm",
    "Yb",
    "Lu",
    "Hf",
    "Ta",
    "W",
    "Re",
    "Os",
    "Ir",
    "Pt",
    "Au",
    "Hg",
    "Tl",
    "Pb",
    "Bi",
    "Po",
    "At",
    "Rn",
    "Fr",
    "Ra",
    "Ac",
    "Th",
    "Pa",
    "U",
    "Np",
    "Pu",
    "Am",
    "Cm",
    "Bk",
    "Cf",
    "Es",
    "Fm",
    "Md",
    "No",
    "Lr",
    "Rf",
    "Db",
    "Sg",
    "Bh",
    "Hs",
    "Mt",
    "Ds",
    "Rg",
    "Cn",
    "Nh",
    "Fl",
    "Mc",
    "Lv",
    "Ts",
    "Og",
]

_GEOMETRY_HEADER = re.compile(r"^\s*(Input|Standard|Z-Matrix) orientation:\s*$")
_STEP = re.compile(
    r"^\s*Step number\s+(\d+)\s+out of a maximum of\s+\d+"
    r"(?:\s+on scan point\s+(\d+)\s+out of\s+(\d+))?"
)
#: The converged energy: SCF Done, or an MCSCF (CASSCF) iteration, which prints none.
_SCF_DONE = re.compile(
    r"^\s*(?:SCF Done:\s+E\(\S+\)\s*=|ITN=\s*\d+\s+MaxIt=\s*\d+\s+E=)"
    r"\s*(-?\d+\.\d+(?:[DE][-+]\d+)?)"
)
#: The total energy of the method itself, printed after the SCF one it starts from.
_METHOD_ENERGY = re.compile(
    r"(?:EUMP[23]\s*=|\bUMP4\(\w+\)\s*=|E2\(\w+\)\s*=.*\bE\(\w+\)\s*=|\bE\((?:TD-HF/TD-DFT|CIS/TDA)\)\s*="
    r"|Wavefunction amplitudes converged\. E\(Corr\)=|^\s*(?:CCSD|QCISD|BD)\(T\)=\s)"
    r"\s*(-?\d*\.\d+(?:[DE][-+]\d+)?)"
)
#: An ONIOM job's own energy; the SCF and method ones above it are its layers'.
_ONIOM_ENERGY = re.compile(r"^\s*ONIOM: extrapolated energy\s*=\s*(-?\d+\.\d+)")
_CONVERGED_ROW = re.compile(
    r"^\s*((?:Maximum|RMS)\s+(?:Force|Displacement))\s+"
    r"(-?\d+\.\d+|\*+)\s+(\d+\.\d+)\s+(YES|NO)\s*$"
)
#: Overlay 9 of the route section: MP2, CC, CI and TD.
_POST_SCF_OVERLAY = re.compile(r"^ 9/\S*;$")
_JOB_STEP = "Proceeding to internal job step"
_VERSION = re.compile(r"^ (Gaussian \d+):\s+(\S+)")
_OPT_KEYWORD = re.compile(r"\b[fp]?opt\b", re.IGNORECASE)


def _ends_job(line):
    """True on the line that closes a job step; the next one may follow."""
    return _JOB_STEP in line or "Normal termination of Gaussian" in line


def _route_text(lines):
    """The first route among *lines* as one string, or None without one.

    Gaussian echoes a long route in fixed-width rows that may break mid-word.
    """
    for i, line in enumerate(lines):
        if line.startswith(" #"):
            route = []
            for row in lines[i:]:
                if row.strip().startswith("---"):
                    break
                route.append(row[1:].rstrip("\r\n"))
            return "".join(route)
    return None


_IRC_BANNER = "IRC-IRC-IRC"
_IRC_POINT = re.compile(r"^\s*Point Number:\s+(\d+)\s+Path Number:\s+(\d+)")
_IRC_DIRECTION = re.compile(r"^\s*Point Number\s+\d+\s+in\s+(FORWARD|REVERSE)\s+path")
_IRC_NET = re.compile(r"NET REACTION COORDINATE UP TO THIS POINT\s*=\s*(-?\d+\.\d+)")
_IRC_CHK_ENERGY = re.compile(r"^\s*Energy From Chk\s*=\s*(-?\d+\.\d+)")
#: "! D1  D(3,1,2,4)  114.94  Scan !", or "! d  90.0  Scan !" of a Z-matrix.
_SCANNED = re.compile(r"^\s*!\s+(\S+)\s+(?:(\S*\(\S+\))\s+)?-?\d+\.\d+\s+Scan\b")
_RIGID_SCAN = "Scan the potential surface."


def _float_d(text):
    """Float from Fortran notation, which may write the exponent with a D."""
    return float(text.replace("D", "E"))


def _is_post_scf(lines):
    """Whether the job's method energy (MP2, CC, TD, ...) follows the SCF one."""
    return any(_POST_SCF_OVERLAY.match(line) for line in lines)


def _printed_energy(line, oniom):
    """The total energy on *line*, or None; those of ONIOM layers do not count."""
    if oniom:
        match = _ONIOM_ENERGY.match(line)
    else:
        match = _SCF_DONE.match(line) or _METHOD_ENERGY.search(line)
    return _float_d(match.group(1)) if match else None


def symbol_for(atomic_number):
    """Element symbol for an atomic number; ghosts and dummies are "X"."""
    if 0 < atomic_number < len(ELEMENTS):
        return ELEMENTS[atomic_number]
    return "X"


class _StructureParsingMixin:
    """Parsing of geometry, job status, forces and optimization trajectories."""

    def _read_geometry(self, header_idx):
        """(atoms, coords, lattice) of the orientation table at header_idx.

        A periodic job's table carries one extra row per translation
        vector, marked by atomic number -2; those rows form the lattice
        instead of atoms.
        """
        atoms, coords, lattice = [], [], []
        for line in self.lines[header_idx + 5 :]:
            parts = line.split()
            if len(parts) != 6:
                break
            try:
                atomic_number = int(parts[1])
                xyz = (float(parts[3]), float(parts[4]), float(parts[5]))
            except ValueError:
                break
            if not all(math.isfinite(v) for v in xyz):
                break
            if atomic_number == -2:
                lattice.append(list(xyz))
                continue
            atoms.append(symbol_for(atomic_number))
            coords.append(list(xyz))
        return atoms, coords, lattice

    def _optimization_converged(self):
        """Whether the last optimization reached a stationary point.

        Each scan point and each job step decides anew. The Freq step of Opt Freq
        prints a "Step number" too, but does not optimize.
        """
        converged = False
        for start, end in self._job_ranges():
            job = self.lines[start:end]
            optimizes = self._optimizes(job)
            for line in job:
                if optimizes and _STEP.match(line):
                    converged = False
                elif (
                    "Stationary point found" in line
                    or "Optimization completed." in line
                ):
                    converged = True
                elif line.strip() == "Optimization stopped.":
                    converged = False
        return converged

    def parse_basic(self):
        """Version, charge/multiplicity, final energy and geometry, job status."""
        last_standard = last_any = None
        oniom = self._oniom_ranges()
        new_job = False
        charge_above = False
        for i, line in enumerate(self.lines):
            if _ends_job(line):
                new_job = True
            match = _GEOMETRY_HEADER.match(line)
            if match:
                if new_job:
                    # The final structure is that of the last job step printing one.
                    last_standard, new_job = None, False
                last_any = i
                if match.group(1) == "Standard":
                    last_standard = i
                continue
            charge = re.match(
                r"^\s*Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", line
            )
            if charge:
                # Counterpoise fragments and ONIOM layers follow the whole system's.
                if not charge_above:
                    self.data["charge"] = int(charge.group(1))
                    self.data["mult"] = int(charge.group(2))
                charge_above = True
                continue
            charge_above = False
            version = _VERSION.match(line)
            if version:
                self.data["version"] = f"{version.group(1)} {version.group(2)}"
                continue
            scf = _ONIOM_ENERGY.match(line)
            if not scf and not any(start <= i < end for start, end in oniom):
                scf = _SCF_DONE.match(line)
            if scf:
                self.data["scf_energy"] = _float_d(scf.group(1))
                continue
            if "on scan point" in line:
                self.data["is_scan"] = True

        self.data["converged"] = self._optimization_converged()

        # MO coefficients, normal modes and the dipole are all in the standard
        # orientation; it is only absent under NoSymm, where input is used.
        header = last_standard if last_standard is not None else last_any
        header = self._geometry_of_the_energy(header)
        self._final_geometry_line = header
        if header is not None:
            atoms, coords, lattice = self._read_geometry(header)
            if atoms:
                self.data["atoms"], self.data["coords"] = atoms, coords
                if len(lattice) == 3:
                    self.data["lattice"] = lattice

        self.data["atom_ghost"] = [sym == "X" for sym in self.data["atoms"]]

        self.data["termination_status"] = "Running"
        for line in reversed(self.lines[-400:]):
            if "Normal termination of Gaussian" in line:
                self.data["termination_status"] = "Terminated normally"
                break
            if "Error termination" in line:
                self.data["termination_status"] = "ERROR"
                break
            if _JOB_STEP in line or _VERSION.match(line):
                break  # a later job step began and has not ended

    def _geometry_of_the_energy(self, header):
        """*header*, or the geometry above it when it has no energy yet.

        A running or failed optimization ends on a structure it did not compute;
        a finished one repeats the last structure it did.
        """
        energy_line = before = None
        if header is None:
            return header
        start = next(s for s, end in self._job_ranges() if s <= header < end)
        # An SCF of an ONIOM job is that of one layer.
        energy = (
            _ONIOM_ENERGY if self._is_oniom(self.lines[start:header]) else _SCF_DONE
        )
        if any(energy.match(line) for line in self.lines[header:]):
            return header
        for i in range(header, -1, -1):
            line = self.lines[i]
            if energy_line is None:
                if _ends_job(line):
                    return header
                if energy.match(line):
                    energy_line = i
                continue
            match = _GEOMETRY_HEADER.match(line)
            if match and match.group(1) == _GEOMETRY_HEADER.match(
                self.lines[header]
            ).group(1):
                before = i
                break
        if before is None:
            return header
        atoms, coords, _lattice = self._read_geometry(header)
        old_atoms, old_coords, _lattice = self._read_geometry(before)
        if atoms != old_atoms:
            return header
        if np is not None:
            old_coords = self._best_fit(old_coords, coords)
        moved = max(
            (abs(a - b) for p, q in zip(coords, old_coords) for a, b in zip(p, q)),
            default=0.0,
        )
        return header if moved < 1e-4 else before

    def _drop_oniom_layer_results(self):
        """Leave out what an ONIOM job prints for one layer, not for the molecule."""
        oniom = self._oniom_ranges()
        if not oniom:
            return
        keys = {
            "mo_coeffs": {},
            "charges": {},
            "orbital_energies": [],
            "mos": [],
            "basis_set_shells": [],
            "energy_components": [],
            "spin_s2": None,
            "dispersion": None,
            "multipoles": [],
            "hyperfine": [],
            "hyperfine_source": None,
        }
        for key in self.data:
            if key.startswith("nbo_"):
                keys[key] = None if key.startswith("nbo_totals") else []
        start, end = oniom[-1]
        energies = [i for i in range(start, end) if _ONIOM_ENERGY.match(self.lines[i])]
        tables = [
            i for i in range(start, end) if "Magnetic shielding tensor" in self.lines[i]
        ]
        if not energies or not tables or tables[-1] < energies[-1]:
            keys.update({"nmr_shielding": [], "nmr_couplings": [], "nics": []})
        # The states of the only layer that has any are the molecule's.
        since = energies[-2] if len(energies) > 1 else start
        states = [
            line
            for line in self.lines[since:end]
            if "Excitation energies and oscillator strengths:" in line
        ]
        if len(states) != 1:
            keys["tddft"] = []
        # The extrapolation takes the excited state's energy of a TD layer.
        self.data["energy_label"] = "ONIOM energy" + (
            " (excited state)" if states else ""
        )
        results = {}
        if any(line.startswith(" #") for line in self.lines[end:]):
            later = type(self)()
            later.lines = self.lines[end:]
            later.parse_all()
            results = later.data
            if results["scf_energy"] is not None:
                self.data.pop("energy_label")
            keys.update({"nmr_shielding": [], "nmr_couplings": [], "nics": []})
            keys["tddft"] = []
        for key, empty in keys.items():
            self.data[key] = results.get(key, empty)

    def _drop_population_of_another_geometry(self):
        """Leave out a population analysis printed only at an earlier geometry.

        A rigid scan prints it for its first point alone, while coords and
        the SCF energy are those of its last point.
        """
        final = self._final_geometry_line
        population = None
        for i in range(len(self.lines) - 1, -1, -1):
            if "Population analysis using" in self.lines[i]:
                population = i
                break
        if final is None or population is None or population > final:
            return
        header = next(
            (
                i
                for i in range(population - 1, -1, -1)
                if _GEOMETRY_HEADER.match(self.lines[i])
            ),
            None,
        )
        if header is not None:
            atoms, coords, _lattice = self._read_geometry(header)
            final_coords = self.data.get("coords") or []
            if atoms == self.data.get("atoms") and len(coords) == len(final_coords):
                largest = max(
                    (
                        abs(a - b)
                        for row, ref in zip(coords, final_coords)
                        for a, b in zip(row, ref)
                    ),
                    default=0.0,
                )
                if largest < 1e-4:
                    return
        logging.info(
            "Population analysis at line %d belongs to an earlier geometry than "
            "the final structure; its charges, dipole and orbitals are left out",
            population + 1,
        )
        self.data["charges"] = {
            k: v for k, v in (self.data.get("charges") or {}).items() if k == "APT"
        }
        self.data["dipole"] = self.data["dipoles"] = None
        self.data["mo_coeffs"] = {}
        self.data["orbital_energies"] = []
        self.data["mos"] = []
        self.data["multipoles"] = []
        self.data["hyperfine"] = []
        self.data["hyperfine_source"] = None
        for key in (
            "nbo_orbitals",
            "nbo_perturbation",
            "nbo_population",
            "nbo_configurations",
            "nbo_nao",
            "nbo_bending",
        ):
            if key in self.data:
                self.data[key] = []
        for key in ("nbo_totals", "nbo_totals_beta"):
            if key in self.data:
                self.data[key] = None

    @staticmethod
    def _rotation_between(source, target):
        """Rotation taking source coordinates onto target (Kabsch), or None."""
        if np is None or len(source) != len(target) or len(source) < 2:
            return None
        a = np.array(source, dtype=float)
        b = np.array(target, dtype=float)
        a = a - a.mean(axis=0)
        b = b - b.mean(axis=0)
        u, _s, vt = np.linalg.svd(a.T @ b)
        d = np.sign(np.linalg.det(vt.T @ u.T))
        rotation = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
        if np.abs((rotation @ a.T).T - b).max() > 0.05:
            return None  # not the same structure: do not invent a frame
        return rotation

    def _input_section_coords(self):
        """Coordinates typed in the input or read from the checkpoint; None for a Z-matrix."""
        start = next(
            (i for i, l in enumerate(self.lines) if "Symbolic Z-matrix:" in l), None
        )
        if start is None:
            found = self._checkpoint_structure(0, len(self.lines))
            return found[1] if found else None
        coords = []
        for line in self.lines[start + 2 :]:
            parts = line.split()
            if not parts:
                break
            if parts[0].upper() == "TV":
                continue  # a translation vector, not an atom
            if len(parts) == 5 and parts[1] in ("0", "-1"):
                parts.pop(1)  # the freeze flag
            try:
                coords.append([float(v) for v in parts[1:4]])
            except ValueError:
                return None
            if len(parts) != 4:
                return None
        return coords or None

    @staticmethod
    def _best_fit(coords, reference):
        """coords rigidly moved onto reference by least squares."""
        a = np.array(coords, dtype=float)
        b = np.array(reference, dtype=float)
        u, _s, vt = np.linalg.svd((a - a.mean(axis=0)).T @ (b - b.mean(axis=0)))
        d = np.sign(np.linalg.det(vt.T @ u.T))
        rotation = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
        return ((rotation @ (a - a.mean(axis=0)).T).T + b.mean(axis=0)).tolist()

    @staticmethod
    def _torque_free(coords, vectors):
        """vectors turned slightly so that their net torque about coords vanishes.

        The energy does not change when the molecule rotates, so its gradient
        has no net torque in the frame it was computed in. None when no small
        rotation achieves that.
        """
        x = np.array(coords, dtype=float)
        x = x - x.mean(axis=0)
        g = np.array(vectors, dtype=float)
        total = np.zeros(3)
        for _ in range(20):
            torque = np.cross(x, g).sum(axis=0)
            if np.abs(torque).max() < 1e-9:
                return g.tolist()
            jacobian = np.einsum("ij,ij->", x, g) * np.eye(3) - g.T @ x
            try:
                w = np.linalg.solve(jacobian, -torque)
            except np.linalg.LinAlgError:
                return None
            total += w
            if np.linalg.norm(total) > 0.3:
                return None
            angle = np.linalg.norm(w)
            if angle:
                k = w / angle
                g = (
                    g * math.cos(angle)
                    + np.cross(k, g) * math.sin(angle)
                    + np.outer(g @ k, k) * (1 - math.cos(angle))
                )
        return None

    def _synthetic_input_frames(self):
        """{standard table line: coords near the input orientation} above 50 atoms.

        Gaussian then prints only the standard orientation, while the forces
        stay in the input one. Each table is fitted onto the input section;
        the forces read beside it are then turned the last small way.
        """
        frames = {}
        if np is None or any(
            (m := _GEOMETRY_HEADER.match(l)) and m.group(1) != "Standard"
            for l in self.lines
        ):
            return frames
        reference = self._input_section_coords()
        if not reference:
            return frames
        for i, line in enumerate(self.lines):
            if _GEOMETRY_HEADER.match(line):
                _atoms, coords, _lattice = self._read_geometry(i)
                if len(coords) == len(reference):
                    frames[i] = self._best_fit(coords, reference)
        return frames

    def parse_gradients(self):
        """Read every force block as gradients (schema: gradient = -force).

        Gaussian prints forces in the input orientation, while data["coords"]
        is in the standard orientation, so the final gradient is rotated onto
        it. Otherwise the arrows would point the wrong way on the molecule.
        """
        self.data["gradients"] = []
        self.data["all_gradients"] = []
        self._input_frames = self._synthetic_input_frames()
        last_input = None
        for i, line in enumerate(self.lines):
            match = _GEOMETRY_HEADER.match(line)
            if match and (match.group(1) != "Standard" or i in self._input_frames):
                last_input = i
            if "Forces (Hartrees/Bohr)" not in line:
                continue
            block = self._read_force_block(i)
            if (
                block
                and last_input in self._input_frames
                and len(block) == len(self._input_frames[last_input])
            ):
                turned = self._torque_free(
                    self._input_frames[last_input], [g["vector"] for g in block]
                )
                if turned is None:
                    logging.warning(
                        "Gaussian: the forces at line %d have a net torque; "
                        "their orientation is approximate",
                        i + 1,
                    )
                else:
                    for g, vector in zip(block, turned):
                        g["vector"] = [float(v) for v in vector]
            if block:
                self.data["all_gradients"].append(
                    {"line": i, "grads": block, "geometry_line": last_input}
                )
        if not self.data["all_gradients"]:
            return
        final = self.data["all_gradients"][-1]
        grads = [dict(g, vector=list(g["vector"])) for g in final["grads"]]
        input_coords = None
        if final["geometry_line"] is not None:
            input_coords = self._input_geometry(final["geometry_line"])[1]
        if input_coords and self.data.get("coords"):
            rotation = self._rotation_between(input_coords, self.data["coords"])
            if rotation is not None:
                for g in grads:
                    g["vector"] = [float(v) for v in rotation @ np.array(g["vector"])]
            elif np is not None and len(input_coords) > 1:
                logging.info(
                    "Gaussian: the last forces belong to an earlier geometry than "
                    "the final structure; they are left out"
                )
                return
        self.data["gradients"] = grads

    def _input_geometry(self, header_idx):
        """(atoms, coords) of a table, in the input orientation where known."""
        atoms, coords, _lattice = self._read_geometry(header_idx)
        frames = getattr(self, "_input_frames", {})
        return atoms, frames.get(header_idx, coords)

    def _read_force_block(self, header_idx):
        """The gradient rows of the force table titled at header_idx."""
        block = []
        for line in self.lines[header_idx + 3 :]:
            parts = line.split()
            if len(parts) != 5:
                if line.strip().startswith("---"):
                    return block
                break
            try:
                idx, atomic_number = int(parts[0]), int(parts[1])
                force = [float(parts[2]), float(parts[3]), float(parts[4])]
            except ValueError:
                break
            block.append(
                {
                    "atom_idx": idx - 1,
                    "atom_sym": symbol_for(atomic_number),
                    "vector": [-v for v in force],
                }
            )
        return []  # cut off before its closing rule: the job is still writing it

    def _job_ranges(self):
        """(start, end) line ranges of each Link1 job step."""
        starts = [0] + [i + 1 for i, l in enumerate(self.lines) if _ends_job(l)]
        starts = sorted(set(s for s in starts if s < len(self.lines)))
        return list(zip(starts, starts[1:] + [len(self.lines)]))

    @staticmethod
    def _is_oniom(job):
        """Whether the lines of a job step belong to an ONIOM calculation."""
        return bool(
            re.search(r"\boniom\b", _route_text(job) or "", re.IGNORECASE)
        ) or any(_ONIOM_ENERGY.match(line) for line in job)

    def _oniom_ranges(self):
        """(start, end) line ranges of the job steps that are ONIOM calculations."""
        return [
            (start, end)
            for start, end in self._job_ranges()
            if self._is_oniom(self.lines[start:end])
        ]

    def parse_trajectory(self):
        """One entry per optimization point in data["scan_steps"].

        A job step without a "Step number" line is not an optimization: the
        Freq step of Opt Freq also prints forces and a convergence table, and
        must not appear as one more cycle. Coordinates stay in the input
        orientation, the frame the forces are printed in; the standard
        orientation may be rotated from one point to the next.
        """
        self.data["scan_steps"] = []
        self._scan_offsets = {}
        ranges = self._job_ranges()
        irc = [
            r for r in ranges if any(_IRC_BANNER in l for l in self.lines[r[0] : r[1]])
        ]
        if irc:
            # The reaction path is the result; the TS search before it is not.
            previous = 0
            for start, end in irc:
                first = len(self.data["scan_steps"])
                self._read_irc(start, end)
                previous = self._join_irc(previous, first)
            return
        for start, end in ranges:
            job = self.lines[start:end]
            if any(_STEP.match(line) for line in job) and self._optimizes(job):
                self._read_optimization(start, end)
            elif any(line.strip() == _RIGID_SCAN for line in job):
                self._read_rigid_scan(start, end)

    @staticmethod
    def _optimizes(job):
        """False for a job step whose route asks for no optimization.

        The Freq step of Opt Freq checks the stationary point with one more
        "Step number" that is not a cycle. A job without a route is kept.
        """
        route = _route_text(job)
        return route is None or bool(_OPT_KEYWORD.search(route))

    def _scan_offset(self, start):
        """Points read from the jobs before line *start*, whose numbering goes on."""
        offset = max((s["scan_step_id"] for s in self.data["scan_steps"]), default=0)
        self._scan_offsets[start] = offset
        return offset

    def _read_rigid_scan(self, start, end):
        """Append one point per single-point energy of a rigid (Scan) job."""
        self.data["is_scan"] = True
        grads_at = {g["line"]: g["grads"] for g in self.data["all_gradients"]}
        geometry, points = None, []
        correlated = False
        offset = self._scan_offset(start)
        oniom = self._is_oniom(self.lines[start:end])
        for i in range(start, end):
            line = self.lines[i]
            method = None if oniom else _METHOD_ENERGY.search(line)
            if method and points:
                points[-1]["energy"] = _float_d(method.group(1))
                correlated = True
                continue
            header = _GEOMETRY_HEADER.match(line)
            if header:
                if header.group(1) != "Standard" or geometry is None:
                    geometry = self._input_geometry(i)
                continue
            if i in grads_at:
                if points:
                    points[-1]["gradients"] = grads_at[i]
                continue
            scf = _ONIOM_ENERGY.match(line) if oniom else _SCF_DONE.match(line)
            if scf and geometry is None and points and not correlated:
                # SCF=XQC prints the SCF that failed, then the converged one.
                points[-1]["energy"] = _float_d(scf.group(1))
            elif scf and geometry is not None:
                correlated = False
                atoms, coords = geometry
                points.append(
                    {
                        "type": "scan_step",
                        "scan_step_id": offset + len(points) + 1,
                        "step": 1,
                        "energy": _float_d(scf.group(1)),
                        "atoms": atoms,
                        "coords": coords,
                        "convergence": {},
                        "gradients": [],
                    }
                )
                geometry = None
        job = self.lines[start:end]
        if not oniom and _is_post_scf(job) and not any(map(_ends_job, job)):
            points = points[:-1]  # still running: the energy may be the SCF one
        names, values = self._rigid_scan_values(start, end)
        if len(values) == len(points):
            for point, row in zip(points, values):
                self._set_scan_position(point, row, names)
        self.data["scan_steps"].extend(points)

    @staticmethod
    def _set_scan_position(step, values, labels):
        """Give *step* the coordinates of its scan point, named when there are several."""
        for n, value in enumerate(values, 1):
            step["scan_coord" if n == 1 else f"scan_coord{n}"] = value
        if len(values) > 1:
            step["scan_labels"] = tuple(labels)

    def _rigid_scan_values(self, start, end):
        """(scanned variables, their values per point) of the end-of-scan summary."""
        for i in range(start, end):
            if "Summary of the potential surface scan:" not in self.lines[i]:
                continue
            head = "".join(self.lines[i + 1 : i + 2]).split()
            names = head[1 : head.index("SCF")] if "SCF" in head else head[1:2]
            values = []
            for line in self.lines[i + 3 : end]:
                parts = line.split()
                if len(parts) < len(names) + 2 or not parts[0].isdigit():
                    break
                try:
                    values.append([float(v) for v in parts[1 : len(names) + 1]])
                except ValueError:
                    break
            return names, values
        return [], []

    def _irc_structure(self, title_idx):
        """(atoms, coords) of the CURRENT STRUCTURE table below title_idx."""
        atoms, coords = [], []
        dashes = 0
        for line in self.lines[title_idx + 1 : title_idx + 400]:
            if line.strip().startswith("---"):
                dashes += 1
                if dashes == 3:
                    break
                continue
            parts = line.split()
            if dashes != 2 or len(parts) != 5:
                continue
            try:
                atoms.append(symbol_for(int(parts[1])))
                coords.append([float(v) for v in parts[2:5]])
            except ValueError:
                return [], []
        return atoms, coords

    def _checkpoint_structure(self, start, end):
        """(atoms, coords) of the "Sym,0,x,y,z" rows read from the checkpoint."""
        for i in range(start, end):
            line = self.lines[i]
            if (
                "found in file" not in line
                and "Structure from the checkpoint" not in line
            ):
                continue
            atoms, coords = [], []
            for row in self.lines[i + 1 : end]:
                parts = row.strip().split(",")
                try:
                    if len(parts) not in (4, 5):
                        raise ValueError(row)
                    xyz = [float(v) for v in parts[-3:]]
                except ValueError:
                    if atoms:
                        break
                    continue
                atoms.append(re.sub(r"[^A-Za-z].*$", "", parts[0]))
                coords.append(xyz)
            if atoms:
                return atoms, coords
        return None

    def _read_irc(self, start, end):
        """Append the reaction path, ordered from the reverse end to the forward end."""
        grads_at = {g["line"]: g["grads"] for g in self.data["all_gradients"]}
        energy, grads, geometry, direction = None, [], None, 1.0
        ts, path = None, []
        oniom = self._is_oniom(self.lines[start:end])
        for i in range(start, end):
            line = self.lines[i]
            if _GEOMETRY_HEADER.match(line):
                geometry = self._input_geometry(i)
                continue
            printed = _printed_energy(line, oniom)
            if printed is not None:
                energy = printed
                continue
            if i in grads_at:
                grads = grads_at[i]
                continue
            match = _IRC_DIRECTION.match(line)
            if match:
                direction = -1.0 if match.group(1) == "REVERSE" else 1.0
                continue
            match = _IRC_POINT.match(line)
            if not match:
                continue
            if int(match.group(1)) == 0:
                if ts is None:
                    ts = self._irc_ts(start, i, geometry, oniom)
                continue
            if i + 1 >= end or "CURRENT STRUCTURE" not in self.lines[i + 1]:
                continue
            atoms, coords = self._irc_structure(i + 1)
            net = None
            for row in self.lines[i + 1 : min(i + 400, end)]:
                found = _IRC_NET.search(row)
                if found:
                    net = float(found.group(1))
                    break
            if atoms and energy is not None and net is not None:
                path.append((direction * net, energy, atoms, coords, grads))
        if ts is not None:
            if path and np is not None and len(ts[3]) == len(path[0][3]):
                # The checkpoint frame may be shifted from the path's.
                nearest = min(path, key=lambda p: abs(p[0]))
                ts = (0.0, ts[1], ts[2], self._best_fit(ts[3], nearest[3]), [])
            path.append(ts)
        path.sort(key=lambda p: p[0])
        for n, (coord, e, atoms, coords, g) in enumerate(path):
            self.data["scan_steps"].append(
                {
                    "type": "scan_step",
                    "scan_step_id": n + 1,
                    "step": 1,
                    "energy": e,
                    "atoms": atoms,
                    "coords": coords,
                    "convergence": {},
                    "gradients": g,
                    "scan_coord": coord,
                }
            )

    def _join_irc(self, previous, first):
        """Number the points from *first* on after those of the IRC jobs before.

        A forward and a reverse job from one transition state are one path, which
        is sorted again and keeps that state once. *previous* is where the path of
        the job before starts; returns where the last path starts.
        """
        steps = self.data["scan_steps"]
        old, new = steps[previous:first], steps[first:]
        if not old or not new:
            return previous
        low, high = (new, old) if new[0]["scan_coord"] < 0 else (old, new)
        if (
            low[-1]["scan_coord"] == 0.0 == high[0]["scan_coord"]
            and low[0]["scan_coord"] < 0 < high[-1]["scan_coord"]
            and low[-1]["atoms"] == high[0]["atoms"]
            and abs(low[-1]["energy"] - high[0]["energy"]) < 1e-5
        ):
            steps[previous:] = low + high[1:]
            first = previous
        for n, step in enumerate(steps):
            step["scan_step_id"] = n + 1
        return first

    def _irc_ts(self, start, point_line, geometry, oniom):
        """(0.0, energy, atoms, coords, []) of the transition state, or None."""
        chk_energy = None
        for line in self.lines[start:point_line]:
            found = _IRC_CHK_ENERGY.match(line)
            if found:
                chk_energy = float(found.group(1))
        energy = None
        for line in reversed(self.lines[:point_line]):
            energy = _printed_energy(line, oniom)
            if energy is not None:
                break
        if chk_energy is not None and (
            energy is None or abs(energy - chk_energy) > 1e-6
        ):
            energy = chk_energy
        if geometry is None:
            geometry = self._checkpoint_structure(start, point_line)
        if geometry is None or energy is None:
            return None
        return (0.0, energy, geometry[0], geometry[1], [])

    def _read_optimization(self, start, end):
        """Append the optimization points found in lines[start:end]."""
        steps = self.data["scan_steps"]
        grads_at = {g["line"]: g["grads"] for g in self.data["all_gradients"]}
        current = {"energy": None, "geometry": None, "grads": [], "conv": {}}
        counts = {}
        scan = any("on scan point" in line for line in self.lines[start:end])
        oniom = self._is_oniom(self.lines[start:end])
        offset = self._scan_offset(start)

        def flush(point):
            if current["geometry"] is None or current["energy"] is None:
                return
            atoms, coords = current["geometry"]
            counts[point] = counts.get(point, 0) + 1
            steps.append(
                {
                    "type": "scan_step" if scan else "opt_cycle",
                    "scan_step_id": offset + point,
                    "step": counts[point],
                    "energy": current["energy"],
                    "atoms": atoms,
                    "coords": coords,
                    "convergence": dict(current["conv"]),
                    "gradients": current["grads"],
                }
            )
            current.update(energy=None, geometry=None, grads=[], conv={})

        point = 1
        # Point whose "Step number" line was read; its convergence table follows
        closed = None
        for i in range(start, end):
            line = self.lines[i]
            header = _GEOMETRY_HEADER.match(line)
            if header:
                if closed is not None:
                    flush(closed)
                    closed = None
                if header.group(1) != "Standard" or current["geometry"] is None:
                    current["geometry"] = self._input_geometry(i)
                continue
            energy = _printed_energy(line, oniom)
            if energy is not None:
                current["energy"] = energy
                continue
            if i in grads_at:
                current["grads"] = grads_at[i]
                continue
            row = _CONVERGED_ROW.match(line)
            if row:
                current["conv"][" ".join(row.group(1).split())] = {
                    "value": row.group(2),
                    "tolerance": row.group(3),
                    "converged": row.group(4),
                }
                continue
            step = _STEP.match(line)
            if step:
                # This line closes the geometry above it; its scan point number
                # names that same point, so it is read before flushing.
                if step.group(2):
                    point = int(step.group(2))
                if closed is not None:
                    flush(closed)
                closed = point
        job = self.lines[start:end]
        if closed is None and not current["grads"] and not oniom and _is_post_scf(job):
            return  # still running: the energy may be the SCF one
        flush(point if closed is None else closed)

    def parse_scan_results_table(self):
        """Attach the scanned coordinate from each scan's end-of-job summary table."""
        offsets = getattr(self, "_scan_offsets", {})
        for start, end in self._job_ranges():
            self._attach_scan_values(self.lines[start:end], offsets.get(start, 0))

    def _attach_scan_values(self, lines, offset):
        """The scanned coordinate of one job's points, numbered from offset + 1."""
        scan_names = {}
        for line in lines:
            match = _SCANNED.match(line)
            if match:
                name = match.group(1)
                scan_names.setdefault(name, match.group(2) or name)
        if not scan_names:
            return
        names = list(scan_names)
        values = {name: [] for name in names}
        for i, line in enumerate(lines):
            if "Summary of Optimized Potential Surface Scan" not in line:
                continue
            for row_line in lines[i + 1 :]:
                row = row_line.split()
                if not row or row_line.strip().startswith("---"):
                    break
                if row[0] in values:
                    # F10.5 columns touch past -100: "161.22710-180.00605".
                    rest = row_line.split(None, 1)[1]
                    values[row[0]].extend(
                        float(v) for v in re.findall(r"-?\d+\.\d+", rest)
                    )
            break
        for step in self.data["scan_steps"]:
            idx = step.get("scan_step_id", 0) - 1 - offset
            if 0 <= idx < min(map(len, values.values())):
                self._set_scan_position(
                    step, [values[name][idx] for name in names], scan_names.values()
                )
