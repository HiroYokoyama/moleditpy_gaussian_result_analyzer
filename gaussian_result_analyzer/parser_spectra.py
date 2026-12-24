"""Vibrational modes, thermochemistry, TD-DFT and NMR from a Gaussian log."""

import re
import logging

from .parser_structure import _GEOMETRY_HEADER, _STEP

#: Imaginary vibrations smaller than this (cm^-1) are counted but marked "soft":
#: often numerical noise (methyl rotors, grid, loose convergence), but not always.
IMAGINARY_FREQ_THRESHOLD = 10.0

KCAL_PER_HARTREE = 627.5094740631
EV_TO_CM = 8065.543937


def classify_imaginary(freqs):
    """Every negative frequency, as Gaussian prints it and cclib reports it; and the soft ones."""
    imaginary = [f for f in freqs if f < 0]
    soft = [f for f in imaginary if f > -IMAGINARY_FREQ_THRESHOLD]
    return imaginary, soft


def format_imaginary(imaginary, soft):
    """'-521.4, -4.7 cm-1; 1 below 10 cm-1 (may be numerical noise; check the mode)', or '' when there are none."""
    if not imaginary:
        return ""
    text = ", ".join(f"{f:.1f}" for f in imaginary) + " cm-1"
    if soft:
        text += (
            f"; {len(soft)} below {IMAGINARY_FREQ_THRESHOLD:.0f} cm-1"
            " (may be numerical noise; check the mode)"
        )
    return text


_EXCITED = re.compile(
    r"^\s*Excited State\s+(\d+):\s+(\S+)\s+(-?\d+\.\d+)\s+eV\s+(-?\d+\.\d+)\s+nm\s+"
    r"f=\s*(-?\d+\.\d+)(?:\s+<S\*\*2>=\s*(-?\d+\.\d+))?"
)
_SPIN_NAMES = {
    "SINGLET": 1,
    "DOUBLET": 2,
    "TRIPLET": 3,
    "QUARTET": 4,
    "QUINTET": 5,
    "SEXTET": 6,
}


def multiplicity_of(label):
    """Spin multiplicity named in an excited-state label ("Triplet-A2"), or None."""
    return _SPIN_NAMES.get(label.split("-")[0].upper())


_TRANSITION = re.compile(r"^\s*(\d+[AB]?)\s*(->|<-)\s*(\d+[AB]?)\s+(-?\d+\.\d+)\s*$")


_SHIELDING = re.compile(
    r"^\s*(\d+)\s+([A-Za-z]{1,3})\s+Isotropic\s*=\s*(-?\d+\.\d+)"
    r"\s+Anisotropy\s*=\s*(-?\d+\.\d+)"
)
_D = r"[-+]?\d*\.\d+[DdEe][-+]?\d+"


def _float_d(text):
    """Float from Fortran notation, which writes the exponent with a D."""
    return float(text.replace("D", "E").replace("d", "e"))


_FREQUENCY_HEADER = "Harmonic frequencies (cm**-1), IR intensities"


class _SpectraParsingMixin:
    """Parsing of spectra and thermochemistry."""

    @staticmethod
    def _format_frequency_set_label(index, total, opt_step, is_final, modes):
        """Human-readable label for a frequency block in a multi-block job."""
        if is_final and index == total - 1:
            kind = "Final Freq"
        elif opt_step is not None:
            kind = f"Opt Step {opt_step}"
        else:
            kind = f"Freq {index + 1}"
        imaginary, _soft = classify_imaginary([m.get("freq", 0.0) for m in modes])
        return f"#{index + 1}: {kind} ({len(imaginary)} imag)"

    def _parse_frequency_block(self, start, block_end, n_atoms):
        """Parse one Harmonic frequencies section within [start, block_end)."""
        modes = []
        current = []
        has_ir = False
        has_raman = False
        i = start
        while i < block_end:
            stripped = self.lines[i].strip()
            if stripped.startswith("Frequencies ---"):
                current = []  # the HPModes table; the 3-per-row one follows it
            elif stripped.startswith("Frequencies --"):
                values = [float(v) for v in stripped.split("--", 1)[1].split()]
                current = [
                    {"freq": v, "ir": 0.0, "raman": 0.0, "vector": []} for v in values
                ]
                modes.extend(current)
            elif stripped.startswith("Red. masses --"):
                self._column(current, "reduced_mass", stripped)
            elif stripped.startswith("Frc consts  --"):
                self._column(current, "force_constant", stripped)
            elif stripped.startswith("IR Inten    --"):
                has_ir = True
                self._column(current, "ir", stripped)
            elif stripped.startswith("Raman Activ --"):
                has_raman = True
                self._column(current, "raman", stripped)
            elif stripped.startswith("Depolar (P) --"):
                self._column(current, "depolar_p", stripped)
            elif stripped.startswith("Depolar (U) --"):
                self._column(current, "depolar_u", stripped)
            elif stripped.startswith("Rot. str.   --"):
                self._column(current, "vcd", stripped)
            elif stripped.startswith("Atom  AN") and current:
                i = self._read_mode_vectors(i + 1, current, n_atoms)
                continue
            elif stripped.startswith("- Thermochemistry -"):
                break
            i += 1
        return modes, has_ir, has_raman

    def parse_frequencies(self):
        """Normal modes from all Harmonic frequencies sections with their geometries.

        Only the 3-per-row table is read. Freq=HPModes prints a higher-precision
        table first and this one after it, so the two never need merging.
        """
        self.data["frequencies"] = []
        self.data["frequency_sets"] = []
        blocks = self._frequency_block_starts()
        if not blocks:
            return
        self.data["freq_coords"] = []
        n_atoms = len(self.data.get("atoms", []))
        frequency_sets = []
        fallback = []  # modes of another molecule, when the file has no others
        for idx, (start, opt_step, is_final) in enumerate(blocks):
            block_end = blocks[idx + 1][0] if idx + 1 < len(blocks) else len(self.lines)
            modes, has_ir, has_raman = self._parse_frequency_block(
                start, block_end, n_atoms
            )
            if not modes:
                continue  # the job is still running
            coords = self._frequency_geometry(start)
            if coords is None:
                fallback = modes
                continue
            fset = {
                "opt_step": opt_step,
                "is_final": is_final,
                "coords": coords or self.data.get("coords", []),
                "frequencies": modes,
                "has_ir": has_ir,
                "has_raman": has_raman,
            }
            if frequency_sets and self._same_modes(frequency_sets[-1], fset):
                frequency_sets.pop()  # Freq=Anharmonic prints the block again
            frequency_sets.append(fset)
            self.data["freq_coords"] = coords

        for index, fset in enumerate(frequency_sets):
            fset["index"] = index
            fset["label"] = self._format_frequency_set_label(
                index,
                len(frequency_sets),
                fset["opt_step"],
                fset["is_final"],
                fset["frequencies"],
            )
        self.data["frequency_sets"] = frequency_sets
        self.data["frequencies"] = (
            frequency_sets[-1]["frequencies"] if frequency_sets else fallback
        )

    @staticmethod
    def _same_modes(first, second):
        """Whether two blocks list the same frequencies at the same geometry."""
        return first["coords"] == second["coords"] and [
            m["freq"] for m in first["frequencies"]
        ] == [m["freq"] for m in second["frequencies"]]

    def _frequency_block_starts(self):
        """(line, optimization step or None, after convergence) of each block.

        Gaussian prints "Step number N" after the forces, so a block belongs to the
        next one. The Freq step of Opt Freq also prints a step 1; it is not a cycle.
        """
        blocks = []
        converged = False
        for job_start, job_end in self._job_ranges():
            job = self.lines[job_start:job_end]
            starts, steps = [], []
            located = None
            for i, line in enumerate(job, job_start):
                if line.strip().startswith(_FREQUENCY_HEADER):
                    starts.append(i)
                    continue
                step = _STEP.match(line)
                if step:
                    steps.append((i, int(step.group(1))))
                elif (
                    "Stationary point found." in line
                    or "Optimization completed." in line
                ):
                    located = i
            if not self._optimizes(job):
                blocks += [(i, None, converged) for i in starts]
                continue
            if not starts and not steps:
                continue  # the "internal job step" line between two jobs
            for i in starts:
                following = next((n for line, n in steps if line > i), None)
                if following is not None:
                    blocks.append((i, following, False))
                elif located is not None and i > located:
                    blocks.append((i, None, True))
                else:
                    blocks.append((i, steps[-1][1] + 1 if steps else 1, False))
            converged = located is not None and not (steps and steps[-1][0] > located)
        return blocks

    def _frequency_geometry(self, start):
        """Coordinates of the last orientation table above line start, the modes' frame.

        Empty when there is no table; None when it holds another molecule.
        """
        for i in range(start - 1, -1, -1):
            if _GEOMETRY_HEADER.match(self.lines[i]):
                atoms, coords, _lattice = self._read_geometry(i)
                if atoms == self.data.get("atoms"):
                    return coords
                return None
        return []

    @staticmethod
    def _column(modes, key, stripped):
        """Assign one numeric column of a Frequencies block to each of its modes.

        A value too wide for its field is printed as asterisks: None.
        """
        values = stripped.split("--", 1)[1].split()
        for mode, text in zip(modes, values):
            if text.startswith("*"):
                mode[key] = None
                continue
            try:
                mode[key] = float(text)
            except ValueError:
                logging.debug("Unparseable %s value %r", key, text)

    def _read_mode_vectors(self, start, modes, n_atoms):
        """Read one block's displacement rows; returns the next line index.

        A job with frozen atoms lists only the others, by their number.
        """
        if n_atoms:
            for mode in modes:
                mode["vector"] = [(0.0, 0.0, 0.0)] * n_atoms
        i = start
        while i < len(self.lines) and (n_atoms == 0 or i - start < n_atoms):
            parts = self.lines[i].split()
            if len(parts) != 2 + 3 * len(modes) or not parts[0].isdigit():
                break
            try:
                values = [float(v) for v in parts[2:]]
            except ValueError:
                break
            atom = int(parts[0]) - 1
            if n_atoms and not 0 <= atom < n_atoms:
                break
            for k, mode in enumerate(modes):
                vector = tuple(values[k * 3 : k * 3 + 3])
                if n_atoms:
                    mode["vector"][atom] = vector
                else:
                    mode["vector"].append(vector)
            i += 1
        return i

    def _untitled_thermochemistry(self):
        """Line of the last Temperature row that zero-point corrections follow."""
        start = None
        for i, line in enumerate(self.lines[:-1]):
            if re.match(r"^\s*Temperature\s+\d+\.\d+\s+Kelvin", line) and (
                "Zero-point correction" in self.lines[i + 1]
            ):
                start = i
        return start

    def parse_thermal(self):
        """Thermochemistry, in Hartree (Gaussian prints kcal/mol and cal/mol-K)."""
        self.data["thermal"] = {}
        start = None
        for i, line in enumerate(self.lines):
            if line.strip() == "- Thermochemistry -":
                start = i
        if start is None:
            start = self._untitled_thermochemistry()
        if start is None:
            return
        data = self.data["thermal"]
        values = {}
        contributions = {}
        for line in self.lines[start:]:
            match = re.match(r"^\s*Temperature\s+(\d+\.\d+)\s+Kelvin", line)
            if match:
                data["temperature"] = float(match.group(1))
                continue
            match = re.match(
                r"^\s*(Zero-point correction|Thermal correction to [\w ]+?|"
                r"Sum of electronic and [\w -]+?)\s*=\s*(-?\d+\.\d+)",
                line,
            )
            if match:
                values[match.group(1)] = float(match.group(2))
                continue
            match = re.match(
                r"^\s*(Total|Electronic|Translational|Rotational|Vibrational)\s+"
                r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$",
                line,
            )
            if match and match.group(1) not in contributions:
                contributions[match.group(1)] = (
                    float(match.group(2)),
                    float(match.group(4)),
                )
            if "Total Bot" in line:
                break
        zpe = values.get("Zero-point correction")
        zpe_sum = values.get("Sum of electronic and zero-point Energies")
        if zpe is None or zpe_sum is None:
            return
        data["zpe"] = zpe
        data["electronic_energy"] = zpe_sum - zpe
        data["thermal_energy"] = values.get("Sum of electronic and thermal Energies")
        data["enthalpy"] = values.get("Sum of electronic and thermal Enthalpies")
        data["gibbs"] = values.get("Sum of electronic and thermal Free Energies")
        data["enthalpy_corr"] = values.get("Thermal correction to Enthalpy")
        data["gibbs_corr"] = values.get("Thermal correction to Gibbs Free Energy")
        energy_corr = values.get("Thermal correction to Energy")
        temperature = data.get("temperature", 298.15)

        def ts(key):
            """T*S in Hartree for one row of the contribution table."""
            if key not in contributions:
                return None
            return temperature * contributions[key][1] / 1000.0 / KCAL_PER_HARTREE

        def thermal(key):
            """E(thermal) in Hartree for one row of the contribution table."""
            if key not in contributions:
                return None
            return contributions[key][0] / KCAL_PER_HARTREE

        data["entropy"] = ts("Total")
        data["s_el"] = ts("Electronic")
        data["s_vib"] = ts("Vibrational")
        data["s_rot"] = ts("Rotational")
        data["s_trans"] = ts("Translational")
        vib = thermal("Vibrational")
        # Gaussian's vibrational E(thermal) includes the zero-point energy; the
        # table this fills reports the two separately.
        data["corr_vib"] = vib - zpe if vib is not None else None
        data["corr_rot"] = thermal("Rotational")
        data["corr_trans"] = thermal("Translational")
        data["corr_zpe"] = zpe
        data["corr_total"] = energy_corr
        if energy_corr is not None:
            data["corr_thermal_total"] = energy_corr - zpe
        freqs = [f.get("freq", 0.0) for f in self.data.get("frequencies", [])]
        imaginary, soft = classify_imaginary(freqs)
        data["imaginary_freq_count"] = len(imaginary)
        data["imaginary_freqs"] = imaginary
        data["soft_imaginary_count"] = len(soft)

    def parse_tddft(self):
        """Excited states of the last TD/CIS section, length and velocity gauge."""
        self.data["tddft"] = []
        states = {}
        order = []
        start = None
        for i, line in enumerate(self.lines):
            if "Excitation energies and oscillator strengths:" in line:
                start = i
        if start is None:
            return
        current = None
        for line in self.lines[start:]:
            match = _EXCITED.match(line)
            if match:
                ev = float(match.group(3))
                state = {
                    "state": int(match.group(1)),
                    "label": match.group(2),
                    "mult": multiplicity_of(match.group(2)),
                    "energy_ev": ev,
                    "energy_nm": float(match.group(4)),
                    "energy_cm": ev * EV_TO_CM,
                    "osc": float(match.group(5)),
                    "osc_len": float(match.group(5)),
                    "osc_vel": 0.0,
                    "rotatory_strength": 0.0,
                    "rot_len": 0.0,
                    "rot_vel": 0.0,
                    "transitions": [],
                }
                if match.group(6) is not None:
                    state["s2"] = float(match.group(6))
                states[state["state"]] = state
                order.append(state["state"])
                current = state
                continue
            if current is not None:
                match = _TRANSITION.match(line)
                if match:
                    # Gaussian's own orbital numbers, as the MO window shows them.
                    current["transitions"].append(
                        f"{match.group(1)} {match.group(2)} {match.group(3)} "
                        f"(coeff: {match.group(4)})"
                    )
        self._read_gauge_tables(states, start)
        self.data["tddft"] = [states[k] for k in order]

    def _read_gauge_tables(self, states, before):
        """Velocity-gauge and rotatory strengths from the tables printed above
        the excited state list. Each table announces its columns in a "state"
        header, which is what decides how its rows are read."""
        begin = max(0, before - 12 * (len(states) + 4))
        section = None
        title = ""
        for line in self.lines[begin:before]:
            parts = line.split()
            if parts and parts[0] == "state":
                # Osc.(frdel) is the mixed length-velocity strength, not velocity.
                if "velocity dipole moments" in title and "Osc." in line:
                    section = "vel"
                elif "R(length)" in line:
                    section = "rot_len"
                elif "R(velocity)" in line:
                    section = "rot_vel"
                else:
                    section = None
                continue
            title = line
            if section is None or len(parts) < 5 or not parts[0].isdigit():
                continue
            state = states.get(int(parts[0]))
            if state is None:
                continue
            try:
                if section == "vel":
                    state["osc_vel"] = float(parts[-1])
                elif section == "rot_vel":
                    state["rot_vel"] = float(parts[4])
                else:
                    state["rot_len"] = float(parts[4])
                    state["rotatory_strength"] = state["rot_len"]
            except ValueError:
                logging.debug("TD: unparseable table row %r", line)

    def parse_nmr(self):
        """Isotropic shieldings and, with NMR=SpinSpin, total J couplings in Hz."""
        self.data["nmr_shielding"] = []
        self.data["nmr_couplings"] = []
        self.data["nics"] = []
        start = None
        for i, line in enumerate(self.lines):
            if "Magnetic shielding tensor (ppm)" in line:
                start = i
        if start is None:
            return
        for line in self.lines[start:]:
            match = _SHIELDING.match(line)
            if match:
                self.data["nmr_shielding"].append(
                    {
                        "atom_idx": int(match.group(1)) - 1,
                        "atom_sym": match.group(2),
                        "shielding": float(match.group(3)),
                        "anisotropy": float(match.group(4)),
                    }
                )
        ghosts = self.data.get("atom_ghost") or []
        coords = self.data.get("coords") or []
        for entry in self.data["nmr_shielding"]:
            idx = entry["atom_idx"]
            entry["ghost"] = entry["atom_sym"] == "Bq" or (
                0 <= idx < len(ghosts) and ghosts[idx]
            )
            if entry["ghost"]:
                self.data["nics"].append(
                    {
                        "atom_idx": idx,
                        "nics": -entry["shielding"],
                        "coords": coords[idx] if 0 <= idx < len(coords) else None,
                    }
                )
        for i, line in enumerate(self.lines):
            if line.strip().startswith("Total nuclear spin-spin coupling J (Hz)"):
                self._read_lower_triangle(i + 1)

    def _read_lower_triangle(self, start):
        """Read a lower-triangular J matrix, printed in blocks of five columns."""
        couplings = {}
        columns = []
        for line in self.lines[start:]:
            parts = line.split()
            if not parts:
                break
            if all(p.isdigit() for p in parts):
                columns = [int(p) - 1 for p in parts]
                continue
            values = re.findall(_D, line)
            if not parts[0].isdigit() or not values or not columns:
                break
            row = int(parts[0]) - 1
            for column, text in zip(columns, values):
                if column < row:
                    couplings[(column, row)] = _float_d(text)
        self.data["nmr_couplings"] = [
            {"atom_idx1": a, "atom_idx2": b, "coupling": j}
            for (a, b), j in sorted(couplings.items())
        ]
