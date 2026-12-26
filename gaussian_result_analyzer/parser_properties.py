"""Charges, dipole, spin, dispersion, post-HF energies and NBO from a Gaussian log."""

import logging
import math
import re

try:
    import numpy as np
except ImportError:  # the pytest-only CI job has no numpy
    np = None

from .parser_structure import _GEOMETRY_HEADER, _route_text

#: Debye per atomic unit of dipole moment
AU_TO_DEBYE = 2.541746473

_ATOM_CHARGE = re.compile(
    r"^\s*(\d+)\s+([A-Za-z]{1,3})\s+(-?\d+\.\d+)(?:\s+(-?\d+\.\d+))?"
)
_DIPOLE = re.compile(
    r"X=\s*(-?\d+\.\d+)\s+Y=\s*(-?\d+\.\d+)\s+Z=\s*(-?\d+\.\d+)\s+Tot=\s*(-?\d+\.\d+)"
)
#: The dipole (a.u.) of the density whose forces follow, fused columns included.
_FORCE_DIPOLE = re.compile(
    r"^ Dipole        =" + r"\s*(-?\d\.\d+D[-+]\d\d)" * 3 + r"\s*$"
)
_POPULATION = re.compile(r"Population analysis using the (.+?) (Density|trans dens)")
_EXCITED_STATE = re.compile(r"^\s*Excited State\s+(\d+):")
_S2 = re.compile(r"^\s*<Sx>=.*<S\*\*2>=\s*(-?\d+\.\d+)")
#: The method whose amplitudes a job converges, as its route names it.
_CLUSTER_METHOD = re.compile(r"QCISD|CISD|CCSD|CCD|CID|\bBD\b")
_DISPERSION = re.compile(r"Dispersion energy=\s*(-?\d+\.\d+)\s+Hartrees")
_NBO_ROW = re.compile(
    r"^\s*(\d+)\.\s+((?:BD|CR|LP|LV|RY|3C|3Cn)\*?\s*\(\s*\d+\))\s*(.+?)\s+"
    r"(\d+\.\d+)\s+(-?\d+\.\d+)"
)
_E2_ROW = re.compile(
    r"^\s*(\d+)\.\s+(.+?)\s*/\s*(\d+)\.\s+(.+?)\s+"
    r"(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$"
)
# NBO 7 prints the same E(2) table without the "/" between donor and acceptor.
_E2_ROW_NBO7 = re.compile(
    r"^\s*(\d+)\.\s+(\S.*?\S)\s+(\d+)\.\s+(\S.*?\S)\s+"
    r"(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$"
)
_NBO_TOTAL = re.compile(
    r"^\s*(Total Lewis|Valence non-Lewis|Rydberg non-Lewis|Total non-Lewis)"
    r"\s+(\d+\.\d+)\s+\(\s*(\d+\.\d+)%"
)
_NPA_ROW = re.compile(
    r"^\s*([A-Z][a-z]?)\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+"
    r"(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)(?:\s+-?\d+\.\d+)?\s*$"
)
_CONFIG_ORBITAL = re.compile(r"(\d+[a-z][a-z0-9]*)\(\s*(\d+\.\d+)\)", re.IGNORECASE)
_NAO_ROW = re.compile(
    r"^\s*(\d+)\s+([A-Z][a-z]?)\s*(\d+)\s+(\S+)\s+"
    r"(Cor|Val|Ryd)\(\s*([^)]+)\)\s+(\d+\.\d+)(?:\s+(-?\d+\.\d+))?\s*$"
)
_BENDING_ROW = re.compile(
    r"^\s*(\d+)\.\s+(.+?)\s{2,}"
    r"((?:--|-?\d+\.\d+)(?:\s+(?:--|-?\d+\.\d+)){7})\s*$"
)
_D_FLOAT = r"(-?\d*\.\d+(?:[DdEe][-+]?\d+)?)"
#: NBO 7 spaces the slashes; Gaussian's built-in NBO 3.1 does not.
_HYBRID_HEADER = re.compile(r"Bond orbital\s*/\s*Coefficients\s*/\s*Hybrids")
_NBO_SPIN_BANNER = re.compile(r"^\s*\*{3,}\s*(Alpha|Beta)\s+spin orbitals\s*\*{3,}\s*$")


def _float_d(text):
    """Float from Fortran notation, which writes the exponent with a D."""
    return float(text.replace("D", "E").replace("d", "e"))


def _split_atom_label(line):
    """Split a table row, separating a fused label such as "Cl101" from 100 on."""
    return re.sub(r"^\s*([A-Z][a-z]?)(\d+)(?=\s)", r"\1 \2", line).split()


class _PropertyParsingMixin:
    """Parsing of scalar and per-atom properties."""

    def _nbo_run_start(self):
        """Line where the last NBO analysis begins: its first table after an SCF.

        An optimization runs NBO at its first and last geometry, and Opt Freq
        once more; the tables read here must come from the run that
        parse_charges takes the NBO charges from.
        """
        start, armed = 0, True
        for i, line in enumerate(self.lines):
            if line.lstrip().startswith("SCF Done:"):
                armed = True
            elif armed and (
                "Summary of Natural Population Analysis" in line
                or "natural atomic orbital occupancies" in line.lower()
            ):
                start, armed = i, False
        return start

    def _nbo_spin_ranges(self):
        """(spin, first, end) line ranges whose NBO tables belong together.

        An open-shell job analyses the alpha and the beta set separately, each
        under its own banner in the last NBO run; spin is then "alpha" or
        "beta". A closed-shell job has one range, the whole file, spin None.
        """
        run = self._nbo_run_start()
        banners = [
            (i, match.group(1).lower())
            for i in range(run, len(self.lines))
            for match in [_NBO_SPIN_BANNER.match(self.lines[i])]
            if match
        ]
        if not banners:
            return [(None, 0, len(self.lines))]
        ends = [i for i, _spin in banners[1:]] + [len(self.lines)]
        return [(spin, i, end) for (i, spin), end in zip(banners, ends)]

    def _last_index_between(self, predicate, first, end):
        """Index of the last line in [first, end) satisfying *predicate*, or None."""
        for i in range(end - 1, first - 1, -1):
            if predicate(self.lines[i]):
                return i
        return None

    def parse_dipole(self):
        """The last dipole moment, printed in Debye in the standard orientation."""
        self.data["dipoles"] = None
        self.data["dipole"] = None
        self.data["dipole_densities"] = []
        # An ONIOM job prints its own dipole after those of its layers.
        oniom = self._oniom_ranges()
        i = density = None
        for n, line, population in self._lines_with_density():
            if "ONIOM: Dipole moment (Debye)" in line or (
                "Dipole moment (field-independent basis" in line
                and not any(start <= n < end for start, end in oniom)
            ):
                i, density = n, population
        if i is None or i + 1 >= len(self.lines):
            return
        match = _DIPOLE.search(self.lines[i + 1])
        if not match:
            return
        x, y, z, total = (float(match.group(k)) for k in (1, 2, 3, 4))
        if "ONIOM" in self.lines[i]:
            vector = self._oniom_dipole_in_final_frame(i, (x, y, z))
            if vector is None:
                return
            x, y, z = vector
        shown = [(density, (x, y, z), total)]
        forces = None if "ONIOM" in self.lines[i] else self._force_dipole(i)
        if forces and max(abs(a - b) for a, b in zip(forces, (x, y, z))) > 0.002:
            # MP2, CC, double hybrids, TD: the population analysis is of the SCF.
            of_forces = (forces, math.sqrt(sum(v * v for v in forces)))
            state = self._excited_state(i)
            if state:
                shown.append((state, *of_forces))
            else:
                shown = [("same as the forces", *of_forces)]
        self.data["dipole_densities"] = [
            (
                label,
                {
                    "density": label,
                    "vector_au": tuple(v / AU_TO_DEBYE for v in vector),
                    "vector_debye": vector,
                    "magnitude_au": size / AU_TO_DEBYE,
                    "magnitude_debye": size,
                    "vector": vector,
                    "magnitude": size,
                },
            )
            for label, vector, size in shown
        ]
        self.data["dipoles"] = self.data["dipole_densities"][0][1]
        self.data["dipole"] = self.data["dipoles"]

    def _lines_with_density(self):
        """(index, line, density of the population analysis it belongs to).

        Lines of the analysis of a transition density are left out: its charges
        and dipole are not those of a state.
        """
        density, transition = None, False
        for n, line in enumerate(self.lines):
            match = _POPULATION.search(line)
            if match:
                transition = match.group(2) != "Density"
                density = match.group(1)
                if density == "CI":
                    density = self._excited_state(n) or density
            elif "Normal termination of Gaussian" in line:
                density, transition = None, False
            if not transition:
                yield n, line, density

    def _excited_state(self, line):
        """Name of the TD or CIS state of interest in the job step of *line*, or None."""
        start, end = next(r for r in self._job_ranges() if r[0] <= line < r[1])
        chosen = self._last_index_between(
            lambda text: "This state for optimization" in text, start, end
        )
        if chosen is None:
            return None
        header = self._last_index_between(_EXCITED_STATE.match, start, chosen)
        if header is None:
            return None
        return f"excited state {_EXCITED_STATE.match(self.lines[header]).group(1)}"

    def _force_dipole(self, line):
        """The dipole (Debye) printed with the forces, or None.

        Only when it is of the job step and geometry of the one at *line*.
        """
        start, end = next(r for r in self._job_ranges() if r[0] <= line < r[1])
        found = [
            (n, match)
            for n in range(start, end)
            for match in [_FORCE_DIPOLE.match(self.lines[n])]
            if match
        ]
        if not found:
            return None
        printed, match = found[-1]

        def geometry(before):
            header = self._last_index_between(_GEOMETRY_HEADER.match, start, before)
            return self._read_geometry(header)[1] if header is not None else None

        # No table before either: both are of the geometry the step began with.
        own, shown = geometry(printed), geometry(line)
        if own != shown:
            if not own or not shown or len(own) != len(shown):
                return None
            pairs = zip(own, shown)
            if any(abs(a - b) > 1e-4 for p, q in pairs for a, b in zip(p, q)):
                return None
        return tuple(float(v.replace("D", "E")) * AU_TO_DEBYE for v in match.groups())

    def _oniom_dipole_in_final_frame(self, line, vector):
        """An ONIOM dipole in the frame of data["coords"], or None.

        A job with forces prints it in the input orientation.
        """
        end = next(e for s, e in self._job_ranges() if s <= line < e)
        forces = next(
            (g for g in self.data.get("all_gradients") or [] if line < g["line"] < end),
            None,
        )
        if forces is None:
            return vector
        rotation = None
        if forces["geometry_line"] is not None:
            coords = self._input_geometry(forces["geometry_line"])[1]
            rotation = self._rotation_between(coords, self.data.get("coords") or [])
        if rotation is None:
            logging.info(
                "Gaussian: the ONIOM dipole at line %d has no known orientation; "
                "it is left out",
                line + 1,
            )
            return None
        return tuple(round(float(v), 4) for v in rotation @ np.array(vector))

    def parse_spin_contamination(self):
        """<S**2> of the final wavefunction against the ideal S(S+1)."""
        self.data["spin_s2"] = None
        actual = None
        for line in self.lines:
            match = _S2.search(line)
            if match:
                actual = float(match.group(1))
        if actual is None:
            return
        s = (self.data.get("mult", 1) - 1) / 2.0
        ideal = s * (s + 1)
        self.data["spin_s2"] = {
            "actual": actual,
            "ideal": ideal,
            "contamination": actual - ideal,
        }

    def parse_dispersion(self):
        """The empirical dispersion energy, when one was requested."""
        self.data["dispersion"] = None
        for line in self.lines:
            match = _DISPERSION.search(line)
            if match:
                self.data["dispersion"] = float(match.group(1))

    def parse_energy_components(self):
        """Post-HF energies, in the order the methods build on each other."""
        found = {}
        patterns = (
            ("MP2 Correlation", re.compile(r"^\s*E2\s*=\s*" + _D_FLOAT), False),
            ("MP2 Total", re.compile(r"EUMP2\s*=\s*" + _D_FLOAT), False),
            (
                "Double-Hybrid Correlation",
                re.compile(r"\bE2\(\w+\)\s*=\s*" + _D_FLOAT + r".*\bE\(\w+\)\s*="),
                False,
            ),
            (
                "Double-Hybrid Total",
                re.compile(r"\bE2\(\w+\)\s*=.*\bE\(\w+\)\s*=\s*" + _D_FLOAT),
                False,
            ),
            ("MP4 Total", re.compile(r"\bUMP4\(\w+\)\s*=\s*" + _D_FLOAT), False),
            (
                "CCSD Total",
                re.compile(
                    r"Wavefunction amplitudes converged\. E\(Corr\)=\s*" + _D_FLOAT
                ),
                False,
            ),
            (
                "CCSD(T) Total",
                re.compile(r"^\s*(?:CCSD|QCISD|BD)\(T\)=\s+" + _D_FLOAT),
                False,
            ),
            ("T1 Diagnostic", re.compile(r"T1 Diagnostic\s*=\s*" + _D_FLOAT), True),
            (
                "Counterpoise Corrected",
                re.compile(r"Counterpoise corrected energy\s*=\s*" + _D_FLOAT),
                False,
            ),
            ("BSSE", re.compile(r"BSSE energy\s*=\s*" + _D_FLOAT), False),
        )
        for start, end in self._job_ranges():
            job = self.lines[start:end]
            route = (_route_text(job) or "").upper()
            method = _CLUSTER_METHOD.search(route)
            for line in job:
                for rank, (label, pattern, dimensionless) in enumerate(patterns):
                    match = pattern.search(line)
                    if not match:
                        continue
                    if label == "MP4 Total" and not re.search(r"\bMP4", route):
                        continue  # a step on the way to a coupled-cluster energy
                    if label.startswith("CCSD") and method:
                        label = label.replace("CCSD", method.group())
                    found[label] = (rank, _float_d(match.group(1)), dimensionless)
        self.data["energy_components"] = [
            {"label": label, "value": value, "dimensionless": dimensionless}
            for label, (_rank, value, dimensionless) in sorted(
                found.items(), key=lambda item: item[1][0]
            )
        ]

    def parse_nbo_orbitals(self):
        """The Natural Bond Orbitals summary of the last NBO analysis.

        Both NBO generations Gaussian can drive are supported: the built-in
        NBO 3.1 ("Natural Bond Orbitals (Summary):") and a linked NBO 7
        ("NATURAL BOND ORBITALS (Summary):"), whose Rydberg rows are printed
        as RY rather than RY*. If a job prints the summary more than once
        (spin sections, optimization steps), the last one wins, matching the
        ORCA analyzer.
        """
        orbitals = []
        for spin, first, end in self._nbo_spin_ranges():
            start = self._last_index_between(
                lambda line: "natural bond orbitals (summary)" in line.lower(),
                first,
                end,
            )
            if start is None:
                continue
            for row in self.lines[start + 1 : end]:
                if row.strip().startswith("Total Lewis") or (
                    "NBO analysis completed" in row
                ):
                    break
                match = _NBO_ROW.match(row)
                if match:
                    atoms = match.group(3).strip()
                    orbital = {
                        "index": int(match.group(1)),
                        "type": " ".join(match.group(2).split()),
                        "atoms": atoms,
                        "atom_indices": [int(n) - 1 for n in re.findall(r"\d+", atoms)],
                        "occupancy": float(match.group(4)),
                        "energy": float(match.group(5)),
                    }
                    if spin:
                        orbital["spin"] = spin
                    orbitals.append(orbital)
        self.data["nbo_orbitals"] = orbitals

    def parse_nbo_hybrids(self):
        """Augment nbo_orbitals with per-atom hybridization (%s / %p / %d).

        From the detailed "(Occupancy) Bond orbital / Coefficients / Hybrids"
        block, e.g.:
            1. (1.99996) CR ( 1) O  1            s(100.00%)
            2. (1.99698) LP ( 1) O  1            s(  0.00%)p 1.00( 99.92%) ...
            4. (1.99864) BD ( 1) O  1- H  2
                       ( 72.35%)   0.8506* O  1 s( 22.56%)p 3.43( 77.29%) ...
                       ( 27.65%)   0.5258* H  2 s( 99.76%)p 0.00(  0.24%)
        Adds a "hybrids" list to each matching NBO: one component per atom
        with {atom_sym, atom_idx, s_pct, p_pct, d_pct, weight_pct?, label}.

        If the block appears more than once, the last occurrence wins (it
        corresponds to the same NBO analysis run as nbo_orbitals /
        nbo_perturbation, which both already pick their last occurrence).
        Ported from the ORCA Result Analyzer.
        """
        orbitals = self.data.get("nbo_orbitals", [])
        if not orbitals:
            return
        for spin, first, end in self._nbo_spin_ranges():
            start = self._last_index_between(
                lambda line: _HYBRID_HEADER.search(line) is not None,
                first,
                end,
            )
            if start is not None:
                hybrids = self._nbo_hybrid_rows(start, end)
                for orb in orbitals:
                    if orb.get("spin") == spin:
                        orb["hybrids"] = hybrids.get(orb["index"], [])

    def _nbo_hybrid_rows(self, start, end):
        """{NBO index: hybrid components} from the block at *start*."""
        s_re = re.compile(r"s\(\s*([\d.]+)%\)")
        p_re = re.compile(r"p\s*[\d.]*\(\s*([\d.]+)%\)")
        d_re = re.compile(r"d\s*[\d.]*\(\s*([\d.]+)%\)")
        header_re = re.compile(
            r"^\s*(\d+)\.\s*\(\s*[\d.]+\)\s*\S+?\s*\(\s*\d+\)\s*(.*)$"
        )
        pol_re = re.compile(
            r"^\s*\(\s*([\d.]+)%\)\s+[-\d.]+\*?\s*([A-Za-z]+)\s*(\d+)\s+(.*)$"
        )

        def _label(s_pct, p_pct, d_pct):
            # Below ~5% s the sp^n ratio explodes and is meaningless (typical
            # of diffuse Rydberg orbitals); fall back to the dominant character.
            if s_pct < 5.0:
                return "d" if d_pct > p_pct else "p"
            if p_pct <= 1.0 and d_pct <= 1.0:
                return "s"
            base = f"sp{p_pct / s_pct:.2f}" if p_pct > 1.0 else "s"
            # Annotate d only when chemically meaningful (> ~1%).
            if d_pct > 1.0:
                base += f"d{d_pct / s_pct:.2f}"
            return base

        def _extract(text, atom_sym=None, atom_num=None, weight=None):
            sm = s_re.search(text)
            if not sm:
                return None
            pm = p_re.search(text)
            dm = d_re.search(text)
            s_pct = float(sm.group(1))
            p_pct = float(pm.group(1)) if pm else 0.0
            d_pct = float(dm.group(1)) if dm else 0.0
            comp = {
                "atom_sym": atom_sym,
                "atom_idx": (atom_num - 1) if atom_num is not None else None,
                "s_pct": s_pct,
                "p_pct": p_pct,
                "d_pct": d_pct,
                "label": _label(s_pct, p_pct, d_pct),
                "raw": text[sm.start() :].rstrip(),
            }
            if weight is not None:
                comp["weight_pct"] = weight
            return comp

        hybrids = {}  # nbo index -> list of components
        current_idx = None
        end_markers = (
            "SECOND ORDER PERTURBATION",
            "NATURAL BOND ORBITALS (SUMMARY)",
            "NBO ANALYSIS COMPLETED",
        )
        for row in self.lines[start + 1 : end]:
            if any(marker in row.upper() for marker in end_markers):
                break

            hm = header_re.match(row)
            if hm:
                current_idx = int(hm.group(1))
                rest = hm.group(2)
                comp = _extract(rest)
                if comp is not None:
                    am = re.match(r"\s*([A-Za-z]+)\s*(\d+)", rest)
                    if am:
                        comp["atom_sym"] = am.group(1)
                        comp["atom_idx"] = int(am.group(2)) - 1
                    hybrids.setdefault(current_idx, []).append(comp)
                continue

            pm = pol_re.match(row)
            if pm and current_idx is not None:
                comp = _extract(
                    pm.group(4), pm.group(2), int(pm.group(3)), float(pm.group(1))
                )
                if comp is not None:
                    hybrids.setdefault(current_idx, []).append(comp)
        return hybrids

    def parse_nbo_perturbation(self):
        """Donor/acceptor rows of the second-order perturbation table.

        NBO 3.1 separates donor and acceptor with "/" under a title-case
        header; NBO 7 prints an all-caps header and no separator. The last
        table in the file wins, matching parse_nbo_orbitals.
        """
        interactions = []
        for spin, first, end in self._nbo_spin_ranges():
            start = self._last_index_between(
                lambda line: (
                    "second order perturbation theory analysis" in line.lower()
                ),
                first,
                end,
            )
            if start is not None:
                interactions.extend(
                    self._nbo_e2_rows(start, min(end, start + 20000), spin)
                )
        self.data["nbo_perturbation"] = interactions

    @staticmethod
    def _e2_entry(match, spin):
        """One donor/acceptor row, tagged with its spin set in an open-shell job."""
        entry = {
            "donor": f"{match.group(1)}. {' '.join(match.group(2).split())}",
            "acceptor": f"{match.group(3)}. {' '.join(match.group(4).split())}",
            "e2_kcal": float(match.group(5)),
            "e_diff": float(match.group(6)),
            "fock": float(match.group(7)),
        }
        if spin:
            entry["spin"] = spin
        return entry

    def _nbo_e2_rows(self, start, end, spin):
        """E(2) rows of the perturbation table at *start*."""
        interactions = []
        for row in self.lines[start + 1 : end]:
            if "natural bond orbitals (summary)" in row.lower() or (
                "NBO analysis completed" in row
            ):
                break
            match = _E2_ROW.match(row)
            if match is None:
                match = _E2_ROW_NBO7.match(row)
                if match and ("/" in match.group(2) or "/" in match.group(4)):
                    # A "/" means this is an NBO 3.1 row the strict
                    # pattern rejected; do not guess at its fields.
                    match = None
            if match:
                interactions.append(self._e2_entry(match, spin))
        return interactions

    def parse_nbo_totals(self):
        """Lewis / non-Lewis occupancy totals of the last NBO summary.

        The footer under the summary table, e.g.:
            Total Lewis    9.98992  ( 99.8992%)
            Valence non-Lewis    0.00027  (  0.0027%)
            Rydberg non-Lewis    0.00982  (  0.0982%)
        Stored as {"lewis", "lewis_pct", "valence_nonlewis",
        "valence_nonlewis_pct", "rydberg_nonlewis", "rydberg_nonlewis_pct"}
        (occupancies in electrons, percents of the total), or None when the
        job printed no NBO summary. The same lines also appear in the NPA
        summary block; the first occurrence of each label in the last NBO
        run wins, consistent with the NPA charge reader. Open-shell jobs print
        one footer per spin set: nbo_totals then holds the alpha set's and
        nbo_totals_beta the beta set's, each with its "spin".
        """
        self.data["nbo_totals_beta"] = None
        ranges = self._nbo_spin_ranges()
        if ranges[0][0] is None:
            self.data["nbo_totals"] = self._nbo_totals_from(self._nbo_run_start())
            return
        self.data["nbo_totals"] = None
        for spin, first, end in ranges:
            totals = self._nbo_totals_from(first, end)
            if totals:
                totals["spin"] = spin
            self.data["nbo_totals" if spin == "alpha" else "nbo_totals_beta"] = totals

    def _nbo_totals_from(self, first, end=None):
        """Lewis / non-Lewis totals first printed in lines [first, end), or None."""
        keys = {
            "Total Lewis": "lewis",
            "Valence non-Lewis": "valence_nonlewis",
            "Rydberg non-Lewis": "rydberg_nonlewis",
            "Total non-Lewis": "total_nonlewis",
        }
        found = {}
        for line in self.lines[first:end]:
            match = _NBO_TOTAL.match(line)
            if match and keys[match.group(1)] not in found:
                found[keys[match.group(1)]] = (
                    float(match.group(2)),
                    float(match.group(3)),
                )
        totals = None
        if "lewis" in found:
            totals = {}
            for key, (occupancy, pct) in found.items():
                totals[key] = occupancy
                totals[f"{key}_pct"] = pct
        return totals

    def parse_nbo_population(self):
        """Per-atom NPA breakdown: charge, Core, Valence, Rydberg, Total.

        Reads the first "Summary of Natural Population Analysis" table of the
        last NBO run —
        the same table parse_charges takes the NBO charges from, keeping
        its remaining columns. The first table is the spin-summed one in
        open-shell jobs (per-spin tables follow it). Each entry is
        {"index", "element", "charge", "core", "valence", "rydberg",
        "total"} with electron counts; [] when no table was printed.
        """
        rows = []
        first = self._nbo_run_start()
        start = next(
            (
                i
                for i in range(first, len(self.lines))
                if "Summary of Natural Population Analysis" in self.lines[i]
            ),
            None,
        )
        if start is not None:
            for line in self.lines[start:]:
                match = _NPA_ROW.match(line)
                if match:
                    rows.append(
                        {
                            "index": int(match.group(2)),
                            "element": match.group(1),
                            "charge": float(match.group(3)),
                            "core": float(match.group(4)),
                            "valence": float(match.group(5)),
                            "rydberg": float(match.group(6)),
                            "total": float(match.group(7)),
                        }
                    )
                elif rows:
                    break  # the "====" rule under the last atom
        self.data["nbo_population"] = rows

    def parse_nbo_configurations(self):
        """Natural electron configuration of each atom.

        The "Natural Electron Configuration" table, e.g.
        ``O  1  [core]2s( 1.75)2p( 5.12)3p( 0.01)`` becomes
        {"index", "element", "core": True,
         "orbitals": {"2s": 1.75, "2p": 5.12, "3p": 0.01},
         "raw": "[core]2s( 1.75)2p( 5.12)3p( 0.01)"}.
        First table of the last NBO run wins, as for parse_nbo_population;
        [] when absent.
        """
        configs = []
        first = self._nbo_run_start()
        start = next(
            (
                i
                for i in range(first, len(self.lines))
                if "Natural Electron Configuration" in self.lines[i]
            ),
            None,
        )
        if start is not None:
            for line in self.lines[start + 1 :]:
                match = re.match(r"^\s*([A-Z][a-z]?)\s*(\d+)\s+(\S.*)$", line)
                if match:
                    orbitals = {
                        label.lower(): float(occ)
                        for label, occ in _CONFIG_ORBITAL.findall(match.group(3))
                    }
                    if orbitals:
                        configs.append(
                            {
                                "index": int(match.group(2)),
                                "element": match.group(1),
                                "core": "[core]" in match.group(3),
                                "orbitals": orbitals,
                                "raw": match.group(3).strip(),
                            }
                        )
                        continue
                if configs:
                    break
        self.data["nbo_configurations"] = configs

    def parse_nbo_nao(self):
        """Natural atomic orbital (NAO) occupancies and energies.

        Reads the first "Natural atomic orbital occupancies" table of the
        last NBO run.
        Each entry is {"index", "element", "atom", "lang", "kind",
        "ao", "occupancy", "energy"} where kind is Cor/Val/Ryd and ao
        the orbital label inside the parentheses (e.g. "2p"). The first
        table is the spin-summed one in open-shell jobs, which has no Energy
        column (NBO 7 prints the spin density there), so energy is None.
        [] when no table was printed.
        """
        rows = []
        first = self._nbo_run_start()
        start = next(
            (
                i
                for i in range(first, len(self.lines))
                if "natural atomic orbital occupancies" in self.lines[i].lower()
            ),
            None,
        )
        if start is not None:
            gap = 0
            has_energy = True
            for line in self.lines[start + 1 :]:
                if not rows and "Occupancy" in line:
                    has_energy = "Energy" in line
                if rows and "natural atomic orbital occupancies" in line.lower():
                    break  # the next (per-spin) NAO table begins
                match = _NAO_ROW.match(line)
                if match:
                    gap = 0
                    rows.append(
                        {
                            "index": int(match.group(1)),
                            "element": match.group(2),
                            "atom": int(match.group(3)),
                            "lang": match.group(4),
                            "kind": match.group(5),
                            "ao": match.group(6).strip(),
                            "occupancy": float(match.group(7)),
                            "energy": (
                                float(match.group(8))
                                if match.group(8) and has_energy
                                else None
                            ),
                        }
                    )
                elif rows:
                    # Atom blocks inside the table are separated by
                    # blank lines; tolerate a few before giving up.
                    gap += 1
                    if gap > 10:
                        break
        self.data["nbo_nao"] = rows

    def parse_nbo_bending(self):
        """NHO directionality / bond-bending deviations.

        Reads the last "NHO Directionality and Bond Bending" table that
        prints any rows (it belongs to the final NBO analysis, like the
        summary; open-shell jobs print one table per spin set, and a set
        with no above-threshold rows prints an empty table). Each
        entry is {"index", "type", "atoms", "loc_theta", "loc_phi",
        "h1_theta", "h1_phi", "h1_dev", "h2_theta", "h2_phi",
        "h2_dev"} in degrees, with None where the table prints "--"
        (e.g. a lone pair has no line of centers). [] when no table
        printed any rows — NBO only prints rows above its thresholds.
        """
        entries = []
        for spin, first, end in self._nbo_spin_ranges():
            rows = self._nbo_bending_rows(first, end)
            if spin:
                for row in rows:
                    row["spin"] = spin
            entries.extend(rows)
        self.data["nbo_bending"] = entries

    def _nbo_bending_rows(self, first, end):
        """Rows of the last bending table in lines [first, end) that has any."""
        entries = []
        starts = [
            i
            for i in range(first, end)
            if "nho directionality" in self.lines[i].lower()
        ]
        for start in reversed(starts):
            entries = []
            i = start
            while i < end and "====" not in self.lines[i]:
                i += 1
            for line in self.lines[i + 1 : end]:
                match = _BENDING_ROW.match(line)
                if not match:
                    if entries:
                        break
                    continue
                descriptor = match.group(2).strip()
                head = re.match(
                    r"^(CR|LP|LV|BD\*|BD|RY\*|RY)\s*\(\s*(\d+)\)\s*(.*)$",
                    descriptor,
                )
                if not head:
                    if entries:
                        break
                    continue
                values = [
                    None if token == "--" else float(token)
                    for token in match.group(3).split()
                ]
                entries.append(
                    {
                        "index": int(match.group(1)),
                        "type": head.group(1),
                        "atoms": [
                            (element, int(number))
                            for element, number in re.findall(
                                r"([A-Z][a-z]?)\s*(\d+)", head.group(3)
                            )
                        ],
                        "loc_theta": values[0],
                        "loc_phi": values[1],
                        "h1_theta": values[2],
                        "h1_phi": values[3],
                        "h1_dev": values[4],
                        "h2_theta": values[5],
                        "h2_phi": values[6],
                        "h2_dev": values[7],
                    }
                )
            if entries:
                break
        return entries

    def _charge_rows(self, start, spin_column=False):
        """Rows of an "atom symbol value [spin]" table beginning at *start*."""
        rows = []
        for line in self.lines[start:]:
            match = _ATOM_CHARGE.match(line)
            if not match:
                if rows:
                    break
                if line.strip() and not re.match(r"^\s*\d+(\s+\d+)*\s*$", line):
                    break
                continue
            row = {
                "atom_idx": int(match.group(1)) - 1,
                "atom_sym": match.group(2),
                "charge": float(match.group(3)),
            }
            if spin_column and match.group(4) is not None:
                row["spin"] = float(match.group(4))
            rows.append(row)
        return rows

    def _esp_scheme(self, line):
        """Display name of the electrostatic-potential charges printed at *line*."""
        start, end = next((r for r in self._job_ranges() if r[0] <= line < r[1]))
        route = (_route_text(self.lines[start:end]) or "").upper()
        if "CHELPG" in route:
            return "CHELPG"
        if re.search(r"\bMK\b", route):
            return "Merz-Kollman"
        return "ESP"

    def parse_charges(self):
        """Every charge scheme the job printed; the last print of each wins.

        "charge_densities" holds the density each scheme was computed from.
        """
        self.data["charges"] = charges = {}
        self.data["charge_densities"] = densities = {}
        npa_read = False
        for i, line, density in self._lines_with_density():
            text = line.strip()
            if text in (
                "Mulliken charges:",
                "Mulliken charges and spin densities:",
                "Mulliken atomic charges:",
            ):
                rows = self._charge_rows(i + 1, spin_column=True)
                if rows:
                    charges["Mulliken"] = rows
                    densities["Mulliken"] = density
            elif text == "ESP charges:":
                rows = self._charge_rows(i + 1)
                if rows:
                    charges[self._esp_scheme(i)] = rows
                    densities[self._esp_scheme(i)] = density
            elif text in ("APT charges:", "APT atomic charges:"):
                rows = self._charge_rows(i + 1)
                if rows:
                    charges["APT"] = rows
            elif text.startswith("Hirshfeld charges, spin densities, dipoles, and CM5"):
                self._read_hirshfeld(i + 2)
                densities["Hirshfeld"] = densities["CM5"] = density
            elif text.startswith("SCF Done:"):
                npa_read = False
            elif (
                text.startswith("Summary of Natural Population Analysis")
                and not npa_read
            ):
                # An open-shell job repeats this table per spin afterwards, with
                # spin populations rather than charges: only the first is charges.
                npa_read = self._read_natural_population(i)
                densities["NBO"] = density

    def _read_hirshfeld(self, start):
        """Hirshfeld and CM5 columns of the one table that prints them both."""
        hirshfeld, cm5 = [], []
        for line in self.lines[start:]:
            parts = line.split()
            if len(parts) != 8 or not parts[0].isdigit():
                break
            try:
                base = {"atom_idx": int(parts[0]) - 1, "atom_sym": parts[1]}
                hirshfeld.append(
                    dict(base, charge=float(parts[2]), spin=float(parts[3]))
                )
                cm5.append(dict(base, charge=float(parts[7])))
            except ValueError as exc:
                logging.warning("Hirshfeld: bad row %r: %s", line, exc)
                return
        if hirshfeld:
            self.data["charges"]["Hirshfeld"] = hirshfeld
            self.data["charges"]["CM5"] = cm5

    def _read_natural_population(self, start):
        """NPA charges from the table at *start*; True when any were read."""
        rows = []
        for line in self.lines[start + 1 : start + 20000]:
            if "Total *" in line:
                break
            parts = _split_atom_label(line)
            if len(parts) >= 7 and parts[1].isdigit():
                try:
                    rows.append(
                        {
                            "atom_idx": int(parts[1]) - 1,
                            "atom_sym": parts[0],
                            "charge": float(parts[2]),
                            "core": float(parts[3]),
                            "valence": float(parts[4]),
                            "rydberg": float(parts[5]),
                            "total": float(parts[6]),
                        }
                    )
                except ValueError as exc:
                    logging.warning("NPA: bad row %r: %s", line, exc)
                    return False
        if rows:
            self.data["charges"]["NBO"] = rows
        return bool(rows)
