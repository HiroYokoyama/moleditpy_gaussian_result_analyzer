"""GaussianParser: assembles the parsing mixins and drives parse_all's step order."""

import logging

from .parser_structure import _JOB_STEP, _StructureParsingMixin, _route_text
from . import fchk
from .parser_electronic import _ElectronicParsingMixin
from .parser_properties import _PropertyParsingMixin, AU_TO_DEBYE
from .parser_results import _ResultsParsingMixin
from .parser_spectra import (
    _SpectraParsingMixin,
    IMAGINARY_FREQ_THRESHOLD,
    classify_imaginary,
    format_imaginary,
)

__all__ = [
    "AU_TO_DEBYE",
    "IMAGINARY_FREQ_THRESHOLD",
    "GaussianParser",
    "ParseCancelled",
    "classify_imaginary",
    "format_imaginary",
]


class ParseCancelled(Exception):
    """Raised by a progress callback to abort ``parse_all`` between steps."""


def _have_energies(data):
    """Whether the orbitals of *data* are listed with their energies."""
    return any(o["energy"] is not None for o in data["orbital_energies"])


class GaussianParser(
    _StructureParsingMixin,
    _ElectronicParsingMixin,
    _PropertyParsingMixin,
    _SpectraParsingMixin,
    _ResultsParsingMixin,
):
    """Parser for Gaussian output files (.log, .out)"""

    def __init__(self):
        self.filename = ""
        self.raw_content = ""
        self.lines = []
        self._reset_data()

    def _reset_data(self):
        """Discard every result derived from the previous input."""
        self.data = {
            "scf_traces": [],  # List of SCF energy values per iteration
            "converged": False,
            "scf_energy": None,
            "atoms": [],
            "coords": [],
            "lattice": [],  # 3x3 translation vectors of a periodic job
            "charge": 0,
            "mult": 1,
            "frequencies": [],  # List of dicts: {freq, ir, raman, vector}
            "frequency_sets": [],  # All harmonic frequency blocks in this job
            "excitation_energies": [],  # TDDFT
            "dipole": None,
            "dipoles": None,
            "dipole_densities": [],
            "charge_densities": {},
            "atom_ghost": [],  # Parallel to atoms: True for ghost centres (Bq)
            "nmr_shielding": [],
            "nics": [],  # Ghost-centre NMR points: {atom_idx, nics, coords}
            "nmr_couplings": [],
            "charges": {},  # Type -> List
            "version": None,
            "scan_steps": [],
            "all_steps": [],
            "termination_status": "Running",
            "nuclear_charges": [],  # per atom, reduced by an ECP
            "multiconfigurational": False,  # CASSCF, RASSCF or GVB
            "rotational_constants": [],  # GHz
            "multipoles": [],  # moments beyond the dipole
            "polarizabilities": [],
            "hyperpolarizabilities": [],
            "isotropic_polarizabilities": [],
            "optical_rotation": [],
            "g_tensor": None,
            "hyperfine": [],
            "hyperfine_source": None,
            "solvation": None,
            "counterpoise": [],
            "vibronic": None,
            "fchk_path": "",
            "fchk_note": "",
            "nto_state": "",  # N of Density=Transition=N, when the orbitals are NTOs
            "jobs": [],  # One summary per Link1 job step; see job_summary
        }
        self.job_data = []
        self.views = []  # (label, data) to choose from, see _collect_views
        self.checkpoint_view = None  # data with its natural or transition orbitals
        self.opened_view = None  # index in views to start with, or None
        self._final_geometry_line = None  # set by parse_basic

    #: (method name, label) in execution order. Gradients must be parsed
    #: before the trajectory so they can be linked to it.
    PARSE_STEPS = (
        ("parse_basic", "Reading job information"),
        ("parse_gradients", "Reading forces"),
        ("parse_trajectory", "Reading optimization steps"),
        ("parse_frequencies", "Reading vibrational frequencies"),
        ("parse_thermal", "Reading thermochemistry"),
        ("parse_mo_coeffs", "Reading MO coefficients"),
        ("parse_orbital_energies", "Reading orbital energies"),
        ("parse_charges", "Reading atomic charges"),
        ("parse_nbo_orbitals", "Reading NBO orbitals"),
        ("parse_nbo_hybrids", "Reading NBO hybrids"),
        ("parse_nbo_perturbation", "Reading NBO perturbation analysis"),
        ("parse_nbo_totals", "Reading NBO Lewis totals"),
        ("parse_nbo_population", "Reading NBO population breakdown"),
        ("parse_nbo_configurations", "Reading NBO electron configurations"),
        ("parse_nbo_nao", "Reading NAO occupancies"),
        ("parse_nbo_bending", "Reading NBO bond bending"),
        ("parse_dipole", "Reading dipole moment"),
        ("parse_spin_contamination", "Reading spin contamination"),
        ("parse_dispersion", "Reading dispersion correction"),
        ("parse_energy_components", "Reading energy components"),
        ("parse_tddft", "Reading excited states"),
        ("parse_nmr", "Reading NMR data"),
        ("parse_basis_set", "Reading basis set"),
        ("parse_scf_trace", "Reading SCF convergence"),
        ("parse_scan_results_table", "Reading scan results"),
        ("parse_nuclear_charges", "Reading nuclear charges"),
        ("parse_multipoles", "Reading multipole moments"),
        ("parse_polarizabilities", "Reading polarizabilities"),
        ("parse_epr", "Reading EPR parameters"),
        ("parse_solvation", "Reading solvation model"),
        ("parse_counterpoise", "Reading counterpoise correction"),
        ("parse_vibronic", "Reading vibronic spectrum"),
    )

    def load_from_memory(self, content, filename="", progress=None):
        """Store the Gaussian output text and run parse_all on it."""
        self._reset_data()
        self.filename = filename
        self.raw_content = content
        self.lines = self._without_auxiliary(content.splitlines())
        self.parse_all(progress=progress)
        self._summarise_jobs()

    def _summarise_jobs(self):
        """List each Link1 job step with the values it produced itself.

        Top-level keys keep their meaning (an Opt Freq run is one request
        printed as two steps); ``jobs`` says which step each value came from.
        """
        ranges = self._job_ranges()
        ranges = [
            r
            for r in ranges
            if any(l.startswith(" #") for l in self.lines[r[0] : r[1]])
        ] or ranges
        if len(ranges) <= 1:
            self.job_data = [self.data]
        else:
            self.job_data = [self._parse_part(start, end) for start, end in ranges]
        routes = [_route_text(self.lines[s:e]) or "" for s, e in ranges] or [""]
        self.data["jobs"] = [
            job_summary(n, data, routes[n - 1] if n <= len(routes) else "")
            for n, data in enumerate(self.job_data, start=1)
        ]
        self._collect_views(ranges)

    def _parse_part(self, start, end):
        """The data of lines[start:end] alone."""
        part = GaussianParser()
        part.filename = self.filename
        part.lines = self.lines[start:end]
        part.parse_all()
        return part.data

    def _collect_views(self, ranges):
        """Fill ``views``: the whole file, then each calculation the user asked for.

        The steps Gaussian adds itself ("internal job step") stay with theirs.
        Empty for a file with one calculation.
        """
        groups = []
        for n, (start, end) in enumerate(ranges, start=1):
            between = self.lines[groups[-1][3] - 1 : start] if groups else []
            if any(_JOB_STEP in line for line in between):
                groups[-1][1:] = [n, groups[-1][2], end]
            else:
                groups.append([n, n, start, end])
        self.views = []
        if len(groups) < 2:
            return
        self.views.append(("Whole file (last value of each kind)", self.data))
        for first, last, start, end in groups:
            data = (
                self.job_data[first - 1]
                if first == last
                else self._parse_part(start, end)
            )
            number = f"Job {first}" if first == last else f"Jobs {first}-{last}"
            route = self.data["jobs"][first - 1]["keywords"]
            self.views.append((f"{number}: {route}", data))

    def default_view(self):
        """Index in ``views`` to open: the whole file, or its last job.

        The whole file is no single calculation when its jobs differ in atoms,
        charge or multiplicity, or when the MO coefficients are of an earlier
        job than the orbital energies' one.
        """
        if not self.views:
            return 0
        if self.opened_view is not None:
            return self.opened_view
        own = [v for v in self.views if v[1] is not self.checkpoint_view]
        jobs = [data for _label, data in own[1:] if data.get("atoms")]
        if any(
            data.get(key) != jobs[0].get(key)
            for data in jobs
            for key in ("atoms", "charge", "mult")
        ):
            return len(own) - 1
        last = next((d for d in reversed(jobs) if d.get("orbital_energies")), {})
        if self.data.get("mo_coeffs") and last and not last.get("mo_coeffs"):
            energies = (
                self.data["scf_energy"],
                *(d.get("scf_energy") for d in jobs if d.get("mo_coeffs")),
            )
            if None in energies or abs(energies[0] - energies[-1]) > 1e-6:
                return len(own) - 1
        return 0

    @staticmethod
    def _without_auxiliary(lines):
        """lines without the calculations that only serve the job's result.

        Counterpoise monomers and the displaced geometries of an anharmonic
        frequency job each print an SCF, orbitals and, for monomers, a
        structure, which would otherwise replace the job's own.
        """
        drop = []
        for i, line in enumerate(lines):
            if "Counterpoise: doing calculation for fragment" in line:
                closing = (
                    "Counterpoise: doing full-system",
                    "Counterpoise corrected energy",
                )
            elif "Anharmonic Data: Displacement Vectors Definition" in line:
                closing = ("Harmonic frequencies (cm**-1)",)
            else:
                continue
            if drop and i < drop[-1][1]:
                continue
            end = next(
                (
                    j
                    for j in range(i + 1, len(lines))
                    if any(c in lines[j] for c in closing)
                ),
                len(lines),
            )
            drop.append((i, end))
        if not drop:
            return lines
        kept, start = [], 0
        for begin, end in drop:
            kept.extend(lines[start:begin])
            start = end
        kept.extend(lines[start:])
        return kept

    def load_fchk(self, content, filename="", progress=None):
        """Fill the data from a formatted checkpoint, with no output file."""
        self._reset_data()
        self.filename = filename
        self.raw_content = ""
        self.lines = []
        if progress is not None:
            progress(0, 1, "Reading formatted checkpoint")
        sections = fchk.read_sections(content)
        atoms, coords = fchk.structure(sections)
        data = self.data
        data["atoms"] = atoms
        data["atom_ghost"] = [sym == "X" for sym in atoms]
        data["coords"] = coords
        data["lattice"] = fchk.translation_vectors(sections) or []
        data["charge"] = sections.get("Charge", 0)
        data["nuclear_charges"] = sections.get("Nuclear charges") or []
        data["multiconfigurational"] = "Multiconfigurational" in sections
        data["mult"] = sections.get("Multiplicity", 1)
        data["scf_energy"] = sections.get("SCF Energy", sections.get("Total Energy"))
        data["version"] = sections.get("Gaussian Version")
        data["termination_status"] = "Formatted checkpoint"
        data["charges"] = fchk.atomic_charges(sections, atoms)
        data["dipole"] = data["dipoles"] = fchk.dipole(sections)
        if data["dipole"] and "density" in data["dipole"]:
            data["dipole_densities"] = [(data["dipole"]["density"], data["dipole"])]
        data["gradients"] = fchk.gradients(sections, atoms)
        data["frequencies"] = fchk.normal_modes(sections, len(atoms))
        data["scan_steps"], data["is_scan"] = fchk.optimization_steps(sections, atoms)
        data["tddft"] = fchk.excited_states(sections)
        s2 = sections.get("S**2")
        if s2 is not None:
            spin = (data["mult"] - 1) / 2
            ideal = spin * (spin + 1)
            data["spin_s2"] = {
                "actual": s2,
                "ideal": ideal,
                "contamination": s2 - ideal,
            }
        if "MP2 Energy" in sections:
            data["energy_components"] = [
                {
                    "label": "MP2 Total",
                    "value": sections["MP2 Energy"],
                    "dimensionless": False,
                }
            ]
        if "Unrelaxed Scan Reference Energy" in sections:
            # The geometry and orbitals are the last point's, the energies the first's.
            data["scf_energy"] = None
            data["energy_components"] = []
        if sections.get("ONIOM"):
            logging.warning(
                "Checkpoint %s: orbitals and charges left out, they belong to one "
                "ONIOM layer",
                filename,
            )
            if "Unrelaxed Scan Reference Energy" not in sections:
                data["scf_energy"] = sections.get("Total Energy")
            excited = "ETran scalars" in sections
            data["energy_label"] = "ONIOM energy" + (
                " (excited state)" if excited else ""
            )
            data["charges"] = {}
            data["energy_components"] = []
            data["spin_s2"] = None
            data["tddft"] = []
        else:
            self._take_orbitals(sections)
        if progress is not None:
            progress(1, 1, "Finished")

    def merge_fchk(self, content):
        """Take the orbitals from a checkpoint of this job; say why not otherwise."""
        sections = fchk.read_sections(content)
        reason = fchk.why_it_differs(self.data, sections)
        if reason:
            return reason
        data = self.data
        self.data = taken = dict(data)
        try:
            if not self._take_orbitals(sections):
                return "it has no complete molecular orbitals and basis set"
        finally:
            self.data = data
        # The numbers of the output, as in its transitions, are those of its own MOs.
        if _have_energies(data) and not _have_energies(taken):
            self.checkpoint_view = taken
            return (
                "it holds natural or natural transition orbitals, not the molecular "
                "orbitals of the output; they can be chosen as a separate entry"
            )
        data.update(taken)
        return ""

    def _take_orbitals(self, sections):
        """Replace orbitals and basis with the checkpoint's, when it has them."""
        atoms, coords = fchk.structure(sections)
        shells = fchk.basis_shells(sections, coords)
        orbitals = fchk.molecular_orbitals(sections, atoms)
        if not orbitals or not shells:
            return False
        self.data["multiconfigurational"] = "Multiconfigurational" in sections
        types = sections["Shell types"]
        self.data["mo_coeffs"] = orbitals
        self.data["cartesian_d"] = 2 in types
        self.data["cartesian_f"] = 3 in types
        self.data["basis_set_shells"] = shells
        if sections.get("Nuclear charges"):
            self.data["nuclear_charges"] = list(sections["Nuclear charges"])
        # The route in a checkpoint is not always that of the job that wrote last.
        ranges = self._job_ranges() if self.lines else []
        routes = [sections.get("Route", "")]
        routes += [_route_text(self.lines[slice(*r)]) or "" for r in ranges[-1:]]
        self.parse_orbital_energies(checkpoint_route="\n".join(routes))
        return True

    def parse_all(self, progress=None):
        """Run every parse step.

        *progress* is called as ``progress(done, total, label)`` before each
        step and once when finished; it may raise ``ParseCancelled`` to abort.
        """
        total = len(self.PARSE_STEPS)
        for done, (method, label) in enumerate(self.PARSE_STEPS):
            if progress is not None:
                progress(done, total, label)
            getattr(self, method)()
        self._drop_population_of_another_geometry()
        self._drop_oniom_layer_results()
        if progress is not None:
            progress(total, total, "Finished")


def job_summary(index, data, keywords=""):
    """The per-job values listed under ``data["jobs"]``."""
    all_freqs = [m.get("freq", 0.0) for m in data.get("frequencies") or []]
    freqs = [f for f in all_freqs if f]
    imaginary, soft = classify_imaginary(all_freqs)
    thermal = data.get("thermal") or {}
    s2 = data.get("spin_s2")
    return {
        "index": index,
        "keywords": keywords.strip(),
        "scf_energy": data.get("scf_energy"),
        "spin_s2": s2.get("actual") if isinstance(s2, dict) else None,
        "optimized": bool(data.get("converged")) or None,
        "thermal": dict(thermal) if thermal else None,
        "n_frequencies": len(freqs),
        "n_imaginary": len(imaginary),
        "n_soft_imaginary": len(soft),
        "imaginary_freqs": imaginary,
        "n_excited_states": len(data.get("tddft") or []),
        "n_nmr_shieldings": len(data.get("nmr_shielding") or []),
    }
