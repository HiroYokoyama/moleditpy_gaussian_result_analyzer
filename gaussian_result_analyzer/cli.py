"""Command line: read an output file without a window and print what was found.

``moleditpy -r gaussian_result_analyzer parse FILE`` prints a summary, and
``--json`` the parsed data that every dialog reads, for scripts and ``jq``;
``xyz FILE`` writes the final structure, and ``xyz --all`` every step.
No QApplication is created.
"""

import argparse
import json
import os
import sys
from collections import Counter

from . import PLUGIN_VERSION
from .loading import parse_into, read_gaussian_text
from .parser import (
    IMAGINARY_FREQ_THRESHOLD,
    GaussianParser,
    classify_imaginary,
    format_imaginary,
)

PROGRAM = "Gaussian"
_PACKAGE = __package__ or "gaussian_result_analyzer"
_HARTREE_TO_EV = 27.211386245988


def _prog():
    """The command that started us, so usage text names one that exists."""
    if "moleditpy.plugins.plugin_runner" in sys.modules:
        return f"moleditpy -r {_PACKAGE}"
    return f"python -m {_PACKAGE}"


def _empty(value):
    return value is None or value == [] or value == {} or value == ""


#: Keys the parser fills with a default whatever the file holds.
_ALWAYS_SET = ("termination_status", "charge", "mult", "jobs")


def _found_anything(data):
    """Whether parsing recognised any part of the file; flags do not count."""
    return any(
        not _empty(value) and not isinstance(value, bool)
        for key, value in data.items()
        if key not in _ALWAYS_SET
    )


def parse_file(path, job=None):
    """Read and parse *path* with its checkpoint, returning the parser's data dict.

    *job* (1-based, as numbered in ``data["jobs"]``) selects one Link1 job
    step's own values instead of the whole file's; KeyError if absent.
    """
    parser = GaussianParser()
    parse_into(parser, path, read_gaussian_text(path))
    if job is None:
        return parser.data
    for summary, data in zip(parser.data.get("jobs") or [], parser.job_data):
        if summary["index"] == job:
            return data
    raise KeyError(job)


def real_atoms(data):
    """Symbols of the real atoms, and how many ghost centres were left out."""
    atoms = data.get("atoms") or []
    ghost = data.get("atom_ghost") or []
    if len(ghost) != len(atoms):
        return list(atoms), 0
    kept = [sym for sym, is_ghost in zip(atoms, ghost) if not is_ghost]
    return kept, len(atoms) - len(kept)


#: Summary line prefix -> how to tell whether a job produced that value.
_FROM_JOB = {
    "SCF energy:": lambda j: j.get("scf_energy") is not None,
    "ONIOM energy": lambda j: j.get("scf_energy") is not None,
    "<S**2>:": lambda j: j.get("spin_s2") is not None,
    "Frequencies:": lambda j: bool(j.get("n_frequencies")),
    "Gibbs:": lambda j: (j.get("thermal") or {}).get("gibbs") is not None,
    "Excited:": lambda j: bool(j.get("n_excited_states")),
    "NMR:": lambda j: bool(j.get("n_nmr_shieldings")),
}


def _tag_with_job(lines, jobs):
    """Append [job N] to each value line: the last job step that printed it."""
    tagged = []
    for line in lines:
        test = next((t for p, t in _FROM_JOB.items() if line.startswith(p)), None)
        source = [j["index"] for j in jobs if test is not None and test(j)]
        tagged.append(f"{line}  [job {source[-1]}]" if source else line)
    return tagged


def _job_lines(jobs):
    """Two lines per job: its route, then the values it produced."""
    lines = []
    for job in jobs:
        lines.append(f"  Job {job['index']}:     {job.get('keywords') or '(no route)'}")
        values = []
        if job.get("scf_energy") is not None:
            values.append(f"E {job['scf_energy']:.10f} Eh")
        if job.get("spin_s2") is not None:
            values.append(f"<S**2> {job['spin_s2']:.4f}")
        if job.get("optimized"):
            values.append("optimised")
        if job.get("n_frequencies"):
            text = f"{job['n_frequencies']} modes ({job['n_imaginary']} imaginary"
            imaginary = job.get("imaginary_freqs") or []
            if imaginary:
                soft = [f for f in imaginary if f > -IMAGINARY_FREQ_THRESHOLD]
                text += ": " + format_imaginary(imaginary, soft)
            values.append(text + ")")
        gibbs = (job.get("thermal") or {}).get("gibbs")
        if gibbs is not None:
            values.append(f"G {gibbs:.8f} Eh")
        if job.get("n_excited_states"):
            values.append(f"{job['n_excited_states']} excited states")
        if job.get("n_nmr_shieldings"):
            values.append(f"{job['n_nmr_shieldings']} NMR shieldings")
        lines.append("             " + (", ".join(values) or "(no results)"))
    return lines


def _formula(atoms):
    counts = Counter(atoms)
    order = [s for s in ("C", "H") if s in counts] if "C" in counts else []
    order += sorted(s for s in counts if s not in order)
    return "".join(s + (str(counts[s]) if counts[s] > 1 else "") for s in order)


def _optimisation_converged(data):
    """Whether Gaussian reported that the optimisation reached a stationary point."""
    return bool(data.get("converged"))


def _frontier(orbitals):
    """HOMO and LUMO energies in Eh, alpha or restricted, or None.

    Chosen by orbital number, not energy; a core energy below -999.99999 Eh
    overflows its printed field and is None.
    """
    homo = lumo = None
    for orb in orbitals or []:
        if orb.get("spin", "restricted") not in ("restricted", "alpha"):
            continue
        energy = orb.get("energy_eh", orb.get("energy"))
        if energy is None:
            continue
        index = orb.get("index", 0)
        if orb.get("occupation", orb.get("occ", 0)) > 0.1:
            if homo is None or index > homo[0]:
                homo = (index, energy)
        elif lumo is None or index < lumo[0]:
            lumo = (index, energy)
    return (homo[1] if homo else None), (lumo[1] if lumo else None)


def summary_lines(path, data):
    """Human-readable lines describing what *data* holds."""
    lines = [f"File:        {path}"]
    version = data.get("version") or "(version not found)"
    if not version.startswith(PROGRAM):
        version = f"{PROGRAM} {version}"
    lines.append(f"Program:     {version}")
    lines.append(f"Status:      {data.get('termination_status') or 'unknown'}")
    if data.get("fchk_note"):
        lines.append(f"Checkpoint:  {data['fchk_note']}")
    atoms, ghosts = real_atoms(data)
    if atoms or ghosts:
        text = f"Molecule:    {_formula(atoms)}, {len(atoms)} atoms"
        if ghosts:
            text += f" (+{ghosts} ghost)"
        lines.append(
            f"{text}, charge {data.get('charge', 0)}, "
            f"multiplicity {data.get('mult', 1)}"
        )
    if data.get("scf_energy") is not None:
        label = data.get("energy_label", "SCF energy") + ":"
        lines.append(f"{label:<12} {data['scf_energy']:.10f} Eh")
    s2 = data.get("spin_s2")
    if isinstance(s2, dict) and s2.get("actual") is not None:
        lines.append(f"<S**2>:      {s2['actual']:.4f} (ideal {s2.get('ideal')})")
    homo, lumo = _frontier(data.get("orbital_energies"))
    if homo is not None and lumo is not None:
        lines.append(
            f"HOMO/LUMO:   {homo * _HARTREE_TO_EV:.3f} / {lumo * _HARTREE_TO_EV:.3f} eV "
            f"(gap {(lumo - homo) * _HARTREE_TO_EV:.3f} eV)"
        )
    dipole = data.get("dipole")
    if isinstance(dipole, dict) and dipole.get("magnitude_debye") is not None:
        density = f" (density: {dipole['density']})" if dipole.get("density") else ""
        text = f"Dipole:      {dipole['magnitude_debye']:.4f} D{density}"
        for label, other in (data.get("dipole_densities") or [])[1:]:
            text += f", {other['magnitude_debye']:.4f} D ({label})"
        lines.append(text)
    steps = data.get("scan_steps") or []
    if steps:
        kinds = Counter(step.get("type", "step") for step in steps)
        lines.append(
            "Steps:       "
            + ", ".join(f"{n} {kind}" for kind, n in sorted(kinds.items()))
        )
        if (
            kinds.get("opt_cycle")
            and not data.get("is_scan")
            and data.get("termination_status") != "Formatted checkpoint"
        ):
            state = "converged" if _optimisation_converged(data) else "not converged"
            lines.append(f"Optimised:   {state}")
    all_freqs = [m.get("freq", 0.0) for m in data.get("frequencies") or []]
    modes = [f for f in all_freqs if f]
    if modes:
        imaginary, soft = classify_imaginary(all_freqs)
        text = f"Frequencies: {len(modes)} modes, {len(imaginary)} imaginary"
        if imaginary:
            text += f" ({format_imaginary(imaginary, soft)})"
        lines.append(text)
    thermal = data.get("thermal") or {}
    if thermal.get("gibbs") is not None:
        lines.append(
            f"Gibbs:       {thermal['gibbs']:.8f} Eh at {thermal.get('temperature', '?')} K"
        )
    excited = data.get("tddft") or data.get("excitation_energies") or []
    if excited:
        by_mult = Counter(s.get("mult") for s in excited if isinstance(s, dict))
        text = f"Excited:     {len(excited)} states"
        if len(by_mult) > 1:
            text += (
                " ("
                + ", ".join(
                    f"{n} mult {m}" for m, n in sorted(by_mult.items(), key=str)
                )
                + ")"
            )
        lines.append(text)
    if data.get("nmr_shielding"):
        nics = len(data.get("nics") or [])
        text = f"NMR:         {len(data['nmr_shielding']) - nics} shieldings"
        if nics:
            text += f", {nics} NICS points (ghost atoms)"
        lines.append(text)
    charges = data.get("charges") or {}
    if charges:
        lines.append("Charges:     " + ", ".join(charges))
    if data.get("nbo_orbitals"):
        lines.append(
            f"NBO:         {len(data['nbo_orbitals'])} orbitals, "
            f"{len(data.get('nbo_perturbation') or [])} E(2) entries"
        )
    jobs = data.get("jobs") or []
    energies = {
        round(j["scf_energy"], 8) for j in jobs if j.get("scf_energy") is not None
    }
    # Opt Freq's two steps end on one energy; only distinct ones can mix.
    if len(energies) > 1:
        lines = _tag_with_job(lines, jobs)
        lines.append(
            f"Jobs:        {len(jobs)} Link1 steps; [job N] marks the step a value is from"
        )
        lines += _job_lines(jobs)
    present = sorted(key for key, value in data.items() if not _empty(value))
    lines.append("")
    lines.append("Sections:    " + ", ".join(present))
    return lines


def _build_parser():
    parser = argparse.ArgumentParser(
        prog=_prog(),
        description=f"{PROGRAM} Result Analyzer {PLUGIN_VERSION}: analyse {PROGRAM} output "
        "without opening a window.",
    )
    commands = parser.add_subparsers(dest="command", metavar="COMMAND")
    parse = commands.add_parser(
        "parse",
        help="read an output file and print a summary or its data",
        description=f"Read an output file from {PROGRAM} and print a summary, or with "
        "--json the parsed data the analysis windows use.",
    )
    parse.add_argument(
        "file", help=f"{PROGRAM} output (.log, .out) or checkpoint (.fchk)"
    )
    parse.add_argument(
        "--json",
        action="store_true",
        help="print the parsed data as JSON instead of the summary",
    )
    parse.add_argument(
        "-s",
        "--section",
        action="append",
        metavar="NAME",
        help="with --json, only this top-level key (repeatable); "
        "the summary lists the keys present",
    )
    parse.add_argument(
        "--job",
        type=int,
        metavar="N",
        help="report Link1 job step N on its own instead of the whole file",
    )
    parse.add_argument(
        "-o",
        "--output",
        metavar="PATH",
        help="write to PATH instead of standard output",
    )
    parse.add_argument(
        "--indent", type=int, default=1, metavar="N", help="JSON indent (default 1)"
    )
    xyz = commands.add_parser(
        "xyz",
        help="write the final structure, or every step, as XYZ",
        description="Write the final structure as XYZ in Angstrom, or with --all "
        "every step as a multi-frame XYZ: the points of a scan or IRC, otherwise "
        "the optimisation cycles.",
    )
    xyz.add_argument(
        "file", help=f"{PROGRAM} output (.log, .out) or checkpoint (.fchk)"
    )
    xyz.add_argument(
        "--all",
        action="store_true",
        help="every scan or IRC point, or every optimisation cycle, one frame "
        "each with its energy in the comment line",
    )
    xyz.add_argument(
        "-o",
        "--output",
        metavar="PATH",
        help="write to PATH instead of standard output",
    )

    wfn = commands.add_parser(
        "wfn",
        help="export the wavefunction as AIMPAC (.wfn) or AIMAll (.wfx)",
        description="Export the parsed basis set and occupied molecular orbitals "
        "to an AIMPAC (.wfn) or AIMAll (.wfx) wavefunction file.",
    )
    wfn.add_argument("file", help=f"{PROGRAM} output or .fchk file")
    wfn.add_argument(
        "-f",
        "--format",
        choices=("wfx", "wfn"),
        default=None,
        help="output format (default: inferred from -o extension, otherwise wfx)",
    )
    wfn.add_argument(
        "-o",
        "--output",
        metavar="PATH",
        help="write to PATH instead of standard output",
    )
    return parser


def _load(path, job=None):
    """Parse *path*, or report why not; returns (data, None) or (None, status)."""
    try:
        data = parse_file(path, job)
    except OSError as exc:
        print(f"Error: cannot read {path}: {exc}", file=sys.stderr)
        return None, 1
    except KeyError:
        print(f"Error: {path} has no job {job}.", file=sys.stderr)
        return None, 2
    if not _found_anything(data):
        print(f"Error: {path} does not look like {PROGRAM} output.", file=sys.stderr)
        return None, 1
    return data, None


def _write(args, text):
    if args.output:
        with open(args.output, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text + "\n")
    else:
        sys.stdout.write(text + "\n")


def xyz_frame(atoms, coords, comment):
    """One XYZ frame; the comment is kept to a single line."""
    lines = [str(len(atoms)), " ".join(comment.splitlines())]
    lines += [
        f"{symbol:<2} {x:15.8f} {y:15.8f} {z:15.8f}"
        for symbol, (x, y, z) in zip(atoms, coords)
    ]
    return "\n".join(lines)


def _step_comment(step):
    if step.get("type") == "scan_step" and step.get("scan_step_id") is not None:
        parts = [f"point {step['scan_step_id']}"]
    else:
        parts = [f"{step.get('type', 'step')} {step.get('step', '')}".strip()]
    if step.get("energy") is not None:
        parts.append(f"E = {step['energy']:.10f} Eh")
    if step.get("scan_coord") is not None:
        parts.append(f"coordinate = {step['scan_coord']}")
    n = 2
    while step.get(f"scan_coord{n}") is not None:
        parts.append(f"coordinate {n} = {step[f'scan_coord{n}']}")
        n += 1
    return "  ".join(parts)


def trajectory_steps(data):
    """The steps to write: a scan's or IRC's points, otherwise every cycle.

    A relaxed scan lists every optimisation cycle of each point; only the
    last cycle of a point, its optimised structure, is that point.
    """
    steps = [
        s for s in data.get("scan_steps") or [] if s.get("atoms") and s.get("coords")
    ]
    points = {}
    for s in steps:
        if s.get("type") == "scan_step":
            points[s.get("scan_step_id", id(s))] = s
    return list(points.values()) or steps


def _xyz_command(args):
    data, status = _load(args.file)
    if data is None:
        return status
    name = os.path.basename(args.file)
    if args.all:
        steps = trajectory_steps(data)
        if not steps:
            print(
                f"Error: {name} has no optimisation, scan or IRC steps.",
                file=sys.stderr,
            )
            return 1
        frames = [
            xyz_frame(s["atoms"], s["coords"], f"{name}  {_step_comment(s)}")
            for s in steps
        ]
    else:
        if not data.get("atoms") or not data.get("coords"):
            print(f"Error: {name} has no structure.", file=sys.stderr)
            return 1
        comment = name
        if data.get("scf_energy") is not None:
            comment += f"  E = {data['scf_energy']:.10f} Eh"
        frames = [xyz_frame(data["atoms"], data["coords"], comment)]
    _write(args, "\n".join(frames))
    return 0


def _parse_command(args):
    if args.section and not args.json:
        print("Error: --section needs --json.", file=sys.stderr)
        return 2
    data, status = _load(args.file, args.job)
    if data is None:
        return status
    if args.json:
        if args.section:
            missing = [name for name in args.section if name not in data]
            if missing:
                print(
                    f"Error: no section {', '.join(missing)}; "
                    f"available: {', '.join(sorted(data))}",
                    file=sys.stderr,
                )
                return 2
            data = {name: data[name] for name in args.section}
        text = json.dumps(data, indent=args.indent, ensure_ascii=False, default=str)
    else:
        text = "\n".join(summary_lines(os.path.abspath(args.file), data))
    _write(args, text)
    return 0


def _wfn_command(args):
    data, status = _load(args.file)
    if data is None:
        return status
    if not data.get("basis_set_shells") or not data.get("mo_coeffs"):
        print(
            "Error: basis set and MO coefficients are required for WFN/WFX export.",
            file=sys.stderr,
        )
        return 1
    fmt = args.format
    if fmt is None and args.output:
        ext = os.path.splitext(args.output)[1].lower()
        fmt = "wfn" if ext == ".wfn" else "wfx"
    fmt = fmt or "wfx"
    try:
        from .mo_analysis import canonical_mo_coeffs
        from .mo_engine import BasisSetEngine, UnsupportedBasisError
        from .wfn_writer import (
            WfnExportError,
            build_engine_from_shells,
            build_wavefunction_data,
            format_wfn,
            format_wfx,
        )

        engine = build_engine_from_shells(data["basis_set_shells"], BasisSetEngine)
        wf = build_wavefunction_data(
            engine,
            data["coords"],
            data["atoms"],
            data["mo_coeffs"],
            data.get("orbital_energies"),
            canonical_fn=canonical_mo_coeffs,
            coords_in_bohr=False,
            title=os.path.basename(args.file),
            total_energy=data.get("scf_energy") or 0.0,
            nuclear_charges=data.get("nuclear_charges"),
        )
        text = format_wfn(wf) if fmt == "wfn" else format_wfx(wf)
    except (WfnExportError, UnsupportedBasisError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    _write(args, text.rstrip("\n"))
    return 0


def main(argv=None):
    """Run the command line with *argv* (default sys.argv[1:]); return the status."""
    parser = _build_parser()
    args = parser.parse_args(argv)
    if args.command == "parse":
        return _parse_command(args)
    if args.command == "xyz":
        return _xyz_command(args)
    if args.command == "wfn":
        return _wfn_command(args)
    parser.print_help()
    return 2
