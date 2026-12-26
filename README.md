# MoleditPy Gaussian Result Analyzer Plugin

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24040522.svg)](https://doi.org/10.5281/zenodo.24040522)
[![Tests](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_gaussian_result_analyzer?label=version)](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_gaussian_result_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/releases)

A plugin for MoleditPy that reads Gaussian output (`.log`, `.out`) and presents it
as analysis windows: orbitals, vibrational modes, spectra, charges and
optimization paths. The parsers and the orbital engine are written and checked
against real Gaussian 16 output.

Gaussian is a registered trademark of Gaussian, Inc. This plugin is an independent
project and is not affiliated with or endorsed by Gaussian, Inc. You need your own
licensed copy of Gaussian to produce the files it reads.

## Screenshots

The analyzer works beside the MoleditPy window rather than inside a viewer of its
own. Pick an orbital, a normal mode or a scan point, and MoleditPy's 3D view
follows: orbitals as isosurfaces, modes as arrows and animation, steps as geometries.

![Formaldehyde HOMO, evaluated from the MO coefficients in the log and drawn in MoleditPy](img/mo.gif)

| Normal mode animation | Relaxed scan playback |
|---|---|
| ![Benzene out-of-plane C-H bend, the strongest IR band](img/frequencies.gif) | ![Ethane torsion scan, energy against dihedral](img/scan.gif) |

**Main window**: a button for each common analysis, enabled when the output holds the
data. The **Analysis** menu has these and the rest.

![MoleditPy with the Gaussian Result Analyzer open on a benzene optimization and frequency job](img/main.png)

| Molecular orbitals | Frequencies |
|---|---|
| ![Formaldehyde HOMO](img/mo.png) | ![Benzene IR-active mode with displacement vectors](img/frequencies.png) |

| Electrostatic potential | Spin density |
|---|---|
| ![Electrostatic potential of formaldehyde on the 0.002 density surface](img/esp.png) | ![Spin density of the NH2 radical](img/spin_density.png) |

| Density of states | Vibronic spectrum |
|---|---|
| ![Density of states of formaldehyde](img/dos.png) | ![Vibrationally resolved absorption spectrum of glyoxal](img/vibronic.png) |

| VCD spectrum | Natural transition orbitals |
|---|---|
| ![VCD spectrum of hydrogen peroxide](img/vcd.png) | ![Natural transition orbitals of formaldehyde with their weights](img/nto.png) |

| Atomic charges | NMR |
|---|---|
| ![Methanol Mulliken charges as atom colors and labels](img/charges.png) | ![Methanol 1H stick spectrum with the protons highlighted](img/nmr.png) |

| Relaxed scan | TD-DFT |
|---|---|
| ![Ethane torsion scan energy profile](img/scan.png) | ![Formaldehyde absorption spectrum](img/tddft.png) |

All taken from the jobs in `tests/sample_outputs`.

## Features

- **SCF trace**: energy against iteration for every SCF in the job.
- **Molecular orbitals**: energy levels with HOMO/LUMO marked, and 3D isosurfaces
  for restricted and unrestricted wavefunctions. Handles pure and Cartesian d through
  i shells (including mixed `5D 10F` / `6D 7F` settings and Pople `SP` shells). Up to four orbitals side by side in **Compare MOs**.
  Orbitals are numbered from 1, as in the log and `cubegen`, and each cube is saved
  as `<job>_MO_<n>.cube` (`_a`/`_b` for alpha/beta) in a `<job>_cubes` folder beside
  the output.
- **Optimization and scan**: energy against step, or against the scanned coordinate
  for relaxed scans, with animation and GIF export.
- **Forces**: gradients for each geometry, rotated into the orientation shown.
- **Atomic charges**: Mulliken, APT, CHELPG, Merz-Kollman, Hirshfeld, CM5, NPA.
  Atoms are numbered from 1, as in the log, in every table, label and export.
- **Electron density, spin density and electrostatic potential (ESP)** in a window of
  their own, each with its own isovalue, colors, opacity and grid. The potential is
  mapped on an isosurface of the electron density, with a choice of color maps and an
  adjustable range. They are computed from the occupied orbitals, so they need the same
  keywords (or a `.fchk`) as the orbitals, and finished results are
  reused until **Regenerate** is pressed.
- **Density of states** (total) from the orbital energies, with alpha and beta mirrored.
- **Dipole moment** as a vector on the structure.
- **Frequencies**: normal modes with IR and Raman intensities, VCD rotational
  strengths and spectrum from `Freq=VCD`, and, from
  `Freq=Raman`, the depolarization ratios for plane-polarized and unpolarized
  light (`Depolar (P)`, `Depolar (U)`), animated on the
  geometry the frequency job printed them for (`freq_coords`); after a later job
  step, such as an IRC following Opt Freq, that is not the final structure.
- **Thermochemistry**: ZPE, enthalpy, Gibbs energy and entropy term.
- **TD-DFT**: excited states with simulated spectra. Each state shows its
  multiplicity and, from the log, its label as Gaussian prints it
  (`Singlet-A2`). A closed-shell `TD=(50-50)` run opens on its singlets; the
  **States** selector also shows its triplets, or every state.
- **NMR**: shieldings and J couplings (with Gaussian's sign), with simulated spectra.
- **Vibronic spectra**: the Franck-Condon / Herzberg-Teller spectrum of `Freq=FC`, `HT`
  or `FCHT`, in nm, eV or cm⁻¹, with Gaussian's parts by number of excited modes and the
  assigned bands.
- **EPR**: g tensor, isotropic Fermi contact and anisotropic spin-dipole couplings.
- **Properties**: rotational constants, quadrupole to hexadecapole moments, static and
  dynamic polarizability and hyperpolarizability, and optical rotation.
- **Solvation and counterpoise**: model settings and non-electrostatic energies of PCM and
  SMD; counterpoise energies with the BSSE.
- **NBO**: natural orbitals and second-order E(2) interactions. An open-shell job
  shows its alpha and beta sets side by side, each row and Lewis total labelled
  with its spin set.
- **Post-HF energies**: MP2, CCSD and CCSD(T) corrections, double-hybrid
  correlation; D3 dispersion.
- **Periodic jobs**: translation vectors are read as the unit cell; the File menu's
  "Attach Unit Cell (PBC)" option stores it on the loaded molecule as the
  `moleditpy_cell` property, for the Large System Viewer and the MD input generators.

Opening a file through **File > Open** or by dropping it on the window works for
both `.log` and `.out`. Both extensions are shared with other programs, so the
plugin checks the file's header first; another program's output goes on to whichever
plugin handles it.

## Output files and formatted checkpoints

The plugin reads the `.log`/`.out` and the `.fchk`/`.fch`, all through the same **Open** button, File > Open or a drop. Opening either one also uses the other when it sits beside it with the same name and comes from the same job, so a job without `Pop=Full` still shows 3D orbitals from `formchk job.chk job.fchk`. A checkpoint alone gives structure, orbitals, charges, dipole, forces, modes, excited states (multiplicity, length- and velocity-gauge oscillator and rotatory strengths, no symmetry labels or orbital contributions) and optimization steps; the SCF trace, thermochemistry, NMR, NBO tables and Hirshfeld charges need the log.

When the checkpoint holds natural transition orbitals (`Pop=(NTO,SaveNTO)`) or natural orbitals (`Guess=(Save,Only,NaturalOrbitals)`) and the output its own molecular orbitals, both can be shown: a button in the MO window, or the list in the main window, switches between them. The title says which excited state they belong to (`Density=Transition=N`). A checkpoint holds the orbitals of one state, so run one NTO job per state.

> **Note**: a checkpoint holds one set of orbitals, so `SaveNTO` replaces the molecular orbitals in it. The log keeps both, when each job prints them (`Pop=Full`). To keep both checkpoints, run the NTO job with `%OldChk=td.chk` and `%Chk=nto.chk`.
>
> A checkpoint does not say that it holds natural transition orbitals. Keep the `.log`/`.out` beside it: the plugin reads `SaveNTO` there. A `.fchk` opened alone is shown as Gaussian wrote it, with the weights of the transition orbitals in the energy columns.

A rigid scan (`Scan`) prints its population analysis for the first point only, so the charges, dipole and orbital energies are left out rather than shown with the last point's structure.

## Keywords to request from Gaussian

Most analyses work from standard output. Some need a keyword in the route section:

| Analysis | Route keywords |
|---|---|
| Orbitals in 3D, densities, ESP | `Pop=Full GFInput IOp(6/7=3)`, or a `.fchk` |
| CHELPG or Merz-Kollman charges | `Pop=CHELPG` or `Pop=MK` |
| Hirshfeld and CM5 charges | `Pop=Hirshfeld` |
| NBO | `Pop=NBO` |
| Raman | `Freq=Raman` |
| VCD | `Freq=VCD` |
| Vibronic spectrum | `Freq=(ReadFC,FCHT,ReadFCHT)` |
| g tensor | `NMR` on an open-shell molecule |
| Hyperfine couplings | none (open shell); `Prop=EPR` for EPR basis sets |
| Dynamic polarizability | `Polar CPHF=RdFreq` |
| Optical rotation | `Polar=OptRot CPHF=RdFreq` |
| Counterpoise | `Counterpoise=N` |
| Forces | `Force` or `Opt` with `#P` |
| J couplings | `NMR=(GIAO,SpinSpin)` |
| SCF trace | `#P` |

The **MO** window has a button that copies the orbital keywords to the clipboard.

## What each claim is tested with

Every feature above has a real Gaussian 16 job in `tests/sample_outputs`.
`tests/claimed_features.py` lists them. `tests/test_claimed_features.py` checks that
each job enables its button, and `tests/test_real_windows.py` opens each window under
real Qt and presses its buttons.

`tests/test_against_cubegen.py` compares the electron density, spin density and ESP
that the plugin computes with `cubegen` at every point of six grids. The CHANGELOG
gives the differences.

## Known limitations

- After MP2, coupled cluster or TD-DFT, the densities and the ESP are those of the SCF
  orbitals, not of the correlated or excited-state density.
- Basis shells beyond i (`l >= 7`, such as k shells) are not supported. The orbital window
  refuses to draw them rather than showing an orbital that looks right and is not.

## Command line

The analyzer also runs without a window, so a
script, a batch job or a remote shell can read an output file directly. No
editor and no Qt window is opened.

```bash
moleditpy -r gaussian_result_analyzer parse job.log                 # summary
moleditpy -r gaussian_result_analyzer parse job.log --json          # every parsed value, as JSON
moleditpy -r gaussian_result_analyzer parse job.log --json -s thermal -s frequencies
moleditpy -r gaussian_result_analyzer xyz job.log -o final.xyz      # final structure
moleditpy -r gaussian_result_analyzer xyz job.log --all -o path.xyz # every step, one frame each
```

`moleditpy -r` needs MoleditPy 5.3.0 or later. `-r` is short for
`--run-plugin`; `moleditpy --list-plugins` shows the installed
plugins that can be run this way. `python -m` works just as well, from the
folder that contains the `gaussian_result_analyzer` folder (your plugins folder, or a checkout of
this repository), with the Python MoleditPy is installed in, and needs no
MoleditPy launcher:

```bash
python -m gaussian_result_analyzer parse job.log
```

`FILE` is a Gaussian output (`.log`, `.out`) or formatted checkpoint (`.fchk`); a checkpoint is paired with the output beside it, as in the window.

| Command | What it does |
|---|---|
| `parse FILE` | Prints a summary: program version, termination, formula, charge and multiplicity, SCF energy, <S**2>, HOMO/LUMO gap, dipole, steps and, for an optimisation read from a log, whether it converged, frequencies with the number of imaginary modes, Gibbs energy, excited states, NMR, charges and NBO, each only when the file has it. The last line lists the sections present. |
| `parse FILE --json` | Prints the parsed data the analysis windows read, as JSON. `-s NAME` (repeatable) keeps only those top-level sections; `--indent N` sets the indent. Orbitals in `mo_coeffs` and `orbital_energies` are numbered (`id`) from 0, one below Gaussian's number: MO 93 is `"92_restricted"`. |
| `parse FILE --job N` | Reports Link1 job step N on its own instead of the whole file; works with and without `--json`. |
| `xyz FILE` | Writes the final structure as XYZ in Angstrom, with the SCF energy in the comment line. |
| `xyz FILE --all` | Writes a multi-frame XYZ: the points of a scan or IRC (a relaxed scan's point at its optimised structure, the last cycle), otherwise every optimisation cycle, each with its energy in the comment line. |

**Link1 job steps.** Top-level values are read across the whole file as
before (Opt Freq is one request printed as two steps). `jobs` lists every
step as `{index, keywords (the route), scf_energy, spin_s2, optimized,
thermal, n_frequencies, n_imaginary, n_excited_states, n_nmr_shieldings}`.
When the steps end on different energies, the summary marks each value with
`[job N]`, the step it came from, and lists every step.

**Ghost centres** (Bq) stay in `atoms` as `X` so indices keep matching the
log; `atom_ghost` flags them, every `nmr_shielding` entry has `ghost`, and
`nics` lists `{atom_idx, nics, coords}` with `nics` = −σ. The summary formula
leaves them out.

**TD-DFT** states carry `mult` from their label, or in a checkpoint from its
`ETran spin` (closed-shell runs), and `label` as the log prints it (`""` from a
checkpoint, which stores no symmetry). A closed-shell run with triplets opens the
spectrum window on its singlets; its States selector shows the triplets (zero
oscillator strength: markers, no band) or every state, and the stick CSV then
lists each one with its State, Multiplicity and Label.

**Frequencies** from `Freq=Raman` carry `depolar_p` and `depolar_u`, the
`Depolar (P)` and `Depolar (U)` rows (a checkpoint's `Vib-E2`, when it has
polarizability derivatives); the Frequencies window and the Raman stick CSV
show them beside the activity.

Every command takes `-o PATH` to write a file instead of standard output.
The exit status is 0 on success, 1 when the file cannot be read, is not Gaussian
output or has nothing to write, and 2 for a usage error such as an unknown
section.

## Installation

Install it through the MoleditPy Plugin Installer, or download it from the
[MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Gaussian+Result+Analyzer)
and unpack the zip into your plugins folder.

## Requirements

- MoleditPy 5.0 or later
- numpy, pyvista, matplotlib, PySide6, rdkit (all provided by MoleditPy)

## Development

Run the test suite with `python run_tests.py`, which forwards any pytest arguments
and disables third-party plugin autoload so local runs match CI. See
[tests/README.md](tests/README.md) for how the suite is organised and
[CONTRIBUTING.md](CONTRIBUTING.md) for the workflow.

[docs/MO_CALCULATION.md](docs/MO_CALCULATION.md) explains how orbitals are evaluated
and how to verify a change numerically. Read it before touching `mo_engine.py`.

## Other result analyzers

- [ORCA Result Analyzer](../../../moleditpy_orca_result_analyzer_plugin/): ORCA output
- [GAMESS Result Analyzer](../../../moleditpy_gamess_result_analyzer/): GAMESS (US) output
- [Molden Analyzer](../../../moleditpy_molden_analyzer/): Molden files from ORCA, Psi4, PySCF, Molpro, xtb and others
- [Quantum ESPRESSO Result Analyzer](../../../moleditpy_quantum_espresso_result_analyzer/): `pw.x` output and the files of the post-processing programs
- [VASP Result Analyzer](../../../moleditpy_vasp_result_analyzer/): `vasprun.xml`

## Sample output files

`tests/sample_outputs/` holds output from small textbook molecules, cleaned by
`tools/sanitize_gaussian_log.py` to remove paths, the user and machine names, dates
and timings; `tests/test_fixture_privacy.py` enforces this. See
[the notice](tests/sample_outputs/NOTICE) for how these files are licensed.

## License

Licensed under the GNU Lesser General Public License v3.0 or later. See
[LICENSE](LICENSE), [COPYING](COPYING) and [LICENSING.md](LICENSING.md). The software
is provided as is, without warranty; check results independently before relying on them.
