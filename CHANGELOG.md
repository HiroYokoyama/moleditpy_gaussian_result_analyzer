# Changelog

## 1.8.1 — 2026-12-12

- **MO numbers in the window and in cube file names now match Gaussian's, counted from 1.** The MO tree, Compare MOs, the energy diagram, the tree's CSV export and the messages showed each orbital's number counted from 0, so the row "93" was Gaussian's MO 94 and the cube of Gaussian's MO 93 was saved as `<job>_MO_92.cube` (its comment line already said 93). The orbitals drawn were right: each row showed the orbital it stood for, only its number was one lower than the log's. TD-DFT transitions are back to Gaussian's printed numbers (`8 -> 9`, not `7 -> 8`, as since 1.3.1). HOMO/LUMO labels are unchanged. A cube saved by an earlier version is recognised by its comment line and regenerated instead of being shown for the wrong row. ([#48](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/48))
- Orbitals read from a `.fchk`: the checkpoint's Bohr coordinates were converted to Angstrom and back with two slightly different constants, so the MO engine saw the molecule 7e-8 smaller than stored; C^T S C over the reference checkpoint's orbitals came out at 1.0e-6 instead of 5.1e-8. One constant (0.529177249, the MO engine's) is now used throughout. The drawn orbitals change by less than 2e-7 of their largest value; Angstrom coordinates read from a checkpoint are 7e-8 larger. ([#49](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/49))

## 1.8.0 — 2026-12-12

- **Wrong results, all earlier versions: every optimization step showed the convergence table of the step before it**, in the Forces window and in `scan_steps`; step 1 had none and the final geometry of a converged optimization read as not converged (benzene: Maximum Force 0.001764 NO instead of 0.000210 YES). **Recheck convergence read per step from an earlier version.** ([#31](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/31))
- **Wrong results, all earlier versions: velocity-gauge oscillator strengths were the mixed length-velocity `Osc.(frdel)` column** (formaldehyde state 12: 0.0021 instead of 0.0045). **Re-plot or re-export velocity-gauge TD-DFT spectra.** ([#32](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/32))
- **Wrong results, 1.1.0 to 1.7.3: in an optimization, the NPA breakdown, Lewis totals, natural configurations and NAO occupancies came from the first geometry**, while the NBO charges beside them came from the last (methyl radical C: -0.53615 against -0.53797). They now come from the last NBO run. ([#33](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/33))
- **Wrong results, all earlier versions: a core orbital energy below -999.99999 Eh (printed as asterisks) shifted every later orbital number** in a job without an MO table, so the first virtual orbital counted as occupied and HOMO/LUMO were wrong; with an MO table, `parse` printed a HOMO of 0 eV. ([#34](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/34))
- **Wrong results, all earlier versions: the energy diagram of a partial MO table (`Pop=Regular`) opened another orbital's cube** — clicking HOMO showed HOMO-4's cube when that one had been generated. Levels now carry their orbital numbers. ([#35](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/35))
- **Wrong results, all earlier versions: simulated NMR spectra drew wrong peak heights**, because the grid was coarser than the default 1 Hz lines (a 3:1 pair came out 2.62:1; of two equal 13C lines one could drop to 12%). The simulated-spectrum CSV had the same values. **Re-export simulated spectra.** ([#36](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/36))
- **Wrong results, all earlier versions: a saved NMR merge from an earlier molecule with the same job name averaged different nuclei** (an H peak at 2.65 ppm became -58.80 ppm) and counted atoms that no longer exist. Such groups are now ignored and logged. ([#37](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/37))
- **IR and Raman bands were drawn √2 narrower than the Sigma setting.** Sigma is now the Gaussian standard deviation, so bands are √2 wider than before at the same setting. ([#38](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/38))
- The Properties window showed "Converged: No" for single points, rigid scans and checkpoints, and `parse` printed "Optimised: not converged" for a checkpoint alone. The row is now "Optimization converged", shown only for an optimization read from a log, and the energy row is "SCF Energy" instead of "Final Single Point Energy". ([#39](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/39))
- The energy diagram picked the wrong HOMO and LUMO with fractional occupations; it now uses the MO table's 0.1 threshold. ([#40](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/40))
- Relaxed scans whose scanned dihedral reaches -100 degrees or below failed to open, because the summary's touching columns (`161.22710-180.00605`) were read as one number. ([#41](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/41))
- The convergence graph and its CSV were empty for every Gaussian optimization: they looked for generic row names instead of "Maximum Force", "RMS Displacement" and the like. ([#42](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/42))
- The UV-Vis spectrum in nm cut off long-wavelength bands in the view and the CSV (a 700 nm band at 3000 cm⁻¹ FWHM showed only 650 to 750 nm); the range now follows each band's width in cm⁻¹. ([#43](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/43))
- The NBO detail window numbered hybrid atoms from 0 under NBO's 1-based header. ([#44](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/44))
- The MO table converted Hartree to eV with 27.2114 instead of CODATA 27.211386, visible only for core levels. ([#45](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/45))
- The TD-DFT broadening box rounded eV values to 2 decimals (3000 cm⁻¹ became 2984 cm⁻¹). ([#46](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/46))

## 1.7.3 — 2026-12-11

- The analyzer keeps its light look when the operating system is in dark mode. The main window and every analysis dialog opened from it had turned black, with some menu, label and button text drawn white on light backgrounds and unreadable.

## 1.7.2 — 2026-12-10

- Frequencies window: the Mode column now shows Gaussian's own mode numbers, counted from 1, instead of a count from 0, so a mode can be found by the number the log prints above it. Only the label changed; the mode shown for each row is unchanged.

## 1.7.1 — 2026-12-10

- **Frequencies window: real vibrations could be hidden, 1.7.0 and earlier.** The mode list hid the first six (or five) modes whenever all of them were within 20 cm-1, taking them for translations and rotations. Gaussian prints only vibrations, so in a floppy molecule with five or more modes within 20 cm-1 real vibrations were hidden, a small imaginary one included. Every vibration is now listed.
- The note on imaginary modes smaller than 10 cm-1 now reads "may be numerical noise; check the mode" instead of "likely numerical noise": a small imaginary mode is often noise, but only looking at the mode or reoptimising along it tells.

## 1.7.0 — 2026-12-10

- **Wrong results, 0.1.1 to 1.6.1: imaginary modes smaller than 10 cm-1 were not counted.** A small imaginary mode (for example -4.7 cm-1) was dropped from `imaginary_freq_count`, from `n_imaginary` in `jobs`, from the CLI summary and from the status label, so a structure with a small imaginary mode was reported as a minimum. Every negative frequency is now counted, as Gaussian prints it and as cclib reports it; Gaussian lists only the 3N-6 (3N-5) vibrations, so no translation or rotation is among them. Recheck any minimum whose frequencies were read with an affected version.
- New `thermal.imaginary_freqs` and `jobs[].imaginary_freqs` list every imaginary frequency; `soft_imaginary_count` / `n_soft_imaginary` count those above -10 cm-1. The CLI summary, the status label and the Thermochemistry window list the values and mark the small ones as likely numerical noise. `IMAGINARY_FREQ_THRESHOLD` now only sets that mark.

## 1.6.1 — 2026-12-09

- The `moleditpy_cell` record written for periodic results now carries `"version": 1`, the format version the periodic plugins check before reading it.

## 1.6.0 — 2026-12-05

- TD-DFT: every excited state carries `mult`, read from its label (Singlet-A2 -> 1, Triplet-A2 -> 3; `None` for checkpoint states, which have no label). A closed-shell run with triplets (TD=50-50) passes only its singlets to the spectrum window; open-shell runs keep every state, since their labels follow a possibly contaminated <S**2>.
- Ghost centres (Bq, e.g. NICS points): `atom_ghost` flags them beside `atoms`, every NMR shielding entry has `ghost`, and `nics` lists the ghost points with NICS = -sigma. The summary formula and atom count leave them out (no more X in the formula), and the NMR window shows real nuclei only.
- Link1 job steps: `jobs` lists each step with its route and its own energy, <S**2>, optimisation, thermochemistry and counts. Top-level values keep their meaning. When the steps end on different energies (different methods or geometries), the summary marks each value with the step it came from and lists every step. `parse FILE --job N` reports one step on its own.

## 1.5.1 — 2026-12-05

- Dipole moment: the 3D arrow is no longer reversed by default, so it points the same way as the printed vector (a reverse already saved in settings is kept). New Anchor choice (geometric centroid, center of mass, center of nuclear charge, coordinate origin) and Position choice (arrow centered on the anchor, tail at it, or head at it); the arrow is centered on the centroid by default. The shaft width is now a fixed size in Angstrom, so a large dipole no longer draws a thick arrow over the structure.
- Code formatted with ruff; no behaviour change.

## 1.5.0 — 2026-11-30

- Tests pin the `moleditpy_cell` writer to the suite-wide validation semantics: a lattice is recorded only when every entry is finite and its volume is at least 1e-6, the degenerate threshold the suite's readers use. No behaviour change.

## 1.4.0 — 2026-11-30

- Periodic (PBC) jobs: the translation vectors in the orientation tables (atomic number -2) are read as the unit cell instead of being loaded as three dummy atoms, and a formatted checkpoint's "Translation vectors" are read the same way. The new File-menu option "Attach Unit Cell (PBC)" stores the cell on the loaded molecule as the `moleditpy_cell` property, so the Large System Viewer draws the cell and the MD input generators can use it. Jobs periodic in fewer than three dimensions keep their atoms but carry no cell, as the shared record is 3x3.

## 1.3.2 — 2026-11-23

- README: new screenshots taken beside the MoleditPy window, with animations of an orbital, a normal mode and a relaxed scan.

## 1.3.1 — 2026-11-21

- TDDFT: transition orbital numbers now follow the MO table's 0-based numbering. Gaussian prints them from 1, so a state's dominant transition read one higher than the orbitals in the MO analysis (the log's 8 -> 9 is 7 -> 8, HOMO -> LUMO).

## 1.3.0 — 2026-11-19

- Thermochemistry: an Energy unit selector (Eh, kcal/mol, kJ/mol, eV) converts every energy row, including the detailed corrections and entropy terms; copy and CSV export follow the shown unit. Temperature stays in K. Eh is the default; the chosen unit is remembered.
- Thermochemistry: the Property column now fits its text and the Value column takes the remaining width, so the dialog is narrower.

## 1.2.4 — 2026-11-19

- Thermochemistry: values and units are now in separate columns (Property / Value / Unit, with a narrow Unit column), so numbers paste into a spreadsheet as numbers. Any range of cells can be selected and copied with Ctrl+C, the right-click menu (Copy Selection / Copy All) or the Copy to Clipboard button; CSV export gains the Unit column. Section headings span the row and are bold, and values are right-aligned.

## 1.2.3 — 2026-11-19

- Faster loading of outputs with many orbitals. The electron count was looked up again for every orbital by rereading the whole file, so a 0.45 MB NBO job took 8 s to open and now takes under 0.1 s. The parsed results are unchanged.

## 1.2.2 — 2026-11-19

- README: a Command line section describing `parse` and `xyz` under `moleditpy -r`.

## 1.2.1 — 2026-11-18

- New `xyz` command: `moleditpy -r gaussian_result_analyzer xyz FILE` writes the final structure as XYZ, and `--all` every step as a multi-frame XYZ (the points of a scan or IRC, otherwise the optimisation cycles) with each energy in the comment line. `-o PATH` writes to a file.

## 1.2.0 — 2026-11-18

- New command line, with MoleditPy 5.3.0: `moleditpy -r gaussian_result_analyzer parse FILE` reads a log or checkpoint without opening a window and prints a summary (version, termination, formula, SCF energy, <S**2>, HOMO/LUMO, dipole, steps, optimisation convergence, frequencies, Gibbs energy, excited states, NMR, charges, NBO). `--json` prints the parsed data, `--section NAME` limits it to some keys, `-o PATH` writes to a file. A checkpoint is paired with its output, as in the window.

## 1.1.1 — 2026-11-18

- Read NBO tables of molecules past 100 atoms. From atom 100 on, NBO prints the number fused to the element (`H100`, `Cl101`), and those rows were skipped: NBO charges, the NPA breakdown, configurations, NAO occupancies, bending rows and the atom indices and hybrids of NBOs on those atoms were all incomplete.
- Read the NPA breakdown, natural electron configurations, NAO occupancies, bond-bending rows and NBO summary to their last row; fixed windows cut them off at 54 atoms, 78 atoms, 199 rows and 5000 lines.
- The Bond Analysis Lewis / non-Lewis line no longer fails on an output that has the Lewis total but not every non-Lewis line.

## 1.1.0 — 2026-11-15

- Read NBO 7 output. A Gaussian 16 linked with NBO 7 prints all-caps headers, E(2) rows without the "/" separator and RY (not RY*) labels; every NBO section previously came back empty.
- Bond Analysis now shows NBO hybrids; the parser never produced them before.
- New NBO data: Lewis / non-Lewis totals, the per-atom NPA breakdown, natural electron configurations, NAO occupancies and NHO bond-bending deviations.
- A log with several NBO summaries now resolves to the last one instead of one concatenated list with repeating indices.

## 1.0.1 — 2026-11-14

- Declare the Qt dependency as `PySide6-Essentials`, the package MoleditPy itself ships, instead of the full `PySide6`.

## 1.0.0 — 2026-11-14

- First stable release. Orbitals read from a log are now checked against an exact overlap matrix in the test suite; no change in behaviour since 0.3.1.

## 0.3.1 — 2026-11-12

- Open `Freq=HPModes` logs; their high-precision frequency table stopped the load.
- Counterpoise and ONIOM jobs report the whole system's charge and multiplicity, not the last fragment's.
- Read Gaussian 09's `Mulliken atomic charges:` and `APT atomic charges:` tables.
- Read a route echoed over two lines: CHELPG charges are no longer labelled "ESP", and `FOpt`/`POpt` jobs show their optimization steps.
- A job whose second step is still running, or was killed, no longer reports "Terminated normally".
- Open the log of a job above 50 atoms that ends inside a force table.

## 0.3.0 — 2026-11-11

- Read rigid `Scan` jobs: one point per energy, with the scanned value.
- Read IRC paths from the reverse end to the forward end, with the TS at zero; the final structure is the last point.
- Point the forces of every optimization step the right way above 50 atoms, not only of a single-point job.
- Opt Freq no longer shows the Freq step's check as one more optimization cycle.
- Counterpoise and anharmonic jobs report the job's own energy, structure and orbitals, not those of a monomer or a displaced geometry; the counterpoise-corrected energy and BSSE are listed.
- Read the CASSCF energy.
- A Link1 step that starts without "Proceeding to internal job step" is recognised.

## 0.2.0 — 2026-11-11

- Read every orbital energy of a job that prints no MO table. Only a few were read, and with wrong values.
- Read thermochemistry from `#T` logs, and the total energy of a double hybrid such as B2PLYP.
- Do not report the `<S**2>` of a stability analysis as spin contamination of a singlet.
- Point the forces of a molecule above 50 atoms the right way; Gaussian prints no input orientation there.
- Remove the **Load .fchk** button: the one **Open** button opens logs and formatted checkpoints, and a checkpoint beside a log is picked up by itself.
- The file box uses the same blue as the ORCA Result Analyzer.
- The description no longer says under development.

## 0.1.3 — 2026-11-10

- On MoleditPy 5.2.0 and later, pass another program's file on to the next plugin by returning `False` instead of raising, so the host no longer logs a traceback for it. Older hosts keep the exception.

## 0.1.2 — 2026-11-08

- Show every optimization cycle by default when opening the optimization tab.
- Keep the scan-point view as the default for relaxed scans with multiple points.
- Add regressions using real Gaussian logs, formatted checkpoints and real Qt windows.
