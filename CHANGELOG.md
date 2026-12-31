# Changelog

## 2.10.1 — 2027-01-01

### Changed

- **EPR Spectrum: a g value of your own.** For an output without a calculated g the window still opens with the offset from the centre in MHz. Tick **Choose g** and enter a value, such as a measured one, to get the magnetic field axis in mT or G.
  - It is off whenever the window opens. The entry starts at the value of the free electron, 2.00232.
  - The picture and the CSV files list it under "Chosen, not calculated".

## 2.10.0 — 2027-01-01

### Added

- **Analysis > EPR Spectrum**, also from the EPR tables: the lines of the isotropic (solution) spectrum from the calculated A(iso) and, where the output has one, the g tensor.
  - With a g tensor the axis is the magnetic field in mT or G at a microwave frequency of your choice, or the offset from the centre in MHz. Without one there is only the offset.
  - **Broadened curve** adds a first derivative or an absorption with a line width and shape of your choice. The picture and the CSV files say what is calculated and what was chosen.
  - Nuclei can be left out or averaged. Those of elements whose magnetic isotopes are rare, such as 13C and 17O, are left out at first. Nuclei without a calculated coupling are named.
  - No spectrum is drawn, and the reason is given, for a state that is not a doublet, an ROHF calculation, an excited-state density, ONIOM, or couplings of an earlier structure.

## 2.9.2 — 2026-12-30

### Fixed

- **Opening another output file starts a new document in MoleditPy**, as its own File > Open does:
  - A molecule that was not saved was replaced without a question. MoleditPy now asks whether to save it; Cancel leaves everything as it was.
  - The 2D drawing, the 3D constraints and the undo history of the molecule before stayed behind the new structure. They are cleared now.
  - A file that was not opened, because its loading was cancelled or failed, still gave its name to the document that stayed. It no longer does.
  - Windows of other plugins that show the molecule before can close with it, as on File > New.
  - Nothing of this happens when the same file is read again or another job of the file is chosen.

## 2.9.1 — 2026-12-30

### Fixed

- **Density / ESP window**, fixes that the ESP Analyzer plugin already has:
  - **Electrostatic potential**: it was evaluated slightly outside of the isosurface that the window names, the more so the larger the molecule or the coarser the grid: single points were up to 2 kcal/mol off for a small molecule with the default 60 points, and up to about 11 kcal/mol on a grid as coarse as that of a 20 Å molecule. The points of the surface are now moved onto the isosurface first. Potentials saved by earlier versions are computed again.
  - A surface that does not fit in the grid was drawn cut open without a word. The potential is no longer computed on one, and the density pictures say so: increase the margin.
  - The picture disappeared when MoleditPy drew the structure again, for example with another 3D style, and was drawn over another structure opened meanwhile. It now comes back, and is hidden while another structure is shown.
  - Around the heaviest atoms with a core potential, a small shell of the density inside the atom remained at isovalues from about 0.025, and widened the color range.
  - The potential around a single closed-shell atom, which is the same everywhere on the surface, was not drawn.
  - Natural orbitals of MP2 and CI densities (`Guess=(Save,Only,NaturalOrbitals)`): occupations slightly below zero were set to zero, so the density held a little too much charge.
  - A large molecule on a fine grid needs less memory for the potential.
- **MO Analysis**: when a job was run again under the same name while its old result was still open, an orbital computed then was later shown as one of the new output.

## 2.9.0 — 2026-12-28

### Added

- **File > Export Wavefunction (WFN/WFX)...**: export the parsed basis set and occupied molecular orbitals (s through g shells, closed-shell and open-shell) to AIMPAC `.wfn` or AIMAll `.wfx` files, defaulting to the open file's directory and base name. Verified on a 1,000-point 3D grid against official Gaussian 16 `Output=WFX`/`Output=WFN` files (electron density, gradient, Laplacian, and kinetic energy density agree to the `.fchk` printed MO precision, $< 10^{-7}$ for `.wfx` and $< 10^{-5}$ for `.wfn`; $< 10^{-13}$ against the internal `DensityEngine`).
- **CLI `wfn` subcommand**: convert `.fchk` or output files to `.wfx` or `.wfn` from the command line (`wfn <file> [-f wfx|wfn] [-o PATH]`).

## 2.8.1 — 2026-12-26

### Fixed

- **NMR > Auto Merge** (2.8.0):
  - Metal complexes with eight or nine ligands no longer stop the window for up to two minutes.
  - Cis and trans ligands of a square-planar complex that is not quite flat are no longer merged, nor are the different hydrogens beside a nitrogen that is part of a cage (Tröger's base).
  - The methyl groups of carbonates and boronates, and the hydrogens of dicarboxylic acids, are merged in every conformer, and so are those of ureas, which rotate fast.
  - Saved merges that do not belong to the molecule no longer keep its atoms from being merged.
  - An element that RDKit does not know gives a message instead of an error.

## 2.8.0 — 2026-12-26

### Added

- **NMR > Auto Merge** merges all atoms that are equivalent by symmetry or by fast rotation, such as the hydrogens of a methyl group. Atoms that differ stay apart: diastereotopic CH2 hydrogens, or the two methyl groups of an amide. The merges are saved at once. Those made by hand are kept, and **Unmerge** separates a peak again. With **Simulate Coupling**, one merged peak has one set of couplings: unmerge the hydrogens of a substituted benzene ring to see their own splitting.

### Fixed

- **NMR**: with "Atom labels" ticked, the labels come back after merging and unmerging peaks.

## 2.7.0 — 2026-12-26

### Added

- **NMR > Second Order**: draws the spectrum from the spin Hamiltonian, with the roof effect and the extra lines of peaks that are close to each other. It is off by default and works together with **Simulate Coupling**. Merged atoms count as magnetically equivalent.
- The calculation can be cancelled. Above 100 coupled pairs of peaks it starts only when **Calculate** is pressed; the first-order spectrum is shown until then.
- Spectra that were calculated before are not calculated again. The latest one is kept beside the output, in `<name>-nmr_second_order.npz`, and comes back with its nucleus, field, line width and range when the window is opened again. The file can be deleted at any time.
- Up to twelve coupled nuclei, 19F and 31P included, are solved exactly. In larger systems each peak is solved with the nuclei that matter most to it: heights are mostly within 2 %, and up to about 10 % off where many peaks are crowded.

### Changed

- The controls of the **NMR** spectrum are grouped as **View**, **Peaks** and **J Coupling**, in the order of use.
- **NMR > Simulate Coupling** always works: the plugin calculates the multiplets itself, and the optional `nmrsim` package is no longer needed.
- Peaks with many different couplings no longer take exponentially long: lines closer than 1/100 of the line width are joined.

## 2.6.1 — 2026-12-26

### Fixed

- NMR peak merges are saved for each job of an output with several. They were shared by all of its jobs, so atoms of a different molecule could be averaged. Merges saved for such a file have to be made again.
- **Reload** in the **Forces** window also refreshes the status and the buttons of the main window.
- **Excited states**: for the optimization of a TD or CIS state, the **Dipole Moment** window showed the dipole of the excited state as "same as the forces". It now shows the ground state first and lists the other as `excited state 1`.
- The tables of a natural transition orbital job (`Density=Transition`) are of a transition density. They were shown as the charges and the dipole of the molecule, with a sum of charges of 16 for neutral formaldehyde.
- The **Atomic Charges** window names the electron density of the charges, and a checkpoint opened alone names that of its dipole.
- **TD-DFT** window: a zoom or pan of the spectrum turns the **Auto** ranges off and shows the limits in the boxes. The limits stayed fixed while Auto was still ticked, also after a change from absorption to CD.
- **Convergence** (Shift+click on **Forces**) is disabled, and **Analysis > Convergence Thresholds** says why, when no step has convergence data. An empty graph opened.
- **Compare MOs**: a cube file that cannot be read counts as missing and can be calculated again. The button said "All Cubes Ready" while the orbital was not drawn.
- **NMR**: with "Show all atom labels" ticked, the labels are drawn again after a change of the nucleus.

## 2.6.0 — 2026-12-26

### Added

- **Shift+click** on the MO Analysis, Atomic Charges, Dipole Moment, Thermochemistry and NMR buttons opens a second window, as it did on Forces and Select File.
- While Shift is held, these buttons show what they will open: **Density / ESP** (MO Analysis), **Convergence** (Forces), **Bond Analysis** (Atomic Charges), **Properties** (Dipole Moment), **Energy Components** (Thermochemistry), **EPR** (NMR) and **Select Dir** (Select File).
- **Analysis > Convergence Thresholds** opens the graph of the convergence criteria.

### Changed

- The buttons and the **Analysis** menu follow the order of a calculation: SCF, orbitals, charges, dipole, forces, optimization, frequencies, thermochemistry, TD-DFT, NMR.
- Shift acts on the buttons only. In the menus, **Select File** and **Forces** open their own window whether or not Shift is held.

## 2.5.7 — 2026-12-25

### Wrong results

- **Dipole of correlated and excited-state jobs** (2.5.6 and earlier): for MP2, coupled-cluster, double-hybrid and TD optimizations or gradients the dipole was that of the SCF density, which Gaussian uses for the population analysis. It is now the one printed with the forces, and the window says which density it belongs to (#100).
- **Averaged J couplings of merged NMR peaks** (2.5.6 and earlier): the mean was taken of the absolute values, without those below 0.1 Hz. It is now that of the signed values, as with fast exchange (#101).
- **MO cubes** (2.5.6 and earlier): values below 1e-99 ran into the next column, so the cube of a large molecule could not be read, and the orbital shown before stayed in the view under the new name. Such values are now written as 0, and a cube that cannot be read clears the view and is reported.

### Fixed

- TD-DFT window: "Reset" ticked "Show sticks" without drawing them (#102). A band width below 807 cm-1 was widened when the unit was changed to eV.
- An orbital of an earlier job could be drawn after its new calculation was cancelled.
- File > New with the trajectory window open brought the old molecule back.

## 2.5.6 — 2026-12-25

### Fixed

- Trajectory window: the box shown for the point under the mouse was cut off at the right and top edges of the graph, and lay behind the color bar of the 2D map. It now opens on the side where it fits, in front of the color bar.
- The box stayed open after the mouse had left the graph.
- Points on the frame of the 2D map showed their box only when touched from inside the frame.

## 2.5.5 — 2026-12-25

### Improved

- Electron density, spin density and potential: a saved result is now reused until the new **Regenerate** button is pressed, as for the orbitals. Before, an update of the plugin or another grid setting calculated it again. The window shows the grid of the saved result, and says so when it is not the one entered. A result of another molecule, geometry or set of orbitals is still never shown: a repeated job of the same name is calculated anew.
- The potential is saved for every isovalue, in a file that ends with it (`<job>_potential_0.002.npz`, about 0.1 MB on the default grid), so going back to an earlier isovalue needs no calculation.
- The potential now has a density of its own (`<job>_potential_density.cube`), as its grid is set separately. Calculating the electron density on another grid no longer changes it.

### Fixed

- Cancelling the potential opened the message "Calculation failed: cancelled".
- A density stopped while it was written, by a full disk for example, replaced the saved one with a file that could not be read. The saved result now stays until the new one is complete.

## 2.5.4 — 2026-12-25

### Improved

- Natural transition orbitals: the title of the orbital window, its button and the list in the main window now say which excited state they belong to, such as `Natural Transition Orbitals (State 1)`. The number is the one the job asked for with `Density=Transition=N`; without it there is none.

### Verification

- Checked with Gaussian 16 jobs of formaldehyde that ask for state 1, 2 and 3: states 1 and 3 in jobs of their own reading one TD checkpoint (`%OldChk`), state 2 within the TD job. The number and the weights agree with each log. State 3 is in the test suite.
- The orbitals themselves were compared with those written by Gaussian's `cubegen` from the same checkpoints, at each of 1,728 points: `Hole 1` and `Electron 1` of states 1 and 3 of formaldehyde, and of both spins of the NH2 radical. The largest difference is 4.9e-7 a.u., where the largest value of an orbital is 0.23 to 0.43 a.u.: they agree to the last of the six digits `cubegen` prints. These eight comparisons run in CI, like those of the molecular orbitals, the densities and the electrostatic potential (see 2.5.0).
- The absorption and CD curves in physical units (`ε`, `Δε`), as drawn and as exported to CSV, were compared over the whole band with curves computed from the physical constants alone (CODATA 2018): the difference is below 0.03 % of the maximum. This is in the test suite, and the formulas are in the code.

## 2.5.3 — 2026-12-25

### Wrong results

- Checkpoint with natural transition orbitals (`Pop=(NTO,SaveNTO)`): Gaussian writes the weight of each pair where the orbital energies belong, and it was shown as an energy, such as 27 eV for the HOMO of formaldehyde. With the output beside the checkpoint, the orbital window now calls the column `Weight` and the pairs `Hole 1` / `Electron 1`, and there is no energy, diagram or density of states.
- An output with such a checkpoint, or one with natural orbitals, beside it: the checkpoint replaced the molecular orbitals of the output, so the orbital numbers of the excited states (`8 -> 9`) pointed to other orbitals, and the energies were lost. Both can now be chosen: the output opens with its own orbitals, the `.fchk` with those of the checkpoint, and a button in the orbital window, or the list in the main window, switches between them. Each has its own folder of cubes. This is decided by what the output says (`SaveNTO` in the route), not by the numbers. A checkpoint opened without its output says nothing about it: the values are shown as Gaussian wrote them. Pictures of molecular orbitals made from such an output with 2.5.2 and earlier show the orbitals of the checkpoint: make them again.

### Verification

- Checked with Gaussian 16 jobs of formaldehyde (closed shell) and the NH2 radical (open shell), TD-B3LYP/6-31G(d). They are in the test suite: the weights of each spin agree with the log and add up as printed, the orbitals of the output stay those of the output, and the electron density of the transition orbitals equals that of the molecular orbitals, as it must.

## 2.5.2 — 2026-12-25

An audit of the whole plugin found 16 points, listed in issue 92. All are fixed here.

### Wrong results

- Optimization of an excited state with `TDA` or `CIS`: the trajectory showed the energy of the ground state for every step. It now shows `E(CIS/TDA)`, as it already did for `TD`.
- Two IRC jobs in one file (`Forward`, then `Reverse`): each was numbered from 1, so points of the two halves were merged and lost, and the transition state was there twice. They are now one path.
- Natural orbitals stored with `Guess=(Save,Only,NaturalOrbitals)`: Gaussian writes their occupations where orbital energies belong, and they were shown as energies in Hartree, with occupations of 2 and 0. They are now shown as occupations, without an energy, and the density and potential use them. For an unrestricted job they were also listed twice.
- An orbital energy below -999.99999 Eh, printed as asterisks (1s of iodine and heavier atoms in all-electron jobs), was taken as 0, which put a level at 0 eV in the density of states and in the diagram. It has no value now.
- CASSCF after a Hartree-Fock job in the same file, or in a checkpoint: it was not recognised, and the density and the potential were drawn with occupations of 2 and 0. They are now refused as in other CASSCF jobs.
- CASSCF jobs print 0 for the energy of every orbital, and these zeros were shown as energies, in a diagram and in a density of states. There is no energy, diagram or density of states now.
- Rigid scan with `SCF=XQC`: the energy of the SCF that failed was shown instead of the converged one after it.
- Running or stopped optimization whose last structure has no energy yet: it was shown with the energy of the structure before it. The structure of the energy is shown now.
- A `.log` and a `.out` of the same name in one folder shared their orbital cubes, so orbitals of one could be drawn for the other. Each now has its own folder, `<job>.log_cubes` and `<job>.out_cubes`. The folder is still `<job>_cubes` when there is only one.

### Fixed

- `Pop=Regular`: the density of states had only the orbitals of the table, though the log lists the energies of all.
- Two optimizations in one file were treated as a scan, and one point of each was shown.
- The Forces window said "optimized structure" for a search that had not converged.
- Raman activities of 0 were listed for a checkpoint without a Raman calculation. The column shows "-".
- The simulated NMR multiplets left out couplings to ¹⁹F and ³¹P. They are included, and the tooltip says which nuclei are.
- Charges: colors and labels in the 3D view kept the previous method after another was chosen.
- Trajectory: the number of the step under the mouse was one too low.
- Files in UTF-16, as PowerShell writes them with `>`, were not recognised when opened from the main window.

### Verification

- For each point a job was run with Gaussian 16 C.02 or taken from the test suite, and what the plugin shows was compared with the numbers in the output: 6 steps of a TDA optimization, 13 points of an IRC in two halves, 5 points of a scan with `SCF=XQC`, HI with all electrons, CASSCF after HF, and natural orbitals of MP2 and UHF. The occupations add up to 16 and 9 electrons, and neighbouring points of the IRC differ by less than 0.06 Å in every coordinate.
- These outputs are part of the tests now. The values of the other 100 or so sample outputs were compared before and after: only the CASSCF energies and the Raman column of checkpoints changed.

## 2.5.1 — 2026-12-25

An audit of the ORCA Result Analyzer 6.5 was repeated on this plugin. Two of its twelve findings applied here.

### Wrong results

- (up to 2.5.0) Orbitals of a checkpoint of a rigid scan can belong to another point than the structure in the file. They were drawn without a warning. The orbital window now checks that the orbitals are normalised in the basis set at the structure shown, and says so when they are not. Semi-empirical orbitals, which refer to an orthogonalised basis, are announced too. Redo orbital figures made from checkpoints of rigid scans; a log with printed orbitals (`Pop=Full`) is not affected.

### Fixed

- (2.5.0) Density of states with a FWHM below about 0.05 eV: narrow levels fell between the points of the curve and had wrong heights.

### Verification

- 58 logs of optimizations, scans and IRC runs were cut at 14 places each, as in a running job. Wherever orbitals were shown, they were normalised at the structure shown.

## 2.5.0 — 2026-12-25

The new windows are in the `Analysis` menu. How the numbers were checked is described under Verification.

### Added

- `Electron Density / ESP`: isosurfaces of the electron density and the spin density, and the electrostatic potential mapped on the electron density. They are computed from the basis set and the occupied orbitals of the log or the checkpoint. After MP2, coupled cluster or TD-DFT they are those of the SCF orbitals.
  - They are refused, with the reason, when an occupied orbital is missing (such as in the log of a running job) or when the orbitals are not normalised in the basis set at the structure shown, which is checked with analytic overlap integrals. The second check finds semi-empirical methods, and checkpoints of rigid scans that hold the orbitals and the structure of different points. CASSCF and GVB jobs are refused too, because their orbitals have fractional occupations.
  - Isovalue, colors, opacity and grid are kept separately for each of the three, and saved.
  - The potential has the color maps of the Mapped Cube Viewer plugin (`jet_r` by default: red where negative), an adjustable range and `Fit to Surface`. Its lowest and highest values on the surface are given in a.u. and kcal/mol.
  - Effective core potentials are taken into account in the nuclear charges. A log names them only with `GFInput` or `GFPrint`; without them the potential is refused when the charges do not add up.
  - Cube files and potentials already computed are reused as long as the orbitals, the geometry, the grid and the plugin version are the same.
- Density of states from the orbital energies, with alpha and beta mirrored, adjustable broadening, and PNG and CSV export. It is the total one, not projected on atoms.
- `VCD` in the spectrum window of the frequencies, and a VCD column in the mode table.
- `Vibronic Spectrum (FC / HT)`: absorption, emission and ionization spectra of `Freq=FC`, `HT` and `FCHT` in nm, eV or cm⁻¹, with the parts by number of excited modes and the assigned bands.
- `EPR`: g tensor, isotropic Fermi contact couplings and anisotropic spin-dipole couplings with their axes.
- `Solvation`: settings of PCM and SMD, and their non-electrostatic energies.
- `Counterpoise Correction`: corrected energy, BSSE and complexation energies.
- `Properties` has tabs for the rotational constants, the quadrupole to hexadecapole moments, static and dynamic polarizability and hyperpolarizability, and optical rotation.

### Verification

Reference jobs were run for this release with Gaussian 16. All comparisons below are part of the test suite and run in CI.

What Gaussian prints is shown as printed. The tests compare it with numbers in the outputs: g tensor, hyperfine couplings, multipole moments, static and dynamic polarizability and hyperpolarizability, optical rotation, VCD, vibronic bands and curves, PCM, SMD and counterpoise.

The norms of the occupied orbitals are 1 within 1e-4 for every log and checkpoint in the test suite, except for the semi-empirical jobs and three rigid scans that are refused for it.

What the plugin computes itself is compared with Gaussian's own result for the same six molecules (H2CO, NH2, FeO, AgCl with effective core potentials, OH and O2; closed-shell, open-shell and ROHF), at every one of the 1,728 points of each grid:

| Quantity | Reference | Largest difference from a checkpoint | from a log |
|---|---|---|---|
| Electron density, where above 1e-3 e/Bohr³ | `cubegen FDensity` | 1.5e-5 (relative) | 4.4e-5 (relative) |
| Spin density (NH2, FeO, OH) | `cubegen FSpin` | 1.8e-6 a.u. | 6.9e-6 a.u. |
| Electrostatic potential | `cubegen Potential` | 6.5e-5 a.u. close to a nucleus, where the potential is 13 a.u.; median below 4e-8 | 8.3e-5 a.u.; median below 1.4e-5 |

`FDensity` and `FSpin` are used because `cubegen Density` leaves out the core orbitals. The log has fewer digits than the checkpoint, which explains its larger differences. Where the density is below 1e-3 e/Bohr³, it differs by less than 2e-8 e/Bohr³ from a checkpoint and 6e-8 from a log.

## 2.4.1 — 2026-12-23

### Added

- Job selector in the main window for a file with several calculations: the whole file, as before, or one of the jobs alone. Steps that Gaussian adds itself, such as the Freq step of Opt Freq, stay with their job.

### Wrong results

- (up to 2.4.0) Files with several jobs: values of one job could be shown with those of another, for example the orbitals of a neutral molecule with the charge of its cation, or `<S**2>` of a radical for a closed-shell job, without a warning. When the jobs differ in atoms, charge or multiplicity, or the MO coefficients come from an earlier calculation than the orbital energies, the last job now opens on its own. Otherwise the whole file opens, and the selector says so. Orbital cubes of a single job have the job number in their names.
- (up to 2.4.0) A scan over three or more coordinates was plotted against the first one only, so that points of different geometry lay on top of each other. All coordinates are read now. An energy map is drawn over two of them at fixed values of the others, which can be chosen under the graph; the CSV export and the command line list every coordinate.
- (up to 2.4.0) Running optimizations and rigid scans with MP2, coupled cluster, double hybrids or TD-DFT: the last point could have the SCF energy, far above the others. It is now listed once the energy of the method is there.

### Fixed

- An IR or Raman intensity printed as asterisks is shown as "N/A" instead of 0.

## 2.4.0 — 2026-12-23

### Added

- Energy map for scans over two coordinates. The trajectory window reads both scanned coordinates of a relaxed or rigid scan and draws the energy as a filled contour map; clicking a point shows its structure. The CSV export and the command line list the second coordinate as well.
- `Graph Settings` in the trajectory window: title, axis labels, font and marker size, line and point colors, grid, energy limit, and for the map its colors, contour levels, line labels and swapped axes. Absolute/relative energy, log scale, unit and X axis moved there. The graph options and the unit are remembered; the title and axis labels are not.
- `Unselect` hides the mark of the current step, so that the graph can be saved without it.

### Wrong results

- (up to 2.3.0) ONIOM jobs: the energy, and that of every optimization, scan and IRC step, was the one of the last layer calculated (for ethanol, -0.076 instead of -115.727 Eh). It is now the extrapolated ONIOM energy, and the dipole moment is the combined one. Orbitals, charges, NBO results, `<S**2>` and post-HF energies, which Gaussian prints for single layers only, are no longer shown as the molecule's; the same holds for an ONIOM checkpoint file. The energy is named "ONIOM energy", with "(excited state)" for a TD job, where Gaussian extrapolates the excited state.
- (up to 2.3.0) Frequencies of a job with frozen atoms: Gaussian lists only the moving atoms, and their displacements were drawn on the wrong atoms.
- (up to 2.3.0) CBS-QB3 and MP4 jobs: the CBS extrapolation term, or the MP2 energy of the MP4 step, was listed as "Double-Hybrid Correlation".
- (up to 2.3.0) Scans over two coordinates were plotted against the first one only, so that points with the same value lay on top of each other.
- (up to 2.3.0) Open-shell jobs with a linked NBO 7: the population table was read from the alpha set instead of the whole molecule, and spin densities were listed as the energies of the natural atomic orbitals.
- (up to 2.3.0) Checkpoint files of optimizations and relaxed scans: the energies of the steps lacked their whole-number part (-0.944 instead of -149.944 Eh) in files that store them relative to a reference energy.
- (up to 2.3.0) Checkpoint files of rigid scans showed the energy of the first point with the structure of the last one. No energy is shown now.
- (up to 2.3.0) Checkpoint files of EOM-CCSD jobs gave wrong excitation energies. They are no longer read; the output file has the correct ones.
- (up to 2.3.0) Optimizations and scans with MP3, MP4, QCISD(T) or BD(T) used the energies of MP2, QCISD or BD.
- (up to 2.3.0) The CCSD(T) energy lost its last digits, and could be cut after any digit, where the archive entry broke it across two lines. CISD, QCISD and BD energies were listed as "CCSD Total". MP4, QCISD(T) and BD(T) totals were missing from the energy components.
- (up to 2.3.0) Scans over a named variable of a Z-matrix had no coordinate values.

### Fixed

- Trajectory window: switching between scan points and the full trajectory with the log scale on raised an error, and on the log scale the lowest point had no mark.

## 2.3.0 — 2026-12-22

- Support selecting among multiple harmonic frequency blocks within a single Gaussian job (e.g. `Opt=(TS, CalcFC)` + `Freq`, `Opt=(CalcAll)`, or `Opt=(RecalcFC=N)`). `GaussianParser.parse_frequencies()` now collects every `Harmonic frequencies` block into `data["frequency_sets"]` paired with its preceding orientation geometry, step/final label, and isolated IR/Raman/normal-mode data while keeping `data["frequencies"]` and `data["freq_coords"]` pointing to the last block for backward compatibility.
- Add a `Frequency Set` selector (`QComboBox`) to `FrequencyDialog` when a job contains multiple frequency blocks; switching blocks updates the mode list, IR/Raman spectrum window, and maps 3D displacement vectors and animation onto that block's matching geometry (restoring the original geometry when the dialog closes).
- Text that only mentions the frequency header, such as a job title, is no longer read as an empty frequency block, and a running job whose last block has only its header shows the finished blocks instead of "No frequency data".
- IR and Raman columns show "-" when the block has no such spectrum, instead of 0.00.
- Frequency window: Play stays disabled in manual displacement mode when another mode is selected, and closing the window while it records a GIF stops the export instead of continuing to draw.
- **Wrong results** (up to 2.2.0): "Optimization converged: Yes" was shown when an earlier scan point or job step had converged but the last optimization stopped or was still running.
- **Wrong results** (up to 2.2.0): after rerunning a calculation under the same file name, the orbital cubes of the earlier run were shown. A cube older than the output (or the checkpoint the orbitals come from) is now computed again. Redo orbital pictures made after such a rerun.
- **Wrong results** (up to 2.2.0): optimization, scan and IRC energies of MP2, CCSD, CCSD(T), double-hybrid and TD-DFT jobs were the SCF energies. They are now the energies of the method. An MP2 reaction path also mixed the two, giving a false well at the saddle point.
- **Wrong results** (up to 2.2.0): gradient arrows could point the wrong way for more than 50 atoms when the structure came from the checkpoint file (`Geom=AllCheck`), and in a running optimization the arrows of the previous step were drawn on the new structure; they are now left out there.
- **Wrong results** (up to 2.2.0): an SCF energy printed with an exponent (`-0.865E-01`, semiempirical methods) lost it.
- **Wrong results** (up to 2.2.0): a scan followed by another scan or optimization in the same file lost scan points to the later job. Points of a second scan are now numbered on from the first.
- **Wrong results** (up to 2.2.0): in files with several jobs, ESP charges were listed under the first job's scheme name (CHELPG or Merz-Kollman).
- Closing the trajectory window while it records a GIF stops the export instead of continuing to draw into the closed window.

## 2.2.0 — 2026-12-20

- Switch multi-orbital MO cube generation (`mo_engine.BatchCalcWorker`) to shared-basis evaluation (`BasisSetEngine.evaluate_mos_on_grid`) with chunk-level parallelism and memory-bounded orbital batching, and optimize `CubeWriter.write` bulk float formatting (100% byte-identical `.cube` output, ~3–3.5× faster than per-orbital threading and lower peak memory).
- Save and restore `Grid Resolution` (`grid_points`) and `Calc Boundary Margin` (`margin`) in MO visualization presets (existing presets without those keys remain compatible).

## 2.1.2 — 2026-12-20

- Wrap the GUI status label and shorten its imaginary-mode suffix to frequencies only (up to 3 modes, with the full list in a tooltip) so long status text no longer stretches the dialog horizontally.

## 2.1.1 — 2026-12-20

- Use MoleditPy's public bulk atom-coloring API (`context.get_3d_controller().set_atom_colors(...)`, available since MoleditPy 4.11.1) in Atomic Charges apply/reset instead of mutating private `_plugin_color_overrides` directly.

## 2.1.0 — 2026-12-20

- Parallelize multi-orbital MO cube generation (multi-selection in the MO dialog and multi-orbital compare batches) via `BatchCalcWorker` using `ThreadPoolExecutor` (`max_workers = min(orbitals, cpu_count)`). Single-orbital generation remains unchanged, `mo_engine.py` is untouched, and generated `.cube` files are byte-identical to sequential generation.

## 2.0.4 — 2026-12-16

- `PLUGIN_SUPPORTED_PYTHON_VERSION` is now `">=3.9"` (was `">=3.9, <3.15"`): the plugin no longer declares an upper Python bound, so the Plugin Installer stops warning on Python 3.15 and later. Metadata only; no code or behaviour changes.
- CI also runs the test suite on Python 3.15.

## 2.0.3 — 2026-12-15

- `mo_engine.py` is now byte-identical to the canonical engine shared by
  the MoleditPy analyzers (ORCA / Gaussian / GAMESS Result Analyzer,
  Molden Analyzer), with no per-repository edits: the MO dialog assigns
  `mo_engine.ANALYZER_NAME = "Gaussian Result Analyzer"` at import, so
  cube comment lines and the generation-settings stamp are unchanged.
  No behaviour or orbital-value changes.

## 2.0.2 — 2026-12-15

- The MO cube engine (`mo_engine.py`) is now the canonical engine shared by
  the MoleditPy result analyzers, replacing this plugin's own copy. It
  evaluates Cartesian shells in the canonical (GAMESS print) component
  order, so the MO dialog permutes Gaussian's Cartesian f/g/h/i
  coefficients into that order when building the coefficient vector;
  spherical shells, p and Cartesian d were already in canonical order.
  Orbital values are unchanged. The first comment line of a written cube
  now reads "Gaussian Result Analyzer Cube File: ..." (it was "Gaussian
  Analyzer Cube File: ..."); the generation-settings stamp on the second
  line is unchanged, so cubes written by earlier versions are still
  recognised and reused.

## 2.0.1 — 2026-12-14

- Metadata release: added CITATION.cff so Zenodo records list the
  correct author. No code or behaviour changes.

## 2.0.0 — 2026-12-13

Verified correctness milestone release. Code and behaviour are identical to `1.10.0` (no new breaking changes); the major version marks the completion of the full correctness audit and `s`–`i` reference verification across the `1.8.0`–`1.10.0` series.

Users upgrading from `1.x` versions earlier than `1.8.3` should review the **Wrong results** entries below (especially 1-based MO numbering/cube filenames, `.fchk` TD=(50-50) triplet handling and velocity oscillator strengths, multi-step frequency animation geometry, open-shell NBO alpha/beta separation, NMR `J` coupling signs, double-hybrid MP2 correlation, and rigid-scan population matching) and regenerate affected figures or exports.

## 1.10.0 — 2026-12-12

- **Spherical and Cartesian h (`l=5`) and i (`l=6`) shells, plus Cartesian g (`l=4`) shells, in the MO window.** Basis sets such as `cc-pV5Z` and `cc-pV6Z` (both default spherical and `6D 10F` Cartesian) and mixed settings (`5D 10F`, `6D 7F`) are now evaluated from `.fchk` files and from `.log` files alone (`Pop=Full GFInput IOp(6/7=3)`). Cartesian g (15), h (21) and i (28) shells follow Gaussian's `ZZZZ…XXXX` ordering and are detected per angular momentum from the MO table labels; shells beyond i (`l >= 7`) continue to raise `UnsupportedBasisError`.
- New MO reference tests against Gaussian 16 `cubegen` outputs (`tests/test_mo_reference_gaussian_high_l.py`) covering Pople `SP` shells (`6-31G(d)` RHF and UHF triplet `CH2`, `6-311+G(2df,2p)`), mixed `5D 10F` / `6D 7F` (`cc-pVTZ`, `cc-pVQZ`), and spherical and Cartesian `cc-pV5Z` and `cc-pV6Z` (including h- and i-dominated virtual orbitals).

## 1.9.0 — 2026-12-12

- **1.6.0 to 1.8.3: a closed-shell TD=Triplets job could not be opened in the TD-DFT window.** The window shows a closed-shell run's singlets, so a job that printed only triplets was refused with "No TDDFT/TDA excitation energies found." It now opens on its triplets. ([#68](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/68))
- The TD-DFT window can show the triplets of a `TD=(50-50)` run. A **States** selector, there only when the job printed states of more than one multiplicity, offers the singlets (the default, as before), the triplets, or all states; for `h2co_td5050` "Singlets (6)", "Triplets (6)" (states 1, 3, 4, 5, 8, 9) and "All states (12)", from the log, the checkpoint alone or both. Each state shows its multiplicity in a new state picker above the info panel, which lists every shown state so dark ones can be chosen, in the info panel ("Multiplicity: 3 (Triplet)", state 1 at 3.2360 eV, 383.14 nm), in the text report (`State  : Triplet (3)`) and in the stick CSV, which gains State, Multiplicity and Label columns and, beyond the default, lists the zero-strength states too (the six triplets at f = 0). Triplets have no oscillator strength, so they get markers and no band: the absorption curve with all 12 states is identical to the singlets' in both gauges. ([#65](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/65))
- Each excited state's label is shown as the log prints it ("Singlet-A2", "Triplet-A1"): in the state picker ("State 2 (Singlet-A2)  4.0104 eV  309.16 nm"), the info panel title ("Excited State 1 (Triplet-A2)"), the text report and the stick CSV's Label column; `label` was already in the parsed data. A checkpoint alone stores no symmetry (`ETran sym` is all 0), so its states show their multiplicity only ("Excited State 1 (Triplet)") and an empty Label. ([#66](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/66))
- Raman depolarization ratios: the `Depolar (P)` and `Depolar (U)` rows Gaussian prints under each `Freq=Raman` block are read into `depolar_p` and `depolar_u` and shown beside the Raman activity in the Frequencies window and in the Raman stick CSV. `water_raman.out`: 0.5300 / 0.1830 / 0.7500 and 0.6928 / 0.3094 / 0.8571; `water_fk_raman.out` 0.5300 / 0.1831 / 0.7500 and 0.6928 / 0.3095 / 0.8571, the same from its checkpoint alone (`Vib-E2`, 0.530041 … 0.857143). Jobs without Raman, such as the benzene ones, get no columns. ([#67](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/67))

## 1.8.3 — 2026-12-12

- **Wrong results, all earlier versions: a TD=(50-50) checkpoint opened alone put its triplets in the TD-DFT window as unlabelled states.** `h2co_td5050.fchk` records each state's spin (`ETran spin`: 0 singlet, 2 triplet), but every state came out with no multiplicity, so the closed-shell filter kept all 12: the window and its text report listed the triplet at 3.2360 eV (383.14 nm) as "Excited State 1" among the singlets, and `parse` printed "Excited: 12 states". The multiplicity of a closed-shell checkpoint's states is now read, so the window gets the same six singlets (2, 6, 7, 10, 11, 12) as from the log, and `parse` prints "12 states (6 mult 1, 6 mult 3)". Since 1.6.0 a log of the same run already dropped the triplets. **Re-open TD=(50-50) checkpoints opened without their log, and redo reports exported from them.** ([#62](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/62))
- A checkpoint opened alone now gives rotatory strengths in both gauges, so its CD spectrum is drawn. They were 0 before 1.8.2 and N/A in 1.8.2, so the CD spectrum was flat or empty and its stick export was refused. They are computed from the checkpoint's electric, velocity and magnetic transition dipoles (R(length) = -K μ·m, R(velocity) = K p·m / ΔE, K = 235.72182 × 10⁻⁴⁰ cgs per atomic unit) and rounded to four decimals as the log prints them. For `methyloxirane_td.fchk` all 20 values match the log's R(length) and R(velocity) tables to the last digit, state 1 -36.8866 and -38.5833 (worst difference before rounding 4.8e-5). Formaldehyde's are 0.0000, as in its log. **Re-plot CD spectra of checkpoints opened alone.** ([#63](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/63))
- New reference tests against real Gaussian 16 C.02 TD-DFT output (`tests/test_feature_reference_gaussian_td.py`), each opened as log, checkpoint and both: (R)-methyloxirane, Opt then Link1 TD(NStates=10), all 10 states' energies, length and velocity oscillator strengths and R(length)/R(velocity) (state 1 8.1162 eV, f 0.0259/0.0286, R -36.8866/-38.5833) in the parsed data, the CD and absorption sticks, the info panel and the text report, and the Link1 job shown (-192.965264632 Eh, HOMO -0.26823 Eh); formaldehyde TD(50-50,NStates=6), 12 states with their multiplicity (6 singlets, 6 triplets), the TD-DFT window getting the six singlets, and the strengths of the bright singlets (f 0.1418 and 0.4365). A checkpoint keeps excited-state energies to 1e-6 Eh, so its energies agree with the log's within 6e-5 eV.

## 1.8.2 — 2026-12-12

- **Wrong results, all earlier versions: the Frequencies window animated the modes on the final structure, not on the geometry they were computed at.** In a file where a later job step moves the molecule, such as `hcn_irc.out` (Opt Freq, then an IRC), the displacement vectors of the Freq step's standard orientation were added to the last IRC point in the input orientation, up to 1.32 Å away atom by atom (H–N 1.22 Å instead of the TS's 1.45 Å), so every mode was drawn distorted. The parser now records the geometry the modes belong to (`freq_coords`, the last orientation table before them) and the window uses it. **Re-inspect or re-export (GIF) modes of multi-step jobs.** ([#51](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/51))
- **Wrong results, all earlier versions: a double hybrid showed its beta-beta MP2 term as "MP2 Correlation".** B2PLYP prints the spin components (`beta-beta ... E2= -0.7632148167D-02`) and `E2(B2PLYP)`, but no plain `E2 =` line, so the Energy Components window and `energy_components` listed MP2 Correlation -0.00763215 Eh next to the right double-hybrid correlation -0.05997931 Eh. Only the line that starts with `E2 =` is read now, so a double hybrid lists its own two rows. MP2, CCSD and CCSD(T) jobs are unchanged. ([#52](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/52))
- **Wrong results, all earlier versions: the NMR window dropped the sign of J.** Gaussian prints J(O2,H6) = -0.587840D+02 Hz for methanol; the table read "H5=58.8", now "H6=-58.8". The cutoff and the simulated multiplets still use |J|, so spectra are unchanged. **Recheck coupling signs copied or exported from the NMR table.** ([#53](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/53))
- **The NMR window numbered atoms from 0; Gaussian numbers them from 1.** Methanol's carbon row read "0 C … O1=20.7, H2=136.9"; it is now "1 C … O2=20.7, H3=136.9", as in the log's C1, O2, H3–H6. The Idx column, merged rows, J partners, peak and 3D labels, the table CSV and the stick-spectrum CSV's AtomIndices all count from 1. **An AtomIndices column exported by an earlier version is one lower than Gaussian's numbers.** ([#54](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/54))
- **The Atomic Charges window and its CSV numbered atoms from 0.** Water's O read "0" in the Idx column and the CSV's Index; it is now 1, like every other atom number shown (forces, NBO). Internal indices are unchanged. **An Index column exported by an earlier version is one lower than Gaussian's numbers.** ([#55](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/55))
- **Wrong results, 1.1.0 to 1.8.1: an open-shell NBO analysis mixed its alpha and beta sets.** For `methyl_radical_nbo.out` the Bond Analysis table showed the beta orbitals (`LP*( 1) C 1 0.00000`) under the alpha set's "Lewis 4.99907 e (99.98%)", unlabelled, with the alpha set's bending table; the alpha orbitals (`LP ( 1) C 1 1.00000`) were never shown and the beta Lewis total (3.99969) nowhere. Orbitals, hybrids, E(2), bending and Lewis totals are now read per spin set, and the window lists both sets with a Spin column and one labelled Lewis line each. Closed-shell output is unchanged. Hybrids from Gaussian's built-in NBO 3.1 (`Bond orbital/ Coefficients/ Hybrids`, no spaces around the slashes) are now read too; only NBO 7's were before. **Re-read open-shell NBO results.** ([#56](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/56))
- **Wrong results, all earlier versions: a checkpoint opened alone gave a velocity-gauge oscillator strength of 0 for every state, and rotatory strengths of 0.** For `h2co_fk_tddft.fchk` states 2, 3, 4 and 6 are now 0.0192, 0.0500, 0.0527 and 0.0040, as in the log, computed from the checkpoint's velocity transition dipoles. Rotatory strengths cannot be checked against a log here, so they are now shown as N/A instead of 0. The CD spectrum of a checkpoint alone is therefore left empty instead of being drawn from zeros. **Re-plot velocity-gauge spectra made from a checkpoint alone.** ([#57](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/57))
- **Wrong results, 0.3.0 to 1.8.1: a rigid scan showed the first point's charges, dipole and orbital energies with the last point's structure and energy.** `ethane_rigid_scan.out` prints its population analysis at 60° only, but the charges (C -0.596266), dipole and orbital energies were shown with the 120° structure and its SCF energy -78.7885222839 Eh. A population analysis printed at another geometry than the final structure is now left out. Optimizations, relaxed scans and IRCs, which print it at their final point, are unchanged. ([#58](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/58))
- **Wrong results, 1.2.1 to 1.8.1: `xyz FILE --all` wrote every optimisation cycle of a relaxed scan, each labelled with its point.** `ethane_scan.out` gave 28 frames, four called "point 1" with energies from -78.793008 to -78.793948 Eh. It now writes each point once, at its optimised structure (7 frames, point 1 at -78.7939481 Eh), as the command's help says. Rigid scans and IRCs are unchanged. **Re-export relaxed-scan trajectories.** ([#59](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/59))
- The test suite no longer writes a `settings.json` into the package folder (`tests/test_force_analysis.py` saved the force colour there). ([#60](https://github.com/HiroYokoyama/moleditpy_gaussian_result_analyzer/issues/60))
- New reference tests against real Gaussian 16 output: water with Cartesian 6D/10F functions (`tests/test_mo_reference_gaussian_cartesian.py`; cubes match cubegen's to 1.8e-6 from the checkpoint and 1.9e-5 from the log, relative L2 on the exact grid, and the wrong convention fails), and HI with an effective core potential (`tests/test_mo_reference_gaussian_ecp.py`; HOMO/LUMO rows 13 and 14, cubes match cubegen's to 1.4e-6 from the checkpoint and 1.2e-5 from the log, iodine written as element 53). No code change was needed.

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
