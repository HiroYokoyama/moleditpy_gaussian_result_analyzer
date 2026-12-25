"""The features the Gaussian analyzer claims, with the real output that shows each."""

# Every claimed window: (fixture, main-window slot, window class).
CLAIMS = [
    ("basic/water_6d_mo", "show_scf_trace", "SCFTraceDialog"),
    ("basic/water_6d_mo", "show_mo_analyzer", "MODialog"),
    ("basic/h2co_5d7f_mo", "show_mo_analyzer", "MODialog"),
    ("basic/o2_triplet_uhf_opt", "show_mo_analyzer", "MODialog"),
    ("basic/o2_triplet_uhf_opt", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/ethane_scan", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/ethane_rigid_scan", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/hcn_irc", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/tetratriacontane_opt", "show_forces", "ForceViewerDialog"),
    ("basic/benzene_gradient", "show_forces", "ForceViewerDialog"),
    ("basic/water_chelpg", "show_charges", "ChargeDialog"),
    ("basic/water_mk", "show_charges", "ChargeDialog"),
    ("basic/water_6d_mo", "show_dipole", "DipoleDialog"),
    ("basic/water_raman", "show_freq", "FrequencyDialog"),
    ("basic/benzene_opt_freq", "show_thermal", "ThermalTableDialog"),
    ("basic/h2co_tddft", "show_tddft", "TDDFTDialog"),
    ("basic/methanol_nmr", "show_nmr", "NMRDialog"),
    ("basic/water_6d_mo", "show_bond_analysis", "BondAnalysisDialog"),
    ("basic/water_mp2", "show_energy_components", "EnergyComponentsDialog"),
    ("basic/water_ccsdt", "show_energy_components", "EnergyComponentsDialog"),
    ("basic/water_d3bj", "show_properties", "PropertiesDialog"),
    ("result_tables/polar_dynamic", "show_properties", "PropertiesDialog"),
    ("result_tables/optical_rotation", "show_properties", "PropertiesDialog"),
    ("basic/o2_triplet_uhf_opt", "show_density", "DensityDialog"),
    ("basic/water_6d_mo", "show_density", "DensityDialog"),
    ("result_tables/epr", "show_dos", "DosDialog"),
    ("basic/water_6d_mo", "show_dos", "DosDialog"),
    ("result_tables/nto_rhf", "show_mo_analyzer", "MODialog"),
    ("result_tables/epr", "show_epr", "ResultTableDialog"),
    ("result_tables/smd", "show_solvation", "ResultTableDialog"),
    ("result_tables/pcm", "show_solvation", "ResultTableDialog"),
    ("result_tables/counterpoise", "show_counterpoise", "ResultTableDialog"),
    ("result_tables/vibronic_absorption", "show_vibronic", "VibronicDialog"),
    ("result_tables/vibronic_emission", "show_vibronic", "VibronicDialog"),
    ("result_tables/vcd", "show_freq", "FrequencyDialog"),
    ("basic/water_6d_mo", "show_properties", "PropertiesDialog"),
]

# The same windows from a formatted checkpoint alone.
CLAIMS += [
    ("basic/water_fk_plain.fchk", "show_mo_analyzer", "MODialog"),
    ("basic/h2co_fk_5d7f.fchk", "show_mo_analyzer", "MODialog"),
    ("basic/o2_fk_uhf.fchk", "show_mo_analyzer", "MODialog"),
    ("basic/o2_fk_uhf.fchk", "show_density", "DensityDialog"),
    ("basic/water_fk_opt.fchk", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/ethane_fk_scan.fchk", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/water_fk_force.fchk", "show_forces", "ForceViewerDialog"),
    ("basic/water_fk_chelpg.fchk", "show_charges", "ChargeDialog"),
    ("basic/water_fk_plain.fchk", "show_dipole", "DipoleDialog"),
    ("basic/water_fk_raman.fchk", "show_freq", "FrequencyDialog"),
    ("basic/h2co_fk_tddft.fchk", "show_tddft", "TDDFTDialog"),
    ("basic/water_fk_mp2.fchk", "show_energy_components", "EnergyComponentsDialog"),
]

# (fixture, slot, controls that must be there, controls that must not).
CONTROLS = [
    (
        "basic/ethane_scan",
        "show_trajectory",
        {"Scan Points", "All Trajectory", "Coordinate"},
        {"Load MEP TRJ"},
    ),
    ("basic/h2co_tddft", "show_tddft", {"Absorption", "CD"}, set()),
    ("basic/methanol_nmr", "show_nmr", {"Simulate Coupling"}, set()),
    (
        "basic/water_raman",
        "show_freq",
        {"Open Spectrum (IR / Raman / VCD)..."},
        {"Show Dipole Change"},
    ),
]

TABS = [
    ("basic/water_6d_mo", "show_bond_analysis", "NBO Orbitals", "Mayer"),
    ("basic/water_raman", "show_freq", "Mode Vectors", "Dipole"),
    (
        "result_tables/polar_dynamic",
        "show_properties",
        "Hyperpolarizability",
        "Optical",
    ),
    ("result_tables/epr", "show_epr", "g Tensor", "Mössbauer"),
]

# (fixture, button attribute): a job that has the result enables the button.
BUTTONS = [
    ("basic/water_fk_plain.fchk", "btn_mo"),
    ("basic/water_fk_plain.fchk", "btn_charge"),
    ("basic/water_fk_plain.fchk", "btn_dipole"),
    ("basic/water_fk_opt.fchk", "btn_traj"),
    ("basic/water_fk_force.fchk", "btn_forces"),
    ("basic/water_fk_raman.fchk", "btn_freq"),
    ("basic/h2co_fk_tddft.fchk", "btn_tddft"),
    ("basic/water_6d_mo", "btn_scf"),
    ("basic/water_6d_mo", "btn_mo"),
    ("basic/o2_triplet_uhf_opt", "btn_traj"),
    ("basic/ethane_scan", "btn_traj"),
    ("basic/ethane_rigid_scan", "btn_traj"),
    ("basic/hcn_irc", "btn_traj"),
    ("basic/benzene_gradient", "btn_forces"),
    ("basic/water_chelpg", "btn_charge"),
    ("basic/water_6d_mo", "btn_dipole"),
    ("basic/water_raman", "btn_freq"),
    ("basic/benzene_opt_freq", "btn_therm"),
    ("basic/h2co_tddft", "btn_tddft"),
    ("basic/methanol_nmr", "btn_nmr"),
]

# (fixture, button attribute): a job without the result leaves it disabled.
DISABLED = [
    ("basic/water_6d_mo", "btn_freq"),
    ("basic/water_6d_mo", "btn_tddft"),
    ("basic/water_6d_mo", "btn_nmr"),
    ("basic/water_6d_mo", "btn_traj"),
    ("basic/water_6d_mo", "btn_therm"),
]

# (fixture, section, key): every entry of that section carries the value.
RESULTS = [
    ("basic/h2co_tddft", "tddft", "mult"),
    ("basic/h2co_tddft", "tddft", "label"),
    ("basic/h2co_fk_tddft.fchk", "tddft", "mult"),
    ("basic/water_raman", "frequencies", "depolar_p"),
    ("result_tables/vcd", "frequencies", "vcd"),
    ("basic/water_raman", "frequencies", "depolar_u"),
    ("basic/water_fk_raman.fchk", "frequencies", "depolar_p"),
    ("basic/water_fk_raman.fchk", "frequencies", "depolar_u"),
]
