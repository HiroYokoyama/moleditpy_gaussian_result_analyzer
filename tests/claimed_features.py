"""The features the Gaussian analyzer claims, with the real output that shows each."""

# Every claimed window: (fixture, main-window slot, window class).
CLAIMS = [
    ("water_6d_mo", "show_scf_trace", "SCFTraceDialog"),
    ("water_6d_mo", "show_mo_analyzer", "MODialog"),
    ("h2co_5d7f_mo", "show_mo_analyzer", "MODialog"),
    ("o2_triplet_uhf_opt", "show_mo_analyzer", "MODialog"),
    ("o2_triplet_uhf_opt", "show_trajectory", "TrajectoryResultDialog"),
    ("ethane_scan", "show_trajectory", "TrajectoryResultDialog"),
    ("ethane_rigid_scan", "show_trajectory", "TrajectoryResultDialog"),
    ("hcn_irc", "show_trajectory", "TrajectoryResultDialog"),
    ("tetratriacontane_opt", "show_forces", "ForceViewerDialog"),
    ("benzene_gradient", "show_forces", "ForceViewerDialog"),
    ("water_chelpg", "show_charges", "ChargeDialog"),
    ("water_mk", "show_charges", "ChargeDialog"),
    ("water_6d_mo", "show_dipole", "DipoleDialog"),
    ("water_raman", "show_freq", "FrequencyDialog"),
    ("benzene_opt_freq", "show_thermal", "ThermalTableDialog"),
    ("h2co_tddft", "show_tddft", "TDDFTDialog"),
    ("methanol_nmr", "show_nmr", "NMRDialog"),
    ("water_6d_mo", "show_bond_analysis", "BondAnalysisDialog"),
    ("water_mp2", "show_energy_components", "EnergyComponentsDialog"),
    ("water_ccsdt", "show_energy_components", "EnergyComponentsDialog"),
    ("water_d3bj", "show_properties", "PropertiesDialog"),
    ("result_tables/polar_dynamic", "show_properties", "PropertiesDialog"),
    ("result_tables/optical_rotation", "show_properties", "PropertiesDialog"),
    ("o2_triplet_uhf_opt", "show_density", "DensityDialog"),
    ("water_6d_mo", "show_density", "DensityDialog"),
    ("result_tables/epr", "show_dos", "DosDialog"),
    ("water_6d_mo", "show_dos", "DosDialog"),
    ("result_tables/nto_rhf", "show_mo_analyzer", "MODialog"),
    ("result_tables/epr", "show_epr", "ResultTableDialog"),
    ("result_tables/smd", "show_solvation", "ResultTableDialog"),
    ("result_tables/pcm", "show_solvation", "ResultTableDialog"),
    ("result_tables/counterpoise", "show_counterpoise", "ResultTableDialog"),
    ("result_tables/vibronic_absorption", "show_vibronic", "VibronicDialog"),
    ("result_tables/vibronic_emission", "show_vibronic", "VibronicDialog"),
    ("result_tables/vcd", "show_freq", "FrequencyDialog"),
    ("water_6d_mo", "show_properties", "PropertiesDialog"),
]

# The same windows from a formatted checkpoint alone.
CLAIMS += [
    ("water_fk_plain.fchk", "show_mo_analyzer", "MODialog"),
    ("h2co_fk_5d7f.fchk", "show_mo_analyzer", "MODialog"),
    ("o2_fk_uhf.fchk", "show_mo_analyzer", "MODialog"),
    ("o2_fk_uhf.fchk", "show_density", "DensityDialog"),
    ("water_fk_opt.fchk", "show_trajectory", "TrajectoryResultDialog"),
    ("ethane_fk_scan.fchk", "show_trajectory", "TrajectoryResultDialog"),
    ("water_fk_force.fchk", "show_forces", "ForceViewerDialog"),
    ("water_fk_chelpg.fchk", "show_charges", "ChargeDialog"),
    ("water_fk_plain.fchk", "show_dipole", "DipoleDialog"),
    ("water_fk_raman.fchk", "show_freq", "FrequencyDialog"),
    ("h2co_fk_tddft.fchk", "show_tddft", "TDDFTDialog"),
    ("water_fk_mp2.fchk", "show_energy_components", "EnergyComponentsDialog"),
]

# (fixture, slot, controls that must be there, controls that must not).
CONTROLS = [
    (
        "ethane_scan",
        "show_trajectory",
        {"Scan Points", "All Trajectory", "Coordinate"},
        {"Load MEP TRJ"},
    ),
    ("h2co_tddft", "show_tddft", {"Absorption", "CD"}, set()),
    ("methanol_nmr", "show_nmr", {"Simulate Coupling"}, set()),
    (
        "water_raman",
        "show_freq",
        {"Open Spectrum (IR / Raman / VCD)..."},
        {"Show Dipole Change"},
    ),
]

TABS = [
    ("water_6d_mo", "show_bond_analysis", "NBO Orbitals", "Mayer"),
    ("water_raman", "show_freq", "Mode Vectors", "Dipole"),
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
    ("water_fk_plain.fchk", "btn_mo"),
    ("water_fk_plain.fchk", "btn_charge"),
    ("water_fk_plain.fchk", "btn_dipole"),
    ("water_fk_opt.fchk", "btn_traj"),
    ("water_fk_force.fchk", "btn_forces"),
    ("water_fk_raman.fchk", "btn_freq"),
    ("h2co_fk_tddft.fchk", "btn_tddft"),
    ("water_6d_mo", "btn_scf"),
    ("water_6d_mo", "btn_mo"),
    ("o2_triplet_uhf_opt", "btn_traj"),
    ("ethane_scan", "btn_traj"),
    ("ethane_rigid_scan", "btn_traj"),
    ("hcn_irc", "btn_traj"),
    ("benzene_gradient", "btn_forces"),
    ("water_chelpg", "btn_charge"),
    ("water_6d_mo", "btn_dipole"),
    ("water_raman", "btn_freq"),
    ("benzene_opt_freq", "btn_therm"),
    ("h2co_tddft", "btn_tddft"),
    ("methanol_nmr", "btn_nmr"),
]

# (fixture, button attribute): a job without the result leaves it disabled.
DISABLED = [
    ("water_6d_mo", "btn_freq"),
    ("water_6d_mo", "btn_tddft"),
    ("water_6d_mo", "btn_nmr"),
    ("water_6d_mo", "btn_traj"),
    ("water_6d_mo", "btn_therm"),
]

# (fixture, section, key): every entry of that section carries the value.
RESULTS = [
    ("h2co_tddft", "tddft", "mult"),
    ("h2co_tddft", "tddft", "label"),
    ("h2co_fk_tddft.fchk", "tddft", "mult"),
    ("water_raman", "frequencies", "depolar_p"),
    ("result_tables/vcd", "frequencies", "vcd"),
    ("water_raman", "frequencies", "depolar_u"),
    ("water_fk_raman.fchk", "frequencies", "depolar_p"),
    ("water_fk_raman.fchk", "frequencies", "depolar_u"),
]
