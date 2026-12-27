"""Regression checks for the AWES thin-disk out-of-sample validation artifact."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_awes_independent_selection_thin_disk_validation():
    d = json.loads((ROOT / "results" / "outputs" / "step_15_apertif_awes_validation.json").read_text())
    assert d["status"] == "PASS"
    assert d["catalog"]["n_grade1_accepted_clean"] == 225
    assert d["frozen_tep_parameters"]["n_refitted_parameters"] == 0

    thin = d["thin_disk_analysis_all_grade1"]
    assert thin["n_grade1_evaluated"] == 225
    assert thin["solver_validation_freeman_exponential_disk_max_rel_err"] < 1e-4

    rows = {r["subset_id"]: r for r in d["zero_parameter_velocity_validation_independent_selection"]}
    all_g1 = rows["all_grade1_pure_gas_lower_bound"]
    assert all_g1["n_galaxies"] == 225
    assert abs(all_g1["median_log10_vobs_over_vtep_thin_disk_dex"] - 0.0725) < 1e-6
    assert all_g1["fraction_vobs_ge_vtep_gas_lower_bound"] > 0.70
    assert all_g1["newtonian_thin_disk_underprediction_factor"] > 3.4

    d85 = rows["indep_mhi_lt8p5_plus35pct_stars"]
    assert d85["n_galaxies"] == 18
    assert abs(d85["median_log10_vobs_over_vtep_thin_disk_dex"] - 0.0154) < 1e-6
    assert d85["bootstrap95_median_dex"] == [-0.0323, 0.0437]

    d85_inc = rows["indep_mhi_lt8p5_inc45_plus35pct_stars"]
    assert d85_inc["n_galaxies"] == 13
    assert abs(d85_inc["median_log10_vobs_over_vtep_thin_disk_dex"] - 0.005) < 1e-6
    assert d85_inc["bootstrap95_median_dex"] == [-0.0267, 0.0441]
    assert d85_inc["newtonian_thin_disk_underprediction_factor"] > 3.0

    d88 = rows["indep_mhi_lt8p8_plus35pct_stars"]
    assert d88["n_galaxies"] == 30
    assert abs(d88["median_log10_vobs_over_vtep_thin_disk_dex"] - 0.0287) < 1e-6
    assert d88["bootstrap95_median_dex"] == [-0.0034, 0.0544]


def test_awes_mass_stratified_physical_lower_bound_and_zero_bias():
    d = json.loads((ROOT / "results" / "outputs" / "step_15_apertif_awes_validation.json").read_text())
    thin = d["thin_disk_analysis_all_grade1"]

    # Every independent log10 M_HI bin must respect V_obs >= V_TEP(M_gas) lower bound
    # and yield physical implied gas fraction f_gas <= 1.
    mt = thin["mass_stratified_table_all_225_zero_vcut"]
    assert len(mt) == 5
    for row in mt:
        assert row["median_residual_thin_disk_pure_gas_dex"] > 0.0
        assert row["newtonian_underprediction_factor_pure_gas"] > 3.2
        assert 0.2 <= row["median_implied_f_gas_thin_disk"] <= 1.0
        assert 0.2 <= row["median_implied_f_gas_spherical"] <= 1.0

    # Zero spurious inclination or mass-residual bias in independent-selection dwarfs
    corr = thin["spearman_correlations"]
    assert corr["dwarf_mhi_lt8p8_res_vs_inclination"]["p"] > 0.10
    assert corr["dwarf_mhi_lt8p8_res_vs_log10_m_hi"]["p"] > 0.10
    assert corr["all_225_res_vs_log10_m_hi"]["p"] > 0.10

    # Full-sample inclination diagnostic is explicitly reported and matches MOND identically
    assert "enclosed_gas_fraction_sequence_grade1_by_vout" not in d
    assert abs(corr["all_225_res_vs_inclination"]["rho"] - 0.364) < 1e-3
    assert abs(corr["all_225_mond_rar_res_vs_inclination"]["rho"] - 0.364) < 1e-3
    assert corr["all_225_v_tep_disk_vs_inclination"]["p"] > 0.50
    i45 = thin["inclination_cutoff_diagnostics_all_225"]["i_ge_45_deg"]
    assert i45["n"] == 167
    assert i45["fraction_vobs_ge_vtep_gas_lower_bound"] > 0.77
