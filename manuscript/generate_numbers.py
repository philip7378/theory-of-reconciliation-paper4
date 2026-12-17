#!/usr/bin/env python3
"""Deterministic macro generator for Paper IV (paper4/numbers.tex).

Reads all 15 sealed JSON certificates across r10_3, r10_4, r10_5, and r10_6 (14 primary
gate certificates plus the r10.7 static-spoke erratum certificate) in philip7378/artifacts-,
records per-macro (json_file, key_path) provenance, and emits paper4/numbers.tex for
headline tables, operator residuals, and numerical benchmarks in paper4/main.pdf.
"""
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parent / "data" / "paper4_archive"

EXPECTED_JSON_FILES = (
    "r10_3/r1003_preflight_probes.json",
    "r10_4/pr_p4_fc_foundations.json",
    "r10_4/pr_p4_1b_ring_c10.json",
    "r10_4/pr_p4_8_transport_and_dispersion.json",
    "r10_4/pr_p4_8_secular_and_gamma0_controls.json",
    "r10_5/pr_p4_2_spin_drain_and_charges.json",
    "r10_5/pr_p4_3_conjugate_chiral_defects.json",
    "r10_5/pr_p4_7_c5_chiral_selection_and_response.json",
    "r10_6/pr_p4_1a_spatial_halo_and_link_eos.json",
    "r10_6/pr_p4_4a_bulk_screening_rational.json",
    "r10_6/pr_p4_4b_leaf_controlled_floor.json",
    "r10_6/pr_p4_5_driven_two_defect_ness.json",
    "r10_6/pr_p4_6a_u5_3d_cluster_halo.json",
    "r10_6/pr_p4_6a_static_spoke_sigma_erratum.json",
    "r10_6/pr_p4_6b_mixed_complex_holonomy.json",
)


def load_json(rel_path: str) -> dict:
    assert rel_path in EXPECTED_JSON_FILES, f"Unexpected JSON path: {rel_path}"
    p = ARTIFACTS / rel_path
    assert p.is_file(), f"Missing JSON certificate: {p}"
    return json.loads(p.read_text())


def resolve_path(obj: Any, path_seq: Tuple[Any, ...]) -> Any:
    cur = obj
    for step in path_seq:
        cur = cur[step]
    return cur


def sci_tex(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0.0"
    av = abs(val)
    exp = int(math.floor(math.log10(av)))
    mant = val / (10.0 ** exp)
    if abs(mant) >= 9.995:
        mant /= 10.0
        exp += 1
    return f"{mant:.{digits}f}\\times 10^{{{exp}}}"


def fix_tex(val: float, digits: int = 6, signed: bool = False) -> str:
    fmt = f"{{:{'+' if signed else ''}.{digits}f}}"
    return fmt.format(val)


def build_macros() -> Tuple[List[Tuple[str, str]], Dict[str, Dict[str, Any]]]:
    jsons = {rel: load_json(rel) for rel in EXPECTED_JSON_FILES}

    f_p0 = "r10_3/r1003_preflight_probes.json"
    f_fc = "r10_4/pr_p4_fc_foundations.json"
    f_1b = "r10_4/pr_p4_1b_ring_c10.json"
    f_8 = "r10_4/pr_p4_8_transport_and_dispersion.json"
    f_8c = "r10_4/pr_p4_8_secular_and_gamma0_controls.json"
    f_2 = "r10_5/pr_p4_2_spin_drain_and_charges.json"
    f_3 = "r10_5/pr_p4_3_conjugate_chiral_defects.json"
    f_7 = "r10_5/pr_p4_7_c5_chiral_selection_and_response.json"
    f_1a = "r10_6/pr_p4_1a_spatial_halo_and_link_eos.json"
    f_4a = "r10_6/pr_p4_4a_bulk_screening_rational.json"
    f_4b = "r10_6/pr_p4_4b_leaf_controlled_floor.json"
    f_5 = "r10_6/pr_p4_5_driven_two_defect_ness.json"
    f_6a = "r10_6/pr_p4_6a_u5_3d_cluster_halo.json"
    f_6b = "r10_6/pr_p4_6b_mixed_complex_holonomy.json"

    macros: List[Tuple[str, str]] = []
    provenance: Dict[str, Dict[str, Any]] = {}

    def add_key(name: str, rel_json: str, key_seq: Tuple[Any, ...], fmt_fn) -> None:
        assert name.isalpha(), f"LaTeX macro name must be strictly alphabetic: {name}"
        assert name not in provenance, f"Duplicate macro: {name}"
        raw_val = resolve_path(jsons[rel_json], key_seq)
        assert isinstance(raw_val, (int, float)) and not isinstance(raw_val, bool), (
            f"Macro {name} did not resolve to numeric scalar: {raw_val!r}"
        )
        tex_val = fmt_fn(float(raw_val))
        macros.append((name, tex_val))
        provenance[name] = {
            "json": rel_json,
            "path": list(key_seq),
            "raw": float(raw_val),
            "tex": tex_val,
            "kind": "direct_key",
        }

    def add_derived(name: str, rel_json: str, dep_paths: List[Tuple[Any, ...]], formula: str, raw_val: float, tex_val: str) -> None:
        assert name.isalpha(), f"LaTeX macro name must be strictly alphabetic: {name}"
        assert name not in provenance, f"Duplicate macro: {name}"
        for pseq in dep_paths:
            v = resolve_path(jsons[rel_json], pseq)
            assert v is not None
        macros.append((name, tex_val))
        provenance[name] = {
            "json": rel_json,
            "dep_paths": [list(p) for p in dep_paths],
            "formula": formula,
            "raw": float(raw_val),
            "tex": tex_val,
            "kind": "derived_from_keys",
        }

    # --- Section 1: FC-1 / FC-2 / FC-2b & P7 Branching / Indefiniteness ---
    add_key("fcOneSplitFro", f_fc, ("FC1_disagreement_closure", "associative_split_XY_minus_XoY_plus_iD_fro_err"), sci_tex)
    add_key("fcOneHthreeFro", f_fc, ("FC1_disagreement_closure", "H3C_degree3_rank2_violation_fro"), lambda v: fix_tex(v, 6))
    add_key("fcTwoVarErr", f_fc, ("FC2_pure_frame_invariance_singlet_equivalence", "variance_identity_max_abs_err"), sci_tex)
    add_key("pSevenHcommFro", f_p0, ("P7_reconciliation_branching_and_structured_vacuum", "H_comm_fro_residual"), sci_tex)
    part_res = jsons[f_p0]["P7_reconciliation_branching_and_structured_vacuum"]["partition_residuals_fro"]
    add_derived(
        "pSevenPartMaxFro", f_p0,
        [("P7_reconciliation_branching_and_structured_vacuum", "partition_residuals_fro", k) for k in part_res],
        "max(partition_residuals_fro.values())",
        max(part_res.values()), sci_tex(max(part_res.values()))
    )
    add_key("censChainFourMax", f_p0, ("P7_reconciliation_branching_and_structured_vacuum", "Dadj_MG_indefinite_eigenvalue_census", "chain_N4", "max_eig"), lambda v: fix_tex(v, 6))
    add_key("censChainFiveMax", f_p0, ("P7_reconciliation_branching_and_structured_vacuum", "Dadj_MG_indefinite_eigenvalue_census", "chain_N5", "max_eig"), lambda v: fix_tex(v, 6))
    add_key("censRingFourMax", f_p0, ("P7_reconciliation_branching_and_structured_vacuum", "Dadj_MG_indefinite_eigenvalue_census", "ring_C4", "max_eig"), lambda v: fix_tex(v, 6))

    # --- Section 2A: PR-P4-1B (Periodic Rings C4..C12) ---
    add_key("ringCsixEonePi", f_1b, ("scaling_analysis", "E1_pi_sequence_C4_to_C12", 1), lambda v: fix_tex(v, 9))
    add_key("ringCeightEonePi", f_1b, ("scaling_analysis", "E1_pi_sequence_C4_to_C12", 2), lambda v: fix_tex(v, 9))
    add_key("ringCtenEonePi", f_1b, ("scaling_analysis", "E1_pi_sequence_C4_to_C12", 3), lambda v: fix_tex(v, 9))
    add_key("ringCtwelveEonePi", f_1b, ("scaling_analysis", "E1_pi_sequence_C4_to_C12", 4), lambda v: fix_tex(v, 9))
    add_key("ringDeltaInf", f_1b, ("scaling_analysis", "E1_pi_aitken_extrapolated_Delta_inf"), lambda v: fix_tex(v, 9))
    add_key("ringGapRatioTenEight", f_1b, ("scaling_analysis", "consecutive_gap_diff_ratios", "(C10-C8)/(C8-C6)"), lambda v: fix_tex(v, 6))
    add_key("ringGapRatioTwelveTen", f_1b, ("scaling_analysis", "consecutive_gap_diff_ratios", "(C12-C10)/(C10-C8)"), lambda v: fix_tex(v, 6))
    for idx, word in [(0, "Four"), (1, "Six"), (2, "Eight"), (3, "Ten"), (4, "Twelve")]:
        add_key(f"ringJtwoShift{word}", f_1b, ("scaling_analysis", "J2_shift_sequence_C4_to_C12", idx), lambda v: fix_tex(v, 9))
    for idx, word in [(1, "Six"), (2, "Eight"), (3, "Ten"), (4, "Twelve")]:
        add_key(f"ringJzeroShift{word}", f_1b, ("scaling_analysis", "J0_shift_sequence_C4_to_C12", idx), lambda v: fix_tex(v, 7))
    r_keys = ("C4", "C6", "C8", "C10", "C12")
    max_vac_err = max(jsons[f_1b]["rings"][rk]["vacuum_check"]["bond_weight_max_abs_err"] for rk in r_keys)
    add_derived(
        "ringVacMaxAbsErr", f_1b,
        [("rings", rk, "vacuum_check", "bond_weight_max_abs_err") for rk in r_keys],
        "max_rk(bond_weight_max_abs_err)",
        max_vac_err, sci_tex(max_vac_err)
    )
    add_key("ringCtenRmpct", f_1b, ("rings", "C10", "single_triplon", "dispersion_by_k", "m=5_k=1.0pi", "R_M_pct"), lambda v: fix_tex(v, 4))

    # --- Section 2B: PR-P4-1A (Two-Channel Link EoS, Back-Action, & Spatial Halo) ---
    add_key("eosMaxAbs", f_1a, ("part1a_two_channel_link_eos", "residuals", "eos_max_abs"), sci_tex)
    add_key("eosFro", f_1a, ("part1a_two_channel_link_eos", "residuals", "eos_fro"), sci_tex)
    add_key("scarMaxAbs", f_1a, ("part1a_two_channel_link_eos", "residuals", "scar_law_Ddag_Sigma_plus_M_max_abs"), sci_tex)
    add_key("scarFro", f_1a, ("part1a_two_channel_link_eos", "residuals", "scar_law_Ddag_Sigma_plus_M_fro"), sci_tex)
    add_key("akltImutVac", f_1a, ("part1b_infinite_aklt_backaction_rationals", "vacuum_AKLT_inf", "I_mut_nats"), lambda v: fix_tex(v, 9))
    add_key("akltImutDxZero", f_1a, ("part1b_infinite_aklt_backaction_rationals", "by_distance_dx", "dx=0", "I_mut_nats"), lambda v: fix_tex(v, 9))
    add_key("akltDeltaImutDxZero", f_1a, ("part1b_infinite_aklt_backaction_rationals", "by_distance_dx", "dx=0", "Delta_I_mut_nats"), lambda v: fix_tex(v, 9, signed=True))
    add_key("akltImutDxOne", f_1a, ("part1b_infinite_aklt_backaction_rationals", "by_distance_dx", "dx=1", "I_mut_nats"), lambda v: fix_tex(v, 9))
    add_key("akltDeltaImutDxOne", f_1a, ("part1b_infinite_aklt_backaction_rationals", "by_distance_dx", "dx=1", "Delta_I_mut_nats"), lambda v: fix_tex(v, 9, signed=True))
    add_key("weCrosscheckErr", f_1a, ("part2_wigner_eckart_crosscheck_max_err",), sci_tex)
    add_key("yOneOneOneLam", f_1a, ("part2a_symmetric_Y_stars", "Y(1,1,1)_N=4", "lambda_0"), lambda v: fix_tex(v, 9))
    add_key("yTwoTwoTwoLam", f_1a, ("part2a_symmetric_Y_stars", "Y(2,2,2)_N=7", "lambda_0"), lambda v: fix_tex(v, 9))
    add_key("yThreeThreeThreeLam", f_1a, ("part2a_symmetric_Y_stars", "Y(3,3,3)_N=10", "lambda_0"), lambda v: fix_tex(v, 9))
    add_key("starTailNineLam", f_1a, ("part2b_star_plus_tail_t1_to_9", "t=9_N=12", "lambda_0"), lambda v: fix_tex(v, 9))
    add_key("starTailNineSplit", f_1a, ("part2d_t9_semi_infinite_hub_cluster_J1_plus_J2", "intra_cluster_splitting_Delta_E_t9"), sci_tex)
    add_key("starTailNineGapAbove", f_1a, ("part2d_t9_semi_infinite_hub_cluster_J1_plus_J2", "gap_above_cluster_in_Sz0"), lambda v: fix_tex(v, 6))
    add_key("lnThreeRef", f_1a, ("reference_theoretical_rates", "ln_3_inv_xi_AKLT"), lambda v: fix_tex(v, 6))
    add_key("twoLnThreeRef", f_1a, ("reference_theoretical_rates", "two_ln_3_ln_9_half_xi_AKLT"), lambda v: fix_tex(v, 6))

    # --- Section 3: PR-P4-2 (Spin-Drain & Strong Commutant vs ker L^dag) ---
    add_key("spinDrainChainFourFro", f_2, ("part1_universal_and_weighted_graph_spin_drain_and_Qtop", "chain_N4", "Ddag_Sz_fro_norm"), lambda v: fix_tex(v, 6))
    add_key("spinDrainDumbbellFro", f_2, ("part1_universal_and_weighted_graph_spin_drain_and_Qtop", "dumbbell_N6", "Ddag_Sz_fro_norm"), lambda v: fix_tex(v, 6))
    for g_key, g_word in [("chain_N3", "ChainThree"), ("chain_N4", "ChainFour"), ("ring_C4", "RingFour"), ("star_K13_N4", "StarFour")]:
        add_key(f"gramLam{g_word}Rzero", f_2, ("part2_strong_commutant_vs_conserved_observable_kernel", g_key, "gram_commutant_lambda2_r0"), lambda v: fix_tex(v, 4))
        add_key(f"gramLam{g_word}Rone", f_2, ("part2_strong_commutant_vs_conserved_observable_kernel", g_key, "gram_commutant_lambda2_r1"), lambda v: fix_tex(v, 4))
    add_key("chainFourSurvivingSz", f_2, ("part3_realtime_spin_drain_trajectories", "chain_N4", "r=0.0", "ferro_Sz4_trajectory", -1), lambda v: fix_tex(v, 4))

    # --- Section 4: PR-P4-7 & PR-P4-3 (Chiral Selection, Continuity, & Conjugate Defects) ---
    add_key("cFiveModOneChiCone", f_7, ("part2_and_3_C5_models", "model_I_dissipation_gradient_uniform_H", "asymptotic_fit_r20_50_100", "chi_012_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModOneKrotCone", f_7, ("part2_and_3_C5_models", "model_I_dissipation_gradient_uniform_H", "asymptotic_fit_r20_50_100", "K_rot_C5_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModOneOosErr", f_7, ("part2_and_3_C5_models", "model_I_dissipation_gradient_uniform_H", "asymptotic_fit_r20_50_100", "out_of_sample_r200", "r200_K_rot_abs_err"), sci_tex)
    add_key("cFiveModTwoChiCone", f_7, ("part2_and_3_C5_models", "model_II_hamiltonian_gradient_uniform_gamma", "asymptotic_fit_r20_50_100", "chi_012_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModTwoKrotCone", f_7, ("part2_and_3_C5_models", "model_II_hamiltonian_gradient_uniform_gamma", "asymptotic_fit_r20_50_100", "K_rot_C5_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModTwoOosErr", f_7, ("part2_and_3_C5_models", "model_II_hamiltonian_gradient_uniform_gamma", "asymptotic_fit_r20_50_100", "out_of_sample_r200", "r200_K_rot_abs_err"), sci_tex)
    add_key("cFiveModThreeChiCone", f_7, ("part2_and_3_C5_models", "model_III_joint_w_and_gamma_gradient", "asymptotic_fit_r20_50_100", "chi_012_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModThreeKrotCone", f_7, ("part2_and_3_C5_models", "model_III_joint_w_and_gamma_gradient", "asymptotic_fit_r20_50_100", "K_rot_C5_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModThreeReflKrotCone", f_7, ("part2_and_3_C5_models", "model_III_Pi_reflected_control", "asymptotic_fit_r20_50_100", "K_rot_C5_c1"), lambda v: fix_tex(v, 9, signed=True))
    add_key("cFiveModThreeOosErr", f_7, ("part2_and_3_C5_models", "model_III_joint_w_and_gamma_gradient", "asymptotic_fit_r20_50_100", "out_of_sample_r200", "r200_K_rot_abs_err"), sci_tex)

    add_key("chiSignMaxAbs", f_3, ("part1_chirality_sign_and_Z2_time_reversal", "chi_sign_max_abs_residual"), sci_tex)
    add_key("thetaLiouvFro", f_3, ("part1_chirality_sign_and_Z2_time_reversal", "Theta_Liouvillian_r_flip_keep_eta_fro_residual"), sci_tex)
    add_key("piLiouvFro", f_3, ("part1_chirality_sign_and_Z2_time_reversal", "Pi_glob_Liouvillian_eta_flip_keep_r_fro_residual"), sci_tex)
    add_key("diamProtAroneRaw", f_3, ("part3_cycle_locked_opposite_vs_aligned_chiral_defects", "d0_diamond_N4", "protocol_A_eta030_r_scan", "1.0", "Delta_M_unw_chi_raw"), lambda v: fix_tex(v, 6, signed=True))
    add_key("diamProtAroneSub", f_3, ("part3_cycle_locked_opposite_vs_aligned_chiral_defects", "d0_diamond_N4", "protocol_A_eta030_r_scan", "1.0", "Delta_M_unw_chi_minus_r0"), lambda v: fix_tex(v, 6, signed=True))
    add_key("diamProtBroneRaw", f_3, ("part3_cycle_locked_opposite_vs_aligned_chiral_defects", "d0_diamond_N4", "protocol_B_delta035_r_scan", "1.0", "Delta_M_unw_raw"), lambda v: fix_tex(v, 6, signed=True))
    add_key("diamProtBroneSub", f_3, ("part3_cycle_locked_opposite_vs_aligned_chiral_defects", "d0_diamond_N4", "protocol_B_delta035_r_scan", "1.0", "Delta_M_unw_minus_r0"), lambda v: fix_tex(v, 6, signed=True))
    add_key("prismProtAroneRaw", f_3, ("part3_cycle_locked_opposite_vs_aligned_chiral_defects", "d1_two_rail_prism_N6", "protocol_A_eta030_r_scan", "1.0", "Delta_M_unw_chi_raw"), lambda v: fix_tex(v, 6, signed=True))
    add_key("prismProtBroneRaw", f_3, ("part3_cycle_locked_opposite_vs_aligned_chiral_defects", "d1_two_rail_prism_N6", "protocol_B_delta035_r_scan", "1.0", "Delta_M_unw_raw"), lambda v: fix_tex(v, 6, signed=True))

    # --- Section 5A: PR-P4-4A (Exact Rational Bulk Screening) ---
    c_bulk = jsons[f_4a]["centered_bulk_convergence_by_separation"]
    def full_key(db_key: str, n_pref: str) -> str:
        return next(k for k in c_bulk[db_key] if k.startswith(n_pref))

    add_key("bulkDbOneNnineFloat", f_4a, ("centered_bulk_convergence_by_separation", "db=1", full_key("db=1", "N=9"), "full_ker"), lambda v: fix_tex(v, 9, signed=True))
    add_key("bulkDbTwoNnineFloat", f_4a, ("centered_bulk_convergence_by_separation", "db=2", full_key("db=2", "N=9"), "full_ker"), lambda v: fix_tex(v, 9, signed=True))
    add_key("bulkDbThreeNsevenFloat", f_4a, ("centered_bulk_convergence_by_separation", "db=3", full_key("db=3", "N=7"), "full_ker"), sci_tex)
    add_key("bulkDbThreeNeightFloat", f_4a, ("centered_bulk_convergence_by_separation", "db=3", full_key("db=3", "N=8"), "full_ker"), sci_tex)
    add_key("bulkDbThreeNnineFloat", f_4a, ("centered_bulk_convergence_by_separation", "db=3", full_key("db=3", "N=9"), "full_ker"), sci_tex)

    # --- Section 5B: PR-P4-4B (Leaf-Controlled Floor Non-Additivity) ---
    add_key("yTwoTwoOneLam", f_4b, ("part1_single_defect_Y22t_reference", "series_t1_to_7", "t=1_N=6", "lambda_0"), lambda v: fix_tex(v, 10))
    add_key("yTwoTwoTwoLamTen", f_4b, ("part1_single_defect_Y22t_reference", "Y222_lambda0"), lambda v: fix_tex(v, 10))
    add_key("yTwoTwoSevenLam", f_4b, ("part1_single_defect_Y22t_reference", "Y22_t7_lambda0"), lambda v: fix_tex(v, 10))
    add_key("yTwoTwoInfLam", f_4b, ("part1_single_defect_Y22t_reference", "Y22_inf_aitken_lambda0"), lambda v: fix_tex(v, 10))
    t7_sp = jsons[f_4b]["part1_single_defect_Y22t_reference"]["series_t1_to_7"]["t=7_N=12"]["low_multiplet_spectrum"]
    cent_t7 = 0.25 * t7_sp[0]["energy_M"] + 0.75 * t7_sp[1]["energy_M"]
    add_derived(
        "yTwoTwoSevenCentroid", f_4b,
        [("part1_single_defect_Y22t_reference", "series_t1_to_7", "t=7_N=12", "low_multiplet_spectrum", 0, "energy_M"),
         ("part1_single_defect_Y22t_reference", "series_t1_to_7", "t=7_N=12", "low_multiplet_spectrum", 1, "energy_M")],
        "0.25*E(J=0) + 0.75*E(J=1)",
        cent_t7, fix_tex(cent_t7, 10)
    )

    db2 = jsons[f_4b]["part2_dumbbell_Lleaf2_d1_to_5"]
    for d_i, word in [(1, "One"), (2, "Two"), (3, "Three"), (4, "Four"), (5, "Five")]:
        rk = f"d={d_i}_N={9 + d_i}"
        add_key(f"dbLtwoD{word}Lam", f_4b, ("part2_dumbbell_Lleaf2_d1_to_5", rk, "lambda_0"), lambda v: fix_tex(v, 10))
        add_key(f"dbLtwoD{word}DlamInf", f_4b, ("part2_dumbbell_Lleaf2_d1_to_5", rk, "Delta_lambda0_vs_2Y22inf"), lambda v: fix_tex(v, 10, signed=True))
        add_key(f"dbLtwoD{word}DlamSeven", f_4b, ("part2_dumbbell_Lleaf2_d1_to_5", rk, "Delta_lambda0_vs_2Y22_t7"), lambda v: fix_tex(v, 10, signed=True))
        add_key(f"dbLtwoD{word}DlamYtwo", f_4b, ("part2_dumbbell_Lleaf2_d1_to_5", rk, "Delta_lambda0_vs_2Y222"), lambda v: fix_tex(v, 10, signed=True))
        add_key(f"dbLoneD{word}DlamInf", f_4b, ("part3_exploratory_Lleaf1_comparison", "by_d", f"d={d_i}_N={5 + d_i}", "Delta_lambda0_vs_2star_tail_inf"), lambda v: fix_tex(v, 10, signed=True))

    two_step_rate = -0.5 * math.log(
        abs(db2["d=5_N=14"]["Delta_lambda0_vs_2Y22inf"]) / abs(db2["d=3_N=12"]["Delta_lambda0_vs_2Y22inf"])
    )
    add_derived(
        "dbLtwoSameParityRate", f_4b,
        [("part2_dumbbell_Lleaf2_d1_to_5", "d=5_N=14", "Delta_lambda0_vs_2Y22inf"),
         ("part2_dumbbell_Lleaf2_d1_to_5", "d=3_N=12", "Delta_lambda0_vs_2Y22inf")],
        "-0.5 * ln(|Delta_lambda0_inf(d=5)| / |Delta_lambda0_inf(d=3)|)",
        two_step_rate, fix_tex(two_step_rate, 4)
    )

    # --- Section 5C: PR-P4-5 (Continuous-GKSL Two-Defect NESS) ---
    add_key("pFiveMaxFro", f_5, ("max_stationarity_fro_all_solves",), sci_tex)
    add_key("pFiveMaxFirstLawErr", f_5, ("max_first_law_abs_err_all_solves",), sci_tex)
    db_n = jsons[f_5]["two_defect_dumbbell_ness_by_d_and_r"]
    for d_i, n_i, word in [(1, 6, "One"), (2, 7, "Two"), (3, 8, "Three")]:
        for rk, rword in [("r=0.0", "Rzero"), ("r=0.25", "Rquarter"), ("r=1.0", "Rone"), ("r=10.0", "Rten")]:
            dk = f"d={d_i}_N={n_i}"
            mid_idx = len(db_n[dk][rk]["bridge_bonds"]) // 2
            add_key(f"nessDb{word}{rword}Mbar", f_5, ("two_defect_dumbbell_ness_by_d_and_r", dk, rk, "M_bar_G"), lambda v: fix_tex(v, 8))
            add_key(f"nessDb{word}{rword}DconnFour", f_5, ("two_defect_dumbbell_ness_by_d_and_r", dk, rk, "Delta_M_conn_t4_primary"), lambda v: fix_tex(v, 8, signed=True))
            add_key(f"nessDb{word}{rword}DconnThree", f_5, ("two_defect_dumbbell_ness_by_d_and_r", dk, rk, "Delta_M_conn_t3_check"), lambda v: fix_tex(v, 8, signed=True))
            add_key(f"nessDb{word}{rword}Dring", f_5, ("two_defect_dumbbell_ness_by_d_and_r", dk, rk, "Delta_M_ring_C6_bulk_control"), lambda v: fix_tex(v, 8, signed=True))
            add_key(f"nessDb{word}{rword}SigMid", f_5, ("two_defect_dumbbell_ness_by_d_and_r", dk, rk, "bridge_bonds", mid_idx, "Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))

    m_d1_0 = db_n["d=1_N=6"]["r=0.0"]["M_bar_G"]
    m_d2_0 = db_n["d=2_N=7"]["r=0.0"]["M_bar_G"]
    m_d3_0 = db_n["d=3_N=8"]["r=0.0"]["M_bar_G"]
    inc_ratio_r0 = (m_d2_0 - m_d1_0) / (m_d3_0 - m_d2_0)
    add_derived(
        "nessRzeroDbIncRatio", f_5,
        [("two_defect_dumbbell_ness_by_d_and_r", "d=1_N=6", "r=0.0", "M_bar_G"),
         ("two_defect_dumbbell_ness_by_d_and_r", "d=2_N=7", "r=0.0", "M_bar_G"),
         ("two_defect_dumbbell_ness_by_d_and_r", "d=3_N=8", "r=0.0", "M_bar_G")],
        "(M_db(2,0) - M_db(1,0)) / (M_db(3,0) - M_db(2,0))",
        inc_ratio_r0, fix_tex(inc_ratio_r0, 5)
    )

    ch_ref = jsons[f_5]["reference_ness_burdens"]["chains_by_bonds"]
    for nb, word in [("3", "Three"), ("4", "Four"), ("5", "Five"), ("6", "Six"), ("7", "Seven")]:
        add_key(f"chainBonds{word}Rone", f_5, ("reference_ness_burdens", "chains_by_bonds", nb, "r=1.0"), lambda v: fix_tex(v, 6))
    parity_dip_n7 = ch_ref["6"]["r=1.0"] - 0.5 * (ch_ref["5"]["r=1.0"] + ch_ref["7"]["r=1.0"])
    add_derived(
        "chainSevenParityDipRone", f_5,
        [("reference_ness_burdens", "chains_by_bonds", "5", "r=1.0"),
         ("reference_ness_burdens", "chains_by_bonds", "6", "r=1.0"),
         ("reference_ness_burdens", "chains_by_bonds", "7", "r=1.0")],
        "M_chain(6 bonds, r=1) - 0.5*(M_chain(5 bonds, r=1) + M_chain(7 bonds, r=1))",
        parity_dip_n7, fix_tex(parity_dip_n7, 6, signed=True)
    )

    # --- Section 5D: PR-P4-8 (Dispersion, Opacity, & U1-Clock Controls) ---
    add_key("starFourMbarZero", f_8, ("part1a_resistance_energy_r_scans", "star_N4_z3", "0.0", "M_bar"), lambda v: fix_tex(v, 6))
    add_key("starFourMbarOne", f_8, ("part1a_resistance_energy_r_scans", "star_N4_z3", "1.0", "M_bar"), lambda v: fix_tex(v, 6))
    add_key("tjuncActiveZtwo", f_8c, ("part2_N6_gamma0_unitary_T_junction_controls", "active_cov3_gamma1_r1_NESS_reference", "z2_norm_state_trans"), lambda v: fix_tex(v, 6))
    add_key("tjuncActiveZthree", f_8c, ("part2_N6_gamma0_unitary_T_junction_controls", "active_cov3_gamma1_r1_NESS_reference", "z3_norm_state_trans"), lambda v: fix_tex(v, 6))
    add_key("tjuncActivePct", f_8c, ("part2_N6_gamma0_unitary_T_junction_controls", "active_cov3_gamma1_r1_NESS_reference", "z3_vs_z2_pct_change"), lambda v: fix_tex(v, 2, signed=True))
    add_key("tjuncPrepPct", f_8c, ("part2_N6_gamma0_unitary_T_junction_controls", "unitary_gamma0_r1_from_same_r1_NESS_backgrounds_firstpass_t3", "z3_vs_z2_state_pct_change"), lambda v: fix_tex(v, 2, signed=True))
    add_key("tjuncGroundPct", f_8c, ("part2_N6_gamma0_unitary_T_junction_controls", "unitary_gamma0_r1_from_pure_H_XXX_ground_states_firstpass_t3", "z3_vs_z2_state_pct_change"), lambda v: fix_tex(v, 2, signed=True))
    add_key("tjuncTauBg", f_8, ("part2_propagation_and_attenuation", "N6_center_vertex_z2_vs_z3_junction_r1_NESS", "z3_center_junction_v2_r=1.0_NESS", "tau_mid_BG_at_state_peak"), lambda v: fix_tex(v, 6))
    add_key("tjuncTauExc", f_8, ("part2_propagation_and_attenuation", "N6_center_vertex_z2_vs_z3_junction_r1_NESS", "z3_center_junction_v2_r=1.0_NESS", "tau_mid_EXC_at_state_peak"), lambda v: fix_tex(v, 6))
    add_key("tjuncDeltaTau", f_8, ("part2_propagation_and_attenuation", "N6_center_vertex_z2_vs_z3_junction_r1_NESS", "z3_center_junction_v2_r=1.0_NESS", "excess_Delta_tau_mid"), lambda v: fix_tex(v, 6, signed=True))

    # --- Section 6A: PR-P4-6A (U5-discrete 3D Cluster Burden Halos) ---
    add_key("triSevenStaticLam", f_6a, ("part0_sealed_trihedral_7site_anchor", "static_lambda_0"), lambda v: fix_tex(v, 10))
    add_key("triSevenNessRzero", f_6a, ("part0_sealed_trihedral_7site_anchor", "NESS_r0", "M_bar_G"), lambda v: fix_tex(v, 9))
    add_key("triSevenNessRone", f_6a, ("part0_sealed_trihedral_7site_anchor", "NESS_r1", "M_bar_G"), lambda v: fix_tex(v, 9))
    add_key("triSevenScrossRone", f_6a, ("part0_sealed_trihedral_7site_anchor", "NESS_r1", "S_cross_direct_anchor"), lambda v: fix_tex(v, 9))
    add_key("triSevenEtotRone", f_6a, ("part0_sealed_trihedral_7site_anchor", "NESS_r1", "E_tot"), lambda v: fix_tex(v, 9))

    add_key("kFourBareNess", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "bare_K4_N4", "NESS_r0_M_bar"), lambda v: fix_tex(v, 9))
    iso1 = jsons[f_6a]["part1_tetrahedral_K4_3d_cluster_family"]["isotropic_1shell_K4_plus_4spokes_N8"]
    add_key("kFourIsoOneStaticLam", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "lambda_0_total"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoOneStaticCore", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "M_core_6edges"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoOneStaticHalo", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "M_halo_4spokes"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoOneStaticSpoke", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "per_spoke_m_b"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoOneStaticSpokeSix", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "per_spoke_m_b"), lambda v: fix_tex(v, 6))
    add_key("kFourIsoOneStaticSpokeSigned", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "per_spoke_m_b"), lambda v: fix_tex(v, 6, signed=True))
    for rk, rword in [("r=0.0", "Rzero"), ("r=0.25", "Rquarter"), ("r=1.0", "Rone"), ("r=5.0", "Rfive")]:
        add_key(f"kFourIsoOne{rword}Tot", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", rk, "M_total_NESS"), lambda v: fix_tex(v, 8))
        add_key(f"kFourIsoOne{rword}Core", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", rk, "M_core_6edges"), lambda v: fix_tex(v, 8))
        add_key(f"kFourIsoOne{rword}Halo", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", rk, "M_halo_4spokes"), lambda v: fix_tex(v, 8))
        add_key(f"kFourIsoOne{rword}Spoke", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", rk, "per_spoke_m_halo"), lambda v: fix_tex(v, 6))
        add_key(f"kFourIsoOne{rword}ExTip", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", rk, "excess_m_halo_vs_chain6_tip"), lambda v: fix_tex(v, 6, signed=True))
        add_key(f"kFourIsoOne{rword}Sig", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", rk, "per_spoke_Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))

    j_r0 = iso1["NESS_by_r"]["r=0.0"]["M_halo_4spokes"] / iso1["static"]["M_halo_4spokes"]
    j_r1 = iso1["NESS_by_r"]["r=1.0"]["M_halo_4spokes"] / iso1["static"]["M_halo_4spokes"]
    add_derived(
        "kFourHaloJumpRzero", f_6a,
        [("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", "r=0.0", "M_halo_4spokes"),
         ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "M_halo_4spokes")],
        "M_halo_4spokes(NESS r=0) / M_halo_4spokes(static)",
        j_r0, fix_tex(j_r0, 2)
    )
    add_derived(
        "kFourHaloJumpRone", f_6a,
        [("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "NESS_by_r", "r=1.0", "M_halo_4spokes"),
         ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_1shell_K4_plus_4spokes_N8", "static", "M_halo_4spokes")],
        "M_halo_4spokes(NESS r=1) / M_halo_4spokes(static)",
        j_r1, fix_tex(j_r1, 2)
    )

    add_key("kFourIsoTwoStaticLam", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_2shell_K4_plus_4spokesL2_N12_static", "lambda_0_total"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoTwoStaticHalo", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_2shell_K4_plus_4spokesL2_N12_static", "M_halo_total_8edges"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoTwoShOne", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_2shell_K4_plus_4spokesL2_N12_static", "shell1_per_spoke_m_b"), lambda v: fix_tex(v, 9))
    add_key("kFourIsoTwoShTwo", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "isotropic_2shell_K4_plus_4spokesL2_N12_static", "shell2_per_spoke_m_b"), lambda v: fix_tex(v, 9))

    add_key("kFourTailFourRoneCore", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "radial_tail_K4_NESS_r1_t1_to_4", "t=4_N=8", "M_core_6edges"), lambda v: fix_tex(v, 6))
    add_key("kFourTailFourRoneHalo", f_6a, ("part1_tetrahedral_K4_3d_cluster_family", "radial_tail_K4_NESS_r1_t1_to_4", "t=4_N=8", "M_halo_tail"), lambda v: fix_tex(v, 6))
    for k_i, kword in [(1, "One"), (2, "Two"), (3, "Three"), (4, "Four")]:
        p_base = ("part1_tetrahedral_K4_3d_cluster_family", "radial_tail_K4_NESS_r1_t1_to_4", "t=4_N=8", "tail_profile_vs_matched_chain_r1", k_i - 1)
        add_key(f"kFourTailFourK{kword}Raw", f_6a, p_base + ("m_b_halo",), lambda v: fix_tex(v, 6))
        add_key(f"kFourTailFourK{kword}Chain", f_6a, p_base + ("m_b_matched_chain",), lambda v: fix_tex(v, 6))
        add_key(f"kFourTailFourK{kword}Ex", f_6a, p_base + ("Delta_m_halo_vs_matched_chain",), lambda v: fix_tex(v, 6, signed=True))
        add_key(f"kFourTailFourK{kword}Dsig", f_6a, p_base + ("Delta_Sigma_agr_vs_matched_chain",), lambda v: fix_tex(v, 6, signed=True))

    t7f = jsons[f_6a]["part2_trihedral_TRI7_3d_cluster_family"]
    add_key("triThreeSpOneLam", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L1_N10_static", "lambda_0_total"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpOneCore", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L1_N10_static", "M_core_9edges"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpOneHalo", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L1_N10_static", "M_halo_3spokes"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpOneSpoke", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L1_N10_static", "per_spoke_m_b"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpOneSpokeSix", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L1_N10_static", "per_spoke_m_b"), lambda v: fix_tex(v, 6))
    add_key("triThreeSpOneSpokeSigned", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L1_N10_static", "per_spoke_m_b"), lambda v: fix_tex(v, 6, signed=True))
    add_key("triThreeSpTwoLam", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L2_N13_static", "lambda_0_total"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpTwoHalo", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L2_N13_static", "M_halo_6edges"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpTwoShOne", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L2_N13_static", "shell1_per_spoke_m_b"), lambda v: fix_tex(v, 9))
    add_key("triThreeSpTwoShTwo", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "symmetric_3spokes_L2_N13_static", "shell2_per_spoke_m_b"), lambda v: fix_tex(v, 9))

    add_key("triOneSpStaticLam", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "lambda_0"), lambda v: fix_tex(v, 9))
    add_key("triOneSpStaticCore", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "M_core_9edges"), lambda v: fix_tex(v, 9))
    add_key("triOneSpStaticHaloNine", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "M_halo_tail"), lambda v: fix_tex(v, 9))
    add_key("triOneSpStaticSpoke", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "M_halo_tail"), lambda v: fix_tex(v, 6))
    add_key("triOneSpStaticSpokeSigned", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "M_halo_tail"), lambda v: fix_tex(v, 6, signed=True))
    add_key("triOneSpStaticSig", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "tail_profile", 0, "Delta_Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))

    add_key("triOneSpRzeroTot", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "M_total_NESS"), lambda v: fix_tex(v, 9))
    add_key("triOneSpRzeroCore", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "M_core_9edges"), lambda v: fix_tex(v, 9))
    add_key("triOneSpRzeroHaloNine", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "M_halo_spoke_4_7"), lambda v: fix_tex(v, 9))
    add_key("triOneSpRzeroSpoke", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "M_halo_spoke_4_7"), lambda v: fix_tex(v, 6))
    add_key("triOneSpRzeroSig", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "halo_spoke_Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))
    add_key("triOneSpRzeroExTip", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "excess_m_halo_vs_chain6_tip"), lambda v: fix_tex(v, 6, signed=True))

    add_key("triOneSpRoneTot", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "M_total_NESS"), lambda v: fix_tex(v, 9))
    add_key("triOneSpRoneCore", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "M_core_9edges"), lambda v: fix_tex(v, 9))
    add_key("triOneSpRoneHaloNine", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "M_halo_spoke_4_7"), lambda v: fix_tex(v, 9))
    add_key("triOneSpRoneSpoke", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "M_halo_spoke_4_7"), lambda v: fix_tex(v, 6))
    add_key("triOneSpRoneSig", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "halo_spoke_Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))
    add_key("triOneSpRoneExTip", f_6a, ("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "excess_m_halo_vs_chain6_tip"), lambda v: fix_tex(v, 6, signed=True))

    tj_r0 = t7f["TRI7_plus_1spoke_N8_NESS"]["r=0.0"]["M_halo_spoke_4_7"] / t7f["radial_tail_TRI7_static_t1_to_6"]["t=1_N=8"]["M_halo_tail"]
    tj_r1 = t7f["TRI7_plus_1spoke_N8_NESS"]["r=1.0"]["M_halo_spoke_4_7"] / t7f["radial_tail_TRI7_static_t1_to_6"]["t=1_N=8"]["M_halo_tail"]
    add_derived(
        "triOneSpJumpRzero", f_6a,
        [("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=0.0", "M_halo_spoke_4_7"),
         ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "M_halo_tail")],
        "M_halo_spoke(NESS r=0) / M_halo_tail(static t=1)",
        tj_r0, fix_tex(tj_r0, 2)
    )
    add_derived(
        "triOneSpJumpRone", f_6a,
        [("part2_trihedral_TRI7_3d_cluster_family", "TRI7_plus_1spoke_N8_NESS", "r=1.0", "M_halo_spoke_4_7"),
         ("part2_trihedral_TRI7_3d_cluster_family", "radial_tail_TRI7_static_t1_to_6", "t=1_N=8", "M_halo_tail")],
        "M_halo_spoke(NESS r=1) / M_halo_tail(static t=1)",
        tj_r1, fix_tex(tj_r1, 2)
    )

    # --- Section 6A-err: r10.7 Static Spoke Sigma_b^agr Erratum Certificate ---
    f_6a_err = "r10_6/pr_p4_6a_static_spoke_sigma_erratum.json"
    add_key("kFourIsoOneStaticSigErr", f_6a_err, ("K4_plus_4spokes_L1_N8_static_J0", "per_spoke_Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))
    add_key("triThreeSpOneStaticSigErr", f_6a_err, ("TRI7_plus_3spokes_L1_N10_static_J2", "per_spoke_Sigma_agr"), lambda v: fix_tex(v, 6, signed=True))

    # --- Section 6B: PR-P4-6B (Mixed-Complex Holonomy Jacobi Residuals) ---
    add_key("holWedgeJacobiFro", f_6b, ("part3_three_face_C3_C4_C4_complexes", "wedge_5vertex_C3_C4_C4", "jacobi_holonomy_fro_residual"), sci_tex)
    add_key("holPrismJacobiFro", f_6b, ("part3_three_face_C3_C4_C4_complexes", "prism_cap_6vertex_C3_C4_C4", "jacobi_holonomy_fro_residual"), sci_tex)

    # Verify all 15 JSON files are actively referenced by at least one macro
    used_jsons = {v["json"] for v in provenance.values()}
    assert used_jsons == set(EXPECTED_JSON_FILES), f"Unused JSONs: {set(EXPECTED_JSON_FILES) - used_jsons}"

    return macros, provenance


def main() -> None:
    macros, provenance = build_macros()
    lines = [
        "% AUTO-GENERATED by paper4/generate_numbers.py from 15 JSON certificates in philip7378/artifacts-",
        "% DO NOT EDIT BY HAND -- re-run python3 paper4/generate_numbers.py",
        "",
    ]
    for k, v in macros:
        p_info = provenance[k]
        src_tag = p_info["json"] + (" :: " + ".".join(map(str, p_info["path"])) if p_info["kind"] == "direct_key" else " :: " + p_info["formula"])
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}} % {src_tag}")
    lines.append("")

    out_path = HERE / "numbers.tex"
    out_path.write_text("\n".join(lines))
    print(f"Wrote {len(macros)} provenance-verified macros across {len(EXPECTED_JSON_FILES)} JSON certificates to {out_path}")


if __name__ == "__main__":
    main()
