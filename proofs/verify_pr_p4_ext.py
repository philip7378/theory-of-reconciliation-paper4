#!/usr/bin/env python3
"""verify_pr_p4_ext.py — Standalone offline verification of Pre-Registration PR-P4-EXT
(Blocks P4-D1, P4-D2, P4-D3):
  1. SHA-256 verification of PreRegistration_PR_P4_EXT.md & all 3 certified JSON archives.
  2. Live P4-D1 check: single-bond H_eff(D_b)=0, 4-term BCH identity (673/5184, 275/46656,
     125/46656), norm^2=8095145/272097792, chi_012 overlap -0.862715, K_3 cancellation,
     indefinite Hall-Cresser-Li-Andersson traceless-Choi Kossakowski [-0.708138,+0.708138],
     and finite-tau=0.5 principal-branch logm check.
  3. Live P4-D2 check: 2-state analytic Fano validation (2.22e-16), basis-independent
     No-Go XIV Theta-covariance & chi-oddness, live K_4 pure H=0 (221/127, F=1.048924, chi=0)
     vs K_4 / Lam_loc positive control (M=1.877536, J=0.193240, F=1.012282, max|chi|=0.183312),
     live star_z3_N4 sync (M=0.428611, F=1.75240) + full 6-graph JSON gate audit
     (star_N4+tail(2) F=2.812750, TRI_7 M=1.981432, max Q_slow = 0.268722 < 1).
  4. Live P4-D3 check: live Silent-Vacuum Lemma on P_3..P_4 (<= 2e-15), live star_N4+tail(1)
     linear H_sand_native / H_sand_XXX (Q_slow=1.6794 > 1) / core_H_curr (F=0.9355), plus
     full P4-D3a (N=5..7) & 16/16 converged P4-D3b JSON audit.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm, logm

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "proofs" / "full_runs"))

import pr_p4_ext_common as p4c

EXPECTED_SHA256 = {
    "PreRegistration_PR_P4_EXT.md": "bf1a1f34525640ddfbe4a80ba2f588ceb362cede876f687fcd21c37f042be735",
    "data/pr_p4_ext_d1_results.json": "6e6047b8beb3251327bd602a219debe97772213e8ed21e6fed885caeecda4fe0",
    "data/pr_p4_ext_d2_results.json": "810d2aa3de85742a5416b6cfd8b4055ba31cb217d7785993e3f9e55fba9eea65",
    "data/pr_p4_ext_d3_results.json": "7e8925989e6c11cf107989f09e3bb2a9e6edc95c6175222b9cd61b1d3eab6430",
}


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_sha256_manifest() -> tuple[dict, dict, dict]:
    for rel, exp in EXPECTED_SHA256.items():
        p = REPO / rel
        assert p.is_file(), f"Missing file: {rel}"
        got = sha256_file(p)
        assert got == exp, f"SHA-256 mismatch on {rel}: {got} != {exp}"
    d1 = json.loads((REPO / "data/pr_p4_ext_d1_results.json").read_text())
    d2 = json.loads((REPO / "data/pr_p4_ext_d2_results.json").read_text())
    d3 = json.loads((REPO / "data/pr_p4_ext_d3_results.json").read_text())
    assert d1["gate_D1_pass"] is True
    assert d2["gate_D2_pass"] is True
    assert d3["gate_D3_pass"] is True
    assert d1["prereg_sha256"] == EXPECTED_SHA256["PreRegistration_PR_P4_EXT.md"]
    assert d2["prereg_sha256"] == EXPECTED_SHA256["PreRegistration_PR_P4_EXT.md"]
    assert d3["prereg_sha256"] == EXPECTED_SHA256["PreRegistration_PR_P4_EXT.md"]
    print("[PASS] SHA-256 Lock & Certified PR-P4-EXT JSON Manifest (4/4 exact, GATE D1/D2/D3 PASS)")
    return d1, d2, d3


def verify_p4_d1_live(d1: dict) -> None:
    """Live numerical verification of Block P4-D1 BCH, K_3 cancellation, Kossakowski, & tau=0.5."""
    _SdS, P0, P1, P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()
    I3 = np.eye(3, dtype=np.complex128)
    d = 27
    Id = np.eye(d, dtype=np.complex128)

    P0_1, P0_2 = np.kron(P1, I3), np.kron(P2, I3)
    P1_1, P1_2 = np.kron(I3, P1), np.kron(I3, P2)
    L0s = [np.kron(L, I3) for L in Ls]
    L1s = [np.kron(I3, L) for L in Ls]

    def build_super(Pb, Llist):
        D = -0.5 * (np.kron(Pb, Id) + np.kron(Id, Pb.T))
        for L in Llist:
            D += np.kron(L, L.conj())
        return D

    D0 = build_super(P0_2, L0s)
    D1 = build_super(P1_2, L1s)
    C10 = 0.5 * (D1 @ D0 - D0 @ D1)

    def extract_H_eff(Lsup: np.ndarray) -> np.ndarray:
        Q = np.zeros((d, d), dtype=np.complex128)
        for i in range(d):
            for j in range(d):
                v = np.zeros(d * d, dtype=np.complex128)
                v[i * d + j] = 1.0
                Lij = (Lsup @ v).reshape(d, d)
                Q[:, i] += Lij[:, j]
        Q /= d
        return 0.5j * (Q - Q.conj().T)

    assert np.linalg.norm(extract_H_eff(D0), "fro") < 1e-14
    assert np.linalg.norm(extract_H_eff(D1), "fro") < 1e-14

    H_bch = extract_H_eff(C10)
    H_exact = (
        (673.0 / 5184.0) * 1j * (P1_2 @ P0_2 - P0_2 @ P1_2)
        + (275.0 / 46656.0) * 1j * ((P1_1 @ P0_2 - P0_2 @ P1_1) + (P1_2 @ P0_1 - P0_1 @ P1_2))
        + (125.0 / 46656.0) * 1j * (P1_1 @ P0_1 - P0_1 @ P1_1)
    )
    bch_err = float(np.linalg.norm(H_bch - H_exact, "fro"))
    assert bch_err < 1e-14, f"BCH 4-term mismatch: {bch_err}"

    norm2 = float(np.linalg.norm(H_bch, "fro") ** 2)
    assert abs(norm2 - 8095145.0 / 272097792.0) < 1e-14
    chi = p4c.chi3_local()
    ov = float(np.trace(chi @ H_bch).real / (np.linalg.norm(chi, "fro") * np.linalg.norm(H_bch, "fro")))
    assert abs(ov - (-np.sqrt(28920125.0 / 38856696.0))) < 1e-14

    # Exact K_3 cancellation of full commutator [D_1, D_0]
    ev, ec = np.linalg.eigh(P0_2 + P1_2)
    V_K3 = ec[:, ev < 1e-10]
    assert V_K3.shape == (27, 4)
    for a in range(4):
        for b in range(4):
            Xab = np.outer(V_K3[:, a], V_K3[:, b].conj()).reshape(-1)
            assert np.linalg.norm(C10 @ Xab) < 1e-14

    # Traceless-Choi Kossakowski projection P_perp J(C10) P_perp
    J_mat = C10.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)
    omega = np.eye(d, dtype=np.complex128).reshape(-1) / np.sqrt(d)
    P_perp = np.eye(d * d, dtype=np.complex128) - np.outer(omega, omega.conj())
    K_tr = P_perp @ J_mat @ P_perp
    K_tr = 0.5 * (K_tr + K_tr.conj().T)
    keigs = np.linalg.eigvalsh(K_tr)
    assert abs(keigs[0] - d1["kossakowski_and_finite_tau"]["C10_kossakowski_min"]) < 1e-12
    assert abs(keigs[-1] - d1["kossakowski_and_finite_tau"]["C10_kossakowski_max"]) < 1e-12

    # Finite-tau = 0.5 principal branch check
    Phi = expm(0.5 * D1) @ expm(0.5 * D0)
    mu = np.linalg.eigvals(Phi)
    assert np.all(mu.real > 0.3) and np.max(np.abs(np.angle(mu))) < 1e-12
    L_eff = logm(Phi) / 0.5
    H_tau = extract_H_eff(L_eff)
    row_05 = next(r for r in d1["kossakowski_and_finite_tau"]["finite_tau_audit"] if abs(r["tau"] - 0.5) < 1e-9)
    assert abs(np.linalg.norm(H_tau, "fro") - row_05["H_eff_norm_F"]) < 1e-11
    print(
        f"[PASS] Live P4-D1 BCH (fro={bch_err:.2e}, ov={ov:+.6f}, K3=0, "
        f"Koss=[{keigs[0]:+.6f},{keigs[-1]:+.6f}], tau=0.5 clean)"
    )


def eval_chi_comm(sys_data: dict, rho_d: dict, triple: tuple[int, int, int]) -> float:
    chi_sp = p4c.embed_k_site_sparse(p4c.chi3_local(), triple, sys_data["N"])
    cb = p4c.project_su2_op_blocks(sys_data, chi_sp)
    val = sum((2 * J + 1) * np.trace(cb[J] @ rho_d[J]) for J in sys_data["Js"])
    return float(np.real(val))


def verify_p4_d2_live(d2: dict) -> None:
    """Live numerical verification of 2-state Fano, No-Go XIV, K_4 controls, star_z3_N4, & 6-graph JSON."""
    fv = p4c.validate_two_state_fano()
    assert fv["err_vs_analytic"] < 1e-14
    assert abs(fv["F_resolvent"] - d2["two_state_fano_validation"]["F_resolvent"]) < 1e-14

    # Basis-independent No-Go XIV check on P_3 (d=27): Theta(A) = U_T A^* U_T^dag
    U_T = p4c.build_theta_unitary(3).toarray()
    chi = p4c.chi3_local()
    chi_odd_err = float(np.linalg.norm(U_T @ chi.conj() @ U_T.conj().T + chi, "fro"))
    assert chi_odd_err < 1e-14

    _SdS, _P0, _P1, P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()
    I3 = np.eye(3, dtype=np.complex128)
    P0_2 = np.kron(P2, I3)
    L0s = [np.kron(L, I3) for L in Ls]
    rng = np.random.default_rng(42)
    X = rng.standard_normal((27, 27)) + 1j * rng.standard_normal((27, 27))
    X = 0.5 * (X + X.conj().T)

    def apply_D0(M):
        out = -0.5 * (P0_2 @ M + M @ P0_2)
        for L in L0s:
            out += L @ M @ L.conj().T
        return out

    def Theta(M):
        return U_T @ M.conj() @ U_T.conj().T

    th_cov_err = float(np.linalg.norm(apply_D0(Theta(X)) - Theta(apply_D0(X)), "fro"))
    assert th_cov_err < 1e-13

    # Live K_4 pure H=0 vs K_4 / Lam_loc positive control
    k4_edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    sys_k4 = p4c.build_graph_su2_system(4, k4_edges)
    res0 = p4c.solve_comm_ness(sys_k4, H_blocks=None, r=0.0)
    F0 = p4c.compute_comm_fano(sys_k4, None, 0.0, res0)
    assert res0["unreduced_res"] < 1e-13
    assert abs(res0["M_bar"] - 221.0 / 127.0) < 1e-13
    assert abs(F0 - 1.0489240242573) < 1e-10
    chi_k4_0 = max(abs(eval_chi_comm(sys_k4, res0["rho_d"], tr)) for tr in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)])
    assert chi_k4_0 < 1e-14

    H_lam = p4c.build_drive_blocks(sys_k4, "global_Lam_loc")
    resl = p4c.solve_comm_ness(sys_k4, H_blocks=H_lam, r=1.0)
    Fl = p4c.compute_comm_fano(sys_k4, H_lam, 1.0, resl)
    chi_k4_l = max(abs(eval_chi_comm(sys_k4, resl["rho_d"], tr)) for tr in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)])
    assert resl["unreduced_res"] < 1e-13
    assert abs(resl["M_bar"] - 1.877536221572) < 1e-10
    assert abs(resl["J_tot"] - 0.193239920264) < 1e-10
    assert abs(Fl - 1.012281884293) < 1e-9
    assert abs(chi_k4_l - 0.183311978191) < 1e-10

    # Live star_z3_N4 sync
    st_edges = [(0, 1), (0, 2), (0, 3)]
    sys_st = p4c.build_graph_su2_system(4, st_edges)
    ress = p4c.solve_comm_ness(sys_st, H_blocks=None, r=0.0)
    Fs = p4c.compute_comm_fano(sys_st, None, 0.0, ress)
    assert abs(ress["M_bar"] - 0.428610996920) < 1e-11 and abs(Fs - 1.752403355969) < 1e-10

    # Audit full 6-graph JSON results
    assert abs(d2["graphs"]["star_N4_tail2"]["synchronous_H0"]["dynamical_Fano"] - 2.8127503041040205) < 1e-12
    assert abs(d2["graphs"]["TRI_7"]["synchronous_H0"]["M_bar"] - 1.981432311054588) < 1e-12
    assert d2["overdamping_adjudication"]["max_Q_slow_across_all_6_graphs_and_schedules"] < 0.27
    print(
        f"[PASS] Live P4-D2 (2-state Fano err={fv['err_vs_analytic']:.2e}, No-Go XIV cov={th_cov_err:.2e}, "
        f"K4=221/127 F={F0:.6f}, K4/Lam_loc max|chi|={chi_k4_l:.6f} F={Fl:.6f}, "
        f"max Q_slow={d2['overdamping_adjudication']['max_Q_slow_across_all_6_graphs_and_schedules']:.6f}<1)"
    )


def verify_p4_d3_live(d3: dict) -> None:
    """Live Silent-Vacuum Lemma (P_3..P_4), live star_N4+tail(1) linear protocols, & full D3 JSON audit."""
    SdotS, _P0, P1, P2, *_ = p4c.two_site_cov3()
    max_sv = 0.0
    for N in (3, 4):
        edges = [(i, i + 1) for i in range(N - 1)]
        P2s = [p4c.embed_k_site_sparse(P2, e, N).toarray() for e in edges]
        P1s = [p4c.embed_k_site_sparse(P1, e, N).toarray() for e in edges]
        hs = [p4c.embed_k_site_sparse(SdotS, e, N).toarray() for e in edges]
        M_G = sum(P2s)
        ev, ec = np.linalg.eigh(M_G)
        V_K = ec[:, ev < 1e-10]
        assert V_K.shape[1] == 4
        P_K = V_K @ V_K.conj().T
        for H_list in (P1s, hs):
            H_sand = np.zeros_like(M_G)
            for i, e1 in enumerate(edges):
                for j, e2 in enumerate(edges):
                    if i != j and len(set(e1) & set(e2)) > 0:
                        H_sand += P2s[i] @ H_list[j] @ P2s[i]
            nrm = float(np.linalg.norm(H_sand @ P_K, "fro"))
            max_sv = max(max_sv, nrm)
            assert nrm < 1e-13, f"Silent-Vacuum failed on N={N}: {nrm}"

    # Live N=5 star_N4+tail(1) linear checks (H_sand_native, H_sand_XXX, core_H_curr)
    edges5 = [(0, 1), (0, 2), (0, 3), (3, 4)]
    sys5 = p4c.build_graph_su2_system(5, edges5)
    ref_p = d3["P4_D3a_linear_gksl"]["star_N4_tail1"]["protocols"]
    for pname in ("H_sand_native", "H_sand_XXX", "core_H_curr"):
        Hb = p4c.build_drive_blocks(sys5, pname, core_edge_indices=[0, 1, 2])
        res = p4c.solve_comm_ness(sys5, H_blocks=Hb, r=1.0)
        assert res["unreduced_res"] < 1e-13 and res["budget_err"] < 1e-13
        assert abs(res["M_bar"] - ref_p[pname]["M_bar"]) < 1e-11
        assert abs(res["J_tot"] - ref_p[pname]["J_tot"]) < 1e-11

    # Audit full D3a (star_N4+tail(1..3) + TRI_7) and 16/16 converged D3b JSON entries
    for gname in ("star_N4_tail1", "star_N4_tail2", "star_N4_tail3", "TRI_7"):
        prots = d3["P4_D3a_linear_gksl"][gname]["protocols"]
        assert len(prots) == 6
        for pk, pv in prots.items():
            assert pv["unreduced_res"] < 1e-13, f"High res in {gname}/{pk}"
            assert pv["budget_err"] < 1e-13, f"High budget err in {gname}/{pk}"
    assert ref_p["H_sand_XXX"]["spectrum_603"]["Q_slow"] > 1.67
    assert ref_p["core_H_curr"]["dynamical_Fano"] < 0.94

    n_d3b = 0
    for gname, models in d3["P4_D3b_nonlinear_fenced"].items():
        for mname, rows in models.items():
            for r in rows:
                assert r["converged"] is True
                assert r["self_consistency_err"] < 1e-12
                assert r["unreduced_res"] < 1e-13
                assert r["budget_err"] < 1e-13
                n_d3b += 1
    assert n_d3b == 16
    print(
        f"[PASS] Live P4-D3 (Silent-Vacuum P3..P4 max_fro={max_sv:.2e}, star+tail(1) H_sand/core_H_curr exact, "
        "24/24 linear D3a & 16/16 nonlinear D3b certified)"
    )


def main() -> None:
    print("--- Pre-Registration PR-P4-EXT Verification Suite ---")
    d1, d2, d3 = verify_sha256_manifest()
    verify_p4_d1_live(d1)
    verify_p4_d2_live(d2)
    verify_p4_d3_live(d3)
    print("--- PR-P4-EXT Suite: ALL CHECKS PASSED ---")


if __name__ == "__main__":
    main()
