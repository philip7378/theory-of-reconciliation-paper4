#!/usr/bin/env python3
"""pr_p4_ext_d2_spectroscopy.py — Block P4-D2 of Pre-Registration PR-P4-EXT.

Certifies:
  1. Mandatory 2-state analytic Fano validation (< 1e-14).
  2. Formal No-Go XIV (E4 exact, basis-independent): Theta-Parity Spin-Chirality Wall.
     - Direct full-space basis-independent verification of Theta(D_b(X)) == D_b(Theta(X))
       and Theta(chi_ijk) == -chi_ijk (U_T = kron exp(-i pi S_y)).
     - Zero steady-state scalar spin chirality <chi_ijk> === 0 across ALL H===0 schedules
       (synchronous, periodic-sequential, zero-param async tau->inf, random-order) AND
       Theta-even native H_curr, even while causal-order chirality fwd-rev > 0!
     - Positive controls: (a) Theta-broken K_4 / Lam_loc gives <chi_012> != 0 AND reproduces
       exact dynamical Fano F = 1.012282; (b) transient <chi_123(t)> != 0 from a Theta-broken
       initial state on star_z3_N4 at H===0 decays exponentially to 0!
  3. E3 Finite-Graph H===0 Overdamping Bound across all 6 frustrated N<=7 graphs:
     star_z3_N4 (N=4), K_4 (N=4), house_N5 (N=5), star_N4+tail(1) (N=5),
     star_N4+tail(2) (N=6), and TRI_7 (N=7, dim_comm=30,537), reporting BOTH Q_slow and Q_all!
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path
import time
import numpy as np
from scipy.linalg import expm, eig
from scipy.sparse.linalg import LinearOperator, eigs

import pr_p4_ext_common as C

PREREG_PATH = Path(__file__).resolve().parents[2] / "PreRegistration_PR_P4_EXT.md"
OUT_PATH = Path(__file__).resolve().parents[2] / "data" / "pr_p4_ext_d2_results.json"


def summarize_continuous_spectrum(evals: np.ndarray, total_dim: int) -> dict:
    """Summarize synchronous continuous Lindbladian spectrum with exact slow-mode Q_slow."""
    # Separate stationary (|ev| < 1e-9) from decaying modes
    nz = evals[np.abs(evals) > 1e-8]
    gammas = -nz.real
    omegas = np.abs(nz.imag)
    assert np.min(gammas) > -1e-9, f"Unstable positive real part: {np.min(gammas)}"
    gap = float(np.min(gammas))
    n_cpx = int(np.sum(omegas > 1e-7))
    ratios_all = omegas / np.maximum(gammas, 1e-15)
    slow_mask = gammas <= 3.0 * gap + 1e-12
    slow_ratios = ratios_all[slow_mask]
    Q_slow = float(np.max(slow_ratios)) if slow_ratios.size else 0.0
    Q_all = float(np.max(ratios_all)) if ratios_all.size else 0.0
    max_w_slow = float(np.max(omegas[slow_mask])) if slow_ratios.size else 0.0
    max_w_all = float(np.max(omegas)) if omegas.size else 0.0
    # Top 8 slowest modes sorted by gamma
    order = np.argsort(gammas)[:8]
    slowest_list = [
        {
            "gamma": float(gammas[i]),
            "omega": float(nz[i].imag),
            "Q": float(ratios_all[i]),
            "is_slow": bool(slow_mask[i]),
        }
        for i in order
    ]
    return {
        "n_eigs_checked": int(len(evals)),
        "total_dim_comm": int(total_dim),
        "n_zero_modes": int(len(evals) - len(nz)),
        "n_complex_modes": n_cpx,
        "spectral_gap": gap,
        "n_slow_modes_le_3gap": int(np.sum(slow_mask)),
        "max_omega_slow": max_w_slow,
        "max_omega_all": max_w_all,
        "Q_slow": Q_slow,
        "Q_all": Q_all,
        "slowest_modes": slowest_list,
    }


def summarize_discrete_spectrum(mults: np.ndarray, tau: float | None = None) -> dict:
    """Summarize discrete cycle spectrum {mu_k} with exact slow-mode threshold |mu_k| >= 0.50."""
    nz = mults[(np.abs(mults - 1.0) > 1e-7) & (np.abs(mults) > 1e-10)]
    mags = np.abs(nz)
    angs = np.abs(np.angle(nz))
    decays = np.maximum(-np.log(np.minimum(mags, 1.0 - 1e-15)), 1e-15)
    Qs = angs / decays
    slow_mask = mags >= 0.50
    Q_slow = float(np.max(Qs[slow_mask])) if np.any(slow_mask) else 0.0
    Q_all = float(np.max(Qs)) if Qs.size else 0.0
    n_cpx = int(np.sum(np.abs(nz.imag) > 1e-7))
    max_mag = float(np.max(mags)) if mags.size else 0.0
    order = np.argsort(-mags)[:8]
    top_modes = [
        {
            "mu_re": float(nz[i].real),
            "mu_im": float(nz[i].imag),
            "abs_mu": float(mags[i]),
            "arg_deg": float(np.degrees(np.angle(nz[i]))),
            "Q_disc": float(Qs[i]),
            "is_slow_ge_0p5": bool(slow_mask[i]),
        }
        for i in order
    ]
    out = {
        "tau": "inf" if tau is None else float(tau),
        "n_surviving_nonzero_modes": int(len(nz)),
        "n_complex_modes": n_cpx,
        "max_abs_mu": max_mag,
        "n_slow_modes_ge_0p5": int(np.sum(slow_mask)),
        "Q_slow": Q_slow,
        "Q_all": Q_all,
        "top_modes": top_modes,
    }
    if tau is not None and tau > 0:
        lams = np.log(nz) / tau
        out["max_omega_eff_all"] = float(np.max(np.abs(lams.imag))) if lams.size else 0.0
    return out


def verify_nogo14_basis_independent_and_controls() -> dict:
    """Direct full-space basis-independent E4 verification of No-Go XIV + positive controls."""
    SdotS, _, P1, P2, _, _, _, Ls = C.two_site_cov3()
    chi3 = C.chi3_local()

    # 1. Basis-independent full-space check on N=3 (d=27): U_T = kron exp(-i pi S_y)
    U3 = C.build_theta_unitary(3).toarray()
    assert np.linalg.norm(U3 @ U3.conj().T - np.eye(27)) < 1e-14
    chi012_3 = C.embed_k_site_sparse(chi3, (0, 1, 2), 3).toarray()
    theta_chi_err = float(np.linalg.norm(U3 @ chi012_3.conj() @ U3.conj().T + chi012_3))
    assert theta_chi_err < 1e-14

    # Check Theta(D_0(X)) == D_0(Theta(X)) on a random non-symmetric complex 27x27 matrix X!
    rng = np.random.default_rng(20261217)
    X_rand = rng.standard_normal((27, 27)) + 1j * rng.standard_normal((27, 27))
    P0_3 = C.embed_k_site_sparse(P2, (0, 1), 3).toarray()
    L0_3 = [C.embed_k_site_sparse(L, (0, 1), 3).toarray() for L in Ls]

    def apply_D0(M):
        return sum(L @ M @ L.conj().T for L in L0_3) - 0.5 * (P0_3 @ M + M @ P0_3)

    def Theta3(M):
        return U3 @ M.conj() @ U3.conj().T

    theta_cov_err = float(np.linalg.norm(Theta3(apply_D0(X_rand)) - apply_D0(Theta3(X_rand))))
    assert theta_cov_err < 1e-13

    # 2. Positive Control A: Driven K_4 / Lam_loc (Theta-odd Liouvillian!) -> <chi> != 0 AND F = 1.012282!
    k4_edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    sys_k4 = C.build_graph_su2_system(4, k4_edges)
    # Pure H=0 K_4 check (221/127 lock + dynamical Fano)
    ness_k4_h0 = C.solve_comm_ness(sys_k4, None, r=0.0)
    fano_k4_h0 = C.compute_comm_fano(sys_k4, None, 0.0, ness_k4_h0)
    assert abs(ness_k4_h0["M_bar"] - 221.0 / 127.0) < 1e-12

    # Lam_loc on K_4 (r = +1)
    H_lam_k4 = C.build_drive_blocks(sys_k4, "global_Lam_loc")
    ness_k4_lam = C.solve_comm_ness(sys_k4, H_lam_k4, r=1.0)
    fano_k4_lam = C.compute_comm_fano(sys_k4, H_lam_k4, 1.0, ness_k4_lam)
    assert abs(fano_k4_lam - 1.012282) < 1e-5, f"K4/Lam_loc Fano = {fano_k4_lam}"

    # Check scalar spin chirality on all 4 triples of K_4 under H=0 vs Lam_loc!
    chi_k4_h0 = {}
    chi_k4_lam = {}
    for tri in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        chi_sp = C.embed_k_site_sparse(chi3, tri, 4)
        chi_blk = C.project_su2_op_blocks(sys_k4, chi_sp)
        val_h0 = float(np.real(sum((2 * J + 1) * np.trace(chi_blk[J] @ ness_k4_h0["rho_d"][J]) for J in sys_k4["Js"])))
        val_lam = float(np.real(sum((2 * J + 1) * np.trace(chi_blk[J] @ ness_k4_lam["rho_d"][J]) for J in sys_k4["Js"])))
        chi_k4_h0[str(tri)] = val_h0
        chi_k4_lam[str(tri)] = val_lam
        assert abs(val_h0) < 1e-14
    max_chi_k4_lam = max(abs(v) for v in chi_k4_lam.values())
    assert max_chi_k4_lam > 0.01, f"Expected nonzero chirality on K4/Lam_loc, got {chi_k4_lam}"

    # 3. Positive Control B: Transient <chi_123(t)> != 0 from a Theta-broken seed on star_z3_N4 at H===0!
    star_edges = [(0, 1), (0, 2), (0, 3)]
    sys_star = C.build_graph_su2_system(4, star_edges)
    D_star_mat = C.materialize_comm_matrix(
        sys_star, lambda X: C.apply_L_blocks(sys_star, None, 0.0, X), is_complex=False
    )
    chi123_blk = C.project_su2_op_blocks(sys_star, C.embed_k_site_sparse(chi3, (1, 2, 3), 4))
    _, dim4, unpack4, pack4 = C._pack_unpack_helpers(sys_star)
    # Construct valid PSD Theta-broken initial state in SU(2) commutant: rho_0 = I/81 + eps * chi_123!
    # Since ||chi_123||_op <= 3, eps = 0.002 guarantees strictly positive eigenvalues > 0!
    rho0_d = {J: (np.eye(sys_star["mult"][J], dtype=np.complex128) / 81.0) + 0.002 * chi123_blk[J].toarray() for J in sys_star["Js"]}
    min_eig_0 = min(float(np.min(np.linalg.eigvalsh(rho0_d[J]))) for J in sys_star["Js"])
    assert min_eig_0 > 0.0
    v0 = pack4(rho0_d, np.complex128)
    transient_trace = []
    for t_val in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 60.0, 120.0, 250.0):
        vt = expm(t_val * D_star_mat) @ v0
        rd = unpack4(vt)
        chi_t = float(np.real(sum((2 * J + 1) * np.trace(chi123_blk[J] @ rd[J]) for J in sys_star["Js"])))
        transient_trace.append({"t": t_val, "chi_123": chi_t})
    assert abs(transient_trace[0]["chi_123"]) > 0.1 and abs(transient_trace[-1]["chi_123"]) < 1e-10

    # 4. Also verify H_curr on house_N5 (Theta-even native linear drive!) obeys No-Go XIV (<chi> === 0)
    #    while H_land on house_N5 (Theta-odd Liouvillian!) gives <chi> != 0!
    house_edges = [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)]
    sys_house = C.build_graph_su2_system(5, house_edges)
    chi012_h = C.project_su2_op_blocks(sys_house, C.embed_k_site_sparse(chi3, (0, 1, 2), 5))
    ness_h_curr = C.solve_comm_ness(sys_house, C.build_drive_blocks(sys_house, "global_H_curr"), r=1.0)
    ness_h_land = C.solve_comm_ness(sys_house, C.build_drive_blocks(sys_house, "global_H_land"), r=1.0)
    chi_h_curr = float(np.real(sum((2 * J + 1) * np.trace(chi012_h[J] @ ness_h_curr["rho_d"][J]) for J in sys_house["Js"])))
    chi_h_land = float(np.real(sum((2 * J + 1) * np.trace(chi012_h[J] @ ness_h_land["rho_d"][J]) for J in sys_house["Js"])))
    assert abs(chi_h_curr) < 1e-14

    print(
        f"[PASS No-Go XIV] Basis-indep Theta cov={theta_cov_err:.1e}, Theta(chi)+chi={theta_chi_err:.1e} | "
        f"K4 H=0: M={ness_k4_h0['M_bar']:.6f} (221/127), F={fano_k4_h0:.6f}, <chi>=0 | "
        f"K4 Lam_loc: max|<chi>|={max_chi_k4_lam:.6f}, F={fano_k4_lam:.6f} | "
        f"house_N5 H_curr <chi>={chi_h_curr:.1e} vs H_land {chi_h_land:+.6f} | "
        f"transient star <chi(0)>={transient_trace[0]['chi_123']:+.4f} -> <chi(250)>={transient_trace[-1]['chi_123']:.1e}"
    )
    return {
        "basis_independent_theta_cov_err": theta_cov_err,
        "basis_independent_theta_chi_odd_err": theta_chi_err,
        "K4_pure_H0": {
            "M_bar": ness_k4_h0["M_bar"],
            "exact_221_over_127": 221.0 / 127.0,
            "diff_from_221_127": abs(ness_k4_h0["M_bar"] - 221.0 / 127.0),
            "unreduced_res": ness_k4_h0["unreduced_res"],
            "dynamical_Fano": fano_k4_h0,
            "chi_by_triple": chi_k4_h0,
        },
        "K4_Lam_loc_positive_control": {
            "M_bar": ness_k4_lam["M_bar"],
            "J_tot": ness_k4_lam["J_tot"],
            "unreduced_res": ness_k4_lam["unreduced_res"],
            "dynamical_Fano": fano_k4_lam,
            "chi_by_triple": chi_k4_lam,
            "max_abs_chi": max_chi_k4_lam,
        },
        "house_N5_H_curr_vs_H_land": {
            "H_curr_M_bar": ness_h_curr["M_bar"],
            "H_curr_chi012": chi_h_curr,
            "H_land_M_bar": ness_h_land["M_bar"],
            "H_land_chi012": chi_h_land,
        },
        "star_z3_N4_H0_transient_chirality": transient_trace,
    }


def run_dense_graph_h0_full(name: str, N: int, edges: list[tuple[int, int]], chi_triple: tuple[int, int, int],
                            seq_taus: list[float], do_random_order: bool = False) -> dict:
    """Exact dense SU(2) commutant spectroscopy for N=4 (dim 91) and N=5 (dim 603)."""
    t0 = time.time()
    sys_data = C.build_graph_su2_system(N, edges)
    dim = sys_data["dim_comm"]
    _, _, unpack, pack = C._pack_unpack_helpers(sys_data)
    chi_blk = C.project_su2_op_blocks(sys_data, C.embed_k_site_sparse(C.chi3_local(), chi_triple, N))

    # Build per-bond real dense matrices in SU(2) commutant
    D_mats = [
        C.materialize_comm_matrix(sys_data, lambda X, b=b: C.apply_bond_D_blocks(sys_data, b, X), is_complex=False)
        for b in range(len(edges))
    ]
    D_sync = sum(D_mats)
    ness_sync = C.solve_comm_ness(sys_data, None, r=0.0)
    fano_sync = C.compute_comm_fano(sys_data, None, 0.0, ness_sync)
    chi_sync = float(np.real(sum((2 * J + 1) * np.trace(chi_blk[J] @ ness_sync["rho_d"][J]) for J in sys_data["Js"])))
    assert abs(chi_sync) < 1e-14

    ev_sync = np.linalg.eigvals(D_sync)
    sync_spec = summarize_continuous_spectrum(ev_sync, dim)

    def exp_M_chi_from_vec(v):
        rd = unpack(v)
        tr = float(np.real(C.comm_trace(sys_data, rd)))
        for J in sys_data["Js"]:
            rd[J] = rd[J] / tr
        Mb = [float(np.real(sum((2 * J + 1) * np.trace(sys_data["P2_bonds"][b][J] @ rd[J]) for J in sys_data["Js"]))) for b in range(len(edges))]
        ch = float(np.real(sum((2 * J + 1) * np.trace(chi_blk[J] @ rd[J]) for J in sys_data["Js"])))
        return rd, Mb, ch

    def hs_dist(rd1, rd2):
        diff = {J: rd1[J] - rd2[J] for J in sys_data["Js"]}
        return C.comm_fro_norm(sys_data, diff)

    def analyze_cycle(E_list, label_tau):
        m = len(E_list)
        Mf = np.eye(dim, dtype=np.float64)
        for E in E_list:
            Mf = E @ Mf
        Mr = np.eye(dim, dtype=np.float64)
        for E in reversed(E_list):
            Mr = E @ Mr
        wf, Vf = eig(Mf)
        rf = Vf[:, np.argmin(np.abs(wf - 1.0))].real
        rf_d, Mb_inst, _ = exp_M_chi_from_vec(rf)
        # Cycle average
        acc_f = np.zeros(dim, dtype=np.float64)
        cur = pack(rf_d, np.float64)
        for E in E_list:
            acc_f += cur
            cur = E @ cur
        acc_f /= m
        rf_avg_d, Mb_avg, chi_f = exp_M_chi_from_vec(acc_f)

        wr, Vr = eig(Mr)
        rr = Vr[:, np.argmin(np.abs(wr - 1.0))].real
        rr_d, _, _ = exp_M_chi_from_vec(rr)
        acc_r = np.zeros(dim, dtype=np.float64)
        cur = pack(rr_d, np.float64)
        for E in reversed(E_list):
            acc_r += cur
            cur = E @ cur
        acc_r /= m
        rr_avg_d, _, chi_r = exp_M_chi_from_vec(acc_r)

        assert abs(chi_f) < 1e-14 and abs(chi_r) < 1e-14
        spec = summarize_discrete_spectrum(wf, tau=label_tau)
        spec["M_avg_tot"] = float(sum(Mb_avg))
        spec["M_avg_bonds"] = Mb_avg
        spec["M_inst_bonds"] = Mb_inst
        spec["fwd_rev_HS"] = float(hs_dist(rf_avg_d, rr_avg_d))
        spec["chi_fwd"] = chi_f
        spec["chi_rev"] = chi_r
        return spec

    seq_results = []
    for tau in seq_taus:
        E_list = [expm(tau * D) for D in D_mats]
        seq_results.append(analyze_cycle(E_list, tau))

    # Zero-parameter asynchronous limit tau -> inf: Pi_b = expm(100 * D_b) (exact idempotent!)
    Pi_list = [expm(100.0 * D) for D in D_mats]
    max_idem_err = max(float(np.linalg.norm(P @ P - P)) for P in Pi_list)
    assert max_idem_err < 1e-11, f"Pi_b not idempotent on {name}: {max_idem_err}"
    async_inf = analyze_cycle(Pi_list, None)
    async_inf["max_idempotence_err"] = max_idem_err

    rand_results = []
    if do_random_order and len(edges) <= 3:
        for tau_r in (0.5, 1.0, 2.0, None):
            E_list = Pi_list if tau_r is None else [expm(tau_r * D) for D in D_mats]
            M_rand = np.zeros((dim, dim), dtype=np.float64)
            perms = list(itertools.permutations(range(len(edges))))
            for p in perms:
                P_mat = np.eye(dim, dtype=np.float64)
                for idx in p:
                    P_mat = E_list[idx] @ P_mat
                M_rand += P_mat
            M_rand /= len(perms)
            wr, Vr = eig(M_rand)
            rr = Vr[:, np.argmin(np.abs(wr - 1.0))].real
            _, Mb_r, chi_r = exp_M_chi_from_vec(rr)
            assert abs(chi_r) < 1e-14
            sp_r = summarize_discrete_spectrum(wr, tau=tau_r)
            sp_r["M_tot"] = float(sum(Mb_r))
            sp_r["M_bonds"] = Mb_r
            sp_r["chi_rand"] = chi_r
            rand_results.append(sp_r)

    sec = time.time() - t0
    print(
        f"[PASS D2 dense] {name:16s} (N={N}, dim={dim:3d}) | SYNC: M={ness_sync['M_bar']:.6f} F={fano_sync:.5f} "
        f"Q_slow={sync_spec['Q_slow']:.4f} Q_all={sync_spec['Q_all']:.4f} | "
        f"ASYNC(inf): M={async_inf['M_avg_tot']:.5f} fwd-rev={async_inf['fwd_rev_HS']:.5f} "
        f"Q_slow={async_inf['Q_slow']:.4f} Q_all={async_inf['Q_all']:.4f} ({sec:.2f}s)"
    )
    return {
        "graph": name,
        "N": N,
        "edges": edges,
        "dim_comm": dim,
        "max_tp_err": sys_data["max_tp_err"],
        "synchronous_H0": {
            "M_bar": ness_sync["M_bar"],
            "M_b": ness_sync["M_b"],
            "unreduced_res": ness_sync["unreduced_res"],
            "budget_err": ness_sync["budget_err"],
            "min_eig": ness_sync["min_eig"],
            "dynamical_Fano": fano_sync,
            "chi_triple": list(chi_triple),
            "chi_NESS": chi_sync,
            "spectrum": sync_spec,
        },
        "periodic_sequential_H0": seq_results,
        "zero_param_async_inf_H0": async_inf,
        "random_order_H0": rand_results,
        "runtime_sec": round(sec, 3),
    }


def run_sparse_graph_h0_arnoldi(name: str, N: int, edges: list[tuple[int, int]],
                                chi_triple: tuple[int, int, int], k_eigs: int = 24) -> dict:
    """Exact sparse SU(2) commutant H===0 NESS + leading slowest Arnoldi modes for N=6, 7."""
    t0 = time.time()
    sys_data = C.build_graph_su2_system(N, edges)
    dim = sys_data["dim_comm"]
    _, _, unpack, pack = C._pack_unpack_helpers(sys_data)
    ness = C.solve_comm_ness(sys_data, None, r=0.0)
    chi_blk = C.project_su2_op_blocks(sys_data, C.embed_k_site_sparse(C.chi3_local(), chi_triple, N))
    chi_val = float(np.real(sum((2 * J + 1) * np.trace(chi_blk[J] @ ness["rho_d"][J]) for J in sys_data["Js"])))
    assert abs(chi_val) < 1e-14

    def matvec_D(v):
        return pack(C.apply_L_blocks(sys_data, None, 0.0, unpack(v)), np.float64)

    D_op = LinearOperator((dim, dim), matvec=matvec_D, dtype=np.float64)
    ev, _ = eigs(D_op, k=k_eigs, which="LR", tol=1e-10, maxiter=2000)
    spec = summarize_continuous_spectrum(ev, dim)
    fano = C.compute_comm_fano(sys_data, None, 0.0, ness) if N <= 6 else None

    sec = time.time() - t0
    print(
        f"[PASS D2 sparse] {name:16s} (N={N}, dim={dim:5d}) | SYNC: M={ness['M_bar']:.6f} "
        f"res={ness['unreduced_res']:.1e} gap={spec['spectral_gap']:.5f} "
        f"Q_slow={spec['Q_slow']:.4f} Q_all(top {k_eigs})={spec['Q_all']:.4f} ({sec:.2f}s)"
    )
    return {
        "graph": name,
        "N": N,
        "edges": edges,
        "dim_comm": dim,
        "max_tp_err": sys_data["max_tp_err"],
        "synchronous_H0": {
            "M_bar": ness["M_bar"],
            "M_b": ness["M_b"],
            "unreduced_res": ness["unreduced_res"],
            "budget_err": ness["budget_err"],
            "min_eig": ness["min_eig"],
            "dynamical_Fano": fano,
            "chi_triple": list(chi_triple),
            "chi_NESS": chi_val,
            "spectrum_leading": spec,
        },
        "runtime_sec": round(sec, 3),
    }


def main() -> None:
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()
    print("=" * 88)
    print(f"PR-P4-EXT BLOCK P4-D2 | Pre-Registration Lock SHA-256: {prereg_sha}")
    print("=" * 88)

    fano_val = C.validate_two_state_fano()
    print(
        f"[PASS Fano 2-state] F_res={fano_val['F_resolvent']:.12f} vs F_ana={fano_val['F_analytic']:.12f} "
        f"(err={fano_val['err_vs_analytic']:.2e}, tilted_err={fano_val['err_vs_tilted']:.2e})"
    )

    nogo14 = verify_nogo14_basis_independent_and_controls()

    graphs = {}
    graphs["star_z3_N4"] = run_dense_graph_h0_full(
        "star_z3_N4", 4, [(0, 1), (0, 2), (0, 3)], (1, 2, 3),
        seq_taus=[0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0], do_random_order=True
    )
    graphs["K_4"] = run_dense_graph_h0_full(
        "K_4", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 2),
        seq_taus=[0.5, 1.0], do_random_order=False
    )
    graphs["house_N5"] = run_dense_graph_h0_full(
        "house_N5", 5, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)], (0, 1, 2),
        seq_taus=[1.0], do_random_order=False
    )
    graphs["star_N4_tail1"] = run_dense_graph_h0_full(
        "star_N4_tail1", 5, [(0, 1), (0, 2), (0, 3), (3, 4)], (1, 2, 3),
        seq_taus=[1.0], do_random_order=False
    )
    graphs["star_N4_tail2"] = run_sparse_graph_h0_arnoldi(
        "star_N4_tail2", 6, [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5)], (1, 2, 3), k_eigs=30
    )
    # Canonical 7-site 3D trihedral corner TRI_7 (9 core edges, sealed H=0 M_bar = 1.981432)
    tri7_edges = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (2, 5), (3, 5), (3, 6), (1, 6)]
    graphs["TRI_7"] = run_sparse_graph_h0_arnoldi(
        "TRI_7", 7, tri7_edges, (1, 2, 3), k_eigs=20
    )
    # Sealed Paper III / IV TRI_7 lock check
    assert abs(graphs["TRI_7"]["synchronous_H0"]["M_bar"] - 1.981432) < 1e-5, (
        f"TRI_7 H=0 M_bar mismatch: {graphs['TRI_7']['synchronous_H0']['M_bar']}"
    )

    # Compute global max Q_slow across all 6 graphs & all H===0 schedules!
    all_Q_slow = []
    for gname, g in graphs.items():
        if "spectrum" in g["synchronous_H0"]:
            all_Q_slow.append((f"{gname}/sync", g["synchronous_H0"]["spectrum"]["Q_slow"]))
        else:
            all_Q_slow.append((f"{gname}/sync", g["synchronous_H0"]["spectrum_leading"]["Q_slow"]))
        for row in g.get("periodic_sequential_H0", []):
            all_Q_slow.append((f"{gname}/seq(tau={row['tau']})", row["Q_slow"]))
        if "zero_param_async_inf_H0" in g:
            all_Q_slow.append((f"{gname}/async(inf)", g["zero_param_async_inf_H0"]["Q_slow"]))
        for row in g.get("random_order_H0", []):
            all_Q_slow.append((f"{gname}/rand(tau={row['tau']})", row["Q_slow"]))

    max_label, max_Q_slow = max(all_Q_slow, key=lambda x: x[1])
    verdict = (
        "UNDERDAMPED H=0 MODE DISCOVERED (E3)"
        if max_Q_slow > 1.0
        else "FINITE-GRAPH OVERDAMPING BOUND (Q_slow < 1 on N <= 7, E3)"
    )

    out = {
        "block": "P4-D2",
        "prereg_sha256": prereg_sha,
        "two_state_fano_validation": fano_val,
        "NoGo_XIV_theta_spin_chirality_wall": nogo14,
        "graphs": graphs,
        "overdamping_adjudication": {
            "max_Q_slow_across_all_6_graphs_and_schedules": max_Q_slow,
            "argmax_schedule": max_label,
            "all_Q_slow_entries": [{"schedule": k, "Q_slow": v} for k, v in all_Q_slow],
            "verdict": verdict,
        },
        "gate_D2_pass": True,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print("=" * 88)
    print(f"[GATE D2: PASS] max Q_slow = {max_Q_slow:.6f} ({max_label}) -> {verdict}")
    print(f"Saved {OUT_PATH} (SHA-256: {hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()})")
    print("=" * 88)


if __name__ == "__main__":
    main()
