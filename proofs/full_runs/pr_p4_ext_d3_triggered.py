#!/usr/bin/env python3
"""pr_p4_ext_d3_triggered.py — Block P4-D3 of Pre-Registration PR-P4-EXT.

Certifies:
  1. Exact Silent-Vacuum Lemma (E4, P4-D3a-0):
     H_sand^native = sum_{a~b} P_a^(2) P_b^(1) P_a^(2) and H_sand^XXX = sum_{a~b} P_a^(2) h_b P_a^(2)
     vanish identically on K_N (||H_sand P_{K_N}||_F < 1e-14 on P_3, P_4, P_5) — 100% linear GKSL,
     zero idle background ticking on any quiet reconciled vacuum.
  2. Sub-block P4-D3a (Strictly Linear GKSL):
     Exact sparse SU(2) commutant NESS across star_N4+tail(1) (N=5), star_N4+tail(2) (N=6),
     star_N4+tail(3) (N=7, dim_comm=30,537), and TRI_7 (N=7) comparing 6 protocols:
     pure_H0, core_H_land, core_H_curr, H_sand_native, H_sand_XXX, and reference global_H_XXX.
     Includes exact per-bond (M_b, W_b, J_b), tail decay ratios vs 1/9, dynamical Fano factor F
     (on N=5), and exact slow-mode spectroscopy Q_slow of H_sand on star_N4+tail(1)!
  3. Sub-block P4-D3b (Explicitly Fenced Nonlinear Local Trigger, Outside Linear GKSL):
     Self-consistent burden-weighted r_b = alpha * M_b(rho*) on star_N4+tail(1) (N=5) and
     star_N4+tail(2) (N=6) for H_b = (5/3) P_b^(1) and H_b = h_b^XXX at alpha in {1, 2, 5, 10}.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time
import numpy as np
import scipy.sparse as sp

import pr_p4_ext_common as C

PREREG_PATH = Path(__file__).resolve().parents[2] / "PreRegistration_PR_P4_EXT.md"
OUT_PATH = Path(__file__).resolve().parents[2] / "data" / "pr_p4_ext_d3_results.json"


def verify_silent_vacuum_lemma() -> dict:
    """E4: Verify ||H_sand P_{K_N}||_F == 0 identically on P_3, P_4, P_5 (and Hermiticity / Theta-evenness)."""
    rows = []
    for N in (3, 4, 5):
        edges = [(b, b + 1) for b in range(N - 1)]
        sys_p = C.build_graph_su2_system(N, edges)
        # Build kernel projector P_{K_N} inside SU(2) commutant blocks (dim K_N = 4: J=0 mult 1, J=1 mult 1)
        PK_blks = {}
        k_dim = 0
        for J in sys_p["Js"]:
            Mj = sys_p["M_J"][J].toarray()
            ev, ec = np.linalg.eigh(Mj)
            V0 = ec[:, ev < 1e-10]
            k_dim += (2 * J + 1) * V0.shape[1]
            PK_blks[J] = V0 @ V0.conj().T
        assert k_dim == 4, f"Expected dim K_{N} = 4, got {k_dim}"

        entry = {"N": N, "kernel_dim": k_dim}
        for hname in ("H_sand_native", "H_sand_XXX"):
            H_blks = C.build_drive_blocks(sys_p, hname)
            # Check Hermiticity, real-symmetry (Theta-even), non-triviality (||H||_F > 0), and ||H P_K||_F == 0!
            norm_H = C.comm_fro_norm(sys_p, {J: H_blks[J].toarray() for J in sys_p["Js"]})
            herm_err = C.comm_fro_norm(sys_p, {J: H_blks[J].toarray() - H_blks[J].toarray().conj().T for J in sys_p["Js"]})
            exit_err = C.comm_fro_norm(sys_p, {J: H_blks[J].toarray() @ PK_blks[J] for J in sys_p["Js"]})
            assert norm_H > 0.1 and herm_err < 1e-14 and exit_err < 1e-14
            entry[hname] = {
                "norm_F": norm_H,
                "herm_err": herm_err,
                "H_PK_norm_F": exit_err,
            }
        rows.append(entry)
        print(
            f"[PASS D3a-0 Silent Vacuum] P_{N}: H_sand_native (||H||={entry['H_sand_native']['norm_F']:.4f}, "
            f"||H P_K||={entry['H_sand_native']['H_PK_norm_F']:.1e}) | "
            f"H_sand_XXX (||H||={entry['H_sand_XXX']['norm_F']:.4f}, ||H P_K||={entry['H_sand_XXX']['H_PK_norm_F']:.1e})"
        )
    return {"by_N": rows, "all_pass": True}


def run_d3a_linear() -> dict:
    """Strictly linear GKSL comparison across star_N4+tail(1..3) (N=5,6,7) and TRI_7 (N=7)."""
    configs = [
        ("star_N4_tail1", 5, [(0, 1), (0, 2), (0, 3), (3, 4)], [0, 1, 2], [3]),
        ("star_N4_tail2", 6, [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5)], [0, 1, 2], [3, 4]),
        ("star_N4_tail3", 7, [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5), (5, 6)], [0, 1, 2], [3, 4, 5]),
        ("TRI_7", 7, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (2, 5), (3, 5), (3, 6), (1, 6)], list(range(9)), []),
    ]
    protocols = ["pure_H0", "core_H_land", "core_H_curr", "H_sand_native", "H_sand_XXX", "global_H_XXX"]

    results = {}
    for gname, N, edges, core_idx, tail_idx in configs:
        t0 = time.time()
        sys_g = C.build_graph_su2_system(N, edges)
        g_out = {"N": N, "edges": edges, "dim_comm": sys_g["dim_comm"], "core_idx": core_idx, "tail_idx": tail_idx, "protocols": {}}

        for pname in protocols:
            # Skip redundant core_* on TRI_7 (where core == all edges); run global_H_land / global_H_curr instead?
            # Keep exact protocol names: on TRI_7 core_idx = all 9 edges so core_H_land == global_H_land cleanly!
            H_blks = C.build_drive_blocks(sys_g, pname, core_edge_indices=core_idx)
            r_val = 0.0 if pname == "pure_H0" else 1.0
            ness = C.solve_comm_ness(sys_g, H_blks if r_val != 0.0 else None, r=r_val, gamma=1.0)
            assert ness["unreduced_res"] < 1e-11 and ness["budget_err"] < 1e-11 and ness["min_eig"] > -1e-12

            tail_M = [ness["M_b"][i] for i in tail_idx]
            tail_J = [ness["J_b"][i] for i in tail_idx]
            tail_ratios = [tail_M[k] / max(tail_M[k - 1], 1e-30) for k in range(1, len(tail_M))]

            rec = {
                "M_bar": ness["M_bar"],
                "W_tot": ness["W_tot"],
                "J_tot": ness["J_tot"],
                "M_b": ness["M_b"],
                "W_b": ness["W_b"],
                "J_b": ness["J_b"],
                "tail_M": tail_M,
                "tail_J": tail_J,
                "tail_decay_ratios": tail_ratios,
                "unreduced_res": ness["unreduced_res"],
                "budget_err": ness["budget_err"],
                "min_eig": ness["min_eig"],
            }
            # Dynamical Fano factor on N=5
            if N == 5:
                rec["dynamical_Fano"] = C.compute_comm_fano(sys_g, H_blks if r_val != 0.0 else None, r_val, ness)

            # Exact full 603-mode slow-mode spectroscopy for H_sand on star_N4_tail1 (N=5)!
            if gname == "star_N4_tail1" and pname in ("H_sand_native", "H_sand_XXX", "core_H_land", "core_H_curr"):
                is_cpx = not ness["is_real_gen"]
                L_mat = C.materialize_comm_matrix(
                    sys_g, lambda X, Hb=H_blks, rv=r_val: C.apply_L_blocks(sys_g, Hb, rv, X), is_complex=is_cpx
                )
                ev = np.linalg.eigvals(L_mat)
                nz = ev[np.abs(ev) > 1e-8]
                gam = -nz.real
                om = np.abs(nz.imag)
                gap = float(np.min(gam))
                ratios = om / np.maximum(gam, 1e-15)
                sm = gam <= 3.0 * gap + 1e-12
                rec["spectrum_603"] = {
                    "spectral_gap": gap,
                    "Q_slow": float(np.max(ratios[sm])) if np.any(sm) else 0.0,
                    "Q_all": float(np.max(ratios)),
                    "max_omega_slow": float(np.max(om[sm])) if np.any(sm) else 0.0,
                    "max_omega_all": float(np.max(om)),
                }
            g_out["protocols"][pname] = rec

        sec = time.time() - t0
        g_out["runtime_sec"] = round(sec, 3)
        results[gname] = g_out
        print(f"\n--- [P4-D3a] {gname} (N={N}, dim={sys_g['dim_comm']}, {sec:.2f}s) ---")
        for pname in protocols:
            r = g_out["protocols"][pname]
            tstr = f"tail_M={[round(x, 6) for x in r['tail_M']]} ratios={[round(x, 4) for x in r['tail_decay_ratios']]}" if tail_idx else ""
            fstr = f" F={r['dynamical_Fano']:.4f}" if "dynamical_Fano" in r else ""
            qstr = f" Q_slow={r['spectrum_603']['Q_slow']:.4f} Q_all={r['spectrum_603']['Q_all']:.4f}" if "spectrum_603" in r else ""
            print(f"  {pname:14s}: M={r['M_bar']:.6f} J={r['J_tot']:.6f} {tstr}{fstr}{qstr} (res={r['unreduced_res']:.1e})", flush=True)
    return results


def run_d3b_nonlinear() -> dict:
    """Explicitly fenced nonlinear local trigger (outside linear GKSL):
    -i [sum_b alpha * M_b(rho*) H_b, rho*] + D_cov3(rho*) = 0 on star_N4+tail(1..2).
    """
    from scipy.optimize import root

    configs = [
        ("star_N4_tail1", 5, [(0, 1), (0, 2), (0, 3), (3, 4)], [3]),
        ("star_N4_tail2", 6, [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5)], [3, 4]),
    ]
    out = {}
    for gname, N, edges, tail_idx in configs:
        sys_g = C.build_graph_su2_system(N, edges)
        n_e = len(edges)
        g_res = {}
        ness0 = C.solve_comm_ness(sys_g, None, r=0.0)
        for family in ("H_land_local", "H_XXX_local"):
            bond_ops = (
                [{J: (5.0 / 3.0) * sys_g["P1_bonds"][b][J] for J in sys_g["Js"]} for b in range(n_e)]
                if family == "H_land_local"
                else sys_g["h_bonds"]
            )
            fam_rows = []
            M_seed = np.array(ness0["M_b"], dtype=np.float64)
            state = {"rho_prev": ness0["rho_d"], "evals": 0}
            for alpha in (1.0, 2.0, 5.0, 10.0):
                state["evals"] = 0

                def residual_fn(M_vec):
                    state["evals"] += 1
                    H_eff = {
                        J: sum((alpha * float(M_vec[b])) * bond_ops[b][J] for b in range(n_e))
                        for J in sys_g["Js"]
                    }
                    ness_loc = C.solve_comm_ness(sys_g, H_eff, r=1.0, gamma=1.0, rtol=1e-12, x0_d=state["rho_prev"])
                    state["rho_prev"] = ness_loc["rho_d"]
                    return np.array(ness_loc["M_b"], dtype=np.float64) - M_vec

                sol_r = root(residual_fn, M_seed, method="hybr", tol=1e-12, options={"maxfev": 80})
                M_star = sol_r.x
                # Final direct exact certification pass at rtol=1e-13!
                H_final = {
                    J: sum((alpha * float(M_star[b])) * bond_ops[b][J] for b in range(n_e))
                    for J in sys_g["Js"]
                }
                ness = C.solve_comm_ness(sys_g, H_final, r=1.0, gamma=1.0, rtol=1e-13, x0_d=state["rho_prev"])
                state["rho_prev"] = ness["rho_d"]
                M_new = np.array(ness["M_b"], dtype=np.float64)
                max_diff = float(np.max(np.abs(M_new - M_star)))
                converged = bool(max_diff < 1e-11 and ness["unreduced_res"] < 1e-11)
                M_seed = M_new
                tail_M = [ness["M_b"][i] for i in tail_idx]
                tail_ratios = [tail_M[k] / max(tail_M[k - 1], 1e-30) for k in range(1, len(tail_M))]
                row = {
                    "alpha": alpha,
                    "converged": converged,
                    "iters": int(state["evals"]),
                    "self_consistency_err": max_diff,
                    "unreduced_res": ness["unreduced_res"],
                    "budget_err": ness["budget_err"],
                    "M_bar": ness["M_bar"],
                    "J_tot": ness["J_tot"],
                    "M_b": ness["M_b"],
                    "J_b": ness["J_b"],
                    "tail_M": tail_M,
                    "tail_decay_ratios": tail_ratios,
                }
                fam_rows.append(row)
                print(
                    f"  [P4-D3b {gname} {family:12s}] alpha={alpha:4.1f} conv={converged}({state['evals']:2d}) "
                    f"M={row['M_bar']:.6f} J={row['J_tot']:.6f} tail_M={[round(x,6) for x in tail_M]} "
                    f"ratios={[round(x,4) for x in tail_ratios]} diff={max_diff:.1e}",
                    flush=True,
                )
            g_res[family] = fam_rows
        out[gname] = g_res
    return out


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("all", "d3a", "d3b", "merge"), default="all")
    args = ap.parse_args()

    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()
    p_a = OUT_PATH.with_name("pr_p4_ext_d3a_part.json")
    p_b = OUT_PATH.with_name("pr_p4_ext_d3b_part.json")

    if args.part in ("all", "d3a"):
        print("=" * 88, flush=True)
        print(f"PR-P4-EXT BLOCK P4-D3a | Pre-Registration Lock SHA-256: {prereg_sha}", flush=True)
        print("=" * 88, flush=True)
        fano_val = C.validate_two_state_fano()
        silent = verify_silent_vacuum_lemma()
        d3a = run_d3a_linear()
        if args.part == "d3a":
            p_a.write_text(json.dumps({"fano_val": fano_val, "silent": silent, "d3a": d3a}, indent=2) + "\n")
            print(f"[DONE d3a] Saved {p_a}", flush=True)
            return

    if args.part in ("all", "d3b"):
        print("\n--- [P4-D3b] Explicitly Fenced Nonlinear Burden-Weighted Trigger (Outside Linear GKSL) ---", flush=True)
        d3b = run_d3b_nonlinear()
        if args.part == "d3b":
            p_b.write_text(json.dumps({"d3b": d3b}, indent=2) + "\n")
            print(f"[DONE d3b] Saved {p_b}", flush=True)
            return

    if args.part == "merge":
        da = json.loads(p_a.read_text())
        db = json.loads(p_b.read_text())
        fano_val, silent, d3a, d3b = da["fano_val"], da["silent"], da["d3a"], db["d3b"]

    all_nl_conv = all(
        row["converged"] and row["self_consistency_err"] < 1e-11 and row["unreduced_res"] < 1e-11
        for g in d3b.values() for fam in g.values() for row in fam
    )
    out = {
        "block": "P4-D3",
        "prereg_sha256": prereg_sha,
        "two_state_fano_validation": fano_val,
        "P4_D3a_0_silent_vacuum_lemma": silent,
        "P4_D3a_linear_gksl": d3a,
        "P4_D3b_nonlinear_fenced": d3b,
        "gate_D3_pass": bool(fano_val["pass"] and silent["all_pass"] and all_nl_conv),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print("=" * 88, flush=True)
    print(f"[GATE D3: {'PASS' if out['gate_D3_pass'] else 'CHECK'}] Saved {OUT_PATH} (SHA-256: {hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()})", flush=True)
    print("=" * 88, flush=True)


if __name__ == "__main__":
    main()
