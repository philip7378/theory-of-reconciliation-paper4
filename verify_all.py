#!/usr/bin/env python3
"""verify_all.py — Standalone offline verification runner for Paper IV (Rev. v2.1) & PR-P4-EXT.

Runs both read-only verification suites sequentially with zero external repository
dependencies and leaves a 0-byte git diff:
  1. proofs/verify_paper4_core.py — Paper IV core E4 algebraic identities (Two-Channel Link EoS,
                                    Agreement-Shear Scar Law, H_comm, 3-site branching table,
                                    Rate-Weighted Graph Spin-Drain Lemma, exact Q^81 Schur-Weyl
                                    bare K_4 NESS = 221/127) + audit of all 15 archival Paper IV
                                    JSON certificates and 283/283 numbers.tex macros.
  2. proofs/verify_pr_p4_ext.py   — PR-P4-EXT SHA-256 lock & JSON manifest, live P4-D1 BCH /
                                    K_3 cancellation / indefinite traceless-Choi Kossakowski /
                                    finite-tau=0.5 logm, live 2-state Fano & basis-independent
                                    No-Go XIV & K_4 / Lam_loc controls & 6-graph overdamping
                                    audit, live Silent-Vacuum Lemma (P_3..P_4) & star_N4+tail(1)
                                    linear H_sand/core_H_curr checks + full D3a/D3b JSON audit.

The complete pure-CPU generator scripts used to produce data/pr_p4_ext_d{1,2,3}_results.json
are bundled in proofs/full_runs/ with zero hard-coded host paths.
"""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parent

SCRIPTS = [
    ("1/2", "proofs/verify_paper4_core.py", "Paper IV Core E4 Theorems & 15-JSON / 283-Macro Audit"),
    ("2/2", "proofs/verify_pr_p4_ext.py", "PR-P4-EXT SHA-256, Live D1/D2/D3 & Full JSON Audit"),
]


def main() -> None:
    t0 = time.time()
    print("=" * 88, flush=True)
    print("THE THEORY OF RECONCILIATION — PART I, PAPER IV (REV. v2.1) + COMPANION PROOF NOTE", flush=True)
    print("Standalone Offline Machine-Verification Suite | DOI: 10.5281/zenodo.25328722", flush=True)
    print("=" * 88, flush=True)

    for idx, rel, desc in SCRIPTS:
        ts = time.time()
        print(f"\n>>> [{idx}] {desc} ({rel})", flush=True)
        proc = subprocess.run([sys.executable, str(REPO / rel)], cwd=str(REPO))
        if proc.returncode != 0:
            print(f"\n[ERROR] Step {idx} ({rel}) exited with code {proc.returncode}", flush=True)
            sys.exit(proc.returncode)
        print(f"<<< [{idx}] PASSED in {time.time() - ts:.2f}s", flush=True)

    print("\n" + "=" * 88, flush=True)
    print(f"ALL 2/2 PAPER IV VERIFICATION SUITES PASSED IN {time.time() - t0:.2f}s (EXIT 0)", flush=True)
    print("=" * 88, flush=True)


if __name__ == "__main__":
    main()
