# The Theory of Reconciliation — Part I: Algebraic Reconciliation

## Paper IV: Excitations, Topological Defects, Chirality, and Burden Non-Additivity (Revision v2.2)

**Author:** Philip D. Efiong  
**ORCID:** [0009-0001-8613-7969](https://orcid.org/0009-0001-8613-7969)  
**Zenodo Preprint DOI:** [10.5281/zenodo.25509674](https://doi.org/10.5281/zenodo.25509674)  
**Canonical Part I Errata & Audit Ledger:** [`PART1_ERRATA.md`](PART1_ERRATA.md) *(Revision v2.2 post-audit synchronization across Papers I–V; preserves Paper I `v1.0.0`, all locked pre-registrations, and all sealed JSON certificates byte-exact)*  
**Series Continuity:**
- Paper I (`v1.0.0`, frozen; see [`PART1_ERRATA.md`](PART1_ERRATA.md)): [10.5281/zenodo.24982546](https://doi.org/10.5281/zenodo.24982546) ([theory-of-reconciliation-paper1](https://github.com/philip7378/theory-of-reconciliation-paper1))
- Paper II (Rev. v2.2 + `PR-G`): [10.5281/zenodo.25509558](https://doi.org/10.5281/zenodo.25509558) ([theory-of-reconciliation-paper2](https://github.com/philip7378/theory-of-reconciliation-paper2))
- Paper III (Rev. v2.2 + `PR-P3-EXT`): [10.5281/zenodo.25509617](https://doi.org/10.5281/zenodo.25509617) ([theory-of-reconciliation-paper3](https://github.com/philip7378/theory-of-reconciliation-paper3))
- **Paper IV (Rev. v2.2 + `PR-P4-EXT`):** [10.5281/zenodo.25509674](https://doi.org/10.5281/zenodo.25509674) *(this repository)*
- Paper V (Rev. v2.2 + `PR-P5-EXT`): [10.5281/zenodo.25509692](https://doi.org/10.5281/zenodo.25509692) ([theory-of-reconciliation-paper5](https://github.com/philip7378/theory-of-reconciliation-paper5))

**Release note (Revision v2.2):** post-audit synchronization with [`PART1_ERRATA.md`](PART1_ERRATA.md): routes `FC-2` $S=1$ selection via Paper II Theorem B / `G1.5b`'s strictly scale-invariant covariance-metric rank theorem (`T2-5`), scopes `P4-D1` negative-Choi `logm` certification to the principal matrix logarithm (citing Wolf et al. 2008) and clarifies $Q_{\mathrm{slow}} > 1$ as finite-graph underdamped oscillatory eigenmodes (`T2-9`), harmonizes $\tfrac{1}{2}\Delta_{\mathrm{AKLT}} \approx 0.17506$ (`T3-7`), clarifies Appendix A Table 12 Row 6 (`zero Spin-Drain "No-Go IX" label (Edit E3)`) and indexes `PR-P4-EXT` directly as claim-register row `P4-C25` (`T3-10`), adds foundational literature citations (`Hayden & Sorce 2022`, `Wolf et al. 2008`, `Xu & Korepin 2008`, `Verstraete, Wolf & Cirac 2009`, `Kraus et al. 2008`), and notes Paper III Rev. v2.2's correction of Companion Table 1 (`5/3 -> 221/127`). All 283/283 macros, 15 archival JSONs, 3 `PR-P4-EXT` JSONs, and both frozen pre-registrations remain byte-exact.

---

### Contents

| Path | Description |
|---|---|
| `manuscript/main.pdf` | Compiled **Paper IV (Revision v2.2)** manuscript (27 pp., 283/283 provenance-tagged macros, 0 LaTeX warnings, 0 overfulls; SHA-256 `4ea960f0c5cb919f60462cf8d9d4bc820aa23102f64aac63b3d19be72a662d51`) |
| `manuscript/*.tex`, `manuscript/generate_numbers.py` | Full LaTeX sources (`main.tex`, `sec1`–`sec7`, `appA_certificates.tex`, `numbers.tex`) and offline macro generator |
| `companion/paper4_ext_proofs.pdf` | Compiled **Companion Proof Note** (9 pp., Rev. v2.2, 0 warnings, 0 overfulls; SHA-256 `0aeaa50b312b8397bc4f4662f11ec51644cace32ddc8e05285f9691d75d0a10b`): complete pure-CPU `PR-P4-EXT` verification dossier (`P4-D1`, `P4-D2`, `P4-D3`) & Cross-Paper Errata Note |
| `companion/paper4_ext_proofs.tex` | Full LaTeX source of the Companion Proof Note |
| `PART1_ERRATA.md` | Canonical Part I cross-paper errata & audit ledger (`SHA-256: 98c51a364962d8a5719ba6fd88bd74476fff235172e80234f0a2f52e60a6fd90`) |
| `PREREGISTRATION_PAPER4.md` | Frozen original Paper IV pre-registration (11 sub-gates `PR-P4-1A` through `PR-P4-8`, immutable) |
| `PreRegistration_PR_P4_EXT.md` | Locked `PR-P4-EXT` pre-registration (`SHA-256: bf1a1f34525640ddfbe4a80ba2f588ceb362cede876f687fcd21c37f042be735`, immutable) |
| `SERIES_MAP_V3.md` | Active Part I / Part II series map |
| `data/paper4_archive/` | All 15 archival Paper IV JSON certificates (`r10_3`–`r10_7`, including the `r10.7` static-spoke erratum, immutable) |
| `data/pr_p4_ext_d{1,2,3}_results.json` | All 3 certified pure-CPU `PR-P4-EXT` JSON archives (`GATE D1/D2/D3: PASS`, immutable) |
| `proofs/verify_paper4_core.py` | Live `E4` algebraic verification (Two-Channel Link EoS, Scar Law, 3-site branching, Spin-Drain Lemma, exact `Q^81` bare `K_4` NESS = `221/127`) + 15-JSON & 283-macro audit |
| `proofs/verify_pr_p4_ext.py` | `PR-P4-EXT` SHA-256 manifest, live `P4-D1` BCH / Kossakowski / `K_3`, live 2-state Fano & basis-independent **No-Go XIV** & `K_4 / Lam_loc` controls, live **Silent-Vacuum Lemma** & linear `H_sand` / `core_H_curr` checks, plus full JSON audit |
| `proofs/full_runs/` | Portable, self-contained pure-CPU generator scripts (`pr_p4_ext_{common,d1_symbolic,d2_spectroscopy,d3_triggered}.py`) |
| `verify_all.py` | Top-level standalone offline verification runner (zero external repository dependencies, 0-byte git diff) |

---

### Quick Offline Verification

```bash
pip install -r requirements.txt
python3 verify_all.py
```

Both suites execute completely offline in under 30 seconds on pure CPU with zero sibling repositories and leave a 0-byte `git diff`.

To rebuild both PDFs from source (`pdflatex`):

```bash
(cd manuscript && pdflatex main.tex && pdflatex main.tex && pdflatex main.tex)
(cd companion && pdflatex paper4_ext_proofs.tex && pdflatex paper4_ext_proofs.tex)
```

---

### Headline Certified Outcomes (Revision v2.2 + `PR-P4-EXT`)

1. **Core Paper IV (`P4-C1`–`P4-C24`, `E4`/`E3`):**
   - Conditional input-relocation lemmas `FC-1`, `FC-2`, `FC-2b`; structured reconciled vacuum weights `(1/3, 2/3)` and exact 3-site `PRE/POST/NET` branching table on `ran(P_0^(2))`.
   - Even-ring single-triplon gap `E_1(pi) -> 0.350124248` (`E3`), zero static two-triplon bound states (`E4`), exact **Two-Channel Link Equation of State** and **Agreement-Shear Scar Law** (`max_abs < 10^-15`, `E4`), separating `ln 3` spin-cluster splitting from `2 ln 3` (`9^-k`) spatial screening.
   - **Universal & Rate-Weighted Graph Spin-Drain Lemma** (`E4`), `C_5` dihedral chiral selection & `r=200` OOS `O(1/r)` response, compact range-2 infinite-chain bulk screening (`-2447/3780`, `-5/144`, `0`), sub-additive two-defect floors & continuous-GKSL NESS bridges, `-77.59%` active `z=3` T-junction opacity, **`U5-discrete`** 3D cluster halos (`K_4` exact `Q^81` NESS = `221/127`, `14.23x` static-to-NESS jump; `TRI_7` `8.15x/10.37x` jumps), and canonical split-free `K_rot` holonomy on mixed odd/even 2-complexes.
2. **Pre-Registration `PR-P4-EXT` (`P4-C25`, `GATE D1/D2/D3: PASS`, pure CPU):**
   - **`P4-D1` (`E4`/`E3`):** Exact `Q` proof of the sequential `H = 0` BCH effective Hamiltonian (`673/5184`, `275/46656`, `125/46656`; `||H_bch||_F^2 = 8095145/272097792 = 0.029751`, `||H_bch||_F = 0.172484`, exact `chi_012` overlap `-0.862715`), exact `K_3` cancellation `[D_1, D_0](B(K_3)) = 0`, indefinite Hall–Cresser–Li–Andersson traceless-Choi Kossakowski spectrum `[-0.708138, +0.708138]`, and principal-branch `logm` negative-Choi audit across `tau in [0.05, 2.0]`.
   - **`P4-D2` (No-Go XIV `E4` + Overdamping Bound `E3`):** Basis-independent proof extending Paper II Companion's No-Gos IX–XIII ledger that every pure `H = 0` `cov3` schedule (synchronous, sequential, zero-parameter asynchronous `Pi_b`, random-order) and every `Theta`-odd linear drive (`H_curr`) forces stationary `<chi_ijk>_NESS = 0` identically despite permanently broken occurrence-order chirality (`||rho_fwd - rho_rev||_HS = 0.0143–0.1008`), verified against `K_4 / Lam_loc` (`max|<chi>| = 0.183312`, dynamical `F = 1.012282`); exact 6-graph `H = 0` spectroscopy through `star_N4+tail(2)` (`F = 2.812750`) and `TRI_7` (`dim = 30,537`) gives `max Q_slow = 0.268722 < 1` (`E3` Finite-Graph Overdamping Bound).
   - **`P4-D3` (Silent-Vacuum Lemma `E4` + Linear/Nonlinear Trigger `E3`):** Linear 3-site burden-sandwiched operators `H_sand^native` and `H_sand^XXX` satisfy `||H_sand P_K||_F <= 3.16e-15` (`0.00%` idle vacuum heating, 100% linear GKSL), inject coherent Lie flux across all 3 tail bonds of `star_N4+tail(3)` (`N = 7`, ratios `0.5967` / `0.7216` vs `0.4092` at `H = 0`), and reach underdamped oscillatory eigenmodes (`Q_slow = 1.6794 > 1`, vs `Q_slow = 3.4424` and sub-Poissonian `F = 0.9355` for `core_H_curr`), cleanly separated from the fenced nonlinear trigger `r_b = alpha M_b(rho*)` (`16/16` converged to `<= 5.02e-14`).
3. **Cross-Paper Errata Note (`PART1_ERRATA.md` `T1-7`):** Transparently logs Paper III v2.1 Companion Table 1's `K_4` pure-`cov3` entry (`5/3 = 1.666667` static floor vs exact pure-`cov3` NESS `221/127 = 1.740157`, dynamical `F = 1.048924`), corrected in Paper III Revision v2.2.

---

### Archival Provenance & Licensing

Synced from the private Part I archival repositories `philip7378/Rcf-Theory` (immutable Part I seal tag `part1-v2.0-seal @ 1a0c7d3`; Paper IV Zenodo sync tag `part1-v2.1-paper4-zenodo @ 4f80a51`), `philip7378/artifacts- @ d482627`, and the frozen exploratory corpus `philip7378/Rcf-document @ 505d269`, and updated to Revision v2.2 in synchronization with `PART1_ERRATA.md`. All data and scripts required for independent verification of Paper IV are bundled directly in this public repository.

**Dual License:**
- **CC-BY-4.0** (`LICENSE-CC-BY-4.0`): Manuscripts, PDFs, LaTeX sources, documentation, pre-registrations, and certified JSON datasets.
- **MIT** (`LICENSE-MIT`): Python verification and simulation scripts.
