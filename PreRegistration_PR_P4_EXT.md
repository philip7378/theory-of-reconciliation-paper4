# Pre-Registration `PR-P4-EXT`: Zero-Hamiltonian Drive-Free Dynamics, Causal-Ordering Coherence, and Quiet-Vacuum Locally Triggered Coupling

- **Series:** *The Theory of Reconciliation* — Part I: *Algebraic Reconciliation*
- **Target Venue:** Paper IV (Revision v2.1) + Paper IV Companion Proof Note (`philip7378/theory-of-reconciliation-paper4`)
- **Author:** Philip D. Efiong (ORCID: `0009-0001-8613-7969`)
- **Prior Live Zenodo Preprints (Immutable, Untouched):**
  - Paper I (`v1.0.0`): DOI `10.5281/zenodo.24982546` (`philip7378/theory-of-reconciliation-paper1`)
  - Paper II (`v1.0.0`, Rev. v2.1 + `PR-G`): DOI `10.5281/zenodo.25139844` (`philip7378/theory-of-reconciliation-paper2`)
  - Paper III (`v1.0.0`, Rev. v2.1 + `PR-P3-EXT`): DOI `10.5281/zenodo.25290741` (`philip7378/theory-of-reconciliation-paper3`)
- **Lock Status:** **LOCKED PRIOR TO EXECUTION** of any `P4-D1` SymPy $\mathbb{Q}$-proof, any `P4-D2` $N \ge 5$ / `house_N5` / `TRI_7` / random-order spectroscopy, or any `P4-D3` quiet-vacuum linear/nonlinear sweep.
- **Date Locked:** 2026-12-17
- **Execution Platform:** Local pure-CPU exact arithmetic (`SymPy` over $\mathbb{Q}$ + `float64`/`complex128` NumPy/SciPy in exact sparse $\mathrm{SU}(2)$ commutants; zero GPU/MPO truncation; complete per-graph and per-$N$ JSON capture with zero omitted rows).

---

## 0. Theoretical Framing & Standing Governance Rules

1. **Functional Drive Framing (Removing the External-Drive Container):**
   Paper III's `PR-P3-EXT` campaign certified that strictly local `cov3`-native Hermitian operators $\{H_{\mathrm{land}}, \hat{\Lambda}_G^{\mathrm{loc}}, H_{\mathrm{curr}}\}$ sustain bulk-extensive steady states when inserted into the standard Lindblad form $-ir[H,\rho] + \mathcal{D}_{\mathrm{cov3}}(\rho)$ and benchmarked against $H_{\mathrm{XXX}}$. In the theoretical view of *The Theory of Reconciliation*, however, a drive is not an external global Hamiltonian bolted onto a closed 1D box — dynamics is generated and sustained internally by Lie–Jordan overlap and 3D graph frustration ($z \ge 3$, Paper II No-Go VIII: $K_G = \ker\hat{M}_G = \{0\}$). `PR-P4-EXT` tests this **drive-free ($H \equiv 0$) thesis directly**, establishing both what pure $H \equiv 0$ `cov3` generates natively and the exact mathematical boundaries where pure $H \equiv 0$ stops. Any $H_{\mathrm{XXX}}$ comparison is strictly a secondary correspondence benchmark.

2. **Binding Series Bridges & Precision Standards:**
   - **Metric Split (`r8.5`):** $g_{\mathrm{cov}}$ denotes Paper II §5.2's internal single-site covariance metric; $S = D\Gamma D$ ($D_{\mathrm{scale}} = 2.383511$) denotes *the Spatial Scaling Metric*.
   - **Vocabulary Bridge A9:** Burden $\hat{M}_G = \sum_b P_b^{(2)}$ is strictly a disagreement measure and per-bond budget ($M_b = W_b + J_b$), never a fluid; $K_G = \ker\hat{M}_G$ is the zero-burden configuration set (structurally precluded on $z \ge 3$ graphs, never "annihilated"); "the past" is a completed irreversible occurrence ordering, not a location.
   - **Inline Dynamical Fano Factor Definition (Mandatory Whenever Cited):** Whenever a Fano factor $F$ is reported, it denotes the exact full-counting-statistics dynamical jump-counting Fano factor
     $$F := 1 - \frac{2}{\bar{M}} \operatorname{Re}\operatorname{Tr}\!\Bigl[\hat{M}\,\mathcal{L}^{+}\bigl(\mathcal{J}\rho^* - \bar{M}\rho^*\bigr)\Bigr] = 1 + \frac{2}{\bar{M}}\operatorname{Re}\operatorname{Tr}\!\Bigl[\mathcal{J}\,(-\mathcal{L}^{+})\bigl(\mathcal{J}\rho^* - \bar{M}\rho^*\bigr)\Bigr],$$
     where $\mathcal{J}(\rho) := \sum_{b,q} L_{b,q}\rho L_{b,q}^\dagger$, $\bar{M} = \operatorname{Tr}(\hat{M}\rho^*) = \operatorname{Tr}(\mathcal{J}\rho^*)$, and $\mathcal{L}^{+}$ is the Drazin pseudoinverse of $\mathcal{L}$ on the traceless subspace (distinct from static operator variance-over-mean $\operatorname{Var}(\hat{M})/\bar{M}$). Every Fano solver must pass an exact analytic 2-state tilted-generator validation check before certifying any spin-1 graph.
   - **Cross-Paper Errata Commitment (No-Retrofit):** Paper III `v1.0.0` (`10.5281/zenodo.25290741`) remains untouched. Paper IV (`v2.1`) will carry an explicit Cross-Paper Errata Note recording: (i) Paper III Companion Table 1 printed the static ground eigenvalue $\lambda_{\min}(\hat{M}_{K_4}) = 5/3 = 1.666667$ in the frozen $K_4$ row instead of the exact pure-`cov3` steady-state burden $221/127 = 1.740157$ (already certified in Paper IV `U5-discrete`); (ii) the inline dynamical jump-counting Fano formula confirming Paper III Companion's $F(K_4 / \hat{\Lambda}_G^{\mathrm{loc}}) = 1.012282 \approx 1.0123$; and (iii) full per-$N$ JSON archival and explicit operator Schmidt entropy $S_{\mathrm{op}}$ reporting wherever tensor-network bounds are invoked.

---

## 1. Block `P4-D1` — Exact Symbolic $\mathbb{Q}$-Proof of Emergent Causal-Ordering $H_{\mathrm{eff}}$ (`E4` Target)

### 1.1 Operational Canonical GKS Extraction Recipe (Basis-Independent)
Let $\mathcal{L}: \mathcal{B}(\mathbb{C}^d) \to \mathcal{B}(\mathbb{C}^d)$ be any Hermiticity-preserving, trace-preserving superoperator ($\operatorname{Tr}\mathcal{L}(X) = 0$). Writing its canonical Gorini–Kossakowski–Sudarshan decomposition in an orthonormal Hilbert–Schmidt basis $\{E_0 = \mathbb{I}_d/\sqrt{d}\} \cup \{E_\alpha\}_{\alpha=1}^{d^2-1}$ ($\operatorname{Tr} E_\alpha = 0$):
$$\mathcal{L}(\rho) = -i[H_{\mathrm{eff}}, \rho] + \sum_{\alpha,\beta=1}^{d^2-1} c_{\alpha\beta}\!\left(E_\alpha \rho E_\beta^\dagger - \tfrac{1}{2}\{E_\beta^\dagger E_\alpha, \rho\}\right), \qquad \operatorname{Tr}(H_{\mathrm{eff}}) = 0.$$
Define the basis-independent contraction operator:
$$Q(\mathcal{L}) := \frac{1}{d}\sum_{i,j=0}^{d-1} \mathcal{L}(|i\rangle\langle j|)\,|j\rangle\langle i|.$$
Because $\operatorname{Tr}(E_\beta^\dagger) = 0$ for every $\beta \ge 1$, the jump-sandwich term vanishes identically under contraction, leaving $Q(\mathcal{L}) = -i H_{\mathrm{eff}} - \tfrac{1}{2}\sum_{\alpha,\beta} c_{\alpha\beta} E_\beta^\dagger E_\alpha + \kappa \mathbb{I}_d$ (with Hermitian anticommutator part). Therefore, the unique traceless canonical GKS Hamiltonian is:
$$H_{\mathrm{eff}}(\mathcal{L}) := \frac{i}{2}\bigl(Q(\mathcal{L}) - Q(\mathcal{L})^\dagger\bigr) - \frac{i}{2d}\operatorname{Tr}\bigl(Q(\mathcal{L}) - Q(\mathcal{L})^\dagger\bigr)\mathbb{I}_d.$$

### 1.2 Pre-Registered Exact Claims & Fences (`P4-D1`)
Using exact rational arithmetic in `SymPy` (`proofs/pr_p4_ext_d1_symbolic.py`) on the 3-site chain $P_3$ ($d = 27$, edges $b=0:(0,1)$ and $b=1:(1,2)$):
- **D1.1 (Zero Single-Bond Coherence):** $H_{\mathrm{eff}}(\mathcal{D}_0) \equiv 0$ and $H_{\mathrm{eff}}(\mathcal{D}_1) \equiv 0$ identically over $\mathbb{Q}$.
- **D1.2 (Exact 4-Term Rational BCH Theorem):** For the leading sequential BCH commutator $\mathcal{C}_{10} := \tfrac{1}{2}[\mathcal{D}_1, \mathcal{D}_0]$, prove exact equality over $\mathbb{Q}$ (zero residual):
  $$H_{\mathrm{bch}} := H_{\mathrm{eff}}\!\left(\tfrac{1}{2}[\mathcal{D}_1, \mathcal{D}_0]\right) = \frac{673}{5184}\,i[P_1^{(2)}, P_0^{(2)}] + \frac{275}{46656}\,i\bigl([P_1^{(1)}, P_0^{(2)}] + [P_1^{(2)}, P_0^{(1)}]\bigr) + \frac{125}{46656}\,i[P_1^{(1)}, P_0^{(1)}].$$
- **D1.3 (Antisymmetric Causal-Order Reversal & $\Theta$-Parity):** Prove over $\mathbb{Q}$ that $H_{\mathrm{eff}}(\tfrac{1}{2}[\mathcal{D}_0, \mathcal{D}_1]) = -H_{\mathrm{bch}}$ and that $\Theta(H_{\mathrm{bch}}) = -H_{\mathrm{bch}}$ (strictly $\Theta$-odd Hermitian $\implies$ $-i[H_{\mathrm{bch}}, \cdot]$ is strictly $\Theta$-even, matching Paper II No-Go X).
- **D1.4 (Exact Chirality Overlap & $K_3$ Cancellation Fence):** Compute the exact rational squared normalized overlap $\langle \chi_{012}, H_{\mathrm{bch}}\rangle_{\mathrm{HS}}^2 / (\|\chi_{012}\|_F^2 \|H_{\mathrm{bch}}\|_F^2)$ (verifying $\text{ov} = -0.862715\ldots$, i.e., $86.3\%$ alignment with $\chi_{012} = \vec{S}_0\cdot(\vec{S}_1\times\vec{S}_2)$), AND prove over $\mathbb{Q}$ that while $(I - P_{K_3}) H_{\mathrm{bch}} P_{K_3} \neq 0$ (exact rational norm squared from the $\tfrac{125}{46656}$ term), the full superoperator commutator satisfies $[\mathcal{D}_1, \mathcal{D}_0](P_{K_3}) \equiv 0$ identically (the dissipative cross-term cancels $-i[H_{\mathrm{bch}}, P_{K_3}]$ on $K_3$).
- **D1.5 (Mandatory Indefiniteness & Finite-$\tau$ Principal-Branch Audit):**
  - Compute the exact Kossakowski matrix eigenvalues of $\tfrac{1}{2}[\mathcal{D}_1, \mathcal{D}_0]$ to demonstrate explicitly that it is **indefinite** ($\lambda_{\min} < 0 < \lambda_{\max}$: a superoperator commutator, NOT a standalone CPTP generator).
  - For $\tau \in \{0.05, 0.1, 0.2, 0.5, 1.0, 2.0\}$, compute the full 729-eigenvalue spectrum of $M(\tau) = e^{\tau\mathcal{D}_1} e^{\tau\mathcal{D}_0}$, verify **principal-branch cleanliness** (strictly zero negative real eigenvalues $\lambda \in (-\infty, 0]$ so $\mathcal{L}_{\mathrm{eff}}(\tau) := \tfrac{1}{\tau}\log M(\tau)$ is uniquely defined on the principal branch), verify $\|\mathcal{L}_{\mathrm{eff}}(\tau) - (\mathcal{D}_0 + \mathcal{D}_1 + \tau\mathcal{C}_{10})\|_F = O(\tau^2)$, and record exact $\|H_{\mathrm{eff}}(\mathcal{L}_{\mathrm{eff}}(\tau))\|_F$ and Kossakowski minimum eigenvalue $\lambda_{\min}(C_{\mathrm{eff}}(\tau))$ (CP-divisibility / non-Markovianity diagnostic).

### 1.3 Acceptance Gate `Gate_D1`
- Exact `SymPy` zero-matrix verification (`0 == 0` over $\mathbb{Q}$) for D1.1–D1.4.
- Finite-$\tau$ principal-branch check: zero negative real eigenvalues for all $\tau \in [0.05, 2.0]$ and $\|\exp(\tau\mathcal{L}_{\mathrm{eff}}(\tau)) - M(\tau)\|_F < 10^{-12}$.

---

## 2. Block `P4-D2` — Formal No-Go XIV ($\Theta$-Parity Spin-Chirality Wall, `E4`) & Pure $H \equiv 0$ Finite-Graph Overdamping Spectroscopy (`E3`)

### 2.1 Formal **No-Go XIV (`E4` Exact, Basis-Independent): The $\Theta$-Parity Spin-Chirality Wall**
**Theorem Statement:** Let $\Theta(A) := U_T A^* U_T^\dagger$ ($U_T = \bigotimes_{k=1}^N e^{-i\pi S_k^y}$) be the antiunitary spin time-reversal involution on $(\mathbb{C}^3)^{\otimes N}$. Let $\Phi$ be any strictly $\Theta$-even CPTP evolution ($\Theta \circ \Phi = \Phi \circ \Theta$) or $\Theta$-even generator ($\Theta \circ \mathcal{L} = \mathcal{L} \circ \Theta$) possessing a unique invariant state $\rho^*$. This class encompasses:
- Synchronous pure `cov3` ($H \equiv 0$),
- Every periodic sequential product $e^{\tau\mathcal{D}_{b_m}} \cdots e^{\tau\mathcal{D}_{b_1}}$ ($H \equiv 0$),
- Every zero-parameter asynchronous projective clearing product $\Pi_{b_m} \cdots \Pi_{b_1}$ ($\Pi_b = \lim_{\tau\to\infty} e^{\tau\mathcal{D}_b}$, $H \equiv 0$),
- Every random-order mixture $\sum_\pi p_\pi e^{\tau\mathcal{D}_{\pi(m)}}\cdots e^{\tau\mathcal{D}_{\pi(1)}}$ ($H \equiv 0$), and
- Every $\Theta$-even linear native drive ($H_{\mathrm{curr}}$, $H_{\mathrm{ext}}$).

Then:
1. Uniqueness of $\rho^*$ forces $\Theta(\rho^*) = \rho^*$.
2. Every 3-site scalar spin chirality operator $\chi_{ijk} := \vec{S}_i \cdot (\vec{S}_j \times \vec{S}_k)$ is Hermitian and strictly $\Theta$-odd ($\Theta(\chi_{ijk}) = -\chi_{ijk}$).
3. Consequently, $\operatorname{Tr}(\chi_{ijk}\rho^*) = \overline{\operatorname{Tr}(\Theta(\chi_{ijk}\rho^*))} = -\operatorname{Tr}(\chi_{ijk}\rho^*) \implies \langle \chi_{ijk} \rangle_{\mathrm{NESS}} \equiv 0$ identically.

**Scope Fences (Mandatory):**
- **Distinctness of two chiralities:** No-Go XIV forbids $\Theta$-odd steady-state scalar spin chirality $\langle \chi_{ijk} \rangle_{\mathrm{NESS}}$, while explicitly *permitting* permanent causal-order chirality $\|\bar{\rho}_{\mathrm{fwd}} - \bar{\rho}_{\mathrm{rev}}\|_{\mathrm{HS}} > 0$.
- **Transient allowance:** From a $\Theta$-broken initial state $\rho_0$ ($\Theta(\rho_0) \neq \rho_0$), transient $\langle \chi_{ijk}(t) \rangle \neq 0$ is permitted and decays exponentially to $0$ as $t \to \infty$ (verified explicitly on `star_z3_N4`).
- **Active contrast:** Adding a $\Theta$-even Hamiltonian $H$ ($\implies \Theta$-odd Liouvillian $-ir[H,\cdot]$, such as $\hat{\Lambda}_G^{\mathrm{loc}}$ on $K_4$ or $H_{\mathrm{land}}$ on `house_N5`/`TRI_7`) breaks $\Theta$-invariance of $\mathcal{L}$ and produces $\langle \chi_{ijk} \rangle_{\mathrm{NESS}} \neq 0$ (verified directly as positive control!).

### 2.2 Finite-Graph $H \equiv 0$ Overdamping Bound (`E3` Measured — Explicitly NOT a Formal No-Go)
**Important Grading Rule:** Measuring $Q_{\mathrm{slow}} < 1$ across six finite $N \le 7$ graphs certifies a sharp **`E3` Finite-Graph Overdamping Bound**, NOT a formal `E4` No-Go theorem ruling out collective underdamped modes on arbitrarily large 3D lattices or alternative asynchronous schedules. Formal No-Go numbering (`No-Go XIV`) is reserved strictly for the exact `E4` $\Theta$-Parity Spin-Chirality Wall above.

**Exact Graph Family (6 Frustrated $z \ge 3$ Graphs, Pure CPU, Exact $\mathrm{SU}(2)$ Commutant, Zero Truncation):**
1. `star_z3_N4` ($N=4$, 3 edges, $\dim\mathcal{C}_4 = 91$): full 91-mode spectrum for synchronous, periodic-sequential ($\tau \in \{0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0\}$), zero-parameter async ($\Pi_2\Pi_1\Pi_0$), and uniform random-order averaged map $\mathcal{E}_{\mathrm{rand}}(\tau) = \frac{1}{6}\sum_{\pi \in S_3} e^{\tau\mathcal{D}_{\pi(3)}} e^{\tau\mathcal{D}_{\pi(2)}} e^{\tau\mathcal{D}_{\pi(1)}}$ at $\tau \in \{0.5, 1.0, 2.0, \infty\}$.
2. `K_4` ($N=4$, 6 edges, $\dim\mathcal{C}_4 = 91$): full 91-mode spectrum for synchronous, sequential ($\tau = 0.5, 1.0, \infty$), verifying exact NESS $\bar{M} = 221/127$ and static $\lambda_{\min} = 5/3$, plus dynamical Fano factor $F$ at $H \equiv 0$ and under $\hat{\Lambda}_G^{\mathrm{loc}}$ ($r=1$).
3. `house_N5` ($N=5$, 6 edges, $\dim\mathcal{C}_5 = 603$): full 603-mode exact dense spectrum in $\mathcal{C}_5$ for synchronous $H \equiv 0$, plus sequential ($\tau = 1.0, \infty$) leading modes and causal-order chirality!
4. `star_N4 + tail(1)` ($N=5$, 4 edges, $\dim\mathcal{C}_5 = 603$): full 603-mode exact spectrum (synchronous + sequential $\tau = 1.0, \infty$).
5. `star_N4 + tail(2)` ($N=6$, 5 edges, $\dim\mathcal{C}_6 = 4{,}213$): exact sparse $\mathrm{SU}(2)$ commutant NESS (`res < 1e-12`) + leading 30 slowest Arnoldi eigenmodes (`which='LR'`) for synchronous $H \equiv 0$.
6. `TRI_7` (7-site trihedral cell, $N=7$, 9 edges, $\dim\mathcal{C}_7 = 30{,}537$): exact sparse $\mathrm{SU}(2)$ commutant NESS (`res < 1e-12`) + leading 20 slowest Arnoldi eigenmodes for synchronous $H \equiv 0$.

**Pre-Registered Slow-Mode Criterion & Falsifier (`Gate_D2`):**
- **Continuous synchronous spectrum:** A nonzero eigenmode $\lambda_k = -\Gamma_k + i\omega_k$ ($\Gamma_k > 0$) is classified as a **slow mode** if $\Gamma_k \le 3 \Delta_{\mathrm{gap}}$ (where $\Delta_{\mathrm{gap}} = \min_{k \neq 0} \Gamma_k$). Record both $Q_{\mathrm{slow}} := \max_{\Gamma_k \le 3\Delta_{\mathrm{gap}}} |\omega_k|/\Gamma_k$ and $Q_{\mathrm{all}} := \max_{k \neq 0} |\omega_k|/\Gamma_k$.
- **Discrete sequential / asynchronous spectrum:** A nonzero multiplier $\mu_k$ ($0 < |\mu_k| < 1$) is classified as a **slow mode** if $|\mu_k| \ge 0.50$ (survives $\ge 50\%$ amplitude per full cycle). Record both $Q_{\mathrm{slow}} := \max_{|\mu_k| \ge 0.50} |\arg\mu_k| / (-\ln|\mu_k|)$ and $Q_{\mathrm{all}}$ (separately noting any fast-dying $|\mu_k| < 0.50$ mode with $Q > 1$).
- **Falsifier:** If ANY slow mode across the 6 graphs and tested $H \equiv 0$ schedules achieves $Q_{\mathrm{slow}} > 1$, declare **`UNDERDAMPED H=0 MODE DISCOVERED (E3)`**; otherwise certify **`FINITE-GRAPH OVERDAMPING BOUND (Q_slow < 1 on N <= 7, E3)`**.
- **Acceptance Gate `Gate_D2`:** All NESS unreduced residuals $\|\mathcal{L}(\rho^*)\|_F < 10^{-12}$, PSD floors $\lambda_{\min}(\rho^*) > -10^{-13}$, exact No-Go XIV $|\langle \chi_{ijk} \rangle_{\mathrm{NESS}}| < 10^{-14}$ on all $H \equiv 0$ steady states, and positive control $|\langle \chi_{ijk} \rangle| > 10^{-3}$ on $\Theta$-broken driven `K_4 / Lam_loc` and transient `star_z3_N4`.

---

## 3. Block `P4-D3` — Quiet-Vacuum Locally Triggered Coupling vs. Pure $H \equiv 0$ Recoil

### 3.1 Exact Silent-Vacuum Lemma (`E4` Target, `P4-D3a-0`)
Define the strictly 3-site local, Hermitian, $\mathrm{SU}(2)$-invariant, $\Theta$-even **burden-sandwiched operators**:
$$H_{\mathrm{sand}}^{\mathrm{native}} := \sum_{a \sim b} P_a^{(2)} P_b^{(1)} P_a^{(2)}, \qquad H_{\mathrm{sand}}^{\mathrm{XXX}} := \sum_{a \sim b} P_a^{(2)} h_b^{\mathrm{XXX}} P_a^{(2)},$$
where $a \sim b$ runs over ordered pairs of distinct graph edges sharing a vertex. Because $P_a^{(2)} P_{K_G} = 0$ identically for every edge $a \in E$, both operators satisfy:
$$H_{\mathrm{sand}} P_{K_G} \equiv 0 \quad \text{and} \quad P_{K_G} H_{\mathrm{sand}} \equiv 0 \quad \Longrightarrow \quad -i r\bigl[H_{\mathrm{sand}}, \rho\bigr] \equiv 0 \;\;\forall\,\rho \in \mathcal{B}(K_G).$$
Verify to `< 1e-14` on $P_3, P_4, P_5$ (completely eliminating the uniform-drive 93.9% idle vacuum background while staying 100% inside linear GKSL!).

### 3.2 Sub-Block `P4-D3a` (Strictly Linear GKSL — Core-Localized & Burden-Sandwiched)
On `star_N4 + tail(1)` ($N=5$), `star_N4 + tail(2)` ($N=6$), `star_N4 + tail(3)` ($N=7$, $\dim\mathcal{C}_7 = 30{,}537$), and `TRI_7` ($N=7$), solve the exact sparse $\mathrm{SU}(2)$ commutant NESS (all residuals $< 10^{-12}$, per-bond budgets $|M_b - W_b - J_b| < 10^{-12}$) across six strictly linear GKSL protocols ($r = 1, \gamma = 1$):
1. `pure_H0`: $H \equiv 0$ (pure structural recoil baseline),
2. `core_H_land`: $H = \frac{5}{3}\sum_{b \in \mathrm{core}} P_b^{(1)}$ ($r_{\mathrm{tail}} = 0$),
3. `core_H_curr`: $H = i[\hat{M}_{\mathrm{core}}, H_{\mathrm{land,core}}]$ ($r_{\mathrm{tail}} = 0$, strictly $\Theta$-even),
4. `H_sand_native`: $H = \sum_{a \sim b} P_a^{(2)} P_b^{(1)} P_a^{(2)}$ (100% linear, zero background on $K_G$),
5. `H_sand_XXX`: $H = \sum_{a \sim b} P_a^{(2)} h_b^{\mathrm{XXX}} P_a^{(2)}$ (correspondence benchmark, zero background on $K_G$),
6. `global_H_XXX` *(reference only)*: uniform $H_{\mathrm{XXX}}$ on all edges (quantifies uniform-tail background vs. quiet-vacuum protocols).

**Primary Measurements & Falsifiable Questions (`P4-D3a`):**
- Full per-bond profiles $(M_b, W_b, J_b)$ on every hub bond and every tail bond $k = 1, 2, 3$.
- Tail spatial decay ratio $\eta_k := M_{\mathrm{tail}(k)} / M_{\mathrm{tail}(k-1)}$ compared against Paper IV's exact static/recoil $1/9 \approx 0.1111$ screening benchmark: **does quiet-vacuum linear coupling (`core_H_land`, `H_sand_native`, `H_sand_XXX`) extend halo penetration beyond pure $H \equiv 0$ recoil (higher $\eta_k$ and nonzero $J_{\mathrm{tail}}$) while keeping the asymptotic vacuum strictly quiet?**
- Exact leading slow-mode spectroscopy ($Q_{\mathrm{slow}}$) of `H_sand_native` and `H_sand_XXX` on `star_N4 + tail(1)` ($N=5, \dim\mathcal{C}_5 = 603$) to test whether silent-vacuum linear coupling crosses $Q_{\mathrm{slow}} > 1$!
- Exact dynamical jump-counting Fano factor $F$ on `star_N4 + tail(1)` ($N=5$) across all protocols (after passing the 2-state analytic Fano validation gate to `< 1e-13`).

### 3.3 Sub-Block `P4-D3b` (Explicitly Fenced Nonlinear Local Trigger — Outside Linear GKSL)
Explicitly fenced outside linear GKSL (mirroring Paper II `G1.7b`): on `star_N4 + tail(1)` ($N=5$) and `star_N4 + tail(2)` ($N=6$), solve the self-consistent burden-weighted fixed point
$$-i\Bigl[\sum_{b \in E} \alpha\, M_b(\rho^*)\, H_b,\; \rho^*\Bigr] + \mathcal{D}_{\mathrm{cov3}}(\rho^*) = 0$$
for $H_b = \tfrac{5}{3} P_b^{(1)}$ and $H_b = h_b^{\mathrm{XXX}}$ at $\alpha \in \{1.0, 2.0, 5.0, 10.0\}$ via damped Picard iteration until $\max_b |M_b^{(t+1)} - M_b^{(t)}| < 10^{-11}$ and $\|\mathcal{L}_{\mathrm{nl}}(\rho^*)\|_F < 10^{-11}$. Test whether self-consistent nonlinear local triggering achieves deeper tail penetration $\eta_k$ than linear `H_sand` without turning on a uniform vacuum background.

### 3.4 Acceptance Gate `Gate_D3`
- Silent-vacuum identity $\|H_{\mathrm{sand}} P_{K_N}\|_F < 10^{-14}$ on $N = 3, 4, 5$.
- 2-state analytic Fano validation error $< 10^{-13}$.
- Every `P4-D3a` linear NESS residual $< 10^{-12}$, per-bond budget error $< 10^{-12}$, PSD floor $> -10^{-13}$.
- Every `P4-D3b` converged nonlinear fixed point self-consistency error $< 10^{-11}$ and residual $< 10^{-11}$ (or honestly logged as non-converged/oscillatory if a Hopf/pitchfork instability occurs!).

---

## 4. Planned Outputs & Cryptographic Lock Discipline
1. `PreRegistration_PR_P4_EXT.md` — SHA-256 recorded immediately after writing and prior to running any script below.
2. `scratch/pr_p4_ext_d1_symbolic.py` → `scratch/pr_p4_ext_d1_results.json` (exact `SymPy` $\mathbb{Q}$-proofs + finite-$\tau$ branch audit).
3. `scratch/pr_p4_ext_d2_spectroscopy.py` → `scratch/pr_p4_ext_d2_results.json` (No-Go XIV + full 6-graph $H \equiv 0$ spectroscopy + validated dynamical Fano).
4. `scratch/pr_p4_ext_d3_triggered.py` → `scratch/pr_p4_ext_d3_results.json` (Silent-vacuum theorem + `P4-D3a` linear $N=5..7$ + `P4-D3b` nonlinear $N=5..6$ with complete per-bond dumps).
5. All three scripts and complete per-$N$ JSONs will be bundled directly into `philip7378/theory-of-reconciliation-paper4` and verified by offline `verify_all.py`.
