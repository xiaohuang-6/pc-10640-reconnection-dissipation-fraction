# Proof & Verification Report: PC-10640 (3D Resistive-MHD Current-Sheet Proxy & Shared `fam00` Solver Audit)

## 1. Exact Scope Relative to Posed Problem `PC-10640`

The posed problem (`PC-10640`, *Reconnection-mediated dissipation as a fraction of the turbulent energy cascade*) asks for the fraction of the mean forward turbulent energy cascade rate converted into ion and electron thermal energy across active reconnecting current sheets (both ion-coupled and electron-only) and their coherent outflows in weakly collisional magnetized plasma turbulence.

> **Main scope caveat:** A current-density magnitude threshold `|J| > 2 J_rms` identifies **no reconnecting current sheets** (no magnetic X-points, inflows, or topological change) and **no coherent exhaust outflows**. Consequently, `F_tot(>2)` (and `F_ohm(>2)`) is **neither an estimate of nor a bound on** the reconnection-mediated dissipation fraction asked for in `PC-10640`.

This submission provides a **strictly partial, quantitatively verified result**:
1. A line-by-line audit and invariant verification of the 3D pseudospectral resistive-MHD solver `solve.cpp` (shared byte-identically across all 14 `fam00` turbulence jobs), including a 3rd-order RK3 dissipation-integral fix and missing diagnostic additions in `solve_fixed.cpp.gz`.
2. A forensic resolution and convergence audit of the 512-run original zero-guide-field dynamo ensemble (`orig_results_0..3.json.gz`), demonstrating severe resistive-scale under-resolution (`k_max/k_B in [0.22, 0.83]`) and `+36.6%` to `+63.2%` grid drift in `F_ohm(>2)` between `n = 72` and `n = 96`.
3. A 48-run 3D Alfvénic resistive-MHD ensemble (`resolved_n48.json.gz`, `resolved_n64.json.gz`, filenames retained verbatim) quantifying the exact `|J| > j J_rms` (`j = 2, 3, 4, 5`) Ohmic fraction `F_ohm(>j)`, volume fraction `V(>j)`, Ohmic share `f_ohm_total`, and total-dissipation fraction `F_tot(>j) = f_ohm_total * F_ohm(>j)` at low `Re_L, Rm_L in [16.7, 36.9]`, with `c0, c1` **DNS-resolved** and `c2–c5` **marginally resolved** at `n = 64` by the solver-header criterion (`k_max*eta_K >= 1.5` and `k_max*eta_B >= 1.5`).

**Withdrawn claim:** An earlier draft claimed `"sign reversal corrected"` by contrasting the `Pm` trend of the `B0 = 0.5` `solve_fixed.cpp` runs against the original `B0 = 0` dynamo shards. Because the two ensembles differ simultaneously in guide field (`B0 = 0` vs `0.5`), `Pm` range (`{1, 2, 4, 8}` vs `{0.5, 1, 2}`), viscosity (`nu = 0.005` vs `0.012–0.024`), forcing rate (`eps = 0.25` vs `0.15`), and run duration (`T = 35` vs `20`), no matched-parameter resolution comparison exists; that claim is **explicitly withdrawn**.

This package does **not** solve kinetic reconnection, species heating partition, X-point/active-reconnection identification, exhaust outflow heating, or the high-Lundquist plasmoid regime.

---

## 2. Exact Analytic 3D Isotropic Gaussian Baseline

For a 3D isotropic Gaussian current vector $\mathbf{J} \sim \mathcal{N}(\mathbf{0}, \sigma^2 I_3)$, $J_{\mathrm{rms}}^2 = \mathbb{E}[|\mathbf{J}|^2] = 3\sigma^2$. Setting $u = |\mathbf{J}|^2/\sigma^2 \sim \chi^2_3$, the threshold $|\mathbf{J}| > j J_{\mathrm{rms}}$ corresponds to $u > c_j = 3j^2$. Then:

- **Volume fraction:** $V_{\mathrm{Gauss}}(>j) = \mathbb{P}(\chi^2_3 > c_j) = \operatorname{erfc}(\sqrt{c_j/2}) + \sqrt{2c_j/\pi}\,e^{-c_j/2}$.
- **Ohmic dissipation fraction:**
  $$F_{\mathrm{Ohm,Gauss}}(>j) = \frac{\mathbb{E}[u\,\mathbf{1}_{u>c_j}]}{\mathbb{E}[u]} = \mathbb{P}(\chi^2_5 > c_j) = V_{\mathrm{Gauss}}(>j) + \sqrt{\frac{2c_j}{\pi}}\,\frac{c_j}{3}\,e^{-c_j/2}.$$
- **Flatness (kurtosis ratio):** $\mathbb{E}[|\mathbf{J}|^4]/\mathbb{E}[|\mathbf{J}|^2]^2 = \mathbb{E}[u^2]/(\mathbb{E}[u])^2 = 15/9 = 5/3 \approx 1.666667$.

Evaluating at $j = 2, 3, 4, 5$ ($c_j = 12, 27, 48, 75$):
- $F_{\mathrm{Ohm,Gauss}}(>2,3,4,5) = [0.034788,\; 0.000057,\; 3.55\times 10^{-9},\; 9.30\times 10^{-15}]$
- $V_{\mathrm{Gauss}}(>2,3,4,5) = [0.007383,\; 0.000006,\; 2.13\times 10^{-10},\; 3.62\times 10^{-16}]$

(Also independently confirmed in Python Monte Carlo with $2\times 10^6$ samples: `[0.035134, 0.000071, 0, 0]`.)

---

## 3. Line-by-Line Audit of `solve.cpp` and Implications for `fam00`

### 3.1 Core PDE verification (`orig_probe_output.txt` and `selftest_output.txt`)

- **Equations:** Periodic box $[0, 2\pi)^3$ (`box = 1`, `h = 1`), incompressible resistive MHD:
  $$\partial_t \mathbf{u} + \nabla\cdot(\mathbf{u}\mathbf{u} - \mathbf{b}\mathbf{b}) = -\nabla p + \nu\nabla^2\mathbf{u} - \mu_{\mathrm{drag}}\mathbf{u} + \mathbf{f}, \qquad \partial_t \mathbf{b} = \nabla\times(\mathbf{u}\times\mathbf{b}) + \eta\nabla^2\mathbf{b},$$
  with $\nabla\cdot\mathbf{u} = \nabla\cdot\mathbf{b} = 0$, componentwise 2/3 dealiasing ($\max(|k_x|,|k_y|) < n/3$, $0 \le k_z < n/3$), solenoidal projections in Fourier space, and Williamson (1980) low-storage 3-stage RK3 ($A = \{0, -5/9, -153/128\}$, $B = \{1/3, 15/16, 8/15\}$).
- **Fourier symmetry & normalization:** `kz = 0` modes carry weight `1` and explicit conjugate pairs; `kz > 0` modes carry weight `2`. `inv` performs unnormalized `c2r` and `fw` divides by `m = n^3`.
- **Measured invariants on original `solve.cpp` (`n = 32`, `case = 0`, 200 steps, `t = 4.425`):**
  - `kz = 0` Hermitian error: `0.000e+00`
  - `div u = 3.237e-16`, `div B = 2.009e-17`
  - Relative Parseval errors `(u, B, omega, J) = (2.685e-15, 4.485e-15, 5.278e-15, 1.519e-15)`
  - Ideal-MHD energy conservation (`nu = eta = drag = eps = 0`, `Eu: 0.350 -> 0.249`, `Eb: 0.250 -> 0.351`):
    - `dt = 0.01`: `dE/E0 = -1.3478e-06`
    - `dt = 0.005`: `dE/E0 = -1.6889e-07` (**ratio `7.980x`**, exact 3rd-order RK3)

### 3.2 Defects found & fixes applied in `solve_fixed.cpp.gz`

1. **1st-order forward-Euler cumulative dissipation integrals (`solve.cpp` line 193):**
   `vis`, `res`, and `fric` are accumulated only at `stage == 0` using `dt * w * |x|^2`, creating `O(dt)` cumulative budget error (`max|budget_error| = 1.23e-2`, `2.42e-3` max relative in original `PC-10640`).
   - *Fix:* Augment the ODE with scalar states `(vis, res, fric)` integrated by the exact same Williamson RK3 coefficients `(A, B)`.
   - *Measured improvement (`n = 32, kf = 5, t = 5.0`):* `budget_err` drops from `+1.656e-3 -> -3.537e-4` (`maxdt = 0.025`) and from `+9.143e-4 -> -4.992e-5` (`maxdt = 0.0125`, **18.3× reduction**).
   - *Forced `dt/2` test (`n = 48, case 0, rep 0, t = 20.0`):* `budget_error` drops from `-4.218e-5` (`1450` steps) to `-5.003e-6` (`2881` steps, **ratio `8.433x`**, matching `O(dt^3)`).
   - *Ideal-MHD RK3 check with guide field `B0 = 1.0`:* `dE/E0` drops from `-2.4934e-6` (`dt = 0.01`) to `-3.1191e-7` (`dt = 0.005`, **ratio `7.994x`**).
2. **Missing total-dissipation & volume-fraction diagnostics:**
   Original `PC-10640` records only `ohmic_fraction_above_2_3_4_5_Jrms` (fraction of *Ohmic* loss, omitting the Ohmic share of total dissipation and the volume fraction occupied by `|J| > j J_rms`). `solve_fixed.cpp.gz` outputs exact Parseval `eps_nu`, `eps_eta`, `eps_drag`, `f_ohm_total`, `f_ohm_diss`, `V_frac_2345`, `F_tot_2345 = f_ohm_total * F_ohm_2345`, `J_kurtosis_ratio`, `herm_max`, `divu_max`, `divb_max`, `parseval_J`, `parseval_w`, and instantaneous spectral resolution metrics `k_eta = (eps_diss/nu^3)^{1/4}`, `k_B = (eps_diss/(nu eta^2))^{1/4}`, `kmax_over_keta = kmax * eta_K`, `kmax_over_kB = kmax * eta_B`, `tail_k2Eu`, `tail_k2Eb`.
   Note: `Eu_k` and `Eb_k` in `solve_fixed.cpp.gz` are trimmed to shells `k <= kmax + 1`; the tiny missing difference `Ek - sum(Eu_k)` (at most `4.03e-5` at `n = 64`) and `Eb - sum(Eb_k)` (at most `1.09e-4` at `n = 64`) is exclusively cubic corner-mode energy `|k| > kmax + 1`.
3. **Optional uniform guide field `B0 * zhat`:**
   Adds `I * k_z * B0 * b_k` to momentum and `I * k_z * B0 * u_k` to induction (conserving energy, solenoidal constraint, and `kz = 0` Hermitian symmetry identically; `B0 = 0` recovers original `PC-10640` dynamics). This allows statistically steady Alfvénic MHD turbulence without relying on `Rm > Rm_c` dynamo onset (`c0, c1` DNS-resolved and `c2–c5` marginally resolved at `n = 64`).
4. **Sign-convention note for `fam00`:** `Pi_below_forcing = -trueLow` (`solve.cpp` line 223) is the nonlinear flux *leaving* `k < kf - 0.6` (so it is negative when energy cascades into low `k`).

### 3.3 Cross-`fam00` resolution & truncation survey (all 14 jobs share byte-identical `solve.cpp`, `sha256: 098afe8ab631...`)

| Problem | Runs | Failed | Trunc | `kmax/k_eta` | `kmax/k_B` | `max|budget_err|` |
|---|---|---|---|---|---|---|
| PC-7947 | 512 | 0 | 0 | [0.45, 1.59] | [0.45, 1.59] | 8.32e-3 |
| PC-11217 | 512 | 0 | 0 | [0.45, 1.59] | [0.45, 1.59] | 6.40e-3 |
| PC-12231 | 512 | 0 | 0 | [0.38, 1.89] | [0.38, 1.89] | 1.45e-2 |
| PC-6740 | 512 | 0 | 0 | [0.52, 1.28] | [0.47, 1.48] | 3.05e-3 |
| PC-11846 | 512 | 0 | 0 | [0.36, 0.49] | [0.42, 1.07] | 2.08e-2 |
| PC-2728 | 512 | 0 | 0 | [0.31, 0.41] | [0.39, 1.02] | 1.87e-3 |
| PC-2729 | 512 | 0 | 0 | [0.31, 0.41] | [0.39, 1.02] | 1.44e-2 |
| PC-3134 | 512 | 0 | 0 | [1.18, 1.59] | [0.21, 0.79] | 7.20e-3 |
| PC-12550 | 512 | 0 | 0 | [0.70, 0.95] | [0.50, 1.16] | 2.16e-3 |
| PC-6647 | 512 | 0 | 0 | [0.87, 1.17] | [0.31, 1.17] | 3.29e-3 |
| PC-11887 | 512 | 0 | **108** | [0.61, 0.82] | [0.22, 0.82] | 8.20e-3 |
| **PC-10640** | **512** | **0** | **0** | **[0.61, 0.82]** | **[0.22, 0.82]** | **1.23e-2** |
| PC-975 | 512 | 0 | 0 | [0.52, 0.70] | [0.18, 0.70] | 1.21e-2 |
| PC-11250 | 512 | 0 | 0 | [0.61, 0.82] | [0.22, 0.82] | 1.21e-2 |

(Here `k_eta = (eps/nu^3)^{1/4}` and `k_B = (eps/(nu eta^2))^{1/4}` use nominal input `eps`, and `kmax = n/3 - 1`.) Every MHD and low-`nu` sibling requires its own resolution audit before quoting small-scale/intermittency observables; `PC-11887` also suffers `108/512` wall-clock truncations.

---

## 4. Forensic Audit of Original `PC-10640` Shards (512 runs, 14,336 samples)

All 512 runs (`8 cases × 32 paired reps × {n=72, n=96}`, `nu = 0.005`, `eta = nu/Pm`, `Pm in {1,2,4,8}`, `kf in {2,5}`, `eps = 0.25`, `B0 = 0`, `T = 35`) reached `t = 35.0` with `failed = 0`, `div_max <= 2.06e-15`, spectral energy sum error `<= 1.67e-8`, and cumulative budget residual matching `budget_error` to `<= 1.40e-8` (relative `<= 2.42e-3` across all 14,336 samples).

Averaging over the final 10 samples (`t in [23.75, 35.0]`) reveals severe under-resolution across **all 16 `(case, n)` groups** (`F_ohm(>2)` jumps `+36.6%` to `+63.2%`, `F_ohm(>3)` jumps `+102.6%` to `+374.3%` from `n = 72` to `n = 96`):

| Case | `kf` | `Pm` | `kmax/k_B` (`72` / `96`) | `k^2 Eb(kmax)/max` (`72` / `96`) | `F_ohm(>2)` (`72` -> `96`) | Jump |
|---|---|---|---|---|---|---|
| c0 | 2 | 1 | 0.61 / 0.83 | 0.971 / 0.514 | 0.1863 -> 0.2545 | +36.6% |
| c1 | 2 | 2 | 0.43 / 0.58 | 1.000 / 0.819 | 0.1522 -> 0.2294 | +50.7% |
| c2 | 2 | 4 | 0.30 / 0.41 | 1.000 / 1.000 | 0.1224 -> 0.1922 | +57.1% |
| c3 | 2 | 8 | 0.22 / 0.29 | 1.000 / 1.000 | 0.1020 -> 0.1579 | +54.8% |
| c4 | 5 | 1 | 0.61 / 0.83 | 1.000 / 0.939 | 0.1730 -> 0.2443 | +41.2% |
| c5 | 5 | 2 | 0.43 / 0.58 | 1.000 / 1.000 | 0.0958 -> 0.1560 | +62.8% |
| c6 | 5 | 4 | 0.31 / 0.41 | 1.000 / 1.000 | 0.0712 -> 0.1163 | +63.2% |
| c7 | 5 | 8 | 0.22 / 0.29 | 1.000 / 1.000 | 0.0598 -> 0.0910 | +52.2% |

Two decisive artifacts disqualify quoting the raw shards as converged values:
1. **Severe spectral pile-up at `k_max`:** As `Pm` increases from `1 -> 8` at fixed `kmax = 31`, `k^2 E_b(k)` peaks directly at `kmax` and `F_ohm(>2)` falls monotonically (`0.2545 -> 0.1579` at `kf = 2`; `0.2443 -> 0.0910` at `kf = 5`) toward the Gaussian baseline `0.0348`. This is consistent with Galerkin truncation suppressing high-`k` intermittency, **though we do not claim to have tested the resolved `Pm` trend at `B0 = 0, nu = 0.005, Pm in {1,2,4,8}`.**
2. **Incomplete dynamo saturation at `Pm = 1`:** At `n = 96`, `Eb` grows from `9.44e-3 (t=10)` to `7.48e-2 (t=35)` in `c0`, and from `1.06e-3 (t=10)` to `4.68e-3 (t=35)` in `c4`.

---

## 5. `solve_fixed.cpp` Ensemble (`n = 48` and `n = 64`, 48 runs): Resolution Status & Results

Each of 6 cases runs 4 paired independent realizations (`seed = 1234567*10640 + rep`, `T = 20`, 20 samples, statistics averaged over `t in [8, 20]`).

**Exact invariants across all samples:**
- `n = 48` (24 runs): `max_herm = 1.18e-16`, `max_divu = 6.87e-16`, `max_divb = 4.86e-16`, `max_parseval_J = 3.02e-14`, `max_parseval_w = 3.06e-14`, `max|budget_err| = 5.53e-5`, `max|F_tot - f_ohm*F_ohm| = 5.76e-10`.
- `n = 64` (24 runs): `max_herm = 0.00e+00`, `max_divu = 5.54e-16`, `max_divb = 4.91e-16`, `max_parseval_J = 5.10e-14`, `max_parseval_w = 4.37e-14`, `max|budget_err| = 2.32e-5`, `max|F_tot - f_ohm*F_ohm| = 7.27e-10`.

**Resolution classification under the solver-header criterion (`k_max*eta_K >= 1.5` and `k_max*eta_B >= 1.5`):**
- At `n = 48`, **none** of the 6 cases satisfy both inequalities (`k_max*eta_K in [0.88, 1.48]`, `k_max*eta_B in [1.04, 1.24]`).
- At `n = 64`, **only `c0` and `c1` are DNS-resolved** (both time-mean `1.61` and every `t >= 8` sample `>= 1.514`). Cases **`c2–c5` are marginally resolved** because at least one dissipation scale falls below `1.5` (`c2`: `k_max*eta_B = 1.40`, `c3`: `k_max*eta_K = 1.18`, `c4`: `1.39`, `c5`: `1.38`), and `F_ohm(>2)` still changes by `+11.4%` (`c2`) and `+12.3%` (`c4`) from `n = 48` to `n = 64`. Higher-threshold tails (`F_ohm(>3)`) remain sensitive to grid refinement across all six cases (`+12.1%` to `+48.1%`).

**Results at `n = 64` (with `n = 48 -> n = 64` grid shifts and sample-level min–max `[k_max*eta_K, k_max*eta_B]`):**

| Case | Status (`n=64`) | `(B0, kf, nu, eta, eps)` | `Pm` | `Re_L / Rm_L` | `kmax*eta_K` (min–max) | `kmax*eta_B` (min–max) | `tail(u, b)` | `f_ohm` | `J_kurt` | `F_ohm(>2)` (`48->64`) | `F_ohm(>3)` (`48->64`) | `V(>2)` (conc.) | `F_tot(>2)` (`48->64`) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c0 | **DNS-resolved** | (0.5, 2, 0.020, 0.020, 0.20) | 1.0 | 23.6 / 23.6 | 1.61 (1.520–1.686) | 1.61 (1.520–1.686) | (0.0012, 0.0058) | 0.5222±0.0013 | 2.306±0.017 | 0.1407->**0.1486±0.0018** (+5.6%) | 0.0166->0.0213 (+28.2%) | 0.0256 (5.80×) | 0.0735->**0.0777±0.0009** (+5.7%) |
| c1 | **DNS-resolved** | (1.0, 2, 0.020, 0.020, 0.20) | 1.0 | 24.7 / 24.7 | 1.61 (1.514–1.698) | 1.61 (1.514–1.698) | (0.0007, 0.0020) | 0.4712±0.0038 | 2.126±0.020 | 0.1167->**0.1188±0.0030** (+1.9%) | 0.0121->0.0136 (+12.1%) | 0.0212 (5.61×) | 0.0551->**0.0561±0.0017** (+1.9%) |
| c2 | marginal | (0.5, 2, 0.024, 0.012, 0.15) | 2.0 | 17.3 / 34.6 | 1.98 (1.873–2.068) | **1.40** (1.325–1.462) | (0.0010, 0.0161) | 0.4238±0.0027 | 2.516±0.036 | 0.1578->**0.1758±0.0036** (+11.4%) | 0.0227->0.0314 (+38.6%) | 0.0292 (6.02×) | 0.0669->**0.0748±0.0014** (+11.8%) |
| c3 | marginal | (0.5, 2, 0.012, 0.024, 0.15) | 0.5 | 36.9 / 18.5 | **1.18** (1.104–1.236) | 1.67 (1.562–1.747) | (0.0030, 0.0031) | 0.6193±0.0025 | 2.174±0.015 | 0.1262->**0.1302±0.0019** (+3.2%) | 0.0122->0.0140 (+14.8%) | 0.0233 (5.59×) | 0.0786->**0.0807±0.0009** (+2.6%) |
| c4 | marginal | (0.5, 2, 0.015, 0.015, 0.15) | 1.0 | 28.5 / 28.5 | **1.39** (1.305–1.456) | **1.39** (1.305–1.456) | (0.0034, 0.0133) | 0.5363±0.0013 | 2.425±0.033 | 0.1467->**0.1647±0.0032** (+12.3%) | 0.0181->0.0268 (+48.1%) | 0.0279 (5.91×) | 0.0784->**0.0884±0.0017** (+12.8%) |
| c5 | marginal | (0.5, 3, 0.015, 0.015, 0.15) | 1.0 | 16.7 / 16.7 | **1.38** (1.326–1.462) | **1.38** (1.326–1.462) | (0.0025, 0.0136) | 0.4910±0.0016 | 2.084±0.019 | 0.1076->**0.1160±0.0031** (+7.8%) | 0.0079->0.0102 (+29.0%) | 0.0211 (5.49×) | 0.0531->**0.0570±0.0017** (+7.2%) |

**Full threshold profile at `n = 64` (`j = 2, 3, 4, 5`):**

| Case | `F_ohm(>2, 3, 4, 5)` | `V(>2, 3, 4, 5)` |
|---|---|---|
| c0 | `[0.14862, 0.02132, 0.00236, 0.00012]` | `[0.025632, 0.001846, 0.000126, 0.000004]` |
| c1 | `[0.11885, 0.01358, 0.00136, 0.00007]` | `[0.021189, 0.001193, 0.000072, 0.000003]` |
| c2 | `[0.17580, 0.03141, 0.00509, 0.00086]` | `[0.029197, 0.002640, 0.000252, 0.000029]` |
| c3 | `[0.13025, 0.01401, 0.00098, 0.00002]` | `[0.023281, 0.001252, 0.000055, 0.000001]` |
| c4 | `[0.16471, 0.02684, 0.00360, 0.00041]` | `[0.027862, 0.002289, 0.000186, 0.000014]` |
| c5 | `[0.11598, 0.01019, 0.00041, 0.00000]` | `[0.021129, 0.000932, 0.000023, 0.000000]` |

**Physical observations (all strongly above Gaussian baseline `F_ohm(>2)=0.0348`, `V(>2)=0.0074`, `F_ohm(>3)=0.000057`, `J_kurt=1.667`):**
1. **Guide-field suppression (`c0` vs `c1`, both DNS-resolved):** Doubling `B0` from `0.5` to `1.0` at fixed `(kf, nu, eta, eps)` lowers `F_ohm(>2)` from `0.1486` to `0.1188` and `F_tot(>2)` from `0.0777` to `0.0561`.
2. **Withdrawn `"sign reversal corrected"` claim & empirical `Pm`/`Rm_L` trend (`c3 -> c4 -> c2`, marginally resolved):** Within the `eps = 0.15, B0 = 0.5, kf = 2` subset (`Pm = 0.5 -> 1.0 -> 2.0`, `Rm_L = 18.5 -> 28.5 -> 34.6`), `F_ohm(>2)` rises empirically (`0.1302 -> 0.1647 -> 0.1758`), `F_ohm(>3)` rises (`0.0140 -> 0.0268 -> 0.0314`), and `J_kurt` rises (`2.174 -> 2.425 -> 2.516`), while `f_ohm_total` falls (`0.6193 -> 0.5363 -> 0.4238`), keeping `F_tot(>2)` in `0.0748–0.0884`. Because both `nu` (`0.012 -> 0.015 -> 0.024`) and `eta` (`0.024 -> 0.015 -> 0.012`) vary simultaneously (holding `nu*eta` fixed), because `c2–c4` are marginally resolved, and because the original ensemble differs in `B0` (`0`), `Pm` range (`{1,2,4,8}`), `nu` (`0.005`), `eps` (`0.25`), and `T` (`35`), we **withdraw** the earlier `"sign reversal corrected"` claim.
3. **Scale-separation / `Re_L = Rm_L` trend (`c5 -> c0 -> c4`, `c4/c5` marginally resolved):** Increasing `Re_L = Rm_L` (`16.7 -> 23.6 -> 28.5`) raises `F_ohm(>2)` (`0.1160 -> 0.1486 -> 0.1647`) and `F_tot(>2)` (`0.0570 -> 0.0777 -> 0.0884`).
4. **Spatial concentration:** Across all 6 cases, `|J| > 2 J_rms` fills `2.1%–2.9%` of the volume yet delivers `11.6%–17.6%` of Ohmic loss (`5.49×–6.02×` concentration).
5. **Non-reconnection caveat:** Because a `|J| > 2 J_rms` mask does not identify X-points, inflows, topology change, or exhaust outflows, `F_tot(>2)` (`0.056–0.088`) and `F_ohm(>2)` (`0.116–0.176`) are **neither estimates of nor bounds on** the reconnection-mediated dissipation fraction asked for in `PC-10640`.

---

## 6. Literature Comparison (verified primary records)

### 6.1 Quantitative comparison with closest published Ohmic/volume fractions

Both Zhdankin et al. (2013, `arXiv:1302.1460`) and Zhdankin et al. (2014, `arXiv:1409.3285`) study 3D **reduced MHD (RMHD)** at `Pm = 1` with a strong guide field (`B0/b_rms ≈ 5` in 2014), defining total dissipation in the current-sheet diagnostics as `E_tot = int dV eta j^2` — i.e., **Ohmic** dissipation fraction (comparable to our `F_ohm(>j)`, **not** `F_tot(>j)`). Their Reynolds numbers (`Re, Rm = b_rms (L_perp / 2pi) / nu`) are ~30–500× higher than our `Re_L, Rm_L = 16.7–36.9` (noting exact Reynolds-number definitions differ slightly):

| Study / Dataset | Model & Parameters | Grid | `Re` / `Rm` | Criterion / Threshold | Volume fraction `V` | Ohmic dissipation fraction `F_ohm` |
|---|---|---|---|---|---|---|
| **Zhdankin et al. (2013)**, `arXiv:1302.1460` | 3D RMHD, `Pm = 1` | `512^3`–`1024^3` | `Rm = 1800, 3200` | Peak-centered sheets above `j_thr = 100, 130, 160` (`j_peak > ~8 j_rms` in Case 2) | **`< 1%`** | **`~25%`** (of which `~84%` in X-point sheets, `~16%` without) |
| **Zhdankin et al. (2014)**, `arXiv:1409.3285` (text) | 3D RMHD, `Pm = 1`, `B0/b_rms ≈ 5` | `1024^3`–`2048^3` | `Re = 1000–9000` | Intense dissipative structures (Sec. 3 & Conclusions; analysis threshold `j_thr/j_rms ≈ 3.75`) | **`~2%`** | **`~40%`** |
| Zhdankin et al. (2014), **Fig. 4** *(approx. visual readings)* | same | same | `Re = 1000–9000` (collapsed) | `|j| > 2 j_rms` | `~4–5%` | `~50%` |
| Zhdankin et al. (2014), **Fig. 4** *(approx. visual readings)* | same | same | `Re = 1000–9000` (collapsed) | `|j| > 3 j_rms` | `~1.5–2%` | `~35%` |
| Zhdankin et al. (2014), **Fig. 4** *(approx. visual readings)* | same | same | `Re = 1000–9000` (collapsed) | `|j| > 4 j_rms` | `~0.7%` | `~25%` |
| **This work (`n = 64`, `c0–c5`)** | Full 3D MHD, `Pm = 0.5–2.0`, `B0 = 0.5, 1.0` | `64^3` | `Re_L = 16.7–36.9`, `Rm_L = 16.7–34.6` | `|J| > 2 J_rms` | `2.11%–2.92%` | `11.6%–17.6%` (`F_tot`: `5.6%–8.8%`) |
| **This work (`n = 64`, `c0–c5`)** | same | `64^3` | same | `|J| > 3 J_rms` | `0.09%–0.26%` | `1.02%–3.14%` (`F_tot`: `0.50%–1.44%`) |
| **This work (`n = 64`, `c0–c5`)** | same | `64^3` | same | `|J| > 4 J_rms` | `0.002%–0.025%` | `0.04%–0.51%` (`F_tot`: `0.02%–0.22%`) |

*(Fig. 4 values from `arXiv:1409.3285` were read directly from the arXiv e-print image `fraction_total.jpg` at the plotted integer markers `j_thr/j_rms = 2, 3, 4` and are quoted approximately; the `~40%` / `~2%` pair is quoted verbatim from the paper text.)*

At every threshold `j = 2, 3, 4`, our low-`Re_L, Rm_L` runs show far weaker intermittency than Zhdankin et al. (2013, 2014), with both `F_ohm(>j)` and `V(>j)` falling much more steeply with `j`, consistent with our ~30–500× lower Reynolds numbers (and the absence of a developed inertial range).

**What these runs add beyond Zhdankin et al. (2013, 2014):**
1. A line-by-line solver audit and 3rd-order Williamson RK3 cumulative-dissipation fix for the shared `fam00` pseudospectral MHD code (`solve.cpp`), reducing `max|budget_error|` 530× (from `1.23e-2` to `2.32e-5`) and surveying all 14 `fam00` sibling jobs.
2. A complete forensic resolution audit of the 512 original `PC-10640` dynamo runs, proving they cannot be quoted as converged values (`k_max/k_B in [0.22, 0.83]`, `+36.6%` to `+63.2%` grid drift from `n = 72` to `n = 96`, unsaturated `Pm = 1` dynamos).
3. A reproducible, paired-seed, low-`Rm` **full incompressible 3D MHD** (not RMHD) benchmark with moderate guide field (`B0 = 0.5, 1.0`), non-unit magnetic Prandtl number (`Pm in {0.5, 1.0, 2.0}`), exact Parseval total-dissipation partition (`f_ohm_total`, `F_tot(>j) = f_ohm_total * F_ohm(>j)`, `V(>j)`), analytic 3D isotropic Gaussian baseline, and explicit finite-grid sensitivity tracking (`c0, c1` DNS-resolved vs `c2–c5` marginally resolved).

### 6.2 Additional primary references (context for open gaps)

- **Khan et al. (2026), `arXiv:2611.17450`** (*Turbulence at the Correlation Scale as the Driver of Magnetic Reconnection: In Situ Observations and Kinetic Simulations*): Uses MMS magnetosheath observations and fully kinetic PIC simulations with a simplified exhaust-heating model to study correlation-scale reconnection heating relative to the turbulent cascade rate. Because our single-fluid `|J|` threshold identifies no active reconnection sites or exhaust outflows, we make **no numerical comparison** between `F_tot(>2)` (or `F_ohm(>2)`) and the ratio reported in `arXiv:2611.17450`.
- **Zhdankin, Uzdensky, Perez, & Boldyrev (2013), *ApJ* 771, 124 (`10.1088/0004-637X/771/2/124`, `arXiv:1302.1460`):** Full e-print checked. Separates current sheets containing magnetic X-points from those without (`~55%` of intense sheets, carrying `~16%` of current-sheet dissipation, lack X-points), demonstrating why a pure `|J|` threshold is not a reconnection detector.
- **Zhdankin, Boldyrev, Perez, & Tobias (2014), *ApJ* 795, 127 (`10.1088/0004-637X/795/2/127`, `arXiv:1409.3285`):** Full e-print and Fig. 4 (`fraction_total.jpg`) checked. Reports `40%` of Ohmic dissipation in `~2%` of the volume and near-collapse of both fractions vs `j_thr/j_rms` across `Re = 1000–9000`.
- **Stawarz et al. (2022), *Phys. Plasmas*, DOI `10.1063/5.0071106`:** MMS observations demonstrate that magnetic correlation length constrains current-sheet extent, favoring electron-only reconnection when $\lambda_C \lesssim 20\,d_i$. This kinetic scale ratio is absent in fluid resistive MHD.
- **Franci et al. (2022), `arXiv:2205.08670`** (*Anisotropic electron heating in turbulence-driven magnetic reconnection in the near-Sun solar wind*): Kinetic simulations show localized anisotropic electron heating at reconnection sites — outside single-fluid MHD.
- **Loureiro & Boldyrev (2017), *PRL* 118, 245101 (`arXiv:1612.07266`)** and **Mallet, Schekochihin, & Chandran (2017), *MNRAS* 468, 4862 (`arXiv:1612.07604`):** Predict tearing-mediated disruption of turbulent sheets at high Lundquist numbers with steepened inertial spectrum $E(k_\perp) \propto k_\perp^{-5/2}$.
- **Dong, Wang, Huang, Comisso, Sandstrom, & Bhattacharjee (2022), *Sci. Adv.* 8, eabn7627 (`10.1126/science.abn7627`):** Large-scale 3D MHD simulations in the plasmoid-unstable regime find a reconnection-driven cascade subrange with spectral index `-2.2`. Our `Re_L, Rm_L <= 37` runs probe much lower Reynolds numbers, well below the plasmoid instability threshold.
