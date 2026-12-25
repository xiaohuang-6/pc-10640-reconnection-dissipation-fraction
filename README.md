# PC-10640: Reconnection-Mediated Dissipation Fraction — Resistive-MHD Current-Sheet Proxy, RK3 Budget Fix & Forensic Audit

**Submission type:** Partial result (strictly scoped) for [`PC-10640`](https://github.com/OpenRSI-Foundation/physics-commons) (*Reconnection-mediated dissipation as a fraction of the turbulent energy cascade*).

> **Core scope statement:** A `|J| > 2 J_rms` current-density threshold mask identifies **no reconnecting current sheets** (no X-points or magnetic topology change) and **no coherent exhaust outflows**, so `F_tot(>2)` (and `F_ohm(>2)`) is **neither an estimate of nor a bound on** the reconnection-mediated dissipation fraction asked for in `PC-10640`.

## What this package establishes

1. **Exact solver audit of the shared `fam00` 3D pseudospectral MHD code (`solve.cpp.gz`):**
   - The core PDE discretization (Fourier projections, 2/3 dealiasing, exact `kz = 0` Hermitian symmetry, conservative quadratic momentum/induction fluxes, Williamson RK3 time stepping) is mathematically clean: `herm_max = 0.0`, `div u ~ 3e-16`, `div B ~ 2e-17`, Parseval errors `~ 1e-15`, and ideal-MHD energy drift scales as `O(dt^3)` (`7.980x` reduction on `dt -> dt/2`).
   - One numerical accuracy defect was found and fixed: cumulative dissipation integrals (`vis`, `res`, `fric`) used 1st-order forward Euler (giving `|budget_error| <= 1.23e-2` in the original 512-run ensemble). Upgrading them to matching 3rd-order Williamson RK3 in [`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz) reduces cumulative budget error to `<= 2.32e-5` at `n = 64` (**530× smaller**), with `8.43x` reduction on `dt -> dt/2`.
   - Two missing diagnostics were added in `solve_fixed.cpp.gz`: exact Parseval Ohmic dissipation share `f_ohm_total = eps_eta / (eps_nu + eps_eta + eps_drag)`, current-sheet volume fraction `V(|J| > j J_rms)`, and total-cascade fraction `F_tot(>j) = f_ohm_total * F_ohm(>j)` for `j in {2, 3, 4, 5}`, alongside spectral resolution diagnostics (`k_eta`, `k_B`, `k_max/k_eta`, `k_max/k_B`, `tail_k2Eu`, `tail_k2Eb`) and optional uniform guide field `B0 * zhat`.

2. **Forensic audit of the original 512-run zero-guide-field dynamo ensemble (`orig_results_0..3.json.gz`):**
   - All 512/512 runs completed (`failed = 0`, `reached_target = true`, `div_max <= 2.06e-15`), **but all 16 `(case, n)` groups are severely under-resolved** at the resistive scale (`k_max/k_eta in [0.61, 0.83]`, `k_max/k_B in [0.22, 0.83]`, `k^2 E_b(k_max)/max` up to `1.000`).
   - As a result, `F_ohm(>2 J_rms)` jumps by **`+36.6%` to `+63.2%`** between `n = 72` and `n = 96` (and `F_ohm(>3 J_rms)` by **`+102.6%` to `+374.3%`**), while `Pm = 1` dynamo runs (`case 0, 4`) remain unsaturated at `t = 35`.
   - Across `Pm = 1 -> 2 -> 4 -> 8` at fixed `k_max = 31` (`kf = 2, n = 96`), Galerkin truncation pile-up peaks at `k_max` and `F_ohm(>2)` decreases (`0.2545 -> 0.2294 -> 0.1922 -> 0.1579`) toward the exact 3D isotropic Gaussian baseline `[0.034788, 0.000057, 0, 0]`. *(A matched-parameter resolved study at `B0 = 0, nu = 0.005, Pm in {1,2,4,8}` has not been run, so no claim of a corrected sign reversal is made; see item 3.)*

3. **3D resistive-MHD `|J| > j J_rms` benchmark (`resolved_n48.json.gz`, `resolved_n64.json.gz`, 48 runs, `t in [8, 20]`):**
   - Six statistically steady Alfvénic MHD cases (`B0 in {0.5, 1.0}`, `kf in {2, 3}`, `Pm in {0.5, 1.0, 2.0}`, `Re_L in [16.7, 36.9]`, `Rm_L in [16.7, 34.6]`, 4 paired realizations per case). Filenames `resolved_n48.json.gz` / `resolved_n64.json.gz` are retained verbatim for immutable SHA-256 provenance.
   - **Resolution status by the solver-header criterion (`k_max*eta_K >= 1.5` and `k_max*eta_B >= 1.5`):**
     - **DNS-resolved at `n = 64` (`c0, c1` only):** `k_max*eta_K = k_max*eta_B = 1.61` (`>= 1.51` across all `t >= 8` samples), `tail_k2Eb in [0.0020, 0.0058]`, `n = 48 -> 64` drift in `F_ohm(>2)` of `+5.6%` (`c0`) and `+1.9%` (`c1`) — though `F_ohm(>3)` still shifts `+28.2%` and `+12.1%`.
     - **Marginally resolved at `n = 64` (`c2–c5`):** `c2` (`k_max*eta_B = 1.40`, `F_ohm(>2)` `+11.4%`), `c3` (`k_max*eta_K = 1.18`, `+3.2%`), `c4` (`k_max*eta_K = k_max*eta_B = 1.39`, `+12.3%`), `c5` (`k_max*eta_K = k_max*eta_B = 1.38`, `+7.8%`); `F_ohm(>3)` shifts `+14.8%` to `+48.1%`. At `n = 48`, **none** of `c0–c5` satisfy `>= 1.5` on both scales.
   - At `n = 64`, `|J| > 2 J_rms` regions occupy **`2.1%–2.9%` of the volume** and carry **`11.6%–17.6%` of Ohmic dissipation** (`5.49×–6.02×` spatial concentration) and **`5.6%–8.8%` of total dissipation** (`F_tot(>2)`), compared with the Gaussian baseline `F_ohm(>2) = 3.48%`, `V(>2) = 0.74%` (`J_kurtosis = 1.667`).
   - Between the two DNS-resolved cases (`c0 -> c1`), doubling the guide field (`B0: 0.5 -> 1.0`) lowers `F_ohm(>2)` (`0.1486 -> 0.1188`) and `F_tot(>2)` (`0.0777 -> 0.0561`). Within the marginally resolved `eps = 0.15, B0 = 0.5, kf = 2` subset (`c3 -> c4 -> c2`, `Pm = 0.5 -> 1.0 -> 2.0`), `F_ohm(>2)` increases empirically (`0.1302 -> 0.1647 -> 0.1758`), while both `nu` (`0.012 -> 0.015 -> 0.024`) and `eta` (`0.024 -> 0.015 -> 0.012`) vary simultaneously.
   - **Withdrawn claim (`"sign reversal corrected"`):** The original `B0 = 0` dynamo ensemble and the new `B0 = 0.5` ensemble differ simultaneously in `B0`, `Pm` range (`{1,2,4,8}` vs `{0.5,1,2}`), viscosity (`nu = 0.005` vs `0.012–0.024`), forcing rate (`eps = 0.25` vs `0.15`), and end time (`T = 35` vs `20`). Without a matched `(B0, Pm, nu)` resolution study, the earlier `"sign reversal corrected"` claim is **withdrawn**.
   - **Comparison with closest published Ohmic/volume fractions (and what these runs add):** In 3D RMHD at `Pm = 1` and much higher Reynolds numbers, **Zhdankin et al. (2013, `arXiv:1302.1460`, `Rm = 1800–3200`)** report current sheets occupying **`< 1%` of volume** with **`~25%` of Ohmic dissipation**, and **Zhdankin et al. (2014, `arXiv:1409.3285`, `Re = 1000–9000`)** report **`~40%` of Ohmic dissipation in `~2%` of volume** (and Fig. 4 plots both fractions vs. `j_thr/j_rms`: approx. `~50%` in `~4–5%` volume at `j = 2`, `~35%` in `~1.5–2%` at `3`, and `~25%` in `~0.7%` at `4`). Our low-`Re_L, Rm_L` (`16.7–36.9`) runs are strictly less intermittent at every threshold (`F_ohm(>2) = 11.6%–17.6%`, `V(>2) = 2.1%–2.9%`; `F_ohm(>3) = 1.0%–3.1%`, `V(>3) = 0.09%–0.26%`; `F_ohm(>4) = 0.04%–0.51%`, `V(>4) = 0.002%–0.025%`). What these runs add is (i) the `fam00` solver audit & 530× RK3 budget fix, (ii) the forensic audit of the 512 original `PC-10640` runs, and (iii) a reproducible low-`Rm` full-3D-MHD (not RMHD) benchmark with moderate `B0`, `Pm != 1`, paired seeds, exact Parseval total-dissipation partition (`f_ohm_total`, `F_tot(>j)`, `V(>j)`), and analytic Gaussian baseline.

## Scope limitations (what remains open)

This is strictly a **partial result** and does **not** solve the full posed problem `PC-10640`:
- A `|J| > j J_rms` threshold mask identifies **no active reconnecting sheets (X-points, inflows, topology change)** and **no coherent exhaust outflows**; therefore `F_tot(>2)` and `F_ohm(>2)` are **neither estimates of nor bounds on** the reconnection-mediated dissipation fraction requested by `PC-10640`.
- Collisional single-fluid incompressible resistive MHD omits kinetic scales (`d_i`, `d_e`, `rho_i`), the electron-only vs. ion-coupled reconnection transition (`lambda_C ~ 20 d_i`, Stawarz et al. 2022), and ion/electron heating partition.
- Only `c0` and `c1` meet the solver-header DNS criterion (`k_max*eta_K, k_max*eta_B >= 1.5`) at `n = 64`; `c2–c5` are marginally resolved, and `F_ohm(>3)` still shifts by `+12.1%` to `+48.1%` between `n = 48` and `n = 64` across all six cases.
- Our runs are at low `Re_L, Rm_L` (`16.7–36.9`), far below both Zhdankin et al. (`10^3–10^4`) and the plasmoid-unstable regime (`S ~ 10^4`, Loureiro & Boldyrev 2017; Mallet et al. 2017; Dong et al. 2022).

## Repository layout

- `verify.py` / `verify.sh`: pure Python stdlib verification suite (SHA-256 manifest, Gaussian baseline, full 512-run original audit, full 48-run `solve_fixed` invariants & resolution classification, `dt/2` and ideal-MHD RK3 tests, `summary.json` cross-check, 8 fail-closed tamper tests).
- `check_output.txt`: deterministic output of `./verify.sh` (verified byte-identical across 2 consecutive runs).
- `summary.json`: machine-readable summary of all original and `solve_fixed` ensemble statistics, resolution classification, and withdrawn claims.
- `proof.md`: complete mathematical, numerical, forensic, and literature analysis.
- `log.md`: chronological audit, revision, and verification log.
- `data/`: `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `resolved_n48.json.gz`, `resolved_n64.json.gz`, `dt_half_n48.json.gz`, `orig_probe_output.txt`, `selftest_output.txt`, `manifest.json`.

## Reproducing verification

```bash
./verify.sh
```

Requires only Python 3 standard library (no NumPy/SciPy needed). To recompile `data/solve_fixed.cpp.gz`:

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp solve_fixed.cpp $(pkg-config --cflags --libs fftw3) -lm -o solve_fixed
./solve_fixed selftest
```
