# PC-10640: Reconnection-Mediated Dissipation Fraction — Resolved Resistive-MHD Current-Sheet Proxy & Forensic Audit

**Submission type:** Partial result (strictly scoped) for [`PC-10640`](https://github.com/OpenRSI-Foundation/physics-commons) (*Reconnection-mediated dissipation as a fraction of the turbulent energy cascade*).

## What this package establishes

1. **Exact solver audit of the shared `fam00` 3D pseudospectral MHD code (`solve.cpp.gz`):**
   - The core PDE discretization (Fourier projections, 2/3 dealiasing, exact `kz = 0` Hermitian symmetry, conservative quadratic momentum/induction fluxes, Williamson RK3 time stepping) is mathematically clean: `herm_max = 0.0`, `div u ~ 3e-16`, `div B ~ 2e-17`, Parseval errors `~ 1e-15`, and ideal-MHD energy drift scales as `O(dt^3)` (`7.980x` reduction on `dt -> dt/2`).
   - One numerical accuracy defect was found and fixed: cumulative dissipation integrals (`vis`, `res`, `fric`) used 1st-order forward Euler (giving `|budget_error| <= 1.23e-2` in the original 512-run ensemble). Upgrading them to matching 3rd-order Williamson RK3 in [`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz) reduces cumulative budget error to `<= 2.32e-5` at `n = 64` (**530× smaller**), with `8.43x` reduction on `dt -> dt/2`.
   - Two missing diagnostics were added in `solve_fixed.cpp.gz`: exact Parseval Ohmic dissipation share `f_ohm_total = eps_eta / (eps_nu + eps_eta + eps_drag)`, current-sheet volume fraction `V(|J| > j J_rms)`, and total-cascade fraction `F_tot(>j) = f_ohm_total * F_ohm(>j)` for `j in {2, 3, 4, 5}`, alongside spectral resolution diagnostics (`k_eta`, `k_B`, `k_max/k_eta`, `k_max/k_B`, `tail_k2Eu`, `tail_k2Eb`) and optional uniform guide field `B0 * zhat`.

2. **Forensic audit of the original 512-run zero-guide-field dynamo ensemble (`orig_results_0..3.json.gz`):**
   - All 512/512 runs completed (`failed = 0`, `reached_target = true`, `div_max <= 2.06e-15`), **but all 16 `(case, n)` groups are severely under-resolved** at the resistive scale (`k_max/k_eta in [0.61, 0.83]`, `k_max/k_B in [0.22, 0.83]`, `k^2 E_b(k_max)/max` up to `1.000`).
   - As a result, `F_ohm(>2 J_rms)` jumps by **`+36.6%` to `+63.2%`** between `n = 72` and `n = 96` (and `F_ohm(>3 J_rms)` by **`+102.6%` to `+374.3%`**), while `Pm = 1` dynamo runs (`case 0, 4`) remain unsaturated at `t = 35`.
   - Worse, Galerkin truncation pile-up at `k_max` washes out current-sheet intermittency toward the exact 3D isotropic Gaussian baseline `[0.034788, 0.000057, 0, 0]`, producing a spurious *decreasing* trend of `F_ohm(>2)` with increasing `Pm` (`0.2545 -> 0.2294 -> 0.1922 -> 0.1579` at `kf = 2, n = 96`).

3. **DNS-resolved 3D resistive-MHD benchmark (`resolved_n48.json.gz`, `resolved_n64.json.gz`, 48 runs, `t in [8, 20]`):**
   - Six statistically steady Alfvénic MHD cases (`B0 in {0.5, 1.0}`, `kf in {2, 3}`, `Pm in {0.5, 1.0, 2.0}`, `Re_L in [16.7, 36.9]`, `Rm_L in [16.7, 34.6]`) with `k_max/k_eta in [1.18, 1.98]`, `k_max/k_B in [1.38, 1.67]`, and `tail_k2Eb in [0.0020, 0.0161]` at `n = 64` (4 paired realizations per case).
   - At `n = 64`, `|J| > 2 J_rms` regions occupy **`2.1%–2.9%` of the volume** yet carry **`11.6%–17.6%` of Ohmic dissipation** (`5.5×–6.0×` spatial concentration) and **`5.6%–8.8%` of total turbulent cascade dissipation** (`F_tot(>2)`), compared with the Gaussian baseline `F_ohm(>2) = 3.48%` (`J_kurtosis = 1.667`).
   - Once resolved, **`F_ohm(>2)` increases monotonically** with `Pm` (and `Rm_L` at fixed `eps = 0.15`: `0.1302 ± 0.0019 -> 0.1647 ± 0.0032 -> 0.1758 ± 0.0036` for `Rm_L = 18.5, 28.5, 34.6`) and with scale separation (`0.1160 -> 0.1486 -> 0.1647` as `Re_L = Rm_L: 16.7 -> 23.6 -> 28.5`), while doubling the guide field (`B0: 0.5 -> 1.0`) suppresses intermittency (`0.1486 -> 0.1188`).
   - Note the honest physics comparison: `F_ohm(>2)` (`0.116–0.176`) approaches — while `F_tot(>2)` (`0.056–0.088`) lies ~2–3× below — the `~1/5` (`~0.2`) direct reconnection heating-to-cascade ratio estimated in `arXiv:2611.17450` from MMS observations and kinetic PIC simulations.

## Scope limitations (what remains open)

This is strictly a **partial result** and does **not** solve the full posed problem `PC-010640`:
- Collisional single-fluid incompressible resistive MHD cannot distinguish active reconnecting sheets (X-points, inflows/outflows) from non-reconnecting current sheets (see Zhdankin et al. 2013, `arXiv:1302.1460`).
- No kinetic scales (`d_i`, `d_e`, `rho_i`), electron-only vs. ion-coupled reconnection transition (`lambda_C ~ 20 d_i`, Stawarz et al. 2022), or ion/electron heating partition are modeled.
- The resolved runs are low-to-moderate `Re_L, Rm_L` (`17–37`), well below the plasmoid-unstable regime (`S ~ 10^4`, Loureiro & Boldyrev 2017; Mallet et al. 2017; Dong et al. 2022).
- The `|J| > j J_rms` mask excludes coherent reconnection exhaust outflows outside the intense current layer.

## Repository layout

- `verify.py` / `verify.sh`: pure Python stdlib verification suite (SHA-256 manifest, Gaussian baseline, full 512-run original audit, full 48-run resolved invariants, `dt/2` and ideal-MHD RK3 tests, `summary.json` cross-check, 8 fail-closed tamper tests).
- `check_output.txt`: deterministic output of `./verify.sh` (verified byte-identical across 2 consecutive runs).
- `summary.json`: machine-readable summary of all original and resolved ensemble statistics.
- `proof.md`: complete mathematical, numerical, forensic, and literature analysis.
- `log.md`: chronological audit and verification log.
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
