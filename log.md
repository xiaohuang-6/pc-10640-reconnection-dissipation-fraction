# Audit & Verification Log: PC-10640

- Audited `PC-10640` source directory (4 shards, 512 runs, 14,336 samples, shared `solve.cpp` `14,881` bytes, `sha256: 098afe8ab631...`).
- Confirmed zero existing `xiaohuang-6` issues or repositories for `PC-10640` on GitHub.
- Performed line-by-line audit of `solve.cpp`: verified Fourier indexing, 2/3 dealiasing, `kz=0` Hermitian symmetry, solenoidal projections, Lorentz force / induction signs, Parseval identity, and Williamson RK3 coefficients.
- Verified core invariants via local C++ probe (`probe_invariants`): `herm = 0.0`, `div u = 3.24e-16`, `div B = 2.01e-17`, Parseval `1.5e-15–5.3e-15`, ideal-MHD RK3 energy error ratio `7.980x` on `dt/2`.
- Audited all 512 original runs: `failed = 0`, `reached_target = 512/512`, `div_max <= 2.06e-15`, `max|budget_err| = 1.23e-2` (1st-order Euler dissipation quadrature), **severe resistive under-resolution** across all 16 `(case, n)` groups (`kmax/k_eta in [0.61, 0.83]`, `kmax/k_B in [0.22, 0.83]`, `F_ohm(>2)` jumps `+36.6%` to `+63.2%` and `F_ohm(>3)` jumps `+102.6%` to `+374.3%` from `n=72` to `n=96`, spurious decrease with `Pm` due to spectral pile-up at `kmax`, unsaturated dynamo at `Pm=1`).
- Audited all 14 `fam00` sibling jobs: identical `solve.cpp`, `failed = 0` everywhere, `108/512` wall-clock truncations in `PC-11887`, systematic under-resolution in MHD and low-`nu` jobs.
- Authored `solve_fixed.cpp`: upgraded `(vis, res, fric)` to matching 3rd-order Williamson RK3, added exact Parseval `eps_nu, eps_eta, f_ohm_total, f_ohm_diss, V_frac_2345, F_tot_2345, J_kurtosis_ratio, herm_max, parseval_J, parseval_w, k_eta, k_B, tail_k2Eu, tail_k2Eb`, and optional guide field `B0`.
- Verified `solve_fixed selftest`: ideal-MHD `B0 = 1.0` RK3 ratio `7.994x` on `dt/2`; forced `kf = 5, t = 5.0` budget error reduced `18.3x` at `maxdt = 0.0125`.
- Executed resolved paired-seed ensembles: `resolved_n48` (24 runs, 143.5 s), `dt_half_n48` (1 run, 85.6 s, `budget_err` ratio `8.433x`), `resolved_n64` (24 runs, 565.4 s, `max_herm = 0.0`, `max|budget_err| = 2.32e-5`, `tail_k2Eb in [0.0020, 0.0161]`).
- Built pure-stdlib `verify.py` / `verify.sh`, `data/manifest.json`, `summary.json`, `README.md`, `proof.md`.
- Verified primary literature records via web search: `arXiv:2611.17450`, `arXiv:2205.08670`, `10.1063/5.0071106`, `arXiv:1302.1460`, `arXiv:1612.07266`, `arXiv:1612.07604`, `10.1126/science.abn7627`.
