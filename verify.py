#!/usr/bin/env python3
"""Pure-stdlib verification suite for PC-10640 partial-result submission.

Checks:
  1. SHA-256 integrity of all files in data/manifest.json.
  2. Exact analytical 3D isotropic Gaussian current-density baseline (chi^2_3 / chi^2_5).
  3. Full forensic audit of all 512 original runs (orig_results_0..3.json.gz):
     completeness, finiteness, div_max, spectral-sum energy consistency, cumulative
     budget closure, severe resistive under-resolution (k_max/k_eta < 1, k_max/k_B < 1),
     large n=72->n=96 grid drift, and decrease of F_ohm(>2) with Pm under severe spectral pile-up.
  4. Full verification of all 48 solve_fixed.cpp runs (n=48 and n=64; by the solver-header
     criterion k_max*eta_K >= 1.5 and k_max*eta_B >= 1.5, only c0 and c1 are DNS-resolved
     at n=64 while c2-c5 are marginally resolved) plus dt/2 convergence run: exact kz=0
     Hermitian symmetry, div u = div B = 0, exact Parseval checks for J and omega, RK3
     budget closure, F_tot = f_ohm * F_ohm, threshold nesting monotonicity, non-Gaussian
     intermittency, spatial concentration, and n=48->n=64 grid shifts.
  5. Verification of C++ selftest/probe outputs (ideal-MHD RK3 3rd-order ratio ~8x).
  6. Cross-check of all recomputed ensemble numbers against summary.json.
  7. Eight fail-closed tamper tests perturbing real observables.
"""

import gzip
import hashlib
import json
import math
import os
import re
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz_json(name):
    with gzip.open(os.path.join(DATA, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def mean(xs):
    return sum(xs) / len(xs)


def se(xs):
    if len(xs) < 2:
        return 0.0
    return statistics.stdev(xs) / math.sqrt(len(xs))


def gaussian_chi2_3_upper(c):
    """P(chi^2_3 > c) for c >= 0."""
    return math.erfc(math.sqrt(c / 2.0)) + math.sqrt(2.0 * c / math.pi) * math.exp(-c / 2.0)


def gaussian_chi2_5_upper(c):
    """E[u 1_{u>c}] / E[u] = P(chi^2_5 > c) for u ~ chi^2_3."""
    return gaussian_chi2_3_upper(c) + math.sqrt(2.0 * c / math.pi) * (c / 3.0) * math.exp(-c / 2.0)


def check_manifest():
    mpath = os.path.join(DATA, "manifest.json")
    assert os.path.isfile(mpath), "Missing data/manifest.json"
    with open(mpath, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    for entry in manifest["files"]:
        fp = os.path.join(DATA, entry["name"])
        assert os.path.isfile(fp), f"Missing data file: {entry['name']}"
        actual_bytes = os.path.getsize(fp)
        actual_sha = sha256_file(fp)
        assert actual_bytes == entry["bytes"], f"Size mismatch for {entry['name']}: {actual_bytes} != {entry['bytes']}"
        assert actual_sha == entry["sha256"], f"SHA-256 mismatch for {entry['name']}"
    return len(manifest["files"])


def check_orig_shards(orig_data):
    """Validate physical invariants and resolution audit on all 512 original runs."""
    total_runs = 0
    total_samples = 0
    max_div = 0.0
    max_spec_err = 0.0
    max_budget_diff = 0.0
    max_rel_berr = 0.0
    by_key = {}

    for task, d in enumerate(orig_data):
        assert d["problem"] == "PC-10640", f"Unexpected problem in shard {task}"
        assert d["failed"] == 0, f"Failed runs in shard {task}: {d['failed']}"
        assert len(d["cases"]) == 128, f"Expected 128 cases in shard {task}, got {len(d['cases'])}"
        for c in d["cases"]:
            assert not c.get("failed", False), "Found failed case"
            assert c["reached_target"] is True, f"Truncated case {c['case']} n={c['n']}"
            assert len(c["samples"]) == 28, f"Expected 28 samples, got {len(c['samples'])}"
            total_runs += 1
            key = (c["case"], c["n"])
            by_key.setdefault(key, []).append(c)
            for s in c["samples"]:
                total_samples += 1
                for k in ("t", "Ek", "Eb", "Ep", "div_max", "input", "viscous", "ohmic", "drag", "anisotropic", "budget_error"):
                    v = s[k]
                    assert math.isfinite(v), f"Non-finite {k} in orig case {c['case']}"
                assert s["Ep"] == 0.0 and s["anisotropic"] == 0.0, "Unexpected Ep/anisotropic in PC-10640"
                assert s["div_max"] < 1e-14, f"div_max too large: {s['div_max']}"
                max_div = max(max_div, s["div_max"])

                su = sum(s["Eu_k"])
                sb = sum(s["Eb_k"])
                spec_err = max(abs(su - s["Ek"]), abs(sb - s["Eb"]))
                assert spec_err < 1e-6, f"Spectral sum mismatch: {spec_err}"
                max_spec_err = max(max_spec_err, spec_err)

                lhs = s["Ek"] + s["Eb"] + s["Ep"] - c["initial"] - s["input"] + s["viscous"] + s["ohmic"] + s["drag"] + s["anisotropic"]
                bdiff = abs(lhs - s["budget_error"])
                assert bdiff < 1e-6, f"Budget identity mismatch: {bdiff}"
                max_budget_diff = max(max_budget_diff, bdiff)
                if s["input"] > 0:
                    max_rel_berr = max(max_rel_berr, abs(s["budget_error"]) / s["input"])

                r = s["ohmic_fraction_above_2_3_4_5_Jrms"]
                assert len(r) == 4, "Expected 4 threshold fractions"
                for val in r:
                    assert math.isfinite(val) and 0.0 <= val <= 1.0, f"Invalid fraction: {val}"
                assert r[0] + 1e-12 >= r[1] and r[1] + 1e-12 >= r[2] and r[2] + 1e-12 >= r[3], \
                    f"Threshold monotonicity violated: {r}"

    assert total_runs == 512 and total_samples == 512 * 28
    assert len(by_key) == 16, f"Expected 16 (case, n) groups, got {len(by_key)}"

    stats = {}
    for (ci, ngrid), cs in sorted(by_key.items()):
        assert len(cs) == 32
        c0 = cs[0]
        nu, eta, kf = c0["nu"], c0["eta"], c0["kf"]
        Pm = nu / eta
        kmax = ngrid // 3 - 1
        # Last 10 samples (t in [23.75, 35.0])
        f_reps = [[], [], [], []]
        vr_l, rr_l, dr_l, ir_l, ek_l, eb_l, keta_l, kB_l, tail_b_l, tail_u_l = [[] for _ in range(10)]
        eb_t10, eb_t35, ber_l = [], [], []
        for c in cs:
            ss = c["samples"]
            last10 = ss[-10:]
            for j in range(4):
                f_reps[j].append(mean([s["ohmic_fraction_above_2_3_4_5_Jrms"][j] for s in last10]))
            ek_l.append(mean([s["Ek"] for s in last10]))
            eb_l.append(mean([s["Eb"] for s in last10]))
            s_a, s_b = ss[-11], ss[-1]
            dt_ab = s_b["t"] - s_a["t"]
            vr = (s_b["viscous"] - s_a["viscous"]) / dt_ab
            rr = (s_b["ohmic"] - s_a["ohmic"]) / dt_ab
            dr = (s_b["drag"] - s_a["drag"]) / dt_ab
            ir = (s_b["input"] - s_a["input"]) / dt_ab
            vr_l.append(vr); rr_l.append(rr); dr_l.append(dr); ir_l.append(ir)
            eps_diss = vr + rr
            keta_l.append((eps_diss / nu**3) ** 0.25)
            kB_l.append((eps_diss / (nu * eta**2)) ** 0.25)
            ebk = s_b["Eb_k"]; euk = s_b["Eu_k"]
            max_k2eb = max(k * k * ebk[k] for k in range(1, kmax + 1))
            max_k2eu = max(k * k * euk[k] for k in range(1, kmax + 1))
            tail_b_l.append((kmax * kmax * ebk[kmax]) / max(max_k2eb, 1e-50))
            tail_u_l.append((kmax * kmax * euk[kmax]) / max(max_k2eu, 1e-50))
            eb_t10.append(ss[7]["Eb"]); eb_t35.append(ss[-1]["Eb"])
            ber_l.append(ss[-1]["budget_error"])

        keta = mean(keta_l); kB = mean(kB_l)
        assert kmax / keta < 1.0, f"Expected orig case {ci} n={ngrid} to be under-resolved vs k_eta"
        assert kmax / kB < 1.0, f"Expected orig case {ci} n={ngrid} to be under-resolved vs k_B"
        stats[f"c{ci}_n{ngrid}"] = {
            "case": ci, "n": ngrid, "kmax": kmax, "kf": kf, "nu": nu, "eta": eta, "Pm": Pm,
            "Ek": mean(ek_l), "Eb": mean(eb_l),
            "Eb_t10": mean(eb_t10), "Eb_t35": mean(eb_t35),
            "eps_in": mean(ir_l), "eps_nu": mean(vr_l), "eps_eta": mean(rr_l), "eps_drag": mean(dr_l),
            "f_ohm_total": mean(rr_l) / (mean(vr_l) + mean(rr_l) + mean(dr_l)),
            "F_ohm_mean": [mean(f_reps[j]) for j in range(4)],
            "F_ohm_se": [se(f_reps[j]) for j in range(4)],
            "k_eta": keta, "k_B": kB,
            "kmax_over_keta": kmax / keta, "kmax_over_kB": kmax / kB,
            "tail_k2Eu_kmax": mean(tail_u_l), "tail_k2Eb_kmax": mean(tail_b_l),
            "mean_budget_error_end": mean(ber_l),
            "max_abs_budget_error_end": max(abs(x) for x in ber_l),
        }

    # Verify severe n=72 -> n=96 non-convergence on every case
    min_jump_f2 = min(
        (stats[f"c{ci}_n96"]["F_ohm_mean"][0] / stats[f"c{ci}_n72"]["F_ohm_mean"][0]) - 1.0
        for ci in range(8)
    )
    assert min_jump_f2 > 0.30, f"Expected >30% grid jump on F_ohm(>2), got {min_jump_f2}"
    # Verify decrease of F_ohm(>2) with Pm at n=96 in the under-resolved original ensemble
    for base_ci in (0, 4):
        seq = [stats[f"c{base_ci + u}_n96"]["F_ohm_mean"][0] for u in range(4)]
        assert seq[0] > seq[1] > seq[2] > seq[3], f"Expected monotone decrease with Pm: {seq}"

    # Verify incomplete dynamo saturation at Pm=1 (case 0 and case 4)
    assert stats["c0_n96"]["Eb_t35"] > 5.0 * stats["c0_n96"]["Eb_t10"]
    assert stats["c4_n96"]["Eb_t35"] > 3.0 * stats["c4_n96"]["Eb_t10"]

    return {
        "total_runs": total_runs,
        "total_samples": total_samples,
        "max_div": max_div,
        "max_spec_err": max_spec_err,
        "max_budget_diff": max_budget_diff,
        "max_rel_berr": max_rel_berr,
        "min_jump_f2_72_to_96": min_jump_f2,
        "stats": stats,
    }


def check_resolved_dataset(data, label, gauss_F, expected_runs, t_avg_min=7.99):
    """Validate all invariants and ensemble averages for solve_fixed.cpp dataset."""
    assert data["problem"] == "PC-10640"
    assert data["failed"] == 0, f"Failed runs in {label}"
    assert len(data["cases"]) == expected_runs, f"Expected {expected_runs} runs in {label}, got {len(data['cases'])}"

    max_herm = max_divu = max_divb = max_pJ = max_pw = 0.0
    max_bdiff = max_abs_berr = max_ftot_diff = max_fohm_diff = max_spec_err = 0.0
    by_cid = {}

    for c in data["cases"]:
        assert not c.get("failed", False)
        assert c["reached_target"] is True
        by_cid.setdefault(c["case_id"], []).append(c)
        for s in c["samples"]:
            for key in ("t", "Ek", "Eb", "eps_nu", "eps_eta", "eps_drag", "f_ohm_total",
                        "f_ohm_diss", "J_rms", "omega_rms", "J_kurtosis_ratio",
                        "input", "viscous", "ohmic", "drag", "budget_error",
                        "divu_max", "divb_max", "herm_max", "parseval_J", "parseval_w"):
                assert math.isfinite(s[key]), f"Non-finite {key} in {label}"
            assert s["herm_max"] < 1e-14, f"Hermitian symmetry error too large: {s['herm_max']}"
            assert s["divu_max"] < 1e-13, f"divu_max too large: {s['divu_max']}"
            assert s["divb_max"] < 1e-13, f"divb_max too large: {s['divb_max']}"
            assert s["parseval_J"] < 1e-12, f"parseval_J too large: {s['parseval_J']}"
            assert s["parseval_w"] < 1e-12, f"parseval_w too large: {s['parseval_w']}"
            max_herm = max(max_herm, s["herm_max"])
            max_divu = max(max_divu, s["divu_max"])
            max_divb = max(max_divb, s["divb_max"])
            max_pJ = max(max_pJ, s["parseval_J"])
            max_pw = max(max_pw, s["parseval_w"])

            su = sum(s["Eu_k"]); sb = sum(s["Eb_k"])
            du_corner = s["Ek"] - su
            db_corner = s["Eb"] - sb
            assert -1e-7 <= du_corner <= 1e-3, f"Velocity spectrum tail out of bounds: {du_corner}"
            assert -1e-7 <= db_corner <= 1e-3, f"Magnetic spectrum tail out of bounds: {db_corner}"
            max_spec_err = max(max_spec_err, abs(du_corner), abs(db_corner))

            # Exact dissipation partition identities
            eps_tot = s["eps_nu"] + s["eps_eta"] + s["eps_drag"]
            eps_diss = s["eps_nu"] + s["eps_eta"]
            fd1 = abs(s["f_ohm_total"] - s["eps_eta"] / eps_tot)
            fd2 = abs(s["f_ohm_diss"] - s["eps_eta"] / eps_diss)
            assert max(fd1, fd2) < 1e-7, f"f_ohm identity mismatch: {fd1}, {fd2}"
            max_fohm_diff = max(max_fohm_diff, fd1, fd2)

            Fo = s["F_ohm_2345"]; Vf = s["V_frac_2345"]; Ft = s["F_tot_2345"]
            assert len(Fo) == 4 and len(Vf) == 4 and len(Ft) == 4
            for k in range(4):
                assert 0.0 <= Fo[k] <= 1.0 and 0.0 <= Vf[k] <= 1.0 and 0.0 <= Ft[k] <= 1.0
                ftd = abs(Ft[k] - s["f_ohm_total"] * Fo[k])
                assert ftd < 1e-7, f"F_tot identity mismatch at k={k}: {ftd}"
                max_ftot_diff = max(max_ftot_diff, ftd)
            for k in range(3):
                assert Fo[k] + 1e-12 >= Fo[k + 1], f"F_ohm not monotone: {Fo}"
                assert Vf[k] + 1e-12 >= Vf[k + 1], f"V_frac not monotone: {Vf}"
                assert Ft[k] + 1e-12 >= Ft[k + 1], f"F_tot not monotone: {Ft}"

            # Cumulative energy budget closure
            lhs = s["Ek"] + s["Eb"] - c["initial"] - s["input"] + s["viscous"] + s["ohmic"] + s["drag"]
            bd = abs(lhs - s["budget_error"])
            assert bd < 1e-7, f"Budget closure error: {bd}"
            assert abs(s["budget_error"]) < 1e-4, f"RK3 budget_error unexpectedly large: {s['budget_error']}"
            max_bdiff = max(max_bdiff, bd)
            max_abs_berr = max(max_abs_berr, abs(s["budget_error"]))

    stats = {}
    for cid in sorted(by_cid):
        cs = by_cid[cid]
        c0 = cs[0]
        Ek_r, Eb_r, fo_r, fd_r, jk_r, kk_r, kb_r, tu_r, tb_r, be_r = [[] for _ in range(10)]
        Fo_r = [[] for _ in range(4)]
        Vf_r = [[] for _ in range(4)]
        Ft_r = [[] for _ in range(4)]
        ReL_r, RmL_r = [], []
        for c in cs:
            ss = [s for s in c["samples"] if s["t"] >= t_avg_min]
            assert len(ss) >= 10, f"Too few averaging samples in {label} c{cid}"
            Ek_r.append(mean([s["Ek"] for s in ss]))
            Eb_r.append(mean([s["Eb"] for s in ss]))
            fo_r.append(mean([s["f_ohm_total"] for s in ss]))
            fd_r.append(mean([s["f_ohm_diss"] for s in ss]))
            jk_r.append(mean([s["J_kurtosis_ratio"] for s in ss]))
            kk_r.append(mean([s["kmax_over_keta"] for s in ss]))
            kb_r.append(mean([s["kmax_over_kB"] for s in ss]))
            tu_r.append(mean([s["tail_k2Eu"] for s in ss]))
            tb_r.append(mean([s["tail_k2Eb"] for s in ss]))
            be_r.append(c["samples"][-1]["budget_error"])
            for k in range(4):
                Fo_r[k].append(mean([s["F_ohm_2345"][k] for s in ss]))
                Vf_r[k].append(mean([s["V_frac_2345"][k] for s in ss]))
                Ft_r[k].append(mean([s["F_tot_2345"][k] for s in ss]))
            # Integral scale L = (3 pi / 4) sum (E_u(k)/k) / sum E_u(k)
            euk = [mean([s["Eu_k"][k] for s in ss]) for k in range(len(ss[0]["Eu_k"]))]
            E_u = sum(euk)
            urms = math.sqrt(2.0 * E_u / 3.0)
            L_int = (3.0 * math.pi / 4.0) * sum(euk[k] / k for k in range(1, len(euk))) / E_u
            ReL_r.append(urms * L_int / c["nu"])
            RmL_r.append(urms * L_int / c["eta"])

        Fo_m = [mean(Fo_r[k]) for k in range(4)]
        Vf_m = [mean(Vf_r[k]) for k in range(4)]
        Ft_m = [mean(Ft_r[k]) for k in range(4)]
        jk_m = mean(jk_r)
        conc2 = Fo_m[0] / max(Vf_m[0], 1e-30)
        assert jk_m > 5.0 / 3.0, f"Expected non-Gaussian J kurtosis > 5/3, got {jk_m}"
        assert Fo_m[0] > 2.5 * gauss_F[0], f"Expected F_ohm(>2) > 2.5x Gaussian, got {Fo_m[0]}"
        assert Fo_m[1] > 50.0 * gauss_F[1], f"Expected F_ohm(>3) > 50x Gaussian, got {Fo_m[1]}"
        assert conc2 > 4.0, f"Expected spatial concentration > 4x, got {conc2}"

        stats[f"c{cid}"] = {
            "case_id": cid, "n": c0["n"], "kmax": c0["kmax"], "reps": len(cs),
            "kf": c0["kf"], "nu": c0["nu"], "eta": c0["eta"], "Pm": c0["Pm"],
            "eps": c0["eps"], "B0": c0["B0"],
            "Ek": mean(Ek_r), "Eb": mean(Eb_r),
            "Re_L": mean(ReL_r), "Rm_L": mean(RmL_r),
            "f_ohm_total": mean(fo_r), "f_ohm_total_se": se(fo_r),
            "f_ohm_diss": mean(fd_r),
            "J_kurtosis_ratio": jk_m, "J_kurtosis_se": se(jk_r),
            "F_ohm_mean": Fo_m, "F_ohm_se": [se(Fo_r[k]) for k in range(4)],
            "V_frac_mean": Vf_m, "V_frac_se": [se(Vf_r[k]) for k in range(4)],
            "F_tot_mean": Ft_m, "F_tot_se": [se(Ft_r[k]) for k in range(4)],
            "concentration_2Jrms": conc2,
            "kmax_over_keta": mean(kk_r), "kmax_over_kB": mean(kb_r),
            "tail_k2Eu": mean(tu_r), "tail_k2Eb": mean(tb_r),
            "max_abs_budget_error": max(abs(x) for x in be_r),
        }

    return {
        "max_herm": max_herm, "max_divu": max_divu, "max_divb": max_divb,
        "max_pJ": max_pJ, "max_pw": max_pw, "max_spec_err": max_spec_err,
        "max_fohm_diff": max_fohm_diff, "max_ftot_diff": max_ftot_diff,
        "max_bdiff": max_bdiff, "max_abs_berr": max_abs_berr,
        "stats": stats,
    }


def check_text_logs():
    st_path = os.path.join(DATA, "selftest_output.txt")
    pr_path = os.path.join(DATA, "orig_probe_output.txt")
    txt_s = open(st_path, "r", encoding="utf-8").read()
    txt_p = open(pr_path, "r", encoding="utf-8").read()

    m1 = re.search(r"ideal_B0 dt=1\.0000e-02 dE/E0=([+-]?[0-9.eE+-]+)", txt_s)
    m2 = re.search(r"ideal_B0 dt=5\.0000e-03 dE/E0=([+-]?[0-9.eE+-]+)", txt_s)
    assert m1 and m2, "Missing ideal_B0 lines in selftest_output.txt"
    ratio_b0 = abs(float(m1.group(1))) / abs(float(m2.group(1)))
    assert 7.5 <= ratio_b0 <= 8.5, f"Unexpected RK3 order ratio (B0=1): {ratio_b0}"

    o1 = re.search(r"ideal_MHD dt=0\.01:.*dE/E0=([+-]?[0-9.eE+-]+)", txt_p)
    o2 = re.search(r"ideal_MHD dt=0\.005:.*dE/E0=([+-]?[0-9.eE+-]+)", txt_p)
    assert o1 and o2, "Missing ideal_MHD lines in orig_probe_output.txt"
    ratio_orig = abs(float(o1.group(1))) / abs(float(o2.group(1)))
    assert 7.5 <= ratio_orig <= 8.5, f"Unexpected RK3 order ratio (orig): {ratio_orig}"

    return ratio_orig, ratio_b0


def deep_copy_json(obj):
    return json.loads(json.dumps(obj))


def run_tamper_tests(orig_data, n64_data, gauss_F):
    """Eight fail-closed tamper tests perturbing real observables."""
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except AssertionError:
            tests.append((name, "PASS (caught)"))
            return
        raise RuntimeError(f"Tamper test '{name}' FAILED to raise AssertionError!")

    # 1. Perturb F_tot_2345[0]
    t1 = deep_copy_json(n64_data)
    t1["cases"][0]["samples"][-1]["F_tot_2345"][0] += 0.01
    expect_fail("F_tot_identity_tamper", lambda: check_resolved_dataset(t1, "t1", gauss_F, len(t1["cases"])))

    # 2. Perturb f_ohm_total
    t2 = deep_copy_json(n64_data)
    t2["cases"][0]["samples"][-1]["f_ohm_total"] += 0.01
    expect_fail("f_ohm_partition_tamper", lambda: check_resolved_dataset(t2, "t2", gauss_F, len(t2["cases"])))

    # 3. Perturb budget_error
    t3 = deep_copy_json(n64_data)
    t3["cases"][0]["samples"][-1]["budget_error"] += 1e-4
    expect_fail("budget_closure_tamper", lambda: check_resolved_dataset(t3, "t3", gauss_F, len(t3["cases"])))

    # 4. Perturb divb_max
    t4 = deep_copy_json(n64_data)
    t4["cases"][0]["samples"][-1]["divb_max"] = 1e-6
    expect_fail("divb_invariant_tamper", lambda: check_resolved_dataset(t4, "t4", gauss_F, len(t4["cases"])))

    # 5. Perturb parseval_J
    t5 = deep_copy_json(n64_data)
    t5["cases"][0]["samples"][-1]["parseval_J"] = 1e-6
    expect_fail("parseval_J_tamper", lambda: check_resolved_dataset(t5, "t5", gauss_F, len(t5["cases"])))

    # 6. Perturb Ek in orig_results_0 (breaks sum(Eu_k) == Ek)
    t6 = [deep_copy_json(orig_data[0])] + orig_data[1:]
    t6[0]["cases"][0]["samples"][-1]["Ek"] += 0.01
    expect_fail("orig_spectral_sum_tamper", lambda: check_orig_shards(t6))

    # 7. Violate threshold nesting monotonicity F_ohm(>3) > F_ohm(>2)
    t7 = deep_copy_json(n64_data)
    t7["cases"][0]["samples"][-1]["F_ohm_2345"][1] = t7["cases"][0]["samples"][-1]["F_ohm_2345"][0] + 0.05
    expect_fail("threshold_monotonicity_tamper", lambda: check_resolved_dataset(t7, "t7", gauss_F, len(t7["cases"])))

    # 8. Perturb herm_max on kz=0
    t8 = deep_copy_json(n64_data)
    t8["cases"][0]["samples"][-1]["herm_max"] = 1e-6
    expect_fail("hermitian_symmetry_tamper", lambda: check_resolved_dataset(t8, "t8", gauss_F, len(t8["cases"])))

    return tests


def main():
    n_files = check_manifest()
    gauss_F = [gaussian_chi2_5_upper(3.0 * j * j) for j in (2, 3, 4, 5)]
    gauss_V = [gaussian_chi2_3_upper(3.0 * j * j) for j in (2, 3, 4, 5)]

    orig_data = [load_gz_json(f"orig_results_{i}.json.gz") for i in range(4)]
    n48_data = load_gz_json("resolved_n48.json.gz")
    n64_data = load_gz_json("resolved_n64.json.gz")
    dth_data = load_gz_json("dt_half_n48.json.gz")

    orig_res = check_orig_shards(orig_data)
    r48 = check_resolved_dataset(n48_data, "resolved_n48", gauss_F, 24)
    r64 = check_resolved_dataset(n64_data, "resolved_n64", gauss_F, 24)
    rdh = check_resolved_dataset(dth_data, "dt_half_n48", gauss_F, 1)

    # Verify dt/2 RK3 budget convergence on case 0, rep 0, n=48
    c0_dt = [c for c in n48_data["cases"] if c["case_id"] == 0 and c["rep"] == 0][0]
    c0_dh = dth_data["cases"][0]
    be_dt = abs(c0_dt["samples"][-1]["budget_error"])
    be_dh = abs(c0_dh["samples"][-1]["budget_error"])
    dt_ratio = be_dt / be_dh
    assert dt_ratio > 4.0, f"Expected >4x budget error reduction on dt/2, got {dt_ratio}"

    ratio_orig, ratio_b0 = check_text_logs()

    # Classify n=64 runs by solver-header criterion: k_max*eta_K >= 1.5 and k_max*eta_B >= 1.5
    res_class_n64 = {}
    for cid in range(6):
        b = r64["stats"][f"c{cid}"]
        ok = (b["kmax_over_keta"] >= 1.5) and (b["kmax_over_kB"] >= 1.5)
        res_class_n64[f"c{cid}"] = "DNS-resolved" if ok else "marginally_resolved"
    dns_resolved_ids = [cid for cid in range(6) if res_class_n64[f"c{cid}"] == "DNS-resolved"]
    assert dns_resolved_ids == [0, 1], f"Unexpected DNS-resolved case list: {dns_resolved_ids}"
    # Verify no n=48 case meets both >= 1.5 resolution criteria
    for cid in range(6):
        a = r48["stats"][f"c{cid}"]
        assert not (a["kmax_over_keta"] >= 1.5 and a["kmax_over_kB"] >= 1.5), \
            f"Unexpectedly resolved n=48 case c{cid}"

    # Cross-check summary.json
    with open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8") as f:
        summ = json.load(f)
    for k, v in orig_res["stats"].items():
        sv = summ["original_underresolved_audit"][k]
        assert abs(sv["F_ohm_mean"][0] - v["F_ohm_mean"][0]) < 1e-6
        assert abs(sv["kmax_over_kB"] - v["kmax_over_kB"]) < 1e-5
    for k, v in r64["stats"].items():
        sv = summ["resolved_n64"][k]
        assert abs(sv["F_ohm_mean"][0] - v["F_ohm_mean"][0]) < 1e-6
        assert abs(sv["F_tot_mean"][0] - v["F_tot_mean"][0]) < 1e-6
        assert abs(sv["f_ohm_total"] - v["f_ohm_total"]) < 1e-6
        assert summ["resolution_classification_n64"]["cases"][k] == res_class_n64[k]
    for k, v in r48["stats"].items():
        sv = summ["resolved_n48"][k]
        assert abs(sv["F_ohm_mean"][0] - v["F_ohm_mean"][0]) < 1e-6

    tamper = run_tamper_tests(orig_data, n64_data, gauss_F)

    # Deterministic, concise verification report
    print("PC-10640 VERIFICATION REPORT")
    print("=" * 72)
    print(f"Manifest SHA-256 checks: {n_files}/{n_files} PASSED")
    print(f"Gaussian 3D isotropic baseline F_ohm(>2,3,4,5 Jrms): {[round(x, 6) for x in gauss_F]}")
    print(f"Gaussian 3D isotropic baseline V_frac(>2,3,4,5 Jrms): {[round(x, 6) for x in gauss_V]}")
    print(f"Gaussian <|J|^4>/<|J|^2>^2: {5.0/3.0:.6f}")
    print(f"Ideal-MHD RK3 energy-error ratio on dt/2: orig={ratio_orig:.3f}x, fixed_B0={ratio_b0:.3f}x")
    print(f"Forced RK3 budget-error ratio on dt/2 (c0 n=48): {be_dt:.3e} / {be_dh:.3e} = {dt_ratio:.3f}x")
    print("-" * 72)
    print(f"Original shards (512 runs, {orig_res['total_samples']} samples): "
          f"max_div={orig_res['max_div']:.2e}, max_spec_err={orig_res['max_spec_err']:.2e}, "
          f"max_bdiff={orig_res['max_budget_diff']:.2e}, max_rel_berr={orig_res['max_rel_berr']:.2e}")
    print(f"Original under-resolution: ALL 16 (case,n) groups have kmax/keta<1 and kmax/kB<1; "
          f"min n=72->96 F_ohm(>2) jump=+{100.0*orig_res['min_jump_f2_72_to_96']:.1f}%")
    for ci in range(8):
        s72 = orig_res["stats"][f"c{ci}_n72"]
        s96 = orig_res["stats"][f"c{ci}_n96"]
        jmp = 100.0 * (s96["F_ohm_mean"][0] / s72["F_ohm_mean"][0] - 1.0)
        print(f"  orig c{ci} (kf={s96['kf']:.0f}, Pm={s96['Pm']:.0f}): "
              f"kmax/kB={s72['kmax_over_kB']:.2f}/{s96['kmax_over_kB']:.2f}, "
              f"tail_b={s72['tail_k2Eb_kmax']:.3f}/{s96['tail_k2Eb_kmax']:.3f}, "
              f"F_ohm(>2)={s72['F_ohm_mean'][0]:.4f}->{s96['F_ohm_mean'][0]:.4f} ({jmp:+.1f}%)")
    print("-" * 72)
    for lbl, rr in [("solve_fixed n=48 (24 runs)", r48), ("solve_fixed n=64 (24 runs)", r64)]:
        print(f"{lbl}: max_herm={rr['max_herm']:.2e}, max_divu={rr['max_divu']:.2e}, "
              f"max_divb={rr['max_divb']:.2e}, max_pJ={rr['max_pJ']:.2e}, max_pw={rr['max_pw']:.2e}, "
              f"max_abs_berr={rr['max_abs_berr']:.2e}, max_ftot_diff={rr['max_ftot_diff']:.2e}")
    print("solve_fixed n=48 -> n=64 comparison (t in [8, 20], 4 paired reps/case; header criterion kmax*eta_K, kmax*eta_B >= 1.5):")
    print(f"  DNS-resolved at n=64: {['c' + str(i) for i in dns_resolved_ids]} | marginally resolved: {['c' + str(i) for i in range(6) if i not in dns_resolved_ids]} | n=48 meeting both >=1.5: none")
    for cid in range(6):
        a = r48["stats"][f"c{cid}"]
        b = r64["stats"][f"c{cid}"]
        d2 = 100.0 * (b["F_ohm_mean"][0] / a["F_ohm_mean"][0] - 1.0)
        d3 = 100.0 * (b["F_ohm_mean"][1] / a["F_ohm_mean"][1] - 1.0)
        dt2 = 100.0 * (b["F_tot_mean"][0] / a["F_tot_mean"][0] - 1.0)
        tag = "DNS-resolved" if res_class_n64[f"c{cid}"] == "DNS-resolved" else "marginally resolved"
        print(f"  c{cid} [{tag}] (B0={b['B0']:.1f}, kf={b['kf']:.0f}, Pm={b['Pm']:.1f}, ReL={b['Re_L']:.1f}, RmL={b['Rm_L']:.1f}): "
              f"kmax/keta={b['kmax_over_keta']:.2f}, kmax/kB={b['kmax_over_kB']:.2f}, "
              f"tail(u,b)=({b['tail_k2Eu']:.4f},{b['tail_k2Eb']:.4f}), "
              f"f_ohm={b['f_ohm_total']:.4f}, Jk={b['J_kurtosis_ratio']:.3f}")
        print(f"     F_ohm(>2): {a['F_ohm_mean'][0]:.4f}->{b['F_ohm_mean'][0]:.4f}±{b['F_ohm_se'][0]:.4f} ({d2:+.1f}%) | "
              f"F_ohm(>3): {a['F_ohm_mean'][1]:.4f}->{b['F_ohm_mean'][1]:.4f} ({d3:+.1f}%) | "
              f"V(>2)={b['V_frac_mean'][0]:.4f} (conc={b['concentration_2Jrms']:.2f}x) | "
              f"F_tot(>2): {a['F_tot_mean'][0]:.4f}->{b['F_tot_mean'][0]:.4f}±{b['F_tot_se'][0]:.4f} ({dt2:+.1f}%)")
        print(f"     F_ohm(>2,3,4,5) n=64: {[round(x, 5) for x in b['F_ohm_mean']]} | "
              f"V(>2,3,4,5) n=64: {[round(x, 6) for x in b['V_frac_mean']]} | "
              f"F_tot(>2,3,4,5) n=64: {[round(x, 5) for x in b['F_tot_mean']]}")
    print("-" * 72)
    print(f"Tamper tests ({len(tamper)}/{len(tamper)} caught):")
    for name, status in tamper:
        print(f"  - {name}: {status}")
    print("summary.json cross-check: PASSED")
    print("OVERALL VERDICT: PASS")


if __name__ == "__main__":
    main()
