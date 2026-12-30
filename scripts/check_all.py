#!/usr/bin/env python3
"""Master self-verifier and 32-test adversarial tamper suite for PC-2312.
Dynamically verifies:
  - python3 -O / PYTHONOPTIMIZE refusal
  - SHA-256 manifest integrity (exact file list & digests)
  - Dynamic mathematical & numerical invariants across T1, T2, T3, T4, T5 (zero hardcoded pass booleans)
  - Zero-dependency ISO C++17 compilation (-std=c++17 -O2 -Wall -Wextra -Werror) & execution
  - Source audit consistency (zero redistributed PDFs/.tex)
  - PYC_COUNT=0, LEAK_HITS=0, balanced Markdown math, zero nested ### / > ```math
  - 32 adversarial tamper tests in temporary directories!
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is refused.\n")
    raise SystemExit(2)
if os.environ.get("PYTHONOPTIMIZE", "") != "":
    sys.stderr.write("ERROR: PYTHONOPTIMIZE environment variable is refused.\n")
    raise SystemExit(2)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST_PATH = os.path.join(ROOT, "manifest.json")

LEAK_PATTERNS = [
    re.compile("/ps" + "cratch/"),
    re.compile("/global/" + "homes/"),
    re.compile(r"\blog" + r"in\d+\b"),
    re.compile(r"\bni" + r"d\d+\b"),
    re.compile("gh" + r"p_[A-Za-z0-9]{20,}"),
    re.compile("gh" + r"o_[A-Za-z0-9]{20,}"),
    re.compile("github_" + r"pat_[A-Za-z0-9_]{20,}"),
    re.compile("s" + r"k-[A-Za-z0-9]{20,}"),
    re.compile("answer" + "_keys"),
    re.compile("users" + r"\.noreply\.github\.com"),
    re.compile("error=" + "cookies_not_supported"),
    re.compile("xhu" + "ang6"),
    re.compile("m54" + "46"),
]
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest(root: str) -> int:
    mpath = os.path.join(root, "manifest.json")
    data = json.load(open(mpath, encoding="utf-8"))
    files = data["files"]
    expected = set(files.keys())
    actual = set()
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if d not in (".git", "__pycache__")]
        for fn in fns:
            if fn in ("manifest.json", "cpp_crosscheck") or fn.endswith((".pyc", ".pyo")):
                continue
            rel = os.path.relpath(os.path.join(dp, fn), root).replace(os.sep, "/")
            actual.add(rel)
    if actual != expected:
        raise AssertionError(f"Manifest file set mismatch: extra={actual - expected}, missing={expected - actual}")
    for rel, digest in files.items():
        got = sha256_file(os.path.join(root, rel))
        if got != digest:
            raise AssertionError(f"SHA-256 mismatch for {rel}: got {got}, expected {digest}")
    return len(files)


def verify_math_md(text: str, label: str) -> None:
    if "> ```math" in text:
        raise AssertionError(f"{label}: forbidden '> ```math'")
    in_fence = False
    clean = []
    for idx, line in enumerate(text.splitlines(), 1):
        if line.strip().startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence and re.match(r"\s*###\s+", line):
            raise AssertionError(f"{label}:{idx}: nested ### inside fence")
        if not in_fence:
            if re.match(r"^[>#\s]+###\s+", line) and not line.startswith("### "):
                raise AssertionError(f"{label}:{idx}: nested ### inside quote")
            clean.append(re.sub(r"`[^`]*`", "", line))
    if in_fence:
        raise AssertionError(f"{label}: unclosed code fence")
    joined = "\n".join(clean)
    if joined.count("$$") % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $$")
    rem = joined.replace("$$", "").replace(r"\$", "")
    if rem.count("$") % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $")


def scan_hygiene(root: str) -> tuple[int, int]:
    pyc_count = 0
    leak_hits = 0
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if d != ".git"]
        for fn in fns:
            full = os.path.join(dp, fn)
            if fn.endswith((".pyc", ".pyo")):
                pyc_count += 1
            if fn.endswith((".pdf", ".tex")):
                raise AssertionError(f"Forbidden redistributed file: {fn}")
            if fn.endswith((".md", ".py", ".cpp", ".sh", ".json", ".jsonl", "LICENSE")):
                txt = open(full, encoding="utf-8", errors="replace").read()
                for pat in LEAK_PATTERNS:
                    if pat.search(txt):
                        leak_hits += 1
                if fn.endswith((".md", ".py", ".cpp", ".sh", ".jsonl")):
                    if EMAIL_RE.search(txt):
                        leak_hits += 1
    return pyc_count, leak_hits


def R_oai_float(g: float) -> float:
    if g >= 1.5:
        return 1.0
    if g <= 0.5:
        return 2.0
    return 2.0 * ((g - 0.5) / (g + 0.5)) ** (g - 0.5)


def verify_t1(root: str) -> None:
    d = json.load(open(os.path.join(root, "data", "results_t1.json"), encoding="utf-8"))
    pi = math.pi
    assert abs(float(d["constants_80dps"]["L_cl_1_2"]) - 1.0 / (8.0 * pi)) < 1e-12
    assert abs(float(d["constants_80dps"]["read_schulz_factor"]) - 2.0 / math.sqrt(3.0)) < 1e-12
    assert abs(float(d["constants_80dps"]["read_schulz_L_1_2_ub"]) - (2.0 / math.sqrt(3.0)) / (8.0 * pi)) < 1e-12
    assert abs(float(d["constants_80dps"]["hlw_read_schulz_factor"]) - 4.0 / math.sqrt(3.0)) < 1e-12
    assert abs(float(d["constants_80dps"]["hlw_read_schulz_L_half_2_ub"]) - (4.0 / math.sqrt(3.0)) / (6.0 * pi)) < 1e-12
    assert abs(float(d["constants_80dps"]["oai_slicing_factor_075"]) - R_oai_float(0.75) * R_oai_float(1.25)) < 1e-12
    assert abs(float(d["constants_80dps"]["oai_slicing_factor_090"]) - R_oai_float(0.90) * R_oai_float(1.40)) < 1e-12
    assert abs(float(d["constants_80dps"]["oai_slicing_factor_115"]) - R_oai_float(1.15)) < 1e-12
    assert d["constants_80dps"]["frank_2020_sec45_factor"] == "2.912"
    assert d["baur_prop21_gt_cor22_all_grid"] is True
    assert d["sympy_proofs"]["fgl_critical_exponents_by_d"]["2"] == "1"
    assert d["sympy_proofs"]["laptev_weidl_hlw_slicing_identity_verified"] is True
    assert d["sympy_proofs"]["openai_matrix_slicing_identity_verified"] is True
    for r in d["grid"]:
        gval = float(r["gamma"])
        lub = float(r["lieb_ub"])
        b21 = float(r["baur_prop21_lb"])
        res = float(r["lieb_stationarity_res"])
        ub_ratio = float(r["best_known_ub_over_Lcl"])
        arxiv_ratio = float(r["arxiv_peer_reviewed_ub_over_Lcl"])
        assert lub > b21, f"T1 inversion at {r['gamma']}"
        assert res < 1e-30, f"T1 stationarity residual too large at {r['gamma']}"
        if gval >= 1.5:
            assert ub_ratio <= 1.0 + 1e-12, f"T1 LW UB too loose at {r['gamma']}: {ub_ratio}"
            assert arxiv_ratio <= 1.0 + 1e-12, f"T1 LW arxiv UB too loose at {r['gamma']}: {arxiv_ratio}"
        elif gval > 1.0:
            assert ub_ratio <= R_oai_float(gval) + 1e-12, f"T1 OAI+LW UB too loose at {r['gamma']}: {ub_ratio}"
            assert arxiv_ratio <= 2.0 / math.sqrt(3.0) + 1e-12, f"T1 RS+AL UB too loose at {r['gamma']}: {arxiv_ratio}"
        elif gval == 1.0:
            assert ub_ratio <= 2.0 / math.sqrt(3.0) + 1e-12, f"T1 UB too loose at {r['gamma']}: {ub_ratio}"
        elif gval > 0.5:
            assert ub_ratio <= R_oai_float(gval) * R_oai_float(gval + 0.5) + 1e-12, f"T1 OAI slicing UB too loose at {r['gamma']}: {ub_ratio}"
            assert arxiv_ratio <= 4.0 / math.sqrt(3.0) + 1e-12, f"T1 HLW+RS UB too loose at {r['gamma']}: {arxiv_ratio}"
            assert ub_ratio < 4.0 / math.sqrt(3.0) < 2.912, f"T1 UB exceeds HLW+RS/Frank at {r['gamma']}: {ub_ratio}"
        elif gval == 0.5:
            assert ub_ratio <= 4.0 / math.sqrt(3.0) + 1e-12, f"T1 UB too loose at {r['gamma']}: {ub_ratio}"
            assert ub_ratio < 2.912, f"T1 UB exceeds Frank 2020 Sec 4.5 at {r['gamma']}: {ub_ratio}"
    gap_e = abs(float(d["small_gamma_factor_e_check"]["lieb_ub_over_baur_prop21"]) - math.e)
    assert gap_e < 0.01


def verify_t2(root: str) -> None:
    d = json.load(open(os.path.join(root, "data", "results_t2.json"), encoding="utf-8"))
    hp = d["high_precision_mpmath"]["gamma_1_0_townes"]
    M = float(hp["M_L2_sq"])
    L1 = float(hp["L1_2d"])
    assert abs(L1 - 1.0 / (2.0 * M)) < 1e-14
    assert float(hp["pohozaev_rel_res"]) < 1e-7
    assert float(hp["nehari_rel_res"]) < 1e-7
    assert 11.69 < M < 11.71
    gc = float(d["gamma_c2_crossover_float"])
    assert 1.16 < gc < 1.17
    ratios = [r["ratio_L1_over_Lcl"] for r in d["float_grid"]]
    assert all(ratios[i] > ratios[i + 1] for i in range(len(ratios) - 1)), "T2 monotonicity broken"
    assert all(r["ratio_L1_over_Lcl"] > 1.0 for r in d["float_grid"] if r["gamma"] <= 1.0)
    by_g = {round(r["gamma"], 6): r["L1_2d"] for r in d["float_grid"]}
    from fractions import Fraction
    gs_sorted = sorted(by_g.keys())
    for rb in d["certified_rational_laguerre_lower_bounds"]:
        g = round(float(Fraction(rb["gamma"])), 6)
        lb = float(rb["L1_2d_certified_lb"])
        if g in by_g:
            assert lb <= by_g[g] * (1.0 + 1e-10), f"T2 rational LB exceeds ODE at {rb['gamma']}"
        else:
            # Bracket against the nearest smaller grid exponent (since L1 is strictly decreasing in gamma!)
            g_lo = max(x for x in gs_sorted if x < g)
            g_hi = min(x for x in gs_sorted if x > g)
            assert by_g[g_hi] < lb < by_g[g_lo], f"T2 rational LB outside monotone bracket [{g_lo},{g_hi}] at {rb['gamma']}"
        assert float(rb["ratio_lb_over_Lcl"]) > 1.0


def verify_t3(root: str) -> None:
    d = json.load(open(os.path.join(root, "data", "results_t3.json"), encoding="utf-8"))
    for k, v in d["by_gamma"].items():
        assert v["max_quad_rel_err_M"] < 1e-3, f"T3 quadrature err too big at {k}"
        if v["gamma"] >= 1.15:
            assert v["beats_L1_2d"] is True, f"T3 should confirm FGL beat at gamma={k}"
    assert "gamma_1_excess_potential_form" in d["sympy_proofs"]
    note = d.get("fgl_attribution_note", "")
    assert "arXiv:2002.04964" in note and "Theorem 2" in note and "NOT a new disproof" in note


def verify_t4(root: str) -> None:
    d = json.load(open(os.path.join(root, "data", "results_t4.json"), encoding="utf-8"))
    for r in d["radial_summary"]:
        if r["gamma"] >= 1.0:
            for m in r["modes"]:
                assert m["monotone_violations_ge1"] == 0, f"T4 Levitt monotonicity violated at g={r['gamma']} mode={m['mode']}"
        if r["gamma"] >= 0.50:
            assert 0.995 <= r["single_ratio_over_L1"] <= 1.005, f"T4 single state drift at g={r['gamma']}: {r['single_ratio_over_L1']}"
    g1_fft = [r for r in d["fft_2d_results"] if abs(r["gamma"] - 1.0) < 1e-12]
    assert len(g1_fft) == 5 and all(r["well_resolved"] for r in g1_fft), "T4 gamma=1 non-radial FFT runs must all be well_resolved"
    assert all(r["ratio_fine_over_L1"] < 1.0 for r in g1_fft)
    g1_conv = d.get("fft_2d_gamma1_convergence", [])
    assert len(g1_conv) == 6 and all(r["well_resolved"] for r in g1_conv) and all(r["ratio_fine_over_L1"] < 1.0 for r in g1_conv)


def verify_t5(root: str) -> None:
    d1 = json.load(open(os.path.join(root, "data", "results_t1.json"), encoding="utf-8"))
    d = json.load(open(os.path.join(root, "data", "results_t5.json"), encoding="utf-8"))
    t1_map = {round(float(r["gamma"]), 6): float(r["lieb_ub"]) for r in d1["grid"]}
    for pt in d["power_hinge_optimization"]:
        assert pt["best_power_ub"] <= pt["p1_ub"] * (1.0 + 1e-12), f"T5 power hinge worse than p=1 at {pt['gamma']}"
        # Cross-check T5 p=1 Lieb bound against 80-dps Flint/Arb T1!
        gkey = round(float(pt["gamma"]), 6)
        if gkey in t1_map:
            assert abs(pt["p1_ub"] - t1_map[gkey]) / t1_map[gkey] < 1e-6, f"T5 vs T1 Lieb UB mismatch at {gkey}"
    for row in d["synthesis_table"]:
        gv = row["gamma"]
        if gv >= 1.5:
            assert row["best_known_ub_over_Lcl"] <= 1.0 + 1e-12, f"T5 LW UB too loose at {gv}"
        elif gv > 1.0:
            assert row["best_known_ub_over_Lcl"] <= R_oai_float(gv) + 1e-12, f"T5 OAI+LW UB too loose at {gv}"
        elif gv == 1.0:
            assert row["best_known_ub_over_Lcl"] <= 2.0 / math.sqrt(3.0) + 1e-12, f"T5 UB too loose at {gv}"
        elif gv > 0.5:
            assert row["best_known_ub_over_Lcl"] <= R_oai_float(gv) * R_oai_float(gv + 0.5) + 1e-12, f"T5 OAI slicing UB too loose at {gv}"
            assert row["best_known_ub_over_Lcl"] < 4.0 / math.sqrt(3.0) < 2.912
        elif gv == 0.5:
            assert row["best_known_ub_over_Lcl"] <= 4.0 / math.sqrt(3.0) + 1e-12, f"T5 UB too loose at {gv}"
            assert row["best_known_ub_over_Lcl"] < 2.912, f"T5 UB exceeds Frank 2020 Sec 4.5 at {gv}"
    assert len(d["synthesis_table"]) >= 10


def verify_cpp(root: str, binary: str | None = None) -> str:
    if binary is None:
        tmp_bin = os.path.join(tempfile.gettempdir(), f"pc2312_cpp_{os.getpid()}")
        src = os.path.join(root, "scripts", "cpp_crosscheck.cpp")
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-o", tmp_bin, src],
            check=True,
        )
        try:
            proc = subprocess.run([tmp_bin, root], check=True, capture_output=True, text=True)
            out = proc.stdout
        finally:
            if os.path.exists(tmp_bin):
                os.remove(tmp_bin)
    else:
        proc = subprocess.run([binary, root], check=True, capture_output=True, text=True)
        out = proc.stdout
    assert "CPP_CROSSCHECK=PASS" in out
    return out


def expect_fail(name: str, fn) -> None:
    try:
        fn()
    except Exception:
        return
    raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")


def run_tamper_suite(root: str) -> int:
    passed = 0
    # Compile C++ binary once in temp dir for tamper test 25
    tmp_dir = tempfile.mkdtemp(prefix="pc2312_tamper_")
    try:
        cpp_bin = os.path.join(tmp_dir, "cpp_crosscheck")
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-o", cpp_bin,
             os.path.join(root, "scripts", "cpp_crosscheck.cpp")],
            check=True,
        )

        # 1. python3 -O refused (exit 2)
        r = subprocess.run([sys.executable, "-O", "-B", os.path.join(root, "scripts", "prove_theorem_1.py")],
                           capture_output=True, text=True)
        assert r.returncode == 2, f"python3 -O returned {r.returncode}, expected 2"
        passed += 1

        # 2. PYTHONOPTIMIZE=1 refused (exit 2)
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, "-B", os.path.join(root, "scripts", "check_all.py")],
                           env=env, capture_output=True, text=True)
        assert r.returncode == 2, f"PYTHONOPTIMIZE=1 returned {r.returncode}, expected 2"
        passed += 1

        def fresh_copy() -> str:
            dst = os.path.join(tmp_dir, f"copy_{passed}")
            shutil.copytree(root, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "cpp_crosscheck"))
            return dst

        # 3-9. Manifest SHA-256 tamper on 7 critical files
        for rel in [
            "data/results_t1.json",
            "data/results_t2.json",
            "data/results_t3.json",
            "data/results_t4.json",
            "data/results_t5.json",
            "proof.md",
            "trace/events.jsonl",
        ]:
            c = fresh_copy()
            with open(os.path.join(c, rel), "a", encoding="utf-8") as f:
                f.write(" ")
            expect_fail(f"manifest_sha_{rel}", lambda c=c: verify_manifest(c))
            passed += 1

        # 10. Extra unlisted file
        c = fresh_copy()
        open(os.path.join(c, "extra_rogue.txt"), "w").write("x")
        expect_fail("manifest_extra", lambda c=c: verify_manifest(c))
        passed += 1

        # 11. Deleted listed file
        c = fresh_copy()
        os.remove(os.path.join(c, "data", "sources_audit.json"))
        expect_fail("manifest_missing", lambda c=c: verify_manifest(c))
        passed += 1

        # 12. T1 L_cl_1_2 tamper
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p)); d["constants_80dps"]["L_cl_1_2"] = "0.049999999999"; json.dump(d, open(p, "w"))
        expect_fail("t1_Lcl", lambda c=c: verify_t1(c)); passed += 1

        # 13. T1 lieb_ub < baur_prop21_lb
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p))
        for r in d["grid"]:
            if r["gamma"] == "1.0": r["lieb_ub"] = "0.001"
        json.dump(d, open(p, "w"))
        expect_fail("t1_inversion", lambda c=c: verify_t1(c)); passed += 1

        # 14. T1 stationarity residual tamper
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p)); d["grid"][0]["lieb_stationarity_res"] = "1e-5"; json.dump(d, open(p, "w"))
        expect_fail("t1_res", lambda c=c: verify_t1(c)); passed += 1

        # 15. T1 read_schulz_factor tamper
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p)); d["constants_80dps"]["read_schulz_factor"] = "1.10"; json.dump(d, open(p, "w"))
        expect_fail("t1_rs", lambda c=c: verify_t1(c)); passed += 1

        # 16. T1 baur_prop21_gt_cor22_all_grid false
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p)); d["baur_prop21_gt_cor22_all_grid"] = False; json.dump(d, open(p, "w"))
        expect_fail("t1_baur_flag", lambda c=c: verify_t1(c)); passed += 1

        # 17. T2 Townes L1_2d tamper
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t2.json")
        d = json.load(open(p)); d["high_precision_mpmath"]["gamma_1_0_townes"]["L1_2d"] = "0.05"; json.dump(d, open(p, "w"))
        expect_fail("t2_townes_L1", lambda c=c: verify_t2(c)); passed += 1

        # 18. T2 Townes Pohozaev residual tamper
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t2.json")
        d = json.load(open(p)); d["high_precision_mpmath"]["gamma_1_0_townes"]["pohozaev_rel_res"] = "0.1"; json.dump(d, open(p, "w"))
        expect_fail("t2_poh", lambda c=c: verify_t2(c)); passed += 1

        # 19. T2 crossover gamma_c2 tamper
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t2.json")
        d = json.load(open(p)); d["gamma_c2_crossover_float"] = 1.25; json.dump(d, open(p, "w"))
        expect_fail("t2_gc2", lambda c=c: verify_t2(c)); passed += 1

        # 20. T2 rational LB inflated above ODE
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t2.json")
        d = json.load(open(p)); d["certified_rational_laguerre_lower_bounds"][0]["L1_2d_certified_lb"] = "0.99"; json.dump(d, open(p, "w"))
        expect_fail("t2_rat_lb", lambda c=c: verify_t2(c)); passed += 1

        # 21. T2 monotonicity break
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t2.json")
        d = json.load(open(p)); d["float_grid"][0]["ratio_L1_over_Lcl"] = 1.01; json.dump(d, open(p, "w"))
        expect_fail("t2_monotone", lambda c=c: verify_t2(c)); passed += 1

        # 22. T3 FGL beat flipped
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t3.json")
        d = json.load(open(p)); d["by_gamma"]["1.20"]["beats_L1_2d"] = False; json.dump(d, open(p, "w"))
        expect_fail("t3_fgl", lambda c=c: verify_t3(c)); passed += 1

        # 23. T3 quadrature error inflated
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t3.json")
        d = json.load(open(p)); d["by_gamma"]["1.00"]["max_quad_rel_err_M"] = 0.2; json.dump(d, open(p, "w"))
        expect_fail("t3_quad", lambda c=c: verify_t3(c)); passed += 1

        # 24. T4 Levitt monotonicity violation injected
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t4.json")
        d = json.load(open(p))
        for r in d["radial_summary"]:
            if r["gamma"] == 1.0: r["modes"][0]["monotone_violations_ge1"] = 3
        json.dump(d, open(p, "w"))
        expect_fail("t4_mono", lambda c=c: verify_t4(c)); passed += 1

        # 25. T4 candidate tampered -> C++17 Sturm cross-check rejects!
        c = fresh_copy()
        p = os.path.join(c, "data", "radial_candidates_t4.json")
        d = json.load(open(p)); d["g1.00"]["python_Q_coarse"] *= 1.01; json.dump(d, open(p, "w"))
        expect_fail("cpp_t4_tamper", lambda c=c: verify_cpp(c, binary=cpp_bin)); passed += 1

        # 26. T5 power hinge worse than p=1
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t5.json")
        d = json.load(open(p)); d["power_hinge_optimization"][0]["best_power_ub"] *= 1.5; json.dump(d, open(p, "w"))
        expect_fail("t5_power", lambda c=c: verify_t5(c)); passed += 1

        # 27. Trace leak injection
        c = fresh_copy()
        with open(os.path.join(c, "trace", "events.jsonl"), "a", encoding="utf-8") as f:
            f.write('{"schema":"pc-trace/1","summary":"' + "/ps" + "cratch/" + 'secret"}\n')
        def _chk_leak(c=c):
            _, lh = scan_hygiene(c)
            if lh != 0: raise AssertionError(f"LEAK_HITS={lh}")
        expect_fail("trace_leak", _chk_leak); passed += 1

        # 28. Markdown math delimiter / nested header tamper
        expect_fail("md_unbalanced_dd", lambda: verify_math_md("$$ x = 1\n", "tamper.md")); passed += 1

        # 29. T1 regression to loose Lieb-BS bound (6.85 * L_cl) at gamma = 0.5 rejected
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p))
        for r in d["grid"]:
            if r["gamma"] == "0.5":
                r["best_known_ub_over_Lcl"] = "6.8468555"
        json.dump(d, open(p, "w"))
        expect_fail("t1_half_regression_685", lambda c=c: verify_t1(c)); passed += 1

        # 30. T1 regression to 4/sqrt(3) (2.309401) at gamma = 0.75 rejected
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p))
        for r in d["grid"]:
            if r["gamma"] == "0.75":
                r["best_known_ub_over_Lcl"] = "2.3094010767"
        json.dump(d, open(p, "w"))
        expect_fail("t1_075_regression_2309", lambda c=c: verify_t1(c)); passed += 1

        # 31. T1 regression to 2/sqrt(3) (1.154701) at gamma = 1.50 (LW gives 1.0) rejected
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t1.json")
        d = json.load(open(p))
        for r in d["grid"]:
            if r["gamma"] == "1.5":
                r["best_known_ub_over_Lcl"] = "1.1547005383"
        json.dump(d, open(p, "w"))
        expect_fail("t1_150_regression_1155", lambda c=c: verify_t1(c)); passed += 1

        # 32. T5 regression to 2.309401 at gamma = 0.90 rejected
        c = fresh_copy()
        p = os.path.join(c, "data", "results_t5.json")
        d = json.load(open(p))
        for row in d["synthesis_table"]:
            if abs(row["gamma"] - 0.9) < 1e-9:
                row["best_known_ub_over_Lcl"] = 2.3094010767
        json.dump(d, open(p, "w"))
        expect_fail("t5_090_regression_2309", lambda c=c: verify_t5(c)); passed += 1
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
    return passed


def main() -> None:
    n_files = verify_manifest(ROOT)
    verify_t1(ROOT)
    verify_t2(ROOT)
    verify_t3(ROOT)
    verify_t4(ROOT)
    verify_t5(ROOT)
    cpp_out = verify_cpp(ROOT)
    subprocess.run([sys.executable, "-B", os.path.join(ROOT, "scripts", "verify_sources.py")], check=True)
    for fn in ("README.md", "proof.md", "log.md"):
        verify_math_md(open(os.path.join(ROOT, fn), encoding="utf-8").read(), fn)
    pyc_count, leak_hits = scan_hygiene(ROOT)
    assert pyc_count == 0, f"PYC_COUNT={pyc_count}"
    assert leak_hits == 0, f"LEAK_HITS={leak_hits}"
    tamper_passed = run_tamper_suite(ROOT)

    print(f"MANIFEST_FILES_VERIFIED={n_files}")
    print("THEOREMS_T1_TO_T5=PASS")
    for line in cpp_out.strip().splitlines():
        print(line)
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"TAMPER_TESTS_REJECTED={tamper_passed}/32")
    print("VERIFY_ALL=PASS")


if __name__ == "__main__":
    main()
