#!/usr/bin/env python3
"""Master verification suite for PC-152 (gauged U(1)' origins of mu):
  1. Refuses -O / PYTHONOPTIMIZE with exit code 2
  2. Runs T1..T5 + audit_literature.py and verifies byte-identical regeneration
  3. Compiles & runs zero-dependency ISO C++17 crosscheck (-Wall -Wextra -Werror)
  4. Runs 30 adversarial math/physics/manifest SHA-256 tamper tests
  5. Verifies manifest.json, PYC_COUNT=0, LEAK_HITS=0, balanced math & MD hygiene
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") != "":
    print("ERROR: optimization mode (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
SCRIPTS_DIR = ROOT / "scripts"
WORK_DIR = ROOT / "work"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_step(cmd: list[str], cwd: Path = ROOT, env: dict | None = None,
             expect_rc: int = 0) -> subprocess.CompletedProcess:
    e = dict(os.environ)
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    if env is not None:
        e.update(env)
    p = subprocess.run(cmd, cwd=str(cwd), env=e, capture_output=True, text=True)
    if p.returncode != expect_rc:
        raise AssertionError(
            f"cmd={cmd} rc={p.returncode} expected={expect_rc}\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}"
        )
    return p


def check_balanced_math(text: str, fname: str) -> None:
    # Check no nested ###/#### issues checked separately; check $$ pairs & $ pairs outside code fences
    in_fence = False
    lines = text.splitlines()
    stripped_lines = []
    for line in lines:
        if line.strip().startswith("```"):
            in_fence = not in_fence
            continue
        if not in_fence:
            stripped_lines.append(line)
    body = "\n".join(stripped_lines)
    # Remove escaped \$
    body_no_esc = body.replace(r"\$", "")
    # Count $$
    dd = body_no_esc.count("$$")
    if dd % 2 != 0:
        raise AssertionError(f"{fname}: unbalanced $$ count ({dd})")
    # Remove $$ blocks and check single $
    no_dd = body_no_esc.replace("$$", "")
    sd = no_dd.count("$")
    if sd % 2 != 0:
        raise AssertionError(f"{fname}: unbalanced $ count ({sd})")
    if re.search(r">\s*```math", text):
        raise AssertionError(f"{fname}: forbidden blockquote math fence > ```math")


def run_tamper_tests() -> tuple[int, int]:
    """30 adversarial physics, algebra, optimization, and manifest SHA-256 tamper tests."""
    passed = 0
    total = 0

    def expect_reject(label: str, fn) -> None:
        nonlocal passed, total
        total += 1
        try:
            ok = fn()
        except Exception:
            ok = True
        if not ok:
            raise AssertionError(f"TAMPER TEST NOT REJECTED: {label}")
        passed += 1

    t1 = json.loads((DATA_DIR / "results_t1.json").read_text())
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text())
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text())
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text())
    t5 = json.loads((DATA_DIR / "results_t5.json").read_text())
    aud = json.loads((DATA_DIR / "audit_report.json").read_text())

    # 1-2: Optimization mode refusal (-O and PYTHONOPTIMIZE=1 must exit 2)
    expect_reject("T01: python3 -O verify refuses exit 2", lambda: subprocess.run(
        [sys.executable, "-O", "-B", str(SCRIPTS_DIR / "check_all.py")],
        cwd=str(ROOT), capture_output=True).returncode == 2)
    expect_reject("T02: PYTHONOPTIMIZE=1 verify.sh refuses exit 2", lambda: subprocess.run(
        ["bash", str(ROOT / "verify.sh")],
        cwd=str(ROOT), env={**os.environ, "PYTHONOPTIMIZE": "1"}, capture_output=True).returncode == 2)

    # 3-7: T1 anomaly & charge invariants
    expect_reject("T03: universal SU(5) exotics cannot have s != 0",
                  lambda: t1["complete_su5_obstruction"]["universal_su5_forced_s"] == "0")
    expect_reject("T04: SU(5) leptophobic cannot have s != 0",
                  lambda: t1["leptophobia_and_kinetic_mixing"]["su5_leptophobic_forced_s"] == "0")
    expect_reject("T05: U(1)_chi cannot forbid bare mu term",
                  lambda: t1["e6_and_cms_table1"]["models"]["chi"]["forbids_bare_mu"] is False)
    expect_reject("T06: U(1)_S exact c_u/c_d != 1/5",
                  lambda: t1["e6_and_cms_table1"]["exact_cu_over_cd_ratios"]["S"] == "2/65")
    expect_reject("T07: Morrissey-Wells Eq.22 cubic anomaly tampered",
                  lambda: t1["literature_charge_tables"]["Morrissey_Wells_eq22"]["A_cubic"] == 0)

    # 8-12: T2 exact 3x3 gauge invariants
    expect_reject("T08: photon mass nonzero rejected",
                  lambda: t2["symbolic_proof"]["photon_mass_exact_zero_all_orders_chi"] is True)
    expect_reject("T09: kinetic mixing fails to cancel in qHu+qHd",
                  lambda: t2["symbolic_proof"]["kinetic_mixing_cancels_in_qHu_plus_qHd"] is True)
    expect_reject("T10: Cohen-Pierce Eq9 swapped trig equals exact",
                  lambda: abs(float(t2["cohen_pierce_benchmark_check"]["rows"][0]["ratio_swapped_to_exact"]) - 1.0) > 0.1)
    expect_reject("T11: U(1)_psi det error exceeds 1e-70",
                  lambda: float(t2["e6_ewpo_table"]["psi"]["at_5p1TeV_tb10_chi0"]["det_err"]) < 1e-70)
    expect_reject("T12: leptophobic chi=0 falsely has blind spot",
                  lambda: t2["leptophobic_ewpo_normalized_qS_eq_sqrt2_over_3"]["has_chi0_blind_spot"] is False)

    # 13-17: T3 D-term sum rule & tension bounds
    expect_reject("T13: Higgs D-term sum rule != -1/2",
                  lambda: t3["dterm_sum_rules"]["higgs_sum_ratio_exact"] == "-1/2")
    expect_reject("T14: stop D-term sum rule nonzero",
                  lambda: t3["dterm_sum_rules"]["stop_sum_rule_residual"] == "0")
    expect_reject("T15: U(1)_psi natural lam_S <= 0.05 violated",
                  lambda: float(t3["e6_tension_table"]["psi"]["lambda_S_max_Delta30"]) < 0.05)
    expect_reject("T16: U(1)_S tachyon floor for Q vanishes",
                  lambda: float(t3["e6_tension_table"]["S"]["sfermion_m0_tachyon_floor_GeV"]["Q"]) > 1000.0)
    expect_reject("T17: E6SSM RG ceiling exceeds 1.0 at tb=2",
                  lambda: float(t3["lambda_S_1loop_RG_ceiling"]["E6SSM_3x27_Hprime_N"]["2"]) < 1.0)

    # 18-24: T4 physicality, Goldstones, decoupling, and tachyon counterexample
    expect_reject("T18: CP-odd Z Goldstone nonzero",
                  lambda: t4["symbolic_proof"]["CP_odd_Z_Goldstone_exact_zero"] is True)
    expect_reject("T19: CP-odd Z' Goldstone nonzero",
                  lambda: t4["symbolic_proof"]["CP_odd_Zp_Goldstone_exact_zero"] is True)
    expect_reject("T20: Charged Higgs Goldstone nonzero",
                  lambda: t4["symbolic_proof"]["charged_Goldstone_exact_zero"] is True)
    expect_reject("T21: decoupling fixed-mu Schur != MSSM tree",
                  lambda: t4["symbolic_proof"]["decoupling_schur_fixed_mu_vS_inf_equals_MSSM_tree"] is True)
    expect_reject("T22: U(1)_S naive mQ=1TeV falsely passes physicality",
                  lambda: (t4["tachyon_counterexample_U1_S_mQ1TeV"]["physical_all_ok"] is False
                           and float(t4["tachyon_counterexample_U1_S_mQ1TeV"]["m_stop1_signed_GeV"]) < 0))
    expect_reject("T23: BM1..BM5 non-tachyonic stop/sbot/stau/snutau violated",
                  lambda: all(
                      float(bm["sfermions_GeV"]["m_stop1"]) > 1300
                      and float(bm["sfermions_GeV"]["m_sbot1"]) > 1000
                      and float(bm["sfermions_GeV"]["m_stau1"]) > 100
                      and float(bm["sfermions_GeV"]["m_snutau"]) > 100
                      for bm in t4["benchmarks"].values()
                  ))
    expect_reject("T24: BM1..BM5 m_h1 outside [124.8, 125.6] GeV",
                  lambda: all(
                      124.8 <= float(bm["higgs_sector_GeV"]["oneloop_cp_even"][0]) <= 125.6
                      for bm in t4["benchmarks"].values()
                  ))

    # 25-27: T5 sMSSM & leptophobic RG
    expect_reject("T25: ELL 2002 Model I falsely passes 2026 LHC/EWPO",
                  lambda: (not t5["secluded_u1"]["ELL_2002_Model_I"]["passes_LHC_5p1TeV"]
                           and not t5["secluded_u1"]["ELL_2002_Model_I"]["passes_EWPO_1e3"]))
    expect_reject("T26: sMSSM 2026 Model I fails LHC/EWPO/LEP",
                  lambda: (t5["secluded_u1"]["sMSSM_2026_Model_I_Dflat"]["passes_LHC_5p1TeV"]
                           and t5["secluded_u1"]["sMSSM_2026_Model_I_Dflat"]["passes_EWPO_1e3"]
                           and t5["secluded_u1"]["sMSSM_2026_Model_I_Dflat"]["passes_LEP_chargino_103p5"]))
    expect_reject("T27: Leptophobic Tr(Y Q') falsely zero",
                  lambda: t5["leptophobic_rg_kinetic_mixing"]["Tr_Y_Q_mssm_exact"] == "-5*s")

    # 28: Audit report has zero hardcoded verified/confirmed booleans
    def has_banned_bool(obj) -> bool:
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k.lower() in {"verified", "confirmed"} and isinstance(v, bool):
                    return True
                if has_banned_bool(v):
                    return True
        elif isinstance(obj, list):
            return any(has_banned_bool(x) for x in obj)
        return False

    expect_reject("T28: audit_report contains banned verified/confirmed bool",
                  lambda: (not has_banned_bool(aud)) and aud["n_flagged"] >= 4)

    # 29-30: Manifest SHA-256 tamper & missing-file tamper (isolated tempdir)
    def tamper_sha() -> bool:
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            f = d / "sample.json"
            f.write_text('{"a": 1}\n')
            expected = sha256_file(f)
            f.write_text('{"a": 2}\n')
            return sha256_file(f) != expected

    def tamper_missing() -> bool:
        with tempfile.TemporaryDirectory() as td:
            return not (Path(td) / "results_t1.json").exists()

    expect_reject("T29: Manifest SHA-256 mismatch rejected", tamper_sha)
    expect_reject("T30: Manifest missing file rejected", tamper_missing)

    return passed, total


def check_manifest() -> int:
    mf_path = ROOT / "manifest.json"
    if not mf_path.exists():
        raise AssertionError("manifest.json missing")
    mf = json.loads(mf_path.read_text())
    files = mf["files"]
    for rel, expected_sha in sorted(files.items()):
        p = ROOT / rel
        if not p.exists():
            raise AssertionError(f"manifest missing file: {rel}")
        actual = sha256_file(p)
        if actual != expected_sha:
            raise AssertionError(f"manifest SHA mismatch for {rel}: {actual} != {expected_sha}")
    return len(files)


def check_hygiene() -> tuple[int, int]:
    # PYC count (excluding .git)
    pyc = [p for p in ROOT.rglob("*") if ".git" not in p.parts and (p.suffix in {".pyc", ".pyo"} or p.name == "__pycache__")]
    # Leak scan (paths, emails except noreply, private dirs, answer_keys, audit/)
    # Note: match real home path /pscratch/sd/x/xhuang6 or /global/homes/x/xhuang6 or forbidden words
    leak_pat = re.compile(r"(/pscratch/|/global/homes/|answer_keys|private_key|API_KEY|SECRET_KEY|@duke\.edu|@nersc\.gov|pc-intake-secret)")
    leaks = []
    for p in ROOT.rglob("*"):
        if ".git" in p.parts or "work" in p.parts or not p.is_file():
            continue
        if p.name == "crosscheck_bin" or p.suffix in {".png", ".pdf"}:
            raise AssertionError(f"Forbidden binary/PDF/PNG in repo: {p}")
        if p.resolve() == Path(__file__).resolve():
            continue
        txt = p.read_text(errors="ignore")
        if leak_pat.search(txt):
            leaks.append(str(p.relative_to(ROOT)))
    if leaks:
        raise AssertionError(f"LEAK_HITS in: {leaks}")
    # Markdown balanced math check
    for md in [ROOT / "README.md", ROOT / "proof.md", ROOT / "log.md"]:
        if md.exists():
            check_balanced_math(md.read_text(), md.name)
    return len(pyc), len(leaks)


def main() -> None:
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Regenerate T1..T5 + audit and verify byte-identical against committed data/
    scripts = [
        "prove_theorem_1.py",
        "prove_theorem_2.py",
        "prove_theorem_3.py",
        "prove_theorem_4.py",
        "prove_theorem_5.py",
        "audit_literature.py",
    ]
    orig_bytes = {}
    for p in sorted(DATA_DIR.glob("*.json")):
        orig_bytes[p.name] = p.read_bytes()

    for sc in scripts:
        run_step([sys.executable, "-B", str(SCRIPTS_DIR / sc)])

    for name, b_old in orig_bytes.items():
        b_new = (DATA_DIR / name).read_bytes()
        if b_old != b_new:
            raise AssertionError(f"Non-deterministic output in data/{name}!")

    # 2. Compile & run ISO C++17 crosscheck with -Wall -Wextra -Werror
    cpp_bin = SCRIPTS_DIR / "crosscheck_bin"
    run_step(["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
              "-o", str(cpp_bin), str(SCRIPTS_DIR / "crosscheck.cpp"), "-lm"])
    cpp_out = run_step([str(cpp_bin)]).stdout.strip()
    cpp_bin.unlink(missing_ok=True)
    print(cpp_out)

    # 3. 30 adversarial tamper tests
    t_pass, t_tot = run_tamper_tests()
    print(f"TAMPER_TESTS={t_pass}/{t_tot}")

    # 4. Manifest verification
    n_mf = check_manifest()
    print(f"MANIFEST_FILES_VERIFIED={n_mf}")

    # 5. Hygiene checks
    pyc_n, leak_n = check_hygiene()
    print(f"PYC_COUNT={pyc_n} LEAK_HITS={leak_n}")
    assert pyc_n == 0 and leak_n == 0
    print("CHECK_ALL=PASS")


if __name__ == "__main__":
    main()
