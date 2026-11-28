"""One-click reproducibility entry point for all tables, diagnostics, figures, and tests.

Usage:
  python reproduce_paper.py --mode fast   # Diagnostics, all figures, English-only docs audit, and full pytest (~3 min)
  python reproduce_paper.py --mode full   # Also re-runs heavy Task 1 45-digit interval certificates (~35 min)
"""

from __future__ import annotations

import argparse
import pathlib
import re
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent


def run_step(label: str, cmd: list[str]) -> None:
    print(f"\n==> {label}")
    t0 = time.perf_counter()
    res = subprocess.run(cmd, cwd=str(ROOT))
    if res.returncode != 0:
        raise SystemExit(f"FAILED ({res.returncode}): {label}")
    print(f"    OK ({time.perf_counter() - t0:.1f}s)")


def check_docs_english_only() -> None:
    print("\n==> Checking English + LaTeX (cn_chars == 0) across core docs & paper")
    targets = [
        "README.md",
        "docs/task1_final_report.md",
        "docs/round24_pure_math_proofs.md",
        "docs/parallel_p4_r3_proofs.md",
        "docs/step2_results.md",
        "docs/step3_lambda_nogo_theorem.md",
        "docs/convention_alignment_table.md",
        "docs/tasks/task_track1_r25a_joint_cancellation.md",
        "docs/tasks/task_track2_r25b_compact_bridge.md",
        "docs/tasks/task_track3_p4_r4a_rigorous_clt_gaps.md",
        "docs/tasks/task_track4_p4_r4b_curved_region3_and_p3.md",
        "paper/main_paper_a.tex",
    ]
    for rel in targets:
        p = ROOT / rel
        txt = p.read_text(encoding="utf-8")
        cn = len(re.findall(r"[\u4e00-\u9fff]", txt))
        print(f"    {rel}: cn_chars={cn}")
        assert cn == 0, f"Non-English CJK characters found in {rel}!"


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce paper diagnostics, figures, and verification tests.")
    parser.add_argument("--mode", choices=["fast", "full"], default="fast")
    args = parser.parse_args()
    py = sys.executable

    t_all = time.perf_counter()
    check_docs_english_only()
    run_step("Step 1 analytic identity verification", [py, "-B", "scripts/verify_bdg_identities.py"])
    run_step("Step 2 referee diagnostics (curvature, Gaussianity, WLS model selection)", [py, "-B", "scripts/step2_referee_diagnostics.py"])
    run_step("Step 3 referee diagnostics (c_R(z) evolution, Hubble tension, loopholes)", [py, "-B", "scripts/step3_referee_diagnostics.py"])
    run_step("Step 3 deep No-Go theorems (Thm 3.2, 3.3, 24.4-sigma obs exclusion)", [py, "-B", "scripts/step3_deep_nogo_theorems.py"])
    run_step("Generate Step 2 publication figures", [py, "-B", "scripts/generate_step2_figures.py"])
    run_step("Generate Step 3 publication figures", [py, "-B", "scripts/generate_step3_figures.py"])
    run_step("Generate Referee & Task 1 publication figures (Figs. 5-7)", [py, "-B", "scripts/generate_paper_referee_figures.py"])

    if args.mode == "full":
        run_step("Task 1 Round 13 sharpened Theorem 4.11 certificate", [py, "-u", "-B", "scripts/task1_round13_sharp_t411.py"])
        run_step("Task 1 Round 14 (0, 25.0] 45-dps certificate", [py, "-u", "-B", "scripts/task1_round14_kappa1_past_25.py"])

    run_step("Full pytest regression suite", [py, "-m", "pytest", "-q"])
    print(f"\nALL REPRODUCTION GATES PASSED ({args.mode} mode) in {time.perf_counter() - t_all:.1f}s!")


if __name__ == "__main__":
    main()
