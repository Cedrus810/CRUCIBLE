"""MVP-8/9 覆盖集统计（2026-12-04）：每个分子一次 ``global-fit --joint-fit --conformers C``。

一次运行同时给出：MVP-8（x0 处最大力 / 频率 RMSE，联合前 = MVP-1b、后 = 多构象联合）、
MVP-9 逐构象诊断、留一留出（单构象 MVP-8 参数 / 全集 / LOO 在各非 x0 构象上的表现）。
输入复用覆盖集正式运行的入口产物（``<coverage-run>/<name>/entry/{ir,coords}.json``，
AM1-BCC 骨架电荷）。**只列数，不判定、不设阈值**。

用法：
  python scripts/mvp89_coverage_stats.py --outdir D [--molecules a b ...] [--conformers 4]
  python scripts/mvp89_coverage_stats.py --outdir D --summarize

续跑：``<outdir>/<name>/result.json`` 存在即跳过（失败的分子也写 result.json，记退出码；
要重跑某个分子就删掉它的目录）。每个分子在独立子进程里跑 CLI，日志 ``<name>/run.log``。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = REPO / "benchmarks" / "coverage_set" / "molecules.json"
DEFAULT_COVERAGE_RUN = REPO / "jobs" / "coverage_20261124"


def _load_manifest(path: Path) -> list[dict]:
    rows = json.loads(path.read_text(encoding="utf-8"))
    for row in rows:
        row["sdf_path"] = str((path.parent / row["sdf"]).resolve())
    return rows


def run_one(row: dict, args) -> dict:
    name = row["name"]
    mdir = Path(args.outdir) / name
    result_path = mdir / "result.json"
    if result_path.is_file():
        return json.loads(result_path.read_text(encoding="utf-8"))
    entry = Path(args.coverage_run) / name / "entry"
    mdir.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-m", "ffcompiler.cli", "global-fit",
           "--ir-in", str(entry / "ir.json"), "--coords-in", str(entry / "coords.json"),
           "--sdf", row["sdf_path"], "--hessian-provider", args.hessian,
           "--prior", args.prior, "--joint-fit", "--conformers", str(args.conformers),
           "--output", "openmm", "--outdir", str(mdir / "fit")]
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO / "src")
    env.setdefault("OMP_NUM_THREADS", "4")
    env.setdefault("MKL_NUM_THREADS", "4")
    t0 = time.time()
    with (mdir / "run.log").open("w") as log:
        log.write(" ".join(cmd) + "\n")
        log.flush()
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, cwd=REPO).returncode
    lines = (mdir / "run.log").read_text(errors="replace").splitlines()
    errors = [ln for ln in lines if ln.startswith("error:")]
    result = {"name": name, "rc": rc, "seconds": round(time.time() - t0, 1),
              "command": cmd, "error": errors[-1] if errors else None, "log_tail": lines[-5:]}
    result_path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    return result


def _read(path: Path):
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def summarize(manifest: list[dict], outdir: Path) -> list[dict]:
    rows = []
    for m in manifest:
        name = m["name"]
        res = _read(outdir / name / "result.json")
        if res is None:
            rows.append({"name": name, "rc": "not_run"})
            continue
        fit = outdir / name / "fit"
        rep = _read(fit / "global_fit_report.json") or {}
        hold = _read(fit / "holdout_report.json") or {}
        conf = _read(fit / "conformers_report.json") or {}
        row = {"name": name, "category": m.get("category"), "rc": res["rc"],
               "seconds": res["seconds"], "status": rep.get("status"),
               "error": res.get("error"),
               "n_conformers": rep.get("n_conformers"),
               "n_distinct_minima": (conf.get("params") or {}).get("n_distinct_minima"),
               "converged": rep.get("converged"), "nfev": rep.get("iterations"),
               "q0_at_bound": rep.get("q0_at_bound"),
               "x0_max_force_before": rep.get("max_force_before_joint"),
               "x0_max_force_after": rep.get("max_force_at_x0"),
               "x0_freq_rmse_before": rep.get("frequency_rmse_before_cm"),
               "x0_freq_rmse_after": rep.get("frequency_rmse_after_cm")}
        per = rep.get("per_conformer") or []
        others = [p for p in per if p.get("index", 0) > 0]
        if others:
            row["others_max_force_before_mean"] = sum(p["max_force_before"] for p in others) / len(others)
            row["others_max_force_after_mean"] = sum(p["max_force_after"] for p in others) / len(others)
            row["others_freq_rmse_after_mean"] = sum(p["frequency_rmse_after_cm"] for p in others) / len(others)
        hrows = hold.get("rows") or []
        for key in ("single", "full", "loo"):
            vals = [r[key]["frequency_rmse_cm"] for r in hrows]
            row[f"holdout_freq_rmse_{key}_mean"] = sum(vals) / len(vals) if vals else None
        rank = hold.get("ranking") or {}
        row["kendall_tau_full"] = rank.get("kendall_tau_full")
        row["kendall_tau_single"] = rank.get("kendall_tau_single")
        rows.append(row)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "name", k))
    with (outdir / "summary.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    (outdir / "summary.json").write_text(json.dumps(rows, ensure_ascii=False, indent=2),
                                         encoding="utf-8")

    def fmt(v):
        return "" if v is None else (f"{v:.3g}" if isinstance(v, float) else str(v))

    cols = ["name", "rc", "status", "n_conformers", "x0_max_force_before", "x0_max_force_after",
            "x0_freq_rmse_before", "x0_freq_rmse_after", "holdout_freq_rmse_single_mean",
            "holdout_freq_rmse_full_mean", "holdout_freq_rmse_loo_mean", "kendall_tau_full",
            "q0_at_bound", "seconds"]
    lines = ["# MVP-8/9 覆盖集统计（只列数，不判定）", "",
             f"分子 {len(rows)}；rc=0 {sum(1 for r in rows if r.get('rc') == 0)}。"
             "力 kJ/mol/nm，频率 RMSE cm⁻¹；before = MVP-1b，after = 多构象联合；"
             "holdout_* = 各非 x0 构象上的平均（single = 只用 x0 拟合的参数）。", "",
             "| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        lines.append("| " + " | ".join(fmt(r.get(c)) for c in cols) + " |")
    failed = [r for r in rows if r.get("rc") not in (0, "not_run")]
    if failed:
        lines += ["", "## 非零退出", ""]
        lines += [f"- {r['name']}: rc={r['rc']} — {r.get('error')}" for r in failed]
    (outdir / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--coverage-run", type=Path, default=DEFAULT_COVERAGE_RUN)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--molecules", nargs="+", default=None)
    ap.add_argument("--conformers", type=int, default=4, help="C（设计量级 C ≤ 4；默认 4）")
    ap.add_argument("--hessian", choices=["gfnff", "gfn2"], default="gfn2")
    ap.add_argument("--prior", choices=["mseminario", "m2seminario", "drih"], default="mseminario")
    ap.add_argument("--summarize", action="store_true")
    args = ap.parse_args(argv)
    manifest = _load_manifest(args.manifest)
    if args.molecules:
        unknown = set(args.molecules) - {m["name"] for m in manifest}
        if unknown:
            ap.error(f"清单里没有：{sorted(unknown)}")
        manifest = [m for m in manifest if m["name"] in set(args.molecules)]
    args.outdir.mkdir(parents=True, exist_ok=True)
    if args.summarize:
        summarize(manifest, args.outdir)
        print(f"summary: {args.outdir / 'report.md'}")
        return 0
    for row in manifest:
        res = run_one(row, args)
        print(f"{row['name']}: rc={res['rc']} {res['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
