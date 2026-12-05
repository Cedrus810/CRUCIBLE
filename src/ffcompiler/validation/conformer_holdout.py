"""多构象拟合的留一（LOO）留出验证（MVP-9 §C；设计 §6.4.5；计划 2026-12-04-mvp9 §3）。

对每个非 x0 构象 c：用其余构象（总含 x0）做联合拟合，在 c 上评估；同时给出两组对照——
全集拟合在 c 上的值（样本内）与 C = 1（MVP-8，只用 x0）拟合在 c 上的值。后者直接回答
§6.4.5 的科学问题"单构象参数能否推广到其他构象"。

评估量：频率 RMSE（FF Hessian@x_c vs H_ref,c）、x_c 处最大力、相对 x0 的能量（FF vs 参考）；
相对能量排序给逐构象两列与 Kendall τ。**只报数，不设通过线**（计划 §8 第 4 条）。
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from ffcompiler.hessian.base import CartesianHessian, harmonic_frequencies
from ffcompiler.ir import ForceFieldIR
from ffcompiler.validation.vibrations import _energy_at, _forces_at, _reference_context, ff_hessian


def evaluate_at(
    ir: ForceFieldIR, hessians: Sequence[CartesianHessian], *, fd_step_nm: float = 1e-5
) -> list[dict]:
    """IR 在每个参考构象上的频率 RMSE、最大力与相对 x0（第 0 个）的 FF 能量。"""
    masses = np.array([a.mass for a in ir.atoms])
    ctx = _reference_context(ir)
    rows = []
    for hc in hessians:
        pos = hc.positions_nm
        f_ref = harmonic_frequencies(0.5 * (hc.hessian + hc.hessian.T), pos, masses)
        f_ff = harmonic_frequencies(ff_hessian(ir, pos, step_nm=fd_step_nm), pos, masses)
        rows.append({
            "frequency_rmse_cm": float(np.sqrt(np.mean((f_ref - f_ff) ** 2))),
            "max_force": float(np.abs(_forces_at(ctx, pos)).max()),
            "energy_ff_kj": _energy_at(ctx, pos),
        })
    for row in rows:
        row["rel_energy_ff_kj"] = row["energy_ff_kj"] - rows[0]["energy_ff_kj"]
    return rows


def _kendall_tau(a: Sequence[float], b: Sequence[float]) -> float | None:
    if len(a) < 2 or any(v is None for v in (*a, *b)):
        return None
    from scipy.stats import kendalltau

    tau = kendalltau(a, b).statistic
    return None if tau is None or not np.isfinite(tau) else float(tau)


def conformer_holdout(
    ir: ForceFieldIR,
    hessians: Sequence[CartesianHessian],
    full_ir: ForceFieldIR,
    fit,
    *,
    fd_step_nm: float = 1e-5,
) -> dict:
    """LOO 留出报告。``ir`` 是拟合输入 IR，``hessians[0]`` 是 x0，``full_ir`` 是全集拟合结果；
    ``fit(ir, h0, conformer_hessians)`` 返回 global_fit 的 (IR, pos, report)，调用方固定其余参数。"""
    hessians = tuple(hessians)
    if len(hessians) < 2:
        return {"n_conformers": len(hessians), "note": "C < 2，无留出构象", "rows": []}
    ref = [hc.energy_kj for hc in hessians]
    rel_ref = [None if (e is None or ref[0] is None) else e - ref[0] for e in ref]
    single_ir, _, single_rep = fit(ir, hessians[0], ())
    full_eval = evaluate_at(full_ir, hessians, fd_step_nm=fd_step_nm)
    single_eval = evaluate_at(single_ir, hessians, fd_step_nm=fd_step_nm)
    rows = []
    for c in range(1, len(hessians)):
        train = tuple(h for i, h in enumerate(hessians) if i not in (0, c))
        loo_ir, _, loo_rep = fit(ir, hessians[0], train)
        loo_eval = evaluate_at(loo_ir, (hessians[0], hessians[c]), fd_step_nm=fd_step_nm)
        rows.append({
            "index": c,
            "rel_energy_ref_kj": rel_ref[c],
            "full": {k: full_eval[c][k] for k in ("frequency_rmse_cm", "max_force", "rel_energy_ff_kj")},
            "single": {k: single_eval[c][k] for k in ("frequency_rmse_cm", "max_force", "rel_energy_ff_kj")},
            "loo": {**{k: loo_eval[1][k] for k in ("frequency_rmse_cm", "max_force", "rel_energy_ff_kj")},
                    "train_indices": [0] + [i for i in range(1, len(hessians)) if i != c],
                    "converged": loo_rep.converged},
        })
    full_rel = [row["rel_energy_ff_kj"] for row in full_eval]
    single_rel = [row["rel_energy_ff_kj"] for row in single_eval]
    return {
        "n_conformers": len(hessians),
        "x0": {"full": full_eval[0], "single": single_eval[0]},
        "single_fit_converged": single_rep.converged,
        "rows": rows,
        "ranking": {
            "rel_energy_ref_kj": rel_ref,
            "rel_energy_ff_full_kj": full_rel,
            "rel_energy_ff_single_kj": single_rel,
            "kendall_tau_full": _kendall_tau(rel_ref, full_rel),
            "kendall_tau_single": _kendall_tau(rel_ref, single_rel),
        },
    }
