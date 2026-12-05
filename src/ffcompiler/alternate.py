"""charge → derive-torsions → global-fit 交替协议与"组合完成"判据（MVP-9 §D；设计 §6.4.6）。

一轮 = 电荷 provider（给了才重跑；``assign_charges`` 在 IR 有 MLP 二面角时自带缓存重拟合）
或直接 ``refit_torsions``（只用扫描缓存，不重扫）→ ``global_fit``（复用调用方一次算好的
Hessian 列表，不重算 xtb：否则 x0 每轮微动）。至多 N 轮（默认 3，设计稿给定）。

组合完成 = 同时满足（§6.4.6）：
1. 轮间 bond / angle / proper 逐项变化 ≤ ε（能量等效，见 ``staleness.harmonic_change_kj``；
   用户 2026-12-04 选"能量等效 1e-4 kJ/mol"）；
2. ``staleness(ir, eps_kj=ε)`` 全绿。

到 N 不收敛：报告逐项残差、停在 N，不静默继续。产物语义由调用方按"产物状态约定"处理
（用户 2026-12-04 选"沿用产物状态约定"）。轮数、ε、逐轮逐项变化写进 provenance["alternation"]。
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ffcompiler.bonded.staleness import harmonic_change_kj, staleness, torsion_change_kj
from ffcompiler.hessian.base import CartesianHessian
from ffcompiler.ir import ForceFieldIR

DEFAULT_MAX_ROUNDS = 3   # 设计稿 §6.4.6
DEFAULT_EPS_KJ = 1e-4    # B3 顺序实验第 3 轮量级（jobs/torsion_b3_order_20261018/report.md）


@dataclass
class AlternationReport:
    status: str = "not_converged"
    eps_kj: float = DEFAULT_EPS_KJ
    max_rounds: int = DEFAULT_MAX_ROUNDS
    charge_step: str = "keep"
    rounds: list[dict] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {"status": self.status, "eps_kj": self.eps_kj, "max_rounds": self.max_rounds,
                "charge_step": self.charge_step, "n_rounds": len(self.rounds),
                "rounds": self.rounds}


def _bond_key(i: int, j: int) -> tuple[int, int]:
    return (min(i, j), max(i, j))


def _angle_key(i: int, j: int, k: int) -> tuple[int, int, int]:
    return (min(i, k), j, max(i, k))


def parameter_changes(prev: ForceFieldIR, cur: ForceFieldIR, *, top: int = 10) -> dict:
    """轮间逐项变化（kJ/mol，能量等效）。bond/angle 用 harmonic_change_kj（k 取上一轮值）；
    proper 用 |V'e^{iδ'} − Ve^{iδ}|（相位连续）。项集合或离散字段（下标、周期、source）不一致记 inf。"""
    terms: list[tuple[float, str]] = []
    prev_b = {_bond_key(b.i, b.j): b for b in prev.bonds}
    for b in cur.bonds:
        old = prev_b.get(_bond_key(b.i, b.j))
        val = float("inf") if old is None else harmonic_change_kj(old.k, old.r0, b.k, b.r0)
        terms.append((val, f"bond({b.i},{b.j})"))
    prev_a = {_angle_key(a.i, a.j, a.k_atom): a for a in prev.angles}
    for a in cur.angles:
        old = prev_a.get(_angle_key(a.i, a.j, a.k_atom))
        val = (float("inf") if old is None else
               harmonic_change_kj(old.force_constant, old.theta0, a.force_constant, a.theta0))
        terms.append((val, f"angle({a.i},{a.j},{a.k_atom})"))
    if len(prev.proper_torsions) != len(cur.proper_torsions):
        terms.append((float("inf"), "proper: 项数不同"))
    else:
        for n, (old, t) in enumerate(zip(prev.proper_torsions, cur.proper_torsions)):
            same = ((old.i, old.j, old.k, old.l, old.periodicity, old.source)
                    == (t.i, t.j, t.k, t.l, t.periodicity, t.source))
            val = (torsion_change_kj(old.force_constant, old.phase, t.force_constant, t.phase)
                   if same else float("inf"))
            terms.append((float(val), f"proper#{n}({t.i},{t.j},{t.k},{t.l};n={t.periodicity})"))
    by_kind: dict[str, float] = {"bond": 0.0, "angle": 0.0, "proper": 0.0}
    for val, label in terms:
        kind = label.split("(")[0].split("#")[0].split(":")[0]
        by_kind[kind] = max(by_kind.get(kind, 0.0), val)
    worst = sorted(terms, key=lambda t: -t[0])[:top]
    return {"max_kj": max((v for v, _ in terms), default=0.0),
            "max_by_kind_kj": by_kind,
            "worst": [{"term": label, "change_kj": val} for val, label in worst]}


def _json_float(x: float) -> float | str:
    return x if np.isfinite(x) else "inf"


def alternate(
    ir: ForceFieldIR,
    positions_nm: np.ndarray,
    mol,
    hessians: Sequence[CartesianHessian],
    *,
    fit_kwargs: dict,
    scan_cache: Path | None,
    charge_provider=None,
    max_rounds: int = DEFAULT_MAX_ROUNDS,
    eps_kj: float = DEFAULT_EPS_KJ,
):
    """跑交替协议。返回 (最终 IR, Hessian 几何, 最后一次 GlobalFitReport, AlternationReport)。

    ``hessians[0]`` 是 x0；其余是多构象（可空）。``fit_kwargs`` 原样传给 global_fit
    （调用方固定 prior/α/联合拟合等）。``positions_nm`` 是 derive-torsions 用过的坐标。"""
    from ffcompiler.bonded.global_fit import global_fit
    from ffcompiler.charge.apply import assign_charges
    from ffcompiler.torsion.mlp import refit_torsions

    if int(max_rounds) < 1:
        raise ValueError("max_rounds 必须 ≥ 1")
    if not eps_kj > 0.0:
        raise ValueError("eps_kj 必须为正数")
    hessians = tuple(hessians)
    report = AlternationReport(eps_kj=float(eps_kj), max_rounds=int(max_rounds),
                               charge_step=(charge_provider.method if charge_provider is not None
                                            else "keep"))
    prev = ir
    cur = ir
    pos = hessians[0].positions_nm
    fit_report = None
    for r in range(1, int(max_rounds) + 1):
        if charge_provider is not None:
            cur, _ = assign_charges(prev, charge_provider, positions_nm, mol, scan_cache=scan_cache)
        else:
            cur, _ = refit_torsions(prev, positions_nm, mol, scan_cache=scan_cache)
        cur, pos, fit_report = global_fit(
            cur, hessians[0], conformer_hessians=hessians[1:], **fit_kwargs)
        changes = parameter_changes(prev, cur)
        stale = staleness(cur, eps_kj=eps_kj)
        report.rounds.append({
            "round": r,
            "max_change_kj": _json_float(changes["max_kj"]),
            "max_change_by_kind_kj": {k: _json_float(v)
                                      for k, v in changes["max_by_kind_kj"].items()},
            "worst_terms": [{**w, "change_kj": _json_float(w["change_kj"])}
                            for w in changes["worst"]],
            "stale_with_eps": stale,
            "global_fit": {"n_at_bound": fit_report.n_at_bound,
                           "converged": fit_report.converged,
                           "rel_residual_fit": fit_report.rel_residual_fit,
                           "max_force_at_x0": fit_report.max_force_at_x0},
        })
        if fit_report.n_at_bound > 0:
            report.status = "failed_lower_bound"
            break
        if getattr(fit_report, "joint_fit", False) and not fit_report.converged:
            report.status = "failed_fit_not_converged"
            break
        if changes["max_kj"] <= eps_kj and not stale:
            report.status = "converged"
            break
        prev = cur
    else:
        report.status = "not_converged"
    cur = cur.replace_terms(provenance_update={"alternation": report.to_dict()})
    return cur, pos, fit_report, report
