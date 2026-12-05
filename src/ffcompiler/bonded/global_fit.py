"""QMDFF 式全局 Hessian 拟合（MVP-1b）与平衡几何联合拟合（MVP-8，opt-in）。

默认模型：H_ref − H_fixed = Σ_c s_c·k_c^prior·(Σ_{t∈c} b_tᵀb_t)，对 s ≥ 0 做
带 λ‖s−1‖² 正则的线性最小二乘（scipy.optimize.lsq_linear，下界 0）。
MVP-8 把 q⁰ 也作为有界变量，并加入 x₀ 处梯度匹配；用解析 Jacobian 的有界
least_squares 直接求解同一联合目标。数学定义见 docs/theory/hessian_methods.md §5。
"""

from __future__ import annotations

import hashlib
import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares, lsq_linear

from ffcompiler.bonded.assign import _derive_terms, check_hessian_topology
from ffcompiler.bonded.internal import (
    LinearAngleError,
    angle_value,
    bond_value,
    linear_angles,
    wilson_b,
)
from ffcompiler.bonded.staleness import h_fixed_snapshot
from ffcompiler.bonded.symmetry import term_classes
from ffcompiler.hessian.base import CartesianHessian, check_hessian, harmonic_frequencies
from ffcompiler.ir import Angle, Bond, ForceFieldIR
from ffcompiler.validation.vibrations import (
    _energy_at,
    _forces_at,
    _reference_context,
    ff_hessian,
    kabsch_rmsd,
    minimize_ff,
)

_BONDED_METHODS = ("mseminario", "m2seminario", "drih")


@dataclass(frozen=True)
class GlobalFitReport:
    alpha: float
    lam: float
    cond: float
    rel_residual_fit: float
    rel_residual_prior: float
    n_at_bound: int
    scale_by_class: dict[str, float]
    max_force_at_x0: float  # kJ/mol/nm
    subtract_fixed: bool
    joint_fit: bool = False
    solver: str = "lsq_linear"
    gradient_weight: float = 0.0
    iterations: int = 0
    converged: bool = True
    max_force_before_joint: float | None = None
    max_force_reduction: float | None = None
    q0_shift_by_class: dict[str, float] = field(default_factory=dict)
    q0_at_bound: int = 0
    cond_before: float | None = None
    cond_after: float | None = None
    frequency_rmse_before_cm: float | None = None
    frequency_rmse_after_cm: float | None = None
    optimized_geometry_rmsd_nm: float | None = None
    optimized_max_bond_shift_nm: float | None = None
    optimized_max_angle_shift_deg: float | None = None
    optimized_bond_shift_nm: dict[str, float] = field(default_factory=dict)
    optimized_angle_shift_deg: dict[str, float] = field(default_factory=dict)
    geometry_optimization_error: str | None = None
    n_conformers: int = 1
    per_conformer: list[dict] = field(default_factory=list)


def _term_label(atoms: tuple[int, ...]) -> str:
    if len(atoms) == 2:
        return f"bond({atoms[0]},{atoms[1]})"
    return f"angle({atoms[0]},{atoms[1]},{atoms[2]})"


def _prior_ks(
    ir: ForceFieldIR,
    h: CartesianHessian,
    *,
    prior_method: str,
    prior_ir: ForceFieldIR | None,
    symmetrize: bool,
    bonds: list[tuple[int, int]],
    angles: list[tuple[int, int, int]],
    allow_nonstationary: bool,
) -> np.ndarray:
    """每个待推导项的先验 k（½k 约定），与项顺序对齐。"""
    if prior_ir is not None:
        bond_k = {
            (min(b.i, b.j), max(b.i, b.j)): b.k for b in prior_ir.bonds
        }
        angle_k = {
            (min(a.i, a.k_atom), a.j, max(a.i, a.k_atom)): a.force_constant
            for a in prior_ir.angles
        }
        values = []
        for i, j in bonds:
            values.append(bond_k[(min(i, j), max(i, j))])
        for i, j, k_at in angles:
            values.append(angle_k[(min(i, k_at), j, max(i, k_at))])
        return np.array(values, dtype=np.float64)
    if prior_method not in _BONDED_METHODS:
        raise ValueError(f"未知先验方法 {prior_method!r}")
    terms = _derive_terms(h, ir, prior_method, bonds, angles, allow_nonstationary)
    if symmetrize:
        classes = term_classes(ir, [t.atoms for t in terms])
        terms, _ = _symmetrize(terms, classes)
    return np.array([t.k for t in terms], dtype=np.float64)


def _symmetrize(terms, classes):
    from ffcompiler.bonded.symmetry import symmetrize as sym

    return sym(terms, classes)


def _coordinate_hessians(
    pos: np.ndarray, coords: list[tuple[str, tuple[int, ...]]], step_nm: float
) -> np.ndarray:
    """内坐标二阶导 C_t = ∂²q_t/∂x²，由 Wilson B 的中心差分得到。

    键与角一视同仁：键长 r=|r_j−r_i| 的二阶导为 (I − ûûᵀ)/r，不为零。
    """
    n3 = 3 * pos.shape[0]
    result = np.empty((len(coords), n3, n3), dtype=np.float64)
    for axis in range(n3):
        plus = pos.copy()
        minus = pos.copy()
        plus[axis // 3, axis % 3] += step_nm
        minus[axis // 3, axis % 3] -= step_nm
        result[:, axis, :] = (wilson_b(plus, coords) - wilson_b(minus, coords)) / (2.0 * step_nm)
    return 0.5 * (result + result.transpose(0, 2, 1))


def _fixed_gradient(ir: ForceFieldIR, pos: np.ndarray) -> np.ndarray:
    """H_fixed 同一裁剪 IR 在 x₀ 处的梯度（kJ/mol/nm）。"""
    linear = set(linear_angles(pos, [(a.i, a.j, a.k_atom) for a in ir.angles]))
    fixed_ir = ir.replace_terms(
        bonds=(), angles=tuple(a for a in ir.angles if (a.i, a.j, a.k_atom) in linear)
    )
    return -_forces_at(_reference_context(fixed_ir), pos)


def _frequency_rmse(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean((a - b) ** 2)))


@dataclass(frozen=True)
class _ConformerBlock:
    """一个参考构象在联合目标里的全部数据（MVP-9；C = 1 时只有 x0 一块）。"""

    y: np.ndarray                    # vec(H_ref − H_fixed)
    g_fixed: np.ndarray              # x_c 处固定部分梯度
    q_values: np.ndarray             # 逐项 q_t(x_c)
    b_matrix: np.ndarray             # Wilson B @ x_c
    coordinate_hessians: np.ndarray  # C_t @ x_c


def _conformer_block(
    ir: ForceFieldIR,
    h: CartesianHessian,
    coords: list[tuple[str, tuple[int, ...]]],
    fd_step_nm: float,
) -> _ConformerBlock:
    pos = h.positions_nm
    h_ref = 0.5 * (h.hessian + h.hessian.T)
    h_fixed = ff_hessian(ir, pos, exclude_terms="bonds_angles", step_nm=fd_step_nm)
    return _ConformerBlock(
        y=(h_ref - h_fixed).ravel(),
        g_fixed=_fixed_gradient(ir, pos),
        q_values=np.array([
            bond_value(pos, *atoms) if kind == "bond" else angle_value(pos, *atoms)
            for kind, atoms in coords
        ]),
        b_matrix=wilson_b(pos, coords),
        coordinate_hessians=_coordinate_hessians(pos, coords, fd_step_nm),
    )


def _joint_fit_bounded(
    *,
    blocks: list[_ConformerBlock],
    classes: list[int],
    class_ids: list[int],
    members: dict[int, list[int]],
    class_index: dict[int, int],
    prior_by_class: np.ndarray,
    initial_scales: np.ndarray,
    q0_initial: np.ndarray,
    q0_limits: np.ndarray,
    lam: float,
    gradient_weight: float,
    max_iterations: int,
    tolerance: float,
) -> tuple[np.ndarray, np.ndarray, int, bool, float, float, float]:
    """联合有界最小二乘；固定 q⁰ 时对 k 的方程仍为线性最小二乘。

    残差按 [H_1, g_1, H_2, g_2, …, prior] 排列（§6.4.5）；只有 x0 一块时与 MVP-8
    的残差、Jacobian 逐元素相同。
    """
    row_class = np.array([class_index[cid] for cid in classes], dtype=int)
    n_c = len(class_ids)
    n3 = blocks[0].g_fixed.shape[0]
    sqrt_mu = math.sqrt(gradient_weight)
    sqrt_lam = math.sqrt(lam)
    bbs = [np.einsum("ti,tj->tij", blk.b_matrix, blk.b_matrix) for blk in blocks]

    def design(ib: int, q0_values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        blk = blocks[ib]
        delta = blk.q_values - q0_values[row_class]
        curvature = bbs[ib] + delta[:, None, None] * blk.coordinate_hessians
        gradient = delta[:, None] * blk.b_matrix
        d_h = np.column_stack([
            prior_by_class[ci] * curvature[members[cid]].sum(axis=0).ravel()
            for ci, cid in enumerate(class_ids)
        ])
        d_g = np.column_stack([
            prior_by_class[ci] * gradient[members[cid]].sum(axis=0)
            for ci, cid in enumerate(class_ids)
        ])
        return d_h, d_g

    def residual(x: np.ndarray) -> np.ndarray:
        scales, q0 = x[:n_c], x[n_c:]
        parts = []
        for ib, blk in enumerate(blocks):
            d_h, d_g = design(ib, q0)
            parts.append(blk.y - d_h @ scales)
            parts.append(sqrt_mu * (blk.g_fixed + d_g @ scales))
        parts.append(sqrt_lam * (scales - 1.0))
        return np.concatenate(parts)

    n_rows = sum(blk.y.shape[0] + n3 for blk in blocks) + n_c

    def jacobian(x: np.ndarray) -> np.ndarray:
        scales, q0 = x[:n_c], x[n_c:]
        jac = np.zeros((n_rows, 2 * n_c), dtype=np.float64)
        row = 0
        for ib, blk in enumerate(blocks):
            n_h = blk.y.shape[0]
            d_h, d_g = design(ib, q0)
            jac[row:row + n_h, :n_c] = -d_h
            jac[row + n_h:row + n_h + n3, :n_c] = sqrt_mu * d_g
            for ci, cid in enumerate(class_ids):
                rows = members[cid]
                jac[row:row + n_h, n_c + ci] = (
                    prior_by_class[ci] * scales[ci]
                    * blk.coordinate_hessians[rows].sum(axis=0)
                ).ravel()
                jac[row + n_h:row + n_h + n3, n_c + ci] = (
                    -sqrt_mu * prior_by_class[ci] * scales[ci] * blk.b_matrix[rows].sum(axis=0)
                )
            row += n_h + n3
        jac[row:, :n_c] = sqrt_lam * np.eye(n_c)
        return jac

    lower = np.concatenate([np.zeros(n_c), q0_initial - q0_limits])
    upper = np.concatenate([np.full(n_c, np.inf), q0_initial + q0_limits])
    result = least_squares(
        residual,
        np.concatenate([initial_scales, q0_initial]),
        jac=jacobian,
        bounds=(lower, upper),
        x_scale="jac",
        ftol=tolerance,
        xtol=tolerance,
        gtol=tolerance,
        max_nfev=max_iterations,
    )
    scales, q0 = result.x[:n_c], result.x[n_c:]
    d_h = np.vstack([design(ib, q0)[0] for ib in range(len(blocks))])
    y = np.concatenate([blk.y for blk in blocks])
    cond_after = float(np.linalg.cond(d_h))
    rel_fit = float(np.linalg.norm(y - d_h @ scales) / np.linalg.norm(y))
    rel_prior = float(np.linalg.norm(y - d_h @ np.ones(n_c)) / np.linalg.norm(y))
    return scales, q0, int(result.nfev), bool(result.success), rel_fit, rel_prior, cond_after


def _build_fitted_ir(
    *,
    ir: ForceFieldIR,
    coords: list[tuple[str, tuple[int, ...]]],
    classes: list[int],
    members: dict[int, list[int]],
    scales: np.ndarray,
    prior_by_class: np.ndarray,
    q0_by_class: dict[int, float],
    meta_common: dict[str, str | int | float | bool],
    bonded_provenance: dict,
    q0_shift_by_class: dict[int, float] | None = None,
) -> ForceFieldIR:
    """把逐类 k/q⁰ 写回 IR；默认路径与 MVP-1b 的写回顺序和字段保持一致。"""
    fitted: dict[tuple[int, ...], tuple[float, float, float, int]] = {}
    class_index = {cid: i for i, cid in enumerate(sorted(members))}
    for row, (kind, atoms) in enumerate(coords):
        cid = classes[row]
        ci = class_index[cid]
        key = (min(atoms), max(atoms)) if kind == "bond" else (
            min(atoms[0], atoms[2]), atoms[1], max(atoms[0], atoms[2])
        )
        fitted[key] = (
            float(scales[ci] * prior_by_class[ci]),
            float(q0_by_class[cid]),
            float(scales[ci]),
            cid,
        )

    def term_meta(cid: int, scale: float) -> dict[str, str | int | float | bool]:
        meta = dict(meta_common, scale=scale)
        if q0_shift_by_class is not None:
            meta["q0_shift"] = q0_shift_by_class[cid]
        return meta

    new_bonds = []
    for bond in ir.bonds:
        k, r0, scale, cid = fitted[(min(bond.i, bond.j), max(bond.i, bond.j))]
        new_bonds.append(
            Bond(i=bond.i, j=bond.j, r0=r0, k=k, source="global_fit",
                 meta=term_meta(cid, scale))
        )
    new_angles = []
    for angle in ir.angles:
        key = (min(angle.i, angle.k_atom), angle.j, max(angle.i, angle.k_atom))
        if key in fitted:
            k, theta0, scale, cid = fitted[key]
            new_angles.append(
                Angle(i=angle.i, j=angle.j, k_atom=angle.k_atom, theta0=theta0,
                      force_constant=k, source="global_fit",
                      meta=term_meta(cid, scale))
            )
        else:
            new_angles.append(
                Angle(i=angle.i, j=angle.j, k_atom=angle.k_atom,
                      theta0=angle.theta0, force_constant=angle.force_constant,
                      source=angle.source, meta=dict(angle.meta, linear_angle=True))
            )
    return ir.replace_terms(
        bonds=tuple(new_bonds), angles=tuple(new_angles),
        provenance_update={"bonded": dict(bonded_provenance)},
    )


def _per_conformer_report(
    *,
    ir: ForceFieldIR,
    hessians: tuple[CartesianHessian, ...],
    legacy_ir: ForceFieldIR,
    new_ir: ForceFieldIR,
    masses: np.ndarray,
    fd_step_nm: float,
) -> list[dict]:
    """逐构象诊断（MVP-9 §A）：x_c 处最大力、频率 RMSE（拟合前 = MVP-1b 结果，后 = 联合结果）、
    相对 x0 的参考能量与 FF 能量。只报数，不判定。"""
    ctx_before = _reference_context(legacy_ir)
    ctx_after = _reference_context(new_ir)
    rows = []
    for c, hc in enumerate(hessians):
        pos_c = hc.positions_nm
        f_ref = harmonic_frequencies(0.5 * (hc.hessian + hc.hessian.T), pos_c, masses)
        rows.append({
            "index": c,
            "max_force_before": float(np.abs(_forces_at(ctx_before, pos_c)).max()),
            "max_force_after": float(np.abs(_forces_at(ctx_after, pos_c)).max()),
            "frequency_rmse_before_cm": _frequency_rmse(f_ref, harmonic_frequencies(
                ff_hessian(legacy_ir, pos_c, step_nm=fd_step_nm), pos_c, masses)),
            "frequency_rmse_after_cm": _frequency_rmse(f_ref, harmonic_frequencies(
                ff_hessian(new_ir, pos_c, step_nm=fd_step_nm), pos_c, masses)),
            "energy_ref_kj": hc.energy_kj,
            "energy_ff_before_kj": _energy_at(ctx_before, pos_c),
            "energy_ff_after_kj": _energy_at(ctx_after, pos_c),
        })
    base = rows[0]
    for row in rows:
        row["rel_energy_ref_kj"] = (
            None if row["energy_ref_kj"] is None or base["energy_ref_kj"] is None
            else row["energy_ref_kj"] - base["energy_ref_kj"])
        row["rel_energy_ff_before_kj"] = row["energy_ff_before_kj"] - base["energy_ff_before_kj"]
        row["rel_energy_ff_after_kj"] = row["energy_ff_after_kj"] - base["energy_ff_after_kj"]
    return rows


def global_fit(
    ir: ForceFieldIR,
    h: CartesianHessian,
    *,
    prior_method: str = "mseminario",
    prior_ir: ForceFieldIR | None = None,
    alpha: float = 1e-3,
    symmetrize: bool = True,
    linear_angle_policy: str = "error",
    allow_nonstationary: bool = False,
    fd_step_nm: float = 1e-5,
    input_positions_nm: np.ndarray | None = None,
    subtract_fixed: bool = True,
    joint_fit: bool = False,
    gradient_weight: float = 4e4,
    q0_bond_limit_nm: float = 0.01,
    q0_angle_limit_rad: float = math.radians(3.0),
    max_fit_iterations: int = 50,
    fit_tolerance: float = 1e-8,
    conformer_hessians: Sequence[CartesianHessian] = (),
) -> tuple[ForceFieldIR, np.ndarray, GlobalFitReport]:
    """全局 Hessian 拟合（MVP-1b，§2.9）。返回 (新 IR, Hessian 几何, 报告)。

    拟合目标 y = vec(H_ref − H_fixed)，H_ref 取 h.hessian（对称化），H_fixed 为
    IR 去掉待推导 bond/angle 后在 x₀ 的 FF Hessian（subtract_fixed=False 时为 0，
    仅供诊断）。symmetrize=False 时每项自成一类。线性键角按策略处理：
    "error" 抛 LinearAngleError；"library" 保留原参数并留在固定部分。
    不在此处调用 validate：下界命中的类会得到 k=0（计划 T22 用例 4）。

    joint_fit=True 时启用 MVP-8：k 与 q⁰ 联合有界最小二乘，并匹配 x₀ 处梯度。
    gradient_weight 为 μ（nm⁻²），q0_*_limit 为相对 q(x₀) 的偏移上限，
    max_fit_iterations 为 least_squares 的最大函数求值次数。线性角拒绝联合拟合。

    conformer_hessians（MVP-9，§6.4.5）：x0 之外的参考构象 Hessian，需 joint_fit=True。
    k 与 q⁰ 全部构象共享；先验、q⁰ 初值与边界仍取自 x0（h）；各构象的 H_fixed、
    g_fixed 在各自几何上求值；provider/method 必须与 h 相同（禁止混源）。
    为空时与 MVP-8 逐位相同。
    """
    conformer_hessians = tuple(conformer_hessians)
    if conformer_hessians and not joint_fit:
        raise ValueError("conformer_hessians（多构象，MVP-9）需要 joint_fit=True")
    if linear_angle_policy not in ("error", "library"):
        raise ValueError(f"未知 linear_angle_policy {linear_angle_policy!r}")
    if joint_fit:
        if not subtract_fixed:
            raise ValueError("joint_fit 需要 subtract_fixed=True（梯度匹配依赖固定部分）")
        controls = {
            "gradient_weight": gradient_weight,
            "q0_bond_limit_nm": q0_bond_limit_nm,
            "q0_angle_limit_rad": q0_angle_limit_rad,
            "fit_tolerance": fit_tolerance,
        }
        for name, value in controls.items():
            if not np.isfinite(value) or value < 0.0 or (name != "gradient_weight" and value == 0.0):
                raise ValueError(f"{name} 必须为{'非负' if name == 'gradient_weight' else '正'}有限数")
        if not isinstance(max_fit_iterations, (int, np.integer)) or max_fit_iterations <= 0:
            raise ValueError("max_fit_iterations 必须为正整数")
        if not np.isfinite(fd_step_nm) or fd_step_nm <= 0.0:
            raise ValueError("fd_step_nm 必须为正有限数")
    check_hessian_topology(ir, h, input_positions_nm)
    check_hessian(
        h, np.array([a.mass for a in ir.atoms]), allow_nonstationary=allow_nonstationary
    )
    pos = h.positions_nm
    for c, hc in enumerate(conformer_hessians, start=1):
        if (hc.provider, hc.method) != (h.provider, h.method):
            raise ValueError(
                f"构象 {c} 的 Hessian 来源 {hc.provider}/{hc.method} 与 x0 的 "
                f"{h.provider}/{h.method} 不同（§6.4.5 禁止混源）")
        check_hessian_topology(ir, hc, pos)
        check_hessian(
            hc, np.array([a.mass for a in ir.atoms]), allow_nonstationary=allow_nonstationary
        )
    n3 = 3 * pos.shape[0]

    bonds = [(b.i, b.j) for b in ir.bonds]
    angles = [(a.i, a.j, a.k_atom) for a in ir.angles]
    linear = {(min(i, k), j, max(i, k)) for i, j, k in linear_angles(pos, angles)}
    if linear and linear_angle_policy == "error":
        raise LinearAngleError(sorted(linear))
    if joint_fit and linear:
        raise ValueError(
            "joint_fit 不支持线性角（> 175°）："
            f"{sorted(linear)}；该几何下 angle 的 Cartesian Hessian 不唯一。"
            "请使用默认 global_fit，或先改用非线性参考几何。"
        )
    for c, hc in enumerate(conformer_hessians, start=1):
        linear_c = linear_angles(hc.positions_nm, angles)
        if linear_c:
            raise ValueError(
                f"joint_fit 不支持线性角（> 175°）：构象 {c} 有 {sorted(linear_c)}")
    angles_for_fit = [
        a for a in angles if (min(a[0], a[2]), a[1], max(a[0], a[2])) not in linear
    ]

    # 先验（逐项，与 coords 顺序对齐）
    k_prior = _prior_ks(
        ir, h, prior_method=prior_method, prior_ir=prior_ir, symmetrize=symmetrize,
        bonds=bonds, angles=angles_for_fit, allow_nonstationary=allow_nonstationary,
    )

    h_ref = 0.5 * (h.hessian + h.hessian.T)
    h_fixed = (
        ff_hessian(ir, pos, exclude_terms="bonds_angles", step_nm=fd_step_nm)
        if subtract_fixed
        else np.zeros((n3, n3))
    )

    # 等价类：symmetrize=False 时每项自成一类（§2.9）
    coords = [("bond", b) for b in bonds] + [("angle", a) for a in angles_for_fit]
    if symmetrize:
        classes = list(term_classes(ir, [c[1] for c in coords]))
    else:
        classes = list(range(len(coords)))
    class_ids = sorted(set(classes))
    class_index = {cid: i for i, cid in enumerate(class_ids)}
    members: dict[int, list[int]] = {cid: [] for cid in class_ids}
    for row, cls in enumerate(classes):
        members[cls].append(row)

    # 设计矩阵：D[:,c] = k_prior_c · vec(Σ_{t∈c} b_t b_tᵀ)
    b_matrix = wilson_b(pos, coords)
    prior_by_class = np.array([np.mean(k_prior[members[cid]]) for cid in class_ids])
    columns = []
    for cid, k_c in zip(class_ids, prior_by_class):
        rows = b_matrix[members[cid]]
        columns.append(k_c * (rows.T @ rows).ravel())
    d_matrix = np.column_stack(columns)
    y = (h_ref - h_fixed).ravel()

    n_c = len(class_ids)
    lam = alpha * float(np.trace(d_matrix.T @ d_matrix)) / n_c
    if alpha > 0.0:
        a_aug = np.vstack([d_matrix, np.sqrt(lam) * np.eye(n_c)])
        b_aug = np.concatenate([y, np.sqrt(lam) * np.ones(n_c)])
    else:
        a_aug, b_aug = d_matrix, y
    scales = lsq_linear(a_aug, b_aug, bounds=(0.0, np.inf), lsq_solver="exact").x

    rel_prior = float(np.linalg.norm(y - d_matrix @ np.ones(n_c)) / np.linalg.norm(y))
    rel_fit = float(np.linalg.norm(y - d_matrix @ scales) / np.linalg.norm(y))
    n_at_bound = int(np.sum(scales <= 1e-10))

    values = np.array([
        bond_value(pos, *c[1]) if c[0] == "bond" else angle_value(pos, *c[1]) for c in coords
    ])
    q0_initial = np.array([np.mean(values[members[cid]]) for cid in class_ids])
    q0_by_class = {cid: float(q0_initial[ci]) for ci, cid in enumerate(class_ids)}
    cond_before = float(np.linalg.cond(d_matrix))
    cond_after = cond_before
    iterations = 0
    converged = True
    q0_at_bound = 0
    q0_shift_by_class: dict[str, float] = {}
    q0_shift_by_id: dict[int, float] = {}

    meta_common = {
        "prior_method": "prior_ir" if prior_ir is not None else prior_method,
        "alpha": alpha,
        "symmetrized": symmetrize,
        "subtract_fixed": subtract_fixed,
    }
    bonded_provenance = {
        "method": "global_fit",
        "prior": "prior_ir" if prior_ir is not None else prior_method,
        "alpha": alpha,
        "symmetrized": symmetrize,
        "subtract_fixed": subtract_fixed,
        "linear_angle_policy": linear_angle_policy,
        "n_at_bound": n_at_bound,
        "rel_residual_fit": rel_fit,
        "h_fixed_dependency": {
            "inputs": h_fixed_snapshot(ir),
            "hessian": {
                "provider": h.provider,
                "method": h.method,
                "sha256": h.source_sha256,
                "positions_sha256": hashlib.sha256(
                    np.ascontiguousarray(h.positions_nm).tobytes()
                ).hexdigest(),
            },
            "fd_step_nm": fd_step_nm if subtract_fixed else None,
        },
    }
    new_ir = _build_fitted_ir(
        ir=ir, coords=coords, classes=classes, members=members, scales=scales,
        prior_by_class=prior_by_class, q0_by_class=q0_by_class,
        meta_common=meta_common, bonded_provenance=bonded_provenance,
    )
    legacy_ir = new_ir
    max_force_before = (
        float(np.abs(_forces_at(_reference_context(legacy_ir), pos)).max())
        if joint_fit else None
    )

    ran_joint = joint_fit and (gradient_weight > 0.0 or bool(conformer_hessians))
    if conformer_hessians:
        # λ = α·trace(DᵀD)/n_c，D 为全部构象的堆叠设计矩阵（C = 1 时即上面的 lam）
        extra = 0.0
        for hc in conformer_hessians:
            b_c = wilson_b(hc.positions_nm, coords)
            for cid, k_c in zip(class_ids, prior_by_class):
                rows = b_c[members[cid]]
                col = k_c * (rows.T @ rows).ravel()
                extra += float(col @ col)
        lam = alpha * (float(np.trace(d_matrix.T @ d_matrix)) + extra) / n_c

    if ran_joint:
        q0_limits = np.array([
            q0_bond_limit_nm if coords[members[cid][0]][0] == "bond" else q0_angle_limit_rad
            for cid in class_ids
        ])
        for cid in class_ids:
            kinds = {coords[row][0] for row in members[cid]}
            if len(kinds) != 1:
                raise ValueError("对称等价类不能混合 bond 与 angle")
        blocks = [_ConformerBlock(
            y=y, g_fixed=_fixed_gradient(ir, pos), q_values=values, b_matrix=b_matrix,
            coordinate_hessians=_coordinate_hessians(pos, coords, fd_step_nm),
        )]
        blocks += [_conformer_block(ir, hc, coords, fd_step_nm) for hc in conformer_hessians]
        (
            scales, q0_values, iterations, converged, rel_fit, rel_prior, cond_after,
        ) = _joint_fit_bounded(
            blocks=blocks, classes=classes, class_ids=class_ids,
            members=members, class_index=class_index,
            prior_by_class=prior_by_class, initial_scales=scales,
            q0_initial=q0_initial, q0_limits=q0_limits, lam=lam,
            gradient_weight=gradient_weight, max_iterations=max_fit_iterations,
            tolerance=fit_tolerance,
        )
        n_at_bound = int(np.sum(scales <= 1e-10))
        q0_by_class = {cid: float(q0_values[ci]) for ci, cid in enumerate(class_ids)}
        q0_shift_by_id = {
            cid: float(q0_values[ci] - q0_initial[ci]) for ci, cid in enumerate(class_ids)
        }
        q0_shift_by_class = {
            _term_label(coords[members[cid][0]][1]): q0_shift_by_id[cid]
            for cid in class_ids
        }
        q0_at_bound = int(np.sum(np.isclose(
            np.abs(q0_values - q0_initial), q0_limits, rtol=1e-7, atol=1e-12
        )))
        meta_common.update({
            "joint_fit": True,
            "gradient_weight": gradient_weight,
            "q0_bond_limit_nm": q0_bond_limit_nm,
            "q0_angle_limit_rad": q0_angle_limit_rad,
            "max_fit_iterations": max_fit_iterations,
            "fit_tolerance": fit_tolerance,
            "iterations": iterations,
            "converged": converged,
            "q0_at_bound": q0_at_bound,
        })
        bonded_provenance.update({
            "joint_fit": True,
            "solver": "bounded_least_squares",
            "gradient_weight": gradient_weight,
            "q0_bond_limit_nm": q0_bond_limit_nm,
            "q0_angle_limit_rad": q0_angle_limit_rad,
            "max_fit_iterations": max_fit_iterations,
            "fit_tolerance": fit_tolerance,
            "iterations": iterations,
            "converged": converged,
            "q0_at_bound": q0_at_bound,
            "q0_shift_by_class": q0_shift_by_class,
            "n_at_bound": n_at_bound,
            "rel_residual_fit": rel_fit,
            "cond_before": cond_before,
            "cond_after": cond_after,
        })
        new_ir = _build_fitted_ir(
            ir=ir, coords=coords, classes=classes, members=members, scales=scales,
            prior_by_class=prior_by_class, q0_by_class=q0_by_class,
            meta_common=meta_common, bonded_provenance=bonded_provenance,
            q0_shift_by_class=q0_shift_by_id,
        )
    elif joint_fit:
        meta_common.update({"joint_fit": True, "gradient_weight": 0.0})
        bonded_provenance.update({
            "joint_fit": True, "solver": "lsq_linear", "gradient_weight": 0.0,
        })
        new_ir = _build_fitted_ir(
            ir=ir, coords=coords, classes=classes, members=members, scales=scales,
            prior_by_class=prior_by_class, q0_by_class=q0_by_class,
            meta_common=meta_common, bonded_provenance=bonded_provenance,
        )

    scale_by_class = {
        _term_label(coords[members[cid][0]][1]): float(scales[class_index[cid]])
        for cid in class_ids
    }

    max_force = float(np.abs(_forces_at(_reference_context(new_ir), pos)).max())
    frequency_before = frequency_after = None
    optimized_rmsd = optimized_max_bond = optimized_max_angle = None
    optimized_bond_shifts: dict[str, float] = {}
    optimized_angle_shifts: dict[str, float] = {}
    geometry_error = None
    max_force_reduction = None
    per_conformer: list[dict] = []
    if joint_fit:
        masses = np.array([a.mass for a in ir.atoms])
        f_ref = harmonic_frequencies(h_ref, pos, masses)
        legacy_hessian = ff_hessian(legacy_ir if ran_joint else new_ir, pos,
                                    step_nm=fd_step_nm)
        frequency_before = _frequency_rmse(
            f_ref, harmonic_frequencies(legacy_hessian, pos, masses)
        )
        frequency_after = _frequency_rmse(
            f_ref, harmonic_frequencies(ff_hessian(new_ir, pos, step_nm=fd_step_nm), pos, masses)
        )
        max_force_reduction = float(max_force_before - max_force)
        try:
            optimized = minimize_ff(new_ir, pos)
        except RuntimeError as exc:
            geometry_error = str(exc)
        else:
            optimized_rmsd = kabsch_rmsd(pos, optimized)
            for bond in ir.bonds:
                label = _term_label((min(bond.i, bond.j), max(bond.i, bond.j)))
                shift = float(bond_value(optimized, bond.i, bond.j)
                              - bond_value(pos, bond.i, bond.j))
                optimized_bond_shifts[label] = shift
            for angle in ir.angles:
                label = _term_label((min(angle.i, angle.k_atom), angle.j,
                                     max(angle.i, angle.k_atom)))
                shift = float(math.degrees(angle_value(optimized, angle.i, angle.j, angle.k_atom)
                                           - angle_value(pos, angle.i, angle.j, angle.k_atom)))
                optimized_angle_shifts[label] = shift
            optimized_max_bond = float(max(map(abs, optimized_bond_shifts.values()), default=0.0))
            optimized_max_angle = float(max(map(abs, optimized_angle_shifts.values()), default=0.0))
        bonded_provenance.update({
            "max_force_before_joint": max_force_before,
            "max_force_after_joint": max_force,
            "max_force_reduction": max_force_reduction,
            "frequency_rmse_before_cm": frequency_before,
            "frequency_rmse_after_cm": frequency_after,
            "optimized_geometry_rmsd_nm": optimized_rmsd,
            "optimized_max_bond_shift_nm": optimized_max_bond,
            "optimized_max_angle_shift_deg": optimized_max_angle,
            "geometry_optimization_error": geometry_error,
        })
        if conformer_hessians:
            per_conformer = _per_conformer_report(
                ir=ir, hessians=(h, *conformer_hessians), legacy_ir=legacy_ir, new_ir=new_ir,
                masses=masses, fd_step_nm=fd_step_nm,
            )
            bonded_provenance.update({
                "n_conformers": 1 + len(conformer_hessians),
                "lam_joint": lam,
                "conformer_hessians": [
                    {
                        "provider": hc.provider,
                        "method": hc.method,
                        "sha256": hc.source_sha256,
                        "positions_sha256": hashlib.sha256(
                            np.ascontiguousarray(hc.positions_nm).tobytes()
                        ).hexdigest(),
                        "energy_kj": hc.energy_kj,
                    }
                    for hc in conformer_hessians
                ],
                "per_conformer": per_conformer,
            })
        new_ir = new_ir.replace_terms(provenance_update={"bonded": bonded_provenance})

    report = GlobalFitReport(
        alpha=alpha,
        lam=lam,
        cond=cond_after if joint_fit else cond_before,
        rel_residual_fit=rel_fit,
        rel_residual_prior=rel_prior,
        n_at_bound=n_at_bound,
        scale_by_class=scale_by_class,
        max_force_at_x0=max_force,
        subtract_fixed=subtract_fixed,
        joint_fit=joint_fit,
        solver="bounded_least_squares" if ran_joint else "lsq_linear",
        gradient_weight=gradient_weight if joint_fit else 0.0,
        iterations=iterations,
        converged=converged,
        max_force_before_joint=max_force_before if joint_fit else None,
        max_force_reduction=max_force_reduction,
        q0_shift_by_class=q0_shift_by_class,
        q0_at_bound=q0_at_bound,
        cond_before=cond_before if joint_fit else None,
        cond_after=cond_after if joint_fit else None,
        frequency_rmse_before_cm=frequency_before,
        frequency_rmse_after_cm=frequency_after,
        optimized_geometry_rmsd_nm=optimized_rmsd,
        optimized_max_bond_shift_nm=optimized_max_bond,
        optimized_max_angle_shift_deg=optimized_max_angle,
        optimized_bond_shift_nm=optimized_bond_shifts,
        optimized_angle_shift_deg=optimized_angle_shifts,
        geometry_optimization_error=geometry_error,
        n_conformers=1 + len(conformer_hessians),
        per_conformer=per_conformer,
    )
    return new_ir, pos, report
