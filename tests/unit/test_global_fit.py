"""T22：全局 Hessian 拟合（MVP-1b）的必测用例。

自洽构造按计划 T22 用例 2：ethanol GAFF2 IR 的 bond/angle 平衡值设成 x₀ 上的值，
H_ref = 该 IR 的完整 FF Hessian（含 torsion、非键），以 CartesianHessian 传入。
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from ffcompiler.bonded.assign import TopologyMismatchError
from ffcompiler.bonded.global_fit import GlobalFitReport, global_fit
from ffcompiler.bonded.internal import angle_value, bond_value, linear_angles, wilson_b
from ffcompiler.hessian.base import CartesianHessian, HessianQualityError
from ffcompiler.hessian.xtb import read_xtb_hessian
from ffcompiler.importers import from_amber
from ffcompiler.ir import Angle, Atom, Bond, ForceFieldIR
from ffcompiler.ir.topology import bond_graph
from ffcompiler.validation.vibrations import ff_hessian

REPO = Path(__file__).resolve().parents[2]
GAFF2 = REPO / "tests" / "fixtures" / "gaff2"
XTB_FIXTURE = REPO / "tests" / "fixtures" / "hessian" / "xtb_ethanol_gfn2"
SEED = 20261004


def _load_ir(name: str) -> tuple[ForceFieldIR, np.ndarray]:
    mdir = GAFF2 / name
    return from_amber(
        mdir / f"{name}.prmtop", mdir / f"{name}.inpcrd", mdir / f"{name}.sdf"
    )


def _at_x0(ir: ForceFieldIR, x0: np.ndarray) -> ForceFieldIR:
    """把全部 bond/angle 平衡值设成 x₀ 上的值（q⁰ = q(x₀)）。"""
    return ir.replace_terms(
        bonds=tuple(
            Bond(i=b.i, j=b.j, r0=bond_value(x0, b.i, b.j), k=b.k,
                 source=b.source, meta=dict(b.meta))
            for b in ir.bonds
        ),
        angles=tuple(
            Angle(i=a.i, j=a.j, k_atom=a.k_atom,
                  theta0=angle_value(x0, a.i, a.j, a.k_atom),
                  force_constant=a.force_constant, source=a.source, meta=dict(a.meta))
            for a in ir.angles
        ),
    )


def _ff_reference(ir: ForceFieldIR, x0: np.ndarray) -> CartesianHessian:
    return CartesianHessian(
        atomic_numbers=np.array([a.atomic_number for a in ir.atoms]),
        positions_nm=x0, hessian=ff_hessian(ir, x0), gradient=None, energy_kj=None,
        provider="test", method="ff",
    )


def _ethanol_fixture() -> tuple[ForceFieldIR, np.ndarray, CartesianHessian]:
    ir, _ = _load_ir("ethanol")
    x0 = read_xtb_hessian(
        XTB_FIXTURE / "hessian", XTB_FIXTURE / "xtbopt.xyz", method="gfn2"
    ).positions_nm
    ir0 = _at_x0(ir, x0)
    return ir0, x0, _ff_reference(ir0, x0)


def _rng_priors(ir0: ForceFieldIR) -> ForceFieldIR:
    rng = np.random.default_rng(SEED)
    new_bonds = tuple(
        Bond(i=b.i, j=b.j, r0=b.r0, k=b.k * rng.uniform(0.5, 1.5),
             source=b.source, meta=dict(b.meta))
        for b in ir0.bonds
    )
    new_angles = tuple(
        Angle(i=a.i, j=a.j, k_atom=a.k_atom, theta0=a.theta0,
              force_constant=a.force_constant * rng.uniform(0.5, 1.5),
              source=a.source, meta=dict(a.meta))
        for a in ir0.angles
    )
    return ir0.replace_terms(bonds=new_bonds, angles=new_angles)


def _worst_rel_error(fitted: ForceFieldIR, truth_ir: ForceFieldIR) -> float:
    truth = {("b", b.i, b.j): b.k for b in truth_ir.bonds}
    truth.update({("a", a.i, a.j, a.k_atom): a.force_constant for a in truth_ir.angles})
    worst = 0.0
    for b in fitted.bonds:
        ref = truth[("b", b.i, b.j)]
        worst = max(worst, abs(b.k - ref) / ref)
    for a in fitted.angles:
        ref = truth[("a", a.i, a.j, a.k_atom)]
        worst = max(worst, abs(a.force_constant - ref) / ref)
    return worst


def test_global_fit_self_consistent_recovery() -> None:
    """用例 2：α=0 时 symmetrize 关/开都精确恢复真值（≤1e-5）。"""
    ir0, x0, h = _ethanol_fixture()
    prior_ir = _rng_priors(ir0)
    for sym in (False, True):
        new_ir, _, report = global_fit(ir0, h, prior_ir=prior_ir, alpha=0.0, symmetrize=sym)
        worst = _worst_rel_error(new_ir, ir0)
        print(f"symmetrize={sym}: 恢复最大相对误差 {worst:.3e}")
        assert worst <= 1e-5
        assert report.n_at_bound == 0


def test_fit_uses_reference_hessian() -> None:
    """拟合目标必须是 h.hessian：不扣固定部分、α=0 时 H_ref×2 ⇒ 全部 k×2。"""
    ir0, x0, h = _ethanol_fixture()
    h2 = CartesianHessian(
        atomic_numbers=h.atomic_numbers, positions_nm=x0, hessian=2.0 * h.hessian,
        gradient=None, energy_kj=None, provider="test", method="ff",
    )
    kw = dict(prior_ir=_rng_priors(ir0), alpha=0.0, symmetrize=False, subtract_fixed=False)
    fit1, _, _ = global_fit(ir0, h, **kw)
    fit2, _, _ = global_fit(ir0, h2, **kw)
    for b1, b2 in zip(fit1.bonds, fit2.bonds):
        assert b2.k == pytest.approx(2.0 * b1.k, rel=1e-9)


def test_symmetrize_false_fits_each_term_separately() -> None:
    """§2.9：symmetrize=False 时每项自成一类——等价项真值不同也要各自恢复。"""
    ir, _ = _load_ir("ethanol")
    _, x0, _ = _ethanol_fixture()
    graph = bond_graph(ir)
    carbon0 = next(i for i in graph if len(graph[i]) == 4
                   and sum(ir.atoms[j].atomic_number == 1 for j in graph[i]) == 3)
    target = next(b for b in ir.bonds if carbon0 in (b.i, b.j)
                  and ir.atoms[b.j if b.i == carbon0 else b.i].atomic_number == 1)
    bumped = ir.replace_terms(bonds=tuple(
        Bond(i=b.i, j=b.j, r0=b.r0, k=b.k * (1.3 if b is target else 1.0),
             source=b.source, meta=dict(b.meta))
        for b in ir.bonds
    ))
    ir0 = _at_x0(bumped, x0)
    new_ir, _, _ = global_fit(
        ir0, _ff_reference(ir0, x0), prior_ir=_rng_priors(ir0), alpha=0.0, symmetrize=False
    )
    assert _worst_rel_error(new_ir, ir0) <= 1e-5


def test_subtract_fixed_necessity() -> None:
    """用例 3：同一构造下不扣除固定部分，恢复误差 > 1e-2（全部 k，与用例 2 同口径）。"""
    ir0, x0, h = _ethanol_fixture()
    prior_ir = _rng_priors(ir0)
    new_no, _, report_no = global_fit(
        ir0, h, prior_ir=prior_ir, alpha=0.0, symmetrize=False, subtract_fixed=False,
    )
    worst_no = _worst_rel_error(new_no, ir0)
    print(f"不扣除固定部分：恢复最大相对误差 {worst_no:.3e}")
    assert worst_no > 1e-2
    assert report_no.subtract_fixed is False
    assert all(b.meta["subtract_fixed"] is False for b in new_no.bonds)


def _diatomic(k_ir: float, k_hessian: float) -> tuple[ForceFieldIR, CartesianHessian]:
    pos = np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]])
    b_row = wilson_b(pos, [("bond", (0, 1))])[0]
    atoms = tuple(
        Atom(index=i, name=f"A{i}", element="H", atomic_number=1, mass=1.008,
             atom_type="T", formal_charge=0, partial_charge=0.0, sigma=0.3, epsilon=0.0)
        for i in range(2)
    )
    ir = ForceFieldIR(
        name="diatomic", atoms=atoms,
        bonds=(Bond(i=0, j=1, r0=0.1, k=k_ir, source="t"),),
        angles=(), proper_torsions=(), impropers=(),
        exclusions=((0, 1),), pairs14=(), total_charge=0,
        forcefield_family="amber", combination_rule="lorentz-berthelot",
        coulomb_14_scale=1.0, vdw_14_scale=1.0,
    )
    h = CartesianHessian(
        atomic_numbers=np.array([1, 1]), positions_nm=pos,
        hessian=k_hessian * np.outer(b_row, b_row),
        gradient=np.zeros(6), energy_kj=None, provider="test", method="synthetic",
    )
    return ir, h


def test_lower_bound_hit() -> None:
    """用例 4：H_ref 给负曲率（−5，虚频 ≈ −17 cm⁻¹ 只警告），先验 +5 ⇒ 无约束解 s=−1，拟合后 s=0。"""
    ir, h = _diatomic(k_ir=5.0, k_hessian=-5.0)
    new_ir, _, report = global_fit(ir, h, prior_ir=ir, alpha=0.0, symmetrize=False)
    assert report.n_at_bound == 1
    assert new_ir.bonds[0].k == pytest.approx(0.0, abs=1e-12)
    assert np.isfinite(report.max_force_at_x0)


def test_report_fields_and_meta() -> None:
    """用例 5 + T22 规格：报告字段有限，meta 含 prior_method、alpha、scale、subtract_fixed。"""
    ir0, x0, h = _ethanol_fixture()
    new_ir, _, report = global_fit(ir0, h, prior_ir=_rng_priors(ir0), alpha=1e-3, symmetrize=True)
    assert np.isfinite(report.cond) and report.cond > 0
    assert np.isfinite(report.rel_residual_fit) and report.rel_residual_fit >= 0
    assert np.isfinite(report.rel_residual_prior) and report.rel_residual_prior >= 0
    assert report.rel_residual_fit <= report.rel_residual_prior + 1e-12
    assert np.isfinite(report.max_force_at_x0) and report.max_force_at_x0 > 0
    assert report.lam > 0 and report.alpha > 0
    assert report.subtract_fixed is True
    for term in (*new_ir.bonds, *new_ir.angles):
        assert term.source == "global_fit"
        assert term.meta["prior_method"] == "prior_ir"
        assert term.meta["alpha"] == 1e-3
        assert term.meta["subtract_fixed"] is True
        assert np.isfinite(term.meta["scale"])


def test_symmetrize_averages_equilibrium_values() -> None:
    """§2.9 第 1 条：对称化时平衡值取类内平均（CH3 三个 C-H 的 r0 相同）。"""
    ir, positions = _load_ir("ethanol")
    h = read_xtb_hessian(XTB_FIXTURE / "hessian", XTB_FIXTURE / "xtbopt.xyz", method="gfn2")
    new_ir, _, _ = global_fit(ir, h, prior_method="m2seminario", symmetrize=True,
                              input_positions_nm=positions)
    graph = bond_graph(ir)
    carbon0 = next(i for i in graph if len(graph[i]) == 4
                   and sum(ir.atoms[j].atomic_number == 1 for j in graph[i]) == 3)
    r0s = {b.r0 for b in new_ir.bonds if carbon0 in (b.i, b.j)
           and ir.atoms[b.j if b.i == carbon0 else b.i].atomic_number == 1}
    assert len(r0s) == 1


def test_topology_checks() -> None:
    """Review Focus 1：原子顺序打乱、或键长与输入几何不符 → TopologyMismatchError。"""
    ir, positions = _load_ir("ethanol")
    h = read_xtb_hessian(XTB_FIXTURE / "hessian", XTB_FIXTURE / "xtbopt.xyz", method="gfn2")
    perm = np.arange(len(h.atomic_numbers))[::-1]
    order = (3 * perm[:, None] + np.arange(3)).ravel()
    shuffled = CartesianHessian(
        atomic_numbers=h.atomic_numbers[perm], positions_nm=h.positions_nm[perm],
        hessian=h.hessian[np.ix_(order, order)], gradient=None, energy_kj=None,
        provider="xtb", method="gfn2",
    )
    with pytest.raises(TopologyMismatchError):
        global_fit(ir, shuffled, prior_method="m2seminario")
    stretched_input = positions.copy()
    stretched_input[2] = positions[1] + 1.5 * (positions[2] - positions[1])
    with pytest.raises(TopologyMismatchError, match=r"1, 2"):
        global_fit(ir, h, prior_method="m2seminario", input_positions_nm=stretched_input)


def test_invalid_linear_angle_policy_rejected() -> None:
    ir0, _, h = _ethanol_fixture()
    with pytest.raises(ValueError, match="linear_angle_policy"):
        global_fit(ir0, h, prior_ir=ir0, linear_angle_policy="ignore")


def test_nonstationary_rejected() -> None:
    """用例 6（Review Focus 3）。"""
    ir0, x0, h = _ethanol_fixture()
    h_bad = CartesianHessian(
        atomic_numbers=h.atomic_numbers, positions_nm=x0,
        hessian=h.hessian, gradient=np.full(h.hessian.shape[0], 100.0),
        energy_kj=None, provider="test", method="ff",
    )
    with pytest.raises(HessianQualityError):
        global_fit(ir0, h_bad, prior_method="m2seminario")


@pytest.mark.parametrize("prior_method", ["mseminario", "m2seminario", "drih"])
def test_prior_methods(prior_method: str) -> None:
    """prior_method 接受全部 BondedMethod（计划 T22 接口）。"""
    ir, positions = _load_ir("ethanol")
    h = read_xtb_hessian(XTB_FIXTURE / "hessian", XTB_FIXTURE / "xtbopt.xyz", method="gfn2")
    new_ir, _, report = global_fit(ir, h, prior_method=prior_method,
                                   input_positions_nm=positions)
    assert report.rel_residual_fit <= report.rel_residual_prior + 1e-12
    assert all(b.meta["prior_method"] == prior_method for b in new_ir.bonds)


def _harmonic_reference(ir: ForceFieldIR, pos: np.ndarray) -> CartesianHessian:
    """仅由非线性 bond/angle 谐振项构成的合法参考 Hessian。"""
    angles = [(a.i, a.j, a.k_atom) for a in ir.angles]
    linear = {(min(i, k), j, max(i, k)) for i, j, k in linear_angles(pos, angles)}
    coords = [("bond", (b.i, b.j)) for b in ir.bonds] + [
        ("angle", a) for a in angles if (min(a[0], a[2]), a[1], max(a[0], a[2])) not in linear
    ]
    ks = np.array(
        [b.k for b in ir.bonds]
        + [a.force_constant for a in ir.angles
           if (min(a.i, a.k_atom), a.j, max(a.i, a.k_atom)) not in linear]
    )
    b_matrix = wilson_b(pos, coords)
    return CartesianHessian(
        atomic_numbers=np.array([a.atomic_number for a in ir.atoms]),
        positions_nm=pos, hessian=(b_matrix.T * ks) @ b_matrix,
        gradient=None, energy_kj=None, provider="test", method="harmonic",
    )


def _charged_diatomic() -> tuple[ForceFieldIR, ForceFieldIR, CartesianHessian]:
    """x₀ 处总梯度为零，但 GAFF2 风格的 q⁰=q(x₀) 会留下固定非键梯度。"""
    pos = np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]])
    true_r0, true_k = 0.1002, 1000.0
    # Coulomb 梯度 g_r = −C·q₁q₂/r² = +0.2 kJ/mol/nm，
    # 与谐振项 k·(r−r₀) = −0.2 抵消；固定曲率为 −40。
    from ffcompiler.ir.energy import COULOMB_KJ_NM

    charge = float(np.sqrt(0.2 * 0.1**2 / COULOMB_KJ_NM))
    atoms = tuple(
        Atom(index=i, name=f"A{i}", element="H", atomic_number=1, mass=1.008,
             atom_type="T", formal_charge=0,
             partial_charge=charge if i == 0 else -charge,
             sigma=0.3, epsilon=0.0)
        for i in range(2)
    )
    common = dict(
        atoms=atoms, angles=(), proper_torsions=(), impropers=(),
        exclusions=(), pairs14=(), total_charge=0,
        forcefield_family="amber", combination_rule="lorentz-berthelot",
        coulomb_14_scale=1.0, vdw_14_scale=1.0,
    )
    prior = ForceFieldIR(name="diatomic", bonds=(Bond(i=0, j=1, r0=0.1, k=800.0, source="t"),),
                         **common)
    truth = ForceFieldIR(name="diatomic", bonds=(Bond(i=0, j=1, r0=true_r0, k=true_k, source="t"),),
                         **common)
    h = _ff_reference(truth, pos)
    return prior, truth, h


def test_joint_fit_recovers_equilibrium_and_reduces_force() -> None:
    prior, truth, h = _charged_diatomic()
    legacy, _, legacy_report = global_fit(prior, h, prior_ir=prior, alpha=0.0, symmetrize=False)
    joint, _, report = global_fit(
        prior, h, prior_ir=prior, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=1.0,
    )
    assert legacy_report.max_force_at_x0 == pytest.approx(0.2, abs=1e-8)
    assert legacy.bonds[0].r0 == pytest.approx(0.1)
    assert joint.bonds[0].k == pytest.approx(truth.bonds[0].k, rel=1e-8)
    # 参考 Hessian 是 ff_hessian 有限差分（实测 max 误差 5e-6 / 996）；q⁰ 经键的 C_t
    # 进入 Hessian 残差后，该噪声把 r₀ 拉偏实测 5e-10 nm（解析参考 Hessian 时为 3e-13）。
    assert joint.bonds[0].r0 == pytest.approx(truth.bonds[0].r0, abs=2e-9)
    assert report.max_force_at_x0 < 2e-6  # = k·2e-9，同上 r₀ 的有限差分噪声
    assert report.max_force_before_joint == pytest.approx(0.2, abs=1e-8)
    assert report.max_force_reduction == pytest.approx(0.2, abs=2e-6)  # 同 max_force_at_x0
    assert report.converged and report.iterations > 0
    assert report.q0_shift_by_class["bond(0,1)"] == pytest.approx(0.0002, abs=2e-9)
    assert joint.bonds[0].meta["joint_fit"] is True
    assert joint.provenance["bonded"]["joint_fit"] is True


def test_coordinate_hessian_of_bond_is_projector_over_length() -> None:
    """键长二阶导 ∂²r/∂x² = (I − ûûᵀ)/r（非零），按原子对分块 [[P, −P], [−P, P]]。"""
    from ffcompiler.bonded.global_fit import _coordinate_hessians

    pos = np.array([[0.0, 0.0, 0.0], [0.15, 0.02, -0.01]])
    c_t = _coordinate_hessians(pos, [("bond", (0, 1))], 1e-5)[0]
    r = pos[1] - pos[0]
    length = np.linalg.norm(r)
    u = r / length
    p = (np.eye(3) - np.outer(u, u)) / length
    expected = np.block([[p, -p], [-p, p]])
    assert np.allclose(c_t, expected, rtol=1e-6, atol=1e-6)


def test_joint_fit_q0_bound_is_reported_not_silently_exceeded() -> None:
    prior, _, h = _charged_diatomic()
    _, _, report = global_fit(
        prior, h, prior_ir=prior, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=1.0, q0_bond_limit_nm=0.00005,
    )
    assert report.q0_shift_by_class["bond(0,1)"] == pytest.approx(0.00005, abs=1e-12)
    assert report.q0_at_bound == 1
    assert report.converged


def test_joint_fit_zero_gradient_weight_degrades_to_legacy() -> None:
    prior, _, h = _charged_diatomic()
    legacy, _, legacy_report = global_fit(prior, h, prior_ir=prior, alpha=0.0, symmetrize=False)
    joint, _, report = global_fit(
        prior, h, prior_ir=prior, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=0.0,
    )
    assert [(b.r0, b.k) for b in joint.bonds] == [(b.r0, b.k) for b in legacy.bonds]
    assert report.rel_residual_fit == legacy_report.rel_residual_fit
    assert report.max_force_at_x0 == legacy_report.max_force_at_x0
    assert report.iterations == 0 and report.converged


def test_joint_fit_rejects_invalid_controls() -> None:
    prior, _, h = _charged_diatomic()
    for kwargs in (
        {"gradient_weight": -1.0},
        {"q0_bond_limit_nm": 0.0},
        {"q0_angle_limit_rad": 0.0},
        {"max_fit_iterations": 0},
        {"fit_tolerance": 0.0},
    ):
        with pytest.raises(ValueError):
            global_fit(prior, h, prior_ir=prior, joint_fit=True, **kwargs)
    with pytest.raises(ValueError, match="subtract_fixed"):
        global_fit(prior, h, prior_ir=prior, joint_fit=True, subtract_fixed=False)


def test_joint_fit_reports_not_converged_at_nfev_limit() -> None:
    prior, _, h = _charged_diatomic()
    _, _, report = global_fit(
        prior, h, prior_ir=prior, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=1.0, max_fit_iterations=1,
    )
    assert report.converged is False
    assert report.iterations == 1


def test_joint_fit_preserves_nonnegative_lower_bound() -> None:
    ir, h = _diatomic(k_ir=5.0, k_hessian=-5.0)
    new_ir, _, report = global_fit(
        ir, h, prior_ir=ir, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=1.0,
    )
    assert report.n_at_bound == 1
    assert new_ir.bonds[0].k == pytest.approx(0.0, abs=1e-12)


def test_joint_fit_report_has_geometry_and_frequency_diagnostics() -> None:
    prior, _, h = _charged_diatomic()
    _, _, report = global_fit(prior, h, prior_ir=prior, alpha=0.0, symmetrize=False,
                              joint_fit=True, gradient_weight=1.0)
    assert report.frequency_rmse_before_cm is not None
    assert report.frequency_rmse_after_cm is not None
    assert report.cond_before > 0 and report.cond_after > 0
    assert report.optimized_geometry_rmsd_nm is not None
    assert report.optimized_max_bond_shift_nm is not None
    assert report.geometry_optimization_error is None


def test_joint_fit_rejects_linear_angles() -> None:
    ir, pos = _load_ir("acetonitrile")
    h = _harmonic_reference(ir, pos)
    with pytest.raises(ValueError, match="joint_fit 不支持线性角"):
        global_fit(ir, h, prior_ir=ir, linear_angle_policy="library", joint_fit=True)


def test_joint_fit_real_ethanol_regression() -> None:
    ir, positions = _load_ir("ethanol")
    h = read_xtb_hessian(
        XTB_FIXTURE / "hessian", XTB_FIXTURE / "xtbopt.xyz", method="gfn2"
    )
    _, _, legacy = global_fit(
        ir, h, prior_method="m2seminario", input_positions_nm=positions
    )
    new_ir, _, joint = global_fit(
        ir, h, prior_method="m2seminario", input_positions_nm=positions, joint_fit=True
    )
    assert joint.converged
    assert joint.max_force_at_x0 < 0.9 * legacy.max_force_at_x0
    assert joint.frequency_rmse_after_cm <= joint.frequency_rmse_before_cm + 1e-6
    assert joint.optimized_geometry_rmsd_nm is not None
    assert joint.q0_at_bound >= 0
    for bond in new_ir.bonds:
        assert abs(bond.meta["q0_shift"]) <= 0.01 + 1e-12
    for angle in new_ir.angles:
        if "q0_shift" in angle.meta:
            assert abs(angle.meta["q0_shift"]) <= np.radians(3.0) + 1e-12


def test_joint_fit_cli_options(monkeypatch) -> None:
    from ffcompiler import cli

    seen = {}
    monkeypatch.setattr(cli, "_do_global_fit", lambda args: seen.update(vars(args)) or 0)
    rc = cli.main([
        "global-fit", "--prmtop", "P", "--inpcrd", "C", "--sdf", "S",
        "--hessian-provider", "gfn2", "--output", "openmm", "--outdir", "out",
        "--joint-fit", "--gradient-weight", "2.5", "--q0-bond-limit-nm", "0.02",
        "--q0-angle-limit-deg", "4", "--max-fit-iterations", "7", "--fit-tolerance", "1e-9",
    ])
    assert rc == 0
    assert seen["joint_fit"] is True
    assert seen["gradient_weight"] == 2.5
    assert seen["q0_bond_limit_nm"] == 0.02
    assert seen["q0_angle_limit_deg"] == 4.0
    assert seen["max_fit_iterations"] == 7
    assert seen["fit_tolerance"] == 1e-9


# ---- MVP-9 §A：多构象联合目标（设计 §6.4.5；计划 2026-12-04-mvp9）----


def _rotate_atom(pos: np.ndarray, a: int, b: int, idx: int, angle_rad: float) -> np.ndarray:
    """把原子 idx 绕 a→b 轴（过 b）旋转 angle_rad（Rodrigues）。"""
    out = pos.copy()
    u = out[b] - out[a]
    u /= np.linalg.norm(u)
    v = out[idx] - out[b]
    c, s = np.cos(angle_rad), np.sin(angle_rad)
    out[idx] = out[b] + v * c + np.cross(u, v) * s + u * np.dot(u, v) * (1.0 - c)
    return out


def _ethanol_two_minima():
    """真值 = 乙醇 GAFF2 IR；两个真值 FF 极小（OH 转子相差约 120°，RMSD 0.045 nm）。"""
    import dataclasses

    from ffcompiler.validation.vibrations import minimize_ff

    truth, x0 = _load_ir("ethanol")
    graph = bond_graph(truth)
    o = next(a.index for a in truth.atoms if a.element == "O")
    h = next(n for n in graph[o] if truth.atoms[n].element == "H")
    c = next(n for n in graph[o] if truth.atoms[n].element == "C")
    # 1e-4：L-BFGS-B 在此可达（1e-6 实测停在 1.1e-5）
    xa = minimize_ff(truth, x0, tolerance_kj_nm=1e-4)
    xb = minimize_ff(truth, _rotate_atom(x0, c, o, h, np.radians(120.0)), tolerance_kj_nm=1e-4)
    prior = truth.replace_terms(
        bonds=tuple(dataclasses.replace(b, k=0.8 * b.k) for b in truth.bonds),
        angles=tuple(dataclasses.replace(a, force_constant=0.8 * a.force_constant)
                     for a in truth.angles),
    )
    return truth, prior, _ff_reference(truth, xa), _ff_reference(truth, xb)


def test_multiconformer_recovers_truth_at_two_minima() -> None:
    truth, prior, ha, hb = _ethanol_two_minima()
    new_ir, _, report = global_fit(
        prior, ha, prior_ir=prior, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=4e4, conformer_hessians=[hb],
    )
    assert report.converged and report.n_conformers == 2
    assert report.solver == "bounded_least_squares"
    # 实测（2026-12-04）：k 相对 ≤ 1.3e-8、r₀ ≤ 4.3e-10 nm、θ₀ ≤ 1.8e-8 rad（有限差分噪声）
    for new, ref in zip(new_ir.bonds, truth.bonds):
        assert new.k == pytest.approx(ref.k, rel=1e-6)
        assert new.r0 == pytest.approx(ref.r0, abs=1e-8)
    for new, ref in zip(new_ir.angles, truth.angles):
        assert new.force_constant == pytest.approx(ref.force_constant, rel=1e-6)
        assert new.theta0 == pytest.approx(ref.theta0, abs=1e-6)
    assert [row["index"] for row in report.per_conformer] == [0, 1]
    prov = new_ir.provenance["bonded"]
    assert prov["n_conformers"] == 2 and len(prov["conformer_hessians"]) == 1


def test_multiconformer_resolves_q0_from_curvature_alone() -> None:
    """μ = 0 时单构象无法移动 q⁰；两个伸缩量不同的构象只靠曲率就能定出 r₀（§6.4.5 物理增益）。"""
    prior, truth, h0 = _charged_diatomic()
    h1 = _ff_reference(truth, np.array([[0.0, 0.0, 0.0], [0.103, 0.0, 0.0]]))
    new_ir, _, report = global_fit(
        prior, h0, prior_ir=prior, alpha=0.0, symmetrize=False,
        joint_fit=True, gradient_weight=0.0, conformer_hessians=[h1],
    )
    assert report.converged and report.solver == "bounded_least_squares"
    # 实测 r₀ 误差 4.9e-10 nm（与单构象用例同源的 ff_hessian 有限差分噪声）
    assert new_ir.bonds[0].r0 == pytest.approx(truth.bonds[0].r0, abs=2e-9)
    assert new_ir.bonds[0].k == pytest.approx(truth.bonds[0].k, rel=1e-8)


def test_conformer_hessians_require_joint_fit() -> None:
    prior, truth, h0 = _charged_diatomic()
    h1 = _ff_reference(truth, np.array([[0.0, 0.0, 0.0], [0.103, 0.0, 0.0]]))
    with pytest.raises(ValueError, match="joint_fit=True"):
        global_fit(prior, h0, prior_ir=prior, conformer_hessians=[h1])


def test_multiconformer_rejects_mixed_sources() -> None:
    import dataclasses

    prior, truth, h0 = _charged_diatomic()
    h1 = dataclasses.replace(
        _ff_reference(truth, np.array([[0.0, 0.0, 0.0], [0.103, 0.0, 0.0]])), method="gfn2")
    with pytest.raises(ValueError, match="禁止混源"):
        global_fit(prior, h0, prior_ir=prior, alpha=0.0, symmetrize=False,
                   joint_fit=True, conformer_hessians=[h1])


def test_multiconformer_relative_energies() -> None:
    import dataclasses

    prior, truth, h0 = _charged_diatomic()
    h1 = _ff_reference(truth, np.array([[0.0, 0.0, 0.0], [0.103, 0.0, 0.0]]))
    _, _, without = global_fit(prior, h0, prior_ir=prior, alpha=0.0, symmetrize=False,
                               joint_fit=True, gradient_weight=0.0, conformer_hessians=[h1])
    assert without.per_conformer[1]["rel_energy_ref_kj"] is None
    assert without.per_conformer[0]["rel_energy_ff_after_kj"] == 0.0
    h0e = dataclasses.replace(h0, energy_kj=-10.0)
    h1e = dataclasses.replace(h1, energy_kj=-7.5)
    _, _, report = global_fit(prior, h0e, prior_ir=prior, alpha=0.0, symmetrize=False,
                              joint_fit=True, gradient_weight=0.0, conformer_hessians=[h1e])
    assert report.per_conformer[1]["rel_energy_ref_kj"] == pytest.approx(2.5)
    assert report.per_conformer[0]["rel_energy_ref_kj"] == 0.0


def test_conformer_holdout_report_on_two_minima() -> None:
    """§C：C = 2 时 LOO 的训练集只有 x0（= 单构象拟合）；真值可表示时留出构象误差同样到噪声级。"""
    import dataclasses

    from ffcompiler.validation.conformer_holdout import conformer_holdout

    truth, prior, ha, hb = _ethanol_two_minima()
    ha = dataclasses.replace(ha, energy_kj=0.0)
    hb = dataclasses.replace(hb, energy_kj=1.5)

    def fit(ir_, h0, confs):
        return global_fit(ir_, h0, prior_ir=prior, alpha=0.0, symmetrize=False,
                          joint_fit=True, gradient_weight=4e4, conformer_hessians=confs)

    full_ir, _, _ = fit(prior, ha, (hb,))
    report = conformer_holdout(prior, (ha, hb), full_ir, fit)
    assert report["n_conformers"] == 2 and len(report["rows"]) == 1
    row = report["rows"][0]
    assert row["index"] == 1 and row["rel_energy_ref_kj"] == 1.5
    assert row["loo"]["train_indices"] == [0]
    assert row["loo"]["frequency_rmse_cm"] == pytest.approx(row["single"]["frequency_rmse_cm"])
    for key in ("full", "single", "loo"):
        # 真值可表示：实测 ≤ 1.3e-5 cm⁻¹（2026-12-04，有限差分噪声）；1e-3 只用来抓真错
        assert row[key]["frequency_rmse_cm"] < 1e-3
    assert report["ranking"]["kendall_tau_full"] == pytest.approx(1.0)
