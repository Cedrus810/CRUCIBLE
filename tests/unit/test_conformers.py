"""MVP-9 §B 参考构象集（bonded/conformers.py；计划 2026-12-04-mvp9 §2）。

假 xtb runner：把起点用乙醇 GAFF2 优化到 FF 极小，按 xtb 格式写 hessian 与 xtbopt.xyz
（能量换成 Hartree 写进注释行），使去重/筛选/失败跳过/续跑都能离线测试。
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from ffcompiler.bonded.conformers import generate_conformers
from ffcompiler.hessian.xtb import XtbError, _element_symbol, read_xtb_hessian
from ffcompiler.importers import from_amber
from ffcompiler.units import HARTREE_KJ_MOL, HARTREE_KJ_MOL_PER_BOHR2_TO_KJ_MOL_PER_NM2
from ffcompiler.validation.vibrations import _energy_at, _reference_context, ff_hessian, minimize_ff

REPO = Path(__file__).resolve().parents[2]
GAFF2 = REPO / "tests" / "fixtures" / "gaff2"


def _ethanol():
    mdir = GAFF2 / "ethanol"
    ir, pos = from_amber(mdir / "ethanol.prmtop", mdir / "ethanol.inpcrd", mdir / "ethanol.sdf")
    mol = Chem.MolFromMolFile(str(mdir / "ethanol.sdf"), removeHs=False)
    return ir, pos, mol


class FakeXtb:
    """run_xtb_hessian 的替身：GAFF2 极小 + FF Hessian，按 xtb 文件格式落盘。"""

    def __init__(self, ir, fail_embeds=()):
        self.ir = ir
        self.calls = 0
        self.fail_embeds = set(fail_embeds)
        self.ctx = _reference_context(ir)

    def __call__(self, numbers, positions_nm, *, method, charge, workdir, threads=4):
        self.calls += 1
        workdir = Path(workdir)
        workdir.mkdir(parents=True, exist_ok=True)
        lines = [str(len(numbers)), "ffcompiler run_xtb_hessian"]
        for z, p in zip(numbers, positions_nm):
            lines.append(f"{_element_symbol(int(z))} {p[0] * 10.0:.10f} {p[1] * 10.0:.10f} "
                         f"{p[2] * 10.0:.10f}")
        (workdir / "input.xyz").write_text("\n".join(lines) + "\n")
        if workdir.name in {f"embed_{k}" for k in self.fail_embeds}:
            raise XtbError("fake xtb failure")
        opt = minimize_ff(self.ir, positions_nm, tolerance_kj_nm=1e-3)
        energy_h = _energy_at(self.ctx, opt) / HARTREE_KJ_MOL
        xyz = [str(len(numbers)), f" energy: {energy_h:.12f} gnorm: 0.0 xtb: fake"]
        for z, p in zip(numbers, opt):
            xyz.append(f"{_element_symbol(int(z))} {p[0] * 10:.10f} {p[1] * 10:.10f} {p[2] * 10:.10f}")
        (workdir / "xtbopt.xyz").write_text("\n".join(xyz) + "\n")
        hess = ff_hessian(self.ir, opt) / HARTREE_KJ_MOL_PER_BOHR2_TO_KJ_MOL_PER_NM2
        body = "\n".join(" ".join(f"{v:.12e}" for v in row) for row in hess)
        (workdir / "hessian").write_text("$hessian\n" + body + "\n$end\n")
        return read_xtb_hessian(workdir / "hessian", workdir / "xtbopt.xyz", method=method,
                                version="fake")


def _x0(ir, pos, tmp_path, fake):
    h0dir = tmp_path / "x0"
    return fake(np.array([a.atomic_number for a in ir.atoms]), pos, method="gfn2", charge=0,
                workdir=h0dir, threads=1), h0dir


def test_dedup_and_selection_on_ethanol(tmp_path: Path) -> None:
    ir, pos, mol = _ethanol()
    fake = FakeXtb(ir)
    h0, h0dir = _x0(ir, pos, tmp_path, fake)
    cs = generate_conformers(ir, mol, h0, h0_workdir=h0dir, n_conformers=3,
                             workdir=tmp_path / "conf", method="gfn2", charge=0,
                             hessian_runner=fake)
    # GAFF2 乙醇两个不同极小（相对能 1.556 kJ/mol）；其余嵌入都是重复（含 x0 的镜像构象）
    assert cs.params["n_embedded"] == 10
    assert cs.params["n_distinct_minima"] == 2
    assert len(cs.hessians) == 2 and "note" in cs.params
    assert cs.hessians[0].positions_nm is h0.positions_nm or np.array_equal(
        cs.hessians[0].positions_nm, h0.positions_nm)
    assert cs.hessians[1].energy_kj - cs.hessians[0].energy_kj == pytest.approx(1.556, abs=1e-3)
    statuses = [r["status"] for r in cs.records]
    assert statuses.count("selected") == 1 and statuses.count("duplicate") == 9


def test_failed_embed_is_recorded_and_skipped(tmp_path: Path) -> None:
    ir, pos, mol = _ethanol()
    fake = FakeXtb(ir, fail_embeds={1})
    h0, h0dir = _x0(ir, pos, tmp_path, fake)
    cs = generate_conformers(ir, mol, h0, h0_workdir=h0dir, n_conformers=3,
                             workdir=tmp_path / "conf", method="gfn2", charge=0,
                             hessian_runner=fake)
    rec = next(r for r in cs.records if r["embed"] == 1)
    assert rec["status"] == "failed" and "fake xtb failure" in rec["reason"]
    # embed_4 与 embed_1 同一极小，失败一个不影响找到第二个极小
    assert len(cs.hessians) == 2


def test_resume_reuses_finished_embeds(tmp_path: Path) -> None:
    ir, pos, mol = _ethanol()
    fake = FakeXtb(ir)
    h0, h0dir = _x0(ir, pos, tmp_path, fake)
    kw = dict(h0_workdir=h0dir, n_conformers=2, workdir=tmp_path / "conf", method="gfn2",
              charge=0, hessian_runner=fake)
    first = generate_conformers(ir, mol, h0, **kw)
    calls = fake.calls
    second = generate_conformers(ir, mol, h0, **kw)
    assert fake.calls == calls
    assert np.array_equal(first.hessians[1].hessian, second.hessians[1].hessian)
    assert second.hessians[1].energy_kj == first.hessians[1].energy_kj


def test_energy_window_excludes_higher_minima(tmp_path: Path) -> None:
    ir, pos, mol = _ethanol()
    fake = FakeXtb(ir)
    h0, h0dir = _x0(ir, pos, tmp_path, fake)
    cs = generate_conformers(ir, mol, h0, h0_workdir=h0dir, n_conformers=3,
                             workdir=tmp_path / "conf", method="gfn2", charge=0,
                             energy_window_kj=1.0, hessian_runner=fake)
    assert len(cs.hessians) == 1
    assert [r["status"] for r in cs.records].count("outside_window") == 1


def test_single_conformer_does_not_embed(tmp_path: Path) -> None:
    ir, pos, mol = _ethanol()
    fake = FakeXtb(ir)
    h0, h0dir = _x0(ir, pos, tmp_path, fake)
    calls = fake.calls
    cs = generate_conformers(ir, mol, h0, h0_workdir=h0dir, n_conformers=1,
                             workdir=tmp_path / "conf", method="gfn2", charge=0,
                             hessian_runner=fake)
    assert fake.calls == calls and len(cs.hessians) == 1 and cs.records == []
    assert cs.hessians[0].energy_kj is not None


@pytest.mark.external
def test_real_xtb_gfn2_ethanol_finds_both_rotamers(tmp_path: Path) -> None:
    """真实 xtb GFN2（2026-12-04 实测，31.6 s）：10 个嵌入收敛到两个极小，相对能 6.49 kJ/mol；
    同一极小的能量离散 ≤ 6.0e-5 kJ/mol < e_dup 默认 2.6e-4（1e-7 Eh）。高能构象到 x0 的全原子
    RMSD 只有 0.041 nm < r_dup，必须靠能量判据才不被合并。"""
    from ffcompiler.hessian.xtb import run_xtb_hessian

    ir, pos, mol = _ethanol()
    h0 = run_xtb_hessian(np.array([a.atomic_number for a in ir.atoms]), pos, method="gfn2",
                         charge=0, workdir=tmp_path / "x0")
    cs = generate_conformers(ir, mol, h0, h0_workdir=tmp_path / "x0", n_conformers=3,
                             workdir=tmp_path / "conf", method="gfn2", charge=0)
    assert cs.params["n_distinct_minima"] == 2 and len(cs.hessians) == 2
    rel = cs.hessians[1].energy_kj - cs.hessians[0].energy_kj
    assert rel == pytest.approx(6.49, abs=0.05)
    assert all(h.provider == "xtb" and h.method == "gfn2" for h in cs.hessians)
