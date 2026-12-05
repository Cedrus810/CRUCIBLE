"""多构象联合拟合的参考构象集（MVP-9 §B；设计 §6.4.5；计划 2026-12-04-mvp9）。

流程（计划 §2，用户 2026-12-04 拍板）：

1. x0 = 现行路径的 x0 Hessian（输入几何经同一 provider ``--ohess vtight`` 优化），固定第 0 个；
2. ETKDGv3 嵌入 ``n_embed`` 个（种子固定）→ 每个用与 x0 同一 provider/method 的
   :func:`run_xtb_hessian`（含鞍点重启）优化并取 Hessian；xtb 失败、Hessian 质量门不过、
   优化后成键拓扑不符 → 记录并跳过，不中止；
3. 能量取 ``xtbopt.xyz`` 注释行（有鞍点重启时取最后一次）；
4. 去重：全原子（含氢）对称感知 RMSD（RDKit ``GetBestRMS``）≤ r_dup **且** |ΔE| ≤ e_dup
   记为重复。必须含氢：乙醇 3 个重原子在各构象里几乎重合，只看重原子会把 gauche/trans 合并；
5. 筛选：x0 → 其余按能量升序（升序第一个即全局极小，若它低于 x0）直到 C 个；
   可选能量窗口（相对全部有效极小里的最低能量，无默认）；
6. 续跑：每个嵌入一个目录 ``embed_<k>/``，成功后写 ``result.json``；再次运行时
   ``input.xyz`` 文本逐字一致且 ``result.json`` 在 → 复用（逐字比较，不用 hash）。

只报数、不判定：找到的不同极小少于 C 个时用实际个数，并在记录里写明。
"""

from __future__ import annotations

import dataclasses
import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ffcompiler.hessian.base import CartesianHessian, HessianQualityError, check_hessian
from ffcompiler.hessian.xtb import (
    XtbError,
    _element_symbol,
    _xyz_energy_hartree,
    read_xtb_hessian,
    run_xtb_hessian,
)
from ffcompiler.ir import ForceFieldIR
from ffcompiler.units import ANGSTROM_NM, HARTREE_KJ_MOL

# 计划 §5（用户 2026-12-04 拍板 3）：r_dup 借用项目现有 0.05 nm（原为重原子 RMSD 的值）；
# e_dup 下限 = xtb --ohess vtight 的能量收敛 1e-7 Eh（固件 xtb.out:248），按冒烟实测锁定。
DEFAULT_R_DUP_NM = 0.05
DEFAULT_E_DUP_KJ = 1e-7 * HARTREE_KJ_MOL
DEFAULT_SEED = 202611   # 沿用 MVP-7 DEFAULT_MULTISTART["seed"]
DEFAULT_N_EMBED = 10    # 生成预算，不是判据（计划 §5）


@dataclass(frozen=True)
class ConformerSet:
    """选中的参考构象（第 0 个是 x0）与全部嵌入的逐项记录。"""

    hessians: tuple[CartesianHessian, ...]
    records: list[dict]
    params: dict

    def to_dict(self) -> dict:
        return {"params": self.params, "records": self.records,
                "n_selected": len(self.hessians)}


def final_energy_kj(h: CartesianHessian, workdir: Path) -> float | None:
    """run_xtb_hessian 结果对应的 xtbopt.xyz 能量（kJ/mol）；有鞍点重启时取最后一次。"""
    restarts = (h.meta or {}).get("imaginary_restarts") or []
    if restarts:
        e_h = restarts[-1].get("energy_after_hartree")
    else:
        e_h = _xyz_energy_hartree(Path(workdir) / "xtbopt.xyz")
    return None if e_h is None else float(e_h) * HARTREE_KJ_MOL


def _final_dir(h: CartesianHessian, workdir: Path) -> Path:
    restarts = (h.meta or {}).get("imaginary_restarts") or []
    return Path(workdir) / f"imag_restart_{restarts[-1]['round']}" if restarts else Path(workdir)


def _input_xyz_text(atomic_numbers, positions_nm: np.ndarray) -> str:
    """与 hessian.xtb._ohess_once 写出的 input.xyz 逐字相同（续跑比较用）。"""
    lines = [str(len(atomic_numbers)), "ffcompiler run_xtb_hessian"]
    for z, p in zip(atomic_numbers, positions_nm):
        lines.append(
            f"{_element_symbol(int(z))} {p[0] * 10.0:.10f} {p[1] * 10.0:.10f} {p[2] * 10.0:.10f}"
        )
    return "\n".join(lines) + "\n"


def _best_rms_nm(mol, a_nm: np.ndarray, b_nm: np.ndarray) -> float:
    """全原子（含氢）对称感知 RMSD（nm），RDKit GetBestRMS；不改调用方的分子。"""
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    from rdkit.Geometry import Point3D

    def with_coords(pos_nm: np.ndarray):
        m = Chem.Mol(mol)
        m.RemoveAllConformers()
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, p in enumerate(pos_nm / ANGSTROM_NM):
            conf.SetAtomPosition(i, Point3D(*map(float, p)))
        m.AddConformer(conf, assignId=True)
        return m

    return float(rdMolAlign.GetBestRMS(with_coords(a_nm), with_coords(b_nm))) * ANGSTROM_NM


def generate_conformers(
    ir: ForceFieldIR,
    mol,
    h0: CartesianHessian,
    *,
    h0_workdir: Path,
    n_conformers: int,
    workdir: Path,
    method: str,
    charge: int,
    n_embed: int = DEFAULT_N_EMBED,
    seed: int = DEFAULT_SEED,
    r_dup_nm: float = DEFAULT_R_DUP_NM,
    e_dup_kj: float = DEFAULT_E_DUP_KJ,
    energy_window_kj: float | None = None,
    threads: int = 4,
    hessian_runner: Callable[..., CartesianHessian] | None = None,
) -> ConformerSet:
    """生成 x0 + 至多 C − 1 个参考构象（计划 §2）。``h0`` 是 x0 的 xtb Hessian，``h0_workdir``
    是它的 xtb 工作目录（取能量用）。``hessian_runner`` 供测试替换。"""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    if hessian_runner is None:
        hessian_runner = run_xtb_hessian  # 调用时解析（便于替换模块属性）
    if int(n_conformers) < 1:
        raise ValueError("n_conformers 必须 ≥ 1")
    if energy_window_kj is not None and not energy_window_kj > 0.0:
        raise ValueError("energy_window_kj 必须为正数")
    workdir = Path(workdir)
    numbers = [a.atomic_number for a in ir.atoms]
    masses = np.array([a.mass for a in ir.atoms])
    e0 = final_energy_kj(h0, h0_workdir)
    h0 = dataclasses.replace(h0, energy_kj=e0)
    params = {
        "n_conformers": int(n_conformers), "n_embed": int(n_embed), "seed": int(seed),
        "etkdg": "ETKDGv3+smallRing", "r_dup_nm": float(r_dup_nm), "e_dup_kj": float(e_dup_kj),
        "rmsd": "all-atom symmetry-aware (RDKit GetBestRMS)",
        "energy_window_kj": energy_window_kj, "method": method, "charge": int(charge),
        "rdkit_version": str(Chem.rdBase.rdkitVersion), "x0_energy_kj": e0,
    }
    records: list[dict] = []
    candidates: list[tuple[float, int, CartesianHessian]] = []
    if int(n_conformers) > 1:
        work = Chem.Mol(mol)
        etkdg = AllChem.ETKDGv3()
        etkdg.randomSeed = int(seed)
        etkdg.useSmallRingTorsions = True
        conf_ids = list(AllChem.EmbedMultipleConfs(work, numConfs=int(n_embed), params=etkdg))
        params["n_embedded"] = len(conf_ids)
        for cid in conf_ids:
            start_nm = np.asarray(work.GetConformer(cid).GetPositions(), dtype=np.float64) * ANGSTROM_NM
            edir = workdir / f"embed_{int(cid)}"
            rec: dict = {"embed": int(cid), "workdir": str(edir)}
            records.append(rec)
            try:
                h = _run_or_resume(hessian_runner, numbers, start_nm, edir,
                                   method=method, charge=charge, threads=threads)
                from ffcompiler.bonded.assign import check_hessian_topology

                check_hessian_topology(ir, h, h0.positions_nm)
                check_hessian(h, masses)
            except (XtbError, HessianQualityError, ValueError) as exc:
                rec.update(status="failed", reason=f"{type(exc).__name__}: {exc}")
                continue
            energy = final_energy_kj(h, edir)
            if energy is None:
                rec.update(status="failed", reason="xtbopt.xyz 没有能量")
                continue
            h = dataclasses.replace(h, energy_kj=energy)
            if h.meta.get("imaginary_restarts"):
                rec["imaginary_restarts"] = len(h.meta["imaginary_restarts"])
            rec.update(status="ok", energy_kj=energy,
                       rel_energy_kj=None if e0 is None else energy - e0)
            candidates.append((energy, int(cid), h))
    else:
        params["n_embedded"] = 0

    # 去重：能量升序，与 x0 及已接受代表比较（全原子对称 RMSD 且能量差）
    accepted: list[tuple[float, int, CartesianHessian]] = []
    by_embed = {r["embed"]: r for r in records}
    for energy, cid, h in sorted(candidates, key=lambda t: (t[0], t[1])):
        rec = by_embed[cid]
        rec["rmsd_to_x0_nm"] = _best_rms_nm(mol, h.positions_nm, h0.positions_nm)
        dup_of = None
        if (rec["rmsd_to_x0_nm"] <= r_dup_nm and e0 is not None
                and abs(energy - e0) <= e_dup_kj):
            dup_of = "x0"
        else:
            for e_rep, cid_rep, h_rep in accepted:
                if (abs(energy - e_rep) <= e_dup_kj
                        and _best_rms_nm(mol, h.positions_nm, h_rep.positions_nm) <= r_dup_nm):
                    dup_of = f"embed_{cid_rep}"
                    break
        if dup_of is not None:
            rec.update(status="duplicate", duplicate_of=dup_of)
            continue
        accepted.append((energy, cid, h))

    # 筛选：x0 固定第 0 个；其余按能量升序；可选窗口（相对全部有效极小的最低能量）
    energies = [e for e, _, _ in accepted] + ([e0] if e0 is not None else [])
    e_min = min(energies) if energies else None
    selected: list[CartesianHessian] = [h0]
    for energy, cid, h in accepted:
        rec = by_embed[cid]
        if energy_window_kj is not None and e_min is not None and energy - e_min > energy_window_kj:
            rec["status"] = "outside_window"
        elif len(selected) < int(n_conformers):
            rec["status"] = "selected"
            rec["selected_index"] = len(selected)
            selected.append(h)
        else:
            rec["status"] = "not_selected"
    params["n_distinct_minima"] = 1 + len(accepted)
    params["n_selected"] = len(selected)
    if len(selected) < int(n_conformers):
        params["note"] = (f"只找到 {len(selected)} 个可用构象（要求 {int(n_conformers)}），"
                          "按实际个数拟合")
    return ConformerSet(hessians=tuple(selected), records=records, params=params)


def _run_or_resume(runner, numbers, start_nm, edir: Path, *, method, charge, threads):
    """有 result.json 且 input.xyz 逐字一致 → 读回；否则重跑并写 result.json。"""
    text = _input_xyz_text(numbers, start_nm)
    marker = edir / "result.json"
    if marker.is_file() and (edir / "input.xyz").is_file() \
            and (edir / "input.xyz").read_text() == text:
        info = json.loads(marker.read_text(encoding="utf-8"))
        final = Path(info["final_dir"])
        h = read_xtb_hessian(final / "hessian", final / "xtbopt.xyz", method=method,
                             version=info.get("version"))
        if info.get("imaginary_restarts"):
            h = dataclasses.replace(h, meta={**dict(h.meta),
                                             "imaginary_restarts": info["imaginary_restarts"]})
        return h
    h = runner(np.asarray(numbers), start_nm, method=method, charge=charge,
               workdir=edir, threads=threads)
    marker.write_text(json.dumps({
        "final_dir": str(_final_dir(h, edir)),
        "version": h.program_version,
        "imaginary_restarts": (h.meta or {}).get("imaginary_restarts"),
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    return h
