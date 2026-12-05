"""ffcompiler 命令行接口（MVP-0 计划 T10；C1 坐标合同 2026-10-17 扩展）。

    ffcompiler convert --prmtop P --inpcrd C --sdf S --output gromacs amber openmm --outdir D
                       [--ir-in F] [--coords-in G]     # IR+坐标 sidecar 可替代 Amber 输入
    ffcompiler check-equivalence --prmtop P --inpcrd C --sdf S --workdir D [--ir-in F] [--coords-in G]
    ffcompiler derive-bonded --prmtop P --inpcrd C --sdf S [--ir-in F] [--coords-in G]
                             --hessian-provider gfnff|gfn2|fchk|orca-hess [--hessian-file F]
                             --method mseminario|m2seminario|drih --output ... --outdir D [--ir-json J]
    ffcompiler derive-torsions --prmtop P --inpcrd C --sdf S [--ir-in F] [--coords-in G]
                               [--reference mace|mm] [--scan-cache D] --output ... --outdir D
    ffcompiler assign-charges --prmtop P --inpcrd C --sdf S [--ir-in F] [--coords-in G]
                              --method loaded|am1bcc|nagl [--charges-file F] [--scan-cache D]
                              --output ... --outdir D
    ffcompiler global-fit --prmtop P --inpcrd C --sdf S [--ir-in F] [--coords-in G]
                          --hessian-provider gfnff|gfn2|fchk|orca-hess [--hessian-file F]
                          [--prior mseminario] [--alpha 1e-3] [--joint-fit]
                          [--gradient-weight 4e4] [--q0-bond-limit-nm 0.01]
                          [--q0-angle-limit-deg 3] [--conformers C] --output ... --outdir D
    ffcompiler alternate --ir-in F --coords-in G --sdf S --scan-cache D --hessian-provider gfn2
                         [global-fit 参数] [--charge-method keep] [--max-rounds 3] [--eps-kj 1e-4]
                         --output ... --outdir D                # MVP-9 交替协议（§6.4.6）
    ffcompiler check-staleness --ir-in F [--eps-kj E]
    ffcompiler enter ligand.sdf --outdir D [--net-charge N] [--output ...]  # MVP-6 分子入口（§3.1）
    ffcompiler run ligand.sdf --preset fast --output gromacs amber openmm   # §22 单命令（MVP-6；
                            # 字面形式 ffcompiler ligand.sdf --preset fast 亦可，argv 垫片前置 run）
    ffcompiler init-config [--output F] [--force]   # 生成外部工具位置配置（不入库，决策 0026）
    ffcompiler check-env                            # 各工具解析到哪里、哪些功能可用

坐标合同（2026-10-15 计划 C1，2026-10-17 施工）：``--coords-in`` 只与
``--ir-in`` 同用，读取 ffcompiler/ir/coords.py 的 sidecar JSON，与 IR 显式核对
原子序数/元素序列（不按同名文件自动配对）；不给时坐标取 ``--inpcrd``。
derive-bonded / derive-torsions / assign-charges 成功时输出 ``ir.json``、
``coords.json``（实际使用/返回的几何与来源）与各自报告；中途出错不写这些
产物（输出目录里不会出现冒充完整结果的残留文件）。

退出码：0 成功 / 等价通过；1 失败或出错；2 参数缺失（argparse）。
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from ffcompiler.importers import from_amber
from ffcompiler.presets import PRESETS

# §22 字面形式的 argv 垫片用：首 token 是这些名字时按子命令处理，否则视为 SDF 进单命令。
_SUBCOMMANDS = frozenset({
    "convert", "check-equivalence", "derive-bonded", "derive-torsions", "assign-charges",
    "global-fit", "alternate", "check-staleness", "init-config", "check-env", "enter", "run",
})


def _do_convert(args: argparse.Namespace) -> int:
    ir, positions, _ = _load_ir_positions(args, need_mol=False)
    outdir = Path(args.outdir)
    written: dict[str, Path] = {}
    if "openmm" in args.output:
        from ffcompiler.exporters.openmm import write_openmm
        written.update(write_openmm(ir, positions, outdir / "openmm"))
    if "amber" in args.output:
        from ffcompiler.exporters.amber import write_amber
        written.update(write_amber(ir, positions, outdir / "amber"))
    if "gromacs" in args.output:
        from ffcompiler.exporters.gromacs import write_gromacs
        written.update(write_gromacs(ir, positions, outdir / "gromacs"))
    if args.ir_json:
        from ffcompiler.ir import io as ir_io
        ir_io.to_json(ir, Path(args.ir_json))
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _do_check_equivalence(args: argparse.Namespace) -> int:
    from ffcompiler.validation.engines import compare

    ir, positions, _ = _load_ir_positions(args, need_mol=False)
    kwargs = {}
    if args.ir_in:
        # sander-tleap 腿比的是 tleap prmtop 的 Hamiltonian；--ir-in 的 IR 可能已换过
        # bonded/电荷/二面角，原 prmtop 不代表它，比了必然虚报失败（2026-10-17 验收）
        print("note: --ir-in 模式不跑 sander-tleap 腿（原 prmtop 不代表该 IR 的 Hamiltonian）",
              file=sys.stderr)
    elif args.prmtop and args.inpcrd:
        kwargs["tleap_prmtop"] = args.prmtop
        kwargs["tleap_inpcrd"] = args.inpcrd
    report = compare(ir, positions, Path(args.workdir), skip_missing_sander=True, **kwargs)
    print(report.to_markdown())
    return 0 if report.passed else 1


def _read_cp2k(path: Path, positions: np.ndarray):
    """CP2K .out：几何取文件里的坐标表，交给拓扑检查与输入几何比对。

    文件没有坐标表时才退回输入几何，并在 stderr 说明几何一致性未核对
    （此时 Hessian 是在哪个几何上算的，本程序无从得知）。
    """
    from ffcompiler.hessian.cp2k import MissingCoordinatesError, read_cp2k_hess

    try:
        return read_cp2k_hess(path)
    except MissingCoordinatesError:
        print(f"note: {path} 没有 QUICKSTEP 坐标表，改用输入几何；"
              "Hessian 几何与输入几何的一致性未核对", file=sys.stderr)
        return read_cp2k_hess(path, positions_nm=positions)


def _do_derive_bonded(args: argparse.Namespace) -> int:
    import json

    from ffcompiler.bonded.assign import derive_bonded
    from ffcompiler.hessian.gaussian import read_fchk
    from ffcompiler.hessian.xtb import run_xtb_hessian
    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io

    ir, positions, _ = _load_ir_positions(args, need_mol=False)
    outdir = Path(args.outdir)
    if args.hessian_provider == "fchk":
        if not args.hessian_file:
            print("error: fchk provider 需要 --hessian-file", file=sys.stderr)
            return 2
        h = read_fchk(Path(args.hessian_file))
    elif args.hessian_provider == "orca-hess":
        if not args.hessian_file:
            print("error: orca-hess provider 需要 --hessian-file", file=sys.stderr)
            return 2
        from ffcompiler.hessian.orca import read_orca_hess
        h = read_orca_hess(Path(args.hessian_file))
    elif args.hessian_provider == "cp2k-out":
        if not args.hessian_file:
            print("error: cp2k-out provider 需要 --hessian-file", file=sys.stderr)
            return 2
        h = _read_cp2k(Path(args.hessian_file), positions)
    else:
        # 计划 §1 固定 xtb 6.7.1；FFC_XTB 只用于显式替换（同 FFC_GMX），不查 PATH
        h = run_xtb_hessian(
            np.array([a.atomic_number for a in ir.atoms]), positions,
            method=args.hessian_provider, charge=ir.total_charge,
            workdir=outdir / "xtb",
        )
    new_ir, hess_positions, report = derive_bonded(
        ir, h, method=args.method, symmetrize=not args.no_symmetrize,
        linear_angle_policy=args.linear_angles, input_positions_nm=positions,
    )
    written: dict[str, Path] = {}
    if "openmm" in args.output:
        from ffcompiler.exporters.openmm import write_openmm
        written.update(write_openmm(new_ir, hess_positions, outdir / "openmm"))
    if "amber" in args.output:
        from ffcompiler.exporters.amber import write_amber
        written.update(write_amber(new_ir, hess_positions, outdir / "amber"))
    if "gromacs" in args.output:
        from ffcompiler.exporters.gromacs import write_gromacs
        written.update(write_gromacs(new_ir, hess_positions, outdir / "gromacs"))
    ir_json = Path(args.ir_json) if args.ir_json else outdir / "ir.json"
    coords_json = Path(args.coords_json) if args.coords_json else outdir / "coords.json"
    ir_io.to_json(new_ir, ir_json)
    ir_coords.to_json(
        ir_coords.from_positions(
            hess_positions, new_ir, source=f"hessian:{report.hessian_provider}",
            hessian_method=report.hessian_method,
        ),
        coords_json,
    )
    (outdir / "bonded_report.json").write_text(
        json.dumps(report.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
    print(
        f"derive-bonded: method={report.method} provider={report.hessian_provider}"
        f" 线性角保留={len(report.linear_angles_kept)}"
        f" 最大类内离散度={max(report.class_spread.values(), default=0.0):.3e}"
    )
    print(f"ir: {ir_json}")
    print(f"coords: {coords_json}")
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _do_derive_torsions(args: argparse.Namespace) -> int:
    import json

    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io
    from ffcompiler.torsion.mlp import MLPTorsionProvider

    # A4 提前检查：点数不足 13 时 Fourier（n_max=6）必失败，别扫完整根键才发现
    n_grid = round(360.0 / float(args.step_deg))
    if n_grid < 13:
        print(f"error: --step-deg {args.step_deg} 只给出 {n_grid} 个扫描点；"
              "Fourier 拟合（n_max=6）至少需要 13 个点", file=sys.stderr)
        return 2
    ir, positions, mol, positions_source = _load_ir_positions(
        args, need_mol=True, with_source=True)
    outdir = Path(args.outdir)
    scan_cache = Path(args.scan_cache) if args.scan_cache else outdir / "scans"
    if args.reference == "mm":
        # 调试/测试用：参考势取输入 IR 自身的 MM，在扫描时冻结（键里记电荷）；之后换电荷重拟合仍用这次的参考能
        from ffcompiler.torsion.mm import OpenMMCalculator

        multistart = None
        if args.multistart > 0:
            multistart = {"n_confs": int(args.multistart)}
            if args.multistart_threshold is not None:
                multistart["threshold_nm"] = float(args.multistart_threshold)
        provider = MLPTorsionProvider(lambda ir_: OpenMMCalculator(ir_),
                                      supported=frozenset(range(1, 119)),
                                      scan_kwargs={"step_deg": args.step_deg}, model_name="mm-self",
                                      scan_cache=scan_cache,
                                      refinement_rounds=args.refinement_rounds,
                                      reference={"kind": "mm-self",
                                                 "charges": [a.partial_charge for a in ir.atoms]},
                                      multistart=multistart)
    else:
        from ffcompiler.torsion import xtb_ref

        reference = args.reference
        if reference == "auto":
            # 决策 0028：离子/两性离子默认用 xtb GFN2，其余 MACE（中性分子行为与缓存键不变）
            reference = "xtb-gfn2" if xtb_ref.is_ion_or_zwitterion(ir) else "mace"
            print(f"derive-torsions: --reference auto → {reference}"
                  f"（总电荷 {ir.total_charge:+d}，形式电荷原子 "
                  f"{sum(1 for a in ir.atoms if a.formal_charge)} 个；决策 0028）", file=sys.stderr)
        multistart = None
        if args.multistart > 0:
            multistart = {"n_confs": int(args.multistart)}
            if args.multistart_threshold is not None:
                multistart["threshold_nm"] = float(args.multistart_threshold)
        if reference == "xtb-gfn2":
            binary = xtb_ref.xtb_binary()
            charge = int(ir.total_charge)
            provider = MLPTorsionProvider(
                lambda ir_: xtb_ref.XtbGFN2Calculator(charge, binary=binary),
                supported=xtb_ref.SUPPORTED, scan_kwargs={"step_deg": args.step_deg},
                model_name=xtb_ref.MODEL_NAME, model_path=binary, scan_cache=scan_cache,
                refinement_rounds=args.refinement_rounds, multistart=multistart)
        else:
            from ffcompiler.torsion.mace import default_model_path, polar_calculator

            model_path = default_model_path()
            provider = MLPTorsionProvider(lambda ir_: polar_calculator(model_path=model_path, device=args.device),
                                          scan_kwargs={"step_deg": args.step_deg}, model_path=model_path,
                                          scan_cache=scan_cache, refinement_rounds=args.refinement_rounds,
                                          multistart=multistart)
    new_ir, report = provider.parameterize(ir, positions, mol)
    outdir.mkdir(parents=True, exist_ok=True)
    written = _write_engines(new_ir, positions, outdir, args.output)
    ir_json = Path(args.ir_json) if args.ir_json else outdir / "ir.json"
    coords_json = Path(args.coords_json) if args.coords_json else outdir / "coords.json"
    ir_io.to_json(new_ir, ir_json)
    ir_coords.to_json(
        ir_coords.from_positions(positions, new_ir, source=positions_source), coords_json)
    (outdir / "torsion_report.json").write_text(
        json.dumps(report.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
    for row in report.rotors:
        print(f"rotor {row['bond']}: {row['status']}"
              + (f" ({row['reason']})" if row["reason"] else f" rmse={row['fit_rmse']:.3f} kJ/mol"))
    print(f"ir: {ir_json}")
    print(f"coords: {coords_json}")
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _load_ir_positions(args: argparse.Namespace, *, need_mol: bool, with_source: bool = False):
    """统一加载（C1 坐标合同）。返回 (ir, positions, mol[, positions_source])。

    - 无 ``--ir-in``：从 Amber 三件套导入（现状行为，prmtop/inpcrd/sdf 必需，
      缺了报错并列出缺的参数）。
    - 有 ``--ir-in``：IR 取 JSON；prmtop+sdf 仍提供时做拓扑交叉检查（名字、
      元素、键集合一致）；``--coords-in`` 提供坐标 sidecar 并与 IR 显式核对，
      不给则仍取 ``--inpcrd``。``--coords-in`` 不得脱离 ``--ir-in`` 单独使用。
    """
    from rdkit import Chem

    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io

    if args.coords_in and not args.ir_in:
        raise ValueError("--coords-in 只能与 --ir-in 同用（坐标 sidecar 与 IR 显式配对）")

    positions_source = None
    ir = None
    positions = None

    if args.ir_in:
        ir = ir_io.from_json(args.ir_in)
        if args.prmtop and args.sdf and args.inpcrd:
            _cross_check_topology(ir, args.ir_in, args.prmtop, args.inpcrd, args.sdf)
        elif args.prmtop:
            print("note: 未做 --ir-in 与 --prmtop 的拓扑交叉检查（需要 --prmtop --inpcrd --sdf 三件套）",
                  file=sys.stderr)
        if args.coords_in:
            bundle = ir_coords.from_json(args.coords_in)
            ir_coords.check_against_ir(bundle, ir)
            positions = bundle.positions_nm
            positions_source = f"coords:{args.coords_in}"
        else:
            if not args.inpcrd:
                raise ValueError("--ir-in 模式没有 --coords-in 时需要 --inpcrd 提供坐标")
            positions = _positions_from_inpcrd(args.inpcrd)
            positions_source = f"inpcrd:{args.inpcrd}"
    else:
        missing = [
            name for name, value in (
                ("--prmtop", args.prmtop), ("--inpcrd", args.inpcrd), ("--sdf", args.sdf),
            ) if not value
        ]
        if missing:
            raise ValueError(f"缺少参数：{' '.join(missing)}（或改用 --ir-in [--coords-in]）")
        ir, positions = from_amber(args.prmtop, args.inpcrd, args.sdf)
        positions_source = f"inpcrd:{args.inpcrd}"

    mol = None
    if need_mol:
        if not args.sdf:
            raise ValueError("该命令需要 --sdf（RDKit 分子用于可转键识别）")
        mol = Chem.MolFromMolFile(str(args.sdf), removeHs=False)
    if with_source:
        return ir, positions, mol, positions_source
    return ir, positions, mol


def _positions_from_inpcrd(inpcrd: Path) -> np.ndarray:
    """--ir-in 模式下只读坐标，不导入整套 prmtop。"""
    from ffcompiler.formats.amber import read_rst7

    return read_rst7(inpcrd)


def _cross_check_topology(ir, ir_in_path: Path, prmtop: Path, inpcrd: Path, sdf: Path) -> None:
    """--ir-in 的 IR 与 prmtop/sdf 的拓扑交叉检查（沿用既有规则，不自动重排）。"""
    from ffcompiler.bonded.assign import TopologyMismatchError

    imported, _ = from_amber(prmtop, inpcrd, sdf)
    atoms = [(a.name, a.element) for a in imported.atoms]
    atoms_in = [(a.name, a.element) for a in ir.atoms]
    bonds = {frozenset((b.i, b.j)) for b in imported.bonds}
    bonds_in = {frozenset((b.i, b.j)) for b in ir.bonds}
    if atoms != atoms_in or bonds != bonds_in:
        raise TopologyMismatchError(
            f"--ir-in {ir_in_path} 与 --prmtop/--sdf 的原子（名字、元素）或键集合不一致")


def _write_engines(ir, positions, outdir: Path, outputs) -> dict[str, Path]:
    written: dict[str, Path] = {}
    if "openmm" in outputs:
        from ffcompiler.exporters.openmm import write_openmm
        written.update(write_openmm(ir, positions, outdir / "openmm"))
    if "amber" in outputs:
        from ffcompiler.exporters.amber import write_amber
        written.update(write_amber(ir, positions, outdir / "amber"))
    if "gromacs" in outputs:
        from ffcompiler.exporters.gromacs import write_gromacs
        written.update(write_gromacs(ir, positions, outdir / "gromacs"))
    return written


def _do_assign_charges(args: argparse.Namespace) -> int:
    import json

    from ffcompiler.charge.apply import assign_charges
    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io

    ir, positions, mol, positions_source = _load_ir_positions(
        args, need_mol=True, with_source=True)
    outdir = Path(args.outdir)
    if args.method == "loaded":
        from ffcompiler.charge.loaded import LoadedCharges
        provider = LoadedCharges(args.charges_file)
    elif args.method == "am1bcc":
        from ffcompiler.charge.am1bcc import AM1BCCCharges
        provider = AM1BCCCharges(outdir / "am1bcc")
    else:
        from ffcompiler.charge.nagl import NAGLCharges
        provider = NAGLCharges()
    new_ir, report = assign_charges(ir, provider, positions, mol, scan_cache=args.scan_cache)
    outdir.mkdir(parents=True, exist_ok=True)
    written = _write_engines(new_ir, positions, outdir, args.output)
    ir_json = Path(args.ir_json) if args.ir_json else outdir / "ir.json"
    coords_json = Path(args.coords_json) if args.coords_json else outdir / "coords.json"
    ir_io.to_json(new_ir, ir_json)
    ir_coords.to_json(
        ir_coords.from_positions(positions, new_ir, source=positions_source), coords_json)
    (outdir / "charge_report.json").write_text(
        json.dumps(report.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"charges: {report.method} raw_sum={report.raw_sum:.6f} residual={report.residual:.3e}"
          + (" (MLP torsions refit)" if report.torsion_refit else ""))
    print(f"ir: {ir_json}")
    print(f"coords: {coords_json}")
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _global_fit_inputs(args: argparse.Namespace, *, need_mol: bool = False):
    """global-fit 与 alternate 共用：加载 IR/坐标，取 x0 Hessian，按需生成参考构象集（MVP-9 §B），
    组装 global_fit 参数。参数错误返回退出码 int；否则返回 SimpleNamespace。"""
    import json
    import math
    from types import SimpleNamespace

    from ffcompiler.hessian.gaussian import read_fchk
    from ffcompiler.hessian.xtb import run_xtb_hessian

    n_conformers = getattr(args, "conformers", None)
    if n_conformers is not None:
        # MVP-9 §B：多构象需要现算"优化 + Hessian"的 provider 与 RDKit 分子（计划 2026-12-04 §2）
        if not args.joint_fit:
            print("error: --conformers 需要 --joint-fit（MVP-9 多构象是联合拟合的扩展）",
                  file=sys.stderr)
            return 2
        if args.hessian_provider not in ("gfnff", "gfn2"):
            print("error: --conformers 只支持 --hessian-provider gfnff|gfn2（v1 不做外部多构象"
                  "Hessian 文件输入）", file=sys.stderr)
            return 2
        if n_conformers < 1:
            print("error: --conformers 必须 ≥ 1", file=sys.stderr)
            return 2
    ir, positions, mol = _load_ir_positions(
        args, need_mol=need_mol or n_conformers is not None)
    outdir = Path(args.outdir)
    if args.hessian_provider == "fchk":
        if not args.hessian_file:
            print("error: fchk provider 需要 --hessian-file", file=sys.stderr)
            return 2
        h = read_fchk(Path(args.hessian_file))
    elif args.hessian_provider == "orca-hess":
        if not args.hessian_file:
            print("error: orca-hess provider 需要 --hessian-file", file=sys.stderr)
            return 2
        from ffcompiler.hessian.orca import read_orca_hess
        h = read_orca_hess(Path(args.hessian_file))
    elif args.hessian_provider == "cp2k-out":
        if not args.hessian_file:
            print("error: cp2k-out provider 需要 --hessian-file", file=sys.stderr)
            return 2
        h = _read_cp2k(Path(args.hessian_file), positions)
    else:
        h = run_xtb_hessian(
            np.array([a.atomic_number for a in ir.atoms]), positions,
            method=args.hessian_provider, charge=ir.total_charge,
            workdir=outdir / "xtb",
        )
    conformer_set = None
    if n_conformers is not None:
        from ffcompiler.bonded.conformers import generate_conformers

        conformer_set = generate_conformers(
            ir, mol, h, h0_workdir=outdir / "xtb", n_conformers=n_conformers,
            workdir=outdir / "conformers", method=args.hessian_provider,
            charge=ir.total_charge, n_embed=args.conformer_embeds, seed=args.conformer_seed,
            r_dup_nm=args.r_dup_nm, e_dup_kj=args.e_dup_kj,
            energy_window_kj=args.energy_window_kj,
        )
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "conformers_report.json").write_text(
            json.dumps(conformer_set.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
        h = conformer_set.hessians[0]
        print(f"conformers: {len(conformer_set.hessians)} selected "
              f"({conformer_set.params['n_distinct_minima']} distinct minima from "
              f"{conformer_set.params['n_embedded']} embeds)")
    fit_kwargs = dict(
        prior_method=args.prior, alpha=args.alpha,
        symmetrize=not args.no_symmetrize,
        linear_angle_policy=args.linear_angles,
        subtract_fixed=not args.no_subtract_fixed,
        input_positions_nm=positions,
        joint_fit=args.joint_fit,
        gradient_weight=args.gradient_weight,
        q0_bond_limit_nm=args.q0_bond_limit_nm,
        q0_angle_limit_rad=math.radians(args.q0_angle_limit_deg),
        max_fit_iterations=args.max_fit_iterations,
        fit_tolerance=args.fit_tolerance,
    )
    return SimpleNamespace(ir=ir, positions=positions, mol=mol, h=h, outdir=outdir,
                           n_conformers=n_conformers, conformer_set=conformer_set,
                           fit_kwargs=fit_kwargs)


def _do_global_fit(args: argparse.Namespace) -> int:
    """global_fit 的标准导出路径（C4：先定更新规则，再暴露 CLI）。

    下界命中（n_at_bound > 0，决策 0014 的 k=0 现象）→ 报告与诊断 IR 落盘
    （``ir_failed_lower_bound.json`` / ``coords_failed_lower_bound.json``，不用
    标准名）但**不导出三后端**、退出码 1（产物状态明确：report 的 status 字段）；
    不得静默截成正值或换回 GAFF2。成功 → status=ok + 三后端 + IR + 坐标。
    """
    import hashlib
    import json

    from ffcompiler.bonded.global_fit import global_fit
    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io

    inputs = _global_fit_inputs(args)
    if isinstance(inputs, int):
        return inputs
    ir, h, outdir = inputs.ir, inputs.h, inputs.outdir
    n_conformers, conformer_set, fit_kwargs = (
        inputs.n_conformers, inputs.conformer_set, inputs.fit_kwargs)
    extra_hessians = conformer_set.hessians[1:] if conformer_set is not None else ()
    new_ir, hess_positions, report = global_fit(
        ir, h, conformer_hessians=extra_hessians, **fit_kwargs)
    outdir.mkdir(parents=True, exist_ok=True)
    if extra_hessians:
        from ffcompiler.validation.conformer_holdout import conformer_holdout

        holdout = conformer_holdout(
            ir, conformer_set.hessians, new_ir,
            lambda ir_, h0, confs: global_fit(ir_, h0, conformer_hessians=confs, **fit_kwargs))
        (outdir / "holdout_report.json").write_text(
            json.dumps(holdout, ensure_ascii=False, indent=2), encoding="utf-8")
    not_converged = bool(
        getattr(report, "joint_fit", False) and not getattr(report, "converged", True)
    )
    if report.n_at_bound > 0:
        status = "failed_lower_bound"
    elif not_converged:
        status = "failed_not_converged"
    else:
        status = "ok"
    payload = {
        "status": status,
        "n_at_bound": report.n_at_bound,
        "alpha": report.alpha,
        "lam": report.lam,
        "cond": report.cond,
        "rel_residual_fit": report.rel_residual_fit,
        "rel_residual_prior": report.rel_residual_prior,
        "scale_by_class": report.scale_by_class,
        "max_force_at_x0": report.max_force_at_x0,
        "subtract_fixed": report.subtract_fixed,
        "hessian_positions_sha256": hashlib.sha256(
            np.ascontiguousarray(hess_positions).tobytes()).hexdigest(),
    }
    if args.joint_fit:
        payload.update({
            "joint_fit": report.joint_fit,
            "solver": report.solver,
            "gradient_weight": report.gradient_weight,
            "iterations": report.iterations,
            "converged": report.converged,
            "max_force_before_joint": report.max_force_before_joint,
            "max_force_reduction": report.max_force_reduction,
            "q0_shift_by_class": report.q0_shift_by_class,
            "q0_at_bound": report.q0_at_bound,
            "cond_before": report.cond_before,
            "cond_after": report.cond_after,
            "frequency_rmse_before_cm": report.frequency_rmse_before_cm,
            "frequency_rmse_after_cm": report.frequency_rmse_after_cm,
            "optimized_geometry_rmsd_nm": report.optimized_geometry_rmsd_nm,
            "optimized_max_bond_shift_nm": report.optimized_max_bond_shift_nm,
            "optimized_max_angle_shift_deg": report.optimized_max_angle_shift_deg,
            "optimized_bond_shift_nm": report.optimized_bond_shift_nm,
            "optimized_angle_shift_deg": report.optimized_angle_shift_deg,
            "geometry_optimization_error": report.geometry_optimization_error,
        })
    if n_conformers is not None:
        payload.update({
            "n_conformers": report.n_conformers,
            "per_conformer": report.per_conformer,
        })
    (outdir / "global_fit_report.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    if report.n_at_bound > 0:
        # 诊断产物不用标准名，避免下游把 k=0 的 IR 当成本次完整结果（2026-10-17 验收）
        ir_json = outdir / "ir_failed_lower_bound.json"
        coords_json = outdir / "coords_failed_lower_bound.json"
    elif not_converged:
        ir_json = outdir / "ir_failed_not_converged.json"
        coords_json = outdir / "coords_failed_not_converged.json"
    else:
        ir_json = Path(args.ir_json) if args.ir_json else outdir / "ir.json"
        coords_json = Path(args.coords_json) if args.coords_json else outdir / "coords.json"
    ir_io.to_json(new_ir, ir_json)
    ir_coords.to_json(
        ir_coords.from_positions(
            hess_positions, new_ir, source=f"hessian:{h.provider}",
            hessian_method=h.method),
        coords_json)
    print(f"ir: {ir_json}")
    print(f"coords: {coords_json}")
    if report.n_at_bound > 0:
        print(
            f"error: global_fit 有 {report.n_at_bound} 个等价类落在下界（k=0，"
            "决策 0014 方法局限）；按产物状态约定不导出三后端。"
            "诊断见 global_fit_report.json 与 ir_failed_lower_bound.json", file=sys.stderr)
        return 1
    if not_converged:
        print(
            "error: global_fit 联合拟合未收敛；按产物状态约定不导出三后端。"
            "诊断见 global_fit_report.json 与 ir_failed_not_converged.json", file=sys.stderr)
        return 1
    written = _write_engines(new_ir, hess_positions, outdir, args.output)
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _add_global_fit_options(parser: argparse.ArgumentParser) -> None:
    """global-fit 与 alternate 共用的输入与拟合参数（MVP-9 §D 抽出，参数逐字未改）。"""
    _add_common_inputs(parser)
    parser.add_argument("--hessian-provider", required=True,
                        choices=["gfnff", "gfn2", "fchk", "orca-hess", "cp2k-out"])
    parser.add_argument("--hessian-file", type=Path, default=None)
    parser.add_argument("--prior", choices=["mseminario", "m2seminario", "drih"],
                        default="mseminario")
    parser.add_argument("--alpha", type=float, default=1e-3)
    parser.add_argument("--no-symmetrize", action="store_true")
    parser.add_argument("--no-subtract-fixed", action="store_true",
                        help="不扣 H_fixed（仅供诊断；标准导出必扣）")
    parser.add_argument("--linear-angles", choices=["error", "library"], default="error")
    parser.add_argument("--joint-fit", action="store_true",
                        help="MVP-8：联合拟合 k 与平衡值 q⁰，并匹配 x₀ 处梯度（opt-in）")
    parser.add_argument("--gradient-weight", type=float, default=4e4,
                        help="梯度项权重 μ（nm⁻²，Cartesian 均匀权重；默认 4e4）")
    parser.add_argument("--q0-bond-limit-nm", type=float, default=0.01,
                        help="q⁰ 相对 q(x₀) 的键长偏移上限（nm，默认 0.01）")
    parser.add_argument("--q0-angle-limit-deg", type=float, default=3.0,
                        help="q⁰ 相对 q(x₀) 的键角偏移上限（度，默认 3）")
    parser.add_argument("--max-fit-iterations", type=int, default=50,
                        help="联合有界最小二乘的最大函数求值次数（默认 50）")
    parser.add_argument("--fit-tolerance", type=float, default=1e-8,
                        help="least_squares 的 ftol/xtol/gtol（默认 1e-8）")
    parser.add_argument("--conformers", type=int, default=None,
                        help="MVP-9：参考构象数 C（含 x0；需 --joint-fit 与 gfnff/gfn2；无默认，"
                             "设计量级 C ≤ 4）")
    parser.add_argument("--conformer-embeds", type=int, default=10,
                        help="ETKDG 嵌入数（生成预算，不是判据；默认 10）")
    parser.add_argument("--conformer-seed", type=int, default=202611,
                        help="ETKDG 种子（默认 202611，同 MVP-7）")
    parser.add_argument("--r-dup-nm", type=float, default=0.05,
                        help="去重：全原子对称感知 RMSD 上限（nm，默认 0.05）")
    parser.add_argument("--e-dup-kj", type=float, default=1e-7 * 2625.499639479,
                        help="去重：能量差上限（kJ/mol；默认 = xtb vtight 能量收敛 1e-7 Eh）")
    parser.add_argument("--energy-window-kj", type=float, default=None,
                        help="可选能量窗口（kJ/mol，相对最低极小；默认不筛）")
    parser.add_argument("--output", nargs="+", required=True,
                        choices=["gromacs", "amber", "openmm"])
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--ir-json", type=Path, default=None)
    parser.add_argument("--coords-json", type=Path, default=None)


def _do_alternate(args: argparse.Namespace) -> int:
    """MVP-9 §D：交替协议（设计 §6.4.6）。x0（与多构象）Hessian 只算一次，各轮复用。

    收敛 → 标准名 IR/坐标 + 三引擎，退出 0；不收敛或 global-fit 失败 → 按产物状态约定
    （用户 2026-12-04 选"沿用产物状态约定"）写 ``ir_<status>.json``、不导出、退出 1。"""
    import json

    from ffcompiler.alternate import alternate
    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io

    if args.max_rounds < 1 or not args.eps_kj > 0.0:
        print("error: --max-rounds 必须 ≥ 1，--eps-kj 必须为正数", file=sys.stderr)
        return 2
    if args.charge_method == "loaded" and not args.charges_file:
        print("error: --charge-method loaded 需要 --charges-file", file=sys.stderr)
        return 2
    inputs = _global_fit_inputs(args, need_mol=True)
    if isinstance(inputs, int):
        return inputs
    outdir = inputs.outdir
    provider = None
    if args.charge_method == "loaded":
        from ffcompiler.charge.loaded import LoadedCharges
        provider = LoadedCharges(args.charges_file)
    elif args.charge_method == "am1bcc":
        from ffcompiler.charge.am1bcc import AM1BCCCharges
        provider = AM1BCCCharges(outdir / "am1bcc")
    elif args.charge_method == "nagl":
        from ffcompiler.charge.nagl import NAGLCharges
        provider = NAGLCharges()
    hessians = (inputs.conformer_set.hessians if inputs.conformer_set is not None
                else (inputs.h,))
    new_ir, hess_positions, fit_report, report = alternate(
        inputs.ir, inputs.positions, inputs.mol, hessians,
        fit_kwargs=inputs.fit_kwargs, scan_cache=args.scan_cache, charge_provider=provider,
        max_rounds=args.max_rounds, eps_kj=args.eps_kj,
    )
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "alternation_report.json").write_text(
        json.dumps(report.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
    for row in report.rounds:
        print(f"round {row['round']}: max change {row['max_change_kj']} kJ/mol "
              f"{row['max_change_by_kind_kj']}; stale(eps)={len(row['stale_with_eps'])}")
    ok = report.status == "converged"
    if ok:
        ir_json = Path(args.ir_json) if args.ir_json else outdir / "ir.json"
        coords_json = Path(args.coords_json) if args.coords_json else outdir / "coords.json"
    else:
        ir_json = outdir / f"ir_{report.status}.json"
        coords_json = outdir / f"coords_{report.status}.json"
    ir_io.to_json(new_ir, ir_json)
    h0 = hessians[0]
    ir_coords.to_json(
        ir_coords.from_positions(hess_positions, new_ir, source=f"hessian:{h0.provider}",
                                 hessian_method=h0.method),
        coords_json)
    print(f"status: {report.status}")
    print(f"ir: {ir_json}")
    print(f"coords: {coords_json}")
    if not ok:
        print(f"error: 交替协议 {report.status}（{len(report.rounds)}/{report.max_rounds} 轮，"
              f"ε={report.eps_kj} kJ/mol）；按产物状态约定不导出三后端。"
              "逐轮逐项残差见 alternation_report.json", file=sys.stderr)
        return 1
    written = _write_engines(new_ir, hess_positions, outdir, args.output)
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _do_check_staleness(args: argparse.Namespace) -> int:
    """C4：检查 IR 的拟合依赖是否过期；有过期项 → 退出码 1。"""
    from ffcompiler.bonded.staleness import staleness
    from ffcompiler.ir import io as ir_io

    ir = ir_io.from_json(args.ir_in)
    eps = getattr(args, "eps_kj", None)
    if eps is not None and not eps > 0.0:
        print("error: --eps-kj 必须为正数", file=sys.stderr)
        return 2
    items = staleness(ir, eps_kj=eps)
    if items:
        for line in items:
            print(f"stale: {line}")
        print(f"共 {len(items)} 项过期：需按依赖重拟合后再声称组合结果", file=sys.stderr)
        return 1
    print("ok: 无过期依赖")
    return 0


def _add_common_inputs(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--prmtop", type=Path, default=None)
    parser.add_argument("--inpcrd", type=Path, default=None)
    parser.add_argument("--sdf", type=Path, default=None)
    parser.add_argument("--ir-in", type=Path, default=None,
                        help="从 IR JSON 读 IR（配合 --prmtop/--inpcrd/--sdf 时做拓扑交叉检查）")
    parser.add_argument("--coords-in", type=Path, default=None,
                        help="坐标 sidecar JSON（ffcoords/0.2）；只与 --ir-in 同用")


def _validate_common_inputs(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    """输入组合校验（argparse 报错 → 退出码 2，保持既有语义）。

    - ``--coords-in`` 必须与 ``--ir-in`` 同用；
    - 无 ``--ir-in``（Amber 导入模式）时 prmtop/inpcrd/sdf 三件套必需。

    只对挂了 :func:`_add_common_inputs` 的子命令做（check-staleness 只有 --ir-in）。
    """
    if not hasattr(args, "coords_in"):
        return
    if args.coords_in and not args.ir_in:
        parser.error("--coords-in 只能与 --ir-in 同用（坐标 sidecar 与 IR 显式配对）")
    if not args.ir_in:
        missing = [
            f"--{name}" for name in ("prmtop", "inpcrd", "sdf")
            if getattr(args, name) is None
        ]
        if missing:
            parser.error(f"缺少参数：{' '.join(missing)}（或改用 --ir-in [--coords-in]）")


def _do_init_config(args: argparse.Namespace) -> int:
    from ffcompiler import toolconfig as tc

    out = args.output or tc.config_path()
    if out.exists() and not args.force:
        print(f"error: {out} 已存在；要覆盖请加 --force", file=sys.stderr)
        return 2
    # 目标配置本身可能还不存在或已写坏：读不了就跳过配置层，只从环境变量/PATH/旧默认探测
    try:
        tc.load_config()
        use_config = True
    except tc.ToolConfigError:
        use_config = False

    def detect(key: str):
        try:
            return tc.find(key, use_config=use_config)
        except tc.ToolConfigError as exc:  # 单项写错：写成注释行并注明原因，不中断
            return exc

    detected = {key: detect(key) for key in tc.TOOLS}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(tc.render_config(detected), encoding="utf-8")
    missing = [k for k, v in detected.items() if not isinstance(v, tc.Resolved)]
    print(f"config: {out}")
    if missing:
        print("未找到、需要手填（不用的功能可以不填）：" + ", ".join(missing))
    return 0


def _do_check_env(args: argparse.Namespace) -> int:
    from ffcompiler import toolconfig as tc

    rows = tc.check_rows()
    print(f"config file: {tc.config_path()}")
    print("| tool | status | source | path | version | used by |")
    print("|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['key']} | {r['status']} | {r['source']} | {r['path']} | {r['version']} | {r['used_by']} |")
    print()
    print("| 功能 | 可用 | 缺 |")
    print("|---|---|---|")
    for f in tc.check_features(rows):
        print(f"| {f['feature']} | {'yes' if f['available'] else 'no'} | {', '.join(f['missing'])} |")
    return 1 if any(r["status"] == "error" for r in rows) else 0


def _do_enter(args: argparse.Namespace) -> int:
    """分子入口（MVP-6，设计 §3.1）：SDF → 骨架 IR + 坐标 sidecar（+可选引擎文件）。"""
    import json

    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io
    from ffcompiler.typing.gaff2 import run_entry

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    entry = run_entry(args.sdf, outdir, name=args.name or Path(args.sdf).stem,
                      net_charge=args.net_charge)
    ir_json = outdir / "ir.json"
    coords_json = outdir / "coords.json"
    ir_io.to_json(entry.ir, ir_json)
    ir_coords.to_json(
        ir_coords.from_positions(entry.positions_nm, entry.ir, source=f"entry:{args.sdf}"),
        coords_json)
    written = _write_engines(entry.ir, entry.positions_nm, outdir, args.output or [])
    manifest = {
        "task": "MVP-6 molecule entry (design §3.1)",
        "argv": sys.argv,
        "commands": entry.commands,
        "ambertools_version": entry.ambertools_version,
        "artifacts": {k: str(v) for k, v in entry.artifacts.items()},
        "provenance_entry": entry.ir.provenance.get("entry"),
    }
    (outdir / "entry_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"entry: ambertools {entry.ambertools_version}, net charge {entry.ir.total_charge}")
    print(f"ir: {ir_json}")
    print(f"coords: {coords_json}")
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def _do_run(args: argparse.Namespace) -> int:
    """§22 单命令（MVP-6）：entry → derive-bonded → assign-charges → derive-torsions → 导出。

    编排复用各分段 handler（构造 Namespace），单命令与分段命令走同一代码路径
    （2026-11-11 计划 §3）；中间步不重复写引擎文件，最后一次性导出。
    preset 表见 ``ffcompiler.presets``（§17 逐字）；不可用项显式报错，不静默替换。
    """
    import json

    from ffcompiler.ir import coords as ir_coords
    from ffcompiler.ir import io as ir_io

    if not args.output:
        print("error: 单命令模式需要 --output（gromacs/amber/openmm，可多选）", file=sys.stderr)
        return 2
    if not args.preset:
        print("error: 单命令模式需要 --preset（fast|balanced|high|rigid，设计 §17）", file=sys.stderr)
        return 2
    cfg = PRESETS[args.preset]
    # A4 提前检查（同 derive-torsions）：点数不足 13 时 Fourier 必失败
    n_grid = round(360.0 / float(args.step_deg))
    if n_grid < 13:
        print(f"error: --step-deg {args.step_deg} 只给出 {n_grid} 个扫描点；"
              "Fourier 拟合（n_max=6）至少需要 13 个点", file=sys.stderr)
        return 2
    charge = args.charge or cfg["charge"]
    if charge == "new_charge":
        print("error: preset 的 charge provider 'new_charge' 是 MVP-4（learned BCC，未立项）；"
              "请用 --charge entry|am1bcc|nagl|loaded（entry=保留入口 AM1-BCC 骨架电荷）",
              file=sys.stderr)
        return 2
    hessian = args.hessian or cfg["bonded"]["hessian"]
    if hessian == "orca":
        # 设计 §17 的 provider 名 orca → CLI 的 orca-hess（读 .hess 文件，2026-11-11 计划 §4）
        hessian = "orca-hess"
    bonded_method = args.bonded_method or cfg["bonded"]["method"]
    if args.torsion == "none":
        torsion = None
    else:
        torsion = args.torsion or cfg.get("torsion")
    if hessian in ("fchk", "orca-hess", "cp2k-out") and not args.hessian_file:
        print(f"error: --hessian {hessian} 需要 --hessian-file（入口不产生 Hessian 文件）",
              file=sys.stderr)
        return 2
    workdir = args.workdir or Path(f"{Path(args.sdf).stem}_ffcompiler")
    if workdir.exists() and not args.force:
        print(f"error: {workdir} 已存在；要覆盖请加 --force", file=sys.stderr)
        return 2
    workdir.mkdir(parents=True, exist_ok=True)
    if args.alternate_rounds < 0:
        print("error: --alternate-rounds 必须 ≥ 0", file=sys.stderr)
        return 2
    for step in ("bonded", "charge", "torsion"):
        (workdir / step).mkdir(exist_ok=True)  # 各步 handler 不都自建目录，先备好

    steps: list[dict] = []
    from ffcompiler.typing.gaff2 import run_entry

    entry = run_entry(args.sdf, workdir / "entry",
                      name=args.name or Path(args.sdf).stem, net_charge=args.net_charge)
    # run_entry 是库函数（返回对象）；按 C1 合同落盘 IR/坐标，供后续 handler 以 --ir-in 消费
    ir_io.to_json(entry.ir, workdir / "entry" / "ir.json")
    ir_coords.to_json(
        ir_coords.from_positions(entry.positions_nm, entry.ir, source=f"entry:{args.sdf}"),
        workdir / "entry" / "coords.json")
    steps.append({"step": "entry", "dir": str(workdir / "entry"),
                  "ambertools_version": entry.ambertools_version})
    cur = workdir / "entry"

    rc = _do_derive_bonded(argparse.Namespace(
        ir_in=cur / "ir.json", coords_in=cur / "coords.json", prmtop=None, inpcrd=None, sdf=None,
        hessian_provider=hessian, hessian_file=args.hessian_file, method=bonded_method,
        no_symmetrize=False, linear_angles="error", output=[],
        outdir=workdir / "bonded", ir_json=None, coords_json=None))
    if rc:
        return rc
    steps.append({"step": "derive-bonded", "hessian": hessian, "method": bonded_method})
    cur = workdir / "bonded"

    if charge == "entry":
        (workdir / "charge").mkdir(exist_ok=True)
        (workdir / "charge" / "charge_kept.json").write_text(json.dumps(
            {"kept": "entry_am1bcc",
             "note": "§3.1 退路语义（决策 0024 裁定 1）：保留入口 AM1-BCC 骨架电荷，"
                     "未运行 charge provider"},
            ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        steps.append({"step": "assign-charges", "kept": "entry_am1bcc"})
    else:
        rc = _do_assign_charges(argparse.Namespace(
            ir_in=cur / "ir.json", coords_in=cur / "coords.json", prmtop=None, inpcrd=None,
            sdf=args.sdf, method=charge, charges_file=args.charges_file, scan_cache=None,
            output=[], outdir=workdir / "charge", ir_json=None, coords_json=None))
        if rc:
            return rc
        steps.append({"step": "assign-charges", "method": charge})
        cur = workdir / "charge"

    if torsion == "mlp":
        rc = _do_derive_torsions(argparse.Namespace(
            ir_in=cur / "ir.json", coords_in=cur / "coords.json", prmtop=None, inpcrd=None,
            sdf=args.sdf, reference="auto", device=args.device, step_deg=args.step_deg,
            refinement_rounds=args.refinement_rounds, multistart=0, multistart_threshold=None,
            output=[], outdir=workdir / "torsion", ir_json=None, coords_json=None, scan_cache=None))
        if rc:
            return rc
        steps.append({"step": "derive-torsions", "reference": "auto (decision 0028)", "device": args.device,
                      "step_deg": args.step_deg, "refinement_rounds": args.refinement_rounds})
        cur = workdir / "torsion"

    if args.alternate_rounds > 0:
        # MVP-9 §D：global-fit 的先验沿用本次 bonded 方法；电荷 entry = 保留（不重跑 provider）
        rc = _do_alternate(argparse.Namespace(
            ir_in=cur / "ir.json", coords_in=cur / "coords.json", prmtop=None, inpcrd=None,
            sdf=args.sdf, hessian_provider=hessian, hessian_file=args.hessian_file,
            prior=bonded_method, alpha=1e-3, no_symmetrize=False, no_subtract_fixed=False,
            linear_angles="error", joint_fit=False, gradient_weight=4e4,
            q0_bond_limit_nm=0.01, q0_angle_limit_deg=3.0, max_fit_iterations=50,
            fit_tolerance=1e-8, conformers=None, conformer_embeds=10, conformer_seed=202611,
            r_dup_nm=0.05, e_dup_kj=1e-7 * 2625.499639479, energy_window_kj=None,
            scan_cache=(workdir / "torsion" / "scans") if torsion == "mlp" else None,
            charge_method="keep" if charge == "entry" else charge,
            charges_file=args.charges_file, max_rounds=args.alternate_rounds,
            eps_kj=args.alternate_eps_kj, output=[], outdir=workdir / "alternate",
            ir_json=None, coords_json=None))
        if rc:
            return rc
        steps.append({"step": "alternate", "max_rounds": args.alternate_rounds,
                      "eps_kj": args.alternate_eps_kj, "prior": bonded_method,
                      "charge_step": "keep" if charge == "entry" else charge})
        cur = workdir / "alternate"

    ir_final = ir_io.from_json(cur / "ir.json")
    bundle = ir_coords.from_json(cur / "coords.json")
    written = _write_engines(ir_final, bundle.positions_nm, workdir, args.output)
    manifest = {
        "task": "MVP-6 single-command run (design §22)",
        "argv": sys.argv,
        "preset": args.preset,
        "preset_config": cfg,
        "resolved": {"hessian": hessian, "bonded_method": bonded_method,
                     "torsion": torsion, "charge": charge},
        "steps": steps,
        "outputs": {k: str(v) for k, v in written.items()},
        "rigid_torsion_note": (
            "设计 §17.4 的 rigid_torsion:drih 未执行（DRIH 是 bonded 方法；设计表内部不一致"
            "待澄清，2026-11-11 计划 §4）"
            if cfg.get("rigid_torsion") and torsion is None else None),
    }
    (workdir / "run_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"done: preset={args.preset} → {workdir}")
    for kind, path in written.items():
        print(f"{kind}: {path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    from ffcompiler import __version__

    parser = argparse.ArgumentParser(
        prog="ffcompiler",
        description=(
            "引擎无关的小分子力场编译器：ForceFieldIR、GROMACS/AMBER/OpenMM 原生导出、"
            "由 Hessian 推导 bond/angle 参数"
        ),
    )
    parser.add_argument("--version", action="version", version=f"ffcompiler {__version__}")
    sub = parser.add_subparsers(dest="command", required=False)

    p_convert = sub.add_parser("convert", help="导入 prmtop（或 --ir-in）并按 --output 写出")
    _add_common_inputs(p_convert)
    p_convert.add_argument("--output", nargs="+", required=True,
                           choices=["gromacs", "amber", "openmm"])
    p_convert.add_argument("--outdir", required=True, type=Path)
    p_convert.add_argument("--ir-json", type=Path, default=None)

    p_check = sub.add_parser("check-equivalence", help="跨引擎能量/力等价检查")
    _add_common_inputs(p_check)
    p_check.add_argument("--workdir", required=True, type=Path)

    p_derive = sub.add_parser(
        "derive-bonded", help="从 Hessian 推导 bond/angle 参数并导出（MVP-1）"
    )
    _add_common_inputs(p_derive)
    p_derive.add_argument("--hessian-provider", required=True,
                          choices=["gfnff", "gfn2", "fchk", "orca-hess", "cp2k-out"])
    p_derive.add_argument("--hessian-file", type=Path, default=None)
    p_derive.add_argument("--method", required=True,
                          choices=["mseminario", "m2seminario", "drih", "localhess"],  # localhess experimental（决策 0023）
    )
    p_derive.add_argument("--no-symmetrize", action="store_true")
    p_derive.add_argument("--linear-angles", choices=["error", "library"],
                          default="error")
    p_derive.add_argument("--output", nargs="+", required=True,
                          choices=["gromacs", "amber", "openmm"])
    p_derive.add_argument("--outdir", required=True, type=Path)
    p_derive.add_argument("--ir-json", type=Path, default=None)
    p_derive.add_argument("--coords-json", type=Path, default=None)

    p_tors = sub.add_parser("derive-torsions", help="MLP（MACE-POLAR）二面角扫描与拟合（MVP-2）")
    _add_common_inputs(p_tors)
    p_tors.add_argument("--reference", choices=["auto", "mace", "mm", "xtb-gfn2"], default="auto",
                        help="auto（默认）= 离子/两性离子用 xtb-gfn2、其余 mace（决策 0028）；"
                             "mace/xtb-gfn2 显式强制；mm 为测试用 GAFF2 自身 MM")
    p_tors.add_argument("--device", default="cpu")
    p_tors.add_argument("--step-deg", type=float, default=10.0)
    p_tors.add_argument("--refinement-rounds", type=int, choices=range(4), default=0,
                        help="单遍之后额外做 0–3 轮顺序重拟合（默认 0，不重扫）；换电荷时沿用记录值")
    p_tors.add_argument("--multistart", type=int, default=0,
                        help="MVP-7 多起点（§10.4）：额外的 ETKDG 起点数（默认 0 = 现行单起点，"
                             "缓存键与行为逐位不变）；x0 恒为第一起点，Fourier 拟合消费包络")
    p_tors.add_argument("--multistart-threshold", type=float, default=None,
                        help="分支聚类阈值（对齐后重原子 RMSD，nm；默认 0.05）")
    p_tors.add_argument("--output", nargs="+", required=True,
                        choices=["gromacs", "amber", "openmm"])
    p_tors.add_argument("--outdir", required=True, type=Path)
    p_tors.add_argument("--ir-json", type=Path, default=None)
    p_tors.add_argument("--coords-json", type=Path, default=None)
    p_tors.add_argument("--scan-cache", type=Path, default=None, help="扫描缓存目录（默认 <outdir>/scans）")

    p_chg = sub.add_parser("assign-charges", help="电荷 provider：载入 / AM1-BCC / NAGL（MVP-3）")
    _add_common_inputs(p_chg)
    p_chg.add_argument("--method", required=True, choices=["loaded", "am1bcc", "nagl"])
    p_chg.add_argument("--charges-file", type=Path, default=None, help="loaded：mol2 或每行一个电荷的文本")
    p_chg.add_argument("--scan-cache", type=Path, default=None, help="IR 有 MLP 二面角时重拟合用的扫描缓存")
    p_chg.add_argument("--output", nargs="+", required=True, choices=["gromacs", "amber", "openmm"])
    p_chg.add_argument("--outdir", required=True, type=Path)
    p_chg.add_argument("--ir-json", type=Path, default=None)
    p_chg.add_argument("--coords-json", type=Path, default=None)

    p_gfit = sub.add_parser(
        "global-fit", help="QMDFF 式全局 Hessian 拟合（MVP-1b；C4 起暴露 CLI）"
    )
    _add_global_fit_options(p_gfit)

    p_alt = sub.add_parser(
        "alternate",
        help="MVP-9：charge → derive-torsions（缓存重拟合）→ global-fit 交替至收敛（设计 §6.4.6）")
    _add_global_fit_options(p_alt)
    p_alt.add_argument("--scan-cache", type=Path, default=None,
                       help="derive-torsions 的扫描缓存目录（IR 有 MLP 二面角时必需）")
    p_alt.add_argument("--charge-method", choices=["keep", "am1bcc", "nagl", "loaded"],
                       default="keep",
                       help="每轮的电荷步骤（keep = 保留现有电荷，不重跑 provider；默认 keep）")
    p_alt.add_argument("--charges-file", type=Path, default=None)
    p_alt.add_argument("--max-rounds", type=int, default=3, help="最多轮数 N（设计 §6.4.6 默认 3）")
    p_alt.add_argument("--eps-kj", type=float, default=1e-4,
                       help="组合完成判据 ε（kJ/mol，能量等效；默认 1e-4，用户 2026-12-04 拍板）")

    p_stale = sub.add_parser(
        "check-staleness", help="检查拟合依赖（H_fixed / MM 扣除）是否过期（C4）"
    )
    p_stale.add_argument("--ir-in", required=True, type=Path)
    p_stale.add_argument("--eps-kj", type=float, default=None,
                         help="交替语境（MVP-9 §6.4.6）：proper/bond/angle 数值差按能量等效 ≤ ε 视为一致"
                              "（kJ/mol；默认不给 = 严格逐位比较）")

    p_init = sub.add_parser("init-config", help="生成外部工具位置配置（不入库），能自动找到的先填上")
    p_init.add_argument("--output", type=Path, default=None,
                        help="默认写到 FFC_CONFIG 或 ~/.config/crucible/tools.toml")
    p_init.add_argument("--force", action="store_true", help="覆盖已存在的文件")
    sub.add_parser("check-env", help="逐项显示外部工具解析到哪里、来源与版本")

    p_enter = sub.add_parser("enter", help="分子入口（MVP-6）：SDF → GAFF2 骨架 IR（设计 §3.1）")
    p_enter.add_argument("sdf", type=Path)
    p_enter.add_argument("--net-charge", type=int, default=None,
                         help="净电荷；缺省取 SDF formal charge 总和")
    p_enter.add_argument("--name", default=None, help="分子名（缺省 SDF _Name 或文件名）")
    p_enter.add_argument("--outdir", required=True, type=Path)
    p_enter.add_argument("--output", nargs="+", choices=["gromacs", "amber", "openmm"],
                         default=[], help="可选：入口 IR 直接导出引擎文件")

    p_run = sub.add_parser("run", help="§22 单命令：SDF → preset 全流程参数化 → 导出（MVP-6）")
    p_run.add_argument("sdf", type=Path)
    p_run.add_argument("--preset", choices=sorted(PRESETS), default=None,
                       help="设计 §17 preset：fast | balanced | high | rigid（必需）")
    p_run.add_argument("--charge", choices=["entry", "am1bcc", "nagl", "loaded"], default=None,
                       help="覆盖 preset 电荷 provider（new_charge=MVP-4 未立项会报错；"
                            "entry=保留入口 AM1-BCC 骨架电荷，决策 0024 裁定 1）")
    p_run.add_argument("--charges-file", type=Path, default=None,
                       help="--charge loaded 的电荷文件（mol2 或每行一个）")
    p_run.add_argument("--hessian", choices=["gfnff", "gfn2", "fchk", "orca-hess", "cp2k-out"],
                       default=None, help="覆盖 preset 的 Hessian provider")
    p_run.add_argument("--hessian-file", type=Path, default=None,
                       help="fchk/orca-hess/cp2k-out 的 Hessian 文件")
    p_run.add_argument("--bonded-method", choices=["mseminario", "m2seminario", "drih"],
                       default=None, help="覆盖 preset 的 bonded 方法")
    p_run.add_argument("--torsion", choices=["mlp", "none"], default=None,
                       help="覆盖 preset 的 torsion 步（none=跳过，如 rigid）")
    p_run.add_argument("--device", default="cpu", help="MACE 设备")
    p_run.add_argument("--step-deg", type=float, default=10.0)
    p_run.add_argument("--refinement-rounds", type=int, choices=range(4), default=0)
    p_run.add_argument("--alternate-rounds", type=int, default=0,
                       help="MVP-9：torsion 之后跑 charge→torsions→global-fit 交替至多 N 轮"
                            "（默认 0 = 不跑，行为不变；设计 §6.4.6 默认 N = 3）")
    p_run.add_argument("--alternate-eps-kj", type=float, default=1e-4,
                       help="交替的组合完成判据 ε（kJ/mol，能量等效；默认 1e-4）")
    p_run.add_argument("--net-charge", type=int, default=None,
                       help="净电荷；缺省取 SDF formal charge 总和")
    p_run.add_argument("--name", default=None, help="分子名（缺省 SDF _Name 或文件名）")
    p_run.add_argument("--workdir", type=Path, default=None,
                       help="运行目录（缺省 ./<sdf stem>_ffcompiler）")
    p_run.add_argument("--force", action="store_true", help="允许覆盖已存在的运行目录")
    p_run.add_argument("--output", nargs="+", choices=["gromacs", "amber", "openmm"],
                       default=None, help="最终导出引擎（可多选；缺失时报错，见 _do_run）")

    # §22 字面形式（`ffcompiler ligand.sdf --preset fast`）：argparse 的 subparsers 会把
    # 首个位置参数当子命令名，故在解析前垫一个 run（2026-11-11 计划 §3）。
    tokens = list(sys.argv[1:]) if argv is None else list(argv)
    if tokens and not tokens[0].startswith("-") and tokens[0] not in _SUBCOMMANDS:
        tokens.insert(0, "run")

    args = parser.parse_args(tokens)
    if args.command is None:
        parser.print_help()
        return 2
    _validate_common_inputs(parser, args)
    try:
        if args.command == "convert":
            return _do_convert(args)
        if args.command == "check-equivalence":
            return _do_check_equivalence(args)
        if args.command == "derive-bonded":
            return _do_derive_bonded(args)
        if args.command == "derive-torsions":
            return _do_derive_torsions(args)
        if args.command == "assign-charges":
            return _do_assign_charges(args)
        if args.command == "global-fit":
            return _do_global_fit(args)
        if args.command == "alternate":
            return _do_alternate(args)
        if args.command == "check-staleness":
            return _do_check_staleness(args)
        if args.command == "init-config":
            return _do_init_config(args)
        if args.command == "check-env":
            return _do_check_env(args)
        if args.command == "enter":
            return _do_enter(args)
        if args.command == "run":
            return _do_run(args)
    except Exception as exc:  # noqa: BLE001 - CLI 边界：任何错误都以 1 退出
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 2  # pragma: no cover - argparse 已处理


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
