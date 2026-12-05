"""MVP-9 §A 回归：conformer_hessians=() 时与改前 global_fit 逐位相同（乙醇 GFN2 固件）。"""
import dataclasses
import importlib.util
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "tests" / "unit"))

import test_global_fit as T  # noqa: E402
from ffcompiler.bonded.global_fit import global_fit as new_fit  # noqa: E402
from ffcompiler.hessian.xtb import read_xtb_hessian  # noqa: E402
from ffcompiler.ir import io as ir_io  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "global_fit_pre", Path(__file__).with_name("global_fit_pre_mvp9.py"))
pre = importlib.util.module_from_spec(spec)
sys.modules["global_fit_pre"] = pre
spec.loader.exec_module(pre)

ir, p = T._load_ir("ethanol")
h = read_xtb_hessian(T.XTB_FIXTURE / "hessian", T.XTB_FIXTURE / "xtbopt.xyz", method="gfn2")
out = Path(__file__).with_name("c1_bitwise")
out.mkdir(exist_ok=True)
ok = True
for joint in (False, True):
    for sym in (True, False):
        kw = dict(prior_method="m2seminario", input_positions_nm=p, symmetrize=sym, joint_fit=joint)
        a_ir, _, a_rep = pre.global_fit(ir, h, **kw)
        b_ir, _, b_rep = new_fit(ir, h, **kw)
        tag = f"joint{int(joint)}_sym{int(sym)}"
        ir_io.to_json(a_ir, out / f"{tag}_pre.json")
        ir_io.to_json(b_ir, out / f"{tag}_new.json")
        same_ir = (out / f"{tag}_pre.json").read_bytes() == (out / f"{tag}_new.json").read_bytes()
        a_d = dataclasses.asdict(a_rep)
        b_d = {k: v for k, v in dataclasses.asdict(b_rep).items() if k in a_d}
        diff = [k for k in a_d if json.dumps(a_d[k], sort_keys=True) != json.dumps(b_d[k], sort_keys=True)]
        extra = {k: v for k, v in dataclasses.asdict(b_rep).items() if k not in a_d}
        print(f"{tag}: IR JSON identical={same_ir}; report fields differing={diff}; new-only fields={extra}")
        ok &= same_ir and not diff
print("ALL IDENTICAL" if ok else "MISMATCH")
