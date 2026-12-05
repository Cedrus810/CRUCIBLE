# MVP-9 多构象联合拟合与交替收口 — 计划（2026-12-04）

依据：设计稿 §6.4.5、§6.4.6、§23 MVP-9；决策 0024 裁定 4、5（"开工数值在计划里锁定"）。
用户 2026-12-04 原话："让我们继续完成没完成的东西吧"。MVP-9 是 HANDOVER"代码侧未做的事"
里唯一不缺研究决定、不缺 Gate 机器的纯代码项。

## 必读（开工前全部读完）

- `forcefield_compiler_design.md` 全文（2026-12-04 已读）；重点 §6.4.4–§6.4.6、§10.4、§3.1 几何合同。
- `docs/decisions/0024-next-phase-design.md`。
- `docs/theory/hessian_methods.md` §5（含 §5.5 MVP-8 与 2026-12-03 键 C_t 修正）。
- `jobs/torsion_b3_order_20261018/report.md`（ε 的唯一实测依据）。
- 代码：`bonded/global_fit.py`、`bonded/staleness.py`、`torsion/mlp.py::refit_torsions`、
  `torsion/multistart.py::etkdg_starts`、`hessian/xtb.py::run_xtb_hessian`、`cli.py::_do_run`。

## 0. 与现行裁定的衔接

- MVP-8 是本计划 C = 1 的特例；`joint_fit=True` 且只给 x0 一个 Hessian 时，结果必须与现行
  MVP-8 **逐位相同**（回归判据）。默认 `global_fit`（非 joint）逐位不变。
- 多构象只拟合 bond/angle 的 (k, q⁰)；charge、LJ 不进目标；flexible torsion 仍归 §10（§6.4.5 边界）。
- 构象生成是显式步骤（§3.1 几何合同）：只在用户给出 `--conformers C` 时发生，并全部进 provenance。
- 不加自动判废阈值、不加拦运行的门：留出验证与收敛诊断只报数（沿用用户 2026-10-17
  "先看分布"与多起点报告"只列数、不判定"的口径）。

## 1. §A 多构象联合目标（`bonded/global_fit.py`）

目标（§6.4.5 原式，D = I、W = 1，与 MVP-8 相同）：

  min_{s≥0, q⁰}  Σ_c [ ‖y_c − D_H,c(q⁰) s‖² + μ ‖g_c^fixed + D_g,c(q⁰) s‖² ] + λ ‖s − 1‖²

- 接口：`global_fit(..., joint_fit=True, conformer_hessians: Sequence[CartesianHessian] = ())`。
  `h`（第 0 个）就是 x0 的 Hessian；`conformer_hessians` 是其余 C − 1 个。非空而 `joint_fit=False` → ValueError。
- 每个构象各自求 B_c、C_t,c、H_c^fixed、g_c^fixed、q_t(x_c)；q⁰ 共享、按等价类共享。
- 先验 k、q⁰ 初值与边界都取自 x0（与 MVP-8 一致；C = 1 退化的前提）。
- λ = α · trace(DᵀD) / n_c，D 为全部构象 Hessian 块的堆叠设计矩阵（C = 1 时即现行定义）。
- 残差排列 [H_1, g_1, H_2, g_2, …, prior]；C = 1 时与现行完全同序，保证逐位退化。
- 混源禁止（§6.4.5 一致性条）：全部 Hessian 的 provider 与 method 必须相同，否则 ValueError；
  每个构象各自过 `check_hessian`；任一构象出现线性角 → 沿用 MVP-8 拒绝。
- 报告新增 `per_conformer`：逐构象 x_c 处最大力（前/后）、频率 RMSE（前/后）、参考相对能量与
  FF 相对能量（相对 x0）。

## 2. §B 参考构象集（新模块 `bonded/conformers.py`）

流程（§6.4.5 构象集合同）：

1. x0 构象 = 现行路径的 x0 Hessian（输入几何经同一 provider `--ohess vtight` 优化），**固定为第 0 个**；
2. ETKDGv3 嵌入 `n_embed` 个（种子固定，进 provenance）→ 每个用与 x0 **同一 provider/method** 的
   `run_xtb_hessian`（含现行鞍点重启）优化并取 Hessian；优化后成键拓扑变化或 xtb 失败 → 记录并跳过，
   不中止（沿用库里已有的容错语义）；
3. 能量：读 `xtbopt.xyz` 注释行（`_xyz_energy_hartree`，已有函数）；
4. 去重：与 x0 及已接受构象比较，**全原子**对称感知 RMSD（RDKit `rdMolAlign.GetBestRMS`，含氢）
   ≤ r_dup **且** |ΔE| ≤ e_dup 记为重复。必须含氢：乙醇只有 3 个重原子，各构象重原子几乎重合，
   只看重原子会把 gauche/trans 合并；
5. 筛选：x0 → 全局极小（若不是 x0）→ 其余按能量升序，直到 C 个；可选 `--energy-window-kj`
   （无默认，不给就不筛窗口）；找到的不同极小少于 C 时用实际个数并在报告里写明；
6. 续跑：每个嵌入一个工作目录 `conformers/embed_<k>/`；已有完整输出（hessian + xtbopt.xyz）且
   `input.xyz` 文本逐字一致时复用（逐字比较，不用 hash）。

只支持能现算"优化 + Hessian"的 provider（gfnff / gfn2）；fchk / orca-hess / cp2k-out 与
`--conformers` 同用时报错说明（v1 不做外部多构象文件输入）。

## 3. §C 留出验证（报数，不判定）

C ≥ 2 时自动做留一（LOO）：对每个非 x0 构象 c，用其余构象（总含 x0）拟合，在 c 上评估：

- 频率 RMSE（FF Hessian@x_c vs H_ref,c）、x_c 处最大力、相对能量 E(x_c) − E(x0)（FF vs 参考）；
- 同时给出两组对照：全集拟合在 c 上的值（样本内）、C = 1（MVP-8）拟合在 c 上的值——后者直接回答
  §6.4.5 的科学问题"单构象参数能否推广"；
- C 个构象的相对能量排序：逐构象列 FF/参考两列与 Kendall τ。

产物 `holdout_report.json`。不设通过/不通过容差（待拍板 4）。

## 4. §D 交替协议与 ε 判据（§6.4.6）

- 库函数 `alternate(...)`（新模块 `pipeline/alternate.py` 或放 `bonded/`，施工时定位置，不影响合同）：
  一轮 = charge provider（按 IR 记录的方法重跑；entry/loaded 为原样保留）→ `refit_torsions`
  （只用扫描缓存、不重扫）→ `global_fit`（复用第 1 轮算好的 Hessian 列表，不重算 xtb——
  否则 x0 每轮微动会让扫描缓存键失效、触发整根键重扫）。
- 至多 N 轮（默认 3，设计稿给定）；每轮记录逐项变化；收敛 = 逐项变化 ≤ ε **且**
  `staleness(ir, eps=ε)` 全绿。到 N 不收敛：报告逐项残差、停在 N（产物语义见待拍板 5）。
- `staleness(ir, eps=None)`：默认严格 `==`，行为逐位不变；给 ε 时只对交替会改的字段
  （H_fixed 快照里 proper 的 force_constant；MM 快照里 bond/angle 的 k 与 q⁰）用 ε 判据，
  其余字段（电荷、相位、LJ、拓扑等）仍严格比较。CLI `check-staleness --eps-kj`。
- CLI：新子命令 `alternate`；`run --alternate-rounds N`（默认 0 = 现行行为逐位不变）。
- 轮数、ε、逐轮逐项变化进 provenance，整条链可重放。

## 5. 开工数值

| 数值 | 取值 | 依据 / 状态 |
|---|---|---|
| μ、q⁰ 边界、max_nfev、fit_tolerance | 沿用 MVP-8（4e4 nm⁻²、0.01 nm / 3°、50、1e-8） | MVP-8 已交付值 |
| C | 无默认，`--conformers C` 必须给出；设计量级 C ≤ 4 | 设计稿 §6.4.5 |
| ETKDG 种子 | 202611 | 沿用 MVP-7 `DEFAULT_MULTISTART["seed"]` |
| n_embed | 10 | **生成预算，不是判据**；无文献依据，成本 = 10 次 ohess；进 provenance |
| 能量窗口 | 无默认 | 无依据不设（全局规则）；用户可选给 |
| r_dup | 待拍板 3 | 现有 0.05 nm 是**重原子** RMSD 的项目值，换成全原子需确认 |
| e_dup | 待拍板 3 | 下限 = xtb vtight 能量收敛 1e-7 Eh（固件 `xtb.out:248`）；按冒烟实测重复极小的能量离散锁定 |
| N | 3 | 设计稿 §6.4.6 |
| ε | 待拍板 2 | B3 顺序实验：第 3 轮拟合项曲线差 ≤ 1e-4 kJ/mol（能量量纲） |
| 留出容差 | 不设（待拍板 4） | 全局规则：不加自创判据 |

**ε 的数值噪声前提**：锁定前在冒烟里实测 `global_fit` 对同一输入、不同初值的参数离散
（least_squares 的 ftol=1e-8 意味着平坦方向参数精度可能只有 ~1e-4 相对量级）。ε 不得比该噪声紧；
若候选 ε 比实测噪声紧，按实测放宽并写明。

## 6. 测试与冒烟

- 单测：合成"真值 FF"在多个几何上的 ff_hessian 作参考，C ≥ 2 时 k 与 q⁰ 可恢复；C = 1 与 MVP-8
  逐位相同；混源报错；构象模块用假 xtb runner（monkeypatch）测去重/筛选/续跑/失败跳过；
  `staleness(eps)` 默认逐位不变 + ε 边界用例；交替用 mm-self 参考的小分子（缓存）测收敛与 N 截停。
- external：真实 xtb 乙醇 GFN2 构象生成（gauche/trans 都要出现）。
- 冒烟（180/181/183 端到端一次，几分钟）：ethanol GFN2 `--conformers 3` 全链 + `alternate`
  （mm-self 参考，避免 MACE 成本）。正式跑批不在本计划内，另报资源。

## 7. 交付顺序

A（目标函数 + C = 1 逐位）→ B（构象集）→ C（LOO 报告）→ D（staleness ε → alternate → run 接入）
→ 冒烟 → 文档（HANDOVER / CHANGELOG / theory §5.6 / README Roadmap）。每步测试通过再进下一步。

## 8. 待拍板（用户 2026-12-04 逐条选定，原话为所选选项标签）

1. **x0 与全局极小**：设计稿写"全局极小必进"；本计划让 x0 固定为第 0 个、全局极小第 1 个
   （x0 是 §3.1 全部参考数据的锚点，且 C = 1 必须退化到 MVP-8）。
   **用户决定 2026-12-04**："x0 固定第 0 个 (Recommended)"。
2. **ε 的定义与数值**：推荐"能量等效"统一判据，ε_E = 1e-4 kJ/mol（B3 依据）：
   torsion |ΔV_n| ≤ ε_E；bond/angle 力常数 ½k_BT·|Δk|/k ≤ ε_E（T = 298.15 K，即 |Δk|/k ≤ 8.1e-5）；
   q⁰ ½k·Δq⁰² ≤ ε_E。bond/angle 部分没有实测先例，以噪声实测为前提。
   **用户决定 2026-12-04**："能量等效 1e-4 kJ/mol (Recommended)"（含"实测噪声更大就按实测放宽并写明"）。
3. **去重阈值**：r_dup 全原子 0.05 nm（借重原子项目值）；e_dup 按冒烟实测锁定（≥ 1e-7 Eh）。
   **用户决定 2026-12-04**："0.05 nm + 实测 e_dup (Recommended)"。
4. **留出容差**：只报数、不设通过线（Claude 按全局规则自定，未单独提问）。
5. **交替不收敛时的产物**：沿用"产物状态约定"（MVP-8 / 下界失败同口径：非标准文件名、
   不导出三引擎、退出 1），或照常导出只在报告里标 not_converged。
   **用户决定 2026-12-04**："沿用产物状态约定 (Recommended)"。

## 10. 施工记录（2026-12-04）

- §A–§D 全部交付；C = 1 与施工前 MVP-8 逐位相同；冒烟（181 本机）通过。细节与实测数见 HANDOVER 2026-12-04 节。
- **ε 定义的施工修正**：MLP Fourier 拟合的相位 δ 是连续参数，§8 第 2 条的"torsion |ΔV_n|"改为
  |V'e^{iδ'} − Ve^{iδ}|（同为能量等效、同 ε；B3 的曲线差口径）。
- **ε 噪声前提**：乙醇交替的轮间变化降到 1e-12 以下，噪声远小于 1e-4；其他分子未测。
- **e_dup 锁定**：默认 1e-7 Eh（2.6e-4 kJ/mol）；真 xtb GFN2 乙醇同一极小能量离散 ≤ 6.0e-5 kJ/mol。

## 9. 明确不做

外部多构象 Hessian 文件输入；质量加权 W/D（留 benchmark）；把留出结果做成自动判据；
多构象里重拟合 charge/LJ；改默认扫描协议；正式 Gate 与 μ 的更广分子集校准（另报资源）。
