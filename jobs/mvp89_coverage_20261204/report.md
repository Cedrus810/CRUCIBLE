# MVP-8/9 覆盖集统计（只列数，不判定）

分子 34；rc=0 31。力 kJ/mol/nm，频率 RMSE cm⁻¹；before = MVP-1b，after = 多构象联合；holdout_* = 各非 x0 构象上的平均（single = 只用 x0 拟合的参数）。

| name | rc | status | n_conformers | x0_max_force_before | x0_max_force_after | x0_freq_rmse_before | x0_freq_rmse_after | holdout_freq_rmse_single_mean | holdout_freq_rmse_full_mean | holdout_freq_rmse_loo_mean | kendall_tau_full | q0_at_bound | seconds |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ethanol | 0 | ok | 2 | 191 | 204 | 118 | 116 | 127 | 124 | 127 | 1 | 2 | 122 |
| nma | 0 | ok | 3 | 659 | 407 | 120 | 128 | 127 | 128 | 128 | 0.333 | 6 | 122 |
| methyl_benzoate | 0 | ok | 4 | 327 | 165 | 69.2 | 69.7 | 69.7 | 69.7 | 69.7 | 0 | 11 | 122 |
| benzene | 0 | ok | 1 | 234 | 22 | 47.5 | 51.4 |  |  |  |  | 2 | 91.4 |
| chlorobenzene | 0 | ok | 1 | 269 | 30.2 | 39 | 42.3 |  |  |  |  | 9 | 91.4 |
| norbornane | 0 | ok | 1 | 250 | 25.5 | 93.3 | 90.1 |  |  |  |  | 5 | 92.5 |
| cyclopropane | 0 | ok | 1 | 59.7 | 31.2 | 202 | 193 |  |  |  |  | 2 | 91 |
| cyclobutane | 0 | ok | 3 | 441 | 299 | 125 | 139 | 140 | 140 | 140 | 1 | 2 | 122 |
| dmso | 0 | ok | 3 | 171 | 53.7 | 130 | 122 | 122 | 122 | 122 | 0.333 | 1 | 122 |
| acetonitrile | 1 |  |  |  |  |  |  |  |  |  |  |  | 88.4 |
| acetate | 0 | ok | 4 | 936 | 890 | 148 | 137 | 138 | 139 | 139 | 0.333 | 3 | 51.8 |
| methylammonium | 0 | ok | 1 | 259 | 3.43 | 118 | 116 |  |  |  |  | 2 | 49.5 |
| methanol | 0 | ok | 1 | 235 | 196 | 153 | 160 |  |  |  |  | 2 | 48.7 |
| diethyl_ether | 0 | ok | 4 | 437 | 207 | 124 | 119 | 119 | 119 | 119 | -1 | 2 | 50.1 |
| thf | 0 | ok | 4 | 541 | 231 | 117 | 117 | 123 | 121 | 121 | -1 | 5 | 49.4 |
| acetone | 0 | ok | 4 | 622 | 398 | 123 | 110 | 110 | 110 | 110 | 0.333 | 3 | 49.5 |
| methyl_acetate | 0 | ok | 4 | 439 | 375 | 125 | 121 | 122 | 122 | 122 | -1 | 4 | 63.1 |
| methylamine | 0 | ok | 1 | 214 | 199 | 139 | 142 |  |  |  |  | 0 | 49.5 |
| aniline | 0 | ok | 1 | 596 | 288 | 43 | 51.3 |  |  |  |  | 10 | 54.9 |
| furan | 0 | ok | 1 | 116 | 37.5 | 98.8 | 95.2 |  |  |  |  | 7 | 41 |
| imidazole | 0 | ok | 1 | 319 | 66 | 86.1 | 82.6 |  |  |  |  | 8 | 41.2 |
| pyridine | 0 | ok | 1 | 373 | 29.6 | 54.9 | 59.6 |  |  |  |  | 4 | 41.8 |
| styrene | 0 | ok | 1 | 344 | 112 | 45.3 | 46.6 |  |  |  |  | 12 | 43.8 |
| naphthalene | 0 | ok | 1 | 229 | 64.7 | 49.7 | 52.3 |  |  |  |  | 7 | 54 |
| anisole | 0 | ok | 1 | 911 | 309 | 64.5 | 70.5 |  |  |  |  | 11 | 52 |
| oxirane | 1 | failed_lower_bound | 1 | 46.7 | 17.5 | 226 | 220 |  |  |  |  | 3 | 47.5 |
| methanethiol | 0 | ok | 1 | 137 | 73.5 | 135 | 132 |  |  |  |  | 1 | 47.9 |
| dimethyl_sulfide | 0 | ok | 3 | 69.1 | 63 | 158 | 151 | 151 | 151 | 151 | 1 | 2 | 44 |
| thiophene | 0 | ok | 1 | 48.1 | 36.8 | 72.7 | 76.7 |  |  |  |  | 5 | 39 |
| dcm | 0 | ok | 1 | 0.977 | 6.76 | 160 | 154 |  |  |  |  | 2 | 48.9 |
| chloroform | 0 | ok | 1 | 0.088 | 6.22 | 133 | 130 |  |  |  |  | 1 | 20.7 |
| tfe | 0 | ok | 2 | 613 | 327 | 105 | 101 | 99.9 | 105 | 99.9 | 1 | 5 | 23.1 |
| trimethyl_phosphate | 0 | ok | 4 | 335 | 406 | 133 | 132 | 127 | 130 | 130 | -1 | 2 | 30.1 |
| glycine_zwitterion | 1 |  |  |  |  |  |  |  |  |  |  |  | 33.6 |

## 非零退出

- acetonitrile: rc=1 — error: 内坐标集合含 1 个线性键角（> 175.0°）：[(0, 1, 2)]
- oxirane: rc=1 — error: global_fit 有 1 个等价类落在下界（k=0，决策 0014 方法局限）；按产物状态约定不导出三后端。诊断见 global_fit_report.json 与 ir_failed_lower_bound.json
- glycine_zwitterion: rc=1 — error: 键 (0, 6) 长度比超界：Hessian 几何 0.1906 nm / 输入 0.1055 nm = 1.806，允许 [0.8, 1.25]
