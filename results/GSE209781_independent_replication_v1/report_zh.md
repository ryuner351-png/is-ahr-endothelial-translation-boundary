# GSE209781 独立 DKD 内皮复现结果

判定：**two-axis replication**。

统计单位为 3 例 DKD 与 3 例对照的供体级内皮 pseudobulk。
Hedges' g 为 DKD−control；95% CI 为原始均值差的 Welch 区间。
方向性精确 P 由全部 20 种 3/3 标签置换计算。

| 模块 | Hedges g | Δ Welch 95% CI | 方向性精确 P | 双侧 Welch P | 方向符合 |
|---|---:|---:|---:|---:|---|
| M0_AHR_core | -0.101 | [-1.778, 1.651] | 0.5000 | 0.8906 | True |
| M1_endothelial_activation | 0.489 | [-1.471, 2.544] | 0.2500 | 0.4966 | True |
| paired_decoupling_activation_minus_AHR | 0.803 | [-1.000, 2.200] | 0.2000 | 0.3107 | True |
| metabolic_ER_stress_reprogramming | -0.324 | [-1.748, 1.280] | 不适用 | 0.6541 | None |
| generic_inflammation | 0.058 | [-1.420, 1.508] | 不适用 | 0.9345 | None |
| generic_ECM_EMT | -0.808 | [-0.729, 0.315] | 不适用 | 0.3015 | None |
| endothelial_content_proxy | -1.366 | [-2.309, 0.496] | 不适用 | 0.1302 | None |

边界：n=3/组，检验效能很低；精确方向性 P 的最小可达值为 0.05。
该结果只表示第二个独立人肾单细胞队列中的方向性与效应量证据，不证明普遍性。
所有模块、细胞标签、标准化和置换规则均在查看疾病模块分数前冻结。
