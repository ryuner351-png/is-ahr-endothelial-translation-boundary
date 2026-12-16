# GSE233064 人内皮 ARNT 直接扰动源数据定量核查

来源：Communications Biology 2025，PMID 40089572；Supplementary Data 1。

该分析是对已发表源数据的回顾性定量核查，不是预注册的全转录组分析。
它提供直接的人内皮 ARNT 双向扰动与炎症标志物证据，但不能替代 ARNT 扰动 RNA-seq。

| 图 | 细胞 | 检测 | 比较 | n | Hedges g | 方向性精确 P | 方向符合 |
|---|---|---|---|---:|---:|---:|---|
| 7C | HCMVEC | ARNT (qPCR) | siARNT - scramble | 3/3 | -12.285 | 0.0500 | True |
| 7B | HCMVEC | IL6 (IL6 immunofluorescence intensity) | siARNT - scramble | 6/8 | 2.132 | 0.0003 | True |
| 7D | HCMVEC | ICAM1 (qPCR) | siARNT - scramble | 5/5 | 1.673 | 0.0119 | True |
| 7D | HCMVEC | VCAM1 (qPCR) | siARNT - scramble | 5/5 | 1.744 | 0.0119 | True |
| 7D | HCMVEC | TNF (qPCR) | siARNT - scramble | 5/5 | 0.771 | 0.1111 | True |
| 8B | HAEC | IL6 (qPCR) | siHIF2A+ARNT-OE - siHIF2A | 3/3 | -10.790 | 0.0500 | True |
| 8B | HAEC | ICAM1 (qPCR) | siHIF2A+ARNT-OE - siHIF2A | 3/4 | -9.984 | 0.0286 | True |
| 8B | HAEC | VCAM1 (qPCR) | siHIF2A+ARNT-OE - siHIF2A | 3/6 | -8.892 | 0.0119 | True |
| 8B | HAEC | TNF (qPCR) | siHIF2A+ARNT-OE - siHIF2A | 3/3 | -4.486 | 0.0500 | True |

解释边界：`ICAM1` 和 `IL6` 属于冻结 M1 基因，但该数据只覆盖 M1 的少数组分，
不能据此声称完整 M1 模块已在 ARNT 扰动中被复现。Figure 8B 的 ARNT 过表达
发生在 HIF2A siRNA 背景中，因此它验证的是该背景下的救援效应。
