# GSE273763 独立人 DKD 肾组织 Bulk 验证

## 设计

GSE273763 包含 50 例 DKD 和 13 例供体对照的 FFPE 肾活检 Bulk RNA-seq。该队列
与 GSE195460 及既往 Bulk 队列独立。使用冻结模块、TMM、limma-voom 和
robust/trend eBayes。

## 结果

相对供体对照：

- M1 activation：`d=3.83`，95% CI `3.19–4.88`，`P<0.001`；
- M0 AHR core：`d=0.24`，95% CI `-0.29–0.78`，`P=0.379`；
- metabolic/ER：`d=-0.38`，95% CI `-1.03–0.19`，`P=0.233`；
- 泛炎症：`d=2.00`，`P<0.001`；
- 泛 ECM/EMT：`d=1.08`，`P<0.001`；
- 内皮含量代理：`d=-1.24`，`P<0.001`。

## 判定

1. Endothelial activation 升高在五个 Bulk 来源中保持一致；
2. AHR core 降低没有在独立 GSE273763 中复现；
3. metabolic/ER 方向也不稳定；
4. 因而两轴结构具有队列/平台依赖性，不能写成普遍规律；
5. Bulk 仍不提供内皮细胞室特异性。

这一反证进一步说明，主论文应强调“activation elevation 较稳健、AHR suppression
具有背景依赖”，而不能只保留支持性 Bulk 队列。
