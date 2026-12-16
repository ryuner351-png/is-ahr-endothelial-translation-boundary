# 子模块解偶联叙事的证据版（v1）

## 结论先行

可以把文章从“复合评分失败”提升为“**锁定复合评分掩盖了方向相反的生物学子模块**”。
当前结果支持的核心表述是：

> 在人 DKD 肾脏内皮中，等权 IS/AhR 复合评分接近零，但内部并非均匀失效：
> AHR core 下调、内皮 activation 上调；内皮内的 activation–AHR 与
> activation–代谢差值为正。外部肾小球组织中也反复出现 activation 升高伴 AHR
> core 降低，但代谢轴方向依赖组织环境。

但必须保留两条边界：

1. 这支持的是**内皮内部相对保留 activation 轴**，不是“activation 只存在于内皮”。
   成纤维/间质和 RTEC 的点估计也出现 AHR 降低和 activation 升高，且区间很宽。
2. 这些 Bulk 队列没有内皮标签，只能验证组织水平的外部一致性，不能证明内皮细胞室
   特异性；本数据也没有可用的髓系比较。

## 1. 锁定复合评分的分解

| 单核内皮结局 | DKD−对照均值差 | Cohen's d（95% CI） | Welch P |
|---|---:|---:|---:|
| AHR core | −0.493 | −1.20（−3.39 至 −0.18） | 0.077 |
| Endothelial activation | +0.444 | +1.10（+0.17 至 +2.63） | 0.158 |
| Metabolic/ER stress | −0.400 | −0.80（−3.86 至 +0.43） | 0.257 |
| 等权复合 Module A | −0.150 | −0.43（−2.94 至 +0.78） | 0.523 |
| 泛炎症对照 | −0.050 | −0.22（−2.80 至 +1.04） | 0.739 |
| 泛 ECM/EMT 对照 | −0.110 | −0.53（−2.41 至 +0.69） | 0.427 |

这组结果说明负向复合评分主要可能被 AHR core 与代谢轴抵消，而 activation 并非泛
NF-κB/EMT 对照同步升高。

内皮内先按供体形成模块差值，再比较 DKD 与对照：

| 内皮内配对差值 | DKD−对照差值的变化 | Cohen's d（95% CI） | Welch P | BH q |
|---|---:|---:|---:|---:|
| activation − AHR | +0.938 | +1.70（+0.71 至 +4.18） | 0.033 | 0.0502 |
| activation − metabolic | +0.844 | +2.31（+1.69 至 +4.49） | 0.0035 | 0.0106 |
| AHR − metabolic | −0.093 | −0.19（−1.39 至 +1.68） | 0.772 | 0.772 |

因此，最稳妥的机制性描述是：**activation 轴相对于 AHR 和代谢轴被保留/上调**；
AHR 与代谢二者谁下降更多并不明确。这些是锁定结果出现后新增的探索性对比，不能
伪装成原先锁定的验证终点。

## 2. 细胞区室对照

| 模块 | 内皮 d | 成纤维/间质 d | RTEC/PCT d |
|---|---:|---:|---:|
| AHR core | −1.20 | −1.65 | −1.05 |
| Activation | +1.10 | +0.64 | +0.82 |
| Metabolic/ER stress | −0.80 | −0.49 | +0.10 |
| Composite A | −0.43 | −0.80 | +0.06 |

所有三个细胞区室的点估计都表现为 AHR 降低和 activation 升高。内皮区的 activation
点估计最大，但区间相互重叠，而且没有锁定交互检验，不能写成内皮特异性。
髓系在该数据中仍不可比较。该表的作用是防止把全肾或全细胞共享的改变包装成内皮
专属现象。

## 3. 外部 Bulk 组织背景

主要慢性 DKD 对比的效应如下（DKD−对照）：

| 队列/平台（DKD/对照） | AHR core d | Activation d | Metabolic d | Composite d |
|---|---:|---:|---:|---:|
| GSE30528 肾小球（9/13） | −2.16 | +0.52 | +0.14 | −0.50 |
| GSE104948-GPL22945 肾小球（7/21） | −1.70 | +1.54 | +0.93 | +0.37 |
| GSE104948-GPL24120 肾小球（5/5） | −0.64 | +0.93 | +0.80 | +0.39 |
| GSE142025 全肾 Advanced DKD（21/9） | −1.00 | +0.30 | −0.10 | −0.21 |

描述性随机效应汇总（肾小球三个平台层，注意不是三个独立队列）：

- AHR core：`d=−1.57`，95% CI `−2.38` 至 `−0.76`，`I²=39.6%`。
- Activation：`d=+0.98`，95% CI `+0.34` 至 `+1.62`，`I²=17.7%`。
- Metabolic：`d=+0.57`，95% CI `+0.01` 至 `+1.12`，`I²=0%`。
- Composite A：`d=+0.03`，95% CI `−0.57` 至 `+0.64`。

可报告的外部一致性有两层：

1. 四个主要来源均出现“AHR core 降低 + activation 升高”。
2. 严格的三轴方向模式（activation 升高、AHR 和 metabolic 均降低）只在
   `GSE142025 Advanced DKD` 1/4 来源中出现；肾小球 Bulk 的 metabolic 轴反而升高。

所以不能把“代谢轴在慢性 DKD 中一致下降”写进结论。更准确的主线是
**AHR-core suppression + activation retention**，并把 metabolic 轴写成组织环境依赖。
“两轴解偶联”是看到结果后的简化概括，必须标为探索性，不能覆盖已经预先声明的
三轴模式失败。

小管组织结果也不一致：`GSE30529` 的 AHR 为正向，而 `GSE104954` 两个平台层为负向；
activation 在小管组织整体偏正向。这进一步说明不能把全肾/小管 Bulk 当作内皮验证。

## 4. 泛损伤与细胞含量对照

- 单核内皮内的泛炎症及泛 ECM/EMT 对照均接近零，因此 activation 并不是一个简单的
  全细胞泛损伤评分同步升高。
- 多个 Bulk 组织背景中，泛 ECM/EMT 信号显著升高，说明 DKD 组织的激活信号与慢性
  纤维化背景共存，不能称为疾病特异。
- 内皮含量代理在 GSE30528 和 GSE142025 中下降，而 activation 点估计上升，这不支持
  “只是因为内皮 mRNA 变多”。但该代理不是反卷积，不能作为严格组成校正。

## 5. 可用的论文主线

建议题目方向：

> Submodule decoupling masks an IS/AhR-associated endothelial program in human
> chronic diabetic kidney disease: a protocol-locked snRNA-seq and multi-cohort
> kidney bulk study

结果部分建议按以下顺序：

1. Locked equal-weight composite shows no coherent disease induction.
2. Within endothelial donors, activation is retained relative to AHR-core and
   metabolic/ER-stress axes.
3. The activation–AHR divergence is externally consistent in glomerular tissue
   contexts, whereas the metabolic direction is tissue-dependent.
4. Cell-compartment and generic-injury controls define the endothelial and
   translational boundary.

## 6. 必须避免的写法

- 不写“完整 IS/AhR 程序在内皮中被证实选择性保留”。应写“锁定的等权复合评分掩盖了
  activation 与 AHR core 的相对分离”。
- 不写“Bulk 复现证明内皮特异性”。Bulk 只能证明组织背景一致。
- 不写“AHR/IS 轴在体外急性刺激中的结果可直接迁移至慢性 DKD”。
- 不写“训练免疫样重编程已被证实”。
- 不把 `activation–AHR` 的 BH `q=0.0502` 写成显著通过；应完整报告边界值。
- 不把早期 DKD 的正向 activation 当成主结果；`GSE142025 Early_DKD` 方向与
  Advanced DKD 明显不同。

## 7. 充分性判断

这套证据足以把论文从“单纯阴性”升级为有解释力的**子模块解偶联与转化边界研究**，
并明确给出复合代理评分为什么失效、后续应如何按轴建模。它尚不足以把“选择性保留”
升级成已确证的内皮特异性或 IS 特异性机制。若再增加一个人内皮标签独立队列并复现
同一两轴结构，叙事才接近不可动摇；当前最合规的定位是“锁定主分析 + 探索性机制
解释 + 多队列组织背景”。
