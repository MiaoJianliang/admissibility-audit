---
name: dor-audit-coverage
layer: K 报告与审计
source: 自有（审计检查 2）
status: implemented
---

# dor-audit-coverage（可判定域 / 覆盖度）

**职责**：判定基因是否被至少 k 个队列共同测量；把"未测够"与"不显著"严格区分。
**输入**：覆盖矩阵（基因 × 队列）或逐队列基因列表；`k_min`（默认 3）。
**输出**：每基因 k；可判定/未测够分类；各 k 的基因数与分母。
**工具**：`modes/audit_layer.py`（覆盖度项）。
**判据**：k ≥ k_min 才可讨论跨队列一致性；报告中必须给各 k 的分母。
**失败返回**：`missing:coverage_matrix`。
**实证**：人类视图 k=1 占 24.6%；主流 ∩ 面板后候选池 73 个。
