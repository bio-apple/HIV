# Stanford HIVdb Sequence Analysis

[HIVdb Sequence Analysis](https://hivdb.stanford.edu/hivdb/by-sequences/) 根据 HIV-1 蛋白酶、逆转录酶和/或整合酶序列，给出相对野生型的推断耐药水平。用途是教育性注释，不根据治疗史给出用药方案。

当前线上版本：Sierra 3.5.7（2026-09-27），HIVdb 算法 10.2（2026-04-26）。见 [Release Notes](https://hivdb.stanford.edu/page/release-notes/)。

相邻入口：

- 突变列表：[by-patterns](https://hivdb.stanford.edu/hivdb/by-patterns/)
- NGS reads：[by-reads](https://hivdb.stanford.edu/hivdb/by-reads/)

## 输入与输出

网页可粘贴或上传序列。单条可以是纯核酸或 FASTA，多条必须用 FASTA。网页表单上限 1000 条，每条最多 3000 个核苷酸，支持 IUPAC 兼并碱基。

提交后，序列对齐到 HIV-1 亚型 B 共识氨基酸序列。报告包括覆盖范围、初步亚型、质控、突变分类、药物耐药等级和罚分表。耐药等级为：

| 总分 | 等级 |
| --- | --- |
| 0–9 | Susceptible |
| 10–14 | Potential low-level resistance |
| 15–29 | Low-level resistance |
| 30–59 | Intermediate resistance |
| ≥60 | High-level resistance |

程序化调用可用 [Sierra Web Service 2](https://hivdb.stanford.edu/page/webservice/) 或 [SierraPy](https://github.com/hivdb/sierra-client/tree/master/python)：

```bash
sierrapy fasta input.fasta -o output.json
```

## 和本仓库的关系

本仓库主交付物是 `{样本名}.contigs.fasta`。若 contig 覆盖 PR、RT 或 IN，可作为 `by-sequences` 的输入。去冗余后的独特合并序列可能超过网页 1000 条上限。NGS 低频突变走 `by-reads`。
