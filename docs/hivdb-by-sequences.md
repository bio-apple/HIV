# Stanford HIVdb Sequence Analysis

[HIVdb Program: Sequence Analysis](https://hivdb.stanford.edu/hivdb/by-sequences/) 是斯坦福 HIV Drug Resistance Database 的基因型耐药解释入口。输入 HIV-1 蛋白酶、逆转录酶和/或整合酶核酸序列，输出相对野生型的推断耐药水平。

当前线上版本：Sierra 3.5.7（2026-09-27），HIVdb 算法 10.2（2026-04-26）。见 [Release Notes](https://hivdb.stanford.edu/page/release-notes/)。

## 这个程序做什么

HIVdb 接受用户提交的 PR、RT、IN 序列或突变列表，返回对常用 PI、NRTI、NNRTI、INSTI 的推断耐药水平。页面写明用途是教育性的：提供注释，并把打分超链接到数据库证据。它不根据治疗史、病毒载量、CD4 或既往耐药结果给出用药方案。[Sequence Analysis 页](https://hivdb.stanford.edu/hivdb/by-sequences/)；[Release Notes](https://hivdb.stanford.edu/page/release-notes/)

同一套程序还有两个相邻入口：

- 突变列表：[by-patterns / by-mutations](https://hivdb.stanford.edu/hivdb/by-patterns/)
- NGS 读段：[by-reads](https://hivdb.stanford.edu/hivdb/by-reads/)，输入 CodFreq 或 FASTQ，属于 HIVdb-NGS beta

## 序列输入

[Sequence Analysis 页](https://hivdb.stanford.edu/hivdb/by-sequences/) 当前规则：

- 单条序列可以是纯核酸文本，也可以是 FASTA
- 多条序列必须用 FASTA
- 可粘贴，也可上传文本文件
- 上限为 1000 条序列，每条最多 3000 个核苷酸
- 支持 IUPAC 兼并碱基，例如示例序列中的 `R`、`Y`、`N`

[Release Notes](https://hivdb.stanford.edu/page/release-notes/) 另写：上传文件最多 10000 条非交错 FASTA。网页表单当前仍显示 1000 条上限。程序化接口 [Sierra Web Service 2](https://hivdb.stanford.edu/page/webservice/) 的说明是序列数量不受网页表单限制。

页面提供三组示例：

- Protease/RT sequences (N=10)
- Integrase sequences (N=31)
- Sequences contain insertion(s) / deletion(s) (N=12)

示例 PR/RT 序列大约覆盖完整蛋白酶 99 个密码子，以及 RT 前 240 个左右密码子。这与传统 Sanger 基因型耐药检测常用区间一致。

## 分析过程

提交的核酸序列会对齐到 HIV-1 亚型 B 共识氨基酸序列，突变定义为相对共识 B 的氨基酸差异。[Tang et al., Intervirology 2012](https://hivdb.stanford.edu/_wrapper/pages/pdf/Tang.intervirology.2012.pdf)

序列质控检查：

- 终止密码子或移码
- 高度兼并核苷酸
- APOBEC 介导的 G-to-A 高突变
- 在 HIVDB 中频率极低的罕见氨基酸

[Release Notes](https://hivdb.stanford.edu/page/release-notes/) 还列出未测序区间。若缺失位点落在耐药位点上，报告会单独注明，例如 RT 318 和 348。

亚型是按与参考序列的距离做的初步判断，不是最终分型结论。[Tang et al., 2012](https://hivdb.stanford.edu/_wrapper/pages/pdf/Tang.intervirology.2012.pdf)

## 突变分类

[Release Notes](https://hivdb.stanford.edu/page/release-notes/)：

- RT：NRTI 突变、NNRTI 突变、Other
- PR：Major、Accessory、Other
- IN：Major、Accessory、Other

Major 通常是非多态性、单独即可明显降低敏感性的突变。Accessory 多在与 Major 共存时起作用。Other 不计罚分。

## 打分与耐药等级

每种药物把序列中相关突变和突变组合的罚分相加，再映射到五级：[Release Notes](https://hivdb.stanford.edu/page/release-notes/)

| 总分 | 等级 |
| --- | --- |
| 0–9 | Susceptible |
| 10–14 | Potential low-level resistance |
| 15–29 | Low-level resistance |
| 30–59 | Intermediate resistance |
| ≥60 | High-level resistance |

同一位点若为混合物，按罚分最大的那个氨基酸计分。部分突变对某些药物是负分，例如 RT M184V 对 AZT 和 TDF 为 -10。

当前网页默认展示的药物包括：

- NRTI：ABC、AZT、FTC、ISL、3TC、TDF，以及可选的 D4T、DDI
- NNRTI：DOR、EFV、ETR、NVP、RPV，以及可选的 DPV
- INSTI：BIC、CAB、DTG、EVG、RAL
- PI：ATV/r、DRV/r、LPV/r，以及可选的 FPV/r、IDV/r、NFV、SQV/r、TPV/r

算法 10.2 包含 islatravir（ISL）的完整打分和注释。[Algorithm updates](https://hivdb.stanford.edu/page/algorithm-updates/)

## 输出

默认 HTML 报告按序列分页，主要内容见 [Release Notes](https://hivdb.stanford.edu/page/release-notes/)：

- Sequence summary：覆盖的 PR/RT/IN 密码子范围、最接近亚型
- Sequence quality assessment：突变条带图和质控警告
- Mutation classification
- Drug resistance interpretation
- Comments
- Mutation scoring table

还可选 Printable HTML，以及 CSV/JSON。机器可读结果包括 sequence summary、resistance summary、详细突变列表、未测序区间、氨基酸比对和 JSON 原始报告。

官网示例 `NC598-1997|AY030412` 的报告显示 PR 1–99、RT 1–240，亚型 B（2.26%），并给出 PI 与 RT 抑制剂的分级和罚分表。算法版本为 HIVDB 10.2（2026-04-26）。

## 程序化调用

[Sierra Web Service 2](https://hivdb.stanford.edu/page/webservice/) 使用 GraphQL，返回 JSON，目前无需注册。GraphQL 入口为 `https://hivdb.stanford.edu/graphql`。官方 Python 客户端是 [SierraPy](https://github.com/hivdb/sierra-client/tree/master/python)：

```bash
sierrapy fasta input.fasta -o output.json
```

服务端实现见 [hivdb/sierra](https://github.com/hivdb/sierra)，比对程序为 PostAlign。

提交到网页或 Sierra 的序列按官方说明不存入本地数据库。[Tang et al., 2012](https://hivdb.stanford.edu/_wrapper/pages/pdf/Tang.intervirology.2012.pdf)

## 和本仓库扩增子流程的关系

本仓库当前主交付物是每个样本的 CAP3 contig FASTA，即 `{样本名}.contigs.fasta`。组装前的中间文件是 `cap3_input.fasta`：默认只包含 cluster 计数达到 10 的代表序列。

- `by-sequences` 适合一条或少量共识序列。样本 contig 若覆盖 PR、RT 或 IN，可作为该入口的输入
- 去冗余后的独特合并序列一个样本可以有数千条，超过网页 1000 条上限
- NGS 低频突变走 [by-reads](https://hivdb.stanford.edu/hivdb/by-reads/)。该入口需要 CodFreq，或先把 FASTQ 转成 CodFreq；默认最小深度 ≥50，突变检测阈值 ≥10%
