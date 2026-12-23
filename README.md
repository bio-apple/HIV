# HIVAmpliconAssemble

面向 64 位 Windows 10/11 的 HIV 扩增子分析程序。输入一个文件夹中的 Illumina 双端 FASTQ，按质控、引物切除、双端合并、去冗余、组装处理，输出每个样本的 contig FASTA。

## 工具版本与许可

本程序使用下列工具版本：

- FLASH 1.2.11
- fastp 1.3.3
- cutadapt 5.2
- cd-hit-est 4.8.1
- CAP3 2015-02-11

CAP3 仅限非营利使用。详细出处见 `tools/README.md` 和程序“关于”窗口。

## 分析流程

分析主步骤是：质控（fastp）→ 引物切除（cutadapt）→ 双端合并（FLASH）→ 去冗余（cd-hit-est）→ count 筛选 → 组装（CAP3）。

1. 扫描输入文件夹这一层，按 Illumina、MGI 和常见 R1/R2 文件名配对。同一文库的多条泳道和分块归入同一样本，不同基因区域保持分开。
2. 核对进入分析的 R1/R2：检查 FASTQ 是否完整、gzip 是否能完整解压、扩展名是否与内容一致，以及两侧读段数量是否一致。同时核对读段标识和标题中的读段方向。同一文库的多条泳道和分块先逐对核对，再核对拼接后的总数。质控后和去引物后的清洁双端读段也做同样检查。
3. 质控：用 fastp 做两轮处理。第一轮做接头切除、质量过滤、重叠区碱基校正和去重复：`--cut_front --cut_front_window_size 4 --cut_front_mean_quality 20 --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 --correction --n_base_limit 5 --qualified_quality_phred 20 --unqualified_percent_limit 10 --detect_adapter_for_pe --dedup`。第二轮再按单碱基窗口修剪两端：`--cut_front --cut_front_window_size 1 --cut_front_mean_quality 20 --cut_tail --cut_tail_window_size 1 --cut_tail_mean_quality 20`。
4. 引物切除：再次核对清洁双端读段。引物写在程序目录的 `primers.ini` 中，可填写一对或多对；也可在图形界面填写一对，或在命令行用 `--forward-primer` 与 `--reverse-primer` 提供一对。每一对都必须同时有正向引物和反向引物。引物可以包含 IUPAC 兼并碱基，例如 `Y`、`R`、`K`；匹配时按兼并含义处理，`Y` 可匹配 `C` 或 `T`。若提供了引物，则对每一对分别用 cutadapt 切除：`-a ^正向引物...反向引物的反向互补 -A ^反向引物...正向引物的反向互补 -e 0.1 -m 75 --discard-untrimmed`。R1 的 5' 端匹配该对正向引物，R2 的 5' 端匹配该对反向引物；若读段 3' 端出现对侧引物的反向互补，也一并切除。一条读段对只要匹配其中一对引物即保留；若匹配多对，按配置文件中靠前的一对切除。对所有引物对都匹配不上，或切除后任一条短于 75 bp，则丢掉这一对。未提供引物时跳过这一步。
5. 双端合并：用 FLASH 合并去引物后的双端读段；未去引物时合并清洁双端读段。只有合并成功的读段进入后续步骤。
6. 去冗余：只保留合并读段，转为大写 FASTA，去掉短于 500 bp 的序列，再用 cd-hit-est 去冗余。全长完全相同的序列会合并；较短序列若整段碱基与较长序列中某一连续片段完全相同，也并入较长序列。反向互补序列，以及反向互补后整段落在较长序列中的较短序列，合并到同一个 cluster。cluster 计数是该 cluster 的成员条数。
7. 筛选：按 `.clstr` 写出 `cap3_input.fasta`，只保留 cluster 计数达到阈值的代表序列。代表序列标题写成 `>merged124_count186_len641`。原始 `cd-hit-est.fasta` 和 `.clstr` 保持不变。没有任何代表序列达到阈值时，该样本失败。
8. 组装：把 `cap3_input.fasta` 交给 CAP3 做 de novo 组装。主交付物为 `{样本名}.contigs.fasta`，标题写成 `>Contig1_count499_len1256`，其中 count 为组成该 contig 的各代表序列 count 之和。CAP3 没有产出 contig，或无法汇总来源 count 时，该样本失败。

## 默认参数与可调参数

默认参数如下：

- FLASH：`-m 10 -x 0`
- CAP3：`-o 40 -p 100`
- 合并后最短长度：500 bp
- cluster 最小计数 `--min-cluster-count`：10
- 组装前序列上限 `max_unique`：20000

这些值可在命令行和图形界面中修改。cluster 最小计数必须大于等于 1；设为 1 时全部代表序列进入 CAP3。超过组装前序列上限的样本会在筛选后停止，不会截断或抽样。

## 输出文件说明

输出目录中的批次文件：

- `sample_manifest.csv`、`sample_manifest.json`：输入文件夹的样本配对清单。
- `batch.log`：批次运行日志。
- `batch_summary.txt`：成功、失败、跳过样本，以及无法配对文件和配对冲突的汇总。
- `batch_summary.tsv`：批次质控汇总。列出每个样本的原始读段对、清洁读段、去引物保留读段对、合并读段、去冗余序列、筛选后序列、contig 数、状态和说明。跳过和未运行的样本也在这张表里。配对冲突和无法配对文件仍只写在 `batch_summary.txt`。
- `{样本名}/`：该样本的结果目录。

每个样本目录中的关键文件：

- `versions.txt`：本样本实际使用的工具版本和运行方式。
- `sample_summary.tsv`：该样本的质控汇总。成功或失败后立刻写出。原始读段对是第一轮 fastp 过滤前总读段数除以 2。清洁读段是第二轮 fastp 之后的总读段条数。未提供引物时，去引物保留读段对留空。合并读段是 FLASH 成功合并的条数，统计 500 bp 过滤之前。已经做完的步骤写实际数字，包括 0；还没做到的步骤留空。
- `{样本名}.lanes_R1.fastq.gz`、`{样本名}.lanes_R2.fastq.gz`：同一文库多条泳道或分块合并后的输入读段。单对输入时不生成这两份文件。
- `{样本名}.clean_R1.fastq.gz`、`{样本名}.clean_R2.fastq.gz`：两轮 fastp 之后的清洁双端读段。
- `{样本名}.fastp.html`、`{样本名}.fastp.json`：第一轮 fastp 质量报告。
- `{样本名}.fastp2.html`、`{样本名}.fastp2.json`：第二轮 fastp 质量报告。
- `{样本名}.primer_R1.fastq.gz`、`{样本名}.primer_R2.fastq.gz`、`{样本名}.cutadapt.json`、`primer.log`：去引物后的读段、计数报告和引物记录。未提供引物时不生成这些文件。
- `flash.extendedFrags.fastq`：FLASH 合并成功的读段。
- `merged.fasta`：合并读段去掉质量值后的 FASTA。
- `merged.long.fasta`：去掉短于 500 bp 的序列后，交给 cd-hit-est 的 FASTA。
- `cd-hit-est.fasta`：去冗余后的代表序列。
- `cd-hit-est.fasta.clstr`：cd-hit-est 聚类结果。
- `cap3_input.fasta`：按 cluster 计数筛选后、交给 CAP3 的代表序列。
- `{样本名}.contigs.fasta`：CAP3 组装后的 contig FASTA，是该样本的主交付物。标题含汇总后的来源 count 和长度。

工具生成的其余 `flash.*` 和 `cap3_input.fasta.cap.*` 会保留在样本目录。各步骤日志保存为 `.log`，标准错误另存为同名 `.stderr.log`。

## 开发环境运行

需要 Python 3.10 或更高版本。运行分析只依赖 Python 标准库。界面拖放需要可选依赖 `tkinterdnd2`，Windows 打包还需要 `pyinstaller`：

```bash
python3 -m pip install -e ".[gui]"
python3 -m pip install -e ".[build]"
```

```bash
python3 -m hiv_assemble --gui
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out --flash-min-overlap 10 --flash-max-mismatch 0 --cap3-overlap 40 --cap3-identity 100 --min-cluster-count 10 --max-unique 20000
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out --forward-primer ACGTACGTAC --reverse-primer TGCATGCATG
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out --primers-config /path/to/primers.ini
```

`primers.ini` 示例：

```
forward_primer = ACGTACGTAC
reverse_primer = TGCATGCATG
forward_primer_2 = GGAAGCTTCC
reverse_primer_2 = CCTTAATTGG
```

本机需要能找到 `flash`、`fastp`、`cutadapt`、`cd-hit-est` 和 `cap3`，或把它们放到 `tools/`。启动时会检查这些程序是否存在、是否有运行权限，并核对其版本和架构。版本读不到或与锁定版本不符时，程序停止。外部程序单次运行超过 4 小时会终止。每个工具日志会保存完整命令行，标准错误另存为同名 `.stderr.log`。WSL 和 Cygwin 只接收各自的 Linux 路径，不把 Windows 路径和 Linux 路径混用。批次日志写在输出目录的 `batch.log`，同时输出到标准错误。

## Windows 使用方式

图形界面启动后会显示检测到的工具版本和运行模式。输入文件夹可以拖到输入栏，一次只接受一个文件夹。高级设置按 FLASH、CAP3、筛选与上限、引物分组。运行中状态栏显示当前样本、步骤、批次已用时间和本样本已用时间。结束后可在窗口中查看批次清单和批次质控汇总表，并用“打开输出目录”查看结果。

有两种用法，结果相同。

### 便携版

1. 按 `tools/README.md` 放入官方工具后，在 Windows 上运行 `packaging/windows/build.ps1`。
2. 运行 `packaging/windows/make_portable.ps1`，得到 `dist/HIVAmpliconAssemble-portable.zip`。
3. 解压后直接运行 `HIVAmpliconAssemble.exe`，不必安装。程序会在同目录的 `tools` 中查找 FLASH、CAP3、fastp、cutadapt 和 cd-hit-est。引物序列写在同目录的 `primers.ini` 中。

### 安装版

1. 同样先完成打包。
2. 运行 `packaging/windows/install.ps1`。安装程序会检测已有 WSL，必要时提示一步启用 Ubuntu 24.04，并把 Linux 版 CAP3 和 fastp 部署到 `/opt/hiv-amplicon/`。再次安装会覆盖程序和 `tools`，并保留已有的 `primers.ini`。
3. 如果暂时不能使用 WSL，程序会改用 Cygwin 版 CAP3 和随包的 Windows `fastp.exe`。FLASH、cutadapt 和 cd-hit-est 从程序目录的 `tools` 中查找。
4. 卸载时运行安装目录中的 `uninstall.ps1`。它只删除安装目录，保留 WSL、Ubuntu 和 `/opt/hiv-amplicon`。

CAP3 仅限非营利使用。详见程序“关于”窗口。

## Windows 运行说明

程序面向 64 位 Windows 10/11。WSL 可用时，CAP3 和 fastp 使用 Ubuntu 中的 Linux 程序；WSL 不可用时，CAP3 使用 Cygwin 版，fastp 使用 Windows `fastp.exe`。

当前开发机是 macOS。Windows 安装包、WSL 部署、Cygwin 版 CAP3 和 Windows `fastp.exe` 需要在 Windows 上验证。验证步骤和未完成项见 `docs/windows-validation.md`。运行时选择逻辑有单元测试：没有 WSL 时回退到 Cygwin 或 Windows fastp；工具缺失或版本不符时给出明确错误。中文路径和超长路径使用 ASCII 临时目录。
