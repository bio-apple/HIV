# HIVAmpliconAssemble

面向 64 位 Windows 10/11 的 HIV 扩增子分析程序。输入一个文件夹中的 Illumina 双端 FASTQ，或直接选择多个 FASTQ 文件，输出每个样本的 contig FASTA。

## 工具版本

- FLASH 1.2.11
- fastp 1.3.3
- cutadapt 5.2
- cd-hit-est 4.8.1
- CAP3 2015-02-11

CAP3 仅限非营利使用。出处见 `tools/README.md` 和图形界面的关于页。

## 分析流程

1. 扫描输入文件夹这一层，或只处理选中的 FASTQ 文件，按文件名配对 R1/R2。同一文库的多条泳道和分块归入同一样本。选中的文件可以来自不同文件夹；未选中的同目录文件不进入分析。
2. 核对 FASTQ 完整性、gzip、扩展名、reads 数量、reads 标识和方向。多泳道或分块先逐对核对，再核对拼接后的总数。
3. 用 fastp 做两轮质控。
4. 若提供了完整引物对，用 cutadapt 切除引物。引物必须分成 CAP 和 NCAP。匹配不上，或切除后任一条短于 75 bp 的 read pairs 会丢掉。匹配到的 read pairs 按靠前的一对归入 CAP 或 NCAP。未提供完整引物对时跳过。
5. 用 FLASH 合并双端 reads。有引物分类时，CAP 和 NCAP 分开合并。
6. 去掉短于 500 bp 的合并 reads，再用 cd-hit-est 去冗余。完全相同、整段包含、以及反向互补的序列归入同一 cluster。
7. 只保留 cluster 计数达到阈值的代表序列。
8. CAP 一类用 CAP3 组装，主交付物是 `{样本名}.contigs.fasta`。NCAP 一类不做 CAP3，主交付物是 `{样本名}.ncap.fasta`。没有引物分类时，全部 reads 做 CAP3 组装。

失败样本会记入汇总，其余样本继续。

## 默认参数

- FLASH：`-m 10 -x 0`
- CAP3：`-o 40 -p 90`
- 合并后最短长度：500 bp
- cluster 最小计数：10
- 组装前序列上限：20000

这些值可在命令行和图形界面中修改。cluster 最小计数设为 1 时，全部代表序列进入 CAP3。超过组装前序列上限时，该样本在筛选后停止。

## 输出文件

批次文件：

- `sample_manifest.csv`、`sample_manifest.json`：样本配对清单
- `batch.log`：运行日志
- `batch_summary.txt`：成功、失败、跳过，以及无法配对文件
- `batch_summary.csv`：批次质控汇总，可用 Excel 打开

每个样本目录中：

- `{样本名}.contigs.fasta`：CAP 一类的主交付物。没有引物分类时，这也是该样本的主交付物
- `{样本名}.ncap.fasta`：NCAP 一类经 count 筛选后的代表序列
- `sample_summary.csv`：该样本的质控汇总，可用 Excel 打开
- `versions.txt`：实际使用的工具版本
- `parameters.txt`：本轮实际使用的分析参数
- 其余为清洁 reads、质控报告、合并结果、去冗余结果和日志

质控汇总表头使用英文：`sample`、`raw_read_pairs`、`clean_reads`、`primer_kept_pairs`、`cap_primer_kept_pairs`、`ncap_primer_kept_pairs`、`merged_reads`、`cap_merged_reads`、`ncap_merged_reads`、`unique_sequences`、`cap_unique_sequences`、`ncap_unique_sequences`、`filtered_sequences`、`cap_filtered_sequences`、`ncap_filtered_sequences`、`contigs`、`status`、`note`。`raw_read_pairs` 是第一轮 fastp 过滤前的 read pairs 数；`clean_reads` 是第二轮 fastp 之后的总 reads 条数。有引物分类时，去引物之后的计数写入 `cap_primer_kept_pairs`、`ncap_primer_kept_pairs`、`cap_merged_reads`、`ncap_merged_reads`、`cap_unique_sequences`、`ncap_unique_sequences`、`cap_filtered_sequences`、`ncap_filtered_sequences`，`primer_kept_pairs`、`merged_reads`、`unique_sequences`、`filtered_sequences` 留空；`contigs` 只记 CAP。没有引物分类时，计数写入 `primer_kept_pairs`、`merged_reads`、`unique_sequences`、`filtered_sequences`，分列留空。已完成的步骤写实际数字，包括 0；未做到的步骤留空。文件中的计数是纯数字，并用逗号分列、带 BOM 的 UTF-8 写出，便于 Excel 直接打开。图形界面的批次质控汇总表把计数列显示为带逗号的三位分隔。

图形界面把每次结果写到 `输出目录/批次名/`。命令行 `--output` 直接写入所给路径。分析结束后可以修改参数，再对同一写入位置重新分析。若已有样本结果，界面会询问是否覆盖。要保留上一轮结果时，图形界面改用另一个批次名，命令行改用另一个 `--output`。

## 图形界面

窗口左侧是导航：项目概览、数据导入、样本管理、运行分析、结果查看、分析日志、系统设置、关于。启动后进入项目概览。顶部显示程序名、版本和状态。状态为就绪、运行中、完成或失败。项目概览显示当前输入、输出目录、批次名和配对摘要，并用批次、样本、成功、失败四项汇总当前输出目录中的历史分析记录。其下是历史分析记录，以及所选批次的样本名、状态和说明。点选一条记录后可查看该次结果；输出目录根下的旧结果单独列为「旧结果」。关于页显示程序用途、工具出处和许可。

数据导入页可拖入一个输入文件夹或一组 FASTQ 文件，也可点白框中的「浏览」做同样的选择。点「浏览」后，选择框排在主窗口前面，选完或取消前不能操作主窗口。当前已选 FASTQ 时，再次选择或拖入 FASTQ 会追加。选入成功后进入样本管理。样本管理显示配对表，状态为通过、警告或错误，并列出无法配对文件和无法确定方向的文件。可手动配对；选中文件时可删除样本，只从本次输入去掉这些样本，磁盘上的 FASTQ 和已有结果目录不动。文件夹模式不能按样本删除。

运行分析页可开始、取消，并打开输出目录。运行中显示当前样本步骤、批次进度、批次耗时和本样本耗时。没有完整引物对时，去引物标为跳过。有引物分类时，去引物之后按 CAP、NCAP 分别显示后续步骤；某一类没有 reads 时，这一类的步骤标为跳过。运行中可切换页面查看，不能改输入、样本和系统设置。分析结束、取消结束或整批失败后进入结果查看。结果查看显示批次清单和批次质控汇总。分析日志显示当前批次的 `batch.log`。已填写批次名时，只读取该批次名文件夹中的结果；批次名为空时，读取输出目录根下的旧结果。

系统设置顶部可选择输出目录并填写批次名。点输出目录旁的「浏览」后，选择框排在主窗口前面，选完或取消前不能操作主窗口。结果写入输出目录下的批次名文件夹。批次名为空时，开始分析按当前时间生成批次名。分析参数包括 FLASH、CAP3、cluster 最小计数、组装前序列上限和引物。启动后分析参数锁定并变灰，点「修改」后才能改。修改时可保存、取消或恢复默认。保存后写入本机设置和 `primers.ini`，并重新锁定。取消会恢复上次保存的值。恢复默认只改界面上的分析参数和引物，仍需保存才写入，且不改输出目录和批次名。分析参数处于修改状态时不能开始分析。改过但未保存就切换页面或关闭窗口时，会询问保存、放弃或留下。关闭窗口时，界面保存当前输入、输出目录和批次名；下次打开会恢复这些内容和已保存的分析参数。若上次选中的 FASTQ 已不存在，输入会清空并提示重新选择。运行中关闭窗口时，先取消当前批次，停下后再保存并退出。

## 开发环境运行

需要 Python 3.10 或更高版本。分析只依赖标准库。界面拖放需要 `tkinterdnd2`，Windows 打包需要 `pyinstaller`：

```bash
python3 -m pip install -e ".[gui]"
python3 -m pip install -e ".[build]"
```

```bash
python3 -m hiv_assemble --gui
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out --overwrite
```

命令行 `--input` 只接受文件夹。输出目录中已有同名样本结果时，加上 `--overwrite` 才会覆盖并重新分析。可用 `--manual-pair 样本名,R1路径,R2路径` 手动配对，该参数可重复。命令行只从 `primers.ini` 读取引物，可用 `--primers-config` 指定另一份同样格式的文件。

引物写在程序目录的 `primers.ini` 中，必须分成 `[CAP]` 和 `[NCAP]`。某一类可以没有引物对。图形界面按这两组查看引物对；修改、增加和删除要先点「修改」。每一对都必须同时有正向引物和反向引物。引物可以包含 IUPAC 兼并碱基。点「保存」后，界面会把合格的引物对写回 `primers.ini`。

```
[CAP]
forward_primer_1 = ACGTACGTAC
reverse_primer_1 = TGCATGCATG
forward_primer_2 = GGAAGCTTCC
reverse_primer_2 = CCTTAATTGG
[NCAP]
forward_primer_3 = ACGTACGTAY
reverse_primer_3 = TGCATGCAKR
```

本机需要能找到 `flash`、`fastp`、`cutadapt`、`cd-hit-est` 和 `cap3`，或把它们放到 `tools/`。启动时会核对版本；读不到或与锁定版本不符时，程序停止。

## Windows 使用方式

便携版：按 `tools/README.md` 放入官方工具，运行 `packaging/windows/build.ps1` 和 `packaging/windows/make_portable.ps1`，解压 `dist/HIVAmpliconAssemble-portable.zip` 后直接运行 `HIVAmpliconAssemble.exe`。

安装版：打包后运行 `packaging/windows/install.ps1`。安装程序会检测 WSL，必要时提示启用 Ubuntu，并把 Linux 版 CAP3 和 fastp 放到 `/opt/hiv-amplicon/`。再次安装会覆盖程序和 `tools`，并保留已有的 `primers.ini`。卸载运行安装目录中的 `uninstall.ps1`，只删除安装目录。

WSL 可用时，CAP3 和 fastp 使用 Ubuntu 中的 Linux 程序；否则 CAP3 使用 Cygwin 版，fastp 使用 Windows `fastp.exe`。

当前开发机是 macOS。Windows 验证步骤见 `docs/windows-validation.md`。
