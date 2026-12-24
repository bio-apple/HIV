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

1. 扫描输入文件夹这一层，或只处理选中的 FASTQ 文件，按文件名配对 R1/R2。同一文库的多条泳道和分块归入同一样本。
2. 核对 FASTQ 完整性、gzip、扩展名、reads 数量、reads 标识和方向。
3. 用 fastp 做两轮质控。
4. 若提供了完整引物对，用 cutadapt 切除引物。引物分成 CAP 和 NCAP。匹配不上，或切除后任一条短于 75 bp 的 read pairs 会丢掉。未提供完整引物对时跳过。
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

批次文件：`sample_manifest.csv`、`sample_manifest.json`、`batch.log`、`batch_summary.txt`、`batch_summary.csv`。

每个样本目录中：

- `{样本名}.contigs.fasta`：CAP 一类的主交付物。没有引物分类时，这也是该样本的主交付物
- `{样本名}.ncap.fasta`：NCAP 一类经 count 筛选后的代表序列
- `sample_summary.csv`：该样本的质控汇总
- `versions.txt`、`parameters.txt`：实际工具版本和本轮参数
- 其余为清洁 reads、质控报告、合并结果、去冗余结果和日志

质控汇总表头为英文。有引物分类时，去引物之后的计数写入 CAP/NCAP 分列；没有引物分类时写入原来的单列。`contigs` 只记 CAP。已完成的步骤写实际数字，未做到的步骤留空。CSV 为带 BOM 的 UTF-8，便于 Excel 打开。

图形界面把每次结果写到 `输出目录/批次名/`。命令行 `--output` 直接写入所给路径。要保留上一轮结果时，换一个批次名或 `--output`。

## 图形界面

左侧导航：项目概览、数据导入、样本管理、运行分析、结果查看、分析日志、系统设置、关于。启动后进入项目概览。

数据导入可拖入或浏览一个输入文件夹，或一组 FASTQ 文件。已选 FASTQ 时再次选择会追加。样本管理显示配对结果，可手动配对或删除样本。运行分析可开始、取消。结果查看显示批次清单和质控汇总。

系统设置可改输出目录、批次名和分析参数。分析参数启动后锁定，点「修改」后才能改，保存后重新锁定。引物分成 CAP 和 NCAP 两组。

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

命令行 `--input` 只接受文件夹。已有同名样本结果时，加上 `--overwrite` 才会覆盖。可用 `--manual-pair 样本名,R1路径,R2路径` 手动配对。引物从 `primers.ini` 读取，可用 `--primers-config` 指定另一份同样格式的文件。

`primers.ini` 必须分成 `[CAP]` 和 `[NCAP]`。某一类可以没有引物对。每一对都必须同时有正向引物和反向引物。引物可以包含 IUPAC 兼并碱基。

```
[CAP]
forward_primer_1 = ACGTACGTAC
reverse_primer_1 = TGCATGCATG
[NCAP]
forward_primer_2 = ACGTACGTAY
reverse_primer_2 = TGCATGCAKR
```

本机需要能找到 `flash`、`fastp`、`cutadapt`、`cd-hit-est` 和 `cap3`，或把它们放到 `tools/`。启动时会核对版本；读不到或与锁定版本不符时，程序停止。

## Windows 使用方式

便携版：按 `tools/README.md` 放入官方工具，运行 `packaging/windows/build.ps1` 和 `packaging/windows/make_portable.ps1`，解压后运行 `HIVAmpliconAssemble.exe`。

安装版：打包后运行 `packaging/windows/install.ps1`。WSL 可用时，CAP3 和 fastp 使用 Ubuntu 中的 Linux 程序；否则 CAP3 使用 Cygwin 版，fastp 使用 Windows `fastp.exe`。

当前开发机是 macOS。Windows 验证步骤见 `docs/windows-validation.md`。
