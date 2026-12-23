# HIVAmpliconAssemble

面向 64 位 Windows 10/11 的 HIV 扩增子分析程序。输入一个文件夹中的 Illumina 双端 FASTQ，按质控、引物切除、双端合并、去冗余、组装处理，输出每个样本的 contig FASTA。

## 分析流程

分析主步骤是：质控（fastp）→ 引物切除（cutadapt）→ 双端合并（FLASH）→ 去冗余（cd-hit-est）→ 组装（CAP3）。

1. 扫描输入文件夹这一层，按 Illumina、MGI 和常见 R1/R2 文件名配对。同一文库的多条泳道和分块归入同一样本，不同基因区域保持分开。
2. 核对 R1/R2 条数、读段标识和标题中的读段方向。
3. 质控：用 fastp 做两轮处理。第一轮做接头切除、质量过滤、重叠区碱基校正和去重复：`--cut_front --cut_front_window_size 4 --cut_front_mean_quality 20 --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 --correction --n_base_limit 5 --qualified_quality_phred 20 --unqualified_percent_limit 10 --detect_adapter_for_pe --dedup`。第二轮再按单碱基窗口修剪两端：`--cut_front --cut_front_window_size 1 --cut_front_mean_quality 20 --cut_tail --cut_tail_window_size 1 --cut_tail_mean_quality 20`。
4. 引物切除：再次核对清洁双端读段。引物写在程序目录的 `primers.ini` 中，可填写一对或多对；也可在图形界面填写一对，或在命令行用 `--forward-primer` 与 `--reverse-primer` 提供一对。每一对都必须同时有正向引物和反向引物。引物可以包含 IUPAC 兼并碱基，例如 `Y`、`R`、`K`；匹配时按兼并含义处理，`Y` 可匹配 `C` 或 `T`。若提供了引物，则对每一对分别用 cutadapt 切除：`-a ^正向引物...反向引物的反向互补 -A ^反向引物...正向引物的反向互补 -e 0.1 -m 75 --discard-untrimmed`。R1 的 5' 端匹配该对正向引物，R2 的 5' 端匹配该对反向引物；若读段 3' 端出现对侧引物的反向互补，也一并切除。一条读段对只要匹配其中一对引物即保留；若匹配多对，按配置文件中靠前的一对切除。对所有引物对都匹配不上，或切除后任一条短于 75 bp，则丢掉这一对。未提供引物时跳过这一步。
5. 双端合并：用 FLASH 合并去引物后的双端读段；未去引物时合并清洁双端读段。只有合并成功的读段进入后续步骤。
6. 去冗余：只保留合并读段，转为大写 FASTA，去掉短于 500 bp 的序列，再用 cd-hit-est 去冗余。全长完全相同的序列会合并；较短序列若整段碱基与较长序列中某一连续片段完全相同，也并入较长序列。反向互补序列，以及反向互补后整段落在较长序列中的较短序列，合并到同一个 cluster。
7. 组装：把 cd-hit-est 输出的 FASTA 交给 CAP3 做 de novo 组装。主交付物为 `{样本名}.contigs.fasta`。每个样本目录还会保留清洁读段、`flash.extendedFrags.fastq`、`cd-hit-est.fasta`、`{样本名}.fastp.html`、`{样本名}.fastp.json`、`{样本名}.fastp2.html`、`{样本名}.fastp2.json` 和各步骤日志。去引物后还会保留 `{样本名}.primer_R1.fastq.gz`、`{样本名}.primer_R2.fastq.gz`、`{样本名}.cutadapt.json`、`cutadapt.log` 和 `primer.log`。

FLASH 默认最小重叠为 10，最大错配比例为 0。CAP3 默认重叠长度下限为 40，重叠一致性为 100。去冗余后序列上限默认为 20000。这些值可在命令行和图形界面的高级设置中修改。超过上限的样本会在去冗余后停止，不会截断或抽样。

## 开发环境运行

```bash
python3 -m hiv_assemble --gui
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out --flash-min-overlap 10 --flash-max-mismatch 0 --cap3-overlap 40 --cap3-identity 100 --max-unique 20000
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

本机需要能找到 `flash`、`fastp`、`cutadapt`、`cd-hit-est` 和 `cap3`，或把它们放到 `tools/`。启动时会检查这些程序是否存在、是否有运行权限，并读取它们的版本和架构。外部程序单次运行超过 4 小时会终止。每个工具日志会保存完整命令行，标准错误另存为同名 `.stderr.log`。WSL 和 Cygwin 只接收各自的 Linux 路径，不把 Windows 路径和 Linux 路径混用。批次日志写在输出目录的 `batch.log`，同时输出到标准错误。

## Windows 使用方式

有两种用法，结果相同。

### 便携版

1. 按 `tools/README.md` 放入官方工具后，在 Windows 上运行 `packaging/windows/build.ps1`。
2. 运行 `packaging/windows/make_portable.ps1`，得到 `dist/HIVAmpliconAssemble-portable.zip`。
3. 解压后直接运行 `HIVAmpliconAssemble.exe`，不必安装。程序会在同目录的 `tools` 中查找 FLASH、CAP3、fastp、cutadapt 和 cd-hit-est。引物序列写在同目录的 `primers.ini` 中。

### 安装版

1. 同样先完成打包。
2. 运行 `packaging/windows/install.ps1`。安装程序会检测已有 WSL，必要时提示一步启用 Ubuntu 24.04，并把 Linux 版 CAP3 和 fastp 部署到 `/opt/hiv-amplicon/`。
3. 如果暂时不能使用 WSL，程序会改用 Cygwin 版 CAP3 和随包的 Windows `fastp.exe`。FLASH、cutadapt 和 cd-hit-est 从程序目录的 `tools` 中查找。

CAP3 仅限非营利使用。详见程序“关于”窗口。

## 本机未能实际运行的 Windows 场景

开发机是 macOS，下面这些情况只做了逻辑测试或文档说明，没有在真实 Windows 上执行：

- 启动真正的 `HIVAmpliconAssemble.exe`
- 检测和启用 WSL，以及在 Ubuntu 中运行 Linux 版 CAP3 / fastp
- 用 Cygwin 运行 32 位 `cap3.exe`
- 运行 Windows `fastp.exe` 及其 DLL
- 运行官方 Linux fastp 1.3.3 二进制（当前机器是 ARM，无法执行该 x86-64 程序）

运行时选择逻辑用替身做了单元测试：没有 WSL 时回退到 Cygwin 或 Windows fastp；工具缺失时给出明确错误。中文路径和超长路径使用 ASCII 临时目录，并已在本机流水线测试中覆盖。
