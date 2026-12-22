# HIVAmpliconAssemble

面向 64 位 Windows 10/11 的 HIV 扩增子分析程序。输入一个文件夹中的 Illumina 双端 FASTQ，先用 FLASH 合并，再去冗余，最后用 CAP3 组装，输出每个样本的 contig FASTA。

## 分析流程

1. 扫描输入文件夹这一层，按 `_1/_2` 或 `_R1/_R2` 配对。
2. 核对 R1/R2 条数和读段名。
3. FLASH 1.2.11 使用默认参数合并。
4. 只保留合并读段，转为大写 FASTA，按完全相同或反向互补去冗余。
5. 标签写成 `>seqN_counts_length`，每种序列只送 1 条给 CAP3。
6. 主交付物为 `{样本名}.contigs.fasta`。

## 开发环境运行

```bash
python3 -m hiv_assemble --gui
python3 -m hiv_assemble --input /path/to/fastq --output /path/to/out
```

本机需要能找到 `flash` 和 `cap3`，或把它们放到 `tools/`。

## Windows 打包

1. 按 `tools/README.md` 放入官方 FLASH 与 CAP3。
2. 在 Windows 上运行 `packaging/windows/build.ps1`。
3. 运行 `packaging/windows/install.ps1` 安装程序、Cygwin 运行库，并在可用时部署 WSL 中的 Linux 版 CAP3。

CAP3 仅限非营利使用。详见程序“关于”窗口。
