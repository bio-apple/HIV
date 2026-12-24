# Windows 验证清单

当前开发机是 macOS。下列项目都还没有在真实 Windows 10/11 上跑通。有 Windows 机器后，按项勾选并记下日期、系统版本和结果。

启动时程序核对：FLASH 1.2.11、fastp 1.3.3、cutadapt 5.2、cd-hit-est 4.8.1、CAP3 2015-02-11。版本读不到或对不上时，程序停止。

## 验证样本

准备至少 10 对可合并的相同双端 reads，文件名使用 `样本名_R1` / `样本名_R2`。保持默认 cluster 最小计数 10。样本文件不放进本仓库。

通过时，输出目录中应有该样本的 `{样本名}.contigs.fasta`、`parameters.txt` 和 `batch_summary.csv`。

## 便携版

- [ ] 未验证
- 生成并解压 `dist/HIVAmpliconAssemble-portable.zip`，直接运行 `HIVAmpliconAssemble.exe`。
- 用验证样本跑完一个批次。

## 安装版加 WSL

- [ ] 未验证
- 运行 `packaging/windows/install.ps1`。
- 确认 CAP3 和 fastp 部署到 `/opt/hiv-amplicon/`，界面显示运行模式为 WSL。
- 用验证样本跑完一个批次。
- 再次安装后，确认已改过的 `primers.ini` 保留。

## 无 WSL 时的回退

- [ ] 未验证
- 在没有可用 WSL 的 Windows 上运行。
- 确认 CAP3 为 Cygwin，fastp 为 Windows `fastp.exe`。
- 用验证样本跑完一个批次。

## 中文路径和超长路径

- [ ] 未验证
- 使用中文 Windows 用户名。
- 输入和输出路径包含中文，并且完整路径超过 180 个字符。
- 用验证样本跑完一个批次。

## 图形界面

- [ ] 未验证
- 启动后进入项目概览。左侧可切换八个分页，关于在系统设置下面。项目概览显示批次、样本、成功、失败，以及所选批次的样本情况。
- 数据导入和输出目录的「浏览」选择框排在主窗口前面。选一组 FASTQ 后再次选择会追加，并进入样本管理。
- 配对表可删除样本，只从本次输入去掉这些样本。
- 系统设置中引物分成 CAP 和 NCAP。分析参数启动后锁定，点「修改」后才能改。用两类引物跑一个样本，确认写出 `{样本名}.contigs.fasta` 和 `{样本名}.ncap.fasta`。
- 填写输出目录和批次名后，结果写在 `输出目录/批次名/`。
- 关闭后重新打开，上次的输入、输出目录、批次名和分析参数恢复，分析参数保持锁定。

## 文件 SHA-256

放入官方 Windows 文件后填写：

| 文件 | SHA-256 |
| --- | --- |
| `tools/flash.exe` |  |
| `tools/cygwin/bin/cap3.exe` |  |
| `tools/cygwin/bin/cygwin1.dll` |  |
| `tools/linux/cap3` |  |
| `tools/linux/fastp` |  |
| `tools/fastp/fastp.exe` |  |
| `tools/cutadapt.exe` |  |
| `tools/cd-hit-est.exe` |  |
