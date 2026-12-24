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
- 启动后进入项目概览，左侧可切换八个分页：项目概览、数据导入、样本管理、运行分析、结果查看、分析日志、系统设置、关于。关于在系统设置下面。项目概览显示当前输入、输出目录、批次名和配对摘要，并用批次、样本、成功、失败汇总当前输出目录中的历史分析记录。所选批次下显示样本名、中文状态和说明。点选另一条历史记录后，样本表跟着切换。关于页显示程序用途、工具出处和许可。
- 在数据导入页用「浏览」选择一组 FASTQ 后再次选择，确认新文件追加到已选列表，并进入样本管理。
- 在配对表选中样本后点「删除样本」，确认只从本次输入去掉这些样本。
- 在系统设置中确认引物分成 CAP 和 NCAP 两组。启动后分析参数锁定变灰，输出目录和批次名可以改。点「修改」后可改参数和引物，保存后重新锁定。修改中点开始分析应被拦住。用同时含两类引物的 `primers.ini` 跑一个样本，确认 CAP 写出 `{样本名}.contigs.fasta`，NCAP 写出 `{样本名}.ncap.fasta`，且 NCAP 不做 CAP3。
- 在系统设置中选择输出目录并填写批次名，开始分析后确认结果写在 `输出目录/批次名/`。
- 关闭界面后重新打开，确认上次的输入、输出目录、批次名和分析参数恢复，且分析参数保持锁定；若当前批次已有结果，结果查看和分析日志显示上次文件。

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
