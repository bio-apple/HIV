# Windows 验证清单

当前开发机是 macOS。下列项目都还没有在真实 Windows 10/11 上跑通。有 Windows 机器后，按项勾选并记下日期、系统版本和结果。

启动时程序会核对工具版本：FLASH 1.2.11、fastp 1.3.3、cutadapt 5.2、cd-hit-est 4.8.1。CAP3 程序自身打印 `02/10/15`，文档和界面仍记为 2015-02-11。版本读不到或对不上时，程序停止。

官方 Windows 文件放入 `tools/` 后，把各文件的 SHA-256 记在本文末尾。当前还没有这些 Windows 二进制，因此还没有 hash。

## 验证样本

准备至少 10 对可合并的相同双端读段，文件名使用常见的 `样本名_R1` / `样本名_R2`。保持默认 cluster 最小计数 10。样本文件不放进本仓库。

每一项通过时，输出目录中应有该样本的 `{样本名}.contigs.fasta`，以及 `batch_summary.tsv`。

## 便携版解压即用

- [ ] 未验证
- 在 Windows 上生成 `dist/HIVAmpliconAssemble-portable.zip`，解压到普通目录。
- 直接运行 `HIVAmpliconAssemble.exe`，不必安装。
- 用上面的验证样本跑完一个批次。

## 安装版加 WSL

- [ ] 未验证
- 运行 `packaging/windows/install.ps1`，默认安装到 `%LOCALAPPDATA%\HIVAmpliconAssemble`。
- 机器上已有 Ubuntu 24.04 或 Ubuntu 时，确认 Linux 版 CAP3 和 fastp 部署到 `/opt/hiv-amplicon/`。
- 启动后界面显示 CAP3 和 fastp 的运行模式为 WSL。
- 用上面的验证样本跑完一个批次。
- 再次运行安装程序，确认程序和 `tools` 被覆盖，已改过的 `primers.ini` 仍保留。

## 无 WSL 时的回退

- [ ] 未验证
- 在没有可用 WSL 的 Windows 上安装或解压便携版。
- 启动后界面显示 CAP3 为 Cygwin，fastp 为 Windows `fastp.exe`。
- 用上面的验证样本跑完一个批次。

## 中文用户名、中文路径和超长路径

- [ ] 未验证
- 使用包含中文的 Windows 用户名登录。
- 输入文件夹和输出目录的路径包含中文，并且完整路径长度超过 180 个字符。
- 用上面的验证样本跑完一个批次。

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
