# 捆绑工具目录

Windows 安装包和便携包需要把下列官方程序放到本目录后再打包：

- `flash.exe`：FLASH 1.2.11 官方 Windows 程序  
  https://ccb.jhu.edu/software/FLASH/
- `cygwin/bin/cap3.exe` 与 `cygwin/bin/cygwin1.dll`：CAP3 2015-02-11 官网 32 位 Cygwin 版及其运行库  
  https://faculty.sites.iastate.edu/xqhuang/cap3-assembly-program
- `linux/cap3`：CAP3 2015-02-11 官网 64 位 Linux 版，安装时复制到 Ubuntu 的 `/opt/hiv-amplicon/cap3`
- `linux/fastp`：fastp 1.3.3 官方 Linux 程序，安装时复制到 Ubuntu 的 `/opt/hiv-amplicon/fastp`  
  http://opengene.org/fastp/fastp.1.3.3
- `fastp/fastp.exe` 以及同目录 DLL：WSL 不可用时的 Windows 回退程序。需要 `libdeflate.dll`、`libgcc_s_seh-1.dll`、`libhwy.dll`、`libisal-2.dll`、`libstdc++-6.dll`、`libwinpthread-1.dll`
- `cutadapt.exe`：cutadapt 5.2，用于去引物。可用 `pip install cutadapt==5.2` 安装后复制生成的程序。  
  https://cutadapt.readthedocs.io/
- `cd-hit-est.exe`：cd-hit-est 4.8.1，用于去冗余。  
  https://github.com/weizhongli/cdhit

fastp 和 cutadapt 使用 MIT 许可。CAP3 仅限非营利使用。不要把来路不明的 `cap3.exe` 放进本目录。

放入上述官方 Windows 文件后，计算各文件的 SHA-256，并记到 `docs/windows-validation.md`。启动时程序按版本字符串核对工具，不在此时计算 hash。
